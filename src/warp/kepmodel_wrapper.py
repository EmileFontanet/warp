from kepmodel import rv
from spleaf import cov, term
import numpy as np
from matplotlib import pyplot as plt
import pandas as pd
default_inst_jitter = {
    'CORALIE98': 5.0,
    'CORALIE07': 8.0,
    'CORALIE14': 3.0,
    'CORALIE24': 3.0,
    'CORAVEL': 150.0,
    'HARPS03': 0.75,
    'HARPS15': 0.75,
    'HARPN': 0.75,
    'HIRES': 2.5,
    'CHIRON': 8.0,
    'FEROS': 8.0,
    'default': 0.1

}

offsets_relative_to_cor14 = {
    'CORALIE98': -50,
    'CORALIE07': -0,
    'CORALIE24': -0,
    'CORALIE14': 0,
}


def fit_keplerian(time, rv_data, rv_err, instruments, N_pla=3, n_lin=0, stellar_jitter=0, fap_threshold=1e-3, periods_init=[],
                  fix_cor_offsets=False, verbose=True, fit_param=["P", "la0", "K", "sqrtesinw", "sqrtecosw"], fit_ins_jitter=False,
                  ref_epoch=None, fit_stellar_jitter=False, min_period=1.1, fwhm=None, bis=None):
    import pandas as pd
    if isinstance(periods_init, int) or isinstance(periods_init, float):
        periods_init = [periods_init]
    if isinstance(rv_data, pd.Series):
        rv_data = rv_data.values
    if isinstance(rv_err, pd.Series):
        rv_err = rv_err.values
    if isinstance(time, pd.Series):
        time = time.values
    instjit = {}
    for inst in instruments.unique():
        sig = default_inst_jitter.get(
            inst, default_inst_jitter['default'])
        instjit[f'{inst}_jit'] = term.InstrumentJitter(
            instruments == inst, sig)
    # if stellar_jitter > 0 or fit_stellar_jitter:
    instjit['stellar_jitter'] = term.Jitter(stellar_jitter)
    if ref_epoch is None:
        ref_epoch = np.median(time)

    rv_model = rv.RvModel(
        time - ref_epoch,
        rv_data,
        err=term.Error(rv_err),
        **instjit,

    )
    rv_model.t0 = ref_epoch
    if (fix_cor_offsets == False or 'CORALIE14' not in instruments.values):
        for inst in instruments.unique():
            rv_model.add_lin(instruments == inst,
                             f'{inst}_offset',
                             value=np.mean(rv_data[instruments == inst]),)
    else:
        rv_model.fixed_offsets = {}
        COR_mask = np.array(['COR' in c for c in instruments])
        # We add a global CORALIE offset
        rv_model.add_lin(COR_mask,
                         f'rv_CORALIE_offset',
                         value=np.mean(rv_data[COR_mask]))
        for inst in instruments.unique():
            # And then add offsets relative to COR14
            if (inst != 'CORALIE14') and (inst in offsets_relative_to_cor14):
                if (verbose):
                    print(
                        f"Fixing offset of {inst} relative to CORALIE14: {offsets_relative_to_cor14[inst]}")
                rv_model.add_lin(instruments == inst,
                                 f'rv_{inst}_offset',
                                 fit=False,
                                 value=offsets_relative_to_cor14[inst])
                rv_model.fixed_offsets[inst] = offsets_relative_to_cor14[inst]
            elif inst != 'CORALIE14':
                rv_model.add_lin(instruments == inst,
                                 f'rv_{inst}_offset',
                                 value=np.mean(rv_data[instruments == inst]))
    rv_model.fit()
    if fit_ins_jitter:
        jitter_params = [
            f'cov.{key}.sig'
            for key in instjit
            if key != 'stellar_jitter'
        ]
        rv_model.fit_param += jitter_params
        rv_model.fit()
    if fit_stellar_jitter:
        rv_model.fit_param += ['cov.stellar_jitter.sig']
        rv_model.fit()
    for kpow in range(n_lin):
        rv_model.add_lin(rv_model.t ** (kpow + 1),
                         f"drift_pow{kpow+1}", value=0)
    rv_model.fit()
    if fwhm is not None:
        rv_model.add_lin(fwhm, name='fwhm')
    if bis is not None:
        rv_model.add_lin(bis, name='bis')
    for p in periods_init:
        rv_model.add_keplerian_from_period(p)
        rv_model.set_keplerian_param(
            f"{rv_model.nkep-1}", param=fit_param
        )
        rv_model.fit()
    Pmax = 1.5*(np.max(time) - np.min(time))
    Pmin = 1.0
    nu0 = 2 * np.pi / Pmax
    nfreq = 50000
    dnu = (2 * np.pi / Pmin - nu0) / (nfreq - 1)
    for kpla in range(N_pla-len(periods_init)):
        # Compute periodogram
        nu, power = rv_model.periodogram(nu0, dnu, nfreq)
        P = 2 * np.pi / nu
        # Compute FAP

        kmax = np.argmax(power[P > 1.1])
        faplvl = rv_model.fap(power[kmax], nu.max())
        if faplvl > fap_threshold:
            break
        # Add new planet
        rv_model.add_keplerian_from_period(P[kmax])
        rv_model.set_keplerian_param(
            f"{rv_model.nkep-1}", param=fit_param
        )
        # Global fit of the model
        rv_model.fit()
    rv_model.fit()
    return rv_model


def compute_periodogram(rv_model):
    """Computes the perioodogram of a given RV model instance of kepmodel

    Args:
        rv_model (kepmodel object): The RVmodel

    Returns:
        P: array of periods
        power: corresponding power associated to each period
        P[kmax]: the period corresponding to maximum power
        faplvl: the FAP associated to the highest peak
    """
    time = rv_model.t
    Pmax = 1.5*(np.max(time) - np.min(time))
    Pmin = 1.0
    nu0 = 2 * np.pi / Pmax
    nfreq = 50000
    dnu = (2 * np.pi / Pmin - nu0) / (nfreq - 1)
    nu, power = rv_model.periodogram(nu0, dnu, nfreq)
    P = 2 * np.pi / nu
    # Compute FAP

    kmax = np.argmax(power[P > 1.1])
    faplvl = rv_model.fap(power[kmax], nu.max())
    return P, power, P[kmax], faplvl


def bin_hip_data(astrometry_data):
    astrometry_data["bin"] = (astrometry_data["T_BJD"] // 1).astype(int)

    # Compute weighted averages within each bin
    w = 1 / astrometry_data["SRES"] ** 2
    astro_data = (
        astrometry_data.groupby("bin")
        .apply(
            lambda x: pd.Series(
                {
                    col: np.average(x[col], weights=w.loc[x.index])
                    for col in x.columns
                    if (col != "SRES") and (col != "IAD_SOURCE")
                }
                | {"SRES": np.sqrt(1 / np.sum(w.loc[x.index]))}
            )
        )
        .reset_index(drop=True)
    )
    return astro_data


def astrometric_model(astrometric_data, epoch_rjd=None, instrument='hip', hip_jitter=0, gaia_jitter=0, fit_ins_jitter=True,
                      N_pla=0, periods_init=[], fap_threshold=1e-3, fit_param=["P", "Marg0", "as", "e", "w", "i", "bigw"], min_period=10):
    """Creates an astrometric model based on hipparcos and/or gaia DR4 astrometric data. For hipparcos, the following
        columns are expected:
    - IORB (-): Orbit number.
    - EPOCH (years): Observation epoch, given as Year - 1991.25.
    - PARF (-): Parallax factor.
    - CPSI (-): Cosine of Psi.
    - SPSI (-): Sine of Psi.
    - RES (mas): Abscissa residual.
    - SRES (mas): Formal error on abscissa residual.

    Then the new columns identify the target, add the timeseries of the absolute astrometry (the original residuals with the 5, 7, or 9 parameter model added back in), the scan angle in the Gaia convention and the source of the original Intermediate Astrometric Data.

    - HIP (-): Hipparcos identifier.
    - T_BJD (days): Epoch in Barycentric Julian Date (BJD).
    - S_MAS (mas): Absolute astrometric signal, RES + fitted model.
    - CTH (-): Cosine of the theta angle, following Gaia convention.
    - STH (-): Sine of the theta angle, following Gaia convention.
    - IAD_SOURCE (-): Indicates the source of the IAD, either "Brandt2021" or "JavaTool".
    """
    from kepmodel import astro
    if instrument == 'hip':
        astro_data = bin_hip_data(astrometric_data)

        if epoch_rjd is None:
            epoch_rjd = np.median(astro_data["T_BJD"]) - 2_400_000.0

        epoch_bjd = epoch_rjd + 2_400_000.0
        astro_model = astro.AstroModel(
            astro_data["T_BJD"].values - epoch_bjd,
            astro_data["S_MAS"].values,
            astro_data["CTH"].values,
            astro_data["STH"].values,
            angular_keplerian_param=False,
            err=term.Error(astro_data["SRES"].values),
            ins_jit=term.Jitter(hip_jitter),  # Set default jitter
        )
        if fit_ins_jitter:
            astro_model.fit_param += ['cov.ins_jit.sig']

        # Fit linear parameters to astrometric data
        dt_yr = (astro_data["T_BJD"] - epoch_bjd) / \
            365.25  # Convert time to years
        # Add basic astrometric parameters (parallax, position, proper motion)
        astro_model.add_lin(astro_data["PARF"], "plx")
        astro_model.add_lin(astro_data["CTH"], "delta")
        astro_model.add_lin(astro_data["STH"], "alpha")
        astro_model.add_lin(dt_yr * astro_data["CTH"], "mu_delta")
        astro_model.add_lin(dt_yr * astro_data["STH"], "mu_alpha")

        # Fit the astrometric model to the data and show the parameters
       # astro_model.fit()
    elif instrument == 'gaia':
        if epoch_rjd is None:
            epoch_rjd = 57936.875
        cos_theta = np.cos(astrometric_data.scan_pos_angle.values)
        sin_theta = np.sin(astrometric_data.scan_pos_angle.values)
        astro_model = astro.AstroModel(
            astrometric_data.rjd.values - epoch_rjd,
            astrometric_data.centroid_pos_al.values,
            cos_theta,
            sin_theta,
            err=term.Error(astrometric_data.centroid_pos_error_al.values),
            ins_jit=term.Jitter(gaia_jitter),
        )
        # if fit_ins_jitter:
        #     astro_model.fit_param += ['cov.ins_jit.sig']
        delta_time_yr = (astrometric_data.rjd -
                         epoch_rjd) / 365.25
        astro_model.add_lin(astrometric_data.parallax_factor_al.values, 'plx')
        astro_model.add_lin(cos_theta, 'delta')
        astro_model.add_lin(sin_theta, 'alpha')
        astro_model.add_lin(delta_time_yr * cos_theta, 'mu_delta')
        astro_model.add_lin(delta_time_yr * sin_theta, 'mu_alpha')
    elif instrument == 'both':
        if epoch_rjd is None:
            epoch_rjd = 57936.875

        astro_model = hip_gaia_model(
            astrometric_data["hip"],
            astrometric_data["gaia"],
            epoch_rjd=epoch_rjd,
            hip_ref=astrometric_data["hip_ref"],
            gaia_ref=astrometric_data["gaia_ref"],
            hip_jitter=hip_jitter,
            gaia_jitter=gaia_jitter,
            fit_ins_jitter=False,
        )
    astro_model.fit()
    Pmin = min_period
    Pmax = 1e4
    # Pmax = 1.5 * \
    #     (np.max(astro_model.timeseries['astro'].t) -
    #      np.min(astro_model.timeseries['astro'].t))
    nu0 = 2 * np.pi / Pmax
    nfreq = 25000
    dnu = (2 * np.pi / Pmin - nu0) / (nfreq - 1)
    for kpla in range(N_pla-len(periods_init)):
        # Compute periodogram
        nu, power = astro_model.periodogram(nu0, dnu, nfreq)
        P = 2 * np.pi / nu
        # Compute FAP

        kmax = np.argmax(power)
        faplvl = astro_model.fap(power[kmax], nu.max())
        if faplvl > fap_threshold:
            break
        # Add new planet
        astro_model.add_keplerian_from_period(P[kmax])
        astro_model.set_keplerian_param(
            f"{astro_model.nkep-1}", param=fit_param
        )
        print(f"Adding a planet at period {P[kmax]:.2f}")
        # Global fit of the model
        astro_model.fit()
    if fit_ins_jitter:
        astro_model.fit_param += [
            f"cov.{name}.sig"
            for name, noise in astro_model.cov.term.items()
            if isinstance(noise, (term.Jitter, term.InstrumentJitter))
        ]
        astro_model.fit()
    return astro_model


def hip_gaia_model(hip, gaia, epoch_rjd, hip_ref, gaia_ref,
                   hip_jitter=0, gaia_jitter=0, fit_ins_jitter=True):
    from kepmodel import astro

    hip = bin_hip_data(hip.copy())

    h = hip[["T_BJD", "S_MAS", "SRES", "CTH", "STH", "PARF"]].copy()
    h.columns = ["rjd", "al", "err", "cth", "sth", "pf"]
    h["rjd"] -= 2_400_000.0

    # Express Hipparcos observations relative to the Gaia reference position
    hip_alpha0, hip_delta0 = np.deg2rad(hip_ref)
    gaia_alpha0, gaia_delta0 = np.deg2rad(gaia_ref)

    rad2mas = 180 / np.pi * 3600 * 1000

    dalpha = (hip_alpha0 - gaia_alpha0 + np.pi) % (2 * np.pi) - np.pi

    hip_ddelta = (hip_delta0 - gaia_delta0) * rad2mas
    hip_dalphas = dalpha * np.cos(gaia_delta0) * rad2mas

    h["al"] += hip_ddelta * h["cth"] + hip_dalphas * h["sth"]

    # Gaia observations
    theta = gaia["scan_pos_angle"]

    g = pd.DataFrame({
        "rjd": gaia["rjd"],
        "al": gaia["centroid_pos_al"],
        "err": gaia["centroid_pos_error_al"],
        "cth": np.cos(theta),
        "sth": np.sin(theta),
        "pf": gaia["parallax_factor_al"],
    })

    d = pd.concat(
        [h.assign(hip=True), g.assign(hip=False)],
        ignore_index=True
    ).sort_values("rjd")

    is_hip = d["hip"].to_numpy()
    t = d["rjd"].to_numpy() - epoch_rjd
    c, s = d["cth"].to_numpy(), d["sth"].to_numpy()

    model = astro.AstroModel(
        t, d["al"].to_numpy(), c, s,
        angular_keplerian_param=False,
        err=term.Error(d["err"].to_numpy()),
        hip_jit=term.InstrumentJitter(is_hip, hip_jitter),
        gaia_jit=term.InstrumentJitter(~is_hip, gaia_jitter),
    )

    if fit_ins_jitter:
        model.fit_param += ["cov.hip_jit.sig"]
        model.fit_param += ["cov.gaia_jit.sig"]

    # Five shared astrometric parameters
    model.add_lin(d["pf"].to_numpy(), "plx")
    model.add_lin(c, "delta")
    model.add_lin(s, "alpha")
    model.add_lin(t / 365.25 * c, "mu_delta")
    model.add_lin(t / 365.25 * s, "mu_alpha")

    model.is_hip = is_hip

    return model
# def hip_gaia_model(hip, gaia, epoch_rjd, hip_jitter=0, gaia_jitter=0, fit_ins_jitter=True):
#     from kepmodel import astro

#     hip = bin_hip_data(hip.copy())
#     h = hip[["T_BJD", "S_MAS", "SRES", "CTH", "STH", "PARF"]].copy()
#     h.columns = ["rjd", "al", "err", "cth", "sth", "pf"]
#     h["rjd"] -= 2_400_000.0

#     theta = gaia["scan_pos_angle"]
#     g = pd.DataFrame({
#         "rjd": gaia["rjd"], "al": gaia["centroid_pos_al"],
#         "err": gaia["centroid_pos_error_al"],
#         "cth": np.cos(theta), "sth": np.sin(theta),
#         "pf": gaia["parallax_factor_al"],
#     })
#     d = pd.concat([h.assign(hip=True), g.assign(hip=False)]).sort_values("rjd")
#     is_hip = d["hip"].to_numpy()
#     t = d["rjd"].to_numpy() - epoch_rjd
#     c, s = d["cth"].to_numpy(), d["sth"].to_numpy()

#     model = astro.AstroModel(
#         t, d["al"].to_numpy(), c, s, angular_keplerian_param=False,
#         err=term.Error(d["err"].to_numpy()),
#         hip_jit=term.InstrumentJitter(is_hip, hip_jitter),
#         gaia_jit=term.InstrumentJitter(~is_hip, gaia_jitter),
#     )
#     if fit_ins_jitter:
#         model.fit_param += ['cov.hip_jit.sig']
#         model.fit_param += ['cov.gaia_jit.sig']

#     model.add_lin(d["pf"].to_numpy(), "plx")

#     # Proper motion relative to each mission's reference epoch
#     hip_epoch_rjd = 51545.0 + (1991.25 - 2000) * 365.25
#     dt = np.where(is_hip, d["rjd"].to_numpy() - hip_epoch_rjd, t) / 365.25

#     model.add_lin(dt * c, "mu_delta")
#     model.add_lin(dt * s, "mu_alpha")

#     # Independent positional offsets
#     for mission, mask in (("hip", is_hip), ("gaia", ~is_hip)):
#         model.add_lin(mask * c, f"{mission}_delta")
#         model.add_lin(mask * s, f"{mission}_alpha")

#     model.is_hip = is_hip
#     return model


def bic(model):
    n = sum(len(ts.t) for ts in model.timeseries.values())
    k = len(model.fit_param)
    return k * np.log(n) - 2 * model.loglike(model.get_param())


def rv_astro_model(rv_data, astro_data, hip_jitter=0, astro_instrument='hip', epoch_rjd=None, N_pla=3, n_lin=0, stellar_jitter=0, fap_threshold=1e-3, periods_init=[],
                   fix_cor_offsets=False, verbose=True, fit_param=["P", "Marg0", "as", "e", "w", "i", "bigw"], fit_rv_ins_jitter=False,
                   ref_epoch=None, fit_stellar_jitter=False, max_period=None, min_period=1.1, fwhm=None, bis=None, gaia_jitter=0, fit_astro_ins_jitter=False):
    """_summary_, 

    Args:
        rv_data (pd.DataFrame): The dataframe containing RV data
        astro_data (pd.DataFrame): The dataframe with astrometry data
        hip_jitter (int, optional): hipparcos jitter. Defaults to 0.
        astro_instrument (str or list): list of instruments for the astrometry. Either hip, gaia or [hip,gaia]. Defaults to 'hip'.
        epoch_rjd (float, optional): Rjd epoch to use a reference time in the analysis. Defaults to None.
    """
    from kepmodel import astrorv
    if epoch_rjd is None:
        epoch_rjd = epoch_rjd = 57936.875
    rv_model = fit_keplerian(rv_data.rjd.values,
                             rv_data.rv.values,
                             rv_data.rv_err.values,
                             rv_data.instrument_name,
                             N_pla=0, n_lin=n_lin, stellar_jitter=stellar_jitter,
                             fix_cor_offsets=fix_cor_offsets, verbose=verbose, fit_param=fit_param, fit_ins_jitter=False,
                             ref_epoch=epoch_rjd, fit_stellar_jitter=False, min_period=min_period, fwhm=fwhm, bis=bis
                             )
    astro_model = astrometric_model(
        astro_data, epoch_rjd=epoch_rjd, N_pla=0, instrument=astro_instrument, hip_jitter=hip_jitter, gaia_jitter=gaia_jitter, fit_ins_jitter=False)
    if n_lin > 0:
        t_yr = astro_model.t / 365.25
        astro_model.add_lin(
            0.5 * t_yr**2 * astro_model.cth, "acc_delta")
        astro_model.add_lin(
            0.5 * t_yr**2 * astro_model.sth, "acc_alpha")
    full_model = astrorv.AstroRvModel(astro_model, rv_model)
    full_model.fit()

    # Add planets identified by kima
    for p in periods_init:
        full_model.add_keplerian_from_period(p)
        full_model.set_keplerian_param(
            str(full_model.nkep - 1), param=fit_param
        )
        full_model.fit()
        full_model.show_param()

    # Search for additional companions
    if N_pla > len(periods_init):
        t = full_model.timeseries['rv'].t
        Pmax = max_period if max_period is not None else 2.5 * np.ptp(t)
        Pmin = min_period

        nu0 = 2 * np.pi / Pmax
        nfreq = 25000
        dnu = (2 * np.pi / Pmin - nu0) / (nfreq - 1)

        for _ in range(N_pla - len(periods_init)):
            nu, power = full_model.periodogram(nu0, dnu, nfreq)
            P = 2 * np.pi / nu

            kmax = np.argmax(power)
            faplvl = full_model.fap(power[kmax], nu.max())

            if faplvl > fap_threshold:
                break

            print(f"Adding a planet at period {P[kmax]:.2f} days")

            full_model.add_keplerian_from_period(P[kmax])
            full_model.set_keplerian_param(
                str(full_model.nkep - 1), param=fit_param
            )
        full_model.fit()

    # Add jitter parameters
    if fit_astro_ins_jitter:
        full_model.fit_param += [
            f"astro.cov.{name}.sig"
            for name, noise in astro_model.cov.term.items()
            if isinstance(noise, (term.Jitter, term.InstrumentJitter))
        ]

    if fit_rv_ins_jitter:
        full_model.fit_param += [
            f"rv.cov.{name}.sig"
            for name, noise in rv_model.cov.term.items()
            if isinstance(noise, term.InstrumentJitter)
        ]

    if fit_stellar_jitter:
        full_model.fit_param += ["rv.cov.stellar_jitter.sig"]

    # Final global fit
    full_model.fit()

    return full_model, rv_model, astro_model


def logprior_sin(x):
    assert (x > 0) & (x < np.pi)
    return np.log(np.sin(x))


def build_astro_model_from_samples(model, samples, do_deg2rad=False, burnin=0.5):
    import copy
    fit_params = model.fit_param
    clean_samples = samples[int(len(samples) * burnin):]
    medians = np.median(clean_samples, axis=0)
    if do_deg2rad:
        has_angle = [np.any([b in c for b in ['.Marg0', '.w', '.i', '.bigw']])
                     for c in fit_params]
        for it, val in enumerate(has_angle):
            if val:
                medians[it] = np.deg2rad(medians[it])
    temp_model = copy.deepcopy(model)
    temp_model.set_param(medians, fit_params)
    return temp_model


def astro_rv_mcmc(model, n_iter=100_000, return_raw=False):
    from samsam import sam, logprior

    def halfnormal(x, sigma):
        return -0.5 * (x / sigma)**2 if x >= 0 else -np.inf

    def eccentricity_prior(e):
        if not 0 < e < 1:
            return -np.inf
        return (0.867 - 1) * np.log(e) + (3.03 - 1) * np.log1p(-e)
    prior_dict = {
        'astro.lin.plx': lambda x: logprior.uniform(x, 0, 1000),
        'astro.lin.delta': lambda x: logprior.uniform(x, -100, 100),
        'astro.lin.alpha': lambda x: logprior.uniform(x, -100, 100),
        'astro.lin.mu_delta': lambda x: logprior.uniform(x, -1e5, 1e5),
        'astro.lin.mu_alpha': lambda x: logprior.uniform(x, -1e5, 1e5),
        'lin.plx': lambda x: logprior.uniform(x, 0, 1000),
        'lin.delta': lambda x: logprior.uniform(x, -100, 100),
        'lin.alpha': lambda x: logprior.uniform(x, -100, 100),
        'lin.mu_delta': lambda x: logprior.uniform(x, -1e5, 1e5),
        'lin.mu_alpha': lambda x: logprior.uniform(x, -1e5, 1e5),
        'cov.excess_noise.sig': lambda x: logprior.truncnormal(x, 0, 1.0),
        'cov.ins_jit.sig': lambda x: logprior.uniform(x, 0, 1),
        'rv.cov.CORALIE98_jit.sig': lambda x: halfnormal(x, 5),
        'rv.cov.CORALIE07_jit.sig': lambda x: halfnormal(x, 8),
        'rv.cov.CORALIE14_jit.sig': lambda x: halfnormal(x, 3),
        'rv.cov.CORALIE24_jit.sig': lambda x: halfnormal(x, 3),
        'rv.cov.stellar_jitter.sig': lambda x: halfnormal(x, 30),
        'astro.cov.hip_jit.sig': lambda x: halfnormal(x, 2),
        'astro.cov.gaia_jit.sig': lambda x: halfnormal(x, 0.3),
        'astro.lin.acc_delta': lambda x: logprior.normal(x, 0, 10),
        'astro.lin.acc_alpha': lambda x: logprior.normal(x, 0, 10),
    }
    for k in range(1, 4):
        prior_dict[f"rv.lin.drift_pow{k}"] = (
            lambda x, k=k: logprior.normal(x, 0, 1000 / 365.25**k)
        )

    def angle_prior(x):
        return logprior.uniform(x, 0, 2 * np.pi)

    orbit_priors = {
        "P": lambda x: logprior.loguniform(x, 0, np.log(1e5)),
        "as": lambda x: logprior.loguniform(x, np.log(1e-4), np.log(1e2)),
        "e": lambda x: logprior.uniform(x, 0, 1),
        "i": logprior_sin,
    }
    def rv_offset_prior(x): return logprior.normal(x, 0, 1e5)
    angle_names = ("la0", "M0", "Marg0", "varpi", "w", "bigomega", "bigw")
    orbit_priors.update(dict.fromkeys(angle_names, angle_prior))

    def mission_offset_prior(x): return logprior.uniform(x, -10_000, 10_000)
    for mission in ("hip", "gaia"):
        for axis in ("delta", "alpha"):
            prior_dict[f"astro.lin.{mission}_{axis}"] = mission_offset_prior
    for key in model.fit_param:
        if key.startswith("rv.lin.") and key.endswith("_offset"):
            prior_dict[key] = rv_offset_prior

    lprior_funcs = [
        orbit_priors[key.rsplit(
            ".", 1)[-1]] if key.startswith("kep.") else prior_dict[key]
        for key in model.fit_param
    ]

    def lprior(x):
        return sum(lpk(xk) for lpk, xk in zip(lprior_funcs, x))

    def lprob(x):
        try:
            lp = lprior(x)

            if not np.isfinite(lp):
                return -np.inf

            ll = model.loglike(x)
            return lp + ll if np.isfinite(ll) else -np.inf

        except (logprior.OutOfBoundsError, ValueError,
                ZeroDivisionError, AssertionError, FloatingPointError):
            return -np.inf

    x0 = model.get_param().copy()

    # Centre periodic priors on the initial solution
    for k, key in enumerate(model.fit_param):
        if key.startswith("kep.") and key.split(".")[-1] in angle_names:
            lprior_funcs[k] = lambda x, center=x0[k]: logprior.uniform(
                x, center - np.pi, center + np.pi
            )

    for key, func, x in zip(model.fit_param, lprior_funcs, x0, strict=True):
        try:
            lp = func(x)
            if not np.isfinite(lp):
                print(f"Invalid prior: {key} = {x}")
        except Exception as e:
            print(f"Invalid prior: {key} = {x} ({e})")

    print("Log likelihood:", model.loglike(x0))

    if not np.isfinite(lprob(x0)):
        raise ValueError("Invalid initial MCMC state")
    samples, diags = sam(x0, lprob, n_iter)

    if return_raw:
        return samples  # , diags
    samples_deg = samples.copy()
    for k, key in enumerate(model.fit_param):
        if key.startswith("kep.") and key.rsplit(".", 1)[-1] in angle_names + ("i",):
            samples_deg[:, k] = np.rad2deg(samples_deg[:, k]) % 360
    return samples_deg


def check_convergence(samples, fit_param, burnin=0.5):
    from arviz_stats import ess

    samples = samples[int(len(samples) * burnin):]

    return pd.DataFrame({
        "ess_bulk": [ess(x[None, :], method="bulk") for x in samples.T],
        "ess_tail": [ess(x[None, :], method="tail", prob=(0.05, 0.95))
                     for x in samples.T],
    }, index=fit_param)


def plot_corner_rv_astro(samples, model, burnin=0.5, planet_index=0, mstar=1, fig=None, ax=None):
    from corner import corner
    prefix = f"kep.{planet_index}."
    fit_param = model.fit_param
    samples = samples[int(len(samples) * burnin):]
    planet_params = np.array([f'kep.{planet_index}' in c for c in fit_param])
    P_yr = samples[:, fit_param.index(prefix + "P")] / 365.25
    a_AU = samples[:, fit_param.index(prefix + "as")]
    f_mass = (2 * np.pi / P_yr)**2 * a_AU**3 / 39.47692640889763
    mass = np.zeros_like(f_mass)
    for _ in range(50):
        mass = np.cbrt(f_mass * (mstar + mass)**2)
    keep = [j for j, name in enumerate(fit_param) if name.startswith(prefix)]
    samples = samples[:, planet_params]
    values = np.column_stack((samples, mass * 1047.5655146604774))
    labels = [fit_param[j].removeprefix(prefix)
              for j in keep] + [r"$M_{\rm comp}$ ($M_{\rm Jup}$)"]
    fig = corner(values, labels=labels, show_titles=True)
    return fig


def projected_semimajor_axis(a_star_au, i_deg):
    return a_star_au * np.sin(np.deg2rad(i_deg))


def rv_semiamplitude(P_days, e, a_sini_au):
    au_per_day_to_ms = 149_597_870_700 / 86_400
    return 2 * np.pi * a_sini_au * au_per_day_to_ms / (
        P_days * np.sqrt(1 - e**2)
    )


def mutual_inclination(i1_deg, node1_deg, i2_deg, node2_deg):
    i1, node1, i2, node2 = np.deg2rad([i1_deg, node1_deg, i2_deg, node2_deg])
    cos_mutual = (
        np.cos(i1) * np.cos(i2)
        + np.sin(i1) * np.sin(i2) * np.cos(node1 - node2)
    )
    return np.rad2deg(np.arccos(np.clip(cos_mutual, -1, 1)))


def plot_corner_rv_astro2(samples, model, burnin=0.5, planet_index=0,
                          mstar=1, fig=None, ax=None):
    from corner import corner

    prefix = f"kep.{planet_index}."
    samples = samples[int(len(samples) * burnin):]
    chain = dict(zip(model.fit_param, samples.T))
    keys = [key for key in chain if key.startswith(prefix)]

    P = chain[prefix + "P"]
    a_star = chain[prefix + "as"]
    i = chain[prefix + "i"]

    gm_sun = 39.47692640889763  # AU^3 / yr^2
    n_squared = (2 * np.pi / (P / 365.25))**2
    f_mass = n_squared * a_star**3 / gm_sun
    mass = np.zeros_like(f_mass)
    for _ in range(50):
        mass = np.cbrt(f_mass * (mstar + mass)**2)

    a_sini = projected_semimajor_axis(a_star, i)
    a_rel = np.cbrt(gm_sun * (mstar + mass) / n_squared)
    K = rv_semiamplitude(P, chain[prefix + "e"], a_sini)

    columns = [chain[key] for key in keys]
    labels = [key.removeprefix(prefix) for key in keys]
    labels[labels.index("as")] = r"$a_\star$ [AU]"
    labels[labels.index("i")] = r"$i$ [deg]"

    columns.extend([mass * 1047.5655146604774, a_sini, a_rel, K])
    labels.extend([
        r"$M_{\rm comp}$ [$M_{\rm Jup}$]",
        r"$a_\star\sin i$ [AU]",
        r"$a_{\rm rel}$ [AU]",
        r"$K$ [m/s]",
    ])

    for key in chain:
        if key.startswith("kep.") and key.endswith(".bigw") and key != prefix + "bigw":
            other = key.removesuffix("bigw")
            columns.append(mutual_inclination(
                i, chain[prefix + "bigw"], chain[other + "i"], chain[key]
            ))
            other_index = other.split(".")[1]
            labels.append(f"Mutual i ({planet_index}, {other_index}) [deg]")

    return corner(np.column_stack(columns), labels=labels,
                  show_titles=True, title_fmt=".3g", fig=fig)


def plot_astro_orbit(model, planet_index=0, fig=None, ax=None,
                     show=False, show_hip=True):

    if hasattr(model, 'astro'):
        model = model.astro

    cos_theta = model.cth
    sin_theta = model.sth
    Pb = model.get_param(f'kep.{planet_index}.P')
    t_smooth = np.linspace(-Pb / 2, Pb / 2, 1000)
    kep = model.keplerian[str(planet_index)]

    scale = 1.0 if model._angular_keplerian_param else model.get_param(
        "lin.plx")

    delta_smooth, alpha_smooth = np.asarray(kep.astro(t_smooth)) * scale
    delta_kep, alpha_kep = np.asarray(kep.astro(model.t)) * scale

    residuals = model.residuals()
    error_mas = np.sqrt(model.cov.A)

    delta_res = delta_kep + residuals * cos_theta
    alpha_res = alpha_kep + residuals * sin_theta
    delta_err = error_mas * cos_theta
    alpha_err = error_mas * sin_theta

    hip = getattr(model, "is_hip", np.zeros(len(model.t), dtype=bool))
    gaia = ~hip

    if ax is None:
        fig, ax = plt.subplots(figsize=(9, 6))
    else:
        fig = ax.figure

    # Fitted orbit
    ax.plot(alpha_smooth, delta_smooth, 'k-', lw=1.5, zorder=3)

    # Direction of orbital motion (NSS-tools style)
    inc = np.rad2deg(model.get_param(f'kep.{planet_index}.i'))

    if inc > 90:
        start, end, rad = (0.9, 0.2), (0.8, 0.1), -0.2
    else:
        start, end, rad = (0.8, 0.1), (0.9, 0.2), 0.2

    ax.annotate(
        '', xy=end, xytext=start,
        xycoords='axes fraction',
        textcoords='axes fraction',
        arrowprops=dict(
            arrowstyle='->',
            connectionstyle=f'arc3,rad={rad}',
            lw=1.2, color='black'
        )
    )

    # Gaia residuals and uncertainties
    for k in np.where(gaia)[0]:
        ax.plot(
            [alpha_res[k], alpha_kep[k]],
            [delta_res[k], delta_kep[k]],
            color='0.7', lw=0.7, zorder=1
        )
        ax.plot(
            [alpha_res[k] - alpha_err[k], alpha_res[k] + alpha_err[k]],
            [delta_res[k] - delta_err[k], delta_res[k] + delta_err[k]],
            color='0.3', lw=0.8, zorder=2
        )

    # Gaia observations
    sc = ax.scatter(
        alpha_res[gaia], delta_res[gaia],
        c=model.t[gaia] / 365.25,
        cmap='viridis', s=25, zorder=4, label='Gaia'
    )

    fig.colorbar(sc, ax=ax, label='Gaia — years from reference epoch',
                 shrink=0.8, pad=0.03)

    # Barycentre
    ax.scatter(0, 0, marker='+', color='k', s=70, zorder=5)

    ax.set_xlabel(r'$\Delta\alpha^*$ (mas)')
    ax.set_ylabel(r'$\Delta\delta$ (mas)')
    ax.invert_xaxis()
    ax.set_aspect('equal', adjustable='box')

    # Freeze limits before adding Hipparcos
    ax.set_xlim(ax.get_xlim())
    ax.set_ylim(ax.get_ylim())

    xmin, xmax = sorted(ax.get_xlim())
    ymin, ymax = sorted(ax.get_ylim())

    visible = (
        hip
        & (alpha_res >= xmin) & (alpha_res <= xmax)
        & (delta_res >= ymin) & (delta_res <= ymax)
    )

    # Hipparcos observations
    if show_hip and visible.any():

        for k in np.where(visible)[0]:
            ax.plot(
                [alpha_res[k], alpha_kep[k]],
                [delta_res[k], delta_kep[k]],
                color='0.7', lw=0.6, zorder=0
            )
            ax.plot(
                [alpha_res[k] - alpha_err[k], alpha_res[k] + alpha_err[k]],
                [delta_res[k] - delta_err[k], delta_res[k] + delta_err[k]],
                color='0.5', lw=0.7, alpha=0.5, zorder=1
            )

        sc_hip = ax.scatter(
            alpha_res[visible], delta_res[visible],
            c=model.t[visible] / 365.25,
            cmap='autumn_r', marker='^', s=30,
            edgecolors='0.3', linewidths=0.3,
            zorder=3, label='Hipparcos'
        )

        fig.colorbar(sc_hip, ax=ax,
                     label='Hipparcos — years from reference epoch',
                     shrink=0.8, pad=0.03)

        ax.legend(loc='upper left')

    fig.tight_layout()

    if show:
        plt.show()

    return fig, ax


def plot_joint_sky_orbit(model, planet_index=0):
    astro = model.timeseries["astro"]
    orbit = model.keplerian[str(planet_index)]
    period = model.get_param(f"kep.{planet_index}.P")
    plx = astro.get_param("lin.plx")

    t = astro.t
    grid = np.linspace(t.min(), t.min() + period, 500)
    dec, ra = orbit.astro(grid)
    dec_epoch, ra_epoch = orbit.astro(t)

    x, y = plx * ra_epoch, plx * dec_epoch
    res = astro.residuals()
    x_obs = x + res * astro.sth
    y_obs = y + res * astro.cth

    fig, ax = plt.subplots()
    ax.plot(plx * ra, plx * dec, color="black")
    ax.plot([x, x_obs], [y, y_obs], color="0.7", lw=0.6)
    points = ax.scatter(x_obs, y_obs, c=t, s=12, zorder=3)
    fig.colorbar(points, ax=ax, label="Days from fit reference epoch")
    ax.set(xlabel=r"$\Delta\alpha\cos\delta$ [mas]",
           ylabel=r"$\Delta\delta$ [mas]", aspect="equal")
    ax.invert_xaxis()
    return fig, ax
