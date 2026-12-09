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
    if stellar_jitter > 0 or fit_stellar_jitter:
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
        jitter_params = [f'cov.{key}.sig' for key in instjit]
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


def astrometric_model(astrometric_data, epoch_rjd=55000, instrument='hip', hip_jitter=0, gaia_jitter=0, fit_ins_jitter=True):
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

        epoch_bjd = epoch_rjd + 2400000
        astro_data = bin_hip_data(astrometric_data)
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
        astro_model.fit()
    elif instrument == 'gaia':
        # gaia_epoch_tcb = 2457936.875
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
        if fit_ins_jitter:
            astro_model.fit_param += ['cov.ins_jit.sig']
        delta_time_yr = (astrometric_data.rjd -
                         epoch_rjd) / 365.25
        astro_model.add_lin(astrometric_data.parallax_factor_al.values, 'plx')
        astro_model.add_lin(cos_theta, 'delta')
        astro_model.add_lin(sin_theta, 'alpha')
        astro_model.add_lin(delta_time_yr * cos_theta, 'mu_delta')
        astro_model.add_lin(delta_time_yr * sin_theta, 'mu_alpha')
    elif instrument == 'both':
        astro_model = hip_gaia_model(
            astrometric_data['hip'], astrometric_data['gaia'], epoch_rjd=epoch_rjd, hip_jitter=hip_jitter, gaia_jitter=gaia_jitter, fit_ins_jitter=fit_ins_jitter)

    return astro_model


def hip_gaia_model(hip, gaia, epoch_rjd, hip_jitter=0, gaia_jitter=0, fit_ins_jitter=True):
    from kepmodel import astro

    hip = bin_hip_data(hip.copy())
    h = hip[["T_BJD", "S_MAS", "SRES", "CTH", "STH", "PARF"]].copy()
    h.columns = ["rjd", "al", "err", "cth", "sth", "pf"]
    h["rjd"] -= 2_400_000.0

    theta = gaia["scan_pos_angle"]
    g = pd.DataFrame({
        "rjd": gaia["rjd"], "al": gaia["centroid_pos_al"],
        "err": gaia["centroid_pos_error_al"],
        "cth": np.cos(theta), "sth": np.sin(theta),
        "pf": gaia["parallax_factor_al"],
    })
    d = pd.concat([h.assign(hip=True), g.assign(hip=False)]).sort_values("rjd")
    is_hip = d["hip"].to_numpy()
    t = d["rjd"].to_numpy() - epoch_rjd
    c, s = d["cth"].to_numpy(), d["sth"].to_numpy()

    model = astro.AstroModel(
        t, d["al"].to_numpy(), c, s, angular_keplerian_param=False,
        err=term.Error(d["err"].to_numpy()),
        hip_jit=term.InstrumentJitter(is_hip, hip_jitter),
        gaia_jit=term.InstrumentJitter(~is_hip, gaia_jitter),
    )
    if fit_ins_jitter:
        model.fit_param += ['cov.hip_jit.sig']
        model.fit_param += ['cov.gaia_jit.sig']

    model.add_lin(d["pf"].to_numpy(), "plx")
    model.add_lin(t / 365.25 * c, "mu_delta")
    model.add_lin(t / 365.25 * s, "mu_alpha")
    for mission, mask in (("hip", is_hip), ("gaia", ~is_hip)):
        model.add_lin(mask * c, f"{mission}_delta")
        model.add_lin(mask * s, f"{mission}_alpha")
    model.is_hip = is_hip
    return model


def rv_astro_model(rv_data, astro_data, hip_jitter=0, astro_instrument='hip', epoch_rjd=None, N_pla=3, n_lin=0, stellar_jitter=0, fap_threshold=1e-3, periods_init=[],
                   fix_cor_offsets=False, verbose=True, fit_param=["P", "Marg0", "as", "e", "w", "i", "bigw"], fit_rv_ins_jitter=False,
                   ref_epoch=None, fit_stellar_jitter=False, min_period=1.1, fwhm=None, bis=None, gaia_jitter=0, fit_astro_ins_jitter=False):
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
        epoch_rjd = rv_data.rjd.median()
    rv_model = fit_keplerian(rv_data.rjd.values,
                             rv_data.rv.values,
                             rv_data.rv_err.values,
                             rv_data.instrument_name,
                             N_pla=0, n_lin=0, stellar_jitter=stellar_jitter,
                             fix_cor_offsets=fix_cor_offsets, verbose=verbose, fit_param=fit_param, fit_ins_jitter=fit_rv_ins_jitter,
                             ref_epoch=epoch_rjd, fit_stellar_jitter=fit_stellar_jitter, min_period=min_period, fwhm=fwhm, bis=bis
                             )
    astro_model = astrometric_model(
        astro_data, epoch_rjd=epoch_rjd, instrument=astro_instrument, hip_jitter=hip_jitter, gaia_jitter=gaia_jitter, fit_ins_jitter=fit_astro_ins_jitter)
    full_model = astrorv.AstroRvModel(astro_model, rv_model)
    # Fit all parameters
    full_model.fit()
    for p in periods_init:
        full_model.add_keplerian_from_period(p)
        full_model.set_keplerian_param(
            f"{full_model.nkep-1}", param=fit_param
        )
        full_model.fit()
    Pmax = 1.5 * \
        (np.max(full_model.timeseries['rv'].t) -
            np.min(full_model.timeseries['rv'].t))
    Pmin = 1.0
    nu0 = 2 * np.pi / Pmax
    nfreq = 25000
    dnu = (2 * np.pi / Pmin - nu0) / (nfreq - 1)
    for kpla in range(N_pla-len(periods_init)):
        # Compute periodogram
        nu, power = full_model.periodogram(nu0, dnu, nfreq)
        P = 2 * np.pi / nu
        # Compute FAP

        kmax = np.argmax(power[P > 1.1])
        faplvl = full_model.fap(power[kmax], nu.max())
        if faplvl > fap_threshold:
            break
        # Add new planet
        full_model.add_keplerian_from_period(P[kmax])
        full_model.set_keplerian_param(
            f"{full_model.nkep-1}", param=fit_param
        )
        print(P[kmax])
        # Global fit of the model
        full_model.fit()
    full_model.fit()
    return full_model, rv_model, astro_model


def logprior_sin(x):
    assert (x > 0) & (x < np.pi)
    return np.log(np.sin(x))


def astro_rv_mcmc(model, n_iter=100_000):
    from samsam import sam, logprior

    prior_dict = {
        'astro.lin.plx': lambda x: logprior.uniform(x, 0, 1000),
        'astro.lin.delta': lambda x: logprior.uniform(x, -100, 100),
        'astro.lin.alpha': lambda x: logprior.uniform(x, -100, 100),
        'astro.lin.mu_delta': lambda x: logprior.uniform(x, -1e5, 1e5),
        'astro.lin.mu_alpha': lambda x: logprior.uniform(x, -1e5, 1e5),
        'cov.excess_noise.sig': lambda x: logprior.truncnormal(x, 0, 1.0),
    }

    def angle_prior(x): return -np.log(2 * np.pi)

    orbit_priors = {
        "P": lambda x: logprior.loguniform(x, 0, np.log(1e5)),
        "as": lambda x: logprior.loguniform(x, np.log(1e-4), np.log(1e2)),
        "e": lambda x: logprior.uniform(x, 0, 1),
        "i": logprior_sin,
        **dict.fromkeys(("la0", "M0", "Marg0", "varpi", "bigw"), angle_prior),
    }
    def rv_offset_prior(x): return logprior.normal(x, 0, 1e5)
    angle_names = ("la0", "M0", "Marg0", "varpi", "w", "bigomega", "bigw")
    orbit_priors.update(dict.fromkeys(angle_names, angle_prior))

    def mission_offset_prior(x): return logprior.uniform(x, -10_000, 10_000)
    for mission in ("hip", "gaia"):
        for axis in ("delta", "alpha"):
            prior_dict[f"astro.lin.{mission}_{axis}"] = mission_offset_prior
    for key in model.fit_param:
        if key.startswith("rv.lin.rv_") and key.endswith("_offset"):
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
            assert np.isfinite(lp)
            ll = model.loglike(x)
            assert np.isfinite(ll)
            return lp + ll
        except:
            return -np.inf

    # Launch MCMC
    x0 = model.get_param()
    samples, diags = sam(x0, lprob, n_iter)

    samples_deg = samples.copy()
    for k, key in enumerate(model.fit_param):
        if key.startswith("kep.") and key.rsplit(".", 1)[-1] in angle_names + ("i",):
            samples_deg[:, k] = np.rad2deg(samples_deg[:, k]) % 360
    return samples_deg


def plot_astro_orbit(model, planet_index=0, fig=None, ax=None):
    if hasattr(model, 'astro'):
        model = model.astro
    #     cos_theta = model.astro.cth
    #     sin_theta = model.astro.sth
    #     t = model.astro.t
    #     residuals = model.astro.residuals()
    # else:
    #     cos_theta = model.cth
    #     sin_theta = model.sth
    #     t = model.t
    #     residuals = model
    cos_theta = model.cth
    sin_theta = model.sth
    Pb = model.get_param(f'kep.{planet_index}.P')
    t_smooth = np.linspace(-Pb / 2, Pb / 2, 1000)
    kep = model.keplerian[str(planet_index)]
    scale = 1.0 if model._angular_keplerian_param else model.get_param(
        "lin.plx")

    delta_keplerian_smooth, alpha_keplerian_smooth = np.asarray(
        kep.astro(t_smooth)) * scale
    delta_keplerian, alpha_keplerian = np.asarray(kep.astro(model.t)) * scale
    # delta_keplerian_smooth, alpha_keplerian_smooth = model.keplerian[f'{planet_index}'].astro(
    #     t_smooth)

    delta_keplerian, alpha_keplerian = np.asarray(kep.astro(model.t)) * scale
    residuals = model.residuals()
    residuals = model.residuals()
    error_mas = np.sqrt(model.cov.A)  # errorbars incl. excess-noise
    delta_res = delta_keplerian + residuals * cos_theta
    alpha_res = alpha_keplerian + residuals * sin_theta
    delta_err = error_mas * cos_theta
    alpha_err = error_mas * sin_theta

    plt.figure(figsize=(10, 10))
    for k in range(len(residuals)):
        plt.plot(
            [alpha_res[k], alpha_keplerian[k]],
            [delta_res[k], delta_keplerian[k]],
            'k',
            lw=0.75,
            alpha=0.75,
            zorder=0,
        )
    for k in range(len(residuals)):
        plt.plot(
            [alpha_res[k] - alpha_err[k], alpha_res[k] + alpha_err[k]],
            [delta_res[k] - delta_err[k], delta_res[k] + delta_err[k]],
            'r-',
            lw=1,
            zorder=2,
        )
    plt.plot(
        alpha_keplerian_smooth, delta_keplerian_smooth, 'k-', lw=1, rasterized=True, zorder=1
    )
    hip = getattr(model, "is_hip", None)
    if hip is None:
        plt.plot(alpha_res, delta_res, "r.", zorder=3)
    else:
        plt.plot(alpha_res[hip], delta_res[hip],
                 ".", label="Hipparcos", zorder=3)
        plt.plot(alpha_res[~hip], delta_res[~hip], ".", label="Gaia", zorder=3)
        plt.legend()
    plt.xlabel('$\\Delta \\alpha^*$ (mas)')
    plt.ylabel('$\\Delta \\delta$ (mas)')
    plt.gca().invert_xaxis()
    plt.gca().set_aspect('equal', adjustable='box')
    xlim = plt.xlim()
    ylim = plt.ylim()
    plt.plot(xlim, [0, 0], '--', c='gray', lw=1, zorder=-10)
    plt.plot([0, 0], ylim, '--', c='gray', lw=1, zorder=-10)
    plt.xlim(xlim)
    plt.ylim(ylim)
    plt.show()
    return
