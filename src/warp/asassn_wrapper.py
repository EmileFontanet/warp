import numpy as np
import matplotlib.pyplot as plt


def download_asas_sn_at(ra_deg, dec_deg, client, radius_arcsec=5):
    matches = client.cone_search(
        ra_deg, dec_deg, radius=radius_arcsec, units="arcsec",
        catalog="master_list", download=False,
    ).drop_duplicates("asas_sn_id")

    if len(matches) > 1:
        in_stellar_main = matches["catalog_sources"].map(
            lambda sources: sources is not None and "stellar_main" in sources
        )
        stellar = matches.loc[in_stellar_main]
        if len(stellar) == 1:
            matches = stellar

    source_id = int(matches["asas_sn_id"].iloc[0])
    return client.query_list(
        [source_id], catalog="master_list", id_col="asas_sn_id", download=True
    ).data


def load_asas_sn(star_name, client=None):
    from pyasassn.client import SkyPatrolClient
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from .simbad import select_simbad_server

    if client is None:
        client = SkyPatrolClient(verbose=False)
    simbad = select_simbad_server()
    result = simbad.query_object(star_name)
    if result is None or len(result) == 0:
        raise LookupError(f"SIMBAD could not resolve {star_name}")

    if "ra" in result.colnames:  # Newer astroquery: coordinates in degrees
        coord = SkyCoord(result["ra"][0], result["dec"][0], unit=u.deg)
    else:  # Older astroquery: sexagesimal RA and Dec
        coord = SkyCoord(result["RA"][0], result["DEC"][0],
                         unit=(u.hourangle, u.deg))

    df = download_asas_sn_at(coord.ra.deg, coord.dec.deg, client)
    if df.empty:
        raise LookupError(f"No ASAS-SN photometry for {star_name}")
    if df.asas_sn_id.nunique() != 1:
        raise ValueError(f"Expected one ASAS-SN source for {star_name}")

    good = (
        df.quality.eq("G")
        & df.mag_err.between(0, 99, inclusive="neither")
        & df.mag.ne(99.99)
        & np.isfinite(df[["jd", "mag", "mag_err"]]).all(axis=1)
    )
    asas_sn_data = df.loc[good].sort_values("jd").copy()
    return asas_sn_data


def asas_sn_periodogram(asas_sn_data, star_name='None', band="g", camera=None, rv_periods=(), mad_clip=5,
                        pmin=2, pmax=None):
    from .hipparcos import hipparcos_gls

    phot = asas_sn_data
    phot = phot.loc[phot.phot_filter.eq(band)].dropna(subset=["camera"])
    if phot.empty:
        raise ValueError(f"No usable ASAS-SN data in {band}")

    groups = {}
    for cam, d in phot.groupby("camera"):
        if mad_clip is not None:
            dev = (d.mag - d.mag.median()).abs()
            mad = dev.median()
            if mad > 0:
                d = d.loc[dev <= mad_clip * 1.4826 * mad]
        groups[cam] = d

    if camera is None:
        camera = max(groups, key=lambda cam: len(groups[cam]))
    if camera not in groups:
        raise ValueError(f"No data for camera {camera!r} in {band}")

    df = groups[camera]  # Used for the baseline check and GLS below
    span = df.jd.max() - df.jd.min()
    if df.jd.nunique() < 4 or span <= pmin:
        raise ValueError(f"Too little coverage in {band}, camera {camera}")

    period, power, levels = hipparcos_gls(
        df.rename(columns={"jd": "rjd"}), pmin=pmin, pmax=pmax
    )

    fig, (lc, pg) = plt.subplots(2, 1, figsize=(10, 6), layout="constrained")
    t0 = phot.jd.min()

    for cam, d in groups.items():
        if cam != camera:
            lc.plot(d.jd - t0, d.mag, ".", ms=4, alpha=0.30, label=cam)

    lc.errorbar(
        df.jd - t0, df.mag, yerr=df.mag_err,
        fmt=".", color="k", zorder=3, label=f"{camera} (GLS)",
    )
    lc.legend(ncol=4, fontsize=8)
    lc.invert_yaxis()
    lc.set(xlabel="Days since first observation", ylabel=f"{band} [mag]",
           title=f"{star_name} · ASAS-SN V2 · {camera} · {span:.0f} d")

    pg.semilogx(period, power, color="k")
    for level, label in zip(levels, ("10%", "1%", "0.1%")):
        pg.axhline(level, ls="--", alpha=0.5, label=f"FAP {label}")
    for p in rv_periods:
        if period.min() <= p <= period.max():
            pg.axvline(p, color="C3", label=f"RV: {p:g} d")
        else:
            print(f"RV period {p:g} d is outside the periodogram range.")
    pg.set(xlabel="Period [days]", ylabel="GLS power")
    pg.legend()
    return period, power, levels
