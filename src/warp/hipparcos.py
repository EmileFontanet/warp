import requests as rq
from bs4 import BeautifulSoup as bs
import pandas as pd
import numpy as np


def get_hip_id(star_name):
    from .simbad import select_simbad_server
    simbad = select_simbad_server()
    print(simbad.server)
    print(f"[INFO] Retrieving HIP ID for star: {star_name}")
    result_table = simbad.query_objectids(star_name)
    hip_name = [id for id in result_table['id'] if id.startswith('HIP')][0]
    if len(hip_name) == 0:
        print('[WARN] No HIP name found for this star.')
        return None
    return hip_name


def clean_hipparcos(df, flags=(0,)):
    good = (
        df.mag_flag.isin(flags)
        & np.isfinite(df[["rjd", "mag", "mag_err"]]).all(axis=1)
        & (df.mag_err > 0)
    )
    return df.loc[good].sort_values("rjd").copy()


def hipparcos_gls(phot, pmin=2, pmax=None):
    from astropy.timeseries import LombScargle
    t, mag, err = phot[["rjd", "mag", "mag_err"]].to_numpy().T
    pmax = np.ptp(t) if pmax is None else pmax

    ls = LombScargle(t - t.min(), mag, err)
    bounds = dict(minimum_frequency=1 / pmax, maximum_frequency=1 / pmin)
    freq, power = ls.autopower(samples_per_peak=10, **bounds)
    levels = ls.false_alarm_level(
        [0.1, 0.01, 0.001], samples_per_peak=10, **bounds
    )
    return 1 / freq, power, levels


def plot_hipparcos_periodogram(period, power, levels, ax=None, fig=None):
    from matplotlib import pyplot as plt
    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(period, power, color='k', lw=1)
    for level, label in zip(levels, [0.1, 0.01, 0.001]):
        ax.axhline(level,  ls='--',
                   alpha=0.3, label=f'FAP={label}')
    ax.set_xlabel('Period [days]')
    ax.set_ylabel('Power')
    ax.set_xscale('log')
    ax.legend()
    return fig, ax


def query_hip_photometry(hip_number):

    url = f'https://cdsarc.cds.unistra.fr/viz-bin/nph-Plot/Vgraph/htm?I/239/{hip_number}&0'
    res = rq.get(url)
    soup = bs(res.text, features="html5lib")
    pre = soup.find('pre')
    a = pre.find('a')
    data = []
    added_header = False
    for line in a.next_sibling.split('\n'):
        if (len(line) == 0):
            continue
        if (added_header == False):
            header = line.split('|')
            header = [c.replace(' ', '') for c in header]
            added_header = True
        else:
            row = {}
            split_line = line.split('|')
            for it, param in enumerate(header):
                row[param] = float(split_line[it])
            data.append(row)
    data = pd.DataFrame(data)
    data = data.rename(columns={
        'JD-2440000': 'rjd',
        'Hpmag': 'mag',
        's.e.': 'mag_err',
        'Tflg': 'mag_flag',
    })
    data['rjd'] = data['rjd'] + 2440000 - 2400000
    data = clean_hipparcos(data)
    return data


def query_kervella_table(hip_id):
    from astroquery.vizier import Vizier
    v = Vizier(
        columns=["*"],     # retrieve all columns
        row_limit=50
    )

    result = v.query_constraints(
        catalog="J/A+A/657/A7/tablea1",
        HIP=str(hip_id)
    )
    if len(result) == 0:
        return None
    return result[0].to_pandas()


# def query_gaia_nss(gaia_id):
#     from astroquery.gaia import Gaia
#     from requests.exceptions import HTTPError
#     query = f"""
#      SELECT nss_two_body_orbit.source_id,nss_two_body_orbit.nss_solution_type,nss_two_body_orbit.ra,nss_two_body_orbit.dec,nss_two_body_orbit.parallax,nss_two_body_orbit.pmra,nss_two_body_orbit.pmdec,nss_two_body_orbit.period,nss_two_body_orbit.t_periastron,nss_two_body_orbit.eccentricity,nss_two_body_orbit.center_of_mass_velocity,nss_two_body_orbit.semi_amplitude_primary,nss_two_body_orbit.mass_ratio,nss_two_body_orbit.inclination,nss_two_body_orbit.arg_periastron FROM gaiadr3.nss_two_body_orbit WHERE source_id = {gaia_id}"""

#     try:
#         job = Gaia.launch_job(query)
#     except HTTPError as exc:
#         message = str(exc)
#         if "Error 429:" not in message or "User (anonymous)" not in message:
#             raise

#         print("The anonymous Gaia Archive queue is full. Log in to retry.")
#         Gaia.login()
#         job = Gaia.launch_job(query)

#     return job.get_results().to_pandas()
