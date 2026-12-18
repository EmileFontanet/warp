
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy import units as u
import logging


def query_gaia(name, radius=2.0*u.arcsec, verbose=True):
    from astroquery.gaia import Gaia

    coord = SkyCoord(name) if isinstance(
        name, str) and ',' in name else SkyCoord.from_name(name)
    j = Gaia.cone_search(coord, radius=radius).get_results()
    if verbose is False:
        logging.getLogger('astroquery.utils.tap.core').setLevel(logging.ERROR)
        logging.getLogger('astroquery.utils.tap').setLevel(logging.ERROR)
        logging.getLogger('astroquery').setLevel(logging.ERROR)
    if len(j) > 0:
        # pick best (smallest angular separation / best RUWE)
        row = j[0]
        parallax = row['parallax'] * u.mas
        pmra = row['pmra'] * u.mas/u.yr
        pmdec = row['pmdec'] * u.mas/u.yr
        ruwe = row.get('ruwe', None)
        par_snr = (row['parallax'] / row['parallax_error']
                   ) if row['parallax_error'] else 0
        if (parallax.value > 0) and (par_snr >= 3) and (ruwe is None or ruwe < 1.4):
            return dict(source='gaia', parallax=parallax, pmra=pmra, pmdec=pmdec, ruwe=ruwe)
    return None


def query_gaia_photometry(gaia_id):
    from astroquery.gaia import Gaia
    job = Gaia.launch_job("""
    SELECT source_id, ra, dec
    FROM gaiadr3.gaia_source
    WHERE source_id IN (...)
    """)
    sources = job.get_results()


def get_gaia_dr3_radii(source_ids, chunk_size=5000):
    from astroquery.gaia import Gaia
    """
    Query Gaia DR3 GSP-Phot radii for a list of Gaia DR3 source_ids.

    Parameters
    ----------
    df : pandas.DataFrame
        Input table containing Gaia DR3 source IDs.
    source_id_col : str
        Name of the source_id column.
    chunk_size : int
        Number of stars queried at once.

    Returns
    -------
    pandas.DataFrame
        Original dataframe merged with Gaia DR3 radius and Teff columns.
    """

    source_ids = (
        source_ids
        .dropna()
        .astype("int64")
        .astype(str)
        .unique()
    )

    results = []

    for i in range(0, len(source_ids), chunk_size):
        chunk = source_ids[i:i + chunk_size]
        ids = ",".join(chunk)

        query = f"""
        SELECT
            source_id,
            radius_gspphot,
            radius_gspphot_lower,
            radius_gspphot_upper,
            teff_gspphot,
            teff_gspphot_lower,
            teff_gspphot_upper
        FROM gaiadr3.astrophysical_parameters
        WHERE source_id IN ({ids})
        """

        job = Gaia.launch_job_async(query)
        tab = job.get_results().to_pandas()
        results.append(tab)

    if len(results) == 0:
        return None

    gaia = pd.concat(results, ignore_index=True)
    gaia["source_id"] = gaia["source_id"].astype("int64")

    return gaia


def run_query(query):
    from http.client import RemoteDisconnected
    from astroquery.gaia import Gaia
    from requests.exceptions import HTTPError
    try:
        return Gaia.launch_job(query).get_results()
    except HTTPError as exc:
        message = str(exc)
        expired = message.startswith(
            "Error 401:") and "Credentials expiration" in message
        queue_full = message.startswith(
            "Error 429:") and "User (anonymous)" in message

        if not (expired or queue_full):
            raise

        print("Log in to the Gaia Archive to retry.")
        try:
            Gaia.login()
        except RemoteDisconnected:
            # TAP may already be logged in when DataLink disconnects.
            pass
        return Gaia.launch_job_async(query).get_results()


def query_gaia_nss(gaia_id, release=4):

    if release not in (3, 4):
        raise ValueError("release must be 3 or 4")

    source_id = int(gaia_id)
    solution_type = "nss_solution_type"

    if release == 4:
        matches = run_query(f"""
            SELECT source_id FROM gaiadr4.dr3_neighbourhood
            WHERE dr3_source_id = {source_id} AND probable_match = 'true'
        """)
        if len(matches) != 1:
            raise ValueError(
                f"Gaia DR3 {source_id} has {len(matches)} probable DR4 matches")
        source_id = int(matches["source_id"][0])
        solution_type = "solution_type AS nss_solution_type"

    query = f"""
        SELECT source_id, {solution_type}, ra, dec, parallax, pmra, pmdec,
               period, t_periastron, eccentricity, center_of_mass_velocity,
               semi_amplitude_primary, mass_ratio, inclination, arg_periastron
        FROM gaiadr{release}.nss_two_body_orbit
        WHERE source_id = {source_id}
    """
    return run_query(query).to_pandas()


def query_gaia_dr4_id(gaia_id):
    matches = run_query(f"""
        SELECT source_id FROM gaiadr4.dr3_neighbourhood
        WHERE dr3_source_id = {int(gaia_id)} AND probable_match = 'true'
    """)
    if len(matches) != 1:
        raise ValueError(
            f"Gaia DR3 {gaia_id} has {len(matches)} probable DR4 matches")
    return int(matches["source_id"][0])


def download_gaia_epoch(dr4_id, product):
    import gzip
    from io import BytesIO
    from zipfile import ZipFile, is_zipfile

    import requests
    from astropy.table import Table

    response = requests.get(
        "https://gea.esac.esa.int/data-server/data",
        params=dict(ID=f"Gaia DR4 {dr4_id}", RETRIEVAL_TYPE=product,
                    FORMAT="VOTABLE", DATA_STRUCTURE="DATAMODEL_GAIA"),
        timeout=60,
    )
    response.raise_for_status()

    data = response.content
    if is_zipfile(BytesIO(data)):
        with ZipFile(BytesIO(data)) as archive:
            files = [name for name in archive.namelist()
                     if name.lower().endswith((".xml", ".vot", ".votable"))]
            if len(files) != 1:
                raise ValueError(
                    f"Expected one Gaia VOTable for {dr4_id} ({product})")
            data = archive.read(files[0])

    if data.startswith(b"\x1f\x8b"):
        data = gzip.decompress(data)
    return Table.read(BytesIO(data), format="votable")


def gaia_astrometry_binning(astrometry_table, rjd_offset=2_400_000.0):
    import numpy as np
    import pandas as pd
    from astropy.time import Time

    def as_float(values):
        values = np.ma.asarray(values)
        return np.where(np.ma.getmaskarray(values), np.nan, values.filled(0).astype(float))

    columns = ("obs_time_ns", "centroid_pos_al", "centroid_pos_error_al",
               "scan_pos_angle", "parallax_factor_al")
    rows = []
    transits = astrometry_table
    # we do this because the format is not the same in the case where we load offline
    # or load from the archive
    if isinstance(astrometry_table, pd.DataFrame):
        transits = (
            dict(zip(astrometry_table.columns, row))
            for row in astrometry_table.itertuples(index=False, name=None)
        )
    for transit in transits:
        if transit["blended"]:
            continue

        # Skip Sky Mapper and keep usable along-scan measurements from AF1–AF9.
        t = as_float(transit["obs_time_tcb"])[1:]
        al, err, angle = (as_float(transit[col])[1:] for col in columns[1:4])
        used = as_float(transit["used_by_agis_al"])[1:] == 1
        good = used & np.isfinite([t, al, err, angle]).all(axis=0) & (err > 0)
        bary = float(as_float(transit["obs_time_bary_corr"]))
        pf = float(as_float(transit["parallax_factor_al"]))
        if good.sum() < 5 or not np.isfinite([bary, pf]).all():
            continue

        w = 1 / err[good]**2
        theta = np.deg2rad(angle[good])
        rows.append((np.average(t[good], weights=w) + bary,
                     np.average(al[good], weights=w), 1 / np.sqrt(w.sum()),
                     np.arctan2(w @ np.sin(theta), w @ np.cos(theta)), pf))

    data = pd.DataFrame(rows, columns=columns)
    if len(data):
        elapsed_days = data.pop("obs_time_ns").to_numpy() / 86_400e9
        t = Time(2_455_197.5, elapsed_days, format="jd", scale="tcb").tdb
        data.insert(0, "rjd", (t.jd1 - rjd_offset) + t.jd2)
    return data.sort_values("rjd", ignore_index=True)


def load_astrometry_offline(gaia_id, full_columns=False):
    import os
    import pyarrow.parquet as pq
    file_path = os.path.join(os.path.dirname(
        __file__), "data", "cascades_epoch_astrometry.parquet")
    if full_columns == False:
        astrometry = pq.read_table(
            file_path,
            filters=[("source_id", "=", gaia_id)],
            columns=[
                "source_id", "transit_id",
                "obs_time_tcb", "obs_time_bary_corr", "scan_pos_angle",
                "centroid_pos_al", "centroid_pos_error_al", "used_by_agis_al", "blended", "parallax_factor_al"
            ],
            thrift_string_size_limit=256 * 1024**2,
            thrift_container_size_limit=10_000_000,
        )
    else:
        astrometry = pq.read_table(
            file_path,
            filters=[("source_id", "=", gaia_id)],
            thrift_string_size_limit=256 * 1024**2,
            thrift_container_size_limit=10_000_000,
        )
    return astrometry.to_pandas()


def epoch_astrometry_binning_nss(raw):
    import pandas as pd
    from astropy.time import Time
    from nsstoolsdr4 import create_binned_epoch_astrometry
    if not isinstance(raw, pd.DataFrame):
        raw = raw.to_pandas().copy()
    b = create_binned_epoch_astrometry(raw)
    t = Time(b.time_jd, format="jd", scale="tcb").tdb

    gaia = pd.DataFrame({
        "transit_id": b.transit_id,
        "rjd": (t.jd1 - 2_400_000.0) + t.jd2,
        "centroid_pos_al": b.pos_al,
        "centroid_pos_error_al": b.pos_al_err,
        "scan_pos_angle": b.scan_angle,
        "parallax_factor_al": b.parallax_factor,
    }).sort_values("rjd", ignore_index=True)
    return gaia
