from contextlib import contextmanager, redirect_stderr, redirect_stdout
import logging
import os
import numpy as np
from dace_query.spectroscopy import Spectroscopy
from .utils import apply_secular_correction

import os


def download_files(file_list, file_type='all', save_dir='', extract=True, verbose=True):
    """_summary_

    Args:
        file_list (list): The list of files to download.
        file_type (str, optional): Can be s1d', 's2d', 
        'ccf', 'bis', 'guidance', 'all'. Defaults to 'all'.
        save_dir (str, optional): Directory where the files will be saved. Defaults to ''.
        extract (bool, optional): Whether to extract the downloaded files or not. Defaults to True.
        verbose (bool, optional): Defaults to True.
    """
    if not os.path.exists(save_dir and save_dir != ''):
        os.makedirs(save_dir)
    import tarfile
    if isinstance(file_type, str):
        file_type = file_type.lower()
    if isinstance(file_list, str):
        file_list = [file_list]
    filters = {
        'file_rootname': {
            'equal': file_list
        }
    }
    Spectroscopy.download(
        filters=filters, file_type=file_type, output_directory=save_dir)

    if verbose:
        print(f"[INFO] Downloaded {len(file_list)} files to {save_dir}.")
    if extract:
        if os.path.exists(os.path.join(save_dir, 'spectroscopy_download.tar')) is False:
            raise FileNotFoundError(
                f"Downloaded tar.gz file not found in {save_dir}.")
        with tarfile.open(os.path.join(save_dir, 'spectroscopy_download.tar')) as tar:
            tar.extractall(save_dir)
            tar.close()
        if verbose:
            print(f"[INFO] Extracted files in {save_dir}.")
    os.remove(os.path.join(save_dir, 'spectroscopy_download.tar'))


def download_points(star, instrument=None, do_secular_corr=True,
                    skip_ndrs=True, latest_pipeline=True, verbose=True):
    from .simbad import query_simbad_oid
    """
    Download old and new DRS data for the specified star.
    Args:
        star_name (str): Name of the star to download data for.
    Returns:

    """
    if isinstance(instrument, str):
        instrument = [instrument]
    excluded_nights = ['2023-12-06',
                       '2023-12-02']  # List of nights to exclude, if any
    if verbose:
        print(f"[INFO] Downloading data for star: {star.name}")
    filters = {}
    if instrument is not None:
        filters['instrument_name'] = {
            'contains': instrument
        }

    drs_version = 'latest' if latest_pipeline else None
    results = Spectroscopy.get_timeseries(
        target=star.name,
        filters=filters,
        output_format='pandas',
        sorted_by_instrument=False,
        drs_version=drs_version
    )
    if results is None or len(results) == 0:
        raise ValueError(f"No data found for star {star.name} in DACE.")

    if 'NIRPS' in results.instrument_name.unique():
        from dace_query.spectroscopy import Source
        import pandas as pd
        # If NIRPS is present in the data, we have to re-query asking for telluric-corrected RVs.
        if verbose:
            print(
                "[INFO] NIRPS data detected. Applying NIRPS-specific corrections...")
        filters['instrument_name'] = {'equal': ['NIRPS']}
        nirps_results = Spectroscopy.get_timeseries(
            target=star.name,
            filters=filters,
            output_format='pandas',
            sorted_by_instrument=False,
            drs_version=drs_version,
            rv_sources=[Source.TELLURIC_CORRECTION]
        )
        results = pd.concat(
            [results[results.instrument_name != 'NIRPS'], nirps_results], ignore_index=True)
    results = results.copy()
    if (do_secular_corr):
        if verbose:
            print("[INFO] Applying secular acceleration correction...")
        results['spectro_ccf_rv'] = apply_secular_correction(
            star.name,
            results['rjd'],
            results['rv'],
            verbose=verbose,
            astrometric_table=getattr(star, 'simbad_table', None)
        )
    # results = results[~results.date_night.isin(excluded_nights)].copy()
    for ins in results.instrument_name.unique():
        n_points = len(results[results.instrument_name == ins])
        bad_qc_points = len(
            results[(results.instrument_name == ins) & (~results.drs_qc)])
        if verbose:
            print(
                f"[INFO] Retrieved {n_points} points, including {bad_qc_points} for which the QC failed, for instrument {ins}.")

    return results


def get_dace_id(star, verbose=True, skip_ndrs=True, instrument=None):
    from astroquery.simbad import Simbad

    result_table = Simbad.query_objectids(star.name)
    names = [star.name]
    try:
        hd_name = [id for id in result_table['id'] if id.startswith('HD')][0]
        star.hd = hd_name
        names.append(hd_name)
    except IndexError:
        star.hd = None
        print('[WARN] No HD name found for this star.')
    try:
        hip_name = [id for id in result_table['id'] if id.startswith('HIP')][0]
        star.hip = hip_name
        names.insert(0, hip_name)
    except IndexError:
        star.hip = None
        print('[WARN] No HIP name found for this star.')
    all_names = names + list(result_table['id'].data)
    for name in all_names:
        name = name.replace(" ", "")
        if verbose:
            print(
                f'[INFO] Trying to find DACE ID for star {star.name} with name {name}...')
        try:
            filter = {
                'obj_id_catname': {
                    'equal': [name]
                },
                'instrument_name': {
                    'contains': instrument}
            }

            with silence_dace_and_stdio():
                results = Spectroscopy.query_database(filters=filter, limit=10)
            dace_id = results['obj_id_daceid'][results['obj_id_catname'] == name][0]
            if verbose:
                print(f'[INFO] Found DACE ID: {dace_id}')
            return dace_id
        except Exception as e:
            if verbose:
                print(
                    f'Could not find dace ID for star {star.name} with HD name {name}. Trying other name...')
    raise ValueError(
        f'Could not find DACE ID for star {star.name} with any known name.')


def load_hipparcos_astrometry(star, hip_id=None):
    """Loads HIPPARCOS astrometry from dace_query. 
    As Simbad has faced issues, this tries a first request,
    and falls back to other servers in case the main Simbad is down
    Args:
        star (str): Star's name
    """
    from dace_query.astrometry import Astrometry
    from unittest.mock import patch
    if hip_id is not None:
        with patch.object(
            Astrometry, "_simbad_id_check",
            return_value=("HIP", str(hip_id))
        ):
            return Astrometry.get_hipparcos_timeseries(
                star, output_format="pandas"
            )

    try:
        astrometry_data = Astrometry.get_hipparcos_timeseries(
            star, output_format="pandas"
        )
    except Exception:
        from .simbad import select_simbad_server
        Simbad = select_simbad_server()
        with patch("dace_query.astrometry.astrometry.SimbadClass", return_value=Simbad):
            astrometry_data = Astrometry.get_hipparcos_timeseries(
                star, output_format="pandas"
            )
    return astrometry_data


def mad_clip(data, threshold=5, n_iter=3, verbose=True):
    """
    Perform Median Absolute Deviation (MAD) clipping iteratively for each instrument.
    Args:
        data (pd.DataFrame): DataFrame with at least ['instrument_name', 'spectro_ccf_rv'] columns.
        threshold (float): MAD clipping threshold.
        n_iter (int): Number of iterations per instrument.
    Returns:
        dict: Dictionary with filtered data and removed outliers at each iteration.
              { instrument: [ (filtered_data, removed_data), ... ] }
    """
    results = {}
    data = data.copy()

    for ins in data.instrument_name.unique():
        print(
            f"[INFO] Performing MAD clipping for instrument: {ins} (threshold={threshold})")

        ins_data = data[data.instrument_name == ins].copy()
        results[ins] = []

        for i in range(n_iter):
            median = np.median(ins_data.spectro_ccf_rv)
            mad = np.median(np.abs(ins_data.spectro_ccf_rv - median))
            if mad == 0:
                print(
                    f"[WARN] MAD = 0 for {ins} at iteration {i+1}, skipping.")
                break

            modified_z = 0.6745 * (ins_data.spectro_ccf_rv - median) / mad
            mask = np.abs(modified_z) < threshold

            filtered_data = ins_data[mask]
            removed_data = ins_data[~mask]

            print(
                f"[INFO] Iteration {i+1}: clipped {len(removed_data)} outliers.")

            results[ins].append((filtered_data.copy(), removed_data.copy()))

            # If no outliers were removed, stop early
            if len(removed_data) == 0:
                break

            ins_data = filtered_data.copy()

    return results


@contextmanager
def silence_dace_and_stdio():
    """
    Thoroughly silence noisy output for a short block:
      - disables Python logging (all loggers) temporarily
      - redirects stderr (and optionally stdout) to devnull

    Use like:
        with silence_dace_and_stdio():
            data = spec.query_database(name)
    """
    # Save current global logging-disable state and disable logging
    prev_disabled = logging.root.manager.disable
    logging.disable(logging.CRITICAL)

    # Redirect std streams to /dev/null
    devnull = open(os.devnull, "w")
    try:
        with redirect_stderr(devnull), redirect_stdout(devnull):
            yield
    finally:
        # restore logging behaviour and close devnull
        logging.disable(prev_disabled)
        devnull.close()
