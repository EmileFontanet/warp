from . import cascades
from . import dace
from .stats import mad_clip_mask, weighted_mean
import pandas as pd
import numpy as np
from functools import cached_property


class Star:
    def __init__(self, name=None, instrument=None, load_rv=True, load_tess=False, max_erv=30,
                 do_adjust_means=False, do_secular_corr=True, skip_ndrs=False, keep_bad_qc=False, verbose=True,
                 latest_pipeline=True, filter_columns=True, remove_negative_erv=True, set_ndrs_as_ins=True, simbad_table=None,
                 load_gaia_rv=False, load_gaia_astrometry=False, load_gaia_photometry=False):
        """A class instance representing a star. This object allows to download, visualize and analyse RV and 
        photometric data.

        Args:
            name (str, optional): The name of the target. Defaults to None.
            instrument (str or list, optional): The instruments for which the RV data should be downloaded. Defaults to None.
            load_rv (bool, optional): Whether to download the RV data from DACE or not. Defaults to True.
            load_tess (bool, optional): Wheter to download data from TESS. Defaults to False.
            max_erv (float, optional): The maximum RV uncertainty accepted. Points with a larger error will be discarded. Defaults to 30.
            do_adjust_means (bool, optional): If true, the weighted average per instrument will be subtracted from the data. Defaults to False.
            do_secular_corr (bool, optional): If true, the data will be corrected for secular acceleration using Gaia or Simbad. Defaults to True.
            skip_ndrs (bool, optional): If true, points obtained with the new CORALIE drs will be discarded. Defaults to True.
            keep_bad_qc (bool, optional): If true, points which fail the drs QC are kept. Defaults to False.
            verbose (bool, optional): If False, all the printing/loggingis suppressed. Defaults to True.
            latest_pipeline (bool, optional): If true, only the latest known pipeline is kept for each instrument. Defaults to True.
            filter_columns (bool, optional): If true, the columns for the RV data obtained from DACE are filtered in order to keep only relevant data. Defaults to True.
            remove_negative_erv (bool, optional): If true, points with a negative RV uncertainty are discarded. Defaults to True.
            simbad_table (pd.DataFrame, optional): A DataFrame containing Simbad data for the star. Defaults to None.
        """
        self.name = name
        self.instrument = instrument
        self.max_erv = max_erv
        self.do_adjust_means = do_adjust_means
        self.do_secular_corr = do_secular_corr
        self.skip_ndrs = skip_ndrs
        self.keep_bad_qc = keep_bad_qc
        self.load_tess = load_tess
        self.did_adjust_means = False
        self.did_secular_corr = False
        self.set_ndrs_as_ins = set_ndrs_as_ins
        self.bad_points = pd.DataFrame()
        self.simbad_table = simbad_table
        self._ids = None
        self.verbose = verbose
        self.latest_pipeline = latest_pipeline
        self.remove_negative_erv = remove_negative_erv
        self.stars = None
        self.hip_photometry = None
        self.asas_sn_data = None
        self.gaia_astrometry = None
        self._hip_astrometry = None
        self.did_gaia_astrometry_binning = False
        if isinstance(name, str) and load_rv:
            self.load_rv(filter_columns=filter_columns,
                         latest_pipeline=latest_pipeline,
                         remove_negative_erv=remove_negative_erv, verbose=verbose,
                         skip_ndrs=skip_ndrs, set_ndrs_as_ins=set_ndrs_as_ins)
            if self.do_adjust_means:
                self.adjust_means(verbose=verbose)
        elif isinstance(name, list) and load_rv:
            self.load_rv_parralel(filter_columns=filter_columns,
                                  latest_pipeline=latest_pipeline,
                                  remove_negative_erv=remove_negative_erv, verbose=verbose,
                                  skip_ndrs=skip_ndrs, set_ndrs_as_ins=set_ndrs_as_ins)
            if self.do_adjust_means:
                [s.adjust_means(verbose=verbose) for s in self.stars]
        if isinstance(name, str) and load_gaia_astrometry:
            self.load_gaia_astrometry()
        return

    def load_ids(self):
        from .simbad import get_ids

        df = self.simbad_table
        if df is not None and "ids" in df.columns:
            name = self.name.replace(" ", "").upper()

            for value in df["ids"].dropna():
                ids = [x.strip() for x in value.split("|")]

                if name in [x.replace(" ", "").upper() for x in ids]:
                    self._ids = ids
                    return

        self._ids = get_ids(self.name)

    def load_from_table(self, rv_data, filter_columns=True,
                        filter_pipeline=True,
                        remove_negative_erv=True, verbose=True,
                        skip_ndrs=True, set_ndrs_as_ins=True):
        from .utils import apply_secular_correction

        self.rv_data = rv_data
        if (self.do_secular_corr):
            if verbose:
                print("[INFO] Applying secular acceleration correction...")
            self.rv_data['rv'] = apply_secular_correction(
                self.name,
                self.rv_data['rjd'],
                self.rv_data['rv'],
                verbose=verbose,
                astrometric_table=self.simbad_table
            )
        self.do_filtering(filter_columns=filter_columns,
                          filter_pipeline=filter_pipeline,
                          remove_negative_erv=remove_negative_erv, verbose=verbose,
                          skip_ndrs=skip_ndrs, set_ndrs_as_ins=set_ndrs_as_ins)
        return

    def load_rv(self, filter_columns=True,
                latest_pipeline=True,
                remove_negative_erv=True, verbose=True,
                skip_ndrs=True, set_ndrs_as_ins=True):
        self.rv_data = dace.download_points(
            self,
            instrument=self.instrument,
            do_secular_corr=self.do_secular_corr,
            skip_ndrs=skip_ndrs,
            latest_pipeline=latest_pipeline,
            verbose=verbose
        )
        self.rv_data = self.rv_data.sort_values(by='rjd')
        self.do_filtering(filter_columns=filter_columns,
                          latest_pipeline=latest_pipeline,
                          remove_negative_erv=remove_negative_erv,
                          verbose=verbose,
                          skip_ndrs=skip_ndrs,
                          set_ndrs_as_ins=set_ndrs_as_ins)
        return

    def download_files(self, file_list='all', file_type='CCF', save_dir='./data', verbose=True, extract=True):
        from .dace import download_files
        if file_list == 'all':
            file_list = self.rv_data.file_rootname.tolist()
        download_files(file_list, file_type=file_type,
                       save_dir=save_dir, verbose=verbose, extract=extract)

    def load_asas_sn(self, client=None):
        from .asassn_wrapper import load_asas_sn
        self.asas_sn_data = load_asas_sn(self.name, client)

        return

    def asas_sn_periodogram(self, band="g", camera=None, rv_periods=(),
                            pmin=2, pmax=None):
        from .asassn_wrapper import asas_sn_periodogram
        if self.asas_sn_data is None:
            self.load_asas_sn()
        asas_sn_periodogram(self.asas_sn_data, self.name, band="g", camera=None, rv_periods=(),
                            pmin=2, pmax=None)

        return

    def plot_hip_periodogram(self, ax=None, fig=None):
        from .hipparcos import hipparcos_gls
        from .hipparcos import plot_hipparcos_periodogram
        if self.hip_photometry is None:
            self.load_hip_photometry()
            if self.hip_photometry is None:
                print("[WARN] No HIP photometry available, cannot plot periodogram.")
                return None, None

        period, power, levels = hipparcos_gls(self.hip_photometry)
        fig, ax = plot_hipparcos_periodogram(
            period, power, levels, ax=ax, fig=fig)
        return fig, ax

    def load_rv_parralel(self, filter_columns=True,
                         latest_pipeline=True,
                         remove_negative_erv=True, verbose=True,
                         skip_ndrs=True, set_ndrs_as_ins=True, n_threads=8):
        from concurrent.futures import ThreadPoolExecutor
        from tqdm import tqdm
        if self.simbad_table is None:
            from .simbad import get_simbad_table
            self.simbad_table = get_simbad_table(self.name)

        def load_one(star_name):
            try:
                return Star(name=star_name, instrument=self.instrument, load_rv=True, load_tess=self.load_tess, max_erv=self.max_erv,
                            do_adjust_means=self.do_adjust_means, do_secular_corr=self.do_secular_corr, skip_ndrs=self.skip_ndrs,
                            keep_bad_qc=self.keep_bad_qc, verbose=self.verbose, latest_pipeline=self.latest_pipeline, filter_columns=self.filter_columns,
                            remove_negative_erv=self.remove_negative_erv, set_ndrs_as_ins=self.set_ndrs_as_ins, simbad_table=self.simbad_table)
            except Exception as e:
                if verbose:
                    print(
                        f"[WARN] Could not load RV data for {star_name}: {e}")
                return None
        with ThreadPoolExecutor(max_workers=n_threads) as pool:
            self.stars = list(
                tqdm(pool.map(load_one, self.name), total=len(self.name)))

        return

    def do_filtering(self, filter_columns=True, latest_pipeline=True, remove_negative_erv=True, verbose=True, skip_ndrs=True, set_ndrs_as_ins=True):
        if filter_columns:
            self.filter_columns()
        # if filter_pipeline:
        #     self.filter_pipeline(
        #         verbose=verbose, skip_ndrs=skip_ndrs, set_ndrs_as_ins=self.set_ndrs_as_ins)
        if not self.keep_bad_qc:
            self.remove_condition(self.rv_data.drs_qc == False,
                                  origin='drs_qc', verbose=verbose, adjust_means=False)
        self.remove_condition(self.rv_data.rv_err > self.max_erv,
                              origin=f"rv_err_gt_{self.max_erv}", verbose=verbose, adjust_means=False)
        if remove_negative_erv:
            self.remove_condition(self.rv_data.rv_err <= 0,
                                  origin='negative_rv_err', verbose=verbose, adjust_means=False)
        return

    def filter_columns(self):
        from .config import ignored_cols
        kept_cols = [col for col in self.rv_data.columns if
                     not any(c in col for c in ignored_cols)]
        self.rv_data = self.rv_data[kept_cols].copy()
        return

    def fit_astro_model(self, N_pla=1, instrument='both', min_period=15, fit_ins_jitter=False, gaia_jitter=0, fap_threshold=1e-3):
        from .kepmodel_wrapper import astrometric_model
        if instrument in ['gaia', 'both'] and not self.did_gaia_astrometry_binning:
            self.bin_gaia_astrometry()
        if instrument == 'hip':
            pass
        elif instrument == 'gaia':
            self.astro_model = astrometric_model(
                self.gaia_astrometry, instrument='gaia', N_pla=N_pla, min_period=min_period, fit_ins_jitter=fit_ins_jitter, gaia_jitter=gaia_jitter, fap_threshold=fap_threshold)
        elif instrument == 'both':
            astro_data = self.get_hip_gaia_data()
            # astro_data = dict(hip=self.hip_astrometry,
            #                   gaia=self.gaia_astrometry)
            self.astro_model = astrometric_model(
                astro_data, instrument='both', N_pla=N_pla, min_period=min_period, fit_ins_jitter=fit_ins_jitter, gaia_jitter=gaia_jitter, fap_threshold=fap_threshold)
        return self.astro_model

    def fit_astro_rv_model(self, hip_jitter=0, gaia_jitter=0, astro_instrument='hip', epoch_rjd=None, N_pla=3, n_lin=0, stellar_jitter=0, fap_threshold=1e-3, periods_init=[],
                           fix_cor_offsets=False, verbose=True, fit_param=["P", "Marg0", "as", "e", "w", "i", "bigw"], fit_ins_jitter=False,
                           ref_epoch=None, fit_stellar_jitter=False, min_period=1.1, fwhm=None, bis=None, fit_astro_ins_jitter=False):
        from .kepmodel_wrapper import rv_astro_model
        if astro_instrument in ['gaia', 'both'] and not self.did_gaia_astrometry_binning:
            self.bin_gaia_astrometry()
        if astro_instrument == 'hip':
            full_model, rv_model, astro_model = rv_astro_model(
                self.rv_data, self.hip_astrometry,
                N_pla=N_pla,
                hip_jitter=hip_jitter, astro_instrument=astro_instrument, epoch_rjd=epoch_rjd,
                n_lin=n_lin,
                stellar_jitter=stellar_jitter,
                fap_threshold=fap_threshold,
                periods_init=periods_init,
                fix_cor_offsets=fix_cor_offsets,
                fit_param=fit_param,
                fit_ins_jitter=fit_ins_jitter,
                ref_epoch=ref_epoch,
                fit_stellar_jitter=fit_stellar_jitter,
                verbose=verbose,
                fwhm=fwhm,
                bis=bis,
                fit_astro_ins_jitter=fit_astro_ins_jitter)
        elif astro_instrument == 'gaia':
            full_model, rv_model, astro_model = rv_astro_model(
                self.rv_data, self.gaia_astrometry, gaia_jitter=gaia_jitter, astro_instrument=astro_instrument, epoch_rjd=epoch_rjd,
                N_pla=N_pla,
                n_lin=n_lin,
                stellar_jitter=stellar_jitter,
                fap_threshold=fap_threshold,
                periods_init=periods_init,
                fix_cor_offsets=fix_cor_offsets,
                fit_param=fit_param,
                fit_rv_ins_jitter=fit_ins_jitter,
                ref_epoch=ref_epoch,
                fit_stellar_jitter=fit_stellar_jitter,
                verbose=verbose,
                fwhm=fwhm,
                bis=bis,
                fit_astro_ins_jitter=fit_astro_ins_jitter)
        elif astro_instrument == 'both':
            astro_data = self.get_hip_gaia_data()
            # astro_data = dict(hip=self.hip_astrometry,
            #                   gaia=self.gaia_astrometry)
            full_model, rv_model, astro_model = rv_astro_model(
                self.rv_data, astro_data, gaia_jitter=gaia_jitter, hip_jitter=hip_jitter, astro_instrument=astro_instrument, epoch_rjd=epoch_rjd,
                N_pla=N_pla,
                n_lin=n_lin,
                stellar_jitter=stellar_jitter,
                fap_threshold=fap_threshold,
                periods_init=periods_init,
                fix_cor_offsets=fix_cor_offsets,
                fit_param=fit_param,
                fit_rv_ins_jitter=fit_ins_jitter,
                ref_epoch=ref_epoch,
                fit_stellar_jitter=fit_stellar_jitter,
                verbose=verbose,
                fwhm=fwhm,
                bis=bis,
                fit_astro_ins_jitter=fit_astro_ins_jitter,
                min_period=min_period)
        self.astro_rv_model = full_model
        # self.rv_model = rv_model
        # self.astro_model = astro_model
        return full_model  # , rv_model, astro_model

    def compute_periodogram(self, min_period=None, max_period=None):
        from .tseries import gls_periodogram

        """Computes the periodogram of the RV time series

        Args:
            min_period (float, optional): The minimum period in days. Defaults to None.
            max_period (float, optional): The maximum period in days. Defaults to None.

        Returns:
            Tuple: Returns a tuple (freq, power, best_period, fap) containing the frequency array,
                   power spectrum, best period, and false alarm probability of the highest peak.
        """
        if self.did_adjust_means is False:
            print(
                "[WARN] Means have not been adjusted yet. Consider adjusting means before computing periodogram.")
        if self.rv_data is None:
            print("[WARN] No RV data loaded, cannot compute periodogram.")
            return None
        min_freq = 1 / max_period if max_period is not None else None
        max_freq = 1 / min_period if min_period is not None else None
        freq, power, best_period, fap, power_threshold = gls_periodogram(self.t,
                                                                         self.rv,
                                                                         self.rv_err,
                                                                         min_freq=min_freq,
                                                                         max_freq=max_freq)
        return freq, power, best_period, fap, power_threshold

    def load_hip_photometry(self):
        from .hipparcos import get_hip_id, query_hip_photometry

        if not hasattr(self, 'hip'):
            self.hip = get_hip_id(self.name)
        if self.hip is None:
            print("[WARN] No HIP ID found, cannot retrieve photometry.")
            return None
        self.hip_photometry = query_hip_photometry(hip_number=self.hip[4:])
        return self.hip_photometry

    def load_hip_astrometry(self):
        from .dace import load_hipparcos_astrometry
        if self._hip_astrometry is None:
            self._hip_astrometry = load_hipparcos_astrometry(
                self.name, hip_id=self.hip_id)
        return

    def load_gaia_nss(self, release=4):
        from .gaia import query_gaia_nss

        return query_gaia_nss(self.gaia_id, release=release)

    def load_karvella_companion(self):
        from .hipparcos import get_hip_id, query_kervella_table

        if not hasattr(self, 'hip'):
            self.hip = get_hip_id(self.name)
        if self.hip is None:
            print("[WARN] No HIP ID found, cannot retrieve karvella.")
            return None
        return query_kervella_table(self.hip.replace("HIP ", ""))

    def clip_rv(self, threshold=5, n_iter=3, groups='instrument_name', ins_list=None, verbose=True, adjust_means=False, inplace=True):
        if not hasattr(self, 'rv_data'):
            print("[WARN] No RV data loaded, cannot perform MAD clipping.")
            return
        mask = mad_clip_mask(
            self.rv, groups=self.rv_data[groups], threshold=threshold, n_iter=n_iter,
            verbose=verbose)
        if (inplace):
            if (~mask).sum() > 0:
                self.remove_condition(
                    ~mask, origin=f'rv_mad_clip_{threshold}sigma', verbose=verbose, adjust_means=adjust_means)

        # self.rv_data = self.rv_data[mask].copy()
        return mask

    def adjust_means(self, verbose=True, ins_list=None,
                     series=('rv', 'ccf_bispan', 'ccf_fwhm', 'ccf_contrast')):

        df = self.rv_data if ins_list is None else \
            self.rv_data[self.rv_data.instrument_name.isin(ins_list)]

        groups = list(df.groupby(
            ['instrument_name', 'drs_id', 'rv_extraction_method']
        ))

        for s in series:
            for (ins, drs, ext), g in groups:
                mean, _ = weighted_mean(g[s], g[f'{s}_err'])
                self.rv_data.loc[g.index, s] -= mean

                if verbose:
                    print(
                        f"[INFO] Adjusted mean {s} for {ins} "
                        f"(DRS {drs}, extraction {ext}) by {mean:.3f}"
                    )

        self.did_adjust_means = True

    def remove_condition(self, condition, origin, verbose=True, adjust_means=False):
        """
        Remove rows from rv_data based on a boolean condition.

        Parameters
        ----------
        condition : array-like of bool
            True for rows to remove.
        origin : str
            Reason string to store in bad_points['reason'].
        """
        if condition.sum() == 0:
            if verbose:
                print(f"[INFO] No points to remove for reason: {origin}")
            return

        # ensure boolean mask length matches
        if len(condition) != len(self.rv_data):
            raise ValueError(
                "Condition mask length does not match rv_data length.")

        # extract rows to remove
        removed = self.rv_data[condition].copy()
        removed["origin"] = origin
        if verbose:
            n_removed = len(removed)
            print(
                f"[INFO] Removing {n_removed} points from rv_data for reason: {origin}")
        # append to bad_points
        self.bad_points = pd.concat(
            [self.bad_points, removed], ignore_index=True)

        # keep only remaining rows
        self.rv_data = self.rv_data[~condition].reset_index(drop=True)
        if adjust_means:
            self.adjust_means(verbose=verbose)

    def plot_rv(self, ax=None, fig=None, save_fig=False, show_plot=False, **kwargs):
        from .plotting import plot_rv
        fig, ax = plot_rv(self.rv_data, ax=ax, fig=fig, star_name=self.name,
                          save_fig=save_fig, show_plot=show_plot, **kwargs)
        return fig, ax

    def plot_series(self, quantity, ax=None, fig=None, save_fig=False, show_plot=False, **kwargs):
        from .plotting import plot_series
        if quantity not in self.rv_data.columns:
            raise ValueError(
                f"Quantity {quantity} not found in rv_data columns.")
        fig, ax = plot_series(self.rv_data, quantity, ax=ax, fig=fig,
                              star_name=self.name,
                              save_fig=save_fig, show_plot=show_plot, **kwargs)
        return fig, ax

    def plot_phasefold(self,
                       planet_index='all',
                       fig=None,
                       ax=None,
                       phase_pad=40,
                       n_model=1000,
                       data_alpha_main=0.7,
                       data_alpha_wrap=0.25,
                       model_color="black",
                       model_lw=1.5,):
        from .plotting import plot_phase_fold
        from matplotlib import pyplot as plt
        if self.rv_model is None:
            raise ValueError(
                'No rv model computed. Compute one using the fit_keplerian method')
        if planet_index != 'all' or self.rv_model.nkep == 1:
            if self.rv_model.nkep == 1:
                planet_index = 0
            fig, ax = plot_phase_fold(self.rv_model,
                                      planet_index=planet_index,
                                      fig=fig,
                                      ax=ax,
                                      star_name=self.name,
                                      instruments=self.ins,
                                      phase_pad=phase_pad,
                                      n_model=n_model,
                                      data_alpha_main=data_alpha_main,
                                      data_alpha_wrap=data_alpha_wrap,
                                      model_color=model_color,
                                      model_lw=model_lw)
        else:
            fig, axs = plt.subplots(
                ncols=self.rv_model.nkep, figsize=(6*self.rv_model.nkep, 5))
            for i in range(self.rv_model.nkep):
                _, _ = plot_phase_fold(self.rv_model,
                                       planet_index=i,
                                       fig=fig,
                                       ax=axs[i],
                                       star_name=self.name,
                                       instruments=self.ins,
                                       phase_pad=phase_pad,
                                       n_model=n_model,
                                       data_alpha_main=data_alpha_main,
                                       data_alpha_wrap=data_alpha_wrap,
                                       model_color=model_color,
                                       model_lw=model_lw)
            return fig, axs
        return fig, ax

    def bin_by_night(self, group_cols=['date_night', 'instrument_name', 'drs_id', 'rv_extraction_method'], exclude_cols=None, verbose=True):
        from .tseries import bin_by_night
        from .config import exclude_cols_bin_by_night
        if exclude_cols is None:
            exclude_cols = exclude_cols_bin_by_night
        self.rv_data = bin_by_night(
            self.rv_data,
            group_cols=group_cols,
            exclude_cols=exclude_cols,
            verbose=verbose
        )
        self.rv_data = self.rv_data.sort_values(by='rjd')

        return

    def remove_single_observations(self, verbose=True):
        for ins in self.ins.unique():
            if len(self.rv_data[self.rv_data.instrument_name == ins]) == 1:
                if verbose:
                    print(
                        f"[INFO] Removing single observation for instrument {ins}.")
                self.remove_condition(
                    self.rv_data.instrument_name == ins, origin='single_observation', verbose=verbose, adjust_means=False)

    def fit_keplerian(self, N_pla=3, n_lin=0, stellar_jitter=0, fap_threshold=1e-3, periods_init=[], fix_cor_offsets=False, fit_param=["P", "la0", "K", "sqrtesinw", "sqrtecosw"], fit_ins_jitter=False, ref_epoch=None,
                      fit_stellar_jitter=False, verbose=True, detrend_with=[], include_gaia_rv=False):
        from .kepmodel_wrapper import fit_keplerian
        fwhm = self.rv_data.ccf_fwhm if 'fwhm' in detrend_with else None
        bis = self.rv_data.ccf_bispan if 'bis' in detrend_with else None

        self.rv_model = fit_keplerian(
            self.t.values,
            self.rv.values,
            self.rv_err.values,
            self.ins,
            N_pla=N_pla,
            n_lin=n_lin,
            stellar_jitter=stellar_jitter,
            fap_threshold=fap_threshold,
            periods_init=periods_init,
            fix_cor_offsets=fix_cor_offsets,
            fit_param=fit_param,
            fit_ins_jitter=fit_ins_jitter,
            ref_epoch=ref_epoch,
            fit_stellar_jitter=fit_stellar_jitter,
            verbose=verbose,
            fwhm=fwhm,
            bis=bis
        )
        return self.rv_model

    def plot_keplerian_fit(self, ins_list=None, ax=None, fig=None, save_fig=False, show_plot=False, **kwargs):
        from .plotting import plot_rv_keplerian_fit
        if not hasattr(self, 'rv_model'):
            raise ValueError("No rv_model found. Fit a Keplerian model first.")
        if ins_list is not None:
            rv_data = self.rv_data[self.rv_data.instrument_name.isin(ins_list)]
        else:
            rv_data = self.rv_data
        fig, ax = plot_rv_keplerian_fit(
            rv_data,
            self.rv_model,
            ax=ax,
            fig=fig,
            star_name=self.name,
            save_fig=save_fig,
            show_plot=show_plot,
            **kwargs
        )
        return fig, ax

    def plot_series_periodogram(self, series, ax=None, fig=None, adjust_means=True, verbose=True):
        from .plotting import plot_series_periodogram
        fig, ax = plot_series_periodogram(
            rv_data=self.rv_data, series=series, ax=ax, fig=None, adjust_means=adjust_means, verbose=verbose
        )
        return fig, ax

    def plot_lightcurve(self, lc_file, detrend=True, show_raw=True, show_trend=True, ax=None, fig=None, save_fig=False, show_plot=False, smooth_days=10, show_bad_points=False, **kwargs):
        from .plotting import plot_lightcurve
        if lc_file == 'all':
            lc_files = self.avlb_lightcurves
            for lc_file in lc_files:
                plot_lightcurve(
                    lc_file,
                    detrend=detrend,
                    show_raw=show_raw,
                    show_trend=show_trend,
                    ax=ax,
                    fig=fig,
                    star_name=self.name,
                    save_fig=save_fig,
                    show_plot=show_plot,
                    smooth_days=smooth_days,
                    show_bad_points=show_bad_points,
                    **kwargs
                )
            return fig, ax
        else:
            fig, ax = plot_lightcurve(
                lc_file,
                detrend=detrend,
                show_raw=show_raw,
                show_trend=show_trend,
                ax=ax,
                fig=fig,
                star_name=self.name,
                save_fig=save_fig,
                show_plot=show_plot,
                smooth_days=smooth_days,
                show_bad_points=show_bad_points,
                **kwargs
            )
        return fig, ax

    def run_nusyd(self, lc_file, guess_nu=None, plot=False):
        from .nusyd_wrapper import process_lc_file
        results = process_lc_file(lc_file, guess_table=guess_nu, plot=plot)
        return results

    def set_lc_dir(self, lc_dir):
        self.lc_dir = lc_dir

    def save_rdb(self, output_dir='', columns=("rjd", "rv", "rv_err")):
        import os
        for instrument, data in self.rv_data.groupby("instrument_name"):
            out_f = os.path.join(output_dir, f'{self.name}_{instrument}.rdb')
            if not os.path.exists(os.path.dirname(out_f)):
                os.makedirs(os.path.dirname(out_f), exist_ok=True)
            with open(out_f, "w") as f:
                f.write("rjd\tvrad\tsvrad\n---\t----\t-----\n")
                data[list(columns)].to_csv(
                    f, sep="\t", index=False, header=False)
        return

    def bin_gaia_astrometry(self, force=False):
        from .gaia import gaia_astrometry_binning, epoch_astrometry_binning_nss
        if self.gaia_astrometry is None:
            self.load_gaia_astrometry()
        if self.did_gaia_astrometry_binning and not force:
            print('Binning already done')
            return
        elif self.did_gaia_astrometry_binning and force:
            self.gaia_astrometry = epoch_astrometry_binning_nss(
                self.raw_gaia_astrometry)
            # self.gaia_astrometry = gaia_astrometry_binning(
            #     self.raw_gaia_astrometry)
            return
        self.raw_gaia_astrometry = self.gaia_astrometry.copy()
        self.gaia_astrometry = epoch_astrometry_binning_nss(
            self.gaia_astrometry)
        # self.gaia_astrometry = gaia_astrometry_binning(self.gaia_astrometry)
        self.did_gaia_astrometry_binning = True
        return

    def get_hip_gaia_data(self):
        from astroquery.vizier import Vizier

        if getattr(self, "_hip_vizier", None) is None:
            v = Vizier(
                columns=["HIP", "RArad", "DErad"],
                vizier_server="vizier.cfa.harvard.edu"
            )
            self._hip_vizier = v.query_constraints(
                catalog="I/311/hip2",
                HIP=int(self.hip_id)
            )[0]

        hip_ref = (
            float(self._hip_vizier["RArad"][0]),
            float(self._hip_vizier["DErad"][0]),
        )

        gaia_ref = (
            float(self.raw_gaia_astrometry["ra0"].iloc[0]),
            float(self.raw_gaia_astrometry["dec0"].iloc[0]),
        )

        return dict(
            hip=self.hip_astrometry,
            gaia=self.gaia_astrometry,
            hip_ref=hip_ref,
            gaia_ref=gaia_ref,
        )

    @property
    def rv(self):
        return self.rv_data.rv if self.rv_data is not None else None

    @property
    def rv_err(self):
        return self.rv_data.rv_err if self.rv_data is not None else None

    @property
    def raw_f(self):
        return self.rv_data.file_rootname if 'file_rootname' in self.rv_data.columns else None

    @property
    def t(self):
        return self.rv_data.rjd if self.rv_data is not None else None

    @property
    def ins(self):
        return self.rv_data.instrument_name if self.rv_data is not None else None

    @property
    def n_points(self):
        return len(self.rv_data) if self.rv_data is not None else 0

    @property
    def n_points_by_ins(self):
        if self.rv_data is None:
            return None
        n_points_dict = {}
        for ins in self.rv_data.instrument_name.unique():
            ins_mask = self.rv_data.instrument_name == ins
            n_points_dict[ins] = np.sum(ins_mask)
        return n_points_dict

    @property
    def rms(self):
        return np.std(self.rv) if self.rv_data is not None else None

    @property
    def mad(self):
        if self.rv_data is None:
            return None
        median = np.median(self.rv)
        mad = np.median(np.abs(self.rv - median))
        return mad

    @property
    def mad_by_ins(self):
        if self.rv_data is None:
            return None
        mad_dict = {}
        for ins in self.rv_data.instrument_name.unique():
            ins_mask = self.rv_data.instrument_name == ins
            median = np.median(self.rv[ins_mask])
            mad = np.median(np.abs(self.rv[ins_mask] - median))
            mad_dict[ins] = mad
        return mad_dict

    @property
    def hip_astrometry(self):
        if self._hip_astrometry is None:
            self.load_hip_astrometry()
        return self._hip_astrometry

    @property
    def rms_by_ins(self):
        if self.rv_data is None:
            return None
        rms_dict = {}
        for ins in self.rv_data.instrument_name.unique():
            ins_mask = self.rv_data.instrument_name == ins
            rms_dict[ins] = np.std(self.rv[ins_mask])
        return rms_dict

    @property
    def tspan(self):
        return self.t.max() - self.t.min() if self.rv_data is not None else None

    @property
    def mean(self):
        return np.mean(self.rv) if self.rv_data is not None else None

    @property
    def wmean(self):
        return weighted_mean(self.rv, self.rv_err)[0] if self.rv_data is not None else None

    @property
    def median(self):
        return np.median(self.rv) if self.rv_data is not None else None

    @property
    def ids(self):
        if self._ids is None:
            self.load_ids()
        return self._ids

    @property
    def gaia_id(self):
        if self._ids is None:
            self.load_ids()
        id = [c.replace('Gaia DR3 ', "")
              for c in self._ids if c.startswith('Gaia DR3')][0]

        return int(id) if len(id) > 0 else None

    @property
    def hip_id(self):
        return next(
            (int(x.split()[1]) for x in self.ids
             if x.startswith("HIP ")),
            None
        )

    @property
    def tic_id(self):
        if self._ids is None:
            self.load_ids()
        id = [c.replace('TIC ', "")
              for c in self._ids if c.startswith('TIC')][0]

        return int(id) if len(id) > 0 else None

    @property
    def avlb_lightcurves(self):
        from glob import glob
        if not hasattr(self, 'lc_dir'):
            print(
                "[WARN] No lc_dir specified, using data/ by default. You can set it using the set_lc_dir method.")
            self.lc_dir = 'data/'
        lcs = glob(f"{self.lc_dir}/{self.name.replace(' ', '')}/*.fits")
        return lcs

    @cached_property
    def gaia_dr4_id(self):
        from .gaia import query_gaia_dr4_id
        return query_gaia_dr4_id(self.gaia_id)

    def _load_gaia_epoch(self, attr, product, force=False, max_retries=10):
        from .gaia import download_gaia_epoch
        if getattr(self, attr, None) is None or force:
            try_no = 0
            while try_no < max_retries:
                try:
                    setattr(self, attr, download_gaia_epoch(
                        self.gaia_dr4_id, product))
                    break
                except Exception as e:
                    try_no += 1
                    print(e)
                    print(f"Attempt {try_no} failed, retrying..")
        return getattr(self, attr)

    def load_gaia_astrometry(self, force=False, max_retries=10, from_offline=True, full_columns=False, use_nss_tools=True):
        if use_nss_tools:
            from .gaia import epoch_astrometry_binning_nss
            if from_offline:
                from .gaia import load_astrometry_offline
                self.gaia_astrometry = load_astrometry_offline(
                    self.gaia_id, full_columns=True
                )
                self.did_gaia_astrometry_binning = False
                if len(self.gaia_astrometry) == 0:
                    print('Offline data was empty')
                    self._load_gaia_epoch(
                        "gaia_astrometry", "EPOCH_ASTROMETRY", force=True)
            else:
                self.gaia_astrometry = self._load_gaia_epoch(
                    "gaia_astrometry", "EPOCH_ASTROMETRY", force=force)
            self.raw_gaia_astrometry = self.gaia_astrometry.copy()
            self.gaia_astrometry = epoch_astrometry_binning_nss(
                self.gaia_astrometry)
            self.did_gaia_astrometry_binning = True
            return self.gaia_astrometry

        if from_offline:
            from .gaia import load_astrometry_offline
            self.gaia_astrometry = load_astrometry_offline(
                self.gaia_id, full_columns=True
            )
            self.did_gaia_astrometry_binning = False
            if len(self.gaia_astrometry) == 0:
                print('Offline data was empty')
                return self._load_gaia_epoch("gaia_astrometry", "EPOCH_ASTROMETRY", force=True)
            return self.gaia_astrometry
        return self._load_gaia_epoch("gaia_astrometry", "EPOCH_ASTROMETRY", force=force)

    def load_gaia_rv(self, double_lined=False, include_in_rvs=True, force=False, max_retries=10):
        if double_lined:
            return self._load_gaia_epoch("gaia_rv_sb2", "EPOCH_PARAMETERS_RVS_DOUBLE", force=force, max_retries=max_retries)
        rvs = self._load_gaia_epoch(
            "gaia_rv", "EPOCH_PARAMETERS_RVS_SINGLE", force=force, max_retries=max_retries)
        keep = np.ma.filled(
            rvs["rv_validity_flag"]
            & np.isfinite(rvs["obs_time_rv"])
            & np.isfinite(rvs["radial_velocity"])
            & np.isfinite(rvs["radial_velocity_error"])
            & (rvs["radial_velocity_error"] > 0),
            False,
        )
        print(f"Removing {keep}")
        rv_clean = rvs[keep]
        if include_in_rvs:
            from astropy.time import Time
            df = rvs.to_pandas().copy()
            t = Time(2_455_197.5 +
                     df["obs_time_rv"], format="jd", scale="tcb")
            gaia_rjd = t.tdb.jd - 2_400_000.0

            df['rjd'] = gaia_rjd
            df['instrument_name'] = 'gaia'
            df['rv'] = df['radial_velocity']*1000
            df['rv_err'] = df['radial_velocity_error']*1000
            df['drs_id'] = 'gaia'
            df = df[['rjd', 'instrument_name', 'rv', 'rv_err', 'drs_id']]

            self.rv_data = pd.concat([self.rv_data, df])
            self.rv_data = self.rv_data.sort_values(by='rjd')
        return rvs

    def load_gaia_photometry(self, force=False, max_retries=10):
        return self._load_gaia_epoch("gaia_photometry", "EPOCH_PHOTOMETRY", force=force, max_retries=max_retries)
