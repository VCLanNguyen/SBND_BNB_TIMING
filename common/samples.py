"""SBND data and MC samples shared by the s² tune (`true_bucket/`) and the Data/MC comparison (`data_mc/`): ntuple loading with the Sec. 6
calibration applied, preselection, MC slices, Steps C1 and C2 (tech note Sec. "How to Prepare Data and MC").

- `set_paths`: ntuples, calibration CSVs, MC ntuple (inputs, never written to), `OUT` = folder of the data entry cache
- Data: `data_entries` (every entry: applied calibration (`calibration/lib` `load_raw_df` + `apply_to_tree`) joined by entry key to the preselection
  and bias correction variables; cached in `OUT/run{1,2}/data_entries.pkl`), `calibration`, `segment_number`, `segment_period`
- MC: `mc_slices` (corrected-flash slices, truth match, true ν time legs, correction variables), `mc_preselected`
- Preselection `preselection`, data spill window `data_core` (81 core buckets), Steps C1 `c1_fit` and C2 `c2_fold`
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import uproot
from scipy.optimize import curve_fit

from common.io import md5

CALIB_LIB = str(Path(__file__).resolve().parents[1] / 'calibration' / 'lib')   # Sec. 6 lib: applies the calibration

TREE = 'timingcalib/timingCalibTree'

KEY = ['run', 'subrun', 'event', 'slice_id']               # entry key (as calibration/lib `SLICE_KEY`)

PRESEL_COLS = ['nu_score', 'bfm_score', 'nu_vtx_x', 'nu_vtx_y', 'nu_vtx_z']   # preselection variables (`steps.preselection`)

CORR_COLS = ['particle_prop_time_ns', 'photon_prop_time_ns', 'bfm_flash_pes', 'bfm_flash_center_y', 'bfm_flash_center_z', 'bfm_flash_width_y',
             'bfm_flash_width_z', 'bfm_charge_total', 'bfm_charge_center_x', 'bfm_charge_width_x', 'flash_tpc']   # bias correction variables (`bias_correction.RAW`)

PLOT_COLS = ['bfm_charge_center_y', 'bfm_charge_center_z', 'bfm_charge_width_y', 'bfm_charge_width_z', 'bfm_chi2']   # distributions only, not in the correction (`bias_correction.RAW_PLOT`; + `bfm_score` of `PRESEL_COLS`)

RWM_MAX_UINT64 = np.iinfo(np.uint64).max

NTUPLE = {1: None, 2: None}     # data ntuple per run

CALIB_CSV = {1: None, 2: None}  # calibration CSV per run (Sec. 6 output)

MC_TREE = None                  # MC module ntuple
OUT = None                      # data entry cache folder (`set_paths`): OUT/run{1,2}/data_entries.pkl


def _need(p, what):
    if not p or not os.path.exists(p):
        raise FileNotFoundError(f'{what} not found: {p!r} -- set it in config.py')
    return os.path.abspath(p)


def calib_repo():
    """Sec. 6 calibration modules (`calibration/lib`): (stacking, calib_fit_helpers, {run: registry})."""
    import calib_fit_helpers
    import event_timestamps_run1
    import event_timestamps_run2
    import stacking
    return stacking, calib_fit_helpers, {1: event_timestamps_run1, 2: event_timestamps_run2}


_CALIB = {}


def calibration(run):
    """Fitted rows of the run's calibration CSV (`calibration/lib` `load_calibration`; row = `calib_chunk`), read once per path."""
    if (run, CALIB_CSV[run]) not in _CALIB:
        stacking, _, _ = calib_repo()
        _CALIB[(run, CALIB_CSV[run])] = stacking.load_calibration(CALIB_CSV[run])
    return _CALIB[(run, CALIB_CSV[run])].copy()


def _entry_vars(run):
    # entry key + `PRESEL_COLS` + `CORR_COLS` + `PLOT_COLS` from the ntuple, same entries as `load_raw_df` (corrected flash, good RWM timestamp, first row per key)
    parts = []
    cols = KEY + PRESEL_COLS + CORR_COLS + PLOT_COLS + ['corr_flash_status', 'tdc_rwm_ns']
    for a in uproot.open(NTUPLE[run])[TREE].iterate(cols, library='pd', step_size='200 MB'):
        keep = (a['corr_flash_status'] == 0) & (a['tdc_rwm_ns'] != 0) & (a['tdc_rwm_ns'] != RWM_MAX_UINT64)
        parts.append(a.loc[keep, KEY + PRESEL_COLS + CORR_COLS + PLOT_COLS])
    return pd.concat(parts, ignore_index=True).drop_duplicates(KEY)


def _read_json(p):
    with open(p) as f:
        return json.load(f)


def data_entries(run, rebuild=False):
    """Every entry of the run's ntuple with a corrected flash and a good RWM timestamp: applied calibration (`calibration/lib`
    `apply_to_tree`) + `PRESEL_COLS` + `CORR_COLS` + `PLOT_COLS`, joined by `KEY`; cached in `OUT/run<run>/data_entries.pkl`, rebuilt when the CSV md5, the
    ntuple mtime or the columns change.
    - `calib_chunk` (row of `calibration`), `calib_status`, `calib_bucket`, `calib_bucket_pos_ns`, `calib_time_ns` (= entry time − bucket position)
    - `segment` (CSV `segment` of the chunk), `bucket_index` = `calib_bucket` − `window_offset` (core buckets 0 … 80, edge −2, −1 / 81, 82)
    """
    p, ps = f'{OUT}/run{run}/data_entries.pkl', f'{OUT}/run{run}/data_entries.json'
    stamp = dict(csv_md5=md5(CALIB_CSV[run]), ntuple=NTUPLE[run], ntuple_mtime=os.path.getmtime(NTUPLE[run]), columns=PRESEL_COLS + CORR_COLS + PLOT_COLS)
    if not rebuild and os.path.exists(p) and os.path.exists(ps) and _read_json(ps) == stamp:
        return pd.read_pickle(p)
    stacking, cfh, _ = calib_repo()
    db = calibration(run)
    a = stacking.apply_to_tree(cfh.load_raw_df(NTUPLE[run], columns=cfh.RAW_COLUMNS), db)
    a = a[KEY + ['calib_chunk', 'calib_status', 'calib_bucket', 'calib_pos', 'calib_resid']].rename(
        columns={'calib_pos': 'calib_bucket_pos_ns', 'calib_resid': 'calib_time_ns'})
    v = _entry_vars(run)
    d = a.merge(v, on=KEY, how='left', validate='one_to_one', indicator=True)
    assert (d.pop('_merge') == 'both').all(), 'entry of the applied calibration without entry variables'
    ok = d['calib_chunk'].values >= 0
    d['segment'] = pd.array(np.where(ok, db['segment'].reindex(d['calib_chunk']).values, pd.NA), dtype='Int64')
    d['bucket_index'] = d['calib_bucket'] - np.where(ok, db['window_offset'].reindex(d['calib_chunk']).values, np.nan)
    d.reset_index(drop=True).to_pickle(p)
    with open(ps, 'w') as f:
        json.dump(stamp, f)
    return d


def segment_number(run, seg):
    """Segment name → CSV `segment` number (`calibration/lib` registry)."""
    return calib_repo()[2][run].SEGMENT_NUMBER[seg]


def segment_period(run, seg):
    """Data period P of the segment [ns]: median `period` of its calibrated time chunks (CSV constants Yes)."""
    db = calibration(run)
    return float(db.loc[(db['segment'] == segment_number(run, seg)) & (db['constants'] == 'Yes'), 'period'].median())


MC_COLS = list(dict.fromkeys(['corr_flash_status', 'tmatch_index', 'tmatch_cosmic_frac', 'opflash_t0_corrected_ns', 'nu_tof_charge_ns',
                             'true_nu_time_ns', 'mc_time_offset_ns', 'true_nu_vtx_z'] + PRESEL_COLS + CORR_COLS + PLOT_COLS))


def mc_slices():
    """MC slices with a corrected flash (`corr_flash_status` 0, as the data): `MC_COLS`, `matched` = valid truth match (`tmatch_index` ≥ 0;
    truth columns valid only there); no offset is added to the unmatched slices."""
    m = uproot.open(MC_TREE)[TREE].arrays(MC_COLS, library='pd')
    m = m[m['corr_flash_status'] == 0].drop(columns='corr_flash_status').reset_index(drop=True)
    m['matched'] = m['tmatch_index'] >= 0
    return m


def set_paths(ntuple, calib_csv, mc_tree, out):
    """Input paths (any readable path, local or Fermilab; never written to), `out` = data entry cache folder (creates `out/run1`, `out/run2`);
    adds `calibration/lib` (Sec. 6) to `sys.path`."""
    global MC_TREE, OUT
    for run in (1, 2):
        NTUPLE[run] = _need(ntuple[run], f'Run {run} ntuple')
        CALIB_CSV[run] = _need(calib_csv[run], f'Run {run} calibration CSV')
    MC_TREE = _need(mc_tree, 'MC ntuple')
    OUT = os.path.abspath(out)
    for d in (f'{OUT}/run1', f'{OUT}/run2'):
        os.makedirs(d, exist_ok=True)
    if CALIB_LIB not in sys.path:
        sys.path.append(CALIB_LIB)


PRESELECTION = dict(nu_score=0.5, bfm_score=0.02)          # > value

AV = dict(x=200.0, y=200.0, z=(0.0, 500.0))                # active volume [cm]: |x| < x, |y| < y, z inside (reco vertex)

N_CORE_BUCKETS = 81                                        # core buckets k = 0 … 80 per spill

MC_P = 18.936                                              # MC generator bucket spacing [ns]

C_CM_PER_NS = 29.9792458

CORE_N = 2.5                                               # C1 fit window ± this × σ

BIN_W = 0.5                                                # C1 fit bins ≈ this [ns], whole number per P


def preselection(s):
    """Pass flag per slice: ν score, BFM score, reco vertex in `AV`."""
    return ((s['nu_score'] > PRESELECTION['nu_score']).values & (s['bfm_score'] > PRESELECTION['bfm_score']).values
            & (s['nu_vtx_x'].abs() < AV['x']).values & (s['nu_vtx_y'].abs() < AV['y']).values
            & (s['nu_vtx_z'] > AV['z'][0]).values & (s['nu_vtx_z'] < AV['z'][1]).values)


def data_core(d, seg_number):
    """Data entries of the segment inside the spill window of the 81 core buckets (in spill, bucket index 0 … 80; edge buckets left out)."""
    b = d['bucket_index'].values
    return ((d['segment'] == seg_number).fillna(False).values & (d['calib_status'] == 'in_spill').values
            & (b >= 0) & (b < N_CORE_BUCKETS))


def T_reco(s):
    """Reco time T at the TPC front face [ns]: OpFlashT0Corrected − NuToFCharge."""
    return (s['opflash_t0_corrected_ns'] - s['nu_tof_charge_ns']).values


def t_proton(s):
    """True proton time t_b of truth-matched slices [ns]: true ν time − `mc_time_offset_ns` − z_true / c (no `gen2vtx` in the MC tree)."""
    return (s['true_nu_time_ns'] - s['mc_time_offset_ns'] - s['true_nu_vtx_z'] / C_CM_PER_NS).values


def mc_spill(matched):
    """Generator spill of the truth-matched slices (all, before the preselection) → (comb phase c, lo, hi): window of T from the first − P/2
    to the last + P/2 generator bucket (spacing `MC_P`), shifted by median(T − t_b)."""
    t_p = t_proton(matched)
    c = np.angle(np.mean(np.exp(2j * np.pi * t_p / MC_P))) * MC_P / (2 * np.pi)
    n = np.round((t_p - c) / MC_P)
    lo, hi = c + np.median(T_reco(matched) - t_p) + MC_P * (np.array([n.min(), n.max()]) + [-0.5, 0.5])
    return c, lo, hi


def mc_preselected(mc):
    """Preselected MC slices in the generator spill → (truth-matched, unmatched, comb phase c); unmatched: corrected flash time set."""
    m = mc[mc['matched'].values].reset_index(drop=True)
    c, lo, hi = mc_spill(m)
    u = mc[~mc['matched'].values & (mc['opflash_t0_corrected_ns'].values > -9000)].reset_index(drop=True)
    sel = lambda s: s[preselection(s) & (T_reco(s) >= lo) & (T_reco(s) < hi)].reset_index(drop=True)
    return sel(m), sel(u), c


def c2_fold(t, P):
    """C2: t modulo P into [−P/2, P/2)."""
    return (t + P / 2) % P - P / 2


def fit_bins(P):
    """C1 fit bins on [−P/2, P/2]: ≈ `BIN_W` ns, whole number per P → edges."""
    return np.linspace(-P / 2, P / 2, int(round(P / BIN_W)) + 1)


def c1_fit(t, P, ref=0.0, n_iter=5):
    """C1: Gaussian + flat fitted inside ± `CORE_N` σ of the peak, iterated from the mean ref (σ start 1.5 ns), on t − ref folded at P →
    dict(mu = fitted mean, s, a, b (amplitude, flat per bin), N, w (bin width), edges)."""
    e = fit_bins(P)
    x = (e[:-1] + e[1:]) / 2
    n = np.histogram(c2_fold(t - ref, P), e)[0].astype(float)
    x0, s = 0.0, 1.5
    for _ in range(n_iter):
        m = np.abs(x - x0) < CORE_N * s
        (a, x0, s, b), _ = curve_fit(lambda t_, a_, mu, sg, b_: a_ * np.exp(-0.5 * ((t_ - mu) / sg) ** 2) + b_, x[m], n[m],
                                     p0=(n.max(), x0, s, 0), sigma=np.sqrt(np.maximum(n[m], 1)))
        s = abs(s)
    return dict(mu=ref + x0, s=s, a=a, b=b, N=len(t), w=e[1] - e[0], edges=e)


def mc_peak(t, w=0.25):
    """Mode of t in w-ns bins around its median (start of the MC C1 fit)."""
    e = np.arange(np.median(t) - 20, np.median(t) + 20 + w / 2, w)
    return e[np.argmax(np.histogram(t, e)[0])] + w / 2
