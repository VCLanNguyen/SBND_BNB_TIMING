"""SBND data and MC samples shared by the s² tune (`true_bucket/`) and the Data/MC comparison (`data_mc/`): ntuple loading with the
calibration of `calibration/` applied, preselection, MC slices, Steps C1 and C2 (tech note Sec. "How to Prepare Data and MC").

- `set_paths`: ntuples, calibration CSVs, MC ntuple (inputs, never written to), `OUT` = folder of the applied-calibration cache, `ENTRIES` = the
  ntuple entry cache (`common/entries.py`)
- Data: `data_entries` (every entry: the ntuple entries with the applied calibration (`calibration/lib` `apply_to_tree`), the preselection and bias
  correction variables; the applied calibration cached in `OUT/run{1,2}/data_entries.pkl`), `calibration`, `segment_number`, `segment_period`
- MC: `mc_slices` (corrected-flash slices, truth match, true ν time legs, correction variables), `mc_preselected`
- Preselection `preselection`, data spill window `data_core` (81 core buckets), Steps C1 `c1_fit` and C2 `c2_fold`, both in a row `c1_c2`
"""
import os

import numpy as np
import pandas as pd
import uproot
from scipy.optimize import curve_fit

from common import entries, section_libs
from common.entries import CORR_COLS, KEY, PLOT_COLS, PRESEL_COLS, T_reco
from common.fit_primitives import N_CORE_BUCKETS
from common.io import NO_VALUE, TREE, atomic, clear_stamp, file_stamp, md5, stamp_matches, write_stamp
from common.segments import check_registry, period

DATA_NTUPLE = {1: None, 2: None}     # data ntuple per run

CALIB_CSV = {1: None, 2: None}  # calibration CSV per run (`calibration/` output)

MC_NTUPLE = None                  # MC module ntuple
OUT = None                      # applied-calibration cache folder (`set_paths`): OUT/run{1,2}/data_entries.pkl
ENTRIES = None                  # ntuple entry cache folder (`set_paths`, `common/entries.py`)


def need(p, what):
    """Absolute path of the input `p`; FileNotFoundError naming `what` if it is unset or missing."""
    if not p or not os.path.exists(p):
        raise FileNotFoundError(f'{what} not found: {p!r} -- set it in config.py')
    return os.path.abspath(p)


def calib_repo():
    """Calibration modules (`calibration/lib`, put on `sys.path` by `common.section_libs`): (stacking, calib_fit_helpers, {run: registry}); the registries
    checked against `common.segments.SEGMENTS` (`check_registry`)."""
    section_libs.add('calibration')
    import calib_fit_helpers
    import event_timestamps_run1
    import event_timestamps_run2
    import stacking
    regs = {1: event_timestamps_run1, 2: event_timestamps_run2}
    for run, ev in regs.items():
        check_registry(run, ev)
    return stacking, calib_fit_helpers, regs


_CALIB = {}


def calibration(run, include_bad=False):
    """Rows of the run's calibration CSV (`calibration/lib` `load_calibration`; index = CSV row = `calib_chunk`): fitted rows, or every row
    (`include_bad`), read once per file version (path, mtime, size)."""
    k = (run, tuple(file_stamp(CALIB_CSV[run]).values()), include_bad)
    if k not in _CALIB:
        stacking, _, _ = calib_repo()
        _CALIB[k] = stacking.load_calibration(CALIB_CSV[run], include_bad=include_bad)
    return _CALIB[k].copy()


CALIB_OUT = ['calib_chunk', 'calib_status', 'calib_bucket', 'calib_bucket_pos_ns', 'calib_time_ns', 'segment', 'bucket_index']   # applied calibration


def data_entries(run, rebuild=False):
    """Every entry of the run's ntuple (`common.entries`: corrected flash, good RWM timestamp): `KEY`, the applied calibration (`calibration/lib`
    `apply_to_tree`), `PRESEL_COLS` + `CORR_COLS` + `PLOT_COLS`; the applied calibration cached in `OUT/run<run>/data_entries.pkl`, rebuilt when the
    CSV md5 or the ntuple changes.
    - `calib_chunk` (CSV row), `calib_status`, `calib_bucket`, `calib_bucket_pos_ns`, `calib_time_ns` (= entry time − bucket position)
    - `segment` (CSV `segment` of the chunk), `bucket_index` = `calib_bucket` − `window_offset` (core buckets 0 … 80, edge −2, −1 / 81, 82)
    - Raises if the entries per chunk differ from the CSV `entries` (CSV made from another ntuple)
    """
    e = entries.load(DATA_NTUPLE[run], KEY + PRESEL_COLS + CORR_COLS + PLOT_COLS + ['opflash_t0_corrected_ns'], ENTRIES, run)
    p = f'{OUT}/run{run}/data_entries.pkl'
    stamp = dict(csv_md5=md5(CALIB_CSV[run]), ntuple=file_stamp(DATA_NTUPLE[run]), n=len(e))
    if rebuild or not (os.path.exists(p) and stamp_matches(p[:-4] + '.json', stamp)):
        clear_stamp(p[:-4] + '.json')
        stacking, _, _ = calib_repo()
        db = calibration(run, include_bad=True)
        a = stacking.apply_to_tree(e[['run', 'ts', 'uncalib_time_ns', 'opflash_t0_corrected_ns']], db)
        n = pd.Series(a['calib_chunk'].values).value_counts().reindex(db.index, fill_value=0)
        bad = n.index[n.values != db['entries'].values]
        if len(bad):
            raise ValueError(f'{CALIB_CSV[run]}: entries per time chunk differ from the ntuple {DATA_NTUPLE[run]} in {len(bad)} chunks (first: CSV row {bad[0]}) '
                             '-- calibration CSV made from another ntuple: rerun calibration/calibration.ipynb')
        ok = a['calib_chunk'].values >= 0
        a['segment'] = pd.array(np.where(ok, db['segment'].reindex(a['calib_chunk']).values, pd.NA), dtype='Int64')
        a['bucket_index'] = a['calib_bucket'] - np.where(ok, db['window_offset'].astype('float64').reindex(a['calib_chunk']).values, np.nan)
        with atomic(p) as tmp:
            a[CALIB_OUT].reset_index(drop=True).to_pickle(tmp)
        write_stamp(p[:-4] + '.json', stamp)
    c = pd.read_pickle(p)
    d = e[KEY].reset_index(drop=True)
    for col in CALIB_OUT[:5]:
        d[col] = c[col].values
    for col in PRESEL_COLS + CORR_COLS + PLOT_COLS:
        d[col] = e[col].values
    for col in CALIB_OUT[5:]:
        d[col] = c[col].values
    return d


def segment_number(run, seg):
    """Segment name → CSV `segment` number (`calibration/lib` registry)."""
    return calib_repo()[2][run].SEGMENT_NUMBER[seg]


def segment_period(run, seg):
    """Data period P of the segment [ns]: `common.segments.period` of all its calibrated time chunks (the s² tune uses its AD-matched chunks only)."""
    db = calibration(run)
    sel = db[(db['segment'] == segment_number(run, seg)).fillna(False).values]
    if not len(sel):
        raise ValueError(f'Run {run} {seg}: no fitted time chunk in {CALIB_CSV[run]}')
    return period(sel)


MC_COLS = list(dict.fromkeys(KEY + ['corr_flash_status', 'tmatch_index', 'tmatch_cosmic_frac', 'opflash_t0_corrected_ns', 'nu_tof_charge_ns',
                             'true_nu_time_ns', 'mc_time_offset_ns', 'true_nu_vtx_z'] + PRESEL_COLS + CORR_COLS + PLOT_COLS))


def mc_slices():
    """MC slices with a corrected flash (`corr_flash_status` 0, as the data), first row per `KEY` (as the data): `MC_COLS`, `matched` = valid truth
    match (`tmatch_index` ≥ 0; truth columns valid only there); no offset is added to the unmatched slices."""
    m = uproot.open(MC_NTUPLE)[TREE].arrays(MC_COLS, library='pd')
    m = m[m['corr_flash_status'] == 0].drop(columns='corr_flash_status').drop_duplicates(KEY).reset_index(drop=True)
    m['matched'] = m['tmatch_index'] >= 0
    return m


def set_paths(ntuple, calib_csv, mc_tree, out, entries):
    """Input paths (files on a POSIX path: local disk or a mounted Fermilab area; never written to), `out` = applied-calibration cache folder
    (creates `out/run1`, `out/run2`), `entries` = ntuple entry cache folder (`config.out('entries')`)."""
    global MC_NTUPLE, OUT, ENTRIES
    for run in (1, 2):
        DATA_NTUPLE[run] = need(ntuple[run], f'Run {run} ntuple')
        CALIB_CSV[run] = need(calib_csv[run], f'Run {run} calibration CSV')
    MC_NTUPLE = need(mc_tree, 'MC ntuple')
    OUT, ENTRIES = os.path.abspath(out), os.path.abspath(entries)
    for d in (f'{OUT}/run1', f'{OUT}/run2'):
        os.makedirs(d, exist_ok=True)


PRESELECTION = dict(nu_score=0.5, bfm_score=0.02)          # > value

AV = dict(x=200.0, y=200.0, z=(0.0, 500.0))                # active volume [cm]: |x| < x, |y| < y, z inside (reco vertex)

MC_P = 18.936                                              # MC generator bucket spacing [ns]

C_CM_PER_NS = 29.9792458

CORE_N = 2.5                                               # core window ± this × σ (one home): Step C1 fit, s² tune, bias-correction x0 window, Data/MC fine-bin core, segment stack fit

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
    u = mc[~mc['matched'].values & (mc['opflash_t0_corrected_ns'].values > NO_VALUE)].reset_index(drop=True)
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


def c1_c2(t, P, ref=0.0):
    """Steps C1 + C2: t − fitted C1 mean (`c1_fit` from `ref`), folded at P (`c2_fold`)."""
    return c2_fold(t - c1_fit(t, P, ref=ref)['mu'], P)


def mc_peak(t, w=0.25):
    """Mode of t in w-ns bins around its median (start of the MC C1 fit)."""
    e = np.arange(np.median(t) - 20, np.median(t) + 20 + w / 2, w)
    return e[np.argmax(np.histogram(t, e)[0])] + w / 2
