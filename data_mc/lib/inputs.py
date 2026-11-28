"""Inputs of the data / MC comparison: paths, data entries (applied calibration + preselection variables), MC slices, true bucket b.

- `set_paths`: every input path (notebook Setup cell, from `config.py`); outputs under `OUT`
- `data_entries`: the Sec. 6 applied calibration (`calibration/lib` (its `load_raw_df` + `apply_to_tree` on its calibration CSV) joined by entry key
  to the preselection and bias correction variables read from the same ntuple; cached per run (`OUT/run{1,2}/data_entries.pkl`)
- `mc_slices`: MC slices with a corrected flash from the module ntuple, truth match, the true ν time legs and the bias correction variables
- `true_bucket`: b per segment from the Sec. 7 output `true_bucket_density.npz`; `true_bucket_variants`: b of its error variants (MC error band)
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import uproot

from common.io import md5

ROOT = str(Path(__file__).resolve().parents[1])
CALIB_LIB = str(Path(__file__).resolve().parents[2] / 'calibration' / 'lib')   # Sec. 6 lib: applies the calibration
TREE = 'timingcalib/timingCalibTree'
KEY = ['run', 'subrun', 'event', 'slice_id']               # entry key (as calibration/lib `SLICE_KEY`)
PRESEL_COLS = ['nu_score', 'bfm_score', 'nu_vtx_x', 'nu_vtx_y', 'nu_vtx_z']   # preselection variables (`steps.preselection`)
CORR_COLS = ['particle_prop_time_ns', 'photon_prop_time_ns', 'bfm_flash_pes', 'bfm_flash_center_y', 'bfm_flash_center_z', 'bfm_flash_width_y',
             'bfm_flash_width_z', 'bfm_charge_total', 'bfm_charge_center_x', 'bfm_charge_width_x', 'flash_tpc']   # bias correction variables (`bias_correction.RAW`)
PLOT_COLS = ['bfm_charge_center_y', 'bfm_charge_center_z', 'bfm_charge_width_y', 'bfm_charge_width_z', 'bfm_chi2']   # distributions only, not in the correction (`bias_correction.RAW_PLOT`; + `bfm_score` of `PRESEL_COLS`)
RWM_MAX_UINT64 = np.iinfo(np.uint64).max

NTUPLE = {1: None, 2: None}     # data ntuple per run
CALIB_CSV = {1: None, 2: None}  # calibration CSV per run (Sec. 6 output)
TRUE_BUCKET = None              # Sec. 7 output `true_bucket_density.npz`
TRUE_BUCKET_VARIANTS = None     # Sec. 7 output `true_bucket_variants.npz` (b of the error variants)
MC_TREE = None                  # MC module ntuple
OUT = f'{ROOT}/output'
FIGURES = f'{OUT}/figures'


def _need(p, what):
    if not p or not os.path.exists(p):
        raise FileNotFoundError(f'{what} not found: {p!r} -- set it in config.py')
    return os.path.abspath(p)


def set_paths(ntuple, calib_csv, true_bucket, mc_tree, out=None, true_bucket_variants=None):
    """Input paths (any readable path, local or Fermilab; never written to) and output folder (default `<section>/output`; creates
    `out/run1`, `out/run2`, `out/figures`); `true_bucket` None: data and MC only (the s² tune of `true_bucket/`)."""
    global TRUE_BUCKET, TRUE_BUCKET_VARIANTS, MC_TREE, OUT, FIGURES
    for run in (1, 2):
        NTUPLE[run] = _need(ntuple[run], f'Run {run} ntuple')
        CALIB_CSV[run] = _need(calib_csv[run], f'Run {run} calibration CSV')
    TRUE_BUCKET = _need(true_bucket, 'true bucket density') if true_bucket else None
    TRUE_BUCKET_VARIANTS = _need(true_bucket_variants, 'true bucket variants') if true_bucket else None
    MC_TREE = _need(mc_tree, 'MC ntuple')
    OUT = os.path.abspath(out) if out else OUT
    FIGURES = f'{OUT}/figures'
    for d in (f'{OUT}/run1', f'{OUT}/run2', FIGURES):
        os.makedirs(d, exist_ok=True)
    if CALIB_LIB not in sys.path:
        sys.path.append(CALIB_LIB)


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


def true_bucket(run, seg):
    """b of the segment from `TRUE_BUCKET`: (tt [ns, from the mode], ff normalised to 1, P [ns])."""
    with np.load(TRUE_BUCKET) as z:
        return z[f'{run}|{seg}|tt'], z[f'{run}|{seg}|ff'], float(z[f'{run}|{seg}|P'])


def true_bucket_variants(run, seg):
    """b of the true bucket error variants of the segment (Sec. 7 `errors.ipynb`, `TRUE_BUCKET_VARIANTS`), all on one grid tt (mode of the
    reference at 0): dict(tt, ref, var [variant, tt], var_group (error group per variant), boot [resample, tt], slc [time slice, tt], slc_frac)."""
    with np.load(TRUE_BUCKET_VARIANTS) as z:
        return {n: z[f'{run}|{seg}|{n}'] for n in ('tt', 'ref', 'var', 'var_group', 'boot', 'slc', 'slc_frac')}
