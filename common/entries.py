"""Entries of a data ntuple (TimingCalibAna `timingCalibTree`, one row per ν-candidate slice): the one ntuple reader of the sections, with one column
cache per run shared by the calibration (`calibration/`), the s² tune (`true_bucket/`) and the Data/MC comparison (`data_mc/`).

- Entry = slice with a corrected flash (`corr_flash_status` 0) and a valid RWM timestamp (`tdc_rwm_ns` ≠ 0, ≠ max uint64), first row per `KEY`
- `load`: requested `COLUMNS` of the entries + `uncalib_time_ns` (time at the detector front face, the time the calibration corrects) + `ts` (event time)
- `T_reco`: the one formula of the time at the detector front face, flash time − ν time of flight (data: `uncalib_time_ns`; MC: `samples`)
- Cache: `<folder>/run<N>/entries.npz` (one uncompressed array per `COLUMNS` branch, read per column) + `entries.json` (`common.io.file_stamp` of the
  ntuple + columns); rebuilt when the stamp differs; after editing this module, delete the cache (section READMEs, Reruns)
"""
import os

import numpy as np
import pandas as pd
import uproot

from common.io import RWM_MAX_UINT64, TREE, atomic, clear_stamp, file_stamp, stamp_matches, write_stamp

KEY = ['run', 'subrun', 'event', 'slice_id']                                             # entry key

CALIB_COLS = ['opflash_t0_corrected_ns', 'nu_tof_charge_ns', 'tdc_rwm_ns']               # calibration: flash time, ν time of flight, RWM timestamp

PRESEL_COLS = ['nu_score', 'bfm_score', 'nu_vtx_x', 'nu_vtx_y', 'nu_vtx_z']             # preselection variables (`samples.preselection`)

CORR_COLS = ['particle_prop_time_ns', 'photon_prop_time_ns', 'bfm_flash_pes', 'bfm_flash_center_y', 'bfm_flash_center_z', 'bfm_flash_width_y',
             'bfm_flash_width_z', 'bfm_charge_total', 'bfm_charge_center_x', 'bfm_charge_width_x', 'flash_tpc']   # bias correction variables (`bias_correction.RAW` not in `PRESEL_COLS`, + flash_tpc)

PLOT_COLS = ['bfm_charge_center_y', 'bfm_charge_center_z', 'bfm_charge_width_y', 'bfm_charge_width_z', 'bfm_chi2']   # distributions only, not in the correction (`bias_correction.RAW_PLOT`; + `bfm_score` of `PRESEL_COLS`)

COLUMNS = KEY + CALIB_COLS + PRESEL_COLS + CORR_COLS + PLOT_COLS                          # cached branches


def T_reco(df):
    """Time at the detector front face [ns] (reco time T): `opflash_t0_corrected_ns` − `nu_tof_charge_ns` (OpFlashT0Corrected − NuToFCharge)."""
    return (df['opflash_t0_corrected_ns'] - df['nu_tof_charge_ns']).values


def good(a):
    """Entry flag per ntuple row: corrected flash and valid RWM timestamp."""
    return ((a['corr_flash_status'] == 0) & (a['tdc_rwm_ns'] != 0) & (a['tdc_rwm_ns'] != RWM_MAX_UINT64)).values


def _stamp(ntuple):
    return dict(ntuple=file_stamp(ntuple), columns=COLUMNS)


def _build(ntuple, path, step_size='200 MB'):
    # `COLUMNS` of the entries of `ntuple` → npz at `path` (index under '_index'), then its stamp
    clear_stamp(path[:-4] + '.json')
    tree = uproot.open(ntuple)[TREE]
    missing = [c for c in COLUMNS + ['corr_flash_status'] if c not in tree.keys()]
    if missing:
        raise KeyError(f'{ntuple}: branches missing {missing} (TimingCalibAna ntuple needed)')
    parts = [a.loc[good(a), COLUMNS] for a in tree.iterate(COLUMNS + ['corr_flash_status'], library='pd', step_size=step_size)]
    df = pd.concat(parts).drop_duplicates(KEY)
    with atomic(path) as tmp:
        np.savez(tmp, _index=df.index.values, **{c: df[c].values for c in COLUMNS})
    write_stamp(path[:-4] + '.json', _stamp(ntuple))


def load(ntuple, columns, folder, run):
    """Entries of the run's ntuple: `columns` (of `COLUMNS`) + `uncalib_time_ns` = flash time − ν time of flight + `ts` = RWM timestamp; from the run's
    cache in `folder` (built on first use, ~1 min per run)."""
    bad = [c for c in columns if c not in COLUMNS]
    if bad:
        raise KeyError(f'not cached branches: {bad} -- add them to common/entries.py COLUMNS')
    os.makedirs(f'{folder}/run{run}', exist_ok=True)
    path = f'{folder}/run{run}/entries.npz'
    if not (os.path.exists(path) and stamp_matches(path[:-4] + '.json', _stamp(ntuple))):
        _build(ntuple, path)
    need = list(dict.fromkeys(list(columns) + CALIB_COLS))
    with np.load(path) as z:
        df = pd.DataFrame({c: z[c] for c in need}, index=z['_index'])
    df['uncalib_time_ns'] = T_reco(df)
    df['ts'] = pd.to_datetime(df['tdc_rwm_ns'], unit='ns')
    return df[list(columns) + ['uncalib_time_ns', 'ts']]
