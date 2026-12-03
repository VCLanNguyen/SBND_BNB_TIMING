"""The calibration CSV and applying it (every section), stacked bunch per segment (figure notebooks).

- `load_calibration`: the one reader of the calibration CSV (`sbnd_fine_calibration.csv`): parsed times / lists, floats exact, skewness `rl_asym`;
  index = CSV row number (= `calib_chunk`)
- `apply_to_tree`: every entry of the ntuple → its CSV row and nearest saved bucket (core + edge), calibrated time to that bucket (as `example_notebook/data_apply_calibration_and_correction.ipynb`)
- `segment_stack_fit`: calibrated times of many chunks stacked → symmetric + asymmetric Gaussian (unweighted)
"""

import ast

import numpy as np
import pandas as pd

from calib_fit_helpers import CALIB_INT_COLS, CALIB_LIST_COLS, gaussian_chi2ndof
from common.io import NO_VALUE
from common.samples import CORE_N
from common.segments import chunk_mask
from common.fit_primitives import asymmetric_gaussian, fit_asym_gaussian, fit_gaussian_windowed

STATUSES = ('in_spill', 'before_spill', 'after_spill', 'skipped_chunk', 'bad_time', 'no_chunk')   # `calib_status` (`example_notebook/data_apply_calibration_and_correction.ipynb` 7. Summary)


def load_calibration(path, include_bad=False):
    """Calibration CSV → DataFrame in time order, index = CSV row number; times / list columns parsed, floats read exactly (round trip).
    - `include_bad=False`: fitted chunks only (empty `skip_reason`); True: every row (`apply_to_tree`)
    - Adds `rl_asym` = σR − σL and `rl_asym_err` (σL, σR errors in quadrature)
    """
    df = pd.read_csv(path, float_precision='round_trip')
    df['start'] = pd.to_datetime(df['start'])
    df['end'] = pd.to_datetime(df['end'])
    df['skip_reason'] = df['skip_reason'].fillna('')
    df['logs'] = df['logs'].fillna('')
    df['segment'] = df['segment'].astype('Int64')
    if not include_bad:
        df = df[df['skip_reason'] == ''].copy()
    for col in CALIB_LIST_COLS:
        df[col] = df[col].apply(ast.literal_eval)
    for col in CALIB_INT_COLS:
        df[col] = df[col].astype('int64' if df[col].notna().all() else 'Int64')
    df['rl_asym'] = df['sigma_r'] - df['sigma_l']
    df['rl_asym_err'] = np.hypot(df['sigma_l_err'], df['sigma_r_err'])
    assert df['start'].is_monotonic_increasing, f'{path}: rows not in time order'
    return df


def all_buckets(row):
    """Core + edge buckets of one calibration CSV row → (bucket numbers, positions), position order, fixed frame (`window_offset`)."""
    core = np.arange(len(row['peak_positions']))
    buckets = np.concatenate([core, row['edge_index']]).astype(int) + int(row['window_offset'])
    pos = np.concatenate([row['peak_positions'], row['edge_positions']])
    o = np.argsort(pos)
    return buckets[o], pos[o]


def assign_entries(t, row):
    """Entry times of one chunk → dict of arrays: status, bucket (number), pos, resid.
    - Spill window = first bucket − P/2 ≤ t < last bucket + P/2; inside: nearest bucket (ties to the earlier), resid = t − pos
    - Outside: 'before_spill' / 'after_spill'; bucket / pos / resid NaN
    """
    t = np.asarray(t, dtype=float)
    buckets, pos = all_buckets(row)
    lo, hi = pos[0] - row['period'] / 2, pos[-1] + row['period'] / 2
    j = np.clip(np.searchsorted(pos, t), 1, len(pos) - 1)
    k = np.where(np.abs(t - pos[j - 1]) <= np.abs(t - pos[j]), j - 1, j)
    inside = (t >= lo) & (t < hi)
    status = np.where(t < lo, 'before_spill', 'after_spill').astype(object)
    status[inside] = 'in_spill'
    nan = np.full(len(t), np.nan)
    return {'status': status, 'bucket': np.where(inside, buckets[k], nan), 'pos': np.where(inside, pos[k], nan),
            'resid': np.where(inside, t - pos[k], nan)}


def apply_to_tree(raw_df, db):
    """Every entry of `raw_df` (`common.entries.load`: `run`, `ts`, `uncalib_time_ns`, `opflash_t0_corrected_ns`) → copy with `calib_chunk` (CSV row,
    −1 = none), `calib_status` (`STATUSES`), `calib_bucket`, `calib_bucket_pos_ns`, `calib_time_ns` (= `uncalib_time_ns` − `calib_bucket_pos_ns`)
    - `db`: every row of the CSV (`load_calibration(include_bad=True)`); an entry belongs to a row if its run is in the row's runs and start ≤ ts ≤ end;
      a row without constants → `skipped_chunk`
    - Asserts each entry lands in at most one row
    """
    assert db.index.sort_values().equals(pd.RangeIndex(len(db))), 'apply_to_tree needs every CSV row (load_calibration(include_bad=True))'
    out = raw_df.copy()
    n = len(out)
    chunk = np.full(n, -1)
    cols = {k: np.full(n, np.nan) for k in ('bucket', 'pos', 'resid')}
    status = np.full(n, 'no_chunk', dtype=object)
    t = out['uncalib_time_ns'].values
    bad = out['opflash_t0_corrected_ns'].values <= NO_VALUE
    for i, row in db.iterrows():
        m = chunk_mask(out, row['run'], row['start'], row['end'])
        assert not (chunk[m] >= 0).any(), f'entry in two chunks (row {i})'
        chunk[m] = i
        if row['skip_reason']:
            status[m] = 'skipped_chunk'
            continue
        status[m & bad] = 'bad_time'
        g = m & ~bad
        a = assign_entries(t[g], row)
        status[g] = a['status']
        for k in cols:
            cols[k][g] = a[k]
    out['calib_chunk'] = chunk
    out['calib_status'] = pd.Categorical(status, categories=STATUSES)
    out['calib_bucket'], out['calib_bucket_pos_ns'], out['calib_time_ns'] = cols['bucket'], cols['pos'], cols['resid']
    return out


def _asym_gaussian_chi2ndof(bins_mid, raw_counts, bin_width, popt, mask):
    """Neyman chi2/ndof of `asymmetric_gaussian` vs raw counts in `mask`; model scaled by the full histogram sum."""
    model_counts = asymmetric_gaussian(bins_mid[mask], *popt) * raw_counts.sum() * bin_width
    chi2 = np.sum(((raw_counts[mask] - model_counts) ** 2) / np.clip(raw_counts[mask], 1, None))
    return chi2 / max(mask.sum() - 5, 1)


def segment_stack_fit(resid, period, window_sigma=CORE_N, nbins=77):
    """Stacked calibrated times (`calib_time_ns`) of one segment → sym + asym Gaussian in a ±`window_sigma` window (`common.samples.CORE_N` = the core of the segment comparisons),
    unweighted (figures). The per-chunk σ and skewness of the CSV are `calib_fit_helpers.fit_stacked_bunch`: ±3σ, as the RWM trace fits, Poisson-weighted.
    - Returns dict: `mid`, `bw`, `n` (counts), `mask` (fit window), `xx` (curve x), `k` (density → entries / bin),
      `ps` / `es` (sym popt / errors), `chi_s`, `pa` / `ea` (asym popt / errors, σL = pa[3], σR = pa[4]), `chi_a`
    """
    b = np.linspace(-period / 2, period / 2, nbins)
    mid, bw = (b[1:] + b[:-1]) / 2, b[1] - b[0]
    h, _ = np.histogram(resid, b, density=True)
    n, _ = np.histogram(resid, b)
    ps, cs, mask = fit_gaussian_windowed(mid, h, n, [0, h.max(), 0, 2], window_sigma)
    pa, ca = fit_asym_gaussian(mid, h, n, mask, ps)
    return dict(mid=mid, bw=bw, n=n, mask=mask, xx=np.linspace(mid[mask][0], mid[mask][-1], 400), k=len(resid) * bw,
                ps=ps, es=np.sqrt(np.diag(cs)), chi_s=gaussian_chi2ndof(mid, n, bw, ps, mask),
                pa=pa, ea=np.sqrt(np.diag(ca)), chi_a=_asym_gaussian_chi2ndof(mid, n, bw, pa, mask))
