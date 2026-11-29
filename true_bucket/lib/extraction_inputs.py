"""Time chunks and segments from the calibration CSV, the traces in them, and the per-segment inputs of the extraction.

- Calibration CSV (`calibration/` output, one per run): one row per time chunk (start, end, period, segment number, segment status, skip reason)
- Segment number → key: the calibration run registries (`calibration/lib/event_timestamps_run{1,2}.py` `SEGMENT_KEY`); the extraction uses the stable
  segments `common.segments.SEGMENTS` (Run 1 Before Rotation B is unstable)
- `good_traces`: the one trace cut of every AD comparison (extraction and `sbnd_vs_ad.ipynb`): good (`qc`), unclipped, a known AD config that is not
  clipped (`common.ad_configs.AD_CLIPPED`); a chunk counts with ≥ `MIN_AD` such traces
- A trace enters a segment if it passes `good_traces`, is in the segment's AD config (the config of most of its traces) and inside one of its time
  chunks, and the chunk has ≥ `MIN_AD` such traces; a chunk with ≥ `MIN_AD` traces of another AD config raises (one AD config per segment)
"""

import numpy as np

import paths
from common import section_libs
from common.ad_configs import AD_CLIPPED, ad_config
from common.segments import SEGMENTS, check_registry, chunk_mask, period
from ad_response import MIN_AD, AD_MAX_CLIPPED, Grid

section_libs.add('calibration')                                    # calibration/ CSV loader and run registries
import event_timestamps_run1 as _ev1  # noqa: E402
import event_timestamps_run2 as _ev2  # noqa: E402
from stacking import load_calibration  # noqa: E402

EV = {1: _ev1, 2: _ev2}
for _run, _ev in EV.items():
    check_registry(_run, _ev)                                      # SEGMENTS = the registries' stable segments


def load_calibration_run(run):
    """Fitted time chunks of the run (`calibration/lib` `load_calibration`, index = CSV row); `seg` = segment key (NaN: no segment); raises if a
    segment of `SEGMENTS` has no fitted chunk or is not Stable."""
    db = load_calibration(paths.CALIB[run])
    db['seg'] = db['segment'].map(EV[run].SEGMENT_KEY)
    segs = [s for r, s in SEGMENTS if r == run]
    empty = [s for s in segs if not (db['seg'] == s).any()]
    if empty:
        raise ValueError(f'segments without a fitted time chunk in {paths.CALIB[run]}: {empty}')
    bad = [s for s in segs if not (db.loc[db['seg'] == s, 'segment_status'] == 'Stable').all()]
    if bad:
        raise ValueError(f'segments not Stable in {paths.CALIB[run]}: {bad}')
    return db


def good_traces(f):
    """Step 1 fits (`paths.read_fits`) usable by every AD comparison → copy of the rows that are good (`qc`), have ≤ `AD_MAX_CLIPPED` clipped samples
    and a known, unclipped AD config, with column `config`."""
    f = f.assign(config=ad_config(f['ts']))
    return f[(f['qc'] == 'good') & (f['n_clipped'] <= AD_MAX_CLIPPED) & ~f['config'].isin(AD_CLIPPED + ('',))].copy()


def select_chunks(run, ad_only=True):
    """{key: dict(sel = chunk rows, ad = good unclipped trace fits of the segment's AD config with `chunk`, P = `common.segments.period` of `sel`)}
    for the run's segments; `ad_only`: only chunks with ≥ `MIN_AD` traces. `ad['i']` = row of the trace in the Step 1 fits (and bucket npz)."""
    db = load_calibration_run(run)
    f = paths.read_fits(run)
    f['i'] = np.arange(len(f))     # row order = buckets npz
    f = good_traces(f)
    out = {}
    for r_, seg in SEGMENTS:
        if r_ != run:
            continue
        sel = db[db['seg'] == seg]
        fc = f.copy()
        fc['chunk'] = -1
        for ci, r in sel.iterrows():
            fc.loc[chunk_mask(fc, r['run'], r['start'], r['end']), 'chunk'] = ci
        n_cfg = fc.loc[fc['chunk'] >= 0, 'config'].value_counts()
        if not len(n_cfg):
            raise ValueError(f'Run {run} {seg}: no good unclipped trace in its time chunks')
        cfg = n_cfg.index[0]                                       # the segment's AD config
        n_other = fc[(fc['chunk'] >= 0) & (fc['config'] != cfg)].groupby(['config', 'chunk']).size()
        if (n_other >= MIN_AD).any():
            raise ValueError(f'Run {run} {seg}: time chunks with ≥ {MIN_AD} good traces of another AD config than {cfg} '
                             f'({n_other[n_other >= MIN_AD].to_dict()}) -- one AD config per segment')
        fc = fc[fc['config'] == cfg]                               # stray traces of other configs (< MIN_AD per chunk) left out
        n_ad = fc['chunk'].value_counts()
        if ad_only:
            sel = sel.loc[[ci for ci in sel.index if n_ad.get(ci, 0) >= MIN_AD]]
            if not len(sel):
                raise ValueError(f'Run {run} {seg}: no time chunk with ≥ {MIN_AD} good traces of AD config {cfg}')
        out[(run, seg)] = dict(sel=sel, ad=fc[fc['chunk'].isin(sel.index)], P=period(sel))
    return out


def segment_inputs(chunks):
    """Per segment: period P and its `Grid`, AD config (`grp_config`, one per segment), trace times and σ (`ad_ts`, `ad_sigma`: the fit window)."""
    out = {}
    for key, ch in chunks.items():
        ts = ch['ad']['ts'].values
        cfgs = ch['ad']['config'].unique()
        assert len(cfgs) == 1, f'{key}: one AD config per segment, found {list(cfgs)}'
        P = np.float64(ch['P'])
        out[key] = dict(P=P, grid=Grid(P), grp_config=np.array([cfgs[0]]), ad_ts=ts, ad_sigma=ch['ad']['sigma'].values)
    return out
