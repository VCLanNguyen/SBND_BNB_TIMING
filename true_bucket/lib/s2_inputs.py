"""SBND and MC inputs of the s² tune (Step 6 item 2), from the samples of the Data/MC comparison (`data_mc/lib`): preselection only, no bias correction.

- SBND, per segment: the preselected entries of the 81 core buckets (`steps.data_core`, `steps.preselection`) in the time chunks with AD traces
  (`segments.select_chunks`), folded at P about the Step C1 mean, histogram on the extraction grid; moments within ±`steps.CORE_N` σ of the Step C1 fit
- MC: D_ν = true ν time at the front face − true proton time (`mc_time_offset_ns`) of the preselected truth-matched slices (`steps.mc_preselected`), median removed
"""
import sys
from pathlib import Path

import numpy as np

from true_bucket import s2_moments

DATA_MC_LIB = str(Path(__file__).resolve().parents[2] / 'data_mc' / 'lib')


def _data_mc(ntuple, calib_csv, mc_tree, out):
    # Sec. 8 loaders (`data_mc/lib`; they add `calibration/lib`), data and MC paths only
    if DATA_MC_LIB not in sys.path:
        sys.path.append(DATA_MC_LIB)
    import inputs
    import steps
    inputs.set_paths(ntuple, calib_csv, None, mc_tree, out=out)
    return inputs, steps


def s2_inputs(data, chunks, ntuple, calib_csv, mc_tree, out):
    """`data` (`segments.segment_inputs`: grid per segment), `chunks` (`segments.select_chunks`: AD-matched time chunks), input paths, `out` = the
    `data_mc` output folder (entry cache shared with `data_mc/`) → dict(stk {key: dict(var, LmR, m4, n, W (window half-width), evar (error of var))}, dnu)."""
    inputs, steps = _data_mc(ntuple, calib_csv, mc_tree, out)
    stk = {}
    for run in sorted({k[0] for k in chunks}):
        d = inputs.data_entries(run)
        db = inputs.calibration(run)
        for k, ch in chunks.items():
            if k[0] != run:
                continue
            assert (db.loc[ch['sel'].index, 'start'].values == ch['sel']['start'].values).all(), 'chunk rows differ between the loaders'
            g = data[k]['grid']
            sel = (steps.data_core(d, inputs.segment_number(*k)) & steps.preselection(d)
                   & d['calib_chunk'].isin(ch['sel'].index).values)
            t = d.loc[sel, 'calib_time_ns'].values
            c1 = steps.c1_fit(t, g.P)
            n = np.histogram(steps.c2_fold(t - c1['mu'], g.P), g.edges)[0].astype(float)
            W = steps.CORE_N * c1['s']
            o = s2_moments(g.x, n, W)
            stk[k] = dict(o, W=W, evar=float(np.sqrt(max(o['m4'] - o['var'] ** 2, 0) / o['n'])))
        del d
    m, _, _ = steps.mc_preselected(inputs.mc_slices())
    dn = m['mc_time_offset_ns'].values
    return dict(stk=stk, dnu=dn - np.median(dn))
