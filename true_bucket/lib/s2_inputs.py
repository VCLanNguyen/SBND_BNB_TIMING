"""SBND and MC inputs of the s² tune (Step 6 item 2), from the samples of the Data/MC comparison with the bias correction (`common/samples.py`,
`common/bias_correction.py`): preselection, then the data bias correction of `data_mc/bias_correction.ipynb` (run before `errors.ipynb`; the correction
needs no true bucket).

- SBND, per segment: the preselected entries of the 81 core buckets (`samples.data_core`, `samples.preselection`) in the time chunks with AD traces
  (`extraction_inputs.select_chunks`), after Step C2, bias-corrected (`common.bias_correction.corrector`: slices with both propagation times, shift subtracted,
  Steps C1 and C2 again); histogram on the extraction grid, moments within ±`samples.CORE_N` σ of the Step C1 fit
- MC: D_ν = true ν time at the front face − true proton time (`mc_time_offset_ns`) of the preselected truth-matched slices with both propagation times
  (`samples.mc_preselected`; the same slices as the corrected data), median removed; truth only, so the MC bias correction does not enter
"""
import numpy as np

from common import samples
from common.bias_correction import corrector, read, values
from common.samples import c1_fit, c2_fold, data_core, mc_preselected, preselection, CORE_N
from extraction import s2_moments


def s2_inputs(data, chunks, ntuple, calib_csv, mc_tree, out):
    """`data` (`extraction_inputs.segment_inputs`: grid per segment), `chunks` (`extraction_inputs.select_chunks`: AD-matched time chunks), input paths, `out` = the
    `data_mc` output folder (data entry cache and bias correction CSVs, shared with `data_mc/`) → dict(stk {key: dict(var, LmR, m4, n, W (window half-width),
    evar (error of var))}, dnu)."""
    samples.set_paths(ntuple, calib_csv, mc_tree, out)
    cells = read('data')
    stk = {}
    for run in sorted({k[0] for k in chunks}):
        d = samples.data_entries(run)
        db = samples.calibration(run)
        for k, ch in chunks.items():
            if k[0] != run:
                continue
            assert (db.loc[ch['sel'].index, 'start'].values == ch['sel']['start'].values).all(), 'chunk rows differ between the loaders'
            g = data[k]['grid']
            sel = (data_core(d, samples.segment_number(*k)) & preselection(d)
                   & d['calib_chunk'].isin(ch['sel'].index).values)
            ds = d[sel]
            t = ds['calib_time_ns'].values
            t = corrector(ds, cells, f'{k[0]}|{k[1]}', g.P)(c2_fold(t - c1_fit(t, g.P)['mu'], g.P))
            c1 = c1_fit(t, g.P)
            n = np.histogram(c2_fold(t - c1['mu'], g.P), g.edges)[0].astype(float)
            W = CORE_N * c1['s']
            o = s2_moments(g.x, n, W)
            stk[k] = dict(o, W=W, evar=float(np.sqrt(max(o['m4'] - o['var'] ** 2, 0) / o['n'])))
        del d
    m, _, _ = mc_preselected(samples.mc_slices())
    V = values(m)
    dn = m['mc_time_offset_ns'].values[np.isfinite(V['pp']) & np.isfinite(V['ph'])]
    return dict(stk=stk, dnu=dn - np.median(dn))
