"""Applying the Data/MC bias correction (tech note Sec. "Data/MC Bias Correction") to any SBND or MC slices; shared by the s² tune (`true_bucket/`)
and the Data/MC comparison (`data_mc/`). The fit of the correction is `data_mc/lib/bias_correction_fit.py`.

- Variables: `values` (ntuple columns `RAW` → the correction variables, log₁₀ where `LOG`)
- `folder`: `samples.OUT/bias_correction`; `path`: the correction CSV of a sample (`to_table`: blocks + offsets in one table); `read`: that CSV, checked
  against its stamp `stamp_path` (`input_stamp`: the inputs it was fitted on); `read_file`: any copy of it, no check;
  `shift`: the correction per slice; `corrector`: Step C2 times → corrected times; `tune_stamp`: the inputs of the s² tune (`true_bucket/errors.ipynb` stamp)
- `data_rows`: the data slices of one segment (preselected, 81 core buckets)
"""
import hashlib
import io
import os

import numpy as np
import pandas as pd

from common import entries, samples
from common.io import NO_VALUE, file_stamp, md5, stamp_matches
from common.samples import c1_c2, c2_fold, data_core, preselection, segment_number

RAW = {'pp': 'particle_prop_time_ns', 'ph': 'photon_prop_time_ns', 'x': 'nu_vtx_x', 'y': 'nu_vtx_y', 'z': 'nu_vtx_z',
       'flash_y': 'bfm_flash_center_y', 'flash_z': 'bfm_flash_center_z', 'pe': 'bfm_flash_pes', 'q': 'bfm_charge_total',
       'flash_wy': 'bfm_flash_width_y', 'flash_wz': 'bfm_flash_width_z', 'cx': 'bfm_charge_center_x', 'cwx': 'bfm_charge_width_x'}   # input → ntuple column

RAW_PLOT = {'cy': 'bfm_charge_center_y', 'cz': 'bfm_charge_center_z', 'cwy': 'bfm_charge_width_y', 'cwz': 'bfm_charge_width_z',
            'score': 'bfm_score', 'chi2': 'bfm_chi2'}   # distributions only

assert set(entries.CORR_COLS) == (set(RAW.values()) - set(entries.PRESEL_COLS)) | {'flash_tpc'}, 'common/entries.py CORR_COLS != RAW columns (vertex: PRESEL_COLS) + flash_tpc'
assert set(entries.PLOT_COLS) | {'bfm_score'} == set(RAW_PLOT.values()), 'common/entries.py PLOT_COLS + bfm_score != RAW_PLOT columns'

PP_MISSING = 1e6                            # propagation time ≥ this = missing (as a value ≤ `common.io.NO_VALUE`)

VARS = ('ax', 'pp', 'ph', 'flash_wy', 'flash_wz', 'y', 'flash_y', 'z', 'flash_z', 'dz', 'pe', 'q', 'pe_q', 'acx', 'cwx')   # correction variables

PLOT_VARS = tuple(RAW_PLOT)                 # not in the correction: data vs MC distribution only (tech note App. "Data/MC Bias Correction Variables")

LOG = {'pp', 'pe', 'q', 'pe_q'}             # used as log₁₀

BLOCK_COLS = ['u', 'v', 'u_log', 'v_log', 'grp', 'x_lo', 'x_hi', 'uc', 'vc', 'n', 'block', 'x0']   # correction CSV, `kind` = 'block' rows
OFFSET_COLS = ['seg', 'grp', 'offset', 'err']                                                      # correction CSV, `kind` = 'offset' rows


def folder():
    """Output folder of the correction CSVs (`samples.OUT/bias_correction`)."""
    return f'{samples.OUT}/bias_correction'


def path(name):
    """Correction CSV of the sample `name` ('data', 'mc'): `folder()/<name>_bias_correction.csv`."""
    return f'{folder()}/{name}_bias_correction.csv'


def to_table(tab, off):
    """Cells `tab` (`BLOCK_COLS`) and offsets `off` (`OFFSET_COLS`) → one table, `kind` = 'block' / 'offset', columns of the other kind empty."""
    assert list(tab.columns) == BLOCK_COLS and list(off.columns) == OFFSET_COLS, 'bias correction columns != BLOCK_COLS / OFFSET_COLS'
    parts = [pd.read_csv(io.StringIO(df.to_csv(index=False)), dtype=str, keep_default_na=False).assign(kind=k)
             for df, k in ((tab, 'block'), (off, 'offset'))]
    t = pd.concat(parts, ignore_index=True).fillna('')
    return t[['kind'] + list(dict.fromkeys(BLOCK_COLS + OFFSET_COLS))]


def _parts(p):
    # CSV text of the cells and of the offsets of the correction CSV `p`, as `to_csv` wrote them
    t = pd.read_csv(p, dtype=str, keep_default_na=False)
    return [t.loc[t['kind'] == k, cols].to_csv(index=False) for k, cols in (('block', BLOCK_COLS), ('offset', OFFSET_COLS))]


def read_file(p):
    """(cells, offsets) of the correction CSV `p` (`path`, or a shipped copy), without the input check of `read`."""
    return tuple(pd.read_csv(io.StringIO(t), keep_default_na=False) for t in _parts(p))


def stamp_path(name):
    """Input stamp of the correction `name` ('data', 'mc'): `folder()/<name>_inputs.json` (`input_stamp`), written after its CSVs."""
    return f'{folder()}/{name}_inputs.json'


def input_stamp():
    """Inputs of the correction (as the data entry cache): calibration CSV md5 per run, `file_stamp` of the ntuple per run and of the MC ntuple."""
    return dict(csv_md5=[md5(samples.CALIB_CSV[r]) for r in (1, 2)], ntuple=[file_stamp(samples.DATA_NTUPLE[r]) for r in (1, 2)],
                mc_tree=file_stamp(samples.MC_NTUPLE))


def values(df, plot=False):
    """Correction variables per slice (`VARS`, float32) from the `RAW` columns of `df`: missing → NaN; ax = |x|, dz = flash z − vertex z,
    pe_q = flash PE / slice charge, acx = |charge centre x|; log₁₀ for `LOG` (≤ 0 → NaN); `plot` adds `PLOT_VARS` (`RAW_PLOT` columns as read)."""
    r = {}
    for k, c in (RAW | RAW_PLOT if plot else RAW).items():
        a = df[c].values.astype(float)
        r[k] = np.where(np.isfinite(a) & (a > NO_VALUE) & ((a < PP_MISSING) if k in ('pp', 'ph') else True), a, np.nan)
    r['ax'], r['dz'], r['acx'] = np.abs(r['x']), r['flash_z'] - r['z'], np.abs(r['cx'])
    r['pe_q'] = np.where(r['q'] > 0, r['pe'] / np.where(r['q'] > 0, r['q'], 1.0), np.nan)
    out = {}
    for v in VARS + (PLOT_VARS if plot else ()):
        a = r[v]
        if v in LOG:
            a = np.where(a > 0, np.log10(np.where(a > 0, a, 1.0)), np.nan)
        out[v] = a.astype(np.float32)
    return out


def data_rows(d, run, seg):
    """Data entries of the segment used by `steps.prepare`: preselected, 81 core buckets (same order as its `data_time`)."""
    return d[data_core(d, segment_number(run, seg)) & preselection(d)]


def cells_eval(u, v, uc, vc, x0):
    """Cell map at (u, v) per slice: per u bin x0 linear in v between its cells, flat beyond; between u bins linear in u, flat beyond the first /
    last bin (one cell per u bin = a 1D curve in u)."""
    gp, ge, gx = (np.asarray(a, float) for a in (uc, vc, x0))
    u, v = np.asarray(u, float), np.asarray(v, float)
    c = np.unique(gp)
    F = np.stack([np.interp(v, ge[m][np.argsort(ge[m])], gx[m][np.argsort(ge[m])]) for m in (gp == a for a in c)])
    if len(c) == 1:
        return F[0]
    k = np.clip(np.searchsorted(c, u, side='right') - 1, 0, len(c) - 2)
    w = np.clip((u - c[k]) / (c[k + 1] - c[k]), 0.0, 1.0)
    n = np.arange(len(u))
    return (1 - w) * F[k, n] + w * F[k + 1, n]


def shift(tab, off, V, grp, seg):
    """Shift per slice [ns] = Σ blocks (`cells_eval` per block, flash TPC `grp` and |x| band; beyond the last band → last band; value missing → 0
    for that block) + offset of the slice's (segment `seg`, flash TPC); `V` = `values`; a slice without an offset row raises."""
    grp, ax = np.asarray(grp), np.asarray(V['ax'], float)
    sh = np.zeros(len(grp))
    for _, tb in tab.groupby('block', sort=True):
        u, v = tb['u'].iloc[0], tb['v'].iloc[0]
        uv = np.asarray(V[u], float)
        vv = np.asarray(V[v], float) if isinstance(v, str) and v else np.zeros(len(grp))
        ok = np.isfinite(uv) & np.isfinite(vv)
        top = tb['x_hi'].max()
        for (g, lo, hi), b in tb.groupby(['grp', 'x_lo', 'x_hi']):
            m = ok & (grp == g) & (ax >= lo) & ((ax < hi) | (hi == top))
            if m.any():
                sh[m] += cells_eval(uv[m], vv[m], b['uc'].values, b['vc'].values, b['x0'].values)
    key = pd.Series(np.asarray(seg).astype(str)) + '|' + pd.Series(grp).astype(str)
    o = key.map(dict(zip(off['seg'].astype(str) + '|' + off['grp'].astype(str), off['offset']))).astype(float).values
    if np.isnan(o).any():
        raise ValueError(f'no bias correction offset for (segment|flash TPC) {sorted(set(key[np.isnan(o)]))[:5]} -- rerun data_mc/bias_correction.ipynb')
    return sh + o


def fit_md5(name):
    """md5 of the cells and of the offsets of the correction `name`, each as its own CSV text: which correction a product was made with (`tune_stamp`)."""
    return {f: hashlib.md5(t.encode()).hexdigest() for f, t in zip(('blocks', 'offsets'), _parts(path(name)))}


def tune_stamp():
    """Inputs of the s² tune of `true_bucket/errors.ipynb` for the current `samples.set_paths`: `input_stamp` (calibration CSVs, ntuples, MC
    ntuple) + `fit_md5('data')`; stored in its stamp and compared by `true_bucket/results`, `figures` and `data_mc/` (raises if the data
    correction is missing)."""
    if not os.path.exists(path('data')):
        raise RuntimeError(f'{folder()}: data bias correction missing -- run data_mc/bias_correction.ipynb')
    return dict(inputs=input_stamp(), data_correction=fit_md5('data'))


def read(name):
    """(cells, offsets) of `path(name)` written by `write`; raises if they were fitted on other inputs than the current `samples.set_paths` ones."""
    d = folder()
    if not stamp_matches(stamp_path(name), input_stamp()):
        raise RuntimeError(f'{d}: {name} bias correction missing or fitted on other inputs (calibration CSV or ntuples changed) -- rerun data_mc/bias_correction.ipynb')
    return read_file(path(name))


def corrector(df, cells, seg, P):
    """The bias correction of one sample (rows `df` in time order, cells (tab, off), segment label) as a function of its Step C2 times:
    t ↦ slices with both propagation times, t − `shift`, then Steps C1 and C2 again (as `corrected`; the shift is computed once)."""
    V = values(df)
    ok = np.isfinite(V['pp']) & np.isfinite(V['ph'])
    V = {v: a[ok] for v, a in V.items()}
    sh = shift(*cells, V, df['flash_tpc'].values.astype(int)[ok], np.full(ok.sum(), seg))

    def f(t):
        return c1_c2(c2_fold(t[ok] - sh, P), P)
    return f
