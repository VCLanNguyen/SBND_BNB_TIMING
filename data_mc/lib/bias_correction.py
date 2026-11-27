"""Tech note Sec. "Data/MC Bias Correction": one time shift per slice, fitted on data and on MC separately, removes the dependence of the slice
time on the reconstructed position, light and charge variables.

- Variables: `values` (ntuple columns `RAW` → the correction variables, log₁₀ where `LOG`)
- Samples: `data_sample` (data after Step C2, every segment of `comparison.SEGS` together), `mc_sample` (truth-matched MC reco time relative to
  its generator bucket)
- x0 of a set of slices: `x0_cells` (mean within ± `win`, iterated); x0 bias per equal-count bin of a variable: `x0_bias`
- Correction: `fit` = the blocks of `STRUCTURE` fitted together + one offset per segment × flash TPC (data) or per flash TPC (MC); `shift`
  evaluates the fitted correction on any slices; `write` / `read` = CSVs in `OUT/bias_correction`
- Comparison with the correction (tech note Sec. "Comparison with Data/MC Bias Correction"): `corrected` = Step C2 output of one segment with the
  shift subtracted, then Steps C1 and C2 again
"""
import os

import numpy as np
import pandas as pd
import scipy.linalg as sla
import scipy.sparse as sps

import inputs
from comparison import SEGS
from steps import CORE_N, MC_P, c1_fit, c2_fold, data_core, mc_peak, preselection, T_reco

RAW = {'pp': 'particle_prop_time_ns', 'ph': 'photon_prop_time_ns', 'x': 'nu_vtx_x', 'y': 'nu_vtx_y', 'z': 'nu_vtx_z',
       'flash_y': 'bfm_flash_center_y', 'flash_z': 'bfm_flash_center_z', 'pe': 'bfm_flash_pes', 'q': 'bfm_charge_total',
       'flash_wy': 'bfm_flash_width_y', 'flash_wz': 'bfm_flash_width_z', 'cx': 'bfm_charge_center_x', 'cwx': 'bfm_charge_width_x'}   # input → ntuple column
RAW_PLOT = {'cy': 'bfm_charge_center_y', 'cz': 'bfm_charge_center_z', 'cwy': 'bfm_charge_width_y', 'cwz': 'bfm_charge_width_z',
            'score': 'bfm_score', 'chi2': 'bfm_chi2'}   # distributions only
SENTINEL, PP_SENTINEL = -9000.0, 1e6        # value ≤ SENTINEL, or propagation time ≥ PP_SENTINEL = missing
VARS = ('ax', 'pp', 'ph', 'flash_wy', 'flash_wz', 'y', 'flash_y', 'z', 'flash_z', 'dz', 'pe', 'q', 'pe_q', 'acx', 'cwx')   # correction variables
PLOT_VARS = tuple(RAW_PLOT)                 # not in the correction: data vs MC distribution only (tech note App. "Variables")
LOG = {'pp', 'pe', 'q', 'pe_q'}             # used as log₁₀
STRUCTURE = (('ax', None, False), ('pp', None, True), ('ph', None, True), ('cwx', None, True), ('pe', None, True), ('flash_wy', None, True),
             ('q', 'pe_q', True), ('flash_wz', None, True), ('acx', None, True), ('flash_y', 'y', True), ('flash_z', 'z', True),
             ('dz', None, True))            # blocks (u, v or None, per |x| band): base curve in |x|, 1D curves, 2D maps (tech note App. "Blocks")
X_BANDS = np.arange(0.0, 201.0, 25.0)       # |vertex x| bands of the banded blocks [cm]
N_U, N_V = 10, 4                            # equal-count bins of a block in u (ends split, `u_edges`) and, for a 2D map, in v per u bin
WIN_N = CORE_N                              # x0 window ± this × σ (σ = Step C1 fit of the sample)
X0_ITER = 4                                 # x0 window iterations
N_MIN = 200                                 # slices per cell (fewer → no cell)
N_MIN_GROUP = 4000                          # slices per flash TPC × band of a block (fewer → no cells there)
TAIL_MIN = 3000                             # `end_edges`: last split bin split into bins of ≥ this many slices
RIDGE = 1.0                                 # joint fit: ridge per cell (slice equivalents)
LAM_C = 1e6                                 # joint fit: weight of the zero-mean rows (block × flash TPC × |x| band)
MAX_IT = 15                                 # joint fit: x0 window iterations at most
STOP = 1e-4                                 # joint fit: stop when fewer than this fraction of the slices change window membership
N_BIAS_BINS = 12                            # equal-count bins of the x0 bias


def values(df, plot=False):
    """Correction variables per slice (`VARS`, float32) from the `RAW` columns of `df`: missing → NaN; ax = |x|, dz = flash z − vertex z,
    pe_q = flash PE / slice charge, acx = |charge centre x|; log₁₀ for `LOG` (≤ 0 → NaN); `plot` adds `PLOT_VARS` (`RAW_PLOT` columns as read)."""
    r = {}
    for k, c in (RAW | RAW_PLOT if plot else RAW).items():
        a = df[c].values.astype(float)
        r[k] = np.where(np.isfinite(a) & (a > SENTINEL) & ((a < PP_SENTINEL) if k in ('pp', 'ph') else True), a, np.nan)
    r['ax'], r['dz'], r['acx'] = np.abs(r['x']), r['flash_z'] - r['z'], np.abs(r['cx'])
    r['pe_q'] = np.where(r['q'] > 0, r['pe'] / np.where(r['q'] > 0, r['q'], 1.0), np.nan)
    out = {}
    for v in VARS + (PLOT_VARS if plot else ()):
        a = r[v]
        if v in LOG:
            a = np.where(a > 0, np.log10(np.where(a > 0, a, 1.0)), np.nan)
        out[v] = a.astype(np.float32)
    return out


def _sample(df, t, P, seg):
    # slices with both propagation times → dict(V, grp = flash TPC, ax, r0 = slice time, P per slice, seg, win, n)
    V = values(df, plot=True)
    ok = np.isfinite(V['pp']) & np.isfinite(V['ph'])
    grp = df['flash_tpc'].values.astype(int)[ok]
    assert set(np.unique(grp)) <= {0, 1}, 'flash TPC other than 0 / 1'
    V = {v: a[ok] for v, a in V.items()}
    r0, P, seg = t[ok], np.broadcast_to(P, ok.shape)[ok].astype(float), np.asarray(seg)[ok]
    Pm = float(np.median(P))
    win = WIN_N * abs(c1_fit(r0, Pm)['s'])
    return dict(V=V, grp=grp, ax=V['ax'].astype(float), r0=r0, P=P, seg=seg, win=win, n=len(r0))


def data_rows(d, run, seg):
    """Data entries of the segment used by `steps.prepare`: preselected, 81 core buckets (same order as its `data_time`)."""
    return d[data_core(d, inputs.segment_number(run, seg)) & preselection(d)]


def data_sample(D):
    """Data slices of the bias correction: per segment of `SEGS` the preselected entries of the 81 core buckets after Step C2 (calibrated time −
    Step C1 fitted mean, folded at the segment period P), every segment together; `D` = {run: `inputs.data_entries(run)`}."""
    parts = []
    for run, segs in SEGS.items():
        for seg in segs:
            d = data_rows(D[run], run, seg)
            P = inputs.segment_period(run, seg)
            t = d['calib_time_ns'].values
            parts.append((d, c2_fold(t - c1_fit(t, P)['mu'], P), P, f'{run}|{seg}'))
    df = pd.concat([p[0] for p in parts], ignore_index=True)
    t = np.concatenate([p[1] for p in parts])
    P = np.concatenate([np.full(len(p[1]), p[2]) for p in parts])
    seg = np.concatenate([np.full(len(p[1]), p[3]) for p in parts])
    return _sample(df, t, P, seg)


def mc_sample(m):
    """MC slices of the bias correction: truth-matched preselected slices (`steps.mc_preselected`), reco time T relative to its generator bucket
    (T − Step C1 fitted mean, folded at `MC_P`); one segment 'all'."""
    T = T_reco(m)
    t = c2_fold(T - c1_fit(T, MC_P, ref=mc_peak(T))['mu'], MC_P)
    return _sample(m, t, MC_P, np.full(len(m), 'all'))


# ---------- x0 ----------

def x0_cells(r, idx, n, win, n_iter=X0_ITER):
    """x0 per cell `idx` (0 … n − 1): mean within ± `win` of the cell's x0, iterated from 0 → (x0, error, slices in the window)."""
    o = np.argsort(idx, kind='stable')
    r, idx = r[o].astype(np.float32), idx[o]
    st = np.r_[0, np.flatnonzero(np.diff(idx)) + 1]
    cells, ln = idx[st], np.diff(np.r_[st, len(idx)])
    m = np.zeros(len(st))
    for k in range(n_iter + 1):
        dr = r - np.repeat(m.astype(np.float32), ln)
        w = (np.abs(dr) <= win).astype(np.float32)
        c = np.add.reduceat(w, st).astype(float)
        s1 = np.add.reduceat(dr * w, st) / np.maximum(c, 1)
        if k < n_iter:
            m += s1
    s2 = np.add.reduceat(dr * dr * w, st) / np.maximum(c, 1)
    x0, err, cnt = np.zeros(n), np.full(n, np.inf), np.zeros(n)
    x0[cells], err[cells], cnt[cells] = m + s1, np.sqrt(np.maximum(s2 - s1 ** 2, 1e-12) / np.maximum(c, 1)), c
    return x0, err, cnt


def x0_all(r, win):
    """x0 of all slices `r`."""
    return x0_cells(r, np.zeros(len(r), int), 1, win)[0][0]


def bias_edges(a, n=N_BIAS_BINS):
    """Equal-count bin edges of `a` (finite values; quantiles, duplicates dropped)."""
    return np.unique(np.quantile(a[np.isfinite(a)], np.linspace(0, 1, n + 1)))


def bin_index(a, e):
    return np.clip(np.searchsorted(e, a, side='right') - 1, 0, len(e) - 2)


def x0_bias(r, val, e, win):
    """x0 bias per bin of `val` (edges `e`): x0 of the bin − x0 of all slices `r` → dict(xc = mean value per bin, x0, err, m = ≥ `N_MIN` slices)."""
    ok = np.isfinite(val)
    k = bin_index(val[ok], e)
    xc = np.bincount(k, val[ok], len(e) - 1) / np.maximum(np.bincount(k, minlength=len(e) - 1), 1)
    x0, err, n = x0_cells(r[ok], k, len(e) - 1, win)
    return dict(xc=xc, x0=x0 - x0_all(r, win), err=err, m=n >= N_MIN)


# ---------- blocks ----------

def _merge_bins(a, f, n_min=1000):
    # edges `f` with the smallest bin merged into a neighbour until every bin of `a` has ≥ n_min slices
    while True:
        c = np.histogram(a, f)[0]
        if c.min() >= n_min:
            return f
        i = int(np.argmin(c))
        f = np.delete(f, i + 1 if i + 1 < len(f) - 1 else i)


def _end_edges(a, n, head_split=2, tail_min=TAIL_MIN):
    # n equal-count bins with the ends split: first 2 bins into `head_split` each, last 2 into 4 each, the last of those into bins of ≥ tail_min
    e = bias_edges(a, n)
    part = lambda i, k: bias_edges(a[(a >= e[i]) & (a <= e[i + 1])], k)
    f = np.unique(np.r_[part(0, head_split), part(1, head_split), e[2:-2], part(n - 2, 4), part(n - 1, 4)])
    last = a[a >= f[-2]]
    return _merge_bins(a, np.unique(np.r_[f[:-2], bias_edges(last, max(1, len(last) // tail_min))]))


def u_edges(a, n=N_U):
    """u bin edges of a block: `_end_edges`, or plain quantiles for piled-up values."""
    e = bias_edges(a, n)
    return _end_edges(a, n) if len(e) == n + 1 else e


def _band(ax, banded):
    xb = X_BANDS if banded else np.array([0.0, np.inf])
    return xb, np.clip(np.searchsorted(xb, ax, side='right') - 1, 0, len(xb) - 2)


def block_cells(s, spec):
    """Cells of block `spec` = (u, v or None, banded) on sample s → table (u, v, u_log, v_log, grp, x_lo, x_hi, uc, vc, n): per flash TPC × |x|
    band, `u_edges` bins in u (× `N_V` equal-count bins in v per u bin for a 2D map); uc, vc = mean u, v of the cell; cells of ≥ `N_MIN`
    slices in the window around the sample's x0."""
    u, v, banded = spec
    U = s['V'][u]
    Vv = s['V'][v] if v else np.zeros(s['n'], np.float32)
    ok = np.isfinite(U) & np.isfinite(Vv)
    xb, band = _band(s['ax'], banded)
    nv = N_V if v else 1
    rows, cid, ubin, meta, off, uoff = [], [], [], [], 0, 0
    for g in (0, 1):
        for b in range(len(xb) - 1):
            m = np.where(ok & (s['grp'] == g) & (band == b))[0]
            if len(m) < N_MIN_GROUP:
                continue
            eu = u_edges(U[m])
            if len(eu) < 2:
                continue
            ku = bin_index(U[m], eu)
            kv = np.zeros(len(m), int)
            if v:
                for i in range(len(eu) - 1):
                    mi = ku == i
                    if mi.any():
                        ev = bias_edges(Vv[m][mi], nv)
                        kv[mi] = np.clip(np.searchsorted(ev, Vv[m][mi], side='right') - 1, 0, max(len(ev) - 2, 0))
            rows.append(m)
            cid.append(off + ku * nv + kv)
            ubin.append(uoff + ku)
            meta += [(g, xb[b], xb[b + 1], uoff + i) for i in range(len(eu) - 1) for _ in range(nv)]
            off += (len(eu) - 1) * nv
            uoff += len(eu) - 1
    rows, cid, ubin = np.concatenate(rows), np.concatenate(cid), np.concatenate(ubin)
    _, _, c = x0_cells(c2_fold(s['r0'][rows], s['P'][rows]), cid, off, s['win'])
    uc = np.bincount(ubin, U[rows], minlength=uoff) / np.maximum(np.bincount(ubin, minlength=uoff), 1)
    vc = np.bincount(cid, Vv[rows], minlength=off) / np.maximum(np.bincount(cid, minlength=off), 1)
    meta = np.array(meta, float)
    t = pd.DataFrame(dict(u=u, v=v or '', u_log=u in LOG, v_log=bool(v) and v in LOG, grp=meta[:, 0].astype(int), x_lo=meta[:, 1],
                          x_hi=meta[:, 2], uc=uc[meta[:, 3].astype(int)], vc=vc, n=c))
    return t[t['n'] >= N_MIN].reset_index(drop=True)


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


def _weights(s, tab):
    # slices × cells of `tab`: the interpolation weights of `cells_eval` (value missing → no weight); beyond the last |x| band → last band
    u, v = tab['u'].iloc[0], tab['v'].iloc[0]
    U = np.asarray(s['V'][u], float)
    Vv = np.asarray(s['V'][v], float) if v else np.zeros(s['n'])
    ok = np.isfinite(U) & np.isfinite(Vv)
    top = tab['x_hi'].max()
    R, C, W = [], [], []
    for (g, lo, hi), b in tab.groupby(['grp', 'x_lo', 'x_hi']):
        m = np.where(ok & (s['grp'] == g) & (s['ax'] >= lo) & ((s['ax'] < hi) | (hi == top)))[0]
        if not len(m):
            continue
        uc = np.unique(b['uc'].values)
        us, vs = U[m], Vv[m]
        if len(uc) == 1:
            kk, ww = np.zeros(len(m), int), np.zeros(len(m))
        else:
            kk = np.clip(np.searchsorted(uc, us, side='right') - 1, 0, len(uc) - 2)
            ww = np.clip((us - uc[kk]) / (uc[kk + 1] - uc[kk]), 0.0, 1.0)
        for i, ui in enumerate(uc):
            bi = b[b['uc'] == ui].sort_values('vc')
            ids, ge = bi.index.values, bi['vc'].values
            fac = np.where(kk == i, 1 - ww, 0.0) + (np.where(kk + 1 == i, ww, 0.0) if len(uc) > 1 else 0.0)
            sel = np.where(fac > 0)[0]
            if not len(sel):
                continue
            if len(ids) == 1:
                R.append(m[sel]); C.append(np.full(len(sel), ids[0])); W.append(fac[sel])
                continue
            j = np.clip(np.searchsorted(ge, vs[sel], side='right'), 1, len(ge) - 1)
            t = np.clip((vs[sel] - ge[j - 1]) / (ge[j] - ge[j - 1]), 0.0, 1.0)
            R += [m[sel], m[sel]]; C += [ids[j - 1], ids[j]]; W += [fac[sel] * (1 - t), fac[sel] * t]
    return sps.csr_matrix((np.concatenate(W), (np.concatenate(R), np.concatenate(C))), shape=(s['n'], len(tab)))


# ---------- fit ----------

def fit_blocks(s, specs=STRUCTURE):
    """All blocks fitted together: slice shift = Σ cells × `cells_eval` weights, weighted least squares over the slices within ± win of the
    shifted time (window iterated until < `STOP` of the slices change), one intercept per flash TPC (not part of the shift), zero mean per
    block × flash TPC × |x| band, ridge `RIDGE` → (cell table with `block` and fitted x0, total shift per slice)."""
    tabs = [block_cells(s, spec) for spec in specs]
    W = [_weights(s, t) for t in tabs] + [sps.csr_matrix((np.ones(s['n']), (np.arange(s['n']), s['grp'])), shape=(s['n'], 2))]
    A = sps.hstack(W, format='csr')
    off = np.cumsum([0] + [w.shape[1] for w in W])
    nc = off[-2]
    cr, cc, cw, row = [], [], [], 0
    for k, tb in enumerate(tabs):
        for _, b in tb.groupby(['grp', 'x_lo', 'x_hi']):
            cr.append(np.full(len(b), row)); cc.append(b.index.values + off[k]); cw.append(b['n'].values / b['n'].sum())
            row += 1
    Cm = sps.csr_matrix((np.concatenate(cw), (np.concatenate(cr), np.concatenate(cc))), shape=(row, off[-1]))
    pen = (LAM_C * (Cm.T @ Cm)).toarray()
    pen[np.arange(nc), np.arange(nc)] += RIDGE
    pred = np.zeros(s['n'])
    core = np.abs(c2_fold(s['r0'], s['P'])) <= s['win']
    for _ in range(MAX_IT):
        Ac = A[np.where(core)[0]]
        yc = c2_fold(s['r0'][core] - pred[core], s['P'][core]) + pred[core]
        theta = sla.cho_solve(sla.cho_factor((Ac.T @ Ac).toarray() + pen, check_finite=False), Ac.T @ yc, check_finite=False)
        pred = A @ theta
        new = np.abs(c2_fold(s['r0'] - pred, s['P'])) <= s['win']
        changed = np.mean(new != core)
        core = new
        if changed < STOP:
            break
    tab = pd.concat([t.assign(block=k, x0=theta[off[k]:off[k + 1]]) for k, t in enumerate(tabs)], ignore_index=True)
    return tab, A[:, :nc] @ theta[:nc]


def fit(s):
    """Bias correction of sample s (`data_sample` / `mc_sample`): `fit_blocks`, then one offset per segment × flash TPC = x0 of the slice time
    after the blocks → s + tab (cells), off (seg, grp, offset, err), corrected (slice time − shift, folded at P)."""
    tab, tot = fit_blocks(s)
    r = c2_fold(s['r0'] - tot, s['P'])
    kid, keys = pd.factorize(pd.Series(s['seg']) + '|' + pd.Series(s['grp']).astype(str))
    x0, err, _ = x0_cells(r, kid, len(keys), s['win'])
    off = pd.DataFrame(dict(seg=[k.rsplit('|', 1)[0] for k in keys], grp=[int(k.rsplit('|', 1)[1]) for k in keys], offset=x0, err=err))
    s.update(tab=tab, off=off, corrected=c2_fold(r - x0[kid], s['P']))
    return s


def shift(tab, off, V, grp, seg):
    """Shift per slice [ns] = Σ blocks (`cells_eval` per block, flash TPC `grp` and |x| band; beyond the last band → last band; value missing → 0
    for that block) + offset of the slice's (segment `seg`, flash TPC); `V` = `values`; no offset row → NaN."""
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
    return sh + key.map(dict(zip(off['seg'].astype(str) + '|' + off['grp'].astype(str), off['offset']))).astype(float).values


def spec_of(tb):
    """(u, v or None, banded) of one block's cells."""
    v = tb['v'].iloc[0]
    return tb['u'].iloc[0], v if isinstance(v, str) and v else None, bool(np.isfinite(tb['x_hi'].values).all())


def write(s, name):
    """Cells and offsets of a fitted sample → `OUT/bias_correction/<name>_blocks.csv`, `<name>_offsets.csv` → paths."""
    d = f'{inputs.OUT}/bias_correction'
    os.makedirs(d, exist_ok=True)
    p = (f'{d}/{name}_blocks.csv', f'{d}/{name}_offsets.csv')
    s['tab'].to_csv(p[0], index=False)
    s['off'].to_csv(p[1], index=False)
    return p


def read(name):
    """(cells, offsets) written by `write`."""
    d = f'{inputs.OUT}/bias_correction'
    return pd.read_csv(f'{d}/{name}_blocks.csv', keep_default_na=False), pd.read_csv(f'{d}/{name}_offsets.csv', keep_default_na=False)


def mc_rows(m, u, p):
    """MC slices of one segment in `mc_time` order (`steps.prepare` dict p): truth-matched `m`, then the unmatched cosmic slices of `u`."""
    return pd.concat([m, u[p['u_cosmic']]], ignore_index=True)


def corrected(p, d_seg, mc_seg, data_cells, mc_cells):
    """Step C2 output of one segment (`steps.prepare` dict p) with the bias correction → copy of p with `data_final`, `mc_final` replaced:
    slices with both propagation times (as the fit), time − `shift` (data: cells of the data fit, segment `run|seg`; MC: cells of the MC fit,
    segment 'all'), then Step C1 (fitted mean subtracted) and Step C2 (folded at P) again; `d_seg` = `data_rows` of the segment, `mc_seg` =
    `mc_rows`; cells = (tab, off) of `fit` or `read`."""
    out = dict(p)
    for key, df, cells, seg in (('data_final', d_seg, data_cells, f"{p['run']}|{p['seg']}"), ('mc_final', mc_seg, mc_cells, 'all')):
        assert len(df) == len(p[key]), f'{key}: {len(df)} slices vs {len(p[key])}'
        out[key] = corrector(df, cells, seg, p['P'])(p[key])
    return out


def corrector(df, cells, seg, P):
    """The bias correction of one sample (rows `df` in time order, cells (tab, off), segment label) as a function of its Step C2 times:
    t ↦ slices with both propagation times, t − `shift`, then Steps C1 and C2 again (as `corrected`; the shift is computed once)."""
    V = values(df)
    ok = np.isfinite(V['pp']) & np.isfinite(V['ph'])
    V = {v: a[ok] for v, a in V.items()}
    sh = shift(*cells, V, df['flash_tpc'].values.astype(int)[ok], np.full(ok.sum(), seg))

    def f(t):
        t = c2_fold(t[ok] - sh, P)
        return c2_fold(t - c1_fit(t, P)['mu'], P)
    return f
