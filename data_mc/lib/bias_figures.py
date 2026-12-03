"""Figures of the tech note Sec. "Data/MC Bias Correction" and its appendices "Data/MC Bias Correction Variables" and "Data/MC Bias Correction
Blocks" (in `inputs.FIGURES`).

- `bias_fig`: x0 bias of one variable in data (`slice_corr_x0_bias.png`)
- `data_mc_fig`: x0 bias per variable, data vs MC, before / after the correction (`slice_corr_x0_data_mc_{before,after}.png`)
- `before_after_fig`: slice time before / after the correction, MC and data (`slice_corr_before_after.png`)
- `variables_cache`: per-slice values of every variable in data and MC, cached (`OUT/bias_correction/variables.npz` + input stamp
  `variables.json`, as the correction CSVs) so the variables figures can be redrawn without the slices
- `variables_fig`: data vs MC distribution of each variable, by detector source (`slice_corr_data_mc_{tpc,tpc_charge,pds,combined}.png`)
- `block_fig`: shift of one block, data vs MC (`slice_corr_block<NN>_<u>[_<v>].png`, NN = tech note Block = CSV `block` + 1)
"""
import os

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

import inputs
from bias_correction_fit import WIN_N, bias_edges, bin_index, spec_of, x0_all, x0_bias, x0_cells
from comparison import chi2_ndf, panel
from common.bias_correction import PLOT_VARS, VARS, cells_eval, folder, input_stamp
from common.io import atomic, clear_stamp, stamp_matches, write_stamp
from common.style import FULL, RC, save_fig

LAB = {'ax': '|Vertex $x$| [cm]', 'pp': '$\\log_{10}$ particle prop. time [ns]', 'ph': 'Photon prop. time [ns]', 'flash_wy': 'Flash width $y$ [cm]',
       'flash_wz': 'Flash width $z$ [cm]', 'y': 'Vertex $y$ [cm]', 'flash_y': 'Flash centre $y$ [cm]', 'z': 'Vertex $z$ [cm]',
       'flash_z': 'Flash centre $z$ [cm]', 'dz': 'Flash $z$ $-$ vertex $z$ [cm]', 'pe': '$\\log_{10}$ flash PE', 'q': '$\\log_{10}$ slice charge',
       'pe_q': '$\\log_{10}$ flash PE / slice charge', 'acx': '|Charge centre $x$| [cm]', 'cwx': 'Charge width $x$ [cm]',
       'cy': 'Charge centre $y$ [cm]', 'cz': 'Charge centre $z$ [cm]', 'cwy': 'Charge width $y$ [cm]', 'cwz': 'Charge width $z$ [cm]',
       'score': 'BFM score', 'chi2': 'BFM $\\chi^2$'}
C_DATA, C_MC = 'k', 'tab:red'                              # not segment colours: every segment together
C_AFTER = 'navy'                                           # before / after figure: after the correction (before = black)
BIAS_C = ('navy', 'goldenrod')                             # x0 bias figure: lowest / highest bin
BIAS_VAR, BIAS_BIN_W, BIAS_LIM = 'pp', 0.25, 10            # x0 bias figure: variable, slice time bin [ns], x range ± [ns]
EB = np.arange(-9, 9.001, 0.25)                            # before / after figure: slice time bins [ns], inside ± P/2
VAR_FIGS = {'tpc': ['ax', 'y', 'z', 'q'], 'tpc_charge': ['acx', 'cwx', 'cy', 'cwy', 'cz', 'cwz'],
            'pds': ['pe', 'flash_y', 'flash_z', 'flash_wy', 'flash_wz'], 'combined': ['pp', 'ph', 'pe_q', 'dz', 'score', 'chi2']}
# variables figures by detector source, 2 columns: TPC vertex + slice charge; TPC charge centre | width per axis; PDS; TPC and PDS
VAR_CACHE = 'variables.npz'                                # `variables_cache` file in `OUT/bias_correction`
VAR_BINS, VAR_Q = 30, (0.5, 99.5)                          # variables figures: uniform bins over this data quantile range [%]


def _save(fig, name):
    path = f'{inputs.FIGURES}/{name}.png'
    save_fig(fig, path)
    return path


def bias_fig(s, v=BIAS_VAR):
    """x0 bias of `v` in the data before the correction: distribution of `v` with its lowest / highest equal-count bin (left), slice time of these
    two bins with their x0 and ± win window (middle), x0 bias of every bin at its median `v` (right) → (path, x0 bias of the lowest / highest bin)."""
    plt.rcParams.update(RC)
    r, val = s['r0'], s['V'][v]
    e = bias_edges(val)
    xa = x0_all(r, s['win'])
    ok = np.isfinite(val)
    k = bin_index(val[ok], e)
    b = np.arange(-BIAS_LIM, BIAS_LIM + BIAS_BIN_W / 2, BIAS_BIN_W)
    fig, (a_v, a, a_b) = plt.subplots(1, 3, figsize=(FULL, 2.0), gridspec_kw=dict(wspace=0.42))
    lo = np.percentile(val[ok], 0.1)                       # lowest edge = data minimum (far tail): x axis from the 0.1 % quantile
    bv = np.linspace(lo, e[-1], 61)
    hv = np.histogram(val[ok], bv)[0]
    a_v.stairs(hv / (hv.sum() * np.diff(bv)), bv, color='k', lw=0.8, label='All slices')
    out = []
    for j, c, lab in ((0, BIAS_C[0], 'Lowest bin'), (len(e) - 2, BIAS_C[1], 'Highest bin')):
        rj = r[ok][k == j]
        x0 = x0_all(rj, s['win']) - xa
        h = np.histogram(rj - xa, b)[0]
        edge = 10 ** e[j + (j == 0)] if LAB[v].startswith('$\\log_{10}$') else e[j + (j == 0)]     # inner bin edge in ns
        a_v.axvspan(max(e[j], lo), e[j + 1], color=c, alpha=0.25, lw=0, label=f"{lab}: {'<' if j == 0 else '>'} {edge:.2g} ns")
        a.stairs(h / (h.sum() * BIAS_BIN_W), b, color=c, lw=1.0, label=f'{lab}: $x_0 = {x0:+.2f}$ ns')
        a.axvline(x0, color=c, ls='--', lw=0.8)
        a.axvspan(x0 - s['win'], x0 + s['win'], color=c, alpha=0.12, lw=0)
        out.append(x0)
    a_v.set(xlim=(lo, e[-1]), xlabel=LAB[v], ylabel='Density [a.u.]')
    a.fill_between([], [], color='grey', alpha=0.25, lw=0, label=f"$\\pm {WIN_N:g}\\sigma$ window, $\\sigma = {s['win'] / WIN_N:.2f}$ ns")
    a.axvline(0, color='grey', lw=0.5)
    a.set(xlim=(-BIAS_LIM, BIAS_LIM), xlabel='$t - x_{0,k}$ [ns]', ylabel='Density [a.u.]')
    xb, eb, _ = x0_cells(r[ok], k, len(e) - 1, s['win'])
    xm = np.array([np.median(val[ok][k == j]) for j in range(len(e) - 1)])
    a_b.errorbar(xm, xb - xa, eb, fmt='o', ms=2, lw=0.6, color='k')
    for j, c in ((0, BIAS_C[0]), (len(e) - 2, BIAS_C[1])):
        a_b.errorbar(xm[j], xb[j] - xa, eb[j], fmt='o', ms=3.5, lw=0.6, color=c, zorder=3)
    a_b.axhline(0, color='grey', lw=0.5)
    a_b.set(xlim=(lo, e[-1]), xlabel=LAB[v], ylabel='$x_0$ bias [ns]')
    a_b.grid(alpha=0.3)
    for q in (a_v, a):
        q.set_ylim(0, q.get_ylim()[1] * (1.45 if q is a_v else 1.6))
        q.legend(loc='upper left', frameon=True, handlelength=1.2, fontsize=6)
        q.grid(alpha=0.3)
    return _save(fig, 'slice_corr_x0_bias'), out


def bias_curves(s, E):
    """x0 bias before (slice time) / after (corrected time) the correction of every variable on the bin edges E → {state: {variable: `x0_bias`}}."""
    return {st: {v: x0_bias(s[col], s['V'][v], E[v], s['win']) for v in E} for st, col in (('before', 'r0'), ('after', 'corrected'))}


def data_mc_fig(CD, CM, st):
    """x0 bias per variable (data bin edges), data black, MC red, Data vs MC χ² (data and MC stat.) in each plot; after: one y range for all
    plots → (path, {variable: (χ², ndf)})."""
    plt.rcParams.update(RC)
    vs = list(CD[st])
    nc = 4
    nr = int(np.ceil(len(vs) / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(FULL, 1.55 * nr), squeeze=False, gridspec_kw=dict(hspace=0.62, wspace=0.42))
    chi = {}
    for a, v in zip(axes.flat, vs):
        d, m = CD[st][v], CM[st][v]
        for q, c, lab, f in ((d, C_DATA, 'Data', 'o-'), (m, C_MC, 'MC', 's-')):
            a.errorbar(q['xc'][q['m']], q['x0'][q['m']], q['err'][q['m']], fmt=f, ms=1.6, lw=0.7, color=c, label=lab)
        ok = d['m'] & m['m']
        ch = np.sum((d['x0'][ok] - m['x0'][ok]) ** 2 / (d['err'][ok] ** 2 + m['err'][ok] ** 2))
        chi[v] = (ch, int(ok.sum()))
        a.axhline(0, color='grey', lw=0.5)
        a.text(0.04, 0.95, f'$\\chi^2$/ndf {ch:.0f}/{ok.sum()}', transform=a.transAxes, ha='left', va='top', fontsize=6)
        a.set_xlabel(LAB[v], labelpad=1)
        a.grid(alpha=0.3)
    for i in range(nr):
        axes[i, 0].set_ylabel('$x_0$ bias [ns]')
    if st == 'after':
        L = max(np.abs(np.r_[q['x0'][q['m']] + q['err'][q['m']], q['x0'][q['m']] - q['err'][q['m']]]).max() for C in (CD, CM) for q in C[st].values())
        for a in axes.flat[:len(vs)]:
            a.set_ylim(-1.2 * L, 1.9 * L)
    else:                                                  # headroom for the χ² text
        for a in axes.flat[:len(vs)]:
            lo, hi = a.get_ylim()
            a.set_ylim(lo, hi + 0.35 * (hi - lo))
    for a in axes.flat[len(vs):]:
        a.set_visible(False)
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', bbox_to_anchor=(0.5, 0.9), ncol=2, frameon=False, handlelength=1.6)
    return _save(fig, f'slice_corr_x0_data_mc_{st}'), chi


def time_hists(s):
    """Slice time before / after the correction on `EB` → {state: dict(n, x0, rms within ± win)}."""
    out = {}
    for st, col in (('before', 'r0'), ('after', 'corrected')):
        r = s[col]
        x0 = x0_all(r, s['win'])
        out[st] = dict(n=np.histogram(r, EB)[0].astype(float), x0=x0, rms=np.sqrt(np.mean((r[np.abs(r - x0) <= s['win']] - x0) ** 2)))
    return out


def before_after_fig(HM, HD):
    """MC (left) / data (right) slice time before (black) / after (navy) the correction: density (top), after / before (bottom, one range for
    both: bins with ≥ 1 % of the peak, at least ± 0.25, steps of 0.05); `time_hists` inputs → path."""
    plt.rcParams.update(RC)
    fig = plt.figure(figsize=(FULL, 3.0))
    gs = fig.add_gridspec(1, 2, wspace=0.32)
    w = np.diff(EB)
    Q = []
    for H in (HM, HD):
        nb, na = H['before']['n'], H['after']['n']
        Q.append(np.where(nb > 0, (na / na.sum()) / np.where(nb > 0, nb / nb.sum(), 1), np.nan))
    lim = max(0.25, max(np.ceil(np.nanmax(np.abs(q[H['before']['n'] >= 0.01 * H['before']['n'].max()] - 1)) * 20 - 1e-9) / 20
                        for q, H in zip(Q, (HM, HD))))
    for j, (H, q, title, tc) in enumerate(((HM, Q[0], 'MC', C_MC), (HD, Q[1], 'Data', C_DATA))):
        cell = gs[0, j].subgridspec(2, 1, height_ratios=(2, 1), hspace=0.06)
        a_d = fig.add_subplot(cell[0])
        a_r = fig.add_subplot(cell[1], sharex=a_d)
        nb, na = H['before']['n'], H['after']['n']
        for n, c, lab in ((nb, 'k', 'Before'), (na, C_AFTER, 'After')):
            a_d.stairs(n / (n.sum() * w), EB, color=c, lw=1.0, label=lab)
        a_d.set_ylim(0, 1.45 * max((nb / (nb.sum() * w)).max(), (na / (na.sum() * w)).max()))
        a_d.yaxis.set_major_locator(MaxNLocator(nbins=5, prune='lower'))
        a_d.set_title(title, color=tc, fontweight='bold', pad=3)
        a_d.set_ylabel('Density [a.u.]')
        a_d.tick_params(labelbottom=False)
        a_d.legend(loc='upper left', fontsize=6, handlelength=1.2, borderpad=0.3, labelspacing=0.2)
        a_r.stairs(q, EB, color=C_AFTER, lw=1.0)
        a_r.axhline(1, color='k', lw=0.6)
        a_r.set_ylim(max(0, 1 - 1.05 * lim), 1 + 1.05 * lim)
        a_r.set(xlabel='Slice time $t - x_{0,k}$ [ns]', ylabel='After / before')
        for a_ in (a_d, a_r):
            a_.set_xlim(EB[0], EB[-1])
            a_.grid(alpha=0.3)
    return _save(fig, 'slice_corr_before_after')


def variable_result(d, m):
    """Data vs MC distribution of one variable (`comparison.panel` input): `VAR_BINS` uniform bins over the data `VAR_Q` range (outside dropped),
    MC scaled to the data total, density per unit; χ² with data + MC stat. (`comparison.chi2_ndf`)."""
    d, m = d[np.isfinite(d)], m[np.isfinite(m)]
    e = np.linspace(*np.percentile(d, VAR_Q), VAR_BINS + 1)
    nD, nM = np.histogram(d, e)[0].astype(float), np.histogram(m, e)[0].astype(float)
    k = nD.sum() / nM.sum()
    mG, vG = nM * k, nM * k ** 2
    return dict(e=e, xc=0.5 * (e[1:] + e[:-1]), wr=np.diff(e), nG=nD, mG=mG, vG=vG, chi2=chi2_ndf(nD, mG, vG))


def variables_cache(sd=None, sm=None):
    """Per-slice values of every variable (`VARS` + `PLOT_VARS`) → {'data': {variable: array}, 'mc': {…}}: with the samples (`data_sample`,
    `mc_sample`) written to `OUT/bias_correction/VAR_CACHE` (+ input stamp), without read from it (raises if made from other inputs)."""
    p = f'{folder()}/{VAR_CACHE}'
    vs = VARS + PLOT_VARS
    if sd is None:
        if not stamp_matches(p[:-4] + '.json', input_stamp()):
            raise RuntimeError(f'{p}: missing or made from other inputs -- rerun bias_correction.ipynb 2. Slices')
        with np.load(p) as z:
            return {k: {v: z[f'{k}|{v}'] for v in vs} for k in ('data', 'mc')}
    os.makedirs(os.path.dirname(p), exist_ok=True)
    clear_stamp(p[:-4] + '.json')
    C = {k: {v: s['V'][v] for v in vs} for k, s in (('data', sd), ('mc', sm))}
    with atomic(p) as tmp:
        np.savez(tmp, **{f'{k}|{v}': a for k, c in C.items() for v, a in c.items()})
    write_stamp(p[:-4] + '.json', input_stamp())
    return C


def variables_fig(C, group):
    """Data vs MC distribution of the variables of `VAR_FIGS[group]`, one density + Data/MC pair each, 2 columns; `C` = `variables_cache`
    → (path, {variable: χ²})."""
    plt.rcParams.update(RC)
    vs = VAR_FIGS[group]
    res = {v: variable_result(C['data'][v], C['mc'][v]) for v in vs}
    nr = (len(vs) + 1) // 2
    fig = plt.figure(figsize=(FULL, 3.0 * nr))
    gs = fig.add_gridspec(nr, 2, hspace=0.32, wspace=0.32)
    for j, v in enumerate(vs):
        cell = gs[j // 2, j % 2].subgridspec(2, 1, height_ratios=(2, 1), hspace=0.06)
        ax_d = fig.add_subplot(cell[0])
        ax_r = fig.add_subplot(cell[1], sharex=ax_d)
        panel(ax_d, ax_r, res[v], C_MC, LAB[v].split(' [')[0], xlim=(res[v]['e'][0], res[v]['e'][-1]), xlabel=LAB[v])
    return _save(fig, f'slice_corr_data_mc_{group}'), {v: res[v]['chi2'] for v in vs}


def _curve_fig(td, tm):
    # 1D block: shift vs u, TPC 0 | TPC 1; colour = |x| band (black: no bands), solid data, dashed MC
    u, _, banded = spec_of(td)
    norm = plt.Normalize(0, 200)
    col = lambda lo, hi: plt.cm.viridis(norm((lo + hi) / 2)) if np.isfinite(hi) else 'k'
    fig, axes = plt.subplots(1, 2, figsize=(FULL, 1.75), sharey=True, gridspec_kw=dict(wspace=0.06))
    for t, a in enumerate(axes):
        for tb, ls, lw in ((td, '-', 0.9), (tm, '--', 0.7)):
            for (lo, hi), b in tb[tb['grp'] == t].groupby(['x_lo', 'x_hi']):
                a.plot(b['uc'], b['x0'], ls, lw=lw, color=col(lo, hi))
        a.set_xlabel(LAB[u], labelpad=1)
        a.set_title(f'TPC {t}', pad=2)
        a.grid(alpha=0.3)
    axes[0].set_ylabel('Shift [ns]')
    axes[0].legend(handles=[plt.Line2D([], [], color='grey', ls='-', label='Data'), plt.Line2D([], [], color='grey', ls='--', label='MC')],
                   frameon=False, handlelength=1.6)
    if banded:
        fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap='viridis'), ax=axes, label='|Vertex $x$| band centre [cm]', pad=0.015, fraction=0.04)
    return fig


def _map_panel(a, b, lim):
    # 2D block cells of one flash TPC and band → shift on a (u, v) grid (`cells_eval`), masked outside the cells' v range per u bin
    ub = b.groupby('uc')['vc'].agg(['min', 'max'])
    U, Vg = np.meshgrid(np.linspace(ub.index.min(), ub.index.max(), 90), np.linspace(ub['min'].min(), ub['max'].max(), 70))
    Z = cells_eval(U.ravel(), Vg.ravel(), b['uc'].values, b['vc'].values, b['x0'].values).reshape(U.shape)
    out = (Vg < np.interp(U, ub.index, ub['min'])) | (Vg > np.interp(U, ub.index, ub['max']))
    return a.pcolormesh(U, Vg, np.ma.masked_where(out, Z), cmap='RdBu_r', vmin=-lim, vmax=lim, shading='auto')


def _map_fig(td, tm):
    # 2D block: shift map per |x| band (columns); rows data TPC 0, data TPC 1, MC TPC 0, MC TPC 1
    u, v, _ = spec_of(td)
    bands = sorted(td[['x_lo', 'x_hi']].drop_duplicates().itertuples(index=False))
    rows = [('Data, TPC 0', td[td['grp'] == 0]), ('Data, TPC 1', td[td['grp'] == 1]), ('MC, TPC 0', tm[tm['grp'] == 0]), ('MC, TPC 1', tm[tm['grp'] == 1])]
    lim = np.percentile(np.abs(np.r_[td['x0'], tm['x0']]), 98)
    fig, axes = plt.subplots(len(rows), len(bands), figsize=(FULL, 3.9), sharex=True, sharey=True, squeeze=False,
                             gridspec_kw=dict(hspace=0.1, wspace=0.1))
    for i, (lab, t) in enumerate(rows):
        for j, (lo, hi) in enumerate(bands):
            b = t[(t['x_lo'] == lo) & (t['x_hi'] == hi)]
            if len(b):
                pm = _map_panel(axes[i, j], b, lim)
            if i == 0:
                axes[i, j].set_title(f'{lo:g}–{hi:g} cm', pad=2, fontsize=6)
            if j == 0:
                axes[i, j].set_ylabel(lab, fontsize=6)
    x_lo, x_hi = axes[0, 0].get_xlim()
    t = [x for x in axes[0, 0].get_xticks() if x_lo <= x <= x_hi]
    if len(t) > 2:   # narrow panels: keep the outer ticks so their labels don't overlap
        axes[0, 0].set_xticks(t[::len(t) - 1])
    fig.colorbar(pm, ax=axes, label='Shift [ns]', pad=0.015, fraction=0.03)
    fig.supxlabel(LAB[u], fontsize=7, y=0.0)
    fig.text(0.035, 0.5, LAB[v], rotation=90, va='center', ha='center', fontsize=7)
    return fig


def block_fig(k, td, tm):
    """Shift of block k (0-based), data cells `td` vs MC cells `tm`: 1D curve per flash TPC, or 2D map per flash TPC × |x| band → path."""
    plt.rcParams.update(RC)
    u, v, _ = spec_of(td)
    fig = (_map_fig if v else _curve_fig)(td, tm)
    return _save(fig, f'slice_corr_block{k + 1:02d}_{u}' + (f'_{v}' if v else ''))
