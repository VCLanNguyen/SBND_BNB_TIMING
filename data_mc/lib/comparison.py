"""Data / MC comparison per segment (tech note Sec. "Comparison as Shipped in Production"): data and MC after Step C2, MC area-normalised to the data.

- `compare`: fine bins ≈ `BIN_W` ns over ± P/2, merged outside the data core (`dyn_groups`), χ² with the statistical errors only
- `run_figure`: per run, top σ and σR − σL per time chunk by segment (`calibration/lib` `plot_helpers`, as `calibration/segmentation.ipynb`),
  bottom one density + Data/MC pair per segment (`results_data_mc_run<run>.png`)
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FormatStrFormatter

import inputs
from common.segments import SEGMENTS, SEG_NAMES
from figures import FULL, RC, SEG_COLORS
from steps import BIN_W, c1_fit, fit_bins, mc_with_b

SEGS = {run: {s: SEG_NAMES[s] for r, s in SEGMENTS if r == run} for run in (1, 2)}   # stable segments, tech note names
SEG_LABELS = {1: {s: SEG_NAMES[s] + (' (Unstable)' if s == 'before_b' else '') for s in ('before_a', 'before_b', 'before_c', 'during', 'after')},
              2: SEGS[2]}                                   # time series: with the unstable segment
SEG_YLIM = {1: (1.45, 2.65), 2: (1.25, 2.1)}                # σ axis of the time series
FINE_N = 2.5                                                # single fine bins inside the data core x0 ± this × σ
REBIN_MIN, REBIN_FRAC = 400, 0.0025                         # outside: merged outward until ≥ max(REBIN_MIN, REBIN_FRAC × data entries)
XLIM = (-10, 10)


def dyn_groups(x, n, x0, sc):
    """Index groups of the fine bins (centres x, data counts n): single bins inside x0 ± `FINE_N` σ, merged outward outside; edge leftover →
    previous group."""
    thr = max(REBIN_MIN, REBIN_FRAC * float(np.sum(n)))
    core = np.where(np.abs(x - x0) < FINE_N * sc)[0]
    groups = [[i] for i in core]
    for side in (range(core[0] - 1, -1, -1), range(core[-1] + 1, len(x))):
        S, g = [], []
        for i in side:
            g.append(i)
            if n[g].sum() >= thr:
                S.append(g)
                g = []
        if g:
            (S[-1].extend(g) if S else S.append(g))
        groups += [sorted(s) for s in S]
    return sorted(groups)


def _binning(p):
    """Fine bins of the comparison (`fit_bins`), their groups (`dyn_groups` on the data core) and the data counts per fine bin."""
    e = fit_bins(p['P'])
    x = (e[:-1] + e[1:]) / 2
    nS = np.histogram(p['data_final'], e)[0].astype(float)
    f = c1_fit(p['data_final'], p['P'])
    return e, dyn_groups(x, nS, f['mu'], f['s']), nS


def compare(p):
    """Data vs MC of one segment (`steps.prepare` output) → dict(e (edges), xc, wr (width / `BIN_W`), nG, mG (MC, area-normalised), vG (MC stat.
    variance), chi2 = (Σ (nG − mG)² / (max(nG, 1) + vG), bins))."""
    e, G, nS = _binning(p)
    mR = np.histogram(p['mc_final'], e)[0].astype(float)
    s = nS.sum() / mR.sum()
    eG = np.array([e[g[0]] for g in G] + [e[G[-1][-1] + 1]])
    nG = np.array([nS[g].sum() for g in G])
    mG = np.array([mR[g].sum() for g in G]) * s
    vG = np.array([mR[g].sum() for g in G]) * s ** 2
    return dict(e=eG, xc=(eG[:-1] + eG[1:]) / 2, wr=np.diff(eG) / BIN_W, nG=nG, mG=mG, vG=vG,
                chi2=(float(np.sum((nG - mG) ** 2 / (np.maximum(nG, 1) + vG))), len(nG)))


def b_band(p_cmp, p, V, post=None, log=print):
    """MC error from the true bucket b, per comparison bin of `compare(p_cmp)` (MC area-normalised to the data): the MC of `prepare` dict p
    redone with each b of the true bucket error variants V (`inputs.true_bucket_variants`, same random numbers, `steps.mc_with_b`, then
    `post` = e.g. the bias correction of the MC), Δ to the MC with the reference b; per error group the largest |Δ| (window: larger side),
    statistics = std over the bootstrap b, time = scatter between the time-slice b beyond statistics; all in quadrature (no ripple term)
    → dict(total, <group>: per-bin error)."""
    e, G, nS = _binning(p_cmp)
    post = post or (lambda t: t)

    def mg(ff):
        mR = np.histogram(post(mc_with_b(p, V['tt'], ff)), e)[0].astype(float)
        return np.array([mR[g].sum() for g in G]) * nS.sum() / mR.sum()
    m0 = mg(V['ref'])
    grp = {}
    for g, ff in zip(V['var_group'], V['var']):
        grp.setdefault(str(g), []).append(np.abs(mg(ff) - m0))
    E = {g: np.max(a, 0) for g, a in grp.items()}
    E['window'] = np.maximum(E.pop('window lo', 0.0), E.pop('window hi', 0.0))
    E['stat'] = np.array([mg(ff) for ff in V['boot']]).std(0)
    ms = np.array([mg(ff) for ff in V['slc']])
    E['time'] = np.sqrt(np.maximum(ms.var(0, ddof=1) - np.mean(E['stat'][None, :] ** 2 / V['slc_frac'][:, None], 0), 0.0))
    total = np.sqrt(sum(x ** 2 for x in E.values()))
    log(f"Run {p['run']} {p['seg']}: true bucket band {len(V['var'])} variants, {len(V['boot'])} bootstrap, {len(V['slc'])} time slices; "
        f"largest relative error {np.max(total / np.maximum(m0, 1)):.3f}")
    return dict(total=total, **E)


def _edge(e, v):
    return np.append(v[0], v)                               # values on the bin edges for fill_between(step='pre')


def panel(ax_d, ax_r, a, c, title, xlim=XLIM, xlabel='$t - x_{0,k}$ [ns]'):
    """Density (top: data points, MC, true bucket error band (`a['band']`, if set; shaded) and MC stat. (grey)) and Data/MC (bottom; band hatched)
    of one `compare` result; χ² (statistical errors only) as a legend line."""
    au = a['wr'] * a['nG'].sum()
    e = a['e']
    m, eM = a['mG'] / au, np.sqrt(a['vG']) / au
    pt = dict(fmt='o', ms=2, lw=0.6, color='black', zorder=10)
    if 'band' in a:
        eB = a['band'] / au
        ax_d.fill_between(e, _edge(e, m - eB), _edge(e, m + eB), step='pre', color=c, alpha=0.3, lw=0, label='True bucket unc.')
    ax_d.fill_between(e, _edge(e, m - eM), _edge(e, m + eM), step='pre', color='grey', alpha=0.5, lw=0, label='MC stat.')
    ax_d.stairs(m, e, color=c, lw=1.0, label='MC')
    ax_d.errorbar(a['xc'], a['nG'] / au, np.sqrt(a['nG']) / au, label='Data', **pt)
    ax_d.set_ylim(0, 1.75 * max(m.max(), (a['nG'] / au).max()))
    ax_d.set_title(title, color=c, fontweight='bold', pad=3)
    ax_d.plot([], [], ' ', label=rf"$\chi^2$/ndf {a['chi2'][0]:.0f}/{a['chi2'][1]}")
    ax_d.set_ylabel('Density [a.u.]')
    ax_d.tick_params(labelbottom=False)
    h, l = ax_d.get_legend_handles_labels()
    o = [l.index(n) for n in ('Data', 'MC', 'True bucket unc.', 'MC stat.') if n in l] + [next(i for i, t in enumerate(l) if t.startswith('$\\chi'))]
    ax_d.legend([h[i] for i in o], [l[i] for i in o], loc='upper left', fontsize=5, handlelength=1.2, borderpad=0.3, labelspacing=0.2)
    rM = np.sqrt(a['vG']) / a['mG']
    if 'band' in a:
        rB = a['band'] / a['mG']
        ax_r.fill_between(e, 1 - _edge(e, rB), 1 + _edge(e, rB), step='pre', facecolor='none', edgecolor=c, hatch='//////', lw=0)
    ax_r.fill_between(e, 1 - _edge(e, rM), 1 + _edge(e, rM), step='pre', color='grey', alpha=0.4, lw=0)
    ax_r.errorbar(a['xc'], a['nG'] / a['mG'], np.sqrt(a['nG']) / a['mG'], xerr=np.diff(e) / 2, **pt)
    ax_r.axhline(1, color='k', lw=0.6)
    r, er = a['nG'] / a['mG'], np.sqrt(a['nG']) / a['mG']
    lim = max(0.25, np.ceil(np.max(np.abs(r - 1) + er) * 20 - 1e-9) / 20)     # every point with its error inside, steps of 0.05
    ax_r.set_ylim(1 - lim, 1 + lim)
    ax_r.set(xlabel=xlabel, ylabel='Data / MC')
    for a_ in (ax_d, ax_r):
        a_.set_xlim(*xlim)
        a_.grid(alpha=0.3)


def run_series(fig, spec, run):
    """σ and σR − σL per time chunk by segment, median ± 3σ bands, legend below (as `calibration/segmentation.ipynb`)."""
    stacking, _, regs = inputs.calib_repo()
    from plot_helpers import plot_chunk_series, time_axis
    from registry import assign_segments
    ev = regs[run]
    d = assign_segments(stacking.load_calibration(inputs.CALIB_CSV[run]), ev)
    labels = SEG_LABELS[run]
    order = [s for s in labels if s not in ev.UNSTABLE_SEGMENTS]
    top = spec.subgridspec(2, 1, hspace=0.12)
    ax_s = fig.add_subplot(top[0])
    ax_a = fig.add_subplot(top[1], sharex=ax_s)
    run2a = (regs[2].t00_run2a_start, regs[2].t00_run2a_end)
    x0 = run2a[0] if run == 2 else d['start'].min()
    for seg in order:
        g = d[d['seg'] == seg]
        for ax, col in ((ax_s, 'sigma'), (ax_a, 'rl_asym')):
            plot_chunk_series(ax, g, col, color=SEG_COLORS[seg], center=False)
    for seg in order:
        g = d[d['seg'] == seg]
        a, b = g['start'].min(), g['end'].max()
        for ax, col in ((ax_s, 'sigma'), (ax_a, 'rl_asym')):
            q16, med, q84 = g[col].quantile([0.16, 0.5, 0.84])
            sig = (q84 - q16) / 2
            ax.fill_between([a, b], med - 3 * sig, med + 3 * sig, color=SEG_COLORS[seg], alpha=0.07, lw=0, zorder=1)
            ax.plot([a, b], [med, med], color=SEG_COLORS[seg], ls=':', lw=1.2, zorder=5, label=f'{med:.2f} ± {3 * sig:.2f} ns')
    u = d[d['unsegmented'] | d['seg'].isin(ev.UNSTABLE_SEGMENTS)]
    for ax, col in ((ax_s, 'sigma'), (ax_a, 'rl_asym')):
        if len(u):
            plot_chunk_series(ax, u, col, color='k', center=False)
        for line in ax.get_lines():
            if line.get_linestyle() == '-':
                line.set_linewidth(0.8)
        ev.plot_extended_downtime(ax)
        if run == 2:
            ax.axvspan(*run2a, color='tab:red', alpha=0.1, lw=0)
        time_axis(ax, (x0, d['end'].max()))
    ax_s.tick_params(labelbottom=False)
    if run == 2:
        ax_s.text(run2a[0] + (run2a[1] - run2a[0]) / 2, 0.5, 'Production Run 2A\n(not processed)', transform=ax_s.get_xaxis_transform(),
                  ha='center', va='center', color='tab:red', fontsize=7)
    ax_s.set_ylim(*SEG_YLIM[run])
    ax_s.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    ax_s.set_ylabel(r'$\sigma$ [ns]')
    ax_a.axhline(0, color='k', ls=':', lw=0.8)
    ax_a.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    ax_a.set_ylabel(r'$\sigma_R - \sigma_L$ [ns]')
    meds = {ax: ax.get_legend_handles_labels()[1] for ax in (ax_s, ax_a)}
    hs = [(Patch(color=SEG_COLORS[seg], alpha=0.15, lw=0), Line2D([], [], color=SEG_COLORS[seg], ls=':', lw=1.2)) for seg in order]
    ls = [f"{labels[seg]}\n$\\sigma$ = {ms}\n$\\sigma_R - \\sigma_L$ = {ma}" for seg, ms, ma in zip(order, meds[ax_s], meds[ax_a])]
    ax_a.legend(hs, ls, handler_map={tuple: HandlerTuple(ndivide=1)}, loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=len(order),
                title='Segment Median ± 3σ', handlelength=1.2, handletextpad=0.4, columnspacing=1.0, frameon=True, fancybox=False,
                edgecolor='0.6', framealpha=1)
    fig.align_ylabels([ax_s, ax_a])


def run_figure(run, res, name='results_data_mc_run{run}'):
    """Per run: time series on top, 2 × 2 data / MC pairs per segment (`res` = {seg: `compare` result}) → `<name>.png` (default
    `results_data_mc_run<run>.png`)."""
    inputs.calib_repo()
    import plot_helpers                                     # noqa: F401  `calibration/lib` figure helpers set their own rcParams at import
    plt.rcParams.update(RC)
    fig = plt.figure(figsize=(FULL, 10.2))
    gs = fig.add_gridspec(2, 1, height_ratios=(1, 1.45), hspace=0.42)
    run_series(fig, gs[0], run)
    bot = gs[1].subgridspec(2, 2, hspace=0.32, wspace=0.32)
    for j, (seg, title) in enumerate(SEGS[run].items()):
        cell = bot[j // 2, j % 2].subgridspec(2, 1, height_ratios=(2, 1), hspace=0.06)
        ax_d = fig.add_subplot(cell[0])
        ax_r = fig.add_subplot(cell[1], sharex=ax_d)
        panel(ax_d, ax_r, res[seg], SEG_COLORS[seg], title)
    path = f'{inputs.FIGURES}/{name.format(run=run)}.png'
    fig.savefig(path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    return path
