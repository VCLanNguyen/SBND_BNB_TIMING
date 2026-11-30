"""Data / MC comparison per segment (tech note Sec. "Comparison as Shipped in Production"): data and MC after Step C2, MC area-normalised to the data.

- `compare`: fine bins ≈ `BIN_W` ns over ± P/2, merged outside the data core (`dyn_groups`), χ² with the statistical errors only
- `run_figure`: per run, top σ and σR − σL per time chunk by segment (`calibration/lib` `plot_helpers`, as `calibration/segmentation.ipynb`),
  bottom one density + Data/MC pair per segment (`results_data_mc_run<run>.png`)
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

import inputs
from common import samples
from common.samples import BIN_W, CORE_N, c1_fit, fit_bins
from common.segments import SEG_COLORS, run_segments
from common.style import FULL, RC, save_fig
from steps import mc_with_b

REBIN_MIN, REBIN_FRAC = 400, 0.0025                         # outside: merged outward until ≥ max(REBIN_MIN, REBIN_FRAC × data entries)
XLIM = (-10, 10)


def dyn_groups(x, n, x0, sc):
    """Index groups of the fine bins (centres x, data counts n): single bins inside the data core x0 ± `CORE_N` σ, merged outward outside; edge
    leftover → previous group."""
    thr = max(REBIN_MIN, REBIN_FRAC * float(np.sum(n)))
    core = np.where(np.abs(x - x0) < CORE_N * sc)[0]
    if not len(core):
        raise ValueError(f'no fine bin inside the data core {x0:.2f} ± {CORE_N} × {sc:.3f} ns')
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


def chi2_ndf(n, m, v):
    """Data n vs MC m (area-normalised to the data, MC stat. variance v) per bin → (χ², ndf): Neyman χ² as in the tech note calibration fits,
    Σ (n − m)² / (max(n, 1) + v), over the bins where data or MC is not empty; ndf = those bins − 1 (the area normalisation)."""
    ok = (n > 0) | (m > 0)
    return float(np.sum((n[ok] - m[ok]) ** 2 / (np.maximum(n[ok], 1) + v[ok]))), int(ok.sum()) - 1


def compare(p):
    """Data vs MC of one segment (`steps.prepare` output) → dict(e (edges), xc, wr (width / `BIN_W`), nG, mG (MC, area-normalised), vG (MC stat.
    variance), chi2 = `chi2_ndf`)."""
    e, G, nS = _binning(p)
    mR = np.histogram(p['mc_final'], e)[0].astype(float)
    s = nS.sum() / mR.sum()
    eG = np.array([e[g[0]] for g in G] + [e[G[-1][-1] + 1]])
    nG = np.array([nS[g].sum() for g in G])
    mG = np.array([mR[g].sum() for g in G]) * s
    vG = np.array([mR[g].sum() for g in G]) * s ** 2
    return dict(e=eG, xc=(eG[:-1] + eG[1:]) / 2, wr=np.diff(eG) / BIN_W, nG=nG, mG=mG, vG=vG,
                chi2=chi2_ndf(nG, mG, vG))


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


def _edge(v):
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
        ax_d.fill_between(e, _edge(m - eB), _edge(m + eB), step='pre', color=c, alpha=0.3, lw=0, label='True bucket unc.')
    ax_d.fill_between(e, _edge(m - eM), _edge(m + eM), step='pre', color='grey', alpha=0.5, lw=0, label='MC stat.')
    ax_d.stairs(m, e, color=c, lw=1.0, label='MC')
    ax_d.errorbar(a['xc'], a['nG'] / au, np.sqrt(a['nG']) / au, label='Data', **pt)
    ax_d.set_ylim(0, 1.75 * max(m.max(), (a['nG'] / au).max()))
    ax_d.yaxis.set_major_locator(MaxNLocator(nbins=5, prune='lower'))   # no 0 tick: it would sit on the ratio panel's top tick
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
        ax_r.fill_between(e, 1 - _edge(rB), 1 + _edge(rB), step='pre', facecolor='none', edgecolor=c, hatch='//////', lw=0)
    ax_r.fill_between(e, 1 - _edge(rM), 1 + _edge(rM), step='pre', color='grey', alpha=0.4, lw=0)
    ax_r.errorbar(a['xc'], a['nG'] / a['mG'], np.sqrt(a['nG']) / a['mG'], xerr=np.diff(e) / 2, **pt)
    ax_r.axhline(1, color='k', lw=0.6)
    r, er = a['nG'] / a['mG'], np.sqrt(a['nG']) / a['mG']
    lim = max(0.25, np.ceil(np.max(np.abs(r - 1) + er) * 20 - 1e-9) / 20)     # every point with its error inside, steps of 0.05
    ax_r.set_ylim(max(0, 1 - 1.05 * lim), 1 + 1.05 * lim)                      # 5 % margin: no point on the edge; a ratio is never negative
    ax_r.set(xlabel=xlabel, ylabel='Data / MC')
    for a_ in (ax_d, ax_r):
        a_.set_xlim(*xlim)
        a_.grid(alpha=0.3)


def run_series(fig, spec, run):
    """σ and σR − σL per time chunk by segment (`calibration/lib` `plot_helpers.segment_series`, as `calibration/segmentation.ipynb`)."""
    _, _, regs = samples.calib_repo()                         # + calibration/lib on sys.path
    from plot_helpers import segment_series
    from registry import assign_segments
    segment_series(fig, spec, assign_segments(samples.calibration(run), regs[run]), regs[run], run)


def run_figure(run, res, name='results_data_mc_run{run}'):
    """Per run: time series on top, data / MC pairs per segment (2 per row) (`res` = {seg: `compare` result}) → `<name>.png` (default
    `results_data_mc_run<run>.png`)."""
    plt.rcParams.update(RC)
    nrow = (len(run_segments(run)) + 1) // 2                 # data / MC pairs: 2 per row
    fig = plt.figure(figsize=(FULL, 10.2 * (1 + 0.725 * nrow) / 2.45))
    gs = fig.add_gridspec(2, 1, height_ratios=(1, 0.725 * nrow), hspace=0.42)
    run_series(fig, gs[0], run)
    bot = gs[1].subgridspec(nrow, 2, hspace=0.32, wspace=0.32)
    for j, (seg, title) in enumerate(run_segments(run).items()):
        cell = bot[j // 2, j % 2].subgridspec(2, 1, height_ratios=(2, 1), hspace=0.06)
        ax_d = fig.add_subplot(cell[0])
        ax_r = fig.add_subplot(cell[1], sharex=ax_d)
        panel(ax_d, ax_r, res[seg], SEG_COLORS[seg], title)
    path = f'{inputs.FIGURES}/{name.format(run=run)}.png'
    save_fig(fig, path)
    return path
