"""Figures of the tech note Sec. "How to Prepare Data and MC": one figure per step (`results_mc_build_<step>.png` in `inputs.FIGURES`).

- Every figure: 1-3 panels (Before | Draw | After), density or fraction per bin; MC products in the segment colour, added draws in purple,
  references in grey
- Input = `prepare` dict of the notebook (all step outputs of one segment)
"""
import numpy as np
import matplotlib.pyplot as plt

import inputs
from steps import CORE_N, COSMIC_FRAC_MIN, MC_P, c2_fold

FULL = 6.3                                                  # tech note text width [in]
RC = {'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 7, 'legend.fontsize': 6, 'xtick.labelsize': 7,
      'ytick.labelsize': 7, 'legend.title_fontsize': 6, 'hatch.linewidth': 0.5}
SEG_COLORS = {'before_a': 'tab:blue', 'before_c': 'tab:olive', 'during': 'tab:orange', 'after': 'tab:purple',
              'wide': 'tab:cyan', 'normal_a': 'tab:green', 'normal_b': 'tab:brown', 'narrow': 'tab:pink'}
CA = 'tab:purple'                                           # added draws (t_b', δ_TDC)
G = 'grey'                                                  # references
W = (-10, 10)
X0 = "$T_\\mathrm{matched\\,\\nu} - t_b + t_b'$ [ns]"
X1 = "$T_\\mathrm{matched\\,\\nu} - t_b + t_b' + \\delta_\\mathrm{TDC}$ [ns]"
GSPILL = (1000, 1100)                                       # M2 Before: zoom on a few of the 81 generator buckets
C2_ZOOM = 30.0                                              # C2: before fold shown in ± this [ns], overflow bins beyond


def hist(a, x, lab, rng, w, c):
    bins = np.arange(rng[0], rng[1] + w / 2, w)
    h = np.histogram(x, bins)[0] / (len(x) * w)
    a.stairs(h, bins, color=c, lw=1.0, label=lab)
    return h.max()


def step(name, panels, log=False, widths=None):
    """One figure: panels = (title, draw(ax) → max, x label[, y label]), `widths` = relative panel widths (default 1 each; panel of width 1 =
    a third of the text width); saved as `results_mc_build_<name>.png`."""
    plt.rcParams.update(RC)
    widths = widths or [1] * len(panels)
    fig, ax = plt.subplots(1, len(panels), figsize=(FULL * sum(widths) / 3, 2.2), gridspec_kw=dict(width_ratios=widths))
    for a, pn in zip(np.atleast_1d(ax), panels):
        title, draw, xl = pn[:3]
        yl = pn[3] if len(pn) > 3 else 'Density [1/ns]'
        mx = draw(a)
        a.set(title=title, xlabel=xl, ylabel=yl, ylim=(0, 1.45 * mx))
        if log or a.get_yscale() == 'log':
            a.set(yscale='log', ylim=(0.5, 20 * mx) if yl.startswith('Slices') else (1e-4, 300 * mx) if yl.startswith('Fraction') else (1e-5, 20 * mx))
        a.title.set_size(8)
        a.grid(alpha=0.3)
        a.legend(loc='upper right', fontsize=5, handlelength=1.2, borderpad=0.3, labelspacing=0.2)
    fig.tight_layout(w_pad=1.0)
    path = f'{inputs.FIGURES}/results_mc_build_{name}.png'
    fig.savefig(path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    return path


def fig_m2(p):
    """M2: generator spill (zoom) | t_b' draws and b | MC time with the true bucket vs the generator bucket."""
    C, T, Tm, tb = p['color'], p['T'], p['T'] - p['t_b'], p['t_b_new']
    gen = Tm + c2_fold(p['t_b'] - p['comb'], MC_P)          # T − t_b + generator bucket offset
    F = tuple(np.round(np.median(Tm)) + np.array(W))

    def b_draw(a):
        mx = hist(a, tb, "$t_b'$ draws", W, 0.25, CA)
        a.plot(p['tt'], p['ff'] / np.trapezoid(p['ff'], p['tt']), color='k', lw=0.8, ls='--', label='$b$ (Tab. 10)')
        return mx

    def after(a):
        hist(a, gen, 'Generator bucket', F, 0.25, G)
        return hist(a, Tm + tb, 'True bucket', F, 0.25, C)
    return step('m2', [('Before: generator spill (zoom)', lambda a: hist(a, T, 'MC, 81 buckets', GSPILL, 0.5, G), '$T_\\mathrm{matched\\,\\nu}$ [ns]'),
                       ("Draw $t_b'$ from $b$", b_draw, "$t_b'$ [ns]"),
                       ('After: one true bucket from raw RWM traces', after, X0)])


def fig_m3(p):
    """M3: without the TDC box | δ_TDC draws | with the TDC box."""
    C, x0, x1 = p['color'], p['T'] - p['t_b'] + p['t_b_new'], p['matched_time']
    F = tuple(np.round(np.median(p['T'] - p['t_b'])) + np.array(W))

    def after(a):
        hist(a, x0, 'No TDC box', F, 0.25, G)
        return hist(a, x1, 'With TDC box', F, 0.25, C)
    return step('m3', [('Before: no TDC box', lambda a: hist(a, x0, 'No TDC box', F, 0.25, G), X0),
                       ('Draw $\\delta_\\mathrm{TDC}$', lambda a: hist(a, p['box'], '$\\delta_\\mathrm{TDC}$ draws', (-1, 1), 0.05, CA),
                        '$\\delta_\\mathrm{TDC}$ [ns]'),
                       ('After: with TDC box', after, X1)])


def fig_u1(p):
    """U1: 1 − f_cos of the unmatched slices with the cut | time of the two categories relative to the nearest MC bucket (illustration:
    T − comb phase − MC fitted mean of C1, folded at the generator period)."""
    C, cf, cos = p['color'], p['u_cf'], p['u_cosmic']
    tu = c2_fold(p['u_T'] - p['comb'] - p['c1_mc']['mu'], MC_P)

    def cf_draw(a):
        lo = 1e-8                                           # first bin: f_cos = 1 exactly (1 − f_cos = 0 on the log axis); smallest 1 − f_cos < 1 is ~1e-7
        b_ = np.logspace(np.log10(lo), 0, 65)
        g = np.where(cf >= 1, lo * 1.01, np.clip(1 - cf, b_[1], 1))
        h = a.hist([g[~cos], g[cos]], b_, stacked=True, color=[G, C],
                   label=[f'Unmatched beam-related, dropped ({(~cos).sum()})', f'Unmatched cosmic, kept ({cos.sum()})'])[0]
        a.axvline(b_[1], color='k', ls='--', lw=0.8, label='Cut $f_\\mathrm{cos}$ = 1')
        a.set_xscale('log')
        a.set_yscale('log')
        return h[-1].max()

    def tu_draw(a):
        r = (-MC_P / 2, MC_P / 2)
        return max(hist(a, tu[~cos], f'Unmatched beam-related ({(~cos).sum()})', r, 1.0, G),
                   hist(a, tu[cos], f'Unmatched cosmic ({cos.sum()})', r, 1.0, C))
    return step('u1', [('Cut on $f_\\mathrm{cos}$', cf_draw, '$1 - f_\\mathrm{cos}$ (first bin: $f_\\mathrm{cos} = 1$)', 'Slices'),
                       ('Time of the unmatched slices', tu_draw, 'Time $-$ nearest MC bucket [ns]')], widths=[1.5, 1])


def _fit_draw(a, f, x0):
    t = np.linspace(x0 - CORE_N * f['s'], x0 + CORE_N * f['s'], 400)      # curve only inside the fit window
    a.plot(t, (f['a'] * np.exp(-0.5 * ((t - x0) / f['s']) ** 2) + f['b']) / (f['N'] * f['w']), color='tab:red', lw=0.8,
           label=f"Fit, $\\sigma$ {f['s']:.2f} ns")
    a.axvspan(x0 - CORE_N * f['s'], x0 + CORE_N * f['s'], color='tab:red', alpha=0.08)


def _c1(name, x, f, P, lab, c, xl_before, xl_after):
    x0 = f['mu']

    def before(a):
        mx = hist(a, c2_fold(x - x0, P) + x0, f'{lab} before', (x0 - 5, x0 + 5), 0.25, G)
        _fit_draw(a, f, x0)
        a.axvline(x0, color='tab:red', ls='--', lw=0.8, label=f'Fit mean {x0:+.3f} ns' if abs(x0) < 10 else f'Fit mean {x0:.2f} ns')
        return mx

    def after(a):
        mx = hist(a, c2_fold(x - x0, P), f'{lab} after', (-5, 5), 0.25, c)
        _fit_draw(a, f, 0.0)
        a.axvline(0, color='tab:red', ls='--', lw=0.8, label='Fit mean 0')
        return mx
    return step(name, [(f'{lab} before', before, xl_before), (f'{lab} after', after, xl_after)])


def fig_c1(p):
    """C1: data before | after, MC before | after, each with its Gaussian + flat fit and fit window."""
    P = p['P']
    return [_c1('c1_data', p['data_time'], p['c1_data'], P, 'Data', 'k', 'Data time [ns]', 'Data time [ns]'),
            _c1('c1_mc', p['mc_time'], p['c1_mc'], P, 'MC', p['color'], "$T - t_b + t_b' + \\delta_\\mathrm{TDC}$ [ns]", 'MC time [ns]')]


def fig_c2(p):
    """C2: MC before the fold (± `C2_ZOOM` ns, one overflow bin per side) vs after the fold, stacked by group; % of all MC slices."""
    C, P, isc = p['color'], p['P'], p['mc_is_cosmic']
    r1 = p['mc_time'] - p['c1_mc']['mu']
    far = np.abs(r1) > P / 2
    WP = 100 / len(r1)
    grp = [~isc & ~far, ~isc & far, isc]
    X, OW = C2_ZOOM, 2.0
    plt.rcParams.update(RC)
    fig, a = plt.subplots(1, 1, figsize=(FULL * 1.5 / 3, 2.4))
    a.axvspan(-P / 2, P / 2, color='tab:blue', alpha=0.1, label='Fold window $\\pm P/2$', zorder=0)
    a.hist(r1, np.arange(-X, X + 0.01, 0.5), weights=np.full(len(r1), WP), histtype='step', color=G, lw=0.8, zorder=1, label='Before fold (100 %)')
    for sgn in (-1, 1):                                     # overflow: everything beyond ± X in one bin per side
        a.bar(sgn * (X + OW / 2), (sgn * r1 > X).sum() * WP, width=OW, color='none', edgecolor=G, lw=0.8, zorder=1)
    a.hist([c2_fold(r1[m], P) for m in grp], p['c1_mc']['edges'], weights=[np.full(m.sum(), WP) for m in grp], stacked=True, color=[C, CA, G],
           zorder=2, label=[f'After fold: truth-matched, already inside ({100 * grp[0].mean():.2f} %)',
                            f'After fold: truth-matched, moved in ({100 * grp[1].mean():.2f} %)',
                            f'After fold: unmatched cosmic ({100 * grp[2].mean():.2f} %)'])
    a.set(yscale='log', title='Without vs with fold', xlabel='MC time [ns]', ylabel='Fraction / 0.5 ns [%]', ylim=(1e-4, 3e4),
          xlim=(-X - OW - 1, X + OW + 1))
    a.grid(alpha=0.3)
    h, l = a.get_legend_handles_labels()
    o = [next(i for i, t in enumerate(l) if t.startswith(k)) for k in ('Before fold', 'Fold window', 'After fold: truth-matched, already',
                                                                       'After fold: truth-matched, moved', 'After fold: unmatched')]
    a.legend([h[i] for i in o], [l[i] for i in o], loc='upper right', fontsize=5, handlelength=1.2, borderpad=0.3, labelspacing=0.2)
    fig.tight_layout()
    path = f'{inputs.FIGURES}/results_mc_build_c2.png'
    fig.savefig(path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    return path
