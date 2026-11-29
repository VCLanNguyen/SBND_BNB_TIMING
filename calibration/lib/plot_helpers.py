"""Plotting helpers of the figure notebooks (`calibration/overview.ipynb`, `calibration/segmentation.ipynb`).

- Figure style (rcParams, width, date axis): `common/style.py`, set by each notebook
- `segment_series`: σ and σR − σL per time chunk by segment with the median ± 3σ bands (segmentation and Data/MC figures)
- Per-chunk series: one flat line + error band per chunk; grey = transition chunk of the run registry (`ev=`)
- Segment colours (`SEG_COLORS_ALL`)
"""

import pandas as pd
import matplotlib.dates as mdates
from matplotlib.legend_handler import HandlerTuple
from matplotlib.ticker import FormatStrFormatter, NullLocator
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

from common.fit_primitives import asymmetric_gaussian
import event_timestamps_run1 as _ev1
import event_timestamps_run2 as _ev2
from common.segments import SEG_COLORS as _SEG_COLORS, UNSTABLE_COLOR, median_3sigma, seg_labels
from common.style import SIGMA_YLIM, style_time_axis

ASYM_COLORS = {'L': 'blue', 'R': 'red'}   # asym fit halves: σL blue, σR red
MAX_GAP_HOURS = 24.0                      # centre line broken across longer gaps

SEG_COLORS_ALL = {**_SEG_COLORS, **{s: UNSTABLE_COLOR for s in _ev1.UNSTABLE_SEGMENTS + _ev2.UNSTABLE_SEGMENTS}}   # unstable: black, as unsegmented chunks

def plot_center_line(ax, df_sub, y_col, color, start_col='start', end_col='end'):
    """Line through chunk centres, broken across gaps > `MAX_GAP_HOURS`."""
    d = df_sub.dropna(subset=[y_col]).sort_values(start_col).reset_index(drop=True)
    if len(d) < 2:
        return
    centers = d[start_col] + (d[end_col] - d[start_col]) / 2
    gap_hours = (d[start_col] - d[end_col].shift(1)) / pd.Timedelta(hours=1)
    group = (gap_hours > MAX_GAP_HOURS).cumsum()
    for _, g in pd.DataFrame({'center': centers, 'y': d[y_col], 'group': group}).groupby('group'):
        ax.plot(g['center'], g['y'], color=color, lw=1, alpha=0.8, zorder=4)


def time_axis(ax, xlim, fmt='%b\n%Y'):
    """Month ticks on a date axis (`style_time_axis` + one major tick per month, no minor ticks)."""
    style_time_axis(ax, xlim, xlabel=None, fmt=fmt)
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_minor_locator(NullLocator())
    ax.tick_params(which='both', top=False, right=True)
    ax.tick_params(which='major', length=4, width=0.8)
    ax.tick_params(which='minor', length=2)


def plot_chunk_series(ax, df, col, err_col=None, color=None, center=True, center_color='tab:blue', alpha=0.3, ev=None):
    """One flat line + error band (`err_col`, default `col` + '_err') per chunk.
    - `color=None`: blue stable / grey transition (`ev.is_transition`, `ev` required); else one fixed colour
    - `center`: centre line over the stable (non-transition) chunks
    - `ev`: run registry of the chunks (transition windows)
    """
    if color is None and ev is None:
        raise ValueError('plot_chunk_series: pass the run registry ev= (transition chunks) or a fixed color=')
    err_col = err_col or col + '_err'
    for _, row in df.iterrows():
        if pd.isna(row[col]):
            continue
        start, end = row['start'], row['end']
        x_date = pd.date_range(start=start, end=end, periods=5)
        c = color or ('tab:grey' if ev.is_transition(start, end) else 'tab:blue')
        ax.plot(x_date, [row[col]] * len(x_date), color=c, lw=1.5, zorder=3)
        ax.fill_between(x_date, row[col] - row[err_col], row[col] + row[err_col], color=c, alpha=alpha, linewidth=0, zorder=3)
    if center:
        stable = df if color else df[~ev.transition_mask(df)]
        plot_center_line(ax, stable, col, color or center_color)


def draw_asym_fit(ax, f, label):
    """Asym Gaussian of a `stacking.stacked_bunch_fit` result `f`: σL half (x < x0) blue, σR half red.
    - `label(side, sigma, err)` → legend text per half (side 'L' / 'R')
    """
    pa, ea, xx = f['pa'], f['ea'], f['xx']
    for side, i in (('L', 3), ('R', 4)):
        xs = xx[xx < pa[2]] if side == 'L' else xx[xx >= pa[2]]
        ax.plot(xs, f['k'] * asymmetric_gaussian(xs, *pa), color=ASYM_COLORS[side], lw=1.5, label=label(side, abs(pa[i]), ea[i]))


def segment_series(fig, spec, d, ev, run):
    """σ (top) and σR − σL (bottom) per time chunk of one run in the subplot spec `spec`: stable segments in their colours with the median ± 3σ band
    (`median_3sigma`), unstable segments and chunks without a segment in black, beam downtimes, Production Run 2A (Run 2), legend below
    → (ax_s, ax_a). `d` = `registry.assign_segments(stacking.load_calibration(csv), ev)`."""
    labels = seg_labels(ev)
    order = [s for s in labels if s not in ev.UNSTABLE_SEGMENTS]
    top = spec.subgridspec(2, 1, hspace=0.12)
    ax_s = fig.add_subplot(top[0])
    ax_a = fig.add_subplot(top[1], sharex=ax_s)
    run2a = _ev2.RUN2A   # Production Run 2A (not processed, red)
    x0 = run2a[0] if run == 2 else d['start'].min()
    for seg in order:
        g = d[d['seg'] == seg]
        for ax, col in ((ax_s, 'sigma'), (ax_a, 'rl_asym')):
            plot_chunk_series(ax, g, col, color=SEG_COLORS_ALL[seg], center=False)
    for seg in order:
        g = d[d['seg'] == seg]
        a, b = g['start'].min(), g['end'].max()
        for ax, col in ((ax_s, 'sigma'), (ax_a, 'rl_asym')):
            med, s3 = median_3sigma(g[col])
            ax.fill_between([a, b], med - s3, med + s3, color=SEG_COLORS_ALL[seg], alpha=0.07, lw=0, zorder=1)
            ax.plot([a, b], [med, med], color=SEG_COLORS_ALL[seg], ls=':', lw=1.2, zorder=5, label=f'{med:.2f} ± {s3:.2f} ns')
    unstable = [s for s in labels if s in ev.UNSTABLE_SEGMENTS]
    u = d[d['unsegmented'] | d['seg'].isin(unstable)]
    for ax, col in ((ax_s, 'sigma'), (ax_a, 'rl_asym')):
        if len(u):
            plot_chunk_series(ax, u, col, color=UNSTABLE_COLOR, center=False)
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
    ax_s.set_ylim(*SIGMA_YLIM[run])
    ax_s.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    ax_s.set_ylabel(r'$\sigma$ [ns]')
    ax_a.axhline(0, color='k', ls=':', lw=0.8)
    ax_a.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    ax_a.set_ylabel(r'$\sigma_R - \sigma_L$ [ns]')
    meds = {ax: ax.get_legend_handles_labels()[1] for ax in (ax_s, ax_a)}
    hs = [(Patch(color=SEG_COLORS_ALL[seg], alpha=0.15, lw=0), Line2D([], [], color=SEG_COLORS_ALL[seg], ls=':', lw=1.2)) for seg in order]
    ls = [f"{labels[seg]}\n$\\sigma$ = {ms}\n$\\sigma_R - \\sigma_L$ = {ma}" for seg, ms, ma in zip(order, meds[ax_s], meds[ax_a])]
    if len(u):
        hs.append(Line2D([], [], color=UNSTABLE_COLOR, lw=1.5))
        ls.append('\n'.join([labels[s] for s in unstable] + (['Not segmented'] if d['unsegmented'].any() else [])) + '\n(not stacked)')
    ax_a.legend(hs, ls, handler_map={tuple: HandlerTuple(ndivide=1)}, loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=len(hs),
                title='Segment Median ± 3σ', handlelength=1.2, handletextpad=0.4, columnspacing=1.0, frameon=True, fancybox=False,
                edgecolor='0.6', framealpha=1)
    fig.align_ylabels([ax_s, ax_a])
    return ax_s, ax_a
