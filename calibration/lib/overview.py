"""Calibration outputs per time chunk vs time (tech note Sec. "Calibration Results", Fig. calib_results_overview): values and axis ranges,
beam-condition markers and their legend handles; also used by the SBND vs raw AD comparison (`true_bucket/sbnd_vs_ad.ipynb`)."""
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import event_timestamps_run1 as ev1
import event_timestamps_run2 as ev2
from plot_helpers import CONDITION_HANDLES, CONDITION_HANDLES_RUN2

VALUES = {'sigma': r'$\sigma$ [ns]', 'rl_asym': r'$\sigma_R - \sigma_L$ [ns]', 'period': 'Period [ns]',
          'intercept': 'Period-Fit Intercept [ns]'}
YLIMS = {'sigma': (1.2, 2.8), 'rl_asym': (-0.4, 1.0), 'period': (18.925, 18.945), 'intercept': (510, 545)}
FMT = {'sigma': '%.2f', 'rl_asym': '%.2f', 'period': '%.3f', 'intercept': None}
DROP_LABELS = {'Bunch Rotation Effective', 'Transition Chunk (not segmented)', 'Accelerator Works', 'Accelerator Studies'}
MERGE_LABELS = {'Bunch Rotation Commissioning': 'Bunch Rotation ON / Narrow Bunch', 'LLRF Works': 'Accelerator Works',
                'Water-Pump Offset Steps': 'Accelerator Works', 'Beam Faults / Reduced Beam': 'Accelerator Works'}
RUN2A = (ev2.t00_run2a_start, ev2.t00_run2a_end)   # Production Run 2A (not processed)


def condition_markers(ax, shutdown):
    """Bunch rotation commissioning, downtimes, narrow bunch, Production Run 2A, summer shutdown (`shutdown` = (Run 1 end, Run 2A start))."""
    ax.axvspan(ev1.t07_rotation_ramp_end, ev1.t07a_rotation_settled, color='tab:purple', alpha=0.3, lw=0)   # bunch rotation commissioning
    ev1.plot_extended_downtime(ax)
    ev2.plot_narrow_bunch(ax)
    ev2.plot_extended_downtime(ax)
    ax.axvspan(*RUN2A, color='tab:red', alpha=0.1, lw=0)
    ax.axvspan(*shutdown, color='black', alpha=0.35, lw=0)
    ax.text(shutdown[0] + (shutdown[1] - shutdown[0]) / 2, 0.5, 'Summer 2025\nShutdown', transform=ax.get_xaxis_transform(),
            ha='center', va='center', color='white', fontsize=8, fontweight='bold')


def conditions_handles():
    """Legend handles + labels of the beam-condition markers (merged / dropped as `MERGE_LABELS` / `DROP_LABELS`) + Production Run 2A."""
    groups = {}
    for h in CONDITION_HANDLES + CONDITION_HANDLES_RUN2:
        label = MERGE_LABELS.get(h.get_label(), h.get_label())
        if label in DROP_LABELS:
            continue
        g = groups.setdefault(label, [])
        if isinstance(h, Patch):
            if not g:
                g.append(Patch(color=h.get_facecolor()))
        elif label == 'Accelerator Works':
            if not g:
                g.append(Line2D([], [], color='tab:red', linestyle='--', lw=0.8))
        elif (h.get_color(), h.get_linestyle()) not in [(x.get_color(), x.get_linestyle()) for x in g]:
            g.append(Line2D([], [], color=h.get_color(), linestyle=h.get_linestyle(), lw=0.8))
    handles = [tuple(g) if len(g) > 1 else g[0] for g in groups.values()]
    return handles + [Patch(color='tab:red', alpha=0.1)], list(groups) + ['Production Run 2A (not processed)']


def run_labels(ax, spans):
    """Boxed 'SBND Run N' label above each run span {name: (start, end)}."""
    for name, (a, b) in spans.items():
        ax.text(a + (b - a) / 2, 1.04, f'SBND {name}', transform=ax.get_xaxis_transform(), ha='center', va='bottom',
                fontsize=7, fontweight='bold', bbox=dict(boxstyle='square,pad=0.25', facecolor='white', edgecolor='black', lw=0.6))
