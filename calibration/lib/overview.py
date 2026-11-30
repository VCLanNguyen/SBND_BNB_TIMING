"""Calibration outputs per time chunk vs time (tech note Sec. "Calibration Results", Fig. calib_results_overview): values and axis ranges,
beam-condition markers and their legend handles; also used by the SBND vs raw AD comparison (`true_bucket/sbnd_vs_ad.ipynb`)."""
from matplotlib.patches import Patch

import event_timestamps_run1 as ev1
import event_timestamps_run2 as ev2

VALUES = {'sigma': r'$\sigma$ [ns]', 'rl_asym': r'$\sigma_R - \sigma_L$ [ns]', 'period': 'Period [ns]',
          'intercept': r'Intercept $x_\mathrm{int}$ [ns]'}
YLIMS = {'sigma': (1.2, 2.8), 'rl_asym': (-0.4, 1.0), 'period': (18.925, 18.945), 'intercept': (510, 545)}
FMT = {'sigma': '%.2f', 'rl_asym': '%.2f', 'period': '%.3f', 'intercept': None}


def condition_markers(ax, shutdown):
    """Bunch rotation commissioning, downtimes, narrow bunch, Production Run 2A, summer shutdown (`shutdown` = (Run 1 end, Run 2A start))."""
    ax.axvspan(ev1.t07_rotation_ramp_end, ev1.t07a_rotation_settled, color='tab:purple', alpha=0.3, lw=0)   # bunch rotation commissioning
    ev1.plot_extended_downtime(ax)
    ev2.plot_narrow_bunch(ax)
    ev2.plot_extended_downtime(ax)
    ev2.plot_run2a(ax)
    ax.axvspan(*shutdown, color='black', alpha=0.35, lw=0)
    ax.text(shutdown[0] + (shutdown[1] - shutdown[0]) / 2, 0.5, 'Summer 2025\nShutdown', transform=ax.get_xaxis_transform(),
            ha='center', va='center', color='white', fontsize=8, fontweight='bold')


def conditions_handles():
    """Legend handles + labels of the beam-condition markers (`condition_markers`)."""
    return ([Patch(color='grey', alpha=0.3), Patch(color='tab:purple', alpha=0.3), Patch(color='tab:red', alpha=0.1)],
            ['Extended Beam Gap', 'Bunch Rotation ON / Narrow Bunch', ev2.RUN2A_LABEL])


def run_spans(d1, d2):
    """Calibration tables of Run 1 / Run 2 (`stacking.load_calibration`) → (summer shutdown = (Run 1 end, Run 2A start), {'Run 1': (start, end),
    'Run 2': (Run 2A start, end)}): the time spans of the time-series figures (`condition_markers`, `run_labels`)."""
    shutdown = (d1['end'].max(), ev2.RUN2A[0])
    return shutdown, {'Run 1': (d1['start'].min(), d1['end'].max()), 'Run 2': (ev2.RUN2A[0], d2['end'].max())}


def run_labels(ax, spans):
    """Boxed 'SBND Run N' label above each run span {name: (start, end)}."""
    for name, (a, b) in spans.items():
        ax.text(a + (b - a) / 2, 1.04, f'SBND {name}', transform=ax.get_xaxis_transform(), ha='center', va='bottom',
                fontsize=7, fontweight='bold', bbox=dict(boxstyle='square,pad=0.25', facecolor='white', edgecolor='black', lw=0.6))
