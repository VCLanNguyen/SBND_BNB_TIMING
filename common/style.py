"""Figure style of the tech note: text width, rcParams (font 8, labels / ticks 7, legends 6), σ axis of the per-chunk time series, date axis, saving."""
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

FULL = 6.3   # tech note text width [in]
RC = {'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 7, 'legend.fontsize': 6, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
      'legend.title_fontsize': 6, 'hatch.linewidth': 0.5}
DPI = 300    # every saved figure
SIGMA_YLIM = {1: (1.45, 2.65), 2: (1.25, 2.1)}   # σ axis of the per-chunk time series per run (segmentation and Data/MC figures)


def style_time_axis(ax, xlim=None, xlabel='Date-Month-Year', fmt='%d-%b-%y', minor_grid_alpha=0.4):
    """Date formatter, minor ticks, major + dotted minor grid."""
    if xlim is not None:
        ax.set_xlim(*xlim)
    if xlabel:
        ax.set_xlabel(xlabel)
    ax.xaxis.set_major_formatter(mdates.DateFormatter(fmt))
    ax.minorticks_on()
    ax.grid(True, which='major', alpha=0.3)
    ax.grid(True, which='minor', alpha=minor_grid_alpha, linestyle=':', linewidth=0.7)


def time_axis(ax, xlim, fmt='%b\n%Y'):
    """Month ticks on a date axis (`style_time_axis` + one major tick per month, no minor ticks)."""
    style_time_axis(ax, xlim, xlabel=None, fmt=fmt)
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_minor_locator(NullLocator())
    ax.tick_params(which='both', top=False, right=True)
    ax.tick_params(which='major', length=4, width=0.8)
    ax.tick_params(which='minor', length=2)


def save_fig(fig, path, close=True):
    """Save `fig` as every tech note figure (`DPI`, tight bounding box); `close` (libraries; notebooks keep theirs for the inline view)."""
    fig.savefig(path, dpi=DPI, bbox_inches='tight')
    if close:
        plt.close(fig)
