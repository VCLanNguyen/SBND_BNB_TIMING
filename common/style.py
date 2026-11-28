"""Figure style of the tech note: text width, rcParams (font 8, labels / ticks 7, legends 6), σ axis of the per-chunk time series, date axis."""
import matplotlib.dates as mdates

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
