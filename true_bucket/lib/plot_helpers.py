"""Figures: segment colours, figure style, date axis."""
import matplotlib.dates as mdates

from common.segments import SEG_COLORS        # segment name → colour (one home for every section)
from common.style import FULL, RC as STYLE   # tech note width [in], rcParams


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
