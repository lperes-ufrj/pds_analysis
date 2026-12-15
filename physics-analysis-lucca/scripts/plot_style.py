from pathlib import Path
"""Plot conventions shared with the SAG logbook."""
from matplotlib import pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

MODULES = (('M5', '#0072B2', 's'), ('M8', '#CC79A7', 'o'))
FIELD_CMAP = 'cividis'
FIELD_LABEL = 'Electric field [kV/cm]'


def use_logbook_style():
    plt.style.use(Path(__file__).with_name('dune.mplstyle'))
    plt.rcParams.update({'axes.labelsize': 13, 'xtick.labelsize': 10, 'ytick.labelsize': 10})


def field_points(ax, x, y, field, xerr, yerr, marker, norm):
    ax.errorbar(x, y, xerr=xerr, yerr=yerr, fmt='none', ecolor='.45', alpha=.5, lw=.8)
    ax.scatter(x, y, c=field, cmap=FIELD_CMAP, norm=norm, marker=marker,
               s=35, edgecolors='.2', linewidths=.6, zorder=3)


def module_handles():
    return [
        Line2D([], [], marker=marker, linestyle='none', markerfacecolor='white',
               markeredgecolor='.2', label=module)
        for module, _, marker in MODULES
    ]


def field_scale(fig, ax, max_field):
    norm = Normalize(0, max_field)
    fig.colorbar(ScalarMappable(norm=norm, cmap=FIELD_CMAP), ax=ax, label=FIELD_LABEL)
    return norm
