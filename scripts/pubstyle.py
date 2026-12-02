"""Shared figure style for publication figures.

Single-column width 3.37 in (8.6 cm), 8 pt Arial-metric sans-serif (Liberation Sans), inward ticks on all
four sides, no grid. Colors are the first two slots of the validated categorical palette plus a neutral gray
for analytic reference curves. Every curve also has its own line style, so identity does not depend on color.
"""
import os

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

COLORS = {'blue': '#257de0', 'orange': '#f47230', 'gray': '#666666', 'ink': '#191919'}
WIDTH_1COL = 3.37
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figures')


def use():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Liberation Sans', 'Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 8,
        'axes.labelsize': 8,
        'axes.titlesize': 8,
        'legend.fontsize': 7,
        'xtick.labelsize': 8,
        'ytick.labelsize': 8,
        'mathtext.fontset': 'custom',
        'mathtext.rm': 'Liberation Sans',
        'mathtext.it': 'Liberation Sans:italic',
        'mathtext.bf': 'Liberation Sans:bold',
        'mathtext.cal': 'Liberation Sans',
        'mathtext.sf': 'Liberation Sans',
        'mathtext.tt': 'Liberation Mono',
        'axes.linewidth': 0.6,
        'axes.edgecolor': COLORS['ink'],
        'axes.labelcolor': COLORS['ink'],
        'text.color': COLORS['ink'],
        'xtick.color': COLORS['ink'],
        'ytick.color': COLORS['ink'],
        'xtick.direction': 'in',
        'ytick.direction': 'in',
        'xtick.top': True,
        'ytick.right': True,
        'xtick.major.size': 3.5,
        'ytick.major.size': 3.5,
        'xtick.minor.size': 2.0,
        'ytick.minor.size': 2.0,
        'xtick.major.width': 0.6,
        'ytick.major.width': 0.6,
        'xtick.minor.width': 0.5,
        'ytick.minor.width': 0.5,
        'lines.linewidth': 1.4,
        'legend.frameon': False,
        'legend.handlelength': 2.6,
        'savefig.dpi': 600,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'svg.fonttype': 'none',
    })


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext in ('pdf', 'png', 'svg'):
        fig.savefig(os.path.join(OUT, f'{name}.{ext}'), bbox_inches='tight', pad_inches=0.02)
