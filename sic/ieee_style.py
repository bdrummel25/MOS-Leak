"""Shared style for the figures of the quantized-FN paper (IEEE double column)."""
import matplotlib.pyplot as plt

from fn_sic import ps

WIDTH = 7.16          # in, IEEE double column
FS = 8                # pt, text
FS_TABLE = 7          # pt, inset tables
C_Q = '#1f5fbf'       # quantized accumulation layer
C_TB = '#1f9e89'      # conventional FN model (teal; warm colors are kept for the measured constant-current runs)
C_CL = '#4a4a4a'      # classical accumulation layer (dark gray, apart from the teal for normal and CVD vision)
INK = '#000000'
OX = '#ececec'        # dielectric shading
LABELS = dict(q='Quantized accumulation layer', c='Classical accumulation layer',
              tb=r'Conventional FN model, $\phi_B = \Delta E_C$')


def use():
    ps.use()
    plt.rcParams.update({
        'font.family': 'serif',
        'font.serif': ['Times New Roman', 'Liberation Serif', 'DejaVu Serif'],
        'mathtext.fontset': 'stix',
        'font.size': FS, 'axes.labelsize': FS, 'xtick.labelsize': FS, 'ytick.labelsize': FS,
        'legend.fontsize': FS, 'axes.linewidth': 0.5, 'savefig.dpi': 600,
        'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
    })


def panel_label(ax, tag):
    ax.text(-0.02, 1.015, f'({tag})', transform=ax.transAxes, ha='left', va='bottom')
