"""Two-panel comparison of FN leakage: (a) SiO2 / 4H-SiC, (b) Al2O3 / GaN.

Each panel shows the current density against the oxide field at the semiconductor interface for a quantized
accumulation layer, a classical accumulation layer and the textbook Fowler-Nordheim formula, with a table of the
values used. The gate metal does not affect J(F_ox) in accumulation, so it is not stated.

The SiC curves are read from sic/figures/fn_sic.csv (run sic/fn_sic.py first). The GaN curves are calculated with
eps_ox = 8.02, as in the paper, and saved in sic/figures/fn_gan.csv.

Writes sic/figures/fn_compare.{pdf,png,svg}.
Usage:  python3 sic/fn_compare.py            (calculates the GaN sweeps if fn_gan.csv is missing, about 4 min)
        python3 sic/fn_compare.py --recalc   (recalculates the GaN sweeps)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fn_sic as fs  # noqa: E402
from fn_sic import ps, Params, fn_reference  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

J_RANGE = (1e-10, 1e3)       # A/cm^2
GAN = dict(eps_ox=8.02)      # all other GaN values are the mosleak defaults


def sup(v):
    m, e = f'{v:.0e}'.split('e')
    return (f'{m}×' if m != '1' else '') + '10$^{' + str(int(e)) + '}$'


def table_rows(p, ox, sc):
    return [
        ('Oxide', ox),
        (r'$\Delta E_C$', f'{p.dEc:g} eV'),
        (r'$m_{ox}$', f'{p.m_ox:g} $m_0$'),
        (r'$E_{g,ox}$ (Franz)', f'{p.Eg_ox:g} eV'),
        (r'$\varepsilon_{ox}$', f'{p.eps_ox:g}'),
        (r'$t_{ox}$', f'{p.t_ox_nm:g} nm'),
        ('Semiconductor', sc),
        (r'$m_z$ (confinement)', f'{p.m_z:g} $m_0$'),
        (r'$m_\parallel$ (in-plane)', f'{p.m_d:g} $m_0$'),
        (r'Valleys $g_v$', f'{p.g_v:g}'),
        (r'$\varepsilon_s$', f'{p.eps_s:g}'),
        (r'$N_D$', f'{sup(p.N_D_cm3)} cm$^{{-3}}$'),
        (r'$T$', f'{p.T:g} K'),
    ]


def panel(ax, p, q, c, F_range, ox, sc, tag):
    F_fn = np.linspace(*F_range, 400)
    ax.semilogy(q['F_ox'] / 1e8, q['J'] / 1e4, color=ps.COLORS['blue'], ls='-',
                label='Quantized accumulation layer', zorder=3)
    ax.semilogy(c['F_ox'] / 1e8, c['J'] / 1e4, color=ps.COLORS['orange'], ls=(0, (5, 2)),
                label='Classical accumulation layer', zorder=2)
    ax.semilogy(F_fn, fn_reference(p, F_fn * 1e8) / 1e4, color=ps.COLORS['gray'], ls=(0, (1, 1.6)), lw=1.4,
                label=r'Textbook FN, $\phi_B = \Delta E_C$', zorder=1)
    ax.set_xlim(*F_range)
    ax.set_ylim(*J_RANGE)
    ax.set_xlabel(r'Oxide field at the interface, $F_{\mathrm{ox}}$ (MV/cm)')
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.xaxis.set_minor_locator(MultipleLocator(0.25))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.text(0.03, 0.97, f'({tag}) {ox} / {sc}', transform=ax.transAxes, ha='left', va='top', fontweight='bold')
    rows = table_rows(p, ox, sc)
    tb = ax.table(cellText=[[a, b] for a, b in rows], colWidths=[0.27, 0.17], loc='lower right',
                  bbox=[0.555, 0.02, 0.44, 0.52], zorder=6)
    tb.auto_set_font_size(False)
    for (r, k), cell in tb.get_celld().items():
        cell.set_fontsize(6.0)
        cell.set_edgecolor('#bbbbbb')
        cell.set_linewidth(0.4)
        cell.set_facecolor('white')
        cell.PAD = 0.04
        cell.get_text().set_ha('left' if k == 0 else 'right')
        if rows[r][0] in ('Oxide', 'Semiconductor'):
            cell.set_facecolor('#eeeeee')
            cell.get_text().set_fontweight('bold')


def gan_data():
    p = Params(**GAN)
    path = os.path.join(fs.OUT, 'fn_gan.csv')
    if '--recalc' in sys.argv or not os.path.exists(path):
        q, c = fs.compute(p, F_stop=6.0e8)
        fs.write_data(p, q, c, name='fn_gan', title='Al2O3/n-GaN')
    return p, *fs.read_data('fn_gan')


def main():
    ps.use()
    ps.OUT = fs.OUT
    p_s = fs.params()
    q_s, c_s = fs.read_data('fn_sic')
    p_g, q_g, c_g = gan_data()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.6))
    panel(a, p_s, q_s, c_s, (4.0, 11.0), 'SiO$_2$', '4H-SiC', 'a')
    panel(b, p_g, q_g, c_g, (1.5, 5.0), 'Al$_2$O$_3$', 'GaN', 'b')
    a.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    h, lab = a.get_legend_handles_labels()
    fig.legend(h, lab, loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.0), handlelength=2.6, frameon=False)
    fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.93))
    ps.save(fig, 'fn_compare')
    plt.close(fig)
    for name, p, q, c, Fs in (('SiC', p_s, q_s, c_s, (6.0, 8.0, 10.0)), ('GaN', p_g, q_g, c_g, (2.5, 3.0, 3.5))):
        for F in Fs:
            jq, jc, jf = fs.at(q, F), fs.at(c, F), fn_reference(p, F * 1e8) / 1e4
            print(f'{name} {F:4.1f} MV/cm: quantized/classical {jq / jc:6.1f}, quantized/textbook {jq / jf:9.3g}')


if __name__ == '__main__':
    main()
