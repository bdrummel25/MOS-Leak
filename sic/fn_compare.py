"""Three-panel comparison of FN leakage: (a) SiO2 / Si (100), (b) SiO2 / 4H-SiC, (c) Al2O3 / GaN.

Each panel shows the current density against the oxide field at the semiconductor interface for a quantized
accumulation layer, a classical accumulation layer and the textbook Fowler-Nordheim formula, with an inset table of the
values used. In the table, m_z is the confinement mass, m_par the in-plane mass, g_v the valley degeneracy
(for Si, the values of the Delta-2 and Delta-4 ladders) and
E_g,ox the oxide band gap for the Franz dispersion. The gate metal does not affect J(F_ox) in accumulation, so it is not stated.

The Si and SiC curves are read from sic/figures/fn_si.csv and fn_sic.csv (run sic/fn_si.py and sic/fn_sic.py first). The GaN curves are calculated with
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
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

J_RANGE = (1e-10, 1e3)       # A/cm^2
GAN = dict(eps_ox=8.02)      # all other GaN values are the mosleak defaults


def sup(v):
    m, e = f'{v:.0e}'.split('e')
    return (f'{m}×' if m != '1' else '') + '10$^{' + str(int(e)) + '}$'


def table_rows(p, ox, sc):
    """Rows of (label, value). A row with value None is a section header."""
    return [(f'Oxide: {ox}', None),
            (r'$\Delta E_C$', f'{p.dEc:g} eV'), (r'$m_{ox}$', f'{p.m_ox:.2f} $m_0$'),
            (r'$E_{g,ox}$', f'{p.Eg_ox:g} eV'), (r'$\varepsilon_{ox}$', f'{p.eps_ox:g}'),
            (r'$t_{ox}$', f'{p.t_ox_nm:g} nm'),
            (f'{sc}', None),
            (r'$m_z$', f'{p.m_z:.2f} $m_0$'), (r'$m_\parallel$', f'{p.m_d:.2f} $m_0$'),
            (r'$g_v$', f'{p.g_v:g}'), (r'$\varepsilon_s$', f'{p.eps_s:g}'),
            (r'$N_D$', f'{sup(p.N_D_cm3)} cm$^{{-3}}$'), (r'$T$', f'{p.T:g} K')]


def table(ax, rows, corner='nw', w=0.30, h=0.050, size=6.0, pad=0.03):
    """Inset table in axes coordinates. corner 'nw' puts it below the panel title; 'se' in the lower right."""
    n = len(rows)
    x0 = pad if corner == 'nw' else 1.0 - pad - w
    top = 0.875 if corner == 'nw' else pad + h * n
    kw = dict(transform=ax.transAxes, zorder=6)
    ax.add_patch(Rectangle((x0, top - h * n), w, h * n, fc='white', ec='#999999', lw=0.5, **kw))
    for i, (lab, val) in enumerate(rows):
        y = top - h * (i + 0.5)
        if val is None:
            ax.add_patch(Rectangle((x0, top - h * (i + 1)), w, h, fc='#eeeeee', ec='#999999', lw=0.5, **kw))
            ax.text(x0 + 0.015, y, lab, ha='left', va='center', fontsize=size, fontweight='bold', **kw)
        else:
            ax.text(x0 + 0.015, y, lab, ha='left', va='center', fontsize=size, **kw)
            ax.text(x0 + w - 0.015, y, val, ha='right', va='center', fontsize=size, **kw)


def panel(ax, p, q, c, F_range, ox, sc, tag, major, rows, corner='nw', w=0.30):
    F_fn = np.linspace(max(F_range[0], 0.5), F_range[1], 600)
    ax.semilogy(q['F_ox'] / 1e8, q['J'] / 1e4, color=ps.COLORS['blue'], ls='-',
                label='Quantized accumulation layer', zorder=3)
    ax.semilogy(c['F_ox'] / 1e8, c['J'] / 1e4, color=ps.COLORS['orange'], ls=(0, (5, 2)),
                label='Classical accumulation layer', zorder=2)
    ax.semilogy(F_fn, fn_reference(p, F_fn * 1e8) / 1e4, color=ps.COLORS['gray'], ls=(0, (1, 1.6)), lw=1.4,
                label=r'Textbook FN, $\phi_B = \Delta E_C$', zorder=1)
    ax.set_xlim(*F_range)
    ax.set_ylim(*J_RANGE)
    ax.set_xlabel(r'Oxide field at the interface, $F_{\mathrm{ox}}$ (MV/cm)')
    ax.xaxis.set_major_locator(MultipleLocator(major))
    ax.xaxis.set_minor_locator(MultipleLocator(major / 4))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.text(0.03, 0.97, f'({tag}) {ox} / {sc}', transform=ax.transAxes, ha='left', va='top', fontweight='bold',
            zorder=7, bbox=dict(fc='white', ec='none', pad=1.0))
    table(ax, rows, corner, w)


def gan_data():
    p = Params(**GAN)
    path = os.path.join(fs.OUT, 'fn_gan.csv')
    if '--recalc' in sys.argv or not os.path.exists(path):
        q, c = fs.compute(p, F_stop=6.0e8)
        fs.write_data(p, q, c, name='fn_gan', title='Al2O3/n-GaN')
    return p, *fs.read_data('fn_gan')


def main():
    import fn_si as fsi
    ps.use()
    ps.OUT = fs.OUT
    p_i = fsi.params()
    q_i, c_i = fs.read_data('fn_si')
    p_s = fs.params()
    q_s, c_s = fs.read_data('fn_sic')
    p_g, q_g, c_g = gan_data()
    fig, (a, b, g) = plt.subplots(1, 3, figsize=(7.0, 3.1), sharey=True)
    F = (0.0, 12.0)
    panel(a, p_i, q_i, c_i, F, 'SiO$_2$', 'Si (100)', 'a', 2, fsi.table_rows(p_i, 'SiO$_2$', 'Si (100)'), w=0.37)
    panel(b, p_s, q_s, c_s, F, 'SiO$_2$', '4H-SiC', 'b', 2, table_rows(p_s, 'SiO$_2$', '4H-SiC'), w=0.30)
    panel(g, p_g, q_g, c_g, F, 'Al$_2$O$_3$', 'GaN', 'c', 2, table_rows(p_g, 'Al$_2$O$_3$', 'GaN'), 'se', w=0.30)
    for ax in (b, g):
        ax.set_xlabel('')
    a.set_xlabel('')
    fig.supxlabel(r'Oxide field at the interface, $F_{\mathrm{ox}}$ (MV/cm)', y=0.075, fontsize=plt.rcParams['axes.labelsize'])
    a.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    h, lab = a.get_legend_handles_labels()
    fig.legend(h, lab, loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.0), handlelength=2.6, frameon=False)
    fig.subplots_adjust(left=0.085, right=0.99, top=0.88, bottom=0.16, wspace=0.08)
    ps.save(fig, 'fn_compare')
    plt.close(fig)
    for name, p, q, c, Fs in (('Si', p_i, q_i, c_i, (8.0, 10.0, 12.0)),
                              ('SiC', p_s, q_s, c_s, (6.0, 8.0, 10.0)),
                              ('GaN', p_g, q_g, c_g, (2.5, 3.0, 3.5))):
        for F in Fs:
            jq, jc, jf = fs.at(q, F), fs.at(c, F), fn_reference(p, F * 1e8) / 1e4
            print(f'{name} {F:4.1f} MV/cm: quantized/classical {jq / jc:6.1f}, quantized/textbook {jq / jf:9.3g}')


if __name__ == '__main__':
    main()
