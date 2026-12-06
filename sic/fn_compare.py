"""Three-panel comparison of FN leakage: (a) SiO2 / Si (100), (b) SiO2 / 4H-SiC, (c) Al2O3 / GaN.

Each panel shows the current density against the oxide field at the semiconductor interface for a quantized
accumulation layer, a classical accumulation layer and the conventional Fowler-Nordheim formula, with an inset table of the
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
import ieee_style as st  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

J_RANGE = (1e-10, 1e3)       # A/cm^2
# Breakdown field ranges (MV/cm). Al2O3/GaN: measured hard breakdown of six capacitors in this work (5.25-7.96).
# SiO2/Si and SiO2/4H-SiC: typical reported ranges for thermal oxides (literature; add the citations in the caption).
BREAKDOWN = {'si': (10.0, 12.0), 'sic': (9.0, 11.0), 'gan': (5.25, 7.96)}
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


def table(ax, rows, corner='nw', w=0.30, h=0.052, size=st.FS_TABLE, pad=0.03):
    """Inset table in axes coordinates. corner 'nw' puts it below the panel title; 'se' in the lower right."""
    n = len(rows)
    x0 = pad if corner == 'nw' else 1.0 - pad - w
    top = 0.885 if corner == 'nw' else pad + h * n
    kw = dict(transform=ax.transAxes, zorder=6)
    ax.add_patch(Rectangle((x0, top - h * n), w, h * n, fc='white', ec='#999999', lw=0.4, **kw))
    for i, (lab, val) in enumerate(rows):
        y = top - h * (i + 0.5)
        if val is None:
            ax.add_patch(Rectangle((x0, top - h * (i + 1)), w, h, fc='#eeeeee', ec='#999999', lw=0.4, **kw))
            ax.text(x0 + 0.015, y, lab, ha='left', va='center', fontsize=size, **kw)
        else:
            ax.text(x0 + 0.015, y, lab, ha='left', va='center', fontsize=size, **kw)
            ax.text(x0 + w - 0.015, y, val, ha='right', va='center', fontsize=size, **kw)


def panel(ax, p, q, c, F_range, name, tag, major, rows, corner='nw', w=0.30, bd=None):
    if bd is not None:
        ax.axvspan(*bd, facecolor='#f1f1f1', edgecolor='#bdbdbd', hatch='////', lw=0.0, zorder=0,
                   label='Breakdown field')
    F_fn = np.linspace(max(F_range[0], 0.5), F_range[1], 600)
    ax.semilogy(q['F_ox'] / 1e8, q['J'] / 1e4, color=st.C_Q, ls='-', lw=1.2, label=st.LABELS['q'], zorder=3)
    ax.semilogy(c['F_ox'] / 1e8, c['J'] / 1e4, color=st.C_CL, ls=(0, (5, 2)), lw=1.2, label=st.LABELS['c'], zorder=2)
    ax.semilogy(F_fn, fn_reference(p, F_fn * 1e8) / 1e4, color=st.C_TB, ls=(0, (1, 1.3)), lw=1.4,
                label=st.LABELS['tb'], zorder=1)
    ax.set_xlim(*F_range)
    ax.set_ylim(*J_RANGE)
    ax.xaxis.set_major_locator(MultipleLocator(major))
    ax.xaxis.set_minor_locator(MultipleLocator(major / 4))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.text(0.03, 0.975, name, transform=ax.transAxes, ha='left', va='top', zorder=7,
            bbox=dict(fc='white', ec='none', pad=0.8))
    st.panel_label(ax, tag)
    table(ax, rows, corner, w)


def gan_data():
    p = Params(**GAN)
    path = os.path.join(fs.OUT, 'fn_gan.csv')
    if '--recalc' in sys.argv or not os.path.exists(path):
        q, c = fs.compute(p, F_stop=6.0e8)
        fs.write_data(p, q, c, name='fn_gan', title='Al2O3/n-GaN')
    return p, *fs.read_data('fn_gan')


CAPTION = """**Fig. Y.** Calculated gate current density $J$ against the oxide field at the interface $F_{ox}$ for n-type MOS
capacitors in accumulation. (a) SiO₂/Si(100). (b) SiO₂/4H-SiC. (c) Al₂O₃/GaN. Quantized: quantized accumulation
layer from a self-consistent Schrödinger–Poisson solution, with the current summed over the subbands. Classical:
classical accumulation layer from a Poisson solution with Fermi–Dirac statistics and a three-dimensional electron gas.
Quantized and Classical use the same tunneling model (WKB transmission, Franz dispersion in the dielectric, conserved
in-plane momentum). Conventional: Lenzlinger–Snow Fowler–Nordheim formula with $\\phi_B = \\Delta E_C$. The hatched bands mark the
breakdown field. For Al₂O₃/GaN, the band is the measured hard breakdown of six capacitors (5.3–8.0 MV/cm). For
SiO₂/Si (10–12 MV/cm) and SiO₂/4H-SiC (9–11 MV/cm), the bands are typical reported values for thermal oxides [refs].
The inset tables give the parameters. $m_z$ is the confinement mass, $m_\\parallel$ the in-plane mass, $g_v$ the
valley degeneracy and $E_{g,ox}$ the dielectric band gap used in the Franz dispersion. For Si(100), the two values are
for the $\\Delta_2$ and $\\Delta_4$ valleys.
"""


def main():
    import fn_si as fsi
    st.use()
    plt.rcParams['hatch.linewidth'] = 0.5
    ps.OUT = fs.OUT
    p_i = fsi.params()
    q_i, c_i = fs.read_data('fn_si')
    p_s = fs.params()
    q_s, c_s = fs.read_data('fn_sic')
    p_g, q_g, c_g = gan_data()
    fig, (a, b, g) = plt.subplots(1, 3, figsize=(st.WIDTH, 2.8), sharey=True)
    F = (0.0, 12.0)
    panel(a, p_i, q_i, c_i, F, 'SiO$_2$/Si(100)', 'a', 2, fsi.table_rows(p_i, 'SiO$_2$', 'Si(100)'), w=0.40, bd=BREAKDOWN['si'])
    panel(b, p_s, q_s, c_s, F, 'SiO$_2$/4H-SiC', 'b', 2, table_rows(p_s, 'SiO$_2$', '4H-SiC'), w=0.32,
          bd=BREAKDOWN['sic'])
    panel(g, p_g, q_g, c_g, F, 'Al$_2$O$_3$/GaN', 'c', 2, table_rows(p_g, 'Al$_2$O$_3$', 'GaN'), 'se', w=0.30,
          bd=BREAKDOWN['gan'])
    fig.supxlabel(r'Oxide field at the interface, $F_{ox}$ (MV/cm)', y=0.03, fontsize=st.FS)
    a.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    h, lab = a.get_legend_handles_labels()
    order = [1, 2, 3, 0]                                  # models first, breakdown last
    h = [h[k] for k in order]
    lab = ['Quantized', 'Classical', 'Conventional', 'Breakdown']
    leg = b.legend(h, lab, loc='lower right', handlelength=1.7, borderaxespad=0.4, labelspacing=0.2,
                   handletextpad=0.4, borderpad=0.3,
                   frameon=True, framealpha=1.0, edgecolor='#999999', fancybox=False)
    leg.get_frame().set_linewidth(0.4)
    leg.set_zorder(10)
    fig.subplots_adjust(left=0.075, right=0.995, top=0.93, bottom=0.14, wspace=0.07)
    ps.save(fig, 'fn_compare')
    plt.close(fig)
    with open(os.path.join(fs.OUT, 'fn_compare_caption.md'), 'w') as fh:
        fh.write(CAPTION)
    for name, p, q, c, Fs in (('Si', p_i, q_i, c_i, (8.0, 10.0, 12.0)),
                              ('SiC', p_s, q_s, c_s, (6.0, 8.0, 10.0)),
                              ('GaN', p_g, q_g, c_g, (2.5, 3.0, 3.5))):
        for F in Fs:
            jq, jc, jf = fs.at(q, F), fs.at(c, F), fn_reference(p, F * 1e8) / 1e4
            print(f'{name} {F:4.1f} MV/cm: quantized/classical {jq / jc:6.1f}, quantized/conventional {jq / jf:9.3g}')


if __name__ == '__main__':
    main()
