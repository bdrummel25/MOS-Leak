"""Fowler-Nordheim leakage of a Ni / SiO2 / n-4H-SiC (0001) capacitor in accumulation.

Compares three calculations of the gate current density against the oxide field at the SiC interface:
  1. Quantized accumulation layer: self-consistent Schroedinger-Poisson solution, current summed over subbands.
  2. Classical accumulation layer: Poisson solution with Fermi-Dirac statistics and a 3D electron gas.
     Same tunneling model (WKB, Franz dispersion, conserved in-plane momentum) as curve 1.
  3. Conventional Fowler-Nordheim formula (Lenzlinger-Snow) with phi_B = Delta E_C.

The solver is the mosleak package (written for GaN). Only the parameters below are specific to SiC.
4H-SiC has three equivalent conduction-band minima at the M points. For the (0001) surface, the mass along c
(M-L direction) is the same in all three, so the valleys give one ladder of subbands with degeneracy g_v = 3.
The in-plane mass is the geometric mean of the M-Gamma and M-K masses. The in-plane wave vector is counted
from the valley minimum (envelope-function approximation), as is usual for the X valleys of Si.

Writes sic/figures/fn_sic.{pdf,png,svg}, sic/figures/fn_sic.csv and prints the ratios.
Usage:  python3 sic/fn_sic.py            (full sweep, a few minutes)
        python3 sic/fn_sic.py --replot   (redraw from sic/figures/fn_sic.csv)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))              # repository root (mosleak)
sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))   # pubstyle
import pubstyle as ps  # noqa: E402
from mosleak import Params, sweep  # noqa: E402
from mosleak.sweep import fn_reference  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

OUT = os.path.join(HERE, 'figures')
F_RANGE = (4.0, 11.0)        # MV/cm
J_RANGE = (1e-10, 1e3)       # A/cm^2

# Typical literature values. Change them here.
SIC = dict(
    # SiO2
    dEc=2.7,          # SiO2/4H-SiC conduction-band offset (eV), internal photoemission
    m_ox=0.42,        # tunneling mass in SiO2 (m0), Lenzlinger-Snow
    Eg_ox=8.9,        # SiO2 band gap (eV), Franz dispersion
    eps_ox=3.9,       # SiO2 relative permittivity
    t_ox_nm=50.0,     # oxide thickness (nm)
    # 4H-SiC (0001)
    eps_s=10.0,       # relative permittivity along c
    chi_s=3.7,        # electron affinity (eV); affects V_FB only
    m_z=0.33,         # mass along c, M-L direction (m0)
    m_d=0.42,         # in-plane mass, sqrt(0.58 x 0.31) (m0)
    g_v=3.0,          # equivalent M valleys
    N_D_cm3=1e16,     # N donor concentration (cm^-3)
    E_d=0.07,         # N donor ionization energy, mean of hexagonal and cubic sites (eV)
    g_D=2.0,
    Phi_M=5.15,       # Ni work function (eV); affects V_FB only
)


def params():
    return Params(**SIC)


def at(r, F):
    """Interpolate log J of a sweep at oxide field F (MV/cm)."""
    return np.exp(np.interp(F, r['F_ox'] / 1e8, np.log(np.maximum(r['J'], 1e-300)))) / 1e4


def compute(p, F_stop=1.15e9):
    q = sweep(p, d_psi=0.01, F_stop=F_stop, quantum=True)
    c = sweep(p, d_psi=0.01, F_stop=F_stop, quantum=False)
    return q, c


def write_data(p, q, c, name='fn_sic', title='Ni/SiO2/n-4H-SiC'):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, f'{name}.csv'), 'w') as fh:
        fh.write(f'# {title} FN simulation. F_ox in MV/cm, J in A/cm^2, psi_S and V_G in V, '
                 'EF_minus_EC = E_F - E_C at the interface (eV), E0_minus_EF in eV (quantized only).\n')
        fh.write('model,psi_S_V,F_ox_MVcm,J_Acm2,V_G_V,EF_minus_EC_eV,E0_minus_EF_eV\n')
        for name, r in (('quantized', q), ('classical', c)):
            for k in range(len(r['F_ox'])):
                fh.write(f"{name},{r['psi_S'][k]:.4f},{r['F_ox'][k] / 1e8:.6f},{r['J'][k] / 1e4:.6e},"
                         f"{r['V_G'][k]:.6f},{r['psi_S'][k] - p.zeta:.5f},{r['E0'][k]:.5f}\n")


def read_data(name='fn_sic'):
    rows = np.genfromtxt(os.path.join(OUT, f'{name}.csv'), delimiter=',', skip_header=2, dtype=None,
                         encoding='utf-8')
    out = {}
    for m in ('quantized', 'classical'):
        r = [x for x in rows if x[0] == m]
        out[m] = {'F_ox': np.array([x[2] for x in r]) * 1e8, 'J': np.array([x[3] for x in r]) * 1e4,
                  'EF': np.array([x[5] for x in r]), 'E0': np.array([x[6] for x in r])}
    return out['quantized'], out['classical']


def plot(p, q, c):
    ps.use()
    ps.OUT = OUT
    F_fn = np.linspace(*F_RANGE, 400)
    J_fn = fn_reference(p, F_fn * 1e8) / 1e4
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(ps.WIDTH_1COL, 4.6), sharex=True,
                                 gridspec_kw={'height_ratios': [2.2, 1]})
    ax.semilogy(q['F_ox'] / 1e8, q['J'] / 1e4, color=ps.COLORS['blue'], ls='-',
                label='Quantized accumulation layer', zorder=3)
    ax.semilogy(c['F_ox'] / 1e8, c['J'] / 1e4, color=ps.COLORS['orange'], ls=(0, (5, 2)),
                label='Classical accumulation layer', zorder=2)
    ax.semilogy(F_fn, J_fn, color=ps.COLORS['gray'], ls=(0, (1, 1.6)), lw=1.4,
                label=r'Conventional FN, $\phi_B = \Delta E_C$', zorder=1)
    ax.set_ylim(*J_RANGE)
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='upper left', handlelength=2.6, labelspacing=0.35)
    ax.text(0.97, 0.05, 'Ni / SiO$_2$ (50 nm) / n-4H-SiC', transform=ax.transAxes, ha='right', va='bottom')
    F = np.linspace(max(q['F_ox'][0], c['F_ox'][0]) / 1e8 + 0.05, min(q['F_ox'][-1], c['F_ox'][-1]) / 1e8, 200)
    F = F[(F >= F_RANGE[0]) & (F <= F_RANGE[1])]
    bx.semilogy(F, at(q, F) / at(c, F), color=ps.COLORS['blue'], ls='-', label='Quantized / classical')
    bx.semilogy(F, at(q, F) / (fn_reference(p, F * 1e8) / 1e4), color=ps.COLORS['gray'], ls=(0, (1, 1.6)),
                lw=1.4, label='Quantized / conventional')
    bx.set_ylabel('Ratio of $J$')
    bx.set_xlabel(r'Oxide field at the SiC interface, $F_{\mathrm{ox}}$ (MV/cm)')
    bx.set_xlim(*F_RANGE)
    bx.xaxis.set_major_locator(MultipleLocator(1))
    bx.xaxis.set_minor_locator(MultipleLocator(0.25))
    bx.legend(loc='upper right', handlelength=2.6, labelspacing=0.3)
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fn_sic')
    plt.close(fig)


def report(p, q, c):
    print(f'zeta = E_C - E_F in the bulk: {p.zeta * 1e3:.1f} meV')
    for F in (6.0, 7.0, 8.0, 9.0, 10.0):
        jq, jc, jf = at(q, F), at(c, F), fn_reference(p, F * 1e8) / 1e4
        ef = np.interp(F, q['F_ox'] / 1e8, q['EF'] if 'EF' in q else q['psi_S'] - p.zeta)
        e0 = np.interp(F, q['F_ox'] / 1e8, q['E0'])
        print(f'F_ox {F:4.1f} MV/cm: J quantized {jq:.2e}, classical {jc:.2e}, conventional {jf:.2e} A/cm2; '
              f'quantized/classical {jq / jc:5.2f}, quantized/conventional {jq / jf:8.1f}; '
              f'E_F - E_C {ef:.3f} eV, E_0 - E_C {e0 + ef:.3f} eV')


def main():
    p = params()
    if '--replot' in sys.argv:
        q, c = read_data()
    else:
        q, c = compute(p)
        write_data(p, q, c)
        q['EF'], c['EF'] = q['psi_S'] - p.zeta, c['psi_S'] - p.zeta
    plot(p, q, c)
    report(p, q, c)


if __name__ == '__main__':
    main()
