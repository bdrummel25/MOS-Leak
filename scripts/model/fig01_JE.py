"""Figure 1: gate current density against oxide field for Ni / Al2O3 / n-GaN (0001) in accumulation.

Curves
  1. Quantized accumulation layer: self-consistent Schroedinger-Poisson solution (framework Sections 5, 6.3).
  2. Classical accumulation layer: Poisson solution with Fermi-Dirac statistics and a 3D electron gas at the
     interface (framework Section 6.5). Same tunneling model as curve 1.
  3. Lenzlinger-Snow Fowler-Nordheim formula with phi_B = Delta E_C (framework Section 6.1).
Curves 1 and 2 use the Franz two-band dispersion in Al2O3 and conserve the in-plane momentum.

Writes figures/fig01_JE.{pdf,png,svg}, figures/data/fig01_JE.csv and figures/fig01_JE_caption.md.
Usage:  python3 scripts/model/fig01_JE.py            (full sweep, about 4 min)
        python3 scripts/model/fig01_JE.py --replot   (redraw from figures/data/fig01_JE.csv)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
import pubstyle as ps  # noqa: E402
from mosleak import Params, sweep  # noqa: E402
from mosleak.sweep import fn_reference  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

F_RANGE = (1.5, 7.0)          # MV/cm
J_RANGE = (1e-10, 1e3)        # A/cm^2


def compute(p):
    q = sweep(p, d_psi=0.01, quantum=True)
    c = sweep(p, d_psi=0.01, quantum=False)
    return q, c


def write_data(p, q, c, F_fn, J_fn):
    d = os.path.join(ps.OUT, 'data')
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'fig01_JE.csv'), 'w') as fh:
        fh.write('# Figure 1 data. F_ox in MV/cm, J in A/cm^2, psi_S in V, V_G in V.\n')
        fh.write('model,psi_S_V,F_ox_MVcm,J_Acm2,V_G_V\n')
        for name, r in (('schrodinger_poisson', q), ('classical_poisson_fd', c)):
            for k in range(len(r['F_ox'])):
                fh.write(f"{name},{r['psi_S'][k]:.4f},{r['F_ox'][k] / 1e8:.6f},{r['J'][k] / 1e4:.6e},"
                         f"{r['V_G'][k]:.6f}\n")
        for F, J in zip(F_fn, J_fn):
            fh.write(f'fn_formula,,{F:.6f},{J:.6e},\n')


def sci(v):
    m, e = f'{v:.0e}'.split('e')
    sup = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')
    return (f'{m}×' if m != '1' else '') + '10' + str(int(e)).translate(sup)


def write_caption(p):
    txt = f"""**Figure 1.** Calculated gate current density $J$ against the oxide field $F_{{ox}}$ at the GaN interface
for a Ni / Al₂O₃ ({p.t_ox_nm:.0f} nm) / n-GaN (0001) capacitor with $N_D$ = {sci(p.N_D_cm3)} cm⁻³ at {p.T:.0f} K,
biased into accumulation. Electrons tunnel from the GaN accumulation layer into the Al₂O₃ conduction band.
Solid line: the accumulation layer is quantized, from a self-consistent Schrödinger–Poisson solution on a
non-uniform mesh that extends into the oxide. Dashed line: the accumulation layer is a classical 3D electron
gas from a Poisson solution with Fermi–Dirac statistics. Both use the same WKB transmission with the Franz
two-band dispersion in Al₂O₃ ($E_g$ = {p.Eg_ox} eV) and conservation of the in-plane momentum. Dotted line:
the Lenzlinger–Snow Fowler–Nordheim formula with the barrier equal to the conduction-band offset
(parabolic dispersion, free-electron emitter).
Parameters: $\\Delta E_C$ = {p.dEc} eV, $m_{{ox}}$ = {p.m_ox} $m_0$, $m^*_{{GaN}}$ = {p.m_z} $m_0$,
$\\varepsilon_{{ox}}$ = {p.eps_ox}, $\\varepsilon_{{GaN}}$ = {p.eps_s}, no fixed interface charge.
"""
    with open(os.path.join(ps.OUT, 'fig01_JE_caption.md'), 'w') as fh:
        fh.write(txt)


def plot(p, q, c, F_fn, J_fn):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.15))
    ax.semilogy(q['F_ox'] / 1e8, q['J'] / 1e4, color=ps.COLORS['blue'], ls='-',
                label='Quantized accumulation layer (Schrödinger–Poisson)', zorder=3)
    ax.semilogy(c['F_ox'] / 1e8, c['J'] / 1e4, color=ps.COLORS['orange'], ls=(0, (5, 2)),
                label='Classical accumulation layer (Poisson, Fermi–Dirac)', zorder=2)
    ax.semilogy(F_fn, J_fn, color=ps.COLORS['gray'], ls=(0, (1, 1.6)), lw=1.4,
                label=r'Fowler–Nordheim formula, $\phi_B = \Delta E_C$', zorder=1)
    ax.set_xlim(*F_RANGE)
    ax.set_ylim(*J_RANGE)
    ax.set_xlabel(r'Oxide field, $F_{\mathrm{ox}}$ (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.xaxis.set_minor_locator(MultipleLocator(0.25))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.02, 1.0, 0.2), mode='expand', borderaxespad=0.0,
              labelspacing=0.45, handlelength=3.0)
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig01_JE')
    plt.close(fig)


def read_data():
    rows = np.genfromtxt(os.path.join(ps.OUT, 'data', 'fig01_JE.csv'), delimiter=',', skip_header=2, dtype=None,
                         encoding='utf-8')
    get = lambda m: [r for r in rows if r[0] == m]
    q = {'F_ox': np.array([r[2] for r in get('schrodinger_poisson')]) * 1e8,
         'J': np.array([r[3] for r in get('schrodinger_poisson')]) * 1e4}
    c = {'F_ox': np.array([r[2] for r in get('classical_poisson_fd')]) * 1e8,
         'J': np.array([r[3] for r in get('classical_poisson_fd')]) * 1e4}
    fn = get('fn_formula')
    return q, c, np.array([r[2] for r in fn]), np.array([r[3] for r in fn])


def main():
    p = Params()
    if '--replot' in sys.argv:
        plot(p, *read_data())
        write_caption(p)
        return
    q, c = compute(p)
    F_fn = np.linspace(*F_RANGE, 400)
    J_fn = fn_reference(p, F_fn * 1e8) / 1e4
    keep = J_fn >= J_RANGE[0] / 10
    F_fn, J_fn = F_fn[keep], J_fn[keep]
    write_data(p, q, c, F_fn, J_fn)
    write_caption(p)
    plot(p, q, c, F_fn, J_fn)
    for F in (2.0, 3.0, 4.0):
        jq = np.exp(np.interp(F, q['F_ox'] / 1e8, np.log(np.maximum(q['J'], 1e-300)))) / 1e4
        jc = np.exp(np.interp(F, c['F_ox'] / 1e8, np.log(np.maximum(c['J'], 1e-300)))) / 1e4
        jf = fn_reference(p, F * 1e8) / 1e4
        print(f'F_ox {F:.1f} MV/cm: J quantized {jq:.3e}, classical {jc:.3e}, FN formula {jf:.3e} A/cm2,'
              f' quantized/classical {jq / jc:.1f}')
    print(f"psi_S,FB = {q['psi_S_FB'] * 1e3:.2f} mV, V_FB = {q['V_FB']:.4f} V")


if __name__ == '__main__':
    main()
