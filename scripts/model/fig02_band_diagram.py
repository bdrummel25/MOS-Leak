"""Figure 2: band diagram of Ni / Al2O3 / n-GaN (0001) in strong accumulation (framework Sections 2, 5, 6).

(a) The full stack: gate Fermi level, Al2O3 and GaN band edges, GaN Fermi level.
(b) The GaN interface region: conduction-band edges, Fermi level, occupied subbands and their squared envelope
    functions from the self-consistent Schroedinger-Poisson solution, and the tunneling path at the Fermi level.
Energies are relative to the GaN Fermi level.

Writes figures/fig02_band_diagram.{pdf,png,svg}, figures/data/fig02_band_diagram_*.csv and the caption file.
Usage:  python3 scripts/model/fig02_band_diagram.py [F_ox in MV/cm, default 4]
"""
import os
import sys

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
import pubstyle as ps  # noqa: E402
from mosleak import Params, Device  # noqa: E402
from mosleak.params import Q  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

EG_GAN = 3.42                     # eV, GaN band gap (framework Section 3.1)
FILL = {'metal': '#d4d4d4', 'oxide': '#efefef'}
SUB_COLORS = [ps.COLORS['blue'], ps.COLORS['orange'], '#00b894']
XA = (-70.0, 40.0)                # nm, panel (a)
XB = (-5.0, 12.0)                 # nm, panel (b)
YB = (-0.85, 1.85)                # eV, panel (b)


def solve(p, F_target):
    dev = Device(p)
    psi_S = brentq(lambda s: dev.oxide_field(dev.solve_sp(s)['Qs']) - F_target, 0.3, 1.2, xtol=1e-6)
    sol = dev.solve_sp(psi_S)
    return dev, sol


def bands(p, dev, sol):
    t = p.t_ox * 1e9
    F = sol['F_ox'] * 1e-9                       # V/nm
    U0 = dev.zeta - sol['psi_S']
    V_G = dev.gate_voltage(sol['Qs'], sol['psi_S'])
    xs = dev.xs * 1e9
    Us = dev.zeta - sol['psi']
    x_ox = np.linspace(-t, 0.0, 400)
    Uox = U0 + p.dEc + F * x_ox
    return dict(t=t, F=F, U0=U0, V_G=V_G, xs=xs, Us=Us, x_ox=x_ox, Uox=Uox, EFG=-V_G,
                x_exit=-(U0 + p.dEc) / F)


def occupied(sol, frac=0.01):
    N = sol['N']
    return [i for i in range(len(N)) if N[i] >= frac * N[0]][:3]


def plot(p, dev, sol, b):
    ps.use()
    fig, (aa, ab) = plt.subplots(1, 2, figsize=(6.9, 3.0), gridspec_kw=dict(wspace=0.32))
    ink, gray = ps.COLORS['ink'], ps.COLORS['gray']

    # ------------------------------------------------------------ (a) full stack
    aa.axvspan(XA[0], -b['t'], color=FILL['metal'], lw=0, zorder=0)
    aa.axvspan(-b['t'], 0, color=FILL['oxide'], lw=0, zorder=0)
    m = b['xs'] <= XA[1]
    aa.plot(b['x_ox'], b['Uox'], color=ink, lw=1.2, label='Conduction-band edge')
    aa.plot(b['x_ox'], b['Uox'] - p.Eg_ox, color=ink, lw=1.2, ls=(0, (4, 1.5)), label='Valence-band edge')
    aa.plot(b['xs'][m], b['Us'][m], color=ink, lw=1.2)
    aa.plot(b['xs'][m], b['Us'][m] - EG_GAN, color=ink, lw=1.2, ls=(0, (4, 1.5)))
    aa.plot([XA[0], -b['t']], [b['EFG']] * 2, color=gray, lw=1.2, ls=(0, (1, 1.2)), label='Fermi level')
    aa.plot([0, XA[1]], [0, 0], color=gray, lw=1.2, ls=(0, (1, 1.2)))
    aa.add_patch(Rectangle((XB[0], YB[0]), XB[1] - XB[0], YB[1] - YB[0], fill=False, ec=ink, lw=0.6, zorder=4))
    aa.text(XB[1] + 1.5, YB[0] - 0.3, '(b)', fontsize=7, va='top', ha='left')
    aa.set_xlim(*XA)
    aa.set_ylim(-29, 4.5)
    aa.set_xlabel('Position, $x$ (nm)')
    aa.set_ylabel('Electron energy, $E - E_F$ (eV)')
    for x0, x1, lab in ((XA[0], -b['t'], 'Ni'), (-b['t'], 0, 'Al$_2$O$_3$'), (0, XA[1], 'GaN')):
        aa.text(0.5 * (x0 + x1), 3.6, lab, ha='center', va='top', fontsize=8)
    aa.legend(loc='lower right', fontsize=6.5, handlelength=2.4, borderaxespad=0.5)
    aa.text(-0.2, 1.02, '(a)', transform=aa.transAxes, fontsize=9, fontweight='bold', va='bottom')

    # ------------------------------------------------------------ (b) interface region
    ab.axvspan(XB[0], 0, color=FILL['oxide'], lw=0, zorder=0)
    xo = np.linspace(XB[0], 0, 200)
    ab.plot(xo, b['U0'] + p.dEc + b['F'] * xo, color=ink, lw=1.2, label='Conduction-band edge')
    m = b['xs'] <= XB[1]
    ab.plot(b['xs'][m], b['Us'][m], color=ink, lw=1.2)
    ab.plot([0, 0], [b['U0'], b['U0'] + p.dEc], color=ink, lw=1.2)
    ab.plot([XB[0], XB[1]], [0, 0], color=gray, lw=1.2, ls=(0, (1, 1.2)), label='Fermi level')

    x_box = sol['x_box'] * 1e9
    xi2 = sol['xi'] ** 2 * 1e-9                  # 1/nm
    occ = occupied(sol)
    scale = 0.25 / xi2[:, occ[0]].max()          # eV per (1/nm); the ground state peak is 0.25 eV tall
    for k, i in enumerate(occ):
        E = sol['E'][i]
        mm = x_box <= XB[1]
        ab.plot(x_box[mm], E + scale * xi2[mm, i], color=SUB_COLORS[k], lw=1.2,
                label=r'Subband energy and $|\psi|^2$ (arb. units)' if k == 0 else None)
        allowed = (b['xs'] <= XB[1]) & (b['Us'] <= E)
        ab.plot(b['xs'][allowed], np.full(allowed.sum(), E), color=SUB_COLORS[k], lw=0.8, ls=(0, (3, 1.5)))
        above = k == len(occ) - 1                # the highest subband is labeled above its line, the others below
        ab.text(XB[1] - 0.2, E + (0.03 if above else -0.03), f'$E_{k}$', color=ink, fontsize=7, ha='right',
                va='bottom' if above else 'top')
    ab.text(XB[0] + 0.2, 0.03, '$E_F$', color=ink, fontsize=7, ha='left', va='bottom')

    xe = b['x_exit']
    ab.annotate('', xy=(max(xe, XB[0]), 0.0), xytext=(-0.05, 0.0),
                arrowprops=dict(arrowstyle='->', color=ink, lw=0.8, shrinkA=0, shrinkB=0))
    ab.text(0.5 * (max(xe, XB[0]) + 0), -0.06, 'Tunneling', fontsize=7, ha='center', va='top')
    ab.annotate('', xy=(0.35, b['U0'] + p.dEc), xytext=(0.35, 0.0),
                arrowprops=dict(arrowstyle='<->', color=ink, lw=0.8, shrinkA=0, shrinkB=0))
    ab.text(0.6, 0.62 * (b['U0'] + p.dEc), f"Barrier at $E_F$\n{b['U0'] + p.dEc:.2f} eV", fontsize=7, ha='left',
            va='center')
    ab.set_xlim(*XB)
    ab.set_ylim(*YB)
    ab.set_xlabel('Position, $x$ (nm)')
    ab.set_ylabel('Electron energy, $E - E_F$ (eV)')
    ab.text(0.5 * XB[0], YB[1] - 0.06, 'Al$_2$O$_3$', ha='center', va='top', fontsize=8)
    ab.text(XB[1] - 0.3, YB[0] + 0.08, 'GaN', ha='right', va='bottom', fontsize=8)
    ab.legend(loc='upper right', fontsize=6.5, handlelength=2.4, borderaxespad=0.3)
    ab.text(-0.2, 1.02, '(b)', transform=ab.transAxes, fontsize=9, fontweight='bold', va='bottom')

    fig.subplots_adjust(left=0.08, right=0.99, top=0.92, bottom=0.14)
    ps.save(fig, 'fig02_band_diagram')
    plt.close(fig)


def write_outputs(p, dev, sol, b):
    d = os.path.join(ps.OUT, 'data')
    os.makedirs(d, exist_ok=True)
    np.savetxt(os.path.join(d, 'fig02_band_diagram_bands.csv'),
               np.column_stack([np.concatenate([b['x_ox'], b['xs']]),
                                np.concatenate([b['Uox'], b['Us']]),
                                np.concatenate([b['Uox'] - p.Eg_ox, b['Us'] - EG_GAN])]),
               delimiter=',', header='x_nm,E_C_eV,E_V_eV (energies relative to the GaN Fermi level)', fmt='%.6f')
    occ = occupied(sol)
    np.savetxt(os.path.join(d, 'fig02_band_diagram_subbands.csv'),
               np.column_stack([sol['x_box'] * 1e9] + [sol['xi'][:, i] ** 2 * 1e-9 for i in occ]),
               delimiter=',', fmt='%.6e',
               header='x_nm,' + ','.join(f'psi{k}_sq_per_nm (E{k} = {sol["E"][i]:.4f} eV, '
                                         f'N{k} = {sol["N"][i] * 1e-4:.3e} cm^-2)' for k, i in enumerate(occ)))
    Ns = -sol['Qs'] / Q * 1e-4
    E = sol['E']
    txt = f"""**Figure 2.** Band diagram of a Ni / Al₂O₃ ({p.t_ox_nm:.0f} nm) / n-GaN (0001) capacitor in strong
accumulation at {p.T:.0f} K, calculated with the self-consistent Schrödinger–Poisson model. The oxide field at the GaN
interface is {sol['F_ox'] / 1e8:.1f} MV/cm, the gate voltage is {b['V_G']:.1f} V and the electron sheet density is
{Ns / 1e13:.2f}×10¹³ cm⁻². All energies are relative to the GaN Fermi level $E_F$. (a) The full stack. The rectangle marks
the region in (b). (b) The GaN interface region. Solid colored lines are the squared envelope functions $|\\psi|^2$
of the occupied subbands, in arbitrary units, each offset to its subband energy. Dashed colored lines mark each
subband energy where the electron is classically allowed. $E_0$, $E_1$ and $E_2$ are {E[0]:.3f}, {E[1]:.3f} and
{E[2]:.3f} eV. The vertical arrow is the barrier height at $E_F$ at the interface. The horizontal arrow is the tunneling path at $E_F$
from the interface to the classical exit point in the oxide. Parameters: $\\Delta E_C$ = {p.dEc} eV,
$E_g$(Al₂O₃) = {p.Eg_ox} eV, $E_g$(GaN) = {EG_GAN} eV, $N_D$ = 10¹⁶ cm⁻³, no fixed interface charge.
"""
    with open(os.path.join(ps.OUT, 'fig02_band_diagram_caption.md'), 'w') as fh:
        fh.write(txt)
    print(f"F_ox {sol['F_ox'] / 1e8:.3f} MV/cm, psi_S {sol['psi_S']:.4f} V, V_G {b['V_G']:.3f} V, N_s {Ns:.3e} cm-2")
    print('subbands (eV):', np.round(E[occ], 4), 'N_i/N_s:', np.round(sol['N'][occ] / (Ns * 1e4), 3))
    print(f"E_F - E_C(0) {-b['U0']:.3f} eV, barrier at E_F {b['U0'] + p.dEc:.3f} eV, exit point {b['x_exit']:.2f} nm")


def main():
    F = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
    p = Params()
    dev, sol = solve(p, F * 1e8)
    b = bands(p, dev, sol)
    write_outputs(p, dev, sol, b)
    plot(p, dev, sol, b)


if __name__ == '__main__':
    main()
