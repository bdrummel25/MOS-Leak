"""Band diagrams in accumulation: textbook FN assumption against the quantized accumulation layer.

Panels (a) and (b) are general schematics with no numbers. They are drawn to scale from a self-consistent solution for
Al2O3 / n-GaN at F_ox = 3 MV/cm (default), but the material is not named. Panel (c) is the example with numbers: the
accumulation well for that material system and the share of J from each subband. The gate is not shown.

(a) Textbook assumption, drawn on the same accumulated bands as (b). With phi_B = Delta E_C, the formula takes all
    emitting electrons at the conduction-band edge at the interface, E_C(0), as a free-electron gas at T = 0. It does
    not use the position of E_F, the band bending or the subbands.
(b) Quantized accumulation layer. Self-consistent Schroedinger-Poisson solution (mosleak). The band bends down at the
    interface, E_F is above E_C(0), and the electrons occupy subbands. Each subband E_i tunnels through its own
    barrier U_ox(0) - E_i. The arrow width is proportional to the share of J from that subband.
(c) The dashed box in (b), enlarged: E_C(x), the subbands and |xi_i(x)|^2.

Writes sic/figures/band_diagram.{pdf,png,svg}.
Usage:  python3 sic/band_diagram.py [F_ox in MV/cm]
"""
import os
import sys

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fn_sic as fs  # noqa: E402
from fn_sic import ps, Params  # noqa: E402
from mosleak import Device  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import MultipleLocator  # noqa: E402

F_MV = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
X_RANGE = (-8.0, 6.0)      # nm
E_RANGE = (-0.8, 2.3)      # eV
N_STATES = 3               # subbands drawn
PSI_SCALE = 0.25           # eV per nm^-1 of |xi|^2
C_EMIT = ps.COLORS['blue']
C_TB = ps.COLORS['orange']
INK = ps.COLORS['ink']


def solve(p, F):
    """Converged quantized solution at oxide field F (V/m)."""
    dev = Device(p)
    psi_S = brentq(lambda s: dev.oxide_field(dev.solve_sp(s)['Qs']) - F, 0.2, 1.2, xtol=1e-4)
    sol = dev.solve_sp(psi_S)
    J, d = dev.current(sol)
    return dev, sol, J, d['J_i']


def arrow(ax, x0, x1, y, lw, color):
    ax.annotate('', xy=(x1, y), xytext=(x0, y),
                arrowprops=dict(arrowstyle='-|>', lw=lw, color=color, mutation_scale=6 + 2 * lw,
                                shrinkA=0, shrinkB=0), zorder=5)


def bracket(ax, x, y0, y1, text, side='right', color=INK):
    """Vertical double arrow from y0 to y1 at x, with a label."""
    ax.annotate('', xy=(x, y1), xytext=(x, y0),
                arrowprops=dict(arrowstyle='<|-|>', lw=0.7, color=color, mutation_scale=6, shrinkA=0, shrinkB=0),
                zorder=6)
    dx = 0.15 if side == 'right' else -0.15
    ax.text(x + dx, 0.5 * (y0 + y1), text, ha='left' if side == 'right' else 'right', va='center', fontsize=7,
            color=color, zorder=6, bbox=dict(fc='white', ec='none', pad=0.5))


def frame(ax, tag, title):
    ax.axvspan(X_RANGE[0], 0, color='#f2f2f2', zorder=0, lw=0)
    ax.axvline(0, color='#999999', lw=0.5, zorder=1)
    ax.axhline(0, color=INK, lw=0.8, ls=(0, (4, 2)), zorder=2)
    ax.text(X_RANGE[1] - 0.15, 0.03, '$E_F$', ha='right', va='bottom', fontsize=7)
    ax.text(-0.25, E_RANGE[1] - 0.08, 'Dielectric', ha='right', va='top', fontsize=7)
    ax.text(0.25, E_RANGE[1] - 0.08, 'Semiconductor', ha='left', va='top', fontsize=7)
    ax.annotate('to gate\n($x = -t_{ox}$)', xy=(X_RANGE[0], E_RANGE[1] - 0.35),
                xytext=(X_RANGE[0] + 1.6, E_RANGE[1] - 0.35), ha='left', va='center', fontsize=6.5,
                arrowprops=dict(arrowstyle='-|>', lw=0.6, color=INK, mutation_scale=6))
    ax.set_xlim(*X_RANGE)
    ax.set_ylim(*E_RANGE)
    ax.set_xlabel('Position, $x$')
    ax.set_xticks([])
    ax.set_yticks([])
    ax.minorticks_off()
    ax.text(0.02, 1.02, f'({tag}) {title}', transform=ax.transAxes, ha='left', va='bottom', fontweight='bold')


def textbook(ax, p, F, dev, sol):
    """Same accumulated bands as (b). The textbook formula takes the emitting electrons at E_C(0), with
    phi_B = Delta E_C, and does not use E_F, the band bending or the subbands."""
    Fn = F * 1e-9                                         # V/nm
    U0 = dev.zeta - sol['psi'][0]
    Uox0 = U0 + p.dEc
    x_ox = np.linspace(X_RANGE[0], 0, 200)
    ax.plot(x_ox, Uox0 + Fn * x_ox, color=INK, lw=1.4, zorder=3)
    ax.plot([0, 0], [U0, Uox0], color=INK, lw=1.4, zorder=3)
    xs, Us = dev.xs * 1e9, dev.zeta - sol['psi']
    ax.plot(xs, Us, color=INK, lw=1.4, zorder=3)
    ax.plot([0, 1.0], [U0, U0], color=C_TB, lw=1.4, zorder=4)
    x_exit = -p.dEc / Fn
    arrow(ax, 0, x_exit, U0, 2.0, C_TB)
    ax.text(-2.9, U0 - 0.06, 'one barrier at $E_C(0)$', ha='center', va='top', fontsize=6.5, color=C_TB)
    bracket(ax, 0.35, U0, Uox0, r'$\phi_B = \Delta E_C$', color=C_TB)
    ax.text(3.6, 1.40, 'Textbook formula:\nall electrons\nemitted at $E_C(0)$\nand $T$ = 0\n\n'
            '$E_F$, band bending\nand subbands\nnot used', ha='center', va='center', fontsize=6.5, linespacing=1.1)


ZOOM_X = (-0.6, 6.0)       # nm, panel (c)


def quantized(ax, p, F, dev, sol, Ji):
    Fn = F * 1e-9
    U0 = dev.zeta - sol['psi'][0]                           # E_C(0+)
    Uox0 = U0 + p.dEc
    x_ox = np.linspace(X_RANGE[0], 0, 200)
    ax.plot(x_ox, Uox0 + Fn * x_ox, color=INK, lw=1.4, zorder=3)
    ax.plot([0, 0], [U0, Uox0], color=INK, lw=1.4, zorder=3)
    xs, Us = dev.xs * 1e9, dev.zeta - sol['psi']
    ax.plot(xs, Us, color=INK, lw=1.4, zorder=3)
    E = sol['E']
    share = Ji / Ji.sum()
    order = np.argsort(E)[:N_STATES]
    for i in order:
        ax.plot([0, 1.0], [E[i], E[i]], color=C_EMIT, lw=1.0, zorder=4)
        arrow(ax, 0, -(Uox0 - E[i]) / Fn, E[i], 0.5 + 3.0 * share[i], C_EMIT)
    i0 = order[0]
    bracket(ax, -0.35, E[i0], Uox0, r'$\phi_0$', side='left', color=C_EMIT)
    bracket(ax, 0.35, U0, Uox0, r'$\Delta E_C$')
    ax.text(-2.9, -0.62, 'one barrier per subband', ha='center', va='center', fontsize=6.5, color=C_EMIT)
    ylo = U0 - 0.06
    ax.add_patch(plt.Rectangle((ZOOM_X[0], ylo), ZOOM_X[1] - ZOOM_X[0], 0.22 - ylo, fill=False, ec='#888888',
                               lw=0.6, ls=(0, (2, 1.5)), zorder=6))
    ax.text(ZOOM_X[1] - 0.1, 0.24, '(c)', ha='right', va='bottom', fontsize=6.5, color='#666666')
    return U0, Uox0, E[order], share[order]


def well(ax, dev, sol, Ji):
    """Panel (c): the accumulation well, subbands and |xi|^2."""
    xb = sol['x_box'] * 1e9
    xs, Us = dev.xs * 1e9, dev.zeta - sol['psi']
    U0 = Us[0]
    E, xi = sol['E'], sol['xi']
    share = Ji / Ji.sum()
    order = np.argsort(E)[:N_STATES]
    ax.axvspan(ZOOM_X[0], 0, color='#f2f2f2', zorder=0, lw=0)
    m = xs <= ZOOM_X[1]
    ax.plot(xs[m], Us[m], color=INK, lw=1.4, zorder=3)
    ax.plot([0, 0], [U0, 1.0], color=INK, lw=1.4, zorder=3)
    ax.axhline(0, color=INK, lw=0.8, ls=(0, (4, 2)), zorder=2)
    ax.text(3.3, -0.008, '$E_F$', ha='left', va='top', fontsize=7)
    ax.text(2.0, -0.25, '$E_C(x)$', ha='left', va='center', fontsize=7)
    for k, i in enumerate(order):
        Ei = E[i]
        dens = xi[:, i] ** 2 * 1e-9
        mm = (xb >= 0) & (xb <= ZOOM_X[1])
        ax.fill_between(xb[mm], Ei, Ei + PSI_SCALE * dens[mm], color=C_EMIT, alpha=0.25 if k == 0 else 0.10,
                        lw=0, zorder=2)
        ax.plot(xb[mm], Ei + PSI_SCALE * dens[mm], color=C_EMIT, lw=0.5, zorder=2)
        ax.plot([0, ZOOM_X[1]], [Ei, Ei], color=C_EMIT, lw=1.0, zorder=4)
        dy = {0: -0.012, 1: 0.006, 2: 0.012}[k]
        ax.text(1.1 if k == 1 else 0.15, Ei + dy, f'$E_{k}$: {100 * share[i]:.0f} % of $J$', ha='left',
                va='top' if dy < 0 else 'bottom', fontsize=6.5, color=C_EMIT, zorder=6,
                bbox=dict(fc='white', ec='none', pad=0.3) if k == 1 else None)
    ax.plot([0, 5.6], [U0, U0], color=INK, lw=0.6, ls=(0, (1, 1.5)), zorder=2)
    ax.annotate('', xy=(5.6, 0.0), xytext=(5.6, U0),
                arrowprops=dict(arrowstyle='<|-|>', lw=0.7, color=INK, mutation_scale=6, shrinkA=0, shrinkB=0))
    ax.text(5.45, 0.50 * U0, f'$E_F - E_C(0)$\n= {-U0:.2f} eV', ha='right', va='center', fontsize=6.5)
    ax.set_xlim(*ZOOM_X)
    ax.set_ylim(U0 - 0.06, 0.22)
    ax.xaxis.set_major_locator(MultipleLocator(2))
    ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.yaxis.set_major_locator(MultipleLocator(0.1))
    ax.yaxis.set_minor_locator(MultipleLocator(0.05))
    ax.set_xlabel('$x$ (nm)')
    ax.text(0.02, 1.02, '(c) Example: accumulation well', transform=ax.transAxes, ha='left', va='bottom',
            fontweight='bold')
    ax.text(2.9, U0 + 0.04, f'Al$_2$O$_3$ / n-GaN\n$F_{{ox}}$ = {F_MV:g} MV/cm\n'
            r'shading: $|\xi_i(x)|^2$', ha='center', va='bottom', fontsize=6.0,
            bbox=dict(fc='white', ec='#999999', lw=0.5, pad=2.0), zorder=7)


def main():
    p = Params(eps_ox=8.02)
    F = F_MV * 1e8
    dev, sol, J, Ji = solve(p, F)
    ps.use()
    ps.OUT = fs.OUT
    fig = plt.figure(figsize=(7.0, 3.0))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.72], wspace=0.08)
    a = fig.add_subplot(gs[0])
    b = fig.add_subplot(gs[1], sharey=a)
    c = fig.add_subplot(gs[2])
    plt.setp(b.get_yticklabels(), visible=False)
    frame(a, 'a', 'Textbook FN assumption')
    frame(b, 'b', 'Quantized accumulation layer')
    textbook(a, p, F, dev, sol)
    U0, Uox0, E, share = quantized(b, p, F, dev, sol, Ji)
    well(c, dev, sol, Ji)
    c.yaxis.tick_right()
    c.yaxis.set_label_position('right')
    c.set_ylabel('$E - E_F$ (eV)')
    a.set_ylabel('Electron energy, $E$')
    fig.subplots_adjust(left=0.07, right=0.93, top=0.91, bottom=0.15)
    ps.save(fig, 'band_diagram')
    plt.close(fig)
    print(f'F_ox {dev.oxide_field(sol["Qs"]) / 1e8:.3f} MV/cm, psi_S {sol["psi_S"]:.3f} V, E_F - E_C(0) {-U0:.3f} eV')
    for k, (e, s) in enumerate(zip(E, share)):
        print(f'E_{k} - E_F {e:+.3f} eV, barrier {Uox0 - e:.3f} eV, share of J {100 * s:.1f} %')
    print(f'J {J / 1e4:.3e} A/cm2')


if __name__ == '__main__':
    main()
