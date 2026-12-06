"""Band diagrams in accumulation: conventional FN model against the quantized accumulation layer (IEEE double-column).

(a) and (b) are general and carry no numbers. They are drawn to scale from a self-consistent solution for an n-type
accumulation layer, with the parameters of the chosen example (Al2O3 / n-GaN at 3 MV/cm or SiO2 / n-4H-SiC at 4 MV/cm). (c) is the calculated example
for that material system, with numbers. The caption is in sic/figures/band_diagram_{gan,sic}_caption.md.

(a) Conventional FN model on the same bands as (b). With phi_B = Delta E_C, all electrons tunnel from E_C(0).
(b) Quantized accumulation layer. Each subband E_i tunnels through its own barrier. Arrow width ~ share of J.
(c) The dashed region in (b): E_C(x), the subbands, |xi_i|^2 and the share of J from each subband.

Writes sic/figures/band_diagram_{gan,sic}.{pdf,png,svg} (7.16 in wide, 600 dpi PNG) and band_diagram_{gan,sic}_caption.md.
Usage:  python3 sic/band_diagram.py [gan|sic] [F_ox in MV/cm]   (default gan)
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
from ieee_style import WIDTH, C_Q, C_TB, INK, OX, use as ieee, panel_label as label  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import MultipleLocator  # noqa: E402

# Layout for each material example. Usage: python3 sic/band_diagram.py [gan|sic] [F_ox in MV/cm]
CASES = {
    'gan': dict(params=lambda: Params(eps_ox=8.02), name='Al$_2$O$_3$/n-GaN', cap='Al₂O₃/n-GaN', F=3.0,
                X_RANGE=(-8.0, 8.0), E_RANGE=(-0.9, 1.85), ZOOM_X=(-0.6, 8.0), ZOOM_TOP=0.12, PAD=0.04,
                PSI_SCALE=0.10, EC_X=5.6, BR_X=7.4, Y_MAJOR=0.1, XI_DY=0.035, PHI_X0=2.8, PHI_DX=1.3, EF_BELOW=True,
                LAB=((-0.01, 'center'), (-0.01, 'center'), (0.17, 'center'))),
    'sic': dict(params=lambda: fs.params(), name='SiO$_2$/n-4H-SiC', cap='SiO₂/n-4H-SiC', F=4.0,
                X_RANGE=(-8.0, 8.0), E_RANGE=(-0.6, 2.7), ZOOM_X=(-0.8, 8.0), ZOOM_TOP=0.13, PAD=0.03,
                PSI_SCALE=0.07, EC_X=5.5, BR_X=7.4, Y_MAJOR=0.1, XI_DY=0.018, PHI_X0=2.8, PHI_DX=1.3, EF_BELOW=False,
                LAB=((-0.05, 'top'), (0.05, 'bottom'))),
}
ARGS = [a for a in sys.argv[1:] if not a.startswith('-')]
CASE = ARGS[0] if ARGS and ARGS[0] in CASES else 'gan'
C = CASES[CASE]
F_MV = float(ARGS[-1]) if ARGS and ARGS[-1][0].isdigit() else C['F']
X_RANGE, E_RANGE, ZOOM_X, ZOOM_TOP = C['X_RANGE'], C['E_RANGE'], C['ZOOM_X'], C['ZOOM_TOP']
PSI_SCALE = C['PSI_SCALE']
MIN_SHARE = 0.05           # subbands drawn: those with at least this share of J
LW = 1.0                   # band edges


def solve(p, F):
    """Converged quantized solution at oxide field F (V/m)."""
    dev = Device(p)
    psi_S = brentq(lambda s: dev.oxide_field(dev.solve_sp(s)['Qs']) - F, 0.2, 1.2, xtol=1e-4)
    sol = dev.solve_sp(psi_S)
    J, d = dev.current(sol)
    return dev, sol, J, d['J_i']


def drawn(E, Ji):
    """Indices of the subbands with at least MIN_SHARE of J, from the lowest."""
    o = np.argsort(E)
    return o[:max(1, int(np.sum(Ji[o] / Ji.sum() >= MIN_SHARE)))]


def arrow(ax, x0, x1, y, lw, color):
    ax.annotate('', xy=(x1, y), xytext=(x0, y),
                arrowprops=dict(arrowstyle='-|>', lw=lw, color=color, mutation_scale=5 + 2 * lw,
                                shrinkA=0, shrinkB=0), zorder=5)


def bracket(ax, x, y0, y1, text, side='right', color=INK):
    """Vertical double arrow from y0 to y1 at x, with a label."""
    ax.annotate('', xy=(x, y1), xytext=(x, y0),
                arrowprops=dict(arrowstyle='<|-|>', lw=0.5, color=color, mutation_scale=5, shrinkA=0, shrinkB=0),
                zorder=6)
    dx = 0.2 if side == 'right' else -0.2
    ax.text(x + dx, 0.5 * (y0 + y1), text, ha='left' if side == 'right' else 'right', va='center', color=color,
            zorder=6, bbox=dict(fc='white', ec='none', pad=0.4))


def bands(ax, p, F, dev, sol):
    """Dielectric and semiconductor conduction-band edges, E_F and the region labels. Returns E_C(0), U_ox(0)."""
    Fn = F * 1e-9
    U0 = dev.zeta - sol['psi'][0]
    Uox0 = U0 + p.dEc
    ax.axvspan(X_RANGE[0], 0, color=OX, zorder=0, lw=0)
    x_ox = np.linspace(X_RANGE[0], 0, 200)
    ax.plot(x_ox, Uox0 + Fn * x_ox, color=INK, lw=LW, zorder=3)
    ax.plot([0, 0], [U0, Uox0], color=INK, lw=LW, zorder=3)
    xs, Us = dev.xs * 1e9, dev.zeta - sol['psi']
    ax.plot(xs, Us, color=INK, lw=LW, zorder=3)
    ax.axhline(0, color=INK, lw=0.6, ls=(0, (4, 2)), zorder=2)
    ax.text(X_RANGE[1] - 0.2, -0.04, '$E_F$', ha='right', va='top')
    ax.text(X_RANGE[1] - 0.2, np.interp(X_RANGE[1] - 0.2, xs, Us) + 0.05, '$E_C$', ha='right', va='bottom')
    ax.text(-0.25, E_RANGE[1] - 0.07, 'Dielectric', ha='right', va='top')
    ax.text(0.25, E_RANGE[1] - 0.07, 'Semiconductor', ha='left', va='top')
    ax.set_xlim(*X_RANGE)
    ax.set_ylim(*E_RANGE)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.minorticks_off()
    ax.set_xlabel('Position, $x$')
    return U0, Uox0


def textbook(ax, p, F, dev, sol):
    U0, Uox0 = bands(ax, p, F, dev, sol)
    ax.plot([0, 1.0], [U0, U0], color=C_TB, lw=1.2, zorder=4)
    arrow(ax, 0, -p.dEc / (F * 1e-9), U0, 1.8, C_TB)
    ax.text(1.15, U0, '$E_C(0)$', ha='left', va='center', color=C_TB)
    bracket(ax, 0.4, U0, Uox0, r'$\phi_B = \Delta E_C$', color=C_TB)


def quantized(ax, p, F, dev, sol, Ji):
    U0, Uox0 = bands(ax, p, F, dev, sol)
    Fn = F * 1e-9
    E = sol['E']
    share = Ji / Ji.sum()
    order = drawn(E, Ji)
    for i in order:
        ax.plot([0, 1.0], [E[i], E[i]], color=C_Q, lw=0.8, zorder=4)
        arrow(ax, 0, -(Uox0 - E[i]) / Fn, E[i], 0.4 + 2.6 * share[i], C_Q)
    for k, i in enumerate(order):
        dy, va = C['LAB'][k]                           # label offset from its line (eV) and alignment
        lead = abs(dy) > 0.1                           # far labels get a leader line
        if lead:
            ax.plot([1.0, 1.5], [E[i], E[i] + dy], color=C_Q, lw=0.4, zorder=4)
        ax.text(1.6 if lead else 1.15, E[i] + dy, f'$E_{k}$', ha='left', va=va, color=C_Q, zorder=6,
                bbox=dict(fc='white', ec='none', pad=0.2) if va == 'center' else None)
    # One barrier per drawn subband, phi_i = U_ox(0) - E_i. A dotted guide carries U_ox(0) into the semiconductor.
    xb = [C['PHI_X0'] + C['PHI_DX'] * k for k in range(len(order))]
    ax.plot([0, xb[-1] + 0.25], [Uox0, Uox0], color=INK, lw=0.5, ls=(0, (1, 1.5)), zorder=2)
    for k, i in enumerate(order):
        ax.plot([xb[k] - 0.15, xb[k] + 0.15], [E[i], E[i]], color=C_Q, lw=0.5, zorder=6)
        bracket(ax, xb[k], E[i], Uox0, rf'$\phi_{k}$', color=C_Q)
    bracket(ax, 0.4, U0, Uox0, r'$\Delta E_C$')
    ylo = U0 - C['PAD']
    ax.add_patch(plt.Rectangle((ZOOM_X[0], ylo), ZOOM_X[1] - ZOOM_X[0], ZOOM_TOP - ylo, fill=False, ec='#666666',
                               lw=0.5, ls=(0, (3, 2)), zorder=6))
    return U0, Uox0, E[order], share[order]


def well(ax, dev, sol, Ji):
    xb = sol['x_box'] * 1e9
    xs, Us = dev.xs * 1e9, dev.zeta - sol['psi']
    U0 = Us[0]
    E, xi = sol['E'], sol['xi']
    share = Ji / Ji.sum()
    order = drawn(E, Ji)
    ax.axvspan(ZOOM_X[0], 0, color=OX, zorder=0, lw=0)
    m = xs <= ZOOM_X[1]
    ax.plot(xs[m], Us[m], color=INK, lw=LW, zorder=3)
    ax.plot([0, 0], [U0, 1.0], color=INK, lw=LW, zorder=3)
    ax.axhline(0, color=INK, lw=0.6, ls=(0, (4, 2)), zorder=2)
    ax.text(0.5 * ZOOM_X[0], -0.004 if C['EF_BELOW'] else 0.004, '$E_F$', ha='center',
            va='top' if C['EF_BELOW'] else 'bottom')
    ax.text(C['EC_X'], np.interp(C['EC_X'], xs, Us) - 0.01, '$E_C(x)$', ha='left', va='top')
    peak = None
    for k, i in enumerate(order):
        Ei = E[i]
        dens = xi[:, i] ** 2 * 1e-9
        x_t = float(np.interp(Ei, Us, xs))                  # classical turning point
        mm = (xb >= 0) & (xb <= ZOOM_X[1]) & ((dens > 0.02 * dens.max()) | (xb <= x_t))
        ax.fill_between(xb[mm], Ei, Ei + PSI_SCALE * dens[mm], color=C_Q, alpha=0.22 if k == 0 else 0.12, lw=0,
                        zorder=2)
        ax.plot(xb[mm], Ei + PSI_SCALE * dens[mm], color=C_Q, lw=0.4, zorder=2)
        ax.plot([0, x_t], [Ei, Ei], color=C_Q, lw=0.8, zorder=4)
        lab = f'$E_{k}$ ({100 * share[i]:.0f}%)'
        if k == 0:
            ax.text(x_t + 0.7, Ei - 0.004, lab, ha='left', va='top', color=C_Q, zorder=6,
                    bbox=dict(fc='white', ec='none', pad=0.3))
        else:
            ax.text(0.2, Ei + 0.004, lab, ha='left', va='bottom', color=C_Q, zorder=6)
        if k == 0:
            j = np.argmax(np.where(mm, dens, 0))
            peak = (xb[j], Ei + PSI_SCALE * dens[j])
    ax.annotate(r'$|\xi_0(x)|^2$', xy=(peak[0] + 0.3, peak[1] - 0.01), xytext=(peak[0] + 0.6, peak[1] + C['XI_DY']),
                ha='left', va='center', arrowprops=dict(arrowstyle='-', lw=0.4, color=INK, shrinkA=1, shrinkB=0))
    ax.plot([0, C['BR_X']], [U0, U0], color=INK, lw=0.5, ls=(0, (1, 1.5)), zorder=2)
    ax.annotate('', xy=(C['BR_X'], 0.0), xytext=(C['BR_X'], U0),
                arrowprops=dict(arrowstyle='<|-|>', lw=0.5, color=INK, mutation_scale=5, shrinkA=0, shrinkB=0))
    ax.text(C['BR_X'] - 0.15, 0.55 * U0, f'$E_F - E_C(0)$\n$=$ {-U0:.2f} eV', ha='right', va='center')
    ax.text(3.6, U0 + 0.012, f"{C['name']}, {F_MV:g} MV/cm", ha='center', va='bottom')
    ax.set_xlim(*ZOOM_X)
    ax.set_ylim(U0 - C['PAD'], ZOOM_TOP)
    ax.xaxis.set_major_locator(MultipleLocator(2))
    ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.yaxis.set_major_locator(MultipleLocator(C['Y_MAJOR']))
    ax.yaxis.set_minor_locator(MultipleLocator(C['Y_MAJOR'] / 4))
    ax.yaxis.tick_right()
    ax.yaxis.set_label_position('right')
    ax.tick_params(which='both', left=True)
    ax.set_xlabel('$x$ (nm)')
    ax.set_ylabel('$E - E_F$ (eV)')
    return 1.0 - share[order].sum()


CAPTION = """**Fig. X.** Conduction-band diagrams of an n-type MOS capacitor in accumulation at the same oxide field. The gate
is to the left and is not shown. (a) Conventional Fowler–Nordheim model. The emitter is treated as a free-electron gas at 0 K, and all electrons tunnel
from the conduction-band edge at the interface, $E_C(0)$, through a triangular barrier of height
$\\phi_B = \\Delta E_C$. The model does not use the band bending, the position of $E_F$ or the quantized states.
(b) Quantized accumulation layer. The band bending confines the electrons in subbands $E_i$ above $E_C(0)$. Each
subband tunnels through its own barrier, $\\phi_i = \\Delta E_C - [E_i - E_C(0)]$, which is lower than $\\Delta E_C$.
The dotted line carries the top of the barrier at the interface into the semiconductor, so that each $\\phi_i$ is
shown from its subband.
The arrow widths are proportional to the share of the tunneling current from each subband. (c) Enlarged view of the
dashed region in (b), calculated self-consistently (Schrödinger–Poisson) for {MAT} ($N_D$ = 10¹⁶ cm⁻³,
300 K) at $F_{{ox}}$ = {F} MV/cm. The shaded curves are $|\\xi_i(x)|^2$. The percentages give the share of the
tunneling current from each subband. The higher states carry the remaining {R}% of the current. Panels (a) and (b) are drawn to scale from the solution in (c).
"""


def main():
    p = C['params']()
    F = F_MV * 1e8
    dev, sol, J, Ji = solve(p, F)
    ieee()
    ps.OUT = fs.OUT
    fig = plt.figure(figsize=(WIDTH, 2.55))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.86], wspace=0.07)
    a = fig.add_subplot(gs[0])
    b = fig.add_subplot(gs[1])
    c = fig.add_subplot(gs[2])
    textbook(a, p, F, dev, sol)
    U0, Uox0, E, share = quantized(b, p, F, dev, sol, Ji)
    rest = well(c, dev, sol, Ji)
    a.set_ylabel('Electron energy, $E$')
    for ax, t in ((a, 'a'), (b, 'b'), (c, 'c')):
        label(ax, t)
    fig.subplots_adjust(left=0.035, right=0.935, top=0.92, bottom=0.12)
    ps.save(fig, f'band_diagram_{CASE}')
    plt.close(fig)
    with open(os.path.join(fs.OUT, f'band_diagram_{CASE}_caption.md'), 'w') as fh:
        fh.write(CAPTION.replace('{MAT}', C['cap']).replace('{F}', f'{F_MV:g}').replace('{R}', f'{100 * rest:.0f}').replace('{{', '{').replace('}}', '}'))
    print(f'F_ox {dev.oxide_field(sol["Qs"]) / 1e8:.3f} MV/cm, psi_S {sol["psi_S"]:.3f} V, E_F - E_C(0) {-U0:.3f} eV')
    for k, (e, s) in enumerate(zip(E, share)):
        print(f'E_{k} - E_F {e:+.3f} eV, barrier {Uox0 - e:.3f} eV, share of J {100 * s:.1f} %')
    print(f'J {J / 1e4:.3e} A/cm2')


if __name__ == '__main__':
    main()
