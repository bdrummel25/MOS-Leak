"""Band diagrams in accumulation: textbook FN model against the quantized accumulation layer (IEEE double-column).

(a) and (b) are general and carry no numbers. They are drawn to scale from a self-consistent solution for an n-type
accumulation layer, with the parameters of Al2O3 / n-GaN at F_ox = 3 MV/cm (default). (c) is the calculated example
for that material system, with numbers. The caption is in sic/figures/band_diagram_caption.md.

(a) Textbook model on the same bands as (b). With phi_B = Delta E_C, all electrons tunnel from E_C(0).
(b) Quantized accumulation layer. Each subband E_i tunnels through its own barrier. Arrow width ~ share of J.
(c) The dashed region in (b): E_C(x), the subbands, |xi_i|^2 and the share of J from each subband.

Writes sic/figures/band_diagram.{pdf,png,svg} (7.16 in wide, 600 dpi PNG) and band_diagram_caption.md.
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
WIDTH = 7.16               # in, IEEE double column
X_RANGE = (-8.0, 6.0)      # nm, (a) and (b)
E_RANGE = (-0.85, 2.0)     # eV, (a) and (b)
ZOOM_X = (-0.6, 6.0)       # nm, (c)
ZOOM_TOP = 0.22            # eV, (c)
N_STATES = 3               # subbands drawn
PSI_SCALE = 0.25           # eV per nm^-1 of |xi|^2
FS = 8                     # pt, all text
LW = 1.0                   # band edges
C_Q = '#1f5fbf'            # quantized
C_TB = '#d9541e'           # textbook
INK = '#000000'
OX = '#ececec'             # dielectric shading


def ieee():
    ps.use()
    plt.rcParams.update({
        'font.family': 'serif',
        'font.serif': ['Times New Roman', 'Liberation Serif', 'DejaVu Serif'],
        'mathtext.fontset': 'stix',
        'font.size': FS, 'axes.labelsize': FS, 'xtick.labelsize': FS, 'ytick.labelsize': FS,
        'axes.linewidth': 0.5, 'savefig.dpi': 600,
    })


def solve(p, F):
    """Converged quantized solution at oxide field F (V/m)."""
    dev = Device(p)
    psi_S = brentq(lambda s: dev.oxide_field(dev.solve_sp(s)['Qs']) - F, 0.2, 1.2, xtol=1e-4)
    sol = dev.solve_sp(psi_S)
    J, d = dev.current(sol)
    return dev, sol, J, d['J_i']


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
    ax.text(X_RANGE[1] - 0.15, 0.03, '$E_F$', ha='right', va='bottom')
    ax.text(X_RANGE[1] - 0.15, np.interp(X_RANGE[1] - 0.15, xs, Us) - 0.05, '$E_C$', ha='right', va='top')
    ax.text(-0.25, E_RANGE[1] - 0.07, 'Dielectric', ha='right', va='top')
    ax.text(0.25, E_RANGE[1] - 0.07, 'Semiconductor', ha='left', va='top')
    ax.annotate('Gate', xy=(X_RANGE[0] + 0.1, E_RANGE[1] - 0.42), xytext=(X_RANGE[0] + 1.7, E_RANGE[1] - 0.42),
                ha='left', va='center', arrowprops=dict(arrowstyle='-|>', lw=0.5, color=INK, mutation_scale=5))
    ax.set_xlim(*X_RANGE)
    ax.set_ylim(*E_RANGE)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.minorticks_off()
    ax.set_xlabel('Position, $x$')
    return U0, Uox0


def label(ax, tag):
    ax.text(-0.02, 1.015, f'({tag})', transform=ax.transAxes, ha='left', va='bottom')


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
    order = np.argsort(E)[:N_STATES]
    for i in order:
        ax.plot([0, 1.0], [E[i], E[i]], color=C_Q, lw=0.8, zorder=4)
        arrow(ax, 0, -(Uox0 - E[i]) / Fn, E[i], 0.4 + 2.6 * share[i], C_Q)
    ax.text(1.15, E[order[0]], '$E_0$', ha='left', va='center', color=C_Q)
    ax.text(1.15, 0.5 * (E[order[1]] + E[order[2]]) + 0.06, '$E_1, E_2$', ha='left', va='bottom', color=C_Q)
    bracket(ax, -0.4, E[order[0]], Uox0, r'$\phi_0$', side='left', color=C_Q)
    bracket(ax, 0.4, U0, Uox0, r'$\Delta E_C$')
    ylo = U0 - 0.06
    ax.add_patch(plt.Rectangle((ZOOM_X[0], ylo), ZOOM_X[1] - ZOOM_X[0], ZOOM_TOP - ylo, fill=False, ec='#666666',
                               lw=0.5, ls=(0, (3, 2)), zorder=6))
    ax.text(ZOOM_X[1] - 0.1, ZOOM_TOP + 0.03, '(c)', ha='right', va='bottom', color='#444444')
    return U0, Uox0, E[order], share[order]


def well(ax, dev, sol, Ji):
    xb = sol['x_box'] * 1e9
    xs, Us = dev.xs * 1e9, dev.zeta - sol['psi']
    U0 = Us[0]
    E, xi = sol['E'], sol['xi']
    share = Ji / Ji.sum()
    order = np.argsort(E)[:N_STATES]
    ax.axvspan(ZOOM_X[0], 0, color=OX, zorder=0, lw=0)
    m = xs <= ZOOM_X[1]
    ax.plot(xs[m], Us[m], color=INK, lw=LW, zorder=3)
    ax.plot([0, 0], [U0, 1.0], color=INK, lw=LW, zorder=3)
    ax.axhline(0, color=INK, lw=0.6, ls=(0, (4, 2)), zorder=2)
    ax.text(0.15, -0.008, '$E_F$', ha='left', va='top')
    ax.text(1.9, -0.26, '$E_C(x)$', ha='left', va='center')
    peak = None
    for k, i in enumerate(order):
        Ei = E[i]
        dens = xi[:, i] ** 2 * 1e-9
        mm = (xb >= 0) & (xb <= ZOOM_X[1])
        ax.fill_between(xb[mm], Ei, Ei + PSI_SCALE * dens[mm], color=C_Q, alpha=0.22 if k == 0 else 0.09, lw=0,
                        zorder=2)
        ax.plot(xb[mm], Ei + PSI_SCALE * dens[mm], color=C_Q, lw=0.4, zorder=2)
        ax.plot([0, ZOOM_X[1]], [Ei, Ei], color=C_Q, lw=0.8, zorder=4)
        txt = f'$E_{k}$ ({100 * share[i]:.0f}%)'
        if k == 0:
            ax.text(ZOOM_X[1] - 0.1, Ei - 0.01, txt, ha='right', va='top', color=C_Q)
            j = np.argmax(np.where(mm, dens, 0))
            peak = (xb[j], Ei + PSI_SCALE * dens[j])
        elif k == 1:
            ax.text(1.15, Ei + 0.006, txt, ha='left', va='bottom', color=C_Q, zorder=6,
                    bbox=dict(fc='white', ec='none', pad=0.2))
        else:
            ax.text(0.15, Ei + 0.012, txt, ha='left', va='bottom', color=C_Q)
    ax.annotate(r'$|\xi_0(x)|^2$', xy=(peak[0] + 0.35, peak[1] - 0.01), xytext=(2.3, -0.03), ha='left', va='center',
                arrowprops=dict(arrowstyle='-', lw=0.4, color=INK, shrinkA=1, shrinkB=0))
    ax.plot([0, 5.6], [U0, U0], color=INK, lw=0.5, ls=(0, (1, 1.5)), zorder=2)
    ax.annotate('', xy=(5.6, 0.0), xytext=(5.6, U0),
                arrowprops=dict(arrowstyle='<|-|>', lw=0.5, color=INK, mutation_scale=5, shrinkA=0, shrinkB=0))
    ax.text(5.45, 0.5 * U0 - 0.02, f'$E_F - E_C(0)$\n$=$ {-U0:.2f} eV', ha='right', va='center')
    ax.text(0.5 * (ZOOM_X[0] + ZOOM_X[1]) + 0.3, ZOOM_TOP - 0.015, f'Al$_2$O$_3$/n-GaN, {F_MV:g} MV/cm',
            ha='center', va='top')
    ax.set_xlim(*ZOOM_X)
    ax.set_ylim(U0 - 0.06, ZOOM_TOP)
    ax.xaxis.set_major_locator(MultipleLocator(2))
    ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.yaxis.set_major_locator(MultipleLocator(0.1))
    ax.yaxis.set_minor_locator(MultipleLocator(0.05))
    ax.yaxis.tick_right()
    ax.yaxis.set_label_position('right')
    ax.tick_params(which='both', left=True)
    ax.set_xlabel('$x$ (nm)')
    ax.set_ylabel('$E - E_F$ (eV)')


CAPTION = """**Fig. X.** Conduction-band diagrams of an n-type MOS capacitor in accumulation at the same oxide field.
(a) Textbook Fowler–Nordheim model. The emitter is treated as a free-electron gas at 0 K, and all electrons tunnel
from the conduction-band edge at the interface, $E_C(0)$, through a triangular barrier of height
$\\phi_B = \\Delta E_C$. The model does not use the band bending, the position of $E_F$ or the quantized states.
(b) Quantized accumulation layer. The band bending confines the electrons in subbands $E_i$ above $E_C(0)$. Each
subband tunnels through its own barrier, $\\phi_i = \\Delta E_C - [E_i - E_C(0)]$, which is lower than $\\Delta E_C$.
The arrow widths are proportional to the share of the tunneling current from each subband. (c) Enlarged view of the
dashed region in (b), calculated self-consistently (Schrödinger–Poisson) for Al₂O₃/n-GaN ($N_D$ = 10¹⁶ cm⁻³,
300 K) at $F_{{ox}}$ = {F} MV/cm. The shaded curves are $|\\xi_i(x)|^2$. The percentages give the share of the
tunneling current from each subband. Panels (a) and (b) are drawn to scale from the solution in (c).
"""


def main():
    p = Params(eps_ox=8.02)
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
    well(c, dev, sol, Ji)
    a.set_ylabel('Electron energy, $E$')
    for ax, t in ((a, 'a'), (b, 'b'), (c, 'c')):
        label(ax, t)
    fig.subplots_adjust(left=0.035, right=0.935, top=0.92, bottom=0.12)
    ps.save(fig, 'band_diagram')
    plt.close(fig)
    with open(os.path.join(fs.OUT, 'band_diagram_caption.md'), 'w') as fh:
        fh.write(CAPTION.replace('{F}', f'{F_MV:g}').replace('{{', '{').replace('}}', '}'))
    print(f'F_ox {dev.oxide_field(sol["Qs"]) / 1e8:.3f} MV/cm, psi_S {sol["psi_S"]:.3f} V, E_F - E_C(0) {-U0:.3f} eV')
    for k, (e, s) in enumerate(zip(E, share)):
        print(f'E_{k} - E_F {e:+.3f} eV, barrier {Uox0 - e:.3f} eV, share of J {100 * s:.1f} %')
    print(f'J {J / 1e4:.3e} A/cm2')


if __name__ == '__main__':
    main()
