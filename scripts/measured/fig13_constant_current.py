"""Figure 13: constant-current stress on a fresh device. The rise of the gate voltage at fixed current gives the
flat-band shift from trapped charge directly, without converting currents through the calculated line.

Run: the SMU forces 1 nA for 1 s, then steps to I_SET and records V_G(t) on a logarithmic time scale.

Analysis.
1. Charging. While the gate voltage ramps up, the forced current charges the total capacitance on the gate line. The
   slope of the linear ramp before the tunneling onset gives C_total = I_SET / (dV/dt).
2. Tunneling current. I_tun = I_SET - C_total dV/dt. Points where the displacement part exceeds 20 % are not used.
3. Trap-free voltage. At J = I_SET / area the calculated Fowler-Nordheim line gives the trap-free interface field and,
   through the model V_G(F_ox) relation with V_FB = 1.86 V, the trap-free gate voltage V_0.
4. Trapped charge. If the current is Fowler-Nordheim tunneling, a fixed current needs a fixed interface field, so
   Delta V_G = V_G - V_0 is the flat-band shift. N_eq = C_ox Delta V_G / q is the equivalent sheet density at the interface.
5. Injected fluence Q = integral of I_tun dt / (q area).

Prints the numbers to figures/data/fig13_constant_current.txt.
Needs figures/data/fig03_model.csv and CCS_FILE (the I/V-t sampling data file).
Usage:  CCS_FILE=/path/to/file.txt python3 scripts/measured/fig13_constant_current.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter  # noqa: E402

Q_E = 1.602176634e-19
C_OX = 8.8541878128e-14 * f3.EPS_OX / 55e-7          # F/cm^2
PER_VOLT = C_OX / Q_E                                  # cm^-2 per V


def main():
    path = os.environ.get('CCS_FILE')
    if not path:
        sys.exit('Set CCS_FILE to the constant-current sampling data file.')
    rows = [ln.split('\t') for ln in open(path, encoding='latin-1').read().splitlines()]
    head = rows[0]
    d = np.array([[float(x) for x in r] for r in rows[1:] if len(r) >= len(head) and r[0].strip()])
    t, I, V = d[:, head.index('Time')], d[:, head.index('I1')], d[:, head.index('V1')]
    I_set = float(np.median(I))

    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    ok = np.isfinite(a[:, 3]) & (a[:, 3] > 0)
    Fc, Jc, VG, FG = a[ok, 2], a[ok, 3], a[:, 1], a[:, 2]
    J = I_set / f3.AREA
    F0 = float(np.interp(np.log(J), np.log(Jc), Fc))
    V0 = float(np.interp(F0, FG, VG))

    ramp = (V > V[0]) & (V < 0.6 * V0)
    dvdt_ramp = np.polyfit(t[ramp], V[ramp], 1)[0]
    C_tot = I_set / dvdt_ramp
    dvdt = np.gradient(V, t)
    frac = C_tot * dvdt / I_set
    I_tun = np.clip(I_set - C_tot * dvdt, 0, None)
    Q = np.concatenate([[0.0], np.cumsum(0.5 * (I_tun[1:] + I_tun[:-1]) * np.diff(t))]) / f3.AREA / Q_E
    use = (frac < 0.2) & (V > V0 - 1)
    dV = V - V0
    N = dV * PER_VOLT

    lines = [f'I_set {I_set:.3g} A (J {J:.3g} A/cm2); trap-free F_int {F0:.3f} MV/cm, trap-free V_G {V0:.2f} V',
             f'Charging ramp {dvdt_ramp:.1f} V/s -> total capacitance {C_tot:.3g} F '
             f'(device oxide capacitance {C_OX * f3.AREA:.3g} F)',
             f'N_eq per volt {PER_VOLT:.3g} cm^-2',
             't (s), V_G (V), Delta V_G (V), N_eq (cm^-2), displacement fraction, Q (cm^-2)']
    for k in np.nonzero(use)[0]:
        lines.append(f'{t[k]:9.3f} {V[k]:.3f} {dV[k]:.3f} {N[k]:.3e} {frac[k]:.3f} {Q[k]:.3e}')
    lt = np.log10(t)
    for lo, hi in ((0.5, 2), (2, 8), (8, 32), (32, t[-1])):
        s = (t >= lo) & (t <= hi)
        b = np.polyfit(lt[s], V[s], 1)[0]
        lines.append(f'{lo:g}-{hi:.0f} s: {b:.2f} V per decade of time = {b * PER_VOLT:.2e} cm^-2 per decade')
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(ps.OUT, 'data', 'fig13_constant_current.txt'), 'w') as fh:
        fh.write(txt + '\n')

    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 2.8))
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.semilogx(Q[use], dV[use], ls='none', marker='o', ms=3, color=ps.COLORS['ink'], zorder=3)
    ax.set_xlabel(r'Injected electron fluence, $Q$ (cm$^{-2}$)')
    ax.set_ylabel(r'Gate-voltage shift, $\Delta V_G$ (V)')
    ax.set_ylim(0, 1.1 * np.nanmax(dV[use]))
    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.xaxis.set_minor_formatter(NullFormatter())
    sec = ax.secondary_yaxis('right', functions=(lambda v: v * PER_VOLT / 1e12, lambda n: n * 1e12 / PER_VOLT))
    sec.set_ylabel(r'$N_{\mathrm{eq}}$ (10$^{12}$ cm$^{-2}$)')
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig13_constant_current')
    plt.close(fig)
    with open(os.path.join(ps.OUT, 'fig13_constant_current_caption.md'), 'w') as fh:
        fh.write(f"""**Figure 13.** Constant-current stress of a fresh Ni / ALD Al₂O₃ (55 nm) / n-GaN capacitor at
{I_set * 1e9:.0f} nA ({J:.2e} A/cm²), 300 K. The gate-voltage shift $\\Delta V_G = V_G - V_0$ is plotted against the injected
electron fluence. $V_0$ = {V0:.2f} V is the trap-free gate voltage for this current from the calculated Fowler–Nordheim line
($F_{{int}}$ = {F0:.2f} MV/cm, $V_{{FB}}$ = 1.86 V, $\\varepsilon_{{ox}}$ = {f3.EPS_OX}). At fixed current the interface field is fixed,
so $\\Delta V_G$ is the flat-band shift from trapped charge. The right axis gives the equivalent negative sheet charge at
the interface, $N_{{eq}} = C_{{ox}}\\Delta V_G/q$. The fluence uses the tunneling current, the forced current minus the
charging current of the measured total capacitance ({C_tot * 1e9:.2f} nF); points where the charging current exceeds 20 %
of the forced current are not shown.
""")


if __name__ == '__main__':
    main()
