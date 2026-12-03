"""Figure 4: Poole-Frenkel conduction at low field, calculated Fowler-Nordheim tunneling, and the trapped charge
inferred from the difference, for one measured sweep.

(a) Measured J against the field axis F_axis (from V_G with no oxide charge, as in Figure 3). Poole-Frenkel fit in
    region I only. Calculated Fowler-Nordheim current (Stage 1 model, not fitted) with a band for
    Delta E_C = 2.1 +/- 0.1 eV and m_ox = 0.35 +/- 0.05 m0. Horizontal arrows show the field deficit
    F_axis - F_int, where F_int is the interface field at which the calculated line gives the measured J.
(b) Equivalent trapped charge at the interface, N_eq = eps0 eps_ox (F_axis - F_int) / q, for F_axis >= 2.6 MV/cm,
    where tunneling carries the current. The band follows from the band in (a).

Needs figures/data/fig03_model.csv, figures/data/fig04_fn_band.csv and MEAS_DIR.
Usage:  MEAS_DIR=/path/to/VNA8642C_AndrewData_12012026 python3 scripts/fig04_trapped_charge.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

Q = 1.602176634e-19
EPS0 = 8.8541878128e-14          # F/cm
KT = 0.025852                    # eV at 300 K
SWEEP = 'R3C1_D9'                # region-I eps_r close to 3, highest breakdown field of those sweeps
PF_RANGE = (2.0, 2.6)            # MV/cm, region I
FN_FROM = 2.6                    # MV/cm, tunneling carries the current above this field
ARROW_J = (1e-4, 1e-3, 1e-2, 1e-1)   # A/cm^2
BAND_FILE = os.path.join(ps.OUT, 'data', 'fig04_fn_band.csv')


def eps_from_slope(b):
    return Q / (np.pi * EPS0) / (KT * b) ** 2


def load():
    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    m = dict(V_G=a[:, 1], F_ox=a[:, 2] * 1e8, J=a[:, 3] * 1e4)
    ok = np.isfinite(m['J']) & (m['J'] > 0)
    central = (m['F_ox'][ok] / 1e8, m['J'][ok] / 1e4)                 # MV/cm, A/cm^2
    rows = np.genfromtxt(BAND_FILE, delimiter=',', skip_header=1, dtype=None, encoding='utf-8')
    band = {}
    for edge in ('low', 'high'):
        r = [x for x in rows if x[0] == edge and x[4] > 0]
        band[edge] = (np.array([x[3] for x in r]), np.array([x[4] for x in r]))
    d = next(x for x in f3.load_iv(os.environ['MEAS_DIR']) if x['name'] == SWEEP)
    keep = (d['I'] > 10 * f3.NOISE_A) & (d['V'] > f3.V_FB)
    F = f3.to_field(d['V'][keep], m) / 1e8                               # MV/cm
    J = d['I'][keep] / f3.AREA
    return central, band, dict(name=SWEEP, F=F, J=J, F_bd=f3.to_field(d['V_bd'], m) / 1e8)


def f_int(curve, J):
    """Interface field (MV/cm) at which a calculated curve gives current density J."""
    F, Jm = curve
    return np.interp(np.log10(J), np.log10(Jm), F, left=np.nan, right=np.nan)


def pf_fit(d):
    s = (d['F'] >= PF_RANGE[0]) & (d['F'] <= PF_RANGE[1])
    F = d['F'][s] * 1e6
    b, a = np.polyfit(np.sqrt(F), np.log(d['J'][s] / F), 1)
    return a, b, eps_from_slope(b), int(s.sum())


def inferred_charge(d, curve):
    s = d['F'] >= FN_FROM
    dF = d['F'][s] - f_int(curve, d['J'][s])                             # MV/cm
    return d['F'][s], EPS0 * f3.EPS_OX * dF * 1e6 / Q                    # cm^-2


def plot(central, band, d, pf):
    ps.use()
    fig, (pa, pb) = plt.subplots(1, 2, figsize=(6.9, 3.2), gridspec_kw=dict(wspace=0.36))
    ink, gray = ps.COLORS['ink'], '#d9d9d9'
    blue, orange = ps.COLORS['blue'], ps.COLORS['orange']

    # ------------------------------------------------------------ (a)
    pa.axvspan(*PF_RANGE, color=gray, lw=0, zorder=0, label='Poole–Frenkel fit range')
    # The band runs to 6.5 MV/cm. The high-current edge is computed only up to its last point above the axis top
    # (10^2 A/cm^2), so beyond that point it is set above the axis. The axis stops at 10^0 A/cm^2.
    Fg = np.linspace(1.5, 6.5, 500)
    lo = np.exp(np.interp(Fg, band['low'][0], np.log(band['low'][1]), left=np.nan, right=np.nan))
    hi = np.exp(np.interp(Fg, band['high'][0], np.log(band['high'][1]), left=np.nan, right=np.log(1e4)))
    pa.fill_between(Fg, lo, hi, color=blue, alpha=0.18, lw=0, zorder=1,
                    label=r'Fowler–Nordheim, $\Delta E_C$ ± 0.1 eV, $m_{\mathrm{ox}}$ ± 0.05 $m_0$')
    pa.semilogy(*central, color=blue, lw=1.6, zorder=3, label='Fowler–Nordheim, calculated (not fitted)')
    a, b, eps_r, _ = pf
    Ff = np.linspace(*PF_RANGE, 50) * 1e6
    Fx = np.linspace(1.7, 3.4, 100) * 1e6
    pa.semilogy(Fx / 1e6, Fx * np.exp(a + b * np.sqrt(Fx)), color=orange, lw=1.0, ls=(0, (4, 2)), zorder=3)
    pa.semilogy(Ff / 1e6, Ff * np.exp(a + b * np.sqrt(Ff)), color=orange, lw=2.0, zorder=4,
                label=rf'Poole–Frenkel fit, $\varepsilon_r$ = {eps_r:.1f} (dashed: extended)')
    pa.semilogy(d['F'], d['J'], color=ink, lw=0.9, zorder=5, label=f"Measured, {d['name']}")
    for Jt in ARROW_J:
        if Jt > d['J'].max():
            continue
        k = np.nonzero(d['J'] >= Jt)[0][0]
        x1, x0 = d['F'][k], f_int(central, Jt)
        if np.isfinite(x0) and x1 - x0 > 0.15:
            pa.annotate('', xy=(x1, Jt), xytext=(x0, Jt), zorder=6,
                        arrowprops=dict(arrowstyle='->', color=ink, lw=0.8, shrinkA=1, shrinkB=1))
    pa.add_line(Line2D([], [], color=ink, lw=0.8, marker=r'$\rightarrow$', ms=9, ls='-',
                       label=r'Field deficit, $F_{\mathrm{axis}} - F_{\mathrm{int}}$'))
    pa.set_xlim(1.5, 7.0)
    pa.set_ylim(1e-8, 1e0)
    pa.set_xlabel(r'Field from gate voltage, $F_{\mathrm{axis}}$ (MV/cm)')
    pa.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    pa.set_yscale('log')
    pa.xaxis.set_major_locator(MultipleLocator(1))
    pa.xaxis.set_minor_locator(MultipleLocator(0.25))
    pa.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    pa.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    pa.yaxis.set_minor_formatter(NullFormatter())
    pa.legend(loc='lower right', fontsize=5.6, handlelength=2.2, borderaxespad=0.3, labelspacing=0.35)
    pa.text(-0.2, 1.02, '(a)', transform=pa.transAxes, fontsize=9, fontweight='bold', va='bottom')

    # ------------------------------------------------------------ (b)
    Fc, Nc = inferred_charge(d, central)
    _, Nl = inferred_charge(d, band['low'])
    _, Nh = inferred_charge(d, band['high'])
    pb.fill_between(Fc, Nh / 1e12, Nl / 1e12, color=ink, alpha=0.15, lw=0, label='Band from (a)')
    pb.plot(Fc, Nc / 1e12, color=ink, lw=1.2, label='From the calculated line')
    pb.axhline(0, color=ps.COLORS['gray'], lw=0.6)
    pb.set_xlim(FN_FROM, np.ceil(d['F'].max() * 2) / 2)
    pb.set_xlabel(r'Field from gate voltage, $F_{\mathrm{axis}}$ (MV/cm)')
    pb.set_ylabel(r'Equivalent trapped charge at the interface ($10^{12}$ cm$^{-2}$)')
    pb.xaxis.set_major_locator(MultipleLocator(0.5))
    pb.legend(loc='upper left', fontsize=6.5, handlelength=2.2, borderaxespad=0.4)
    pb.text(-0.2, 1.02, '(b)', transform=pb.transAxes, fontsize=9, fontweight='bold', va='bottom')

    fig.subplots_adjust(left=0.08, right=0.99, top=0.92, bottom=0.15)
    ps.save(fig, 'fig04_trapped_charge')
    plt.close(fig)
    return Fc, Nc, Nl, Nh


def write_outputs(d, pf, Fc, Nc, Nl, Nh):
    a, b, eps_r, n = pf
    with open(os.path.join(ps.OUT, 'data', 'fig04_trapped_charge.csv'), 'w') as fh:
        fh.write(f"# sweep {d['name']}; Poole-Frenkel fit {PF_RANGE[0]}-{PF_RANGE[1]} MV/cm: a = {a:.6f}, "
                 f"b = {b:.6e} (V/cm)^-1/2, eps_r = {eps_r:.3f}, points = {n}\n")
        fh.write('F_axis_MVcm,N_eq_cm2,N_eq_band_low_cm2,N_eq_band_high_cm2\n')
        for row in zip(Fc, Nc, Nh, Nl):
            fh.write('%.5f,%.4e,%.4e,%.4e\n' % row)
    at = {F: np.interp(F, Fc, Nc) for F in (3.0, 3.5, 4.0, 4.4, 5.0, 6.0) if F <= Fc.max()}
    txt = f"""**Figure 4.** Separation of the measured gate current of one Ni / ALD Al₂O₃ (55 nm) / n-GaN (0001) capacitor
({d['name']}, 275 µm diameter, 300 K, accumulation, breakdown at {d['F_bd']:.2f} MV/cm) into Poole–Frenkel conduction at
low field and Fowler–Nordheim tunneling with trapped charge. (a) Measured current density $J$ against $F_{{axis}}$,
the oxide field calculated from the gate voltage with no charge in the oxide. The Poole–Frenkel fit uses
{PF_RANGE[0]}–{PF_RANGE[1]} MV/cm only (shaded) and gives $\\varepsilon_r$ = {eps_r:.1f}, close to the optical permittivity
of Al₂O₃ (approximately 3). The Fowler–Nordheim current is calculated with the Stage 1 model and is not fitted
($\\Delta E_C$ = 2.1 eV, $m_{{ox}}$ = 0.35 $m_0$). The band shows $\\Delta E_C$ = 2.0–2.2 eV with $m_{{ox}}$ =
0.30–0.40 $m_0$. Each arrow starts at the interface field $F_{{int}}$ at which the calculated line gives the measured
current and ends at the measured point. (b) Equivalent trapped charge at the interface,
$N_{{eq}} = \\varepsilon_0\\varepsilon_{{ox}}(F_{{axis}} - F_{{int}})/q$, above {FN_FROM} MV/cm, where tunneling carries the
current. Charge deeper in the oxide would need a larger amount. The band follows from the band in (a). The field
conversion uses $V_{{FB}}$ = 1.86 V and $\\varepsilon_{{ox}}$ = {f3.EPS_OX}.
"""
    with open(os.path.join(ps.OUT, 'fig04_trapped_charge_caption.md'), 'w') as fh:
        fh.write(txt)
    print(f"{d['name']}: PF eps_r {eps_r:.3f} ({n} points), breakdown {d['F_bd']:.2f} MV/cm")
    for F, N in at.items():
        print(f'  F_axis {F:.1f} MV/cm: N_eq {N:.2e} cm^-2 (band {np.interp(F, Fc, Nh):.2e} to {np.interp(F, Fc, Nl):.2e})')


def main():
    if not os.environ.get('MEAS_DIR'):
        sys.exit('Set MEAS_DIR to the measurement folder.')
    central, band, d = load()
    pf = pf_fit(d)
    Fc, Nc, Nl, Nh = plot(central, band, d, pf)
    write_outputs(d, pf, Fc, Nc, Nl, Nh)


if __name__ == '__main__':
    main()
