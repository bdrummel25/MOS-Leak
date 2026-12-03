"""Figure 4: measured J-E with the Fowler-Nordheim model, and a Poole-Frenkel fit to the low-field region.

One sweep only (SWEEP below).
(a) Measured J against F_ox, the Stage 1 Fowler-Nordheim model, and Poole-Frenkel fits in region I and region IV
    (solid over each fit range, dashed outside it).
(b) Poole-Frenkel plot, ln(J/F) against sqrt(F), with the linear fits.

Poole-Frenkel form:  J = F exp(a + b sqrt(F)),  b = (q/kT) sqrt(q / (pi eps0 eps_r)).
The fit is free in a and b. b gives eps_r. At one temperature, a cannot separate the trap depth from the
density and mobility of the trapped electrons.

Needs the model cache figures/data/fig03_model.csv (from scripts/fig03_JE_measured.py) and MEAS_DIR.
Usage:  MEAS_DIR=/path/to/VNA8642C_AndrewData_12012026 python3 scripts/fig04_poole_frenkel.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

Q = 1.602176634e-19
EPS0 = 8.8541878128e-14          # F/cm
KT = 0.025852                    # eV at 300 K
FITS = {'I': dict(range=(2.0, 2.6), ext=(1.7, 4.0), color='#f47230'),     # regions of docs/measurement_comparison.md
        'IV': dict(range=(5.3, 6.1), ext=(4.3, 7.0), color='#00b894')}
SWEEP = 'R4C1_D0'                # the sweep to analyze


def eps_from_slope(b):
    """eps_r from the slope b of ln(J/F) against sqrt(F), with F in V/cm."""
    return Q / (np.pi * EPS0) / (KT * b) ** 2


def read_model():
    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    return dict(V_G=a[:, 1], F_ox=a[:, 2] * 1e8, J=a[:, 3] * 1e4)


def prepare(meas):
    m = read_model()
    data = []
    for d in f3.load_iv(meas):
        keep = (d['I'] > 10 * f3.NOISE_A) & (d['V'] > f3.V_FB)
        F = f3.to_field(d['V'][keep], m) / 100.0          # V/cm
        J = d['I'][keep] / f3.AREA                         # A/cm^2
        data.append(dict(name=d['name'], F=F, J=J, F_bd=f3.to_field(d['V_bd'], m) / 100.0,
                         J_bd=d['I_bd'] / f3.AREA))
    return m, data


def fit(d):
    """Linear fit of ln(J/F) against sqrt(F) in each range of FITS. Returns {region: (a, b, eps_r, points)}."""
    out = {}
    for reg, f in FITS.items():
        lo, hi = f['range'][0] * 1e6, f['range'][1] * 1e6
        s = (d['F'] >= lo) & (d['F'] <= hi)
        b, a = np.polyfit(np.sqrt(d['F'][s]), np.log(d['J'][s] / d['F'][s]), 1)
        out[reg] = (a, b, eps_from_slope(b), int(s.sum()))
    return out


def plot(m, d, res):
    ps.use()
    fig, (pa, pb) = plt.subplots(1, 2, figsize=(6.9, 3.2), gridspec_kw=dict(wspace=0.34))
    ink, gray = ps.COLORS['ink'], '#d9d9d9'

    # ------------------------------------------------------------ (a) J against F_ox
    for k, f in enumerate(FITS.values()):
        pa.axvspan(*f['range'], color=gray, lw=0, zorder=0, label='Fit ranges' if k == 0 else None)
    pa.semilogy(d['F'] / 1e6, d['J'], color=ink, lw=0.8, zorder=2, label=f"Measured, {d['name']}")
    ok = np.isfinite(m['J'])
    pa.semilogy(m['F_ox'][ok] / 1e8, m['J'][ok] / 1e4, color=ps.COLORS['blue'], lw=1.6, zorder=3,
                label='Fowler–Nordheim model')
    for reg, f in FITS.items():
        a, b, eps_r, _ = res[reg]
        pf = lambda F: F * np.exp(a + b * np.sqrt(F))
        Fx = np.linspace(*f['ext'], 200) * 1e6
        Ff = np.linspace(*f['range'], 50) * 1e6
        pa.semilogy(Fx / 1e6, pf(Fx), color=f['color'], lw=1.0, ls=(0, (4, 2)), zorder=3)
        pa.semilogy(Ff / 1e6, pf(Ff), color=f['color'], lw=2.0, zorder=4,
                    label=rf'Poole–Frenkel fit, region {reg}, $\varepsilon_r$ = {eps_r:.1f}')
    pa.plot([], [], color=ink, lw=1.0, ls=(0, (4, 2)), label='Fits outside their ranges')
    pa.set_xlim(1.5, 7.5)
    pa.set_ylim(1e-8, 1e2)
    pa.set_xlabel(r'Oxide field, $F_{\mathrm{ox}}$ (MV/cm)')
    pa.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    pa.xaxis.set_major_locator(MultipleLocator(1))
    pa.xaxis.set_minor_locator(MultipleLocator(0.25))
    pa.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    pa.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    pa.yaxis.set_minor_formatter(NullFormatter())
    pa.legend(loc='lower right', fontsize=6.0, handlelength=2.4, borderaxespad=0.4)
    pa.text(-0.2, 1.02, '(a)', transform=pa.transAxes, fontsize=9, fontweight='bold', va='bottom')

    # ------------------------------------------------------------ (b) Poole-Frenkel plot
    for k, f in enumerate(FITS.values()):
        pb.axvspan(np.sqrt(f['range'][0] * 1e6), np.sqrt(f['range'][1] * 1e6), color=gray, lw=0, zorder=0,
                   label='Fit ranges' if k == 0 else None)
    pb.plot(np.sqrt(d['F']), np.log(d['J'] / d['F']), ls='none', marker='o', ms=1.8, mew=0, color=ink,
            alpha=0.8, zorder=2, label=f"Measured, {d['name']}")
    for reg, f in FITS.items():
        a, b, eps_r, _ = res[reg]
        x = np.sqrt(np.linspace(*f['ext'], 100) * 1e6)
        xf = np.sqrt(np.linspace(*f['range'], 50) * 1e6)
        pb.plot(x, a + b * x, color=f['color'], lw=1.0, ls=(0, (4, 2)), zorder=3)
        pb.plot(xf, a + b * xf, color=f['color'], lw=2.0, zorder=4,
                label=rf'Linear fit, region {reg}, $\varepsilon_r$ = {eps_r:.1f}')
    pb.set_xlim(np.sqrt(1.7e6), np.sqrt(7.0e6))
    pb.set_xlabel(r'$F_{\mathrm{ox}}^{1/2}$ ((V/cm)$^{1/2}$)')
    pb.set_ylabel(r'$\ln\,[\,J/F_{\mathrm{ox}}$ (A V$^{-1}$ cm$^{-1}$)$\,]$')
    pb.legend(loc='upper left', fontsize=6.0, handlelength=2.4, borderaxespad=0.4, markerscale=2.5)
    pb.text(-0.2, 1.02, '(b)', transform=pb.transAxes, fontsize=9, fontweight='bold', va='bottom')

    fig.subplots_adjust(left=0.08, right=0.99, top=0.92, bottom=0.15)
    ps.save(fig, 'fig04_poole_frenkel')
    plt.close(fig)


def write_outputs(d, res):
    os.makedirs(os.path.join(ps.OUT, 'data'), exist_ok=True)
    with open(os.path.join(ps.OUT, 'data', 'fig04_poole_frenkel_fit.csv'), 'w') as fh:
        fh.write('# ln(J/F) = a + b sqrt(F), J in A/cm^2, F in V/cm, T = 300 K, sweep ' + d['name'] + '\n')
        fh.write('region,F_lo_MVcm,F_hi_MVcm,points,a,b_per_sqrt_Vcm,eps_r\n')
        for reg, f in FITS.items():
            a, b, e, n = res[reg]
            fh.write(f"{reg},{f['range'][0]},{f['range'][1]},{n},{a:.6f},{b:.6e},{e:.3f}\n")
    rI, rIV = res['I'], res['IV']
    fI, fIV = FITS['I']['range'], FITS['IV']['range']
    txt = f"""**Figure 4.** Poole–Frenkel analysis of the measured gate current of one Ni / ALD Al₂O₃ (55 nm) / n-GaN (0001)
capacitor ({d['name']}, 275 µm diameter, 300 K, accumulation). (a) Measured current density $J$ against the oxide field
$F_{{ox}}$, the Stage 1 Fowler–Nordheim model (as in Figure 3), and Poole–Frenkel fits in two ranges (shaded):
{fI[0]}–{fI[1]} MV/cm (region I) and {fIV[0]}–{fIV[1]} MV/cm (region IV). Each fit is solid over its range and dashed
outside it. (b) The same data in Poole–Frenkel form, $\\ln(J/F_{{ox}})$ against $\\sqrt{{F_{{ox}}}}$, with the linear fits.
The fit form is $J = F_{{ox}}\\exp(a + b\\sqrt{{F_{{ox}}}})$, with $a$ and $b$ free, over points above 30 pA
({rI[3]} points in region I, {rIV[3]} in region IV). The slope gives $\\varepsilon_r$ from
$b = (q/kT)\\sqrt{{q/\\pi\\varepsilon_0\\varepsilon_r}}$: {rI[2]:.1f} in region I and {rIV[2]:.1f} in region IV. The optical
permittivity of Al₂O₃ is approximately 3, and the static value from C–V is 8.0. At one temperature, the intercept $a$
cannot separate the trap depth from the density and mobility of the trapped electrons. The oxide field uses the same
conversion as Figure 3 and does not include trapped charge.
"""
    with open(os.path.join(ps.OUT, 'fig04_poole_frenkel_caption.md'), 'w') as fh:
        fh.write(txt)
    for reg in FITS:
        a, b, e, n = res[reg]
        print(f"{d['name']} region {reg}: eps_r {e:.3f}, a {a:.4f}, b {b:.5e}, points {n}")


def main():
    meas = os.environ.get('MEAS_DIR')
    if not meas:
        sys.exit('Set MEAS_DIR to the measurement folder.')
    m, data = prepare(meas)
    d = next(x for x in data if x['name'] == SWEEP)
    res = fit(d)
    write_outputs(d, res)
    plot(m, d, res)


if __name__ == '__main__':
    main()
