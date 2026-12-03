"""Figure 4: measured J-E with the Fowler-Nordheim model, and a Poole-Frenkel fit to the low-field region.

(a) Measured J against F_ox (as in Figure 3), the Stage 1 Fowler-Nordheim model, and the Poole-Frenkel fit
    (solid over the fit range, dashed outside it).
(b) Poole-Frenkel plot, ln(J/F) against sqrt(F), with the linear fit in the fit range.

Poole-Frenkel form:  J = F exp(a + b sqrt(F)),  b = (q/kT) sqrt(q / (pi eps0 eps_r)).
The fit is free in a and b, and uses all six sweeps together. b gives eps_r. At one temperature, a cannot
separate the trap depth from the density and mobility of the trapped electrons.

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
FIT_RANGE = (2.0, 2.6)           # MV/cm, region I of docs/measurement_comparison.md
MIN_PTS = 10                     # minimum points above the noise in the fit range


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


def fit(data):
    """Linear fits of ln(J/F) against sqrt(F) in FIT_RANGE.

    The common fit has one slope b for all sweeps and one intercept per sweep, so that the offsets between
    devices do not bias the slope. The plotted line uses the mean intercept. Sweeps with fewer than MIN_PTS points
    above the noise in the fit range are reported but not used.
    """
    lo, hi = FIT_RANGE[0] * 1e6, FIT_RANGE[1] * 1e6
    xs, ys, per = [], [], []
    for d in data:
        s = (d['F'] >= lo) & (d['F'] <= hi)
        x, y = np.sqrt(d['F'][s]), np.log(d['J'][s] / d['F'][s])
        used = len(x) >= MIN_PTS
        per.append((d['name'], eps_from_slope(np.polyfit(x, y, 1)[0]) if len(x) > 2 else np.nan, len(x), used))
        if used:
            xs.append(x)
            ys.append(y)
    num = sum(np.sum((x - x.mean()) * (y - y.mean())) for x, y in zip(xs, ys))
    den = sum(np.sum((x - x.mean()) ** 2) for x in xs)
    b = num / den
    a = np.mean([y.mean() - b * x.mean() for x, y in zip(xs, ys)])
    return a, b, per


def plot(m, data, a, b):
    ps.use()
    fig, (pa, pb) = plt.subplots(1, 2, figsize=(6.9, 3.2), gridspec_kw=dict(wspace=0.34))
    ink, gray = ps.COLORS['ink'], '#d9d9d9'
    eps_r = eps_from_slope(b)
    pf = lambda F: F * np.exp(a + b * np.sqrt(F))          # F in V/cm, J in A/cm^2

    # ------------------------------------------------------------ (a) J against F_ox
    pa.axvspan(*FIT_RANGE, color=gray, lw=0, zorder=0, label='Poole–Frenkel fit range')
    for k, d in enumerate(data):
        pa.semilogy(d['F'] / 1e6, d['J'], color=ink, lw=0.7, alpha=0.75, zorder=2,
                    label='Measured, six capacitors' if k == 0 else None)
    ok = np.isfinite(m['J'])
    pa.semilogy(m['F_ox'][ok] / 1e8, m['J'][ok] / 1e4, color=ps.COLORS['blue'], lw=1.6, zorder=3,
                label='Fowler–Nordheim model')
    Ff = np.linspace(*FIT_RANGE, 50) * 1e6
    Fx = np.linspace(1.7, 4.0, 200) * 1e6
    pa.semilogy(Fx / 1e6, pf(Fx), color=ps.COLORS['orange'], lw=1.2, ls=(0, (4, 2)), zorder=3,
                label='Poole–Frenkel fit, outside the fit range')
    pa.semilogy(Ff / 1e6, pf(Ff), color=ps.COLORS['orange'], lw=2.0, zorder=4,
                label=rf'Poole–Frenkel fit, $\varepsilon_r$ = {eps_r:.1f}')
    pa.set_xlim(1.5, 8.5)
    pa.set_ylim(1e-8, 1e2)
    pa.set_xlabel(r'Oxide field, $F_{\mathrm{ox}}$ (MV/cm)')
    pa.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    pa.xaxis.set_major_locator(MultipleLocator(1))
    pa.xaxis.set_minor_locator(MultipleLocator(0.25))
    pa.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    pa.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    pa.yaxis.set_minor_formatter(NullFormatter())
    pa.legend(loc='lower right', fontsize=6.5, handlelength=2.4, borderaxespad=0.5)
    pa.text(-0.2, 1.02, '(a)', transform=pa.transAxes, fontsize=9, fontweight='bold', va='bottom')

    # ------------------------------------------------------------ (b) Poole-Frenkel plot
    lo, hi = FIT_RANGE[0] * 1e6, FIT_RANGE[1] * 1e6
    pb.axvspan(np.sqrt(lo), np.sqrt(hi), color=gray, lw=0, zorder=0, label='Fit range')
    for k, d in enumerate(data):
        s = (d['F'] >= 1.8e6) & (d['F'] <= 3.4e6)
        pb.plot(np.sqrt(d['F'][s]), np.log(d['J'][s] / d['F'][s]), ls='none', marker='o', ms=1.8, mew=0,
                color=ink, alpha=0.7, zorder=2, label='Measured, six capacitors' if k == 0 else None)
    x = np.sqrt(np.linspace(1.8e6, 3.4e6, 100))
    xf = np.sqrt(Ff)
    pb.plot(x, a + b * x, color=ps.COLORS['orange'], lw=1.2, ls=(0, (4, 2)), zorder=3,
            label='Linear fit, outside the fit range')
    pb.plot(xf, a + b * xf, color=ps.COLORS['orange'], lw=2.0, zorder=4,
            label=rf'Linear fit, $\varepsilon_r$ = {eps_r:.1f}')
    pb.set_xlim(np.sqrt(1.8e6), np.sqrt(3.4e6))
    pb.set_xlabel(r'$F_{\mathrm{ox}}^{1/2}$ ((V/cm)$^{1/2}$)')
    pb.set_ylabel(r'$\ln\,[\,J/F_{\mathrm{ox}}$ (A V$^{-1}$ cm$^{-1}$)$\,]$')
    pb.legend(loc='upper left', fontsize=6.5, handlelength=2.4, borderaxespad=0.5, markerscale=2.5)
    pb.text(-0.2, 1.02, '(b)', transform=pb.transAxes, fontsize=9, fontweight='bold', va='bottom')

    fig.subplots_adjust(left=0.08, right=0.99, top=0.92, bottom=0.15)
    ps.save(fig, 'fig04_poole_frenkel')
    plt.close(fig)


def write_outputs(a, b, per):
    eps_r = eps_from_slope(b)
    rng = sorted(e for _, e, _, used in per if used)
    n_used = sum(1 for *_, used in per if used)
    os.makedirs(os.path.join(ps.OUT, 'data'), exist_ok=True)
    with open(os.path.join(ps.OUT, 'data', 'fig04_poole_frenkel_fit.csv'), 'w') as fh:
        fh.write('# ln(J/F) = a + b sqrt(F), J in A/cm^2, F in V/cm, fit range '
                 f'{FIT_RANGE[0]}-{FIT_RANGE[1]} MV/cm, T = 300 K\n')
        fh.write('sweep,eps_r_single_fit,points_in_range,used_in_common_fit\n')
        for name, e, n, used in per:
            fh.write(f'{name},{e:.3f},{n},{used}\n')
        fh.write(f'common,{eps_r:.3f},,\n# common slope b = {b:.6e} (V/cm)^-1/2, mean intercept a = {a:.6f}\n')
    txt = f"""**Figure 4.** Poole–Frenkel analysis of the measured gate current of Ni / ALD Al₂O₃ (55 nm) / n-GaN (0001)
capacitors (275 µm diameter, 300 K, accumulation). (a) Measured current density $J$ against the oxide field
$F_{{ox}}$ for six capacitors, the Stage 1 Fowler–Nordheim model (as in Figure 3), and the Poole–Frenkel fit. The
fit is solid over its range ({FIT_RANGE[0]}–{FIT_RANGE[1]} MV/cm, shaded). The dashed line extends it to 4 MV/cm. (b) The same data in
Poole–Frenkel form, $\\ln(J/F_{{ox}})$ against $\\sqrt{{F_{{ox}}}}$, with the linear fit. The fit form is
$J = F_{{ox}}\\exp(a + b\\sqrt{{F_{{ox}}}})$. It has one slope $b$ for {n_used} sweeps and one intercept $a$ for each sweep.
The line shows the mean intercept. One sweep has too few points above the noise in the fit range and is not used.
The slope gives $\\varepsilon_r$ = {eps_r:.1f}, from $b = (q/kT)\\sqrt{{q/\\pi\\varepsilon_0\\varepsilon_r}}$. Fits to
the single sweeps that are used give $\\varepsilon_r$ = {rng[0]:.1f} to {rng[-1]:.1f}. The optical permittivity of Al₂O₃ is approximately 3. At one
temperature, the intercept $a$ cannot separate the trap depth from the density and mobility of the trapped
electrons. The oxide field uses the same conversion as Figure 3.
"""
    with open(os.path.join(ps.OUT, 'fig04_poole_frenkel_caption.md'), 'w') as fh:
        fh.write(txt)
    print(f'common-slope eps_r {eps_r:.3f}, a {a:.4f}, b {b:.5e}')
    for name, e, n, used in per:
        print(f'  {name:10s} eps_r {e:.2f}  points {n}  used {used}')


def main():
    meas = os.environ.get('MEAS_DIR')
    if not meas:
        sys.exit('Set MEAS_DIR to the measurement folder.')
    m, data = prepare(meas)
    a, b, per = fit(data)
    write_outputs(a, b, per)
    plot(m, data, a, b)


if __name__ == '__main__':
    main()
