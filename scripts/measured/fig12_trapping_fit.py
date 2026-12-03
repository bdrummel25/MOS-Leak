"""Figure 12: trapping-kinetics fit (two trap species, or a log-uniform distribution of cross sections; the plot shows
the distribution fit) to current transients at fixed gate voltage (fresh devices).

Model (hypothesis H1 of docs/research_plan.md):
    J(t)   = J_FN(F_axis - N(t) / K)                  calculated Fowler-Nordheim line, not fitted
    N(t)   = sum_i N_i(t)                             trapped charge, equivalent sheet density at the interface
    dN_i/dt = (J / q) * sigma_i * (N_t,i - N_i)       first-order capture of the injected electrons
K = eps0 eps_ox / q per MV/cm (4.44e12 cm^-2 per MV/cm). At t = 0 the oxide is free of charge and the current is the
calculated trap-free value. The fit parameters are the capture cross sections sigma_i and the trap densities N_t,i of
two trap species. The fit minimizes the rms difference in log10 J.

Fits:
  - each transient alone;
  - one parameter set for all transients together (joint fit). If one set fits all voltages, the trapping is
    controlled by the injected charge alone; if not, capture also depends on the field.

Prints the parameters to figures/data/fig12_trapping_fit.txt.
Needs figures/data/fig03_model.csv and SAMPLING_DIR (as Figure 11).
Usage:  SAMPLING_DIR=/path/a:/path/b python3 scripts/measured/fig12_trapping_fit.py
"""
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402
import fig11_transients as f11  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter  # noqa: E402

Q = 1.602176634e-19
K = 8.8541878128e-14 * f3.EPS_OX / Q * 1e6          # cm^-2 per MV/cm
P0 = [-13.0, -16.0, 12.5, 12.4]                      # two species: log10 sigma_1, sigma_2 (cm^2), log10 N_t1, N_t2 (cm^-2)
P0_DIST = [12.0, -12.0, -17.0]                       # distribution: log10 (N_t per decade of sigma), log10 sigma_max, sigma_min
N_BINS = 41


def ln_jfn(central):
    Fc, Jc = central
    return lambda F: np.interp(F, Fc, np.log(Jc))


def species(par):
    """Two species (4 parameters) or a log-uniform distribution of sigma (3 parameters)."""
    if len(par) == 4:
        return 10 ** np.asarray(par[:2]), 10 ** np.asarray(par[2:])
    lo, hi = sorted(par[1:3])
    lg = np.linspace(lo, hi, N_BINS)
    return 10 ** lg, np.full(N_BINS, 10 ** par[0] * (hi - lo) / N_BINS)


def simulate(par, F_axis, t, lnj):
    sig, Nt = species(par)

    def rhs(lt, N):
        J = np.exp(lnj(F_axis - N.sum() / K))
        return np.exp(lt) * (J / Q) * sig * (Nt - N)

    sol = solve_ivp(rhs, [np.log(1e-10), np.log(t[-1])], np.zeros(len(sig)), t_eval=np.log(t), rtol=1e-7, atol=1e5,
                    method='LSODA')
    N = sol.y.sum(0)
    return np.exp(lnj(F_axis - N / K)), N


def residual(par, runs, lnj):
    r = []
    for run in runs:
        Jm, _ = simulate(par, run['F_axis'], run['t'], lnj)
        r.append(np.log10(Jm) - np.log10(run['J']))
    return np.concatenate(r)


def prepare(r, every=1):
    floor = 5e-9 if len(r['t']) > 200 else 1e-9      # logarithmic runs average more samples per point
    ok = r['I'] > 5 * max(r['noise'], floor)
    t, J = r['t'][ok][::every], (r['I'][ok] / f3.AREA)[::every]
    return dict(name=r['name'], label=f"{r['base']:.0f} to {r['V']:.0f} V, {r['t'][-1]:.0f} s", V=r['V'],
                F_axis=r['F_axis'], t=t, J=J)


def fit(runs, lnj, p0=P0):
    res = least_squares(residual, p0, args=(runs, lnj), x_scale=1.0)
    return res.x, np.sqrt(np.mean(res.fun ** 2))


def plot(runs, single, joint, lnj):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 2.9))
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    colors = [ps.COLORS['blue'], ps.COLORS['orange'], ps.COLORS['ink'], '#00b894']
    for k, run in enumerate(runs):
        ax.loglog(run['t'], run['J'], ls='none', marker='o', ms=2.0, color=colors[k % 4], zorder=3,
                  label=f"Measured, {run['label']}")
        tt = np.logspace(-7, np.log10(run['t'][-1]), 300)
        Jm, _ = simulate(single[k][0], run['F_axis'], tt, lnj)
        ax.loglog(tt, Jm, color=colors[k % 4], lw=1.0, zorder=4)
        ax.plot(1e-7, np.exp(lnj(run['F_axis'])), marker='<', ms=5, color=colors[k % 4], zorder=5, clip_on=False)
    ax.plot([], [], color='k', lw=1.0, label='Trapping model')
    ax.plot([], [], ls='none', marker='<', color='k', ms=5, label='Calculated trap-free current')
    ax.set_xlim(1e-7, 300)
    ax.set_ylim(1e-6, 10)
    ax.set_xlabel('Time after the voltage step (s)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='upper right', fontsize=5.6, handlelength=1.8, borderaxespad=0.4, labelspacing=0.3,
              framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig12_trapping_fit')
    plt.close(fig)


def fmt(par):
    if len(par) == 3:
        lo, hi = sorted(par[1:3])
        return (f'log-uniform sigma from {10 ** lo:.1e} to {10 ** hi:.1e} cm^2, {10 ** par[0]:.2e} cm^-2 per decade '
                f'(total {10 ** par[0] * (hi - lo):.2e})')
    return (f'sigma = {10 ** par[0]:.2e}, {10 ** par[1]:.2e} cm^2; '
            f'N_t = {10 ** par[2]:.2e}, {10 ** par[3]:.2e} cm^-2 (total {10 ** par[2] + 10 ** par[3]:.2e})')


def main():
    folder = os.environ.get('SAMPLING_DIR')
    if not folder:
        sys.exit('Set SAMPLING_DIR to the folder(s) with the sampling files.')
    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    m = dict(V_G=a[:, 1], F_ox=a[:, 2] * 1e8)
    ok = np.isfinite(a[:, 3]) & (a[:, 3] > 0)
    central = (a[ok, 2], a[ok, 3])
    lnj = ln_jfn(central)
    import glob
    import re
    files = [f for d in folder.split(os.pathsep) for f in glob.glob(os.path.join(d, '*.txt'))]
    files = [f for f in files if not f.endswith('-s.txt') and f11.analyse_ok(f)]
    files.sort(key=lambda f: [int(x) for x in re.findall(r'(\d+)_(\d+)_(\d+) PM', f)[0]])
    runs_all = [f11.analyse(f, m, central) for f in files]
    runs = [prepare(r, every=max(1, len(r['t']) // 400)) for r in runs_all]
    lines = ['Two-species capture model with the calculated Fowler-Nordheim line (no fitted tunneling parameters).']
    single = []
    for run in runs:
        lines.append(f"{run['label']} ({run['name']}): trap-free J {np.exp(lnj(run['F_axis'])):.3g} A/cm2")
        for p0 in (P0, P0_DIST):
            par, rms = fit([run], lnj, p0)
            lines.append(f'   {fmt(par)}; rms {rms:.3f} decades')
        single.append((par, rms))                       # the distribution fit is plotted
    for p0 in (P0, P0_DIST):
        par, rms = fit(runs, lnj, p0)
        lines.append(f'Joint fit, all runs: {fmt(par)}; rms {rms:.3f} decades')
        for run in runs:
            r = residual(par, [run], lnj)
            lines.append(f"   {run['label']}: rms {np.sqrt(np.mean(r ** 2)):.3f} decades, mean {np.mean(r):+.3f}")
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(ps.OUT, 'data', 'fig12_trapping_fit.txt'), 'w') as fh:
        fh.write(txt + '\n')
    with open(os.path.join(ps.OUT, 'fig12_trapping_fit_caption.md'), 'w') as fh:
        fh.write("""**Figure 12.** Current transients at fixed gate voltage on fresh Ni / ALD Al₂O₃ (55 nm) / n-GaN capacitors
(points, as in Figure 11) and the trapping model (lines). Model: the current is the calculated Fowler–Nordheim current
at the interface field, which is lowered by the trapped charge; the charge grows by first-order capture of the injected
electrons, $dN_i/dt = (J/q)\\,\\sigma_i\\,(N_{t,i} - N_i)$, with a log-uniform distribution of capture cross sections
$\\sigma_i$. The tunneling parameters are not fitted; the fitted parameters are the trap density per decade of $\\sigma$ and
the range of $\\sigma$, for each transient. Triangles mark the calculated trap-free current at $t = 0$.
""")
    plot(runs, single, (par, rms), lnj)


if __name__ == '__main__':
    main()
