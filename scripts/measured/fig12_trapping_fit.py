"""Figure 12: trapped charge and capture kinetics from one 100 s current transient (fresh device, step 15 V -> 25 V).

(a) Measured J(t), the calculated trap-free current, and one trapping model that reproduces the data.
(b) The trapped charge per decade of injected fluence, dN/dlog10(Q), plotted against sigma_eff = 1/Q.

Step 1, no kinetic model. The calculated Fowler-Nordheim line (Stage 1 model, not fitted) converts each measured J into
an interface field F_int. The field deficit gives the trapped charge as an equivalent sheet density at the interface,
N = K (F_axis - F_int), K = eps0 eps_ox / q per MV/cm. The integral of J gives the injected electron fluence Q.

Step 2, interpretation of dN/dlog10(Q). For first-order capture of the injected electrons, a trap with cross section
sigma is filled when sigma Q is approximately 1. The derivative dN/dlog10(Q) at fluence Q is then the density of traps per
decade of cross section near sigma = 1/Q. This needs no assumption about the shape of the trap distribution. It mixes
traps of all energies and depths that capture at that rate, and it gives the charge projected to the interface.

Step 3, one model that reproduces J(t). Capture into a log-uniform distribution of cross sections,
dN_i/dt = (J/q) sigma_i (N_t,i - N_i), with J from the calculated line at the lowered field. Other distributions in energy,
depth and cross section can give the same J(t); the fitted values are an example, not a unique result.

The current before the first sample (0.48 ms) is not measured. Q there is estimated by extending the power law
J ~ t^-n of the first 50 ms back to t = 0; panel (b) starts at the first sample.

Prints the numbers to figures/data/fig12_trapping_fit.txt.
Needs figures/data/fig03_model.csv and TRANSIENT_FILE (the I/V-t sampling data file of the 100 s run).
Usage:  TRANSIENT_FILE=/path/to/file.txt python3 scripts/measured/fig12_trapping_fit.py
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

Q_E = 1.602176634e-19
K = 8.8541878128e-14 * f3.EPS_OX / Q_E * 1e6         # cm^-2 per MV/cm
N_BINS = 41
P0 = [12.0, -12.0, -17.0]                             # log10 density per decade, log10 sigma_max, log10 sigma_min


def load(path, m, central):
    t, I, V = f11.read(path)
    Fc, Jc = central
    J = I / f3.AREA
    F_axis = f3.to_field(V, m) / 1e8
    F_int = np.interp(np.log(J), np.log(Jc), Fc)
    N = K * (F_axis - F_int)
    early = t <= 0.05
    n = -np.polyfit(np.log10(t[early]), np.log10(J[early]), 1)[0]
    Q0 = J[0] * t[0] / (1 - n) / Q_E
    Qf = Q0 + np.concatenate([[0.0], np.cumsum(0.5 * (J[1:] + J[:-1]) * np.diff(t))]) / Q_E
    return dict(t=t, J=J, V=V, F_axis=F_axis, N=N, Qf=Qf, n=n, Q0=Q0)


def local_slope(x, y, half=0.25):
    """dy/dx by a straight-line fit over x +/- half (x in decades), only where the full window has data."""
    out = np.full(x.shape, np.nan)
    for k, x0 in enumerate(x):
        w = np.abs(x - x0) <= half
        if w.sum() >= 4 and x0 - half >= x[0] - 1e-9 and x0 + half <= x[-1] + 1e-9:
            out[k] = np.polyfit(x[w], y[w], 1)[0]
    return out


def simulate(par, F_axis, t, lnj):
    lo, hi = sorted(par[1:3])
    sig = 10 ** np.linspace(lo, hi, N_BINS)
    Nt = np.full(N_BINS, 10 ** par[0] * (hi - lo) / N_BINS)

    def rhs(lt, N):
        J = np.exp(lnj(F_axis - N.sum() / K))
        return np.exp(lt) * (J / Q_E) * sig * (Nt - N)

    sol = solve_ivp(rhs, [np.log(1e-10), np.log(t[-1])], np.zeros(N_BINS), t_eval=np.log(t), rtol=1e-7, atol=1e5,
                    method='LSODA')
    return np.exp(lnj(F_axis - sol.y.sum(0) / K))


def plot(d, spec, par, lnj):
    ps.use()
    fig, (a, b) = plt.subplots(2, 1, figsize=(ps.WIDTH_1COL, 4.6))
    for ax in (a, b):
        ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
        ax.set_axisbelow(True)
    ink, blue, orange = ps.COLORS['ink'], ps.COLORS['blue'], ps.COLORS['orange']
    a.loglog(d['t'], d['J'], ls='none', marker='o', ms=2.5, color=ink, zorder=3, label='Measured')
    tt = np.logspace(-7, np.log10(d['t'][-1]), 300)
    a.loglog(tt, simulate(par, d['F_axis'], tt, lnj), color=orange, lw=1.2, zorder=2,
             label='Trapping model (one possible trap distribution)')
    a.axhline(np.exp(lnj(d['F_axis'])), color=blue, lw=1.0, ls=(0, (4, 2)), zorder=1,
              label='Calculated trap-free current')
    a.set_xlim(1e-7, 300)
    a.set_ylim(1e-5, 10)
    a.set_xlabel('Time after the voltage step (s)')
    a.set_ylabel(r'$J$ (A/cm$^2$)')
    a.xaxis.set_major_locator(LogLocator(base=10, numticks=20))
    a.xaxis.set_minor_formatter(NullFormatter())
    a.legend(loc='lower left', fontsize=6.0, handlelength=2.0, borderaxespad=0.4, labelspacing=0.3,
             framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    a.text(0.98, 0.95, '(a)', transform=a.transAxes, ha='right', va='top', fontsize=8)

    sig_eff, dens = spec
    ok = np.isfinite(dens)
    b.semilogx(sig_eff[ok], dens[ok] / 1e12, color=ink, lw=1.2)
    b.set_xlabel(r'Effective capture cross section, $\sigma_{\mathrm{eff}} = 1/Q$ (cm$^2$)')
    b.set_ylabel(r'$dN/d\log_{10}Q$ (10$^{12}$ cm$^{-2}$)')
    b.set_ylim(0, 1.25 * np.nanmax(dens) / 1e12)
    b.set_xlim(3e-17, 2e-14)
    b.xaxis.set_major_locator(LogLocator(base=10, numticks=20))
    b.xaxis.set_minor_formatter(NullFormatter())
    b.text(0.98, 0.95, '(b)', transform=b.transAxes, ha='right', va='top', fontsize=8)
    fig.tight_layout(pad=0.3, h_pad=0.8)
    ps.save(fig, 'fig12_trapping_fit')
    plt.close(fig)


def main():
    path = os.environ.get('TRANSIENT_FILE')
    if not path:
        sys.exit('Set TRANSIENT_FILE to the I/V-t sampling data file.')
    a_ = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    m = dict(V_G=a_[:, 1], F_ox=a_[:, 2] * 1e8)
    ok = np.isfinite(a_[:, 3]) & (a_[:, 3] > 0)
    central = (a_[ok, 2], a_[ok, 3])
    lnj = lambda F: np.interp(F, central[0], np.log(central[1]))  # noqa: E731
    d = load(path, m, central)

    dens = local_slope(np.log10(d['Qf']), d['N'])
    spec = (1 / d['Qf'], dens)
    res = least_squares(lambda p: np.log10(simulate(p, d['F_axis'], d['t'], lnj)) - np.log10(d['J']), P0)
    par, rms = res.x, np.sqrt(np.mean(res.fun ** 2))

    lines = [f"Step to {d['V']:.0f} V, F_axis {d['F_axis']:.3f} MV/cm, calculated trap-free J "
             f"{np.exp(lnj(d['F_axis'])):.3g} A/cm2",
             f"First sample {d['t'][0] * 1e3:.2f} ms; power-law exponent over the first 50 ms {d['n']:.2f}; "
             f"estimated fluence before the first sample {d['Q0']:.2e} cm^-2",
             't (s), J (A/cm2), deficit (MV/cm), N (cm^-2), Q (cm^-2), sigma_eff = 1/Q (cm^2), dN/dlog10Q (cm^-2)']
    for k in range(0, len(d['t']), 3):
        lines.append(f"{d['t'][k]:9.4f} {d['J'][k]:.3e} {d['N'][k] / K:.3f} {d['N'][k]:.3e} {d['Qf'][k]:.3e} "
                     f"{1 / d['Qf'][k]:.2e} {dens[k]:.3e}")
    lo, hi = sorted(par[1:3])
    lines.append(f'Example model (log-uniform sigma): {10 ** par[0]:.2e} cm^-2 per decade, sigma from {10 ** lo:.1e} to '
                 f'{10 ** hi:.1e} cm^2; rms {rms:.3f} decades of J. Not a unique solution.')
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(ps.OUT, 'data', 'fig12_trapping_fit.txt'), 'w') as fh:
        fh.write(txt + '\n')
    with open(os.path.join(ps.OUT, 'fig12_trapping_fit_caption.md'), 'w') as fh:
        fh.write(f"""**Figure 12.** Current transient of a fresh Ni / ALD Al₂O₃ (55 nm) / n-GaN capacitor after a step from 15 V to
{d['V']:.0f} V ($F_{{axis}}$ = {d['F_axis']:.2f} MV/cm), 300 K, sampled on a logarithmic time scale for 100 s. (a) Measured
current density (points), calculated trap-free current (dashed line, Stage 1 model, not fitted), and a trapping model that
reproduces the data (solid line): the calculated current at the interface field lowered by trapped charge, with
first-order capture of the injected electrons into traps with a log-uniform distribution of capture cross sections.
Other trap distributions can reproduce the same data, so the model parameters are an example. (b) Trapped charge per
decade of injected electron fluence, obtained from the data and the calculated line without a kinetic model. For
first-order capture this is the density of traps per decade of capture cross section near $\\sigma_{{\\mathrm{{eff}}}} = 1/Q$.
The charge is the equivalent sheet density at the interface.
""")
    plot(d, spec, par, lnj)


if __name__ == '__main__':
    main()
