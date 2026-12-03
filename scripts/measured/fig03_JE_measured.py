"""Figure 3: measured gate current density against oxide field, with the Stage 1 model.

Measured: staircase I-V sweeps (0 to 50 V) on Ni / ALD Al2O3 / n-GaN capacitors, 275 um diameter.
Each curve stops at the last point before hard breakdown. Points below 10x the noise level are not shown.
Model: quantized accumulation layer (Schroedinger-Poisson), Franz dispersion, in-plane momentum conserved.

Both the data and the model use the same conversion from gate voltage to oxide field:
  V_G - V_FB = (psi_S - psi_S,FB) - Q_S(psi_S) / C_ox,   F_ox = -Q_S / (eps0 eps_ox)
with eps_ox from a fit of the quasi-static C-V accumulation capacitance (Schroedinger-Poisson series correction),
V_FB = 1.86 V (measured value), and no fixed interface charge. The flat-band shift from the calculated value is
assigned to the metal-semiconductor work-function difference.

Usage:  MEAS_DIR=/path/to/VNA8642C_AndrewData_12012026 python3 scripts/measured/fig03_JE_measured.py [--replot]
"""
import glob
import os
import sys
from dataclasses import replace

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
import pubstyle as ps  # noqa: E402
from mosleak import Params, Device, sweep  # noqa: E402
from mosleak.params import EPS0  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

DIAMETER_UM = 275.0
AREA = np.pi * (DIAMETER_UM * 1e-4 / 2) ** 2          # cm^2
V_FB = 1.86                                            # V, measured
EPS_OX = 8.02                                          # fit to quasi-static C-V accumulation, t_ox = 55 nm
NOISE_A = 3e-12                                        # A, standard deviation of I below 5 V
OFFSET_V = (0.0, 9.0)                                  # V, window for the instrument current offset (F_axis < 1.3 MV/cm)
CACHE = os.path.join(ps.OUT, 'data', 'fig03_model.csv')


def params():
    p = Params(eps_ox=EPS_OX)
    dev = Device(p)
    from scipy.optimize import brentq
    fb = brentq(lambda s: dev.solve_sp(s)['Qs'], -0.01, 0.01, xtol=1e-7)
    return replace(p, Phi_M=p.Phi_M + V_FB - (p.Phi_MS + fb)), dev


def model(p, dev):
    if '--replot' in sys.argv and os.path.exists(CACHE):
        a = np.loadtxt(CACHE, delimiter=',', skiprows=1)
        return dict(psi_S=a[:, 0], V_G=a[:, 1], F_ox=a[:, 2] * 1e8, J=a[:, 3] * 1e4, Qs=a[:, 4] * 1e4)
    psi = np.arange(-0.05, 1.3001, 0.01)
    Qs, prev = [], None
    for s in psi:
        sol = dev.solve_sp(s, prev)
        Qs.append(sol['Qs'])
        prev = sol['psi']
    r = sweep(p, d_psi=0.01, J_stop=1e5, F_stop=1.2e9, dev=Device(p))
    Qs = np.array(Qs)
    fb = r['psi_S_FB']
    VG = V_FB + (psi - fb) - Qs / p.C_ox
    J = np.full(psi.shape, np.nan)
    J[:len(r['J'])] = r['J']
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    np.savetxt(CACHE, np.column_stack([psi, VG, -Qs / (EPS0 * p.eps_ox) / 1e8, J / 1e4, Qs / 1e4]), delimiter=',',
               header='psi_S_V,V_G_V,F_ox_MVcm,J_Acm2,Q_S_Ccm2', comments='', fmt='%.6e')
    return dict(psi_S=psi, V_G=VG, F_ox=-Qs / (EPS0 * p.eps_ox), J=J, Qs=Qs)


def remove_offset(V, I):
    """Subtract the instrument current offset: the median current for OFFSET_V[0] <= V <= OFFSET_V[1]. In this window
    the calculated tunneling current is below 1e-20 A, so the measured mean must be zero. Returns I - offset, offset."""
    s = (V >= OFFSET_V[0]) & (V <= OFFSET_V[1])
    off = float(np.median(I[s])) if s.any() else 0.0
    return I - off, off


def load_iv(meas_dir):
    out = []
    for f in sorted(glob.glob(os.path.join(meas_dir, 'I_V Sweep_*.txt'))):
        rows = [ln.split('\t') for ln in open(f, encoding='latin-1').read().splitlines()]
        d = np.array([[float(x) for x in r] for r in rows[1:] if len(r) == 2])
        V, I = d[:, 0], d[:, 1]
        drop = np.nonzero(np.diff(V) < -1.0)[0]           # the voltage collapses at hard breakdown
        k = drop[0] + 1 if drop.size else len(V)
        V, I = V[:k], I[:k]
        I, off = remove_offset(V, I)
        name = os.path.basename(f)[len('I_V Sweep_'):].split('_12_1')[0]
        out.append(dict(name=name, file=os.path.basename(f), V=V, I=I, V_bd=V[-1], I_bd=I[-1], offset=off))
    return out


def to_field(V, m):
    """Oxide field (V/m) at gate voltage V, from the model's V_G(psi_S) and Q_S(psi_S)."""
    return np.interp(V, m['V_G'], m['F_ox'], left=np.nan, right=np.nan)


def plot(m, data):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.15))
    for k, d in enumerate(data):
        keep = (d['I'] > 10 * NOISE_A) & (d['V'] > V_FB)
        F = to_field(d['V'][keep], m) / 1e8
        ax.semilogy(F, d['I'][keep] / AREA, color=ps.COLORS['ink'], lw=0.7, alpha=0.75,
                    label='Measured, six capacitors' if k == 0 else None, zorder=2)
        ax.plot(to_field(d['V_bd'], m) / 1e8, d['I_bd'] / AREA, ls='none', marker='x', ms=5, mew=1.0,
                color=ps.COLORS['orange'], label='Last point before hard breakdown' if k == 0 else None, zorder=4)
    ok = np.isfinite(m['J'])
    ax.semilogy(m['F_ox'][ok] / 1e8, m['J'][ok] / 1e4, color=ps.COLORS['blue'], lw=1.6,
                label='Model, quantized accumulation layer', zorder=3)
    ax.set_xlim(1.5, 8.5)
    ax.set_ylim(1e-8, 1e2)
    ax.set_xlabel(r'Oxide field, $F_{\mathrm{ox}}$ (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.xaxis.set_minor_locator(MultipleLocator(0.25))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='lower left', bbox_to_anchor=(0.0, 1.02, 1.0, 0.2), mode='expand', borderaxespad=0.0,
              labelspacing=0.45, handlelength=3.0)
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig03_JE_measured')
    plt.close(fig)


def write_caption(p):
    txt = f"""**Figure 3.** Measured gate current density $J$ against the oxide field $F_{{ox}}$ for six Ni / ALD Al₂O₃
({p.t_ox_nm:.0f} nm) / n-GaN (0001) capacitors (275 µm diameter, $N_D$ = 10¹⁶ cm⁻³, 300 K) in accumulation, with the
Stage 1 model. Measured: staircase voltage sweeps from 0 V upward in steps of 0.1 or 0.25 V. Each curve ends at the
last point before hard breakdown (crosses). Points below 3×10⁻¹¹ A are not shown. Model: Fowler–Nordheim
tunneling from the quantized accumulation layer (self-consistent Schrödinger–Poisson solution, Franz dispersion
in Al₂O₃, in-plane momentum conserved), $\\Delta E_C$ = {p.dEc} eV, $m_{{ox}}$ = {p.m_ox} $m_0$. Data and model use
the same conversion from gate voltage to oxide field, with $\\varepsilon_{{ox}}$ = {p.eps_ox} from a fit of the
quasi-static C–V accumulation capacitance, $V_{{FB}}$ = {V_FB} V, and no fixed interface charge.
"""
    with open(os.path.join(ps.OUT, 'fig03_JE_measured_caption.md'), 'w') as fh:
        fh.write(txt)


def main():
    meas = os.environ.get('MEAS_DIR')
    if not meas:
        sys.exit('Set MEAS_DIR to the measurement folder.')
    p, dev = params()
    m = model(p, dev)
    data = load_iv(meas)
    plot(m, data)
    write_caption(p)
    for d in data:
        keep = d['I'] > 10 * NOISE_A
        F_on = to_field(d['V'][keep][0], m) / 1e8 if keep.any() else np.nan
        print(f"{d['name']:10s} onset (I = {10 * NOISE_A:.0e} A) {d['V'][keep][0]:.2f} V, {F_on:.2f} MV/cm;  "
              f"breakdown {d['V_bd']:.2f} V, {to_field(d['V_bd'], m) / 1e8:.2f} MV/cm, "
              f"J {d['I_bd'] / AREA:.2e} A/cm2")


if __name__ == '__main__':
    main()
