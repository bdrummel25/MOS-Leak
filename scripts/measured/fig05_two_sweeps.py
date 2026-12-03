"""Figure 5: expected result of two back-to-back I-V sweeps on one device, if trapped charge stays in the oxide.

Built from the measured sweep R3C1_D9 (Figure 4) and the calculated Fowler-Nordheim line (Stage 1 model, not fitted).

First sweep: the measured curve up to F_STRESS. At F_STRESS the field deficit F_axis - F_int gives the stored
equivalent charge at the interface, N_stored = eps0 eps_ox dF / q.
Second sweep (prediction):
  F_axis <= F_STRESS:  J = J_FN(F_axis - dF) + J_PF(F_axis - dF). The stored charge lowers the interface field by
                       dF at every point, and little new charge builds up below the earlier maximum. The
                       Poole-Frenkel path starts at the GaN (tunneling into near-interface traps), so its supply and
                       field also follow the interface field, and it shifts by the same dF. dF follows from
                       J_FN(F_int) + J_PF(F_int) = J_meas(F_STRESS). The Poole-Frenkel fit cannot stay unchanged
                       on the F_axis scale: extended to 5 MV/cm it would exceed the measured current.
  F_axis >  F_STRESS:  J = measured first-sweep curve. Trapping resumes, so the device follows its original curve.
                       The two parts meet at F_STRESS by construction.
The second sweep ends at the measured breakdown field.

Assumptions: no escape of trapped charge between the sweeps; no new trapping below F_STRESS in the second sweep;
same breakdown field; Poole-Frenkel current from the region-I fit, shifted with the interface field.

Needs figures/data/fig03_model.csv, figures/data/fig04_fn_band.csv and MEAS_DIR.
Usage:  MEAS_DIR=/path/to/VNA8642C_AndrewData_12012026 python3 scripts/measured/fig05_two_sweeps.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402
import fig04_trapped_charge as f4  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from mosleak import Params  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

F_STRESS = 5.0                   # MV/cm, end of the first sweep
ARROW_J = 1e-6                   # A/cm^2, where the shift arrow is drawn


def j_pf(pf, F):
    """Poole-Frenkel current density (A/cm^2) from the region-I fit, F in MV/cm."""
    a, b = pf[0], pf[1]
    Fv = np.clip(np.asarray(F, float), 0.0, None) * 1e6
    return Fv * np.exp(a + b * np.sqrt(Fv))


def predict(central, d, pf, F_stress=F_STRESS):
    """Second sweep: the low-field curve (tunneling plus Poole-Frenkel) shifted by dF below F_stress, measured curve
    above. dF follows from J_FN(F_int) + J_PF(F_int) = J_meas(F_stress). pf=None leaves out the Poole-Frenkel term."""
    J_stress = np.exp(np.interp(F_stress, d['F'], np.log(d['J'])))
    Fc, Jc = central
    Fg = np.linspace(1.5, F_stress, 2000)
    j_fn = lambda F: np.exp(np.interp(F, Fc, np.log(Jc), left=-np.inf, right=np.nan))
    jp = (lambda F: j_pf(pf, F)) if pf is not None else (lambda F: 0.0 * F)
    total = j_fn(Fg) + jp(Fg)
    F_int = np.interp(np.log(J_stress), np.log(total[np.isfinite(total)]), Fg[np.isfinite(total)])
    dF = F_stress - F_int                                                # MV/cm
    N = f4.EPS0 * f3.EPS_OX * dF * 1e6 / f4.Q                            # cm^-2
    high = d['F'] > F_stress
    F2 = np.concatenate([Fg, d['F'][high]])
    J2 = np.concatenate([j_fn(Fg - dF) + jp(Fg - dF), d['J'][high]])
    return dict(F=F2, J=J2, dF=dF, N=N, J_stress=J_stress, F_int=F_int)


def plot(central, d, pr, pf):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.0))
    ink, blue, orange, gray = ps.COLORS['ink'], ps.COLORS['blue'], ps.COLORS['orange'], ps.COLORS['gray']
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)

    ax.axvline(F_STRESS, color=gray, lw=0.8, ls=(0, (1, 1.5)), zorder=1)
    ax.text(F_STRESS + 0.06, 2e-8, 'End of\nfirst sweep', fontsize=6.5, color=gray, ha='left', va='bottom')
    ax.semilogy(*central, color=blue, lw=1.4, zorder=2, label='Fowler–Nordheim, calculated')
    first = d['F'] <= F_STRESS
    ax.semilogy(d['F'][first], d['J'][first], color=ink, lw=1.0, zorder=4, label='First sweep (measured)')
    Fp = np.linspace(*f4.PF_RANGE, 50)
    ax.semilogy(Fp, j_pf(pf, Fp), color='#00b894', lw=2.0, zorder=5,
                label=rf'Poole–Frenkel fit, $\varepsilon_r$ = {pf[2]:.1f}')
    ok = pr['J'] >= 1e-8
    ax.semilogy(pr['F'][ok], pr['J'][ok], color=orange, lw=1.6, ls=(0, (5, 2)), zorder=3,
                label='Second sweep (expected)')
    ax.plot(pr['F'][-1], pr['J'][-1], ls='none', marker='x', ms=6, mew=1.3, color=ink, zorder=6)

    x0 = f4.f_int(central, ARROW_J)
    ax.annotate('', xy=(x0 + pr['dF'], ARROW_J), xytext=(x0, ARROW_J), zorder=5,
                arrowprops=dict(arrowstyle='->', color=ink, lw=0.8, shrinkA=1, shrinkB=1))
    ax.text(x0 + 0.5 * pr['dF'], ARROW_J * 1.4, 'Stored\noxide charge', fontsize=7, ha='center', va='bottom',
            linespacing=1.0)

    ax.set_xlim(1.5, 7.0)
    ax.set_ylim(1e-8, 1e0)
    ax.set_xlabel(r'Field from gate voltage, $F_{\mathrm{axis}}$ (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.xaxis.set_minor_locator(MultipleLocator(0.25))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='upper left', fontsize=6.5, handlelength=2.4, borderaxespad=0.4, labelspacing=0.4,
              framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig05_two_sweeps')
    plt.close(fig)


def write_outputs(d, pr):
    dV = pr['dF'] * 1e6 * Params().t_ox_nm * 1e-7                      # gate-voltage shift (V)
    with open(os.path.join(ps.OUT, 'data', 'fig05_two_sweeps.csv'), 'w') as fh:
        fh.write(f"# expected second sweep for {d['name']} after a first sweep to {F_STRESS} MV/cm; "
                 f"field shift {pr['dF']:.4f} MV/cm, stored charge {pr['N']:.4e} cm^-2\n")
        fh.write('F_axis_MVcm,J_Acm2\n')
        for F, J in zip(pr['F'], pr['J']):
            fh.write(f'{F:.5f},{J:.5e}\n')
    txt = f"""**Figure 5.** Expected result of two back-to-back I–V sweeps on one Ni / ALD Al₂O₃ (55 nm) / n-GaN (0001)
capacitor in accumulation at 300 K, if the trapped charge stays in the oxide. $F_{{axis}}$ is the oxide field calculated
from the gate voltage with no charge in the oxide. Solid black line: first sweep up to {F_STRESS:.0f} MV/cm, from the
measured sweep {d['name']}. Green line: Poole–Frenkel fit to the first sweep over 2.0–2.6 MV/cm. Blue line:
Fowler–Nordheim current calculated with the Stage 1 model ($\\Delta E_C$ = 2.1 eV, $m_{{ox}}$ = 0.35 $m_0$), not fitted.
Dashed line: expected second sweep. At the end of the first sweep, the field deficit is {pr['dF']:.2f} MV/cm, which
corresponds to {pr['N'] / 1e12:.1f}×10¹² cm⁻² of negative charge at the interface and to {dV:.1f} V of gate voltage. Below
{F_STRESS:.0f} MV/cm the stored charge lowers the interface field by the same amount at every point. Both the
Poole–Frenkel current, whose path starts with tunneling from the GaN into near-interface traps, and the tunneling
current therefore shift by {pr['dF']:.2f} MV/cm (arrow). Above the shifted Poole–Frenkel region, the second sweep has the
steep slope of tunneling, not the plateau of the first sweep. Above {F_STRESS:.0f} MV/cm trapping resumes, and the second
sweep follows the measured curve to breakdown (cross). Assumptions: no escape of trapped charge between the sweeps, no
new trapping below {F_STRESS:.0f} MV/cm in the second sweep, and the same breakdown field.
"""
    with open(os.path.join(ps.OUT, 'fig05_two_sweeps_caption.md'), 'w') as fh:
        fh.write(txt)
    print(f"{d['name']}: J at {F_STRESS} MV/cm {pr['J_stress']:.3e} A/cm2, field shift {pr['dF']:.3f} MV/cm "
          f"({dV:.2f} V), stored charge {pr['N']:.3e} cm^-2")


def main():
    if not os.environ.get('MEAS_DIR'):
        sys.exit('Set MEAS_DIR to the measurement folder.')
    central, band, d = f4.load()
    pf = f4.pf_fit(d)
    pr = predict(central, d, pf)
    write_outputs(d, pr)
    plot(central, d, pr, pf)


if __name__ == '__main__':
    main()
