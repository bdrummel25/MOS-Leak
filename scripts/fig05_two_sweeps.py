"""Figure 5: expected result of two back-to-back I-V sweeps on one device, if trapped charge stays in the oxide.

Built from the measured sweep R3C1_D9 (Figure 4) and the calculated Fowler-Nordheim line (Stage 1 model, not fitted).

First sweep: the measured curve up to F_STRESS. At F_STRESS the field deficit F_axis - F_int gives the stored
equivalent charge at the interface, N_stored = eps0 eps_ox dF / q.
Second sweep (prediction):
  F_axis <= F_STRESS:  J = J_FN(F_axis - dF). The stored charge lowers the interface field by dF at every point, and
                       little new charge builds up below the earlier maximum.
  F_axis >  F_STRESS:  J = measured first-sweep curve. Trapping resumes, so the device follows its original curve.
                       The two parts meet at F_STRESS by construction.
The second sweep ends at the measured breakdown field.

Assumptions: no escape of trapped charge between the sweeps; no new trapping below F_STRESS in the second sweep;
same breakdown field; Poole-Frenkel and trap-assisted currents are not included.

Needs figures/data/fig03_model.csv, figures/data/fig04_fn_band.csv and MEAS_DIR.
Usage:  MEAS_DIR=/path/to/VNA8642C_AndrewData_12012026 python3 scripts/fig05_two_sweeps.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402
import fig04_trapped_charge as f4  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from mosleak import Params  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

F_STRESS = 5.0                   # MV/cm, end of the first sweep
ARROW_J = 1e-6                   # A/cm^2, where the shift arrow is drawn


def predict(central, d):
    J_stress = np.exp(np.interp(F_STRESS, d['F'], np.log(d['J'])))
    dF = F_STRESS - f4.f_int(central, J_stress)                          # MV/cm
    N = f4.EPS0 * f3.EPS_OX * dF * 1e6 / f4.Q                            # cm^-2
    Fc, Jc = central
    F_low = Fc + dF                                                      # calculated line, shifted
    low = (F_low <= F_STRESS)
    high = d['F'] > F_STRESS
    F2 = np.concatenate([F_low[low], [F_STRESS], d['F'][high]])
    J2 = np.concatenate([Jc[low], [J_stress], d['J'][high]])
    return dict(F=F2, J=J2, dF=dF, N=N, J_stress=J_stress)


def plot(central, d, pr):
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
capacitor in accumulation at 300 K, if the trapped charge stays in the oxide. Solid black line: first sweep up to
{F_STRESS:.0f} MV/cm, from the measured sweep {d['name']}. Blue line: Fowler–Nordheim current calculated with the Stage 1 model
($\\Delta E_C$ = 2.1 eV, $m_{{ox}}$ = 0.35 $m_0$), not fitted. Dashed line: expected second sweep. At the end of the first
sweep, the field deficit is {pr['dF']:.2f} MV/cm, which corresponds to {pr['N'] / 1e12:.1f}×10¹² cm⁻² of negative charge at the
interface. Below {F_STRESS:.0f} MV/cm this stored charge lowers the interface field by the same amount at every point, so the
second sweep follows the calculated line shifted by {pr['dF']:.2f} MV/cm (arrow), which is {dV:.1f} V of gate voltage.
The second sweep has the steep slope of tunneling in this range, not the plateau of the first sweep. Above
{F_STRESS:.0f} MV/cm trapping resumes, and the second sweep follows the measured curve of the first device to its
breakdown (cross). The F_axis is the oxide field calculated from the gate voltage with no charge in the oxide.
Assumptions: no escape of trapped charge between the sweeps, no new trapping below {F_STRESS:.0f} MV/cm in the second sweep,
and the same breakdown field. Poole–Frenkel and trap-assisted currents are not included, so the second sweep
is not predicted below approximately 10⁻⁸ A/cm².
"""
    with open(os.path.join(ps.OUT, 'fig05_two_sweeps_caption.md'), 'w') as fh:
        fh.write(txt)
    print(f"{d['name']}: J at {F_STRESS} MV/cm {pr['J_stress']:.3e} A/cm2, field shift {pr['dF']:.3f} MV/cm "
          f"({dV:.2f} V), stored charge {pr['N']:.3e} cm^-2")


def main():
    if not os.environ.get('MEAS_DIR'):
        sys.exit('Set MEAS_DIR to the measurement folder.')
    central, band, d = f4.load()
    pr = predict(central, d)
    write_outputs(d, pr)
    plot(central, d, pr)


if __name__ == '__main__':
    main()
