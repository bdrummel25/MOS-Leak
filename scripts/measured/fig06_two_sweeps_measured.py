"""Figure 6: two measured back-to-back I-V sweeps on one capacitor (D1_R2C2), compared with the Figure 5 method.

First sweep: 0 to 35 V. Second sweep: 0 to 50 V, which reached the 1 mA compliance and then hard breakdown. The two
second sweep started approximately 4 s after the end of the first sweep. The time stamps in the instrument files are
end times and are 28 s apart, so the second sweep took approximately 24 s for 845 points (approximately 28 ms per
point), and the mean ramp rate is approximately 1.8 V/s. Both sweeps use 50 mV
steps with no hold or delay time. The instrument current offset of each sweep (median current over 0-9 V) is
subtracted before any other step.

Plotted against F_axis, the oxide field calculated from V_G with no oxide charge (V_FB = 1.86 V, eps_ox = 8.02), as in
Figures 3 to 5. The dashed line is the second sweep that the Figure 5 method expects from the first sweep: all of the
field deficit at the end of the first sweep stays in the oxide, and no new charge forms below that field. This device
shows no Poole-Frenkel current above the noise floor, so the expected curve uses the calculated tunneling current only.

The script also prints:
  - the measured field shift between the sweeps at fixed current,
  - the instrument offset of each sweep and the mean current below 15 V after its removal,
  - the current at which the instrument changes its current range in each sweep.

Needs figures/data/fig03_model.csv and TWO_SWEEP_DIR, the folder with the two instrument files.
Usage:  TWO_SWEEP_DIR=/path/to/folder python3 scripts/measured/fig06_two_sweeps_measured.py
"""
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402
import fig04_trapped_charge as f4  # noqa: E402
import fig05_two_sweeps as f5  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

DEVICE = 'D1_R2C2'
FILES = {'first': '*12_01_28_PM_.txt', 'second': '*12_01_56_PM_.txt'}
COMPLIANCE_A = 1e-3
ARROW_I = (1e-9, 1e-7)           # A, currents at which the measured shift is drawn


def read(path):
    rows = [ln.split('\t') for ln in open(path, encoding='latin-1').read().splitlines()]
    d = np.array([[float(x) for x in r] for r in rows[1:] if len(r) == 2])
    V, I = d[:, 0], d[:, 1]
    drop = np.nonzero(np.diff(V) < -1.0)[0]               # the voltage collapses at hard breakdown
    k = drop[0] + 1 if drop.size else len(V)
    I, off = f3.remove_offset(V[:k], I[:k])
    return V[:k], I, bool(drop.size), off


def range_change(V):
    """First point at which the measured voltage leaves the 50 mV set-point grid. In these files this happens when
    the instrument changes to a higher current range."""
    j = np.nonzero(np.abs(V - np.round(V / 0.05) * 0.05) > 0.006)[0]
    return j[0] if j.size else None


def load(folder, m):
    out = {}
    for key, pat in FILES.items():
        path = glob.glob(os.path.join(folder, pat))[0]
        V, I, broke, off = read(path)
        keep = (I > 10 * f3.NOISE_A) & (V > f3.V_FB)
        out[key] = dict(V_all=V, I_all=I, broke=broke, V=V[keep], I=I[keep], F=f3.to_field(V[keep], m) / 1e8,
                        J=I[keep] / f3.AREA, k_range=range_change(V), file=os.path.basename(path),
                        offset=off)
    return out


def shift_at(s1, s2, I0):
    """Field shift F2 - F1 (MV/cm) between the sweeps at current I0, below compliance."""
    a = s1['F'][np.nonzero(s1['I'] >= I0)[0][0]]
    ok = s2['I'] < 0.99 * COMPLIANCE_A
    b = s2['F'][ok][np.nonzero(s2['I'][ok] >= I0)[0][0]]
    return a, b


def plot(central, s1, s2, pr):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.0))
    ink, blue, orange, gray = ps.COLORS['ink'], ps.COLORS['blue'], ps.COLORS['orange'], ps.COLORS['gray']
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)

    F_end = s1['F'][-1]
    ax.axvline(F_end, color=gray, lw=0.8, ls=(0, (1, 1.5)), zorder=1)
    ax.text(F_end + 0.06, 2e-8, 'End of\nfirst sweep', fontsize=6.5, color=gray, ha='left', va='bottom')
    ax.semilogy(*central, color=blue, lw=1.4, zorder=2, label='Fowler–Nordheim, calculated')
    ok = pr['J'] >= 1e-8
    ax.semilogy(pr['F'][ok], pr['J'][ok], color=gray, lw=1.2, ls=(0, (4, 2)), zorder=2,
                label='Second sweep, expected if all charge stays')
    ax.semilogy(s1['F'], s1['J'], color=ink, lw=1.0, zorder=4, label='First sweep, measured')
    ax.semilogy(s2['F'], s2['J'], color=orange, lw=1.2, zorder=3, label='Second sweep, measured')
    ax.plot(s2['F'][-1], s2['J'][-1], ls='none', marker='x', ms=6, mew=1.3, color=ink, zorder=6)

    for k, I0 in enumerate(ARROW_I):
        a, b = shift_at(s1, s2, I0)
        J0 = I0 / f3.AREA
        ax.annotate('', xy=(b, J0), xytext=(a, J0), zorder=5,
                    arrowprops=dict(arrowstyle='->', color=ink, lw=0.8, shrinkA=1, shrinkB=1))
        if k == 0:
            ax.text(a + 0.42 * (b - a), J0 / 1.5, 'Stored\noxide charge', fontsize=6.8, ha='center', va='top',
                    linespacing=1.0)

    ax.set_xlim(1.5, 7.0)
    ax.set_ylim(1e-8, 1e1)
    ax.set_xlabel(r'Field from gate voltage, $F_{\mathrm{axis}}$ (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.xaxis.set_minor_locator(MultipleLocator(0.25))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='upper left', fontsize=6.3, handlelength=2.4, borderaxespad=0.4, labelspacing=0.4,
              framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig06_two_sweeps_measured')
    plt.close(fig)


def low_bias_current(s, edges=(0, 3, 6, 9, 12, 15)):
    V, I = s['V_all'], s['I_all']
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = (V >= lo) & (V < hi)
        rows.append((lo, hi, I[k].mean() * 1e12, I[k].std() / np.sqrt(k.sum()) * 1e12))
    return rows


def report(s1, s2, pr):
    eps = f4.EPS0 * f3.EPS_OX / f4.Q
    lines = [f"{DEVICE}: first sweep ends at {s1['V'][-1]:.2f} V, F_axis {s1['F'][-1]:.3f} MV/cm, "
             f"J {s1['J'][-1]:.3e} A/cm2",
             f"Figure 5 method: expected shift {pr['dF']:.3f} MV/cm, {pr['N']:.3e} cm^-2",
             'Measured shift at fixed current:']
    for I0 in (1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 3e-5):
        a, b = shift_at(s1, s2, I0)
        lines.append(f'  I {I0:.0e} A (J {I0 / f3.AREA:.2e} A/cm2): F1 {a:.3f}, F2 {b:.3f}, shift {b - a:.3f} MV/cm, '
                     f'{(b - a) * 1e6 * eps:.2e} cm^-2')
    for name, s in (('first', s1), ('second', s2)):
        k = s['k_range']
        lines.append(f"{name} sweep: instrument offset {s['offset'] * 1e12:+.2f} pA (median over "
                     f"{f3.OFFSET_V[0]:.0f}-{f3.OFFSET_V[1]:.0f} V), subtracted")
        lines.append(f"{name} sweep: current-range change at {s['V_all'][k]:.2f} V, I {s['I_all'][k]:.2e} A, "
                     f"F_axis {f3.to_field(s['V_all'][k], f3_m) / 1e8:.3f} MV/cm")
        for lo, hi, mu, se in low_bias_current(s):
            lines.append(f'  {lo:4.1f}-{hi:4.1f} V: mean current after offset {mu:+.2f} +/- {se:.2f} pA')
    ok = s2['I_all'] >= 0.99 * COMPLIANCE_A
    lines.append(f"second sweep: compliance from {s2['V_all'][np.nonzero(ok)[0][0]]:.2f} V; "
                 f"last point before collapse {s2['V_all'][-1]:.2f} V ({s2['F'][-1]:.3f} MV/cm)")
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(ps.OUT, 'data', 'fig06_two_sweeps_measured.txt'), 'w') as fh:
        fh.write(txt + '\n')
    return txt


def write_caption(s1, s2, pr):
    a, b = shift_at(s1, s2, 1e-9)
    N = (b - a) * 1e6 * f4.EPS0 * f3.EPS_OX / f4.Q
    txt = f"""**Figure 6.** Two back-to-back I–V sweeps on one Ni / ALD Al₂O₃ (55 nm) / n-GaN (0001) capacitor ({DEVICE},
275 µm diameter, 300 K, accumulation). The first sweep (black) goes to {s1['V'][-1]:.0f} V. The second sweep (orange)
starts approximately 4 s after the end of the first sweep and goes to breakdown. It reaches the 1 mA current limit of the
instrument at 39.3 V (flat part at the top) and breaks down at 40.2 V (cross). $F_{{axis}}$ is the oxide field
calculated from the gate voltage with no charge in the oxide ($V_{{FB}}$ = 1.86 V, $\\varepsilon_{{ox}}$ = {f3.EPS_OX}). The
current offset of the instrument, measured as the median current over 0–9 V, is subtracted from each sweep.
Blue line: Fowler–Nordheim current calculated with the Stage 1 model ($\\Delta E_C$ = 2.1 eV, $m_{{ox}}$ = 0.35 $m_0$),
not fitted. Dashed line: second sweep expected if all of the field deficit at the end of the first sweep stays in the
oxide as fixed charge and no new charge forms below that field. The expected shift is {pr['dF']:.2f} MV/cm
({pr['N'] / 1e12:.1f}×10¹² cm⁻²). The measured shift at low current (arrows) is {b - a:.2f} MV/cm
({N / 1e12:.1f}×10¹² cm⁻² of negative charge at the interface). The second sweep keeps the shape of the first sweep up to
approximately 10⁻⁴ A/cm² and joins it near the end of the first sweep.
"""
    with open(os.path.join(ps.OUT, 'fig06_two_sweeps_measured_caption.md'), 'w') as fh:
        fh.write(txt)


def main():
    global f3_m
    folder = os.environ.get('TWO_SWEEP_DIR')
    if not folder:
        sys.exit('Set TWO_SWEEP_DIR to the folder with the two sweep files.')
    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    f3_m = dict(V_G=a[:, 1], F_ox=a[:, 2] * 1e8, J=a[:, 3] * 1e4)
    ok = np.isfinite(f3_m['J']) & (f3_m['J'] > 0)
    central = (f3_m['F_ox'][ok] / 1e8, f3_m['J'][ok] / 1e4)
    s = load(folder, f3_m)
    s1, s2 = s['first'], s['second']
    pr = f5.predict(central, dict(F=s1['F'], J=s1['J']), None, F_stress=s1['F'][-1])
    report(s1, s2, pr)
    write_caption(s1, s2, pr)
    plot(central, s1, s2, pr)


if __name__ == '__main__':
    main()
