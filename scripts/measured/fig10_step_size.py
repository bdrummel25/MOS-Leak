"""Figure 10: ramp rates from approximately 0.09 to 16 V/s on D5_R3C2, with each sweep shifted to a common onset.

Data: the bracketed series of Figure 8 (50 mV steps, delay 0, 0.1 and 0.5 s) and four later sweeps without delay with
100, 200 and 500 mV steps and one more 50 mV step, measured approximately 12 min after the Figure 8 series.
The step period without delay is taken as at most 32 ms for every step size (Figure 8). The time stamps of the later
sweeps include waits, so they do not test this assumption.

Alignment: each sweep is shifted along the field axis so that its field at I_ALIGN equals that of the first sweep of
Figure 8. I_ALIGN is 3e-10 A, higher than in Figure 9, because the 500 mV sweep has only a few points near 1e-10 A.
The fields are interpolated in log10 I.

Slope measure: SPAN, the field needed to go from I_ALIGN to I_TOP (2.5e-9 A, 0.9 decades). The mean slope is
0.9 / SPAN. The ratio to the calculated line uses the calculated span over the same current densities.

Prints the numbers to figures/data/fig10_step_size.txt.
Needs figures/data/fig03_model.csv, RATE_DIR (Figure 8 files) and STEP_DIR (later files).
Usage:  RATE_DIR=/path/to/test2 STEP_DIR=/path/to/faster python3 scripts/measured/fig10_step_size.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402
import fig07_ramp_rate as f7  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

I_ALIGN = 10 ** -9.5             # A
I_TOP = 10 ** -8.6               # A, reached by every sweep
PLOT = ('0.5delay_sweep5', '0.1delay_sweep3', '0delay_50mVstep', '0delay_100mVstep', '0delay_200mVstep',
        '0delay_500mVstep')
COLORS = ['#00b894', ps.COLORS['orange'], ps.COLORS['ink'], '#7b3294', '#c2185b', '#8c510a']


def f_at(s, I0):
    return float(np.interp(np.log10(I0), np.log10(s['Ik']), s['F'], left=np.nan, right=np.nan))


def calc_span(central):
    Fc, Jc = central
    lo, hi = (np.interp(np.log(I / f3.AREA), np.log(Jc), Fc) for I in (I_ALIGN, I_TOP))
    return hi - lo


def plot(central, data, ref):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.0))
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.semilogy(*central, color=ps.COLORS['blue'], lw=1.4, zorder=2, label='Fowler–Nordheim, calculated')
    by = {s['name'].split('R3C2_')[1]: s for s in data}
    rows = sorted((by[k] for k in PLOT), key=lambda s: s['rate'])
    for k, s in enumerate(rows):
        r = f'{s["rate"]:.2f}' if s['rate'] < 1 else f'{s["rate"]:.1f}'
        ax.semilogy(s['F'] - (f_at(s, I_ALIGN) - ref), s['J'], color=COLORS[k], lw=0.9 if COLORS[k] == ps.COLORS['ink'] else 1.3,
                    zorder=12 if COLORS[k] == ps.COLORS['ink'] else 3 + k,
                    label=rf'$\approx${r} V/s ({s["step"] * 1e3:.0f} mV, {f7.delay_of(s["name"]):g} s)')
    ax.set_xlim(2.3, 3.2)
    ax.set_ylim(1e-8, 1e-2)
    ax.set_xlabel(r'Field from gate voltage, shifted to the first onset (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(0.2))
    ax.xaxis.set_minor_locator(MultipleLocator(0.05))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='upper left', fontsize=6.0, handlelength=2.0, borderaxespad=0.4, labelspacing=0.3,
              framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig10_step_size')
    plt.close(fig)


def report(central, data, ref):
    cs = calc_span(central)
    lines = [f'Shift to F({I_ALIGN:.1e} A) of the first Figure 8 sweep = {ref:.3f} MV/cm. Span {I_ALIGN:.1e} to '
             f'{I_TOP:.1e} A; calculated span {cs:.3f} MV/cm.',
             'sweep, step (V), delay (s), rate (V/s, period at most 32 ms), F at I_ALIGN, shift, span, '
             'slope ratio, offset (pA), noise (pA), mean I 0-4.3 / 4.4-5.2 / 5.3-9 V (pA)']
    for s in data:
        F0, F1 = f_at(s, I_ALIGN), f_at(s, I_TOP)
        V, I = s['V'], s['I']
        means = [I[(V >= a) & (V <= b)].mean() * 1e12 for a, b in ((0, 4.35), (4.4, 5.2), (5.3, 9))]
        lines.append(f"{s['name']:26s} {s['step']:.2f} {f7.delay_of(s['name']):.1f} {s['rate']:6.2f} {F0:.3f} "
                     f"{F0 - ref:+.3f} {F1 - F0:.3f} {cs / (F1 - F0):.2f} {s['offset'] * 1e12:+.1f} "
                     f"{s['noise'] * 1e12:.1f} " + ' / '.join(f'{x:+.1f}' for x in means))
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(ps.OUT, 'data', 'fig10_step_size.txt'), 'w') as fh:
        fh.write(txt + '\n')


def write_caption(ref):
    txt = f"""**Figure 10.** Ramp-rate dependence of the current onset on D5_R3C2 (Ni / ALD Al₂O₃ 55 nm / n-GaN, 275 µm
diameter, 300 K), 0 to 20 V. The legend gives the approximate ramp rate, the step size and the delay per step. The
rates assume a step period of 32 ms plus the delay, which is the upper limit measured with 50 mV steps. The sweeps with
delay come from the series of Figure 8. The sweeps without delay were measured approximately 12 min later, in the order
100, 200, 500 and 50 mV. Each sweep is shifted along the field axis so that it passes through the first sweep of Figure 8
at 3×10⁻¹⁰ A ($5\\times10^{{-7}}$ A/cm²). This removes the charge left by earlier sweeps. All sweeps use a fixed 100 nA
current range and an integration time of one power-line cycle. The current offset of each sweep is subtracted. Blue
line: Fowler–Nordheim current calculated with the Stage 1 model ($\\Delta E_C$ = 2.1 eV, $m_{{ox}}$ = 0.35 $m_0$,
$V_{{FB}}$ = 1.86 V, $\\varepsilon_{{ox}}$ = {f3.EPS_OX}), not fitted and not shifted.
"""
    with open(os.path.join(ps.OUT, 'fig10_step_size_caption.md'), 'w') as fh:
        fh.write(txt)


def main():
    if not (os.environ.get('RATE_DIR') and os.environ.get('STEP_DIR')):
        sys.exit('Set RATE_DIR (Figure 8 files) and STEP_DIR (step-size files).')
    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    m = dict(V_G=a[:, 1], F_ox=a[:, 2] * 1e8)
    ok = np.isfinite(a[:, 3]) & (a[:, 3] > 0)
    central = (a[ok, 2], a[ok, 3])
    data = f7.load(os.environ['RATE_DIR'], m) + f7.load(os.environ['STEP_DIR'], m)
    ref = f_at(data[0], I_ALIGN)
    report(central, data, ref)
    write_caption(ref)
    plot(central, data, ref)


if __name__ == '__main__':
    main()
