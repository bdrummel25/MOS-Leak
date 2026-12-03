"""Figure 7: ramp-rate series on one capacitor, 0 to 20 V, in the order measured.

Four sweeps: Delay 0 s (twice), 0.1 s and 0.5 s. All use 50 mV steps, a fixed 100 nA current range, the high-speed ADC
in PLC mode (1 power-line cycle) and a 100 nA compliance. The instrument offset of each sweep (median current over
0-9 V) is subtracted, as in the other figures. The step period without delay is at most 16 s / 401 steps = 40 ms
(start times of the two Delay = 0 sweeps), so the ramp rates are lower limits.

Prints, for each sweep: offset, noise below 9 V, F_axis at fixed currents and its shift from the first sweep, the
local slope near the onset, and the injected charge (integral of I dt with the upper-limit step period).

Needs figures/data/fig03_model.csv and RATE_DIR, the folder with the instrument files.
Usage:  RATE_DIR=/path/to/folder python3 scripts/fig07_ramp_rate.py
"""
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

T_MEAS = 16.0 / 401              # s, upper limit of the step period with Delay = 0
STEP = 0.05                      # V
I_REF = (1e-10, 1e-9, 3e-9, 1e-8)   # A


def delay_of(name):
    return 0.5 if name.startswith('0.5_') else 0.1 if name.startswith('0.1_') else 0.0


def load(folder, m):
    files = [f for f in glob.glob(os.path.join(folder, 'I_V Sweep_*.txt')) if not f.endswith('-s.txt')]
    files.sort(key=lambda f: f.split('2026 ')[1])                       # time of day
    out = []
    for f in files:
        d = np.loadtxt(f, skiprows=1)
        V, I = d[:, 0], d[:, 1]
        I, off = f3.remove_offset(V, I)
        name = os.path.basename(f)[len('I_V Sweep_'):].split('_12_3')[0]
        per = delay_of(name) + T_MEAS
        keep = (I > 10 * f3.NOISE_A) & (V > f3.V_FB)
        out.append(dict(name=name, V=V, I=I, offset=off, noise=I[V <= 9].std(), period=per, rate=STEP / per,
                        F=f3.to_field(V[keep], m) / 1e8, J=I[keep] / f3.AREA, Ik=I[keep],
                        Q=np.clip(I, 0, None).sum() * per / f3.AREA))
    return out


def f_at(s, I0):
    j = np.nonzero(s['Ik'] >= I0)[0]
    return s['F'][j[0]] if j.size else np.nan


def label(s, k, n_same):
    r = f'{s["rate"]:.2f}' if s['rate'] < 1 else f'{s["rate"]:.1f}'
    return rf'$\geq${r} V/s' + (', repeat' if n_same > 0 else '')


def plot(central, data):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.0))
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.semilogy(*central, color=ps.COLORS['blue'], lw=1.4, zorder=2, label='Fowler–Nordheim, calculated')
    colors = [ps.COLORS['ink'], ps.COLORS['gray'], ps.COLORS['orange'], '#00b894']
    styles = ['-', (0, (4, 1.5)), '-', '-']
    seen = {}
    for k, s in enumerate(data):
        n = seen.get(s['period'], 0)
        seen[s['period']] = n + 1
        ax.semilogy(s['F'], s['J'], color=colors[k], ls=styles[k], lw=1.1, zorder=3 + k,
                    label=f'{k + 1}: ' + label(s, k, n))
    ax.set_xlim(2.2, 3.4)
    ax.set_ylim(1e-8, 1e-2)
    ax.set_xlabel(r'Field from gate voltage, $F_{\mathrm{axis}}$ (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(0.2))
    ax.xaxis.set_minor_locator(MultipleLocator(0.05))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='upper left', fontsize=6.3, handlelength=2.4, borderaxespad=0.4, labelspacing=0.4,
              framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig07_ramp_rate')
    plt.close(fig)


def local_slope(s, x, h=0.08):
    w = (s['F'] > x - h) & (s['F'] < x + h)
    return np.polyfit(s['F'][w], np.log10(s['J'][w]), 1)[0] if w.sum() > 4 else np.nan


def report(data, central):
    ref = [f_at(data[0], I0) for I0 in I_REF]
    Fc, Jc = central
    lines = [f'Ramp-rate series (order measured). Step period with Delay = 0 at most {T_MEAS * 1e3:.0f} ms.']
    for k, s in enumerate(data):
        Fs = [f_at(s, I0) for I0 in I_REF]
        lines.append(f"{k + 1}. {s['name']}: rate >= {s['rate']:.3f} V/s, offset {s['offset'] * 1e12:+.2f} pA, "
                     f"noise {s['noise'] * 1e12:.2f} pA, I(20 V) {s['I'][-1]:.2e} A, "
                     f"injected {s['Q']:.2e} C/cm2 ({s['Q'] / 1.602176634e-19:.2e} cm^-2)")
        lines.append('   F_axis at I = ' + ', '.join(f'{I0:.0e} A: {F:.3f}' for I0, F in zip(I_REF, Fs)))
        lines.append('   shift from sweep 1 (MV/cm): ' + ', '.join(f'{F - r:+.3f}' for F, r in zip(Fs, ref)))
        lines.append('   local slope (decades per MV/cm): ' +
                     ', '.join(f'{x:.1f}: {local_slope(s, x):.2f}' for x in (2.6, 2.7, 2.8, 2.9, 3.0, 3.1)))
    lines.append('   calculated line: ' + ', '.join(
        f'{a:.1f}-{a + 0.2:.1f}: {np.log10(np.interp(a + 0.2, Fc, Jc) / np.interp(a, Fc, Jc)) / 0.2:.2f}'
        for a in (2.4, 2.6, 2.8, 3.0)))
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(ps.OUT, 'data', 'fig07_ramp_rate.txt'), 'w') as fh:
        fh.write(txt + '\n')


def write_caption(data):
    txt = f"""**Figure 7.** Gate current density of one Ni / ALD Al₂O₃ (55 nm) / n-GaN (0001) capacitor (275 µm diameter,
300 K, accumulation) for four sweeps from 0 to 20 V, numbered in the order measured. The sweeps use 50 mV steps and a
delay per step of 0 s (sweeps 1 and 2), 0.1 s (sweep 3) and 0.5 s (sweep 4). The ramp rates are lower limits, because
the step period without delay is known only to be at most {T_MEAS * 1e3:.0f} ms. All sweeps use a fixed 100 nA current
range and an integration time of one power-line cycle. The current offset of the instrument, measured as the median
current over 0–9 V, is subtracted from each sweep. $F_{{axis}}$ is the oxide field calculated from the gate voltage with
no charge in the oxide ($V_{{FB}}$ = 1.86 V, $\\varepsilon_{{ox}}$ = {f3.EPS_OX}). Blue line: Fowler–Nordheim current
calculated with the Stage 1 model ($\\Delta E_C$ = 2.1 eV, $m_{{ox}}$ = 0.35 $m_0$), not fitted.
"""
    with open(os.path.join(ps.OUT, 'fig07_ramp_rate_caption.md'), 'w') as fh:
        fh.write(txt)


def main():
    folder = os.environ.get('RATE_DIR')
    if not folder:
        sys.exit('Set RATE_DIR to the folder with the ramp-rate sweep files.')
    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    m = dict(V_G=a[:, 1], F_ox=a[:, 2] * 1e8)
    ok = np.isfinite(a[:, 3]) & (a[:, 3] > 0)
    central = (a[ok, 2], a[ok, 3])
    data = load(folder, m)
    report(data, central)
    write_caption(data)
    plot(central, data)


if __name__ == '__main__':
    main()
