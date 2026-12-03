"""Figures 7 and 8: ramp-rate series on one fresh capacitor, 0 to 20 V, in the order measured.

Figure 7: four sweeps with Delay 0, 0, 0.1 and 0.5 s (fast to slow).
Figure 8 (D5_R3C2): six sweeps with Delay 0, 0, 0.1, 0, 0.5 and 0 s. Each slow sweep sits between two sweeps without
delay, so a slow sweep can be compared with the next fast sweep, which starts from nearly the same stored charge. All use 50 mV steps, a fixed 100 nA current range, the high-speed ADC
in PLC mode (1 power-line cycle) and a 100 nA compliance. The instrument offset of each sweep (median current over
0-9 V) is subtracted, as in the other figures. The step period without delay is at most 16 s / 401 steps = 40 ms
(the time stamps of the files are end times, and two consecutive sweeps without delay end 13 s apart), so the ramp
rates are lower limits.

Prints, for each sweep: offset, noise below 9 V, F_axis at fixed currents and its shift from the first sweep, the
local slope near the onset, and the injected charge (integral of I dt with the upper-limit step period).

Needs figures/data/fig03_model.csv and RATE_DIR, the folder with the instrument files.
Usage:  RATE_DIR=/path/to/test1 DEVICE=unlabeled python3 scripts/measured/fig07_ramp_rate.py
        RATE_DIR=/path/to/test2 FIG=fig08_ramp_rate_bracketed FIG_NUMBER=8 DEVICE=D5_R3C2 python3 scripts/measured/fig07_ramp_rate.py
"""
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

T_MEAS = 13.0 / 401              # s, upper limit of the step period with Delay = 0 (two consecutive sweeps
                                 # without delay on D5_R3C2 end 13 s apart)
I_REF = (1e-10, 1e-9, 3e-9, 1e-8)   # A


def delay_of(name):
    """Delay per step (s) from the device label, for example '0.1_delay' or 'D5_R3C2_0.5delay_sweep5'."""
    m = re.search(r'(?:^|_)(\d+(?:\.\d+)?)_?delay', name)
    return float(m.group(1)) if m else 0.0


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
        out.append(dict(name=name, V=V, I=I, offset=off, noise=I[V <= 9].std(), period=per, step=float(np.median(np.diff(V))), rate=float(np.median(np.diff(V))) / per,
                        F=f3.to_field(V[keep], m) / 1e8, J=I[keep] / f3.AREA, Ik=I[keep],
                        Q=np.clip(I, 0, None).sum() * per / f3.AREA))
    return out


def f_at(s, I0):
    j = np.nonzero(s['Ik'] >= I0)[0]
    return s['F'][j[0]] if j.size else np.nan


def label(s):
    r = f'{s["rate"]:.2f}' if s['rate'] < 1 else f'{s["rate"]:.1f}'
    return rf'$\geq${r} V/s'


def style(data):
    """Sweeps without delay in gray tones that lighten with the sweep number; 0.1 s delay orange; 0.5 s delay green."""
    grays = ['#191919', '#4d4d4d', '#808080', '#a6a6a6', '#c4c4c4']
    out, g = [], 0
    for s in data:
        d = delay_of(s['name'])
        if d == 0:
            out.append(dict(color=grays[min(g, len(grays) - 1)], lw=1.0))
            g += 1
        else:
            out.append(dict(color=ps.COLORS['orange'] if d < 0.3 else '#00b894', lw=1.5))
    return out


def plot(central, data, fig_name):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.0))
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.semilogy(*central, color=ps.COLORS['blue'], lw=1.4, zorder=2, label='Fowler–Nordheim, calculated')
    for k, (s, st) in enumerate(zip(data, style(data))):
        ax.semilogy(s['F'], s['J'], zorder=3 + k, label=f'{k + 1}: ' + label(s), **st)
    ax.set_xlim(2.2, 3.4)
    ax.set_ylim(1e-8, 1e-2)
    ax.set_xlabel(r'Field from gate voltage, $F_{\mathrm{axis}}$ (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(0.2))
    ax.xaxis.set_minor_locator(MultipleLocator(0.05))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='upper left', fontsize=6.3, handlelength=2.4, borderaxespad=0.4, labelspacing=0.35,
              framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    fig.tight_layout(pad=0.3)
    ps.save(fig, fig_name)
    plt.close(fig)


def local_slope(s, x, h=0.08):
    w = (s['F'] > x - h) & (s['F'] < x + h)
    return np.polyfit(s['F'][w], np.log10(s['J'][w]), 1)[0] if w.sum() > 4 else np.nan


def slope_ratio(s, central, I0, half=0.35):
    """Measured slope d log10 J / dF_axis over log10 J = log10 J0 +/- half, divided by the slope of the calculated line
    at the same current density."""
    Fc, Jc = central
    J0 = I0 / f3.AREA
    lj = np.log10(s['J'])
    w = (lj > np.log10(J0) - half) & (lj < np.log10(J0) + half)
    if w.sum() < 6:
        return np.nan, np.nan
    meas = np.polyfit(s['F'][w], lj[w], 1)[0]
    F = np.interp(np.log(J0), np.log(Jc), Fc)
    calc = (np.log10(np.interp(F + 0.05, Fc, Jc)) - np.log10(np.interp(F - 0.05, Fc, Jc))) / 0.1
    return meas, calc


def report(data, central, fig_name):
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
        parts = []
        for I0 in (3e-10, 1e-9, 3e-9):
            meas, calc = slope_ratio(s, central, I0)
            parts.append(f'{I0:.0e} A: {meas:.2f}/{calc:.2f} = {meas / calc:.2f}')
        lines.append('   slope measured/calculated at equal current: ' + ', '.join(parts))
    lines.append('calculated line: ' + ', '.join(
        f'{a:.1f}-{a + 0.2:.1f}: {np.log10(np.interp(a + 0.2, Fc, Jc) / np.interp(a, Fc, Jc)) / 0.2:.2f}'
        for a in (2.4, 2.6, 2.8, 3.0)))
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(ps.OUT, 'data', f'{fig_name}.txt'), 'w') as fh:
        fh.write(txt + '\n')


def write_caption(data, fig_name, number, device):
    groups = {}
    for k, s in enumerate(data):
        groups.setdefault(delay_of(s['name']), []).append(str(k + 1))
    def join(v):
        return v[0] if len(v) == 1 else ', '.join(v[:-1]) + ' and ' + v[-1]
    parts = [f"{d:g} s (sweep{'s' if len(v) > 1 else ''} {join(v)})" for d, v in sorted(groups.items())]
    txt = f"""**Figure {number}.** Gate current density of one fresh Ni / ALD Al₂O₃ (55 nm) / n-GaN (0001) capacitor ({device},
275 µm diameter, 300 K, accumulation) for {len(data)} sweeps from 0 to 20 V, numbered in the order measured. The sweeps
use 50 mV steps and a delay per step of {', '.join(parts[:-1])} and {parts[-1]}. The ramp rates are lower limits,
because the step period without delay is known only to be at most {T_MEAS * 1e3:.0f} ms. All sweeps use a fixed 100 nA
current range and an integration time of one power-line cycle. The current offset of the instrument, measured as the
median current over 0–9 V, is subtracted from each sweep. $F_{{axis}}$ is the oxide field calculated from the gate
voltage with no charge in the oxide ($V_{{FB}}$ = 1.86 V, $\\varepsilon_{{ox}}$ = {f3.EPS_OX}). Blue line:
Fowler–Nordheim current calculated with the Stage 1 model ($\\Delta E_C$ = 2.1 eV, $m_{{ox}}$ = 0.35 $m_0$), not fitted.
"""
    with open(os.path.join(ps.OUT, f'{fig_name}_caption.md'), 'w') as fh:
        fh.write(txt)


def main():
    """RATE_DIR: folder with the sweep files. FIG: output name (default fig07_ramp_rate). FIG_NUMBER and DEVICE go
    into the caption."""
    folder = os.environ.get('RATE_DIR')
    if not folder:
        sys.exit('Set RATE_DIR to the folder with the ramp-rate sweep files.')
    fig_name = os.environ.get('FIG', 'fig07_ramp_rate')
    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    m = dict(V_G=a[:, 1], F_ox=a[:, 2] * 1e8)
    ok = np.isfinite(a[:, 3]) & (a[:, 3] > 0)
    central = (a[ok, 2], a[ok, 3])
    data = load(folder, m)
    report(data, central, fig_name)
    write_caption(data, fig_name, os.environ.get('FIG_NUMBER', '7'), os.environ.get('DEVICE', 'unlabeled'))
    plot(central, data, fig_name)


if __name__ == '__main__':
    main()
