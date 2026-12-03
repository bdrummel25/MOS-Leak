"""Figure 9: the bracketed ramp-rate series (Figure 8, D5_R3C2) with each sweep shifted to the onset of the first sweep.

Stored charge from earlier sweeps moves a whole sweep to higher F_axis. Each sweep is therefore shifted along the
field axis by Delta F_onset, the difference between its onset field and that of sweep 1. The onset field is the field
at I = 1e-10 A, from a straight-line fit of F against log10 I over 5e-11 to 3e-10 A, which reduces the effect of noise.
After the shift, all sweeps start at the same point, and differences above the onset come from the charge that is
trapped during the sweep itself.

Prints the onset shifts and the aligned field at fixed currents to figures/data/fig09_onset_aligned.txt.

Needs figures/data/fig03_model.csv and RATE_DIR (the D5_R3C2 files).
Usage:  RATE_DIR=/path/to/test2 python3 scripts/measured/fig09_onset_aligned.py
Optional: RATE_DIR_CHECK=/path/to/test1 prints the same numbers for the Figure 7 series (not plotted).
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

I_ONSET = 1e-10                  # A
LOG_I = np.arange(-9.8, -7.7, 0.2)


def onset(s):
    w = (s['Ik'] >= I_ONSET / 2) & (s['Ik'] <= I_ONSET * 3)
    b, c = np.polyfit(np.log10(s['Ik'][w]), s['F'][w], 1)
    return b * np.log10(I_ONSET) + c


def align(data):
    o0 = onset(data[0])
    for s in data:
        s['dF'] = onset(s) - o0
        s['Fa'] = s['F'] - s['dF']
    return data


def table(data, title):
    lines = [title, 'aligned F_axis (MV/cm) at log10 I = ' + ' '.join(f'{g:.1f}' for g in LOG_I)]
    for k, s in enumerate(data):
        Fi = [np.interp(g, np.log10(s['Ik']), s['Fa'], right=np.nan) for g in LOG_I]
        lines.append(f"{k + 1}. {s['name']:24s} shift {s['dF']:+.3f} | " + ' '.join(f'{v:.3f}' for v in Fi))
    return lines


def plot(central, data):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.0))
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.semilogy(*central, color=ps.COLORS['blue'], lw=1.4, zorder=2, label='Fowler–Nordheim, calculated')
    for k, (s, st) in enumerate(zip(data, f7.style(data))):
        ax.semilogy(s['Fa'], s['J'], zorder=3 + k, label=f'{k + 1}: ' + f7.label(s), **st)
    ax.set_xlim(2.3, 3.2)
    ax.set_ylim(1e-8, 1e-2)
    ax.set_xlabel(r'Field from gate voltage, shifted to the first onset (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(0.2))
    ax.xaxis.set_minor_locator(MultipleLocator(0.05))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='upper left', fontsize=6.3, handlelength=2.4, borderaxespad=0.4, labelspacing=0.35,
              framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig09_onset_aligned')
    plt.close(fig)


def write_caption(data):
    sh = ', '.join(f"{s['dF']:.2f}" for s in data[1:])
    txt = f"""**Figure 9.** The six sweeps of Figure 8 (D5_R3C2, 0 to 20 V, numbered in the order measured), each shifted
along the field axis so that its onset coincides with the onset of sweep 1. The onset is the field at which the current
is 10⁻¹⁰ A ($1.7\\times10^{{-7}}$ A/cm²). The shifts for sweeps 2–6 are {sh} MV/cm. They come from negative charge that
earlier sweeps left in the oxide. After the shift, differences between the curves come from charge that is trapped
during each sweep. Gray lines: no delay per step (≥1.5 V/s). Orange: 0.1 s delay (≥0.38 V/s). Green: 0.5 s delay
(≥0.094 V/s). Blue line: Fowler–Nordheim current calculated with the Stage 1 model ($\\Delta E_C$ = 2.1 eV,
$m_{{ox}}$ = 0.35 $m_0$, $V_{{FB}}$ = 1.86 V, $\\varepsilon_{{ox}}$ = {f3.EPS_OX}), not fitted and not shifted. The instrument
current offset of each sweep is subtracted.
"""
    with open(os.path.join(ps.OUT, 'fig09_onset_aligned_caption.md'), 'w') as fh:
        fh.write(txt)


def main():
    folder = os.environ.get('RATE_DIR')
    if not folder:
        sys.exit('Set RATE_DIR to the folder with the D5_R3C2 sweep files.')
    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    m = dict(V_G=a[:, 1], F_ox=a[:, 2] * 1e8)
    ok = np.isfinite(a[:, 3]) & (a[:, 3] > 0)
    central = (a[ok, 2], a[ok, 3])
    data = align(f7.load(folder, m))
    lines = table(data, 'Figure 9 (D5_R3C2), shifts and aligned fields')
    if os.environ.get('RATE_DIR_CHECK'):
        lines += [''] + table(align(f7.load(os.environ['RATE_DIR_CHECK'], m)), 'Figure 7 series, same method')
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(ps.OUT, 'data', 'fig09_onset_aligned.txt'), 'w') as fh:
        fh.write(txt + '\n')
    write_caption(data)
    plot(central, data)


if __name__ == '__main__':
    main()
