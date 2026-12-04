"""Figure 14: constant-current runs at several currents, field from the gate voltage against time.

For each current I the figure shows
  - the measured run (solid line with points), when its file is present;
  - the calculated trap-free field (dashed): the field at which the calculated Fowler-Nordheim line gives J = I / A;
  - the ideal charging of a capacitor C = C_GATE by the constant current (dotted), V = I t / C, up to the trap-free
    voltage V_0. It ends at the onset time t_on = C V_0 / I (open marker). After t_on the tunneling current carries I.

The field is computed from the gate voltage with the model mapping (V_FB = 1.86 V, eps_ox = 8.02, no oxide charge).
Files are read from CCS_DIR and named ccs_1nA.txt, ccs_10nA.txt, ccs_100nA.txt, ccs_1uA.txt (EasyEXPERT export with
the columns Time, V1, I1). A current with no file is shown with its calculated lines only.

Usage:  CCS_DIR=/path/to/folder python3 scripts/measured/fig14_ccs_onset.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402
from report_20261203 import read, model  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

C_GATE = 78e-12                                            # F
RUNS = [(1e-9, 'ccs_1nA.txt', '1 nA'), (1e-8, 'ccs_10nA.txt', '10 nA'),
        (1e-7, 'ccs_100nA.txt', '100 nA'), (1e-6, 'ccs_1uA.txt', '1 µA')]
COLORS = ['#9ecae1', '#4292c6', '#08519c', '#08306b']      # one hue, light to dark with current
T_RANGE = (1e-4, 1e4)                                      # s


def field(V, md):
    return np.clip(f3.to_field(np.asarray(V, float), md['m']) / 1e8, 0, None)


def trap_free(I, md):
    F0 = float(np.interp(np.log(I / f3.AREA), np.log(md['Jc']), md['Fc']))
    return F0, float(np.interp(F0, md['FG'], md['VG']))


def main():
    folder = os.environ.get('CCS_DIR', '')
    md = model()
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.0))
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    lines = ['Current, trap-free field (MV/cm), trap-free V_G (V), onset time C V_0 / I (s), measured file']
    for (I, fname, lab), c in zip(RUNS, COLORS):
        F0, V0 = trap_free(I, md)
        t_on = C_GATE * V0 / I
        tc = np.logspace(np.log10(T_RANGE[0]), np.log10(t_on), 200)
        ax.semilogx(tc, field(I * tc / C_GATE, md), color=c, lw=1.0, ls=(0, (1, 1.2)), zorder=2)
        ax.plot(t_on, F0, ls='none', marker='o', ms=3.5, mfc='white', mec=c, mew=1.0, zorder=5)
        ax.hlines(F0, t_on, T_RANGE[1], color=c, lw=1.0, ls=(0, (4, 2)), zorder=2)
        path = os.path.join(folder, fname)
        have = bool(folder) and os.path.exists(path)
        if have:
            d = read(path)
            ok = d['Time'] > 0
            ax.semilogx(d['Time'][ok], field(d['V1'][ok], md), color=c, lw=1.2, marker='o', ms=1.8, zorder=4)
        ax.text(T_RANGE[1] / 1.3, F0 + 0.03, lab, fontsize=6, color=ps.COLORS['ink'], ha='right', va='bottom')
        lines.append(f'{lab}, {F0:.3f}, {V0:.2f}, {t_on:.3g}, {fname if have else "none"}')
    ax.set_xlim(*T_RANGE)
    ax.set_ylim(0, 5.2)
    ax.set_xlabel('Time after the start of the current (s)')
    ax.set_ylabel(r'Field from gate voltage, $F_{\mathrm{axis}}$ (MV/cm)')
    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_locator(MultipleLocator(1))
    ax.yaxis.set_minor_locator(MultipleLocator(0.2))
    ink = ps.COLORS['ink']
    handles = [Line2D([], [], color=ink, lw=1.2, marker='o', ms=1.8, label='Measured'),
               Line2D([], [], color=ink, lw=1.0, ls=(0, (4, 2)), label='Calculated trap-free field'),
               Line2D([], [], color=ink, lw=1.0, ls=(0, (1, 1.2)), marker='o', ms=3.5, mfc='white', markevery=[1],
                      label=f'Charging of {C_GATE * 1e12:.0f} pF,\nmarker at onset time $CV_0/I$')]
    ax.legend(handles=handles, loc='lower right', fontsize=6.0, framealpha=0.9, facecolor='white', frameon=True,
              edgecolor='none', handlelength=2.6)
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig14_ccs_onset')
    plt.close(fig)
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(ps.OUT, 'data', 'fig14_ccs_onset.txt'), 'w') as fh:
        fh.write(txt + '\n')


if __name__ == '__main__':
    main()
