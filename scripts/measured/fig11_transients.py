"""Figure 11: current transients at fixed gate voltage, one device per run (I/V-t sampling, HP SMU and MCSMU).

Each run steps the gate from 0 V to a fixed voltage and samples the current every 1 ms for 2 s. Settings: fixed 10 uA
range and compliance, high-speed ADC in manual mode (factor 10), SMU filter off. The first sample comes approximately
5-6 ms after the start of the run.

For each sample the script converts J into an interface field F_int with the calculated Fowler-Nordheim line, and gives
the field deficit F_axis - F_int and the equivalent negative charge at the interface. It also integrates the current to
give the injected electron fluence. The current before the first sample is estimated from a power law I ~ t^-n with the
exponent fitted over 6-50 ms.

Prints the numbers to figures/data/fig11_transients.txt.
Needs figures/data/fig03_model.csv and SAMPLING_DIR (files named with the gate voltage, for example '..._21V_...').
Usage:  SAMPLING_DIR=/path/to/folder python3 scripts/measured/fig11_transients.py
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
from matplotlib.ticker import LogLocator, NullFormatter  # noqa: E402

Q = 1.602176634e-19
EPS = 8.8541878128e-14 * f3.EPS_OX / Q * 1e6        # cm^-2 per MV/cm
T_REPORT = (0.0005, 0.001, 0.002, 0.005, 0.006, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0)


def settings(path):
    """Unit and base voltage from the instrument settings file ('...-s.txt') next to the data file."""
    sfile = path[:-4] + '-s.txt'
    unit, base = '', 0.0
    if os.path.exists(sfile):
        for ln in open(sfile, encoding='latin-1'):
            f = ln.rstrip('\n').split('\t')
            if len(f) > 2 and f[1] == 'Channel.Unit':
                unit = f[2]
            if len(f) > 2 and f[1] == 'Measurement.Bias.Base':
                base = float(f[2])
    return unit, base


def read(path):
    """Time, current and set voltage. Samples taken before the output reaches the set voltage (within 10 mV) are
    dropped; the voltage column holds the set value when the force side is not measured."""
    rows = [ln.split('\t') for ln in open(path, encoding='latin-1').read().splitlines()]
    head = rows[0]
    d = np.array([[float(x) for x in r] for r in rows[1:] if len(r) >= len(head) and r[0].strip()])
    t, I, Vc = d[:, head.index('Time')], d[:, head.index('I1')], d[:, head.index('V1')]
    V = float(np.median(Vc))
    keep = (np.abs(Vc - V) < 0.01) & (t > 0)
    return t[keep], I[keep], V


def analyse(path, m, central):
    t, I, V = read(path)
    unit, base = settings(path)
    Fc, Jc = central
    F_axis = f3.to_field(V, m) / 1e8
    early = (t <= 0.05) & (I > 0)
    n = -np.polyfit(np.log10(t[early]), np.log10(I[early]), 1)[0]
    Q0 = I[0] * t[0] / (1 - n)                                         # charge before the first sample
    Qc = Q0 + np.concatenate([[0.0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(t))])
    rows = []
    for tc in T_REPORT:
        s = (t >= tc * 0.85) & (t <= tc * 1.15)
        if not s.any():
            continue
        J = I[s].mean() / f3.AREA
        F_int = np.interp(np.log(J), np.log(Jc), Fc) if J > 0 else np.nan
        rows.append((tc, I[s].mean(), J, F_int, F_axis - F_int, Qc[s].mean() / f3.AREA / Q))
    slopes = []
    for lo, hi in ((0.005, 0.05), (0.05, 0.5), (0.5, 2.0)):
        s = (t >= lo) & (t <= hi) & (I > 0)
        slopes.append(np.polyfit(np.log10(t[s]), np.log10(I[s]), 1)[0])
    return dict(name=os.path.basename(path), V=V, unit=unit, base=base, F_axis=F_axis, t=t, I=I, n=n, rows=rows, slopes=slopes,
                noise=late_noise(t, I))


def late_noise(t, I):
    """Scatter about a straight line over the last quarter of the run."""
    s = t > 0.75 * t[-1]
    return np.std(I[s] - np.polyval(np.polyfit(t[s], I[s], 1), t[s]))


def plot(runs):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 2.8))
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    colors = [ps.COLORS['blue'], ps.COLORS['orange'], ps.COLORS['ink'], '#00b894']
    for k, r in enumerate(runs):
        ok = r['I'] > 0
        ax.loglog(r['t'][ok], r['I'][ok] / f3.AREA, ls='none', marker='o', ms=1.2 if ok.sum() > 200 else 2.5, color=colors[k], zorder=3,
                  label=f"{r['base']:.0f} to {r['V']:.0f} V, {'MCSMU' if ':MC' in r['unit'] else 'HP SMU'}, {r['t'][-1]:.0f} s")
    ax.set_xlim(2e-4, 300)
    ax.set_ylim(1e-6, 1e-1)
    ax.set_xlabel('Time after the voltage step (s)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    leg = ax.legend(loc='upper right', fontsize=6.5, handlelength=1.0, borderaxespad=0.4,
              framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'fig11_transients')
    plt.close(fig)


def report(runs):
    lines = []
    for r in runs:
        lines.append(f"{r['name']}: V {r['V']:.1f} V, F_axis {r['F_axis']:.3f} MV/cm, first sample {r['t'][0] * 1e3:.2f} ms, "
                     f"noise {r['noise'] * 1e9:.1f} nA, power-law exponent 6-50 ms {r['n']:.2f}")
        lines.append('   log-log slope 5-50 ms, 50-500 ms, 0.5-2 s: ' + ', '.join(f'{s:.2f}' for s in r['slopes']))
        lines.append('   t (s), I (A), J (A/cm2), F_int (MV/cm), deficit (MV/cm), N_eq (cm^-2), injected (cm^-2)')
        for tc, I, J, Fi, dF, inj in r['rows']:
            lines.append(f'   {tc:6.3f} {I:.3e} {J:.2e} {Fi:.3f} {dF:.3f} {dF * EPS:.2e} {inj:.2e}')
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(ps.OUT, 'data', 'fig11_transients.txt'), 'w') as fh:
        fh.write(txt + '\n')


def write_caption(runs):
    txt = f"""**Figure 11.** Gate current density of Ni / ALD Al₂O₃ (55 nm) / n-GaN (0001) capacitors (275 µm diameter, 300 K) after
a voltage step, at fixed gate voltage. Each curve is from a different device. The legend gives the step and the source
unit. HP SMU runs: step from 0 V, 1 ms sampling,
fixed 10 µA range, 10 samples per point; the first sample comes 5–6 ms after the step. Between the two HP SMU runs, a
second run at 21 V on the same device gave a current at the noise floor. MCSMU run (approximately 50 min later): step from 15 V, 1 ms
sampling, fixed 100 µA range, one sample per point, instrument wait times set to zero; the first valid sample comes
1 ms after the step. Second MCSMU run: logarithmic sampling for 100 s, 19 samples averaged per point, first point
0.48 ms after the step. SMU filter off in all runs. Points with zero or negative current are not shown.
"""
    with open(os.path.join(ps.OUT, 'fig11_transients_caption.md'), 'w') as fh:
        fh.write(txt)


def analyse_ok(path):
    """Only transients that end above 15 V (noise and reference runs are excluded)."""
    return read(path)[2] > 15


def main():
    folder = os.environ.get('SAMPLING_DIR')
    if not folder:
        sys.exit('Set SAMPLING_DIR to the folder with the sampling files.')
    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    m = dict(V_G=a[:, 1], F_ox=a[:, 2] * 1e8)
    ok = np.isfinite(a[:, 3]) & (a[:, 3] > 0)
    central = (a[ok, 2], a[ok, 3])
    files = [f for d in folder.split(os.pathsep) for f in glob.glob(os.path.join(d, '*.txt'))]
    files = [f for f in files if not f.endswith('-s.txt') and analyse_ok(f)]
    files.sort(key=lambda f: [int(x) for x in re.findall(r'(\d+)_(\d+)_(\d+) PM', f)[0]])
    runs = [analyse(f, m, central) for f in files]
    report(runs)
    write_caption(runs)
    plot(runs)


if __name__ == '__main__':
    main()
