"""Publication figures (J. Appl. Phys. format: 3.37 in single column, 8 pt text, vector PDF and 600 dpi PNG).

Figure 1: J against the field from the gate voltage. Calculated Fowler-Nordheim line with its parameter band, first
    I-V sweeps on fresh devices at several ramp rates, and constant-current runs with time marks (CC_RUNS).
Figure 2: field from the gate voltage against time for constant-current runs at several currents, with the calculated
    trap-free field and the ideal charging of the gate capacitance for each current.

Field conversion: V_FB = 1.86 V and eps_ox = 8.02 from quasi-static C-V, t_ox = 55 nm, no oxide charge.

Inputs (raw data stay outside the repository):
    PAPER_IV_DIR   I/V Sweep files (names as in SWEEPS)
    PAPER_CCS_DIR  ccs_1nA.txt, ccs_10nA.txt, ccs_100nA.txt, ccs_1uA.txt (missing files are skipped)
Usage:  PAPER_IV_DIR=... PAPER_CCS_DIR=... python3 scripts/paper/paper_figures.py
Writes figures/paper/fig1_JE.{pdf,png,svg}, figures/paper/fig2_ccs_onset.{pdf,png,svg} and
figures/paper/numbers.txt. The plotted data are written to figures/paper/data/*.csv.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))                 # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(HERE, '..', 'measured'))     # measured-data helpers
sys.path.insert(0, os.path.join(HERE, '..', '..'))           # repository root (mosleak)
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402
from report_20261203 import read, model, load_sweeps  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

INK, BLUE, ORANGE, GRAY = ps.COLORS['ink'], ps.COLORS['blue'], ps.COLORS['orange'], ps.COLORS['gray']
GREEN = '#00b894'
NOTE = 7.0                                                  # pt, annotation text

# Sweeps: file name key, ramp rate label, line style. All sweeps are drawn in INK.
SWEEPS = [('7', '22 V/s', '-'), ('1', '2.25 V/s', (0, (4, 1.5))), ('4', '0.096 V/s', (0, (1, 1.2)))]

# Constant-current runs on Figure 1: file, color, label sides (time in s: 'above' or 'below'; other marks alternate,
# starting above), label shifts (MV/cm), and the end of the fit window (s) for the extrapolation to CC_EXTRAP_FROM before the first
# valid point (None: no extrapolation). The fit is V_G - V_0 ~ t^n from the first valid point to the end of the window.
# Each line is marked at the times in CC_MARKS that it covers. A line that ends before 1000 s is also marked at its end,
# rounded to the nearest second.
CC_C = 75e-12                     # F, gate capacitance from the charging ramp, used to drop charging points
CC_MARKS = [1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0, 1000.0]
CC_RUNS = [
    ('ccs_1uA.txt', '#7f2704', {1e-3: 'above', 1e-2: 'above', 0.1: 'above', 1.0: 'above', 'end': 'below'},
     {1e-2: -0.05, 0.1: 0.05, 6.0: -0.12}, None),
    ('ccs_100nA.txt', '#d94801', {1e-3: 'below', 1e-2: 'above', 0.1: 'below', 1.0: 'above', 10.0: 'below',
                                  'end': 'below'}, {1.0: 0.07, 0.1: 0.05}, 0.1),
    ('ccs_10nA.txt', '#fd8d3c', {1e-3: 'above', 1e-2: 'below', 0.1: 'above', 1.0: 'below', 10.0: 'below',
                                 100.0: 'below', 1000.0: 'below'},
     {1e-3: -0.13, 1e-2: -0.14, 0.1: 0.09, 1.0: -0.03, 10.0: 0.03}, 1.6),
    ('ccs_1nA.txt', '#fdae6b', {1e-2: 'above', 0.1: 'below', 1.0: 'above', 10.0: 'below', 100.0: 'below',
                                1000.0: 'below'}, {1e-2: -0.08, 0.1: -0.10, 1.0: 0.07, 10.0: -0.07, 100.0: 0.03, 1000.0: 0.08}, 16.0),
]
CC_EXTRAP_FROM = 1e-2            # s; every line starts here, measured or extrapolated
# Flat-band voltage of a device minus the V_FB used for the field (1.86 V), from the C-V of that device. The field of
# such a device at gate voltage V_G equals the model field at V_G - shift.
VFB_SHIFT = {'ccs_1nA.txt': -1.85, 'ccs_1uA.txt': -0.45}   # V

# Figure 2.
C_GATE = 78e-12                   # F
RUNS = [(1e-9, 'ccs_1nA.txt', '1 nA'), (1e-8, 'ccs_10nA.txt', '10 nA'),
        (1e-7, 'ccs_100nA.txt', '100 nA'), (1e-6, 'ccs_1uA.txt', '1 µA')]
RUN_COLORS = ['#fdae6b', '#fd8d3c', '#d94801', '#7f2704']   # one hue, light to dark with current; same as Fig. 1

OUT = os.path.join(ps.OUT, 'paper')
EXPORT = {}                       # plotted data, written to figures/paper/data/<name>.csv


def keep(name, **cols):
    EXPORT[name] = cols


def write_export():
    d = os.path.join(OUT, 'data')
    os.makedirs(d, exist_ok=True)
    for name, cols in EXPORT.items():
        n = max(len(np.atleast_1d(v)) for v in cols.values())
        a = np.full((n, len(cols)), np.nan)
        for j, v in enumerate(cols.values()):
            v = np.atleast_1d(np.asarray(v, float))
            a[:len(v), j] = v
        safe = ''.join(ch if ch.isalnum() or ch in '_-.' else '_' for ch in name.replace('µ', 'u').replace('/', 'per'))
        np.savetxt(os.path.join(d, safe + '.csv'), a, delimiter=',', header=','.join(cols), comments='', fmt='%.6e')


def tlabel(t):
    return f'{t * 1e3:.0f} ms' if t < 1 else f'{t:.0f} s'


def trap_free(I, md):
    F0 = float(np.interp(np.log(I / f3.AREA), np.log(md['Jc']), md['Fc']))
    return F0, float(np.interp(F0, md['FG'], md['VG']))


def log_axis(axis, minor=True):
    axis.set_major_locator(LogLocator(base=10, numticks=20))
    if minor:
        axis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    axis.set_minor_formatter(NullFormatter())


def fig1(sw, md, ccs_dir, log):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.1))
    Fg = np.linspace(2.0, 5.5, 400)
    lo = np.exp(np.interp(Fg, md['band']['low'][0], np.log(md['band']['low'][1]), left=np.nan, right=np.nan))
    hi = np.exp(np.interp(Fg, md['band']['high'][0], np.log(md['band']['high'][1]), left=np.nan, right=np.log(1e4)))
    ax.fill_between(Fg, lo, hi, color=BLUE, alpha=0.18, lw=0, zorder=1)
    keep('fig1_fn_band', F_axis_MVcm=Fg, J_low_Acm2=lo, J_high_Acm2=hi)
    keep('fig1_fn_simulation', F_axis_MVcm=md['Fc'], J_Acm2=md['Jc'])
    ax.semilogy(md['Fc'], md['Jc'], color=BLUE, lw=1.5, zorder=2, label='Fowler–Nordheim simulation')
    first = '1' if '1' in sw else next(k for k, _, _ in SWEEPS if k in sw)
    floor = sw[first]['noise'] / f3.AREA
    for key, rate, sty in SWEEPS:
        if key in sw:
            Fp, Jp = sw[key]['Fp'], sw[key]['Jp']
            # Start at the last point at or below the noise floor. The 22 V/s sweep never falls to the floor, because
            # its subtracted offset (-18 pA) drifts to zero near 12 V; it starts where its current exceeds three
            # standard deviations of its noise plus the size of that offset.
            lim = floor * f3.AREA if key != '7' else 3 * sw[key]['noise'] + abs(sw[key]['off'])
            low = np.nonzero(Jp * f3.AREA <= lim)[0]
            i0 = low[-1] if low.size else 0
            ax.semilogy(Fp[i0:], np.clip(Jp[i0:], floor, None), color=INK, ls=sty, lw=1.2, zorder=3,
                        label=f'Sweep, {rate}')
            keep(f'fig1_sweep_{rate}', F_axis_MVcm=Fp[i0:], J_Acm2=Jp[i0:])
            log.append(f'Sweep {key}: {rate}, measured rate {sw[key]["rate"]:.3g} V/s')

    for fname, c, sides, dx, fit_to in CC_RUNS:
        path = os.path.join(ccs_dir, fname)
        if not (ccs_dir and os.path.exists(path)):
            continue
        cc = read(path)
        t, V = cc['Time'], cc['V1']
        I_set = float(np.median(cc['I1']))
        use = (CC_C * np.gradient(V, t) / I_set < 0.2) & (V > 15) & (t >= CC_EXTRAP_FROM)
        V = V - VFB_SHIFT.get(fname, 0.0)
        tc, Vc = t[use], V[use]
        Fcc = f3.to_field(Vc, md['m']) / 1e8
        Jcc = I_set / f3.AREA
        F0, V0 = trap_free(I_set, md)
        tall, Fall, note = tc, Fcc, 'no extrapolation'
        if fit_to and tc[0] > CC_EXTRAP_FROM:
            early = tc <= fit_to
            n, lnA = np.polyfit(np.log(tc[early]), np.log(Vc[early] - V0), 1)
            te = np.logspace(np.log10(CC_EXTRAP_FROM), np.log10(tc[0]), 30)
            Fe = f3.to_field(V0 + np.exp(lnA) * te ** n, md['m']) / 1e8
            tall, Fall = np.concatenate([te[:-1], tc]), np.concatenate([Fe[:-1], Fcc])
            note = (f'extrapolation V-V_0 ~ t^{n:.2f} fitted {tc[0] * 1e3:.0f} ms to {fit_to * 1e3:.0f} ms, '
                    f'F at {CC_EXTRAP_FROM * 1e3:.0f} ms {Fe[0]:.3f} MV/cm')
        lab = f'{I_set * 1e9:.0f} nA' if I_set < 1e-6 else f'{I_set * 1e6:.0f} µA'
        ax.plot(Fall, np.full(Fall.shape, Jcc), color=c, lw=1.4, zorder=4)
        ax.text(Fall[-1], Jcc * 1.6, lab, fontsize=NOTE, fontweight='bold', color=c, ha='right', va='bottom', zorder=6,
                bbox=dict(facecolor='white', edgecolor='none', pad=0.2, alpha=0.85))
        keep(f'fig1_constant_current_{lab}', t_s=tall, F_axis_MVcm=Fall, J_Acm2=np.full(Fall.shape, Jcc),
             extrapolated=(tall < tc[0]).astype(float))
        marks = [(tm, sides.get(tm)) for tm in CC_MARKS if tall[0] <= tm * 1.06 and tm <= tall[-1] * 1.001]
        if tall[-1] < CC_MARKS[-1] * 0.999:
            marks.append((float(np.round(tall[-1])), sides.get('end')))
        for k, (tm, side) in enumerate(marks):
            fm = float(np.interp(np.log(max(tm, tall[0])), np.log(tall), Fall))
            ax.plot(fm, Jcc, ls='none', marker='o', ms=3.2, mfc='white', mec=c, mew=0.9, zorder=5)
            up = (side or ('above' if k % 2 == 0 else 'below')) == 'above'
            ax.text(fm + dx.get(tm, 0.0), Jcc * (1.6 if up else 1 / 1.75), tlabel(tm), fontsize=NOTE,
                    color=c, ha='center', va='bottom' if up else 'top', zorder=6,
                    bbox=dict(facecolor='white', edgecolor='none', pad=0.2, alpha=0.85))
        log.append(f'Constant current {lab}: first valid point {tc[0] * 1e3:.1f} ms at {Fcc[0]:.3f} MV/cm, '
                   f'V_0 {V0:.2f} V ({F0:.3f} MV/cm), {note}, F at end {Fcc[-1]:.3f} MV/cm ({tc[-1]:.0f} s)')

    ax.axhline(floor, color=GRAY, lw=0.8, ls=(0, (1, 2)), alpha=0.8, zorder=1)
    ax.text(2.62, floor * 1.3, 'Noise floor', fontsize=NOTE, color=GRAY, ha='left', va='bottom')
    ax.set_xlim(2.0, 5.0)
    ax.set_ylim(1e-9, 1e-1)
    ax.set_xlabel(r'Field from gate voltage, $F_{\mathrm{axis}}$ (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(0.5))
    ax.xaxis.set_minor_locator(MultipleLocator(0.1))
    log_axis(ax.yaxis)
    handles, labels = ax.get_legend_handles_labels()
    handles.append(Line2D([], [], color='#d94801', lw=1.4, marker='o', ms=3.2, mfc='white', mec='#d94801', mew=0.9))
    labels.append('I–V–t (constant current)')
    ax.legend(handles, labels, loc='lower right', fontsize=NOTE, handlelength=2.0, borderaxespad=0.3, labelspacing=0.3, frameon=True,
              facecolor='white', edgecolor='none', framealpha=1.0)
    fig.tight_layout(pad=0.2)
    ps.save(fig, 'paper/fig1_JE')
    plt.close(fig)


def fig2(md, ccs_dir, log):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 2.9))
    t_range = (1e-4, 1e4)
    log.append('Current, trap-free field (MV/cm), trap-free V_G (V), onset time C V_0 / I (s), file')
    for (I, fname, lab), c in zip(RUNS, RUN_COLORS):
        F0, V0 = trap_free(I, md)
        dv = VFB_SHIFT.get(fname, 0.0)
        t_on = C_GATE * (V0 + dv) / I
        tc = np.logspace(np.log10(t_range[0]), np.log10(t_on), 200)
        Fch = np.clip(f3.to_field(I * tc / C_GATE - dv, md['m']) / 1e8, 0, None)
        ax.semilogx(tc, Fch, color=c, lw=1.0, ls=(0, (1, 1.2)), zorder=2)
        keep(f'fig2_charging_{lab}', t_s=tc, F_axis_MVcm=Fch, trap_free_F_MVcm=[F0], trap_free_V_V=[V0], t_on_s=[t_on])
        ax.plot(t_on, F0, ls='none', marker='o', ms=3.5, mfc='white', mec=c, mew=1.0, zorder=5)
        ax.hlines(F0, t_on, t_range[1], color=c, lw=1.0, ls=(0, (4, 2)), zorder=2)
        path = os.path.join(ccs_dir, fname)
        have = bool(ccs_dir) and os.path.exists(path)
        if have:
            d = read(path)
            ok = d['Time'] > 0
            tm, Fm = d['Time'][ok], np.clip(f3.to_field(d['V1'][ok] - dv, md['m']) / 1e8, 0, None)
            # No line across a sampling gap (time ratio > 8): the 1 µA run has no point during its charging ramp.
            gap = np.where(tm[1:] / tm[:-1] > 8)[0] + 1
            tm, Fm = np.insert(tm, gap, np.nan), np.insert(Fm, gap, np.nan)
            ax.semilogx(tm, Fm, color=c, lw=1.2, marker='o', ms=1.8, zorder=4)
            keep(f'fig2_measured_{lab}', t_s=d['Time'][ok], V_G_V=d['V1'][ok], F_axis_MVcm=Fm[np.isfinite(Fm)])
        log.append(f'{lab}, {F0:.3f}, {V0:.2f}, {t_on:.3g}, {fname if have else "none"}, V_FB shift {dv:+.2f} V')
    ax.set_xlim(*t_range)
    ax.set_ylim(0, 5.2)
    ax.set_xlabel('Time after the start of the current (s)')
    ax.set_ylabel(r'Field from gate voltage, $F_{\mathrm{axis}}$ (MV/cm)')
    log_axis(ax.xaxis, minor=False)
    ax.yaxis.set_major_locator(MultipleLocator(1))
    ax.yaxis.set_minor_locator(MultipleLocator(0.2))
    cur = [Line2D([], [], color=c, lw=2.0, label=lab) for (_, _, lab), c in zip(RUNS, RUN_COLORS)][::-1]
    sty = [Line2D([], [], color=INK, lw=1.2, marker='o', ms=1.8, label='Measured'),
           Line2D([], [], color=INK, lw=1.0, ls=(0, (4, 2)), label='Trap-free field'),
           Line2D([], [], color=INK, lw=1.0, ls=(0, (1, 1.2)), label=f'Charging, {C_GATE * 1e12:.0f} pF'),
           Line2D([], [], ls='none', marker='o', ms=3.5, mfc='white', mec=INK, mew=1.0, label='$t = CV_0/I$')]
    ax.legend(handles=cur + sty, ncol=2, loc='lower right', fontsize=NOTE, handlelength=1.5, handletextpad=0.5,
              borderaxespad=0.3, labelspacing=0.35, columnspacing=0.8)
    fig.tight_layout(pad=0.2)
    ps.save(fig, 'paper/fig2_ccs_onset')
    plt.close(fig)


def main():
    iv_dir = os.environ.get('PAPER_IV_DIR', '')
    ccs_dir = os.environ.get('PAPER_CCS_DIR', '')
    if not iv_dir:
        sys.exit('Set PAPER_IV_DIR (and PAPER_CCS_DIR).')
    md = model()
    sw = load_sweeps(iv_dir, md)
    log = []
    fig1(sw, md, ccs_dir, log)
    fig2(md, ccs_dir, log)
    write_export()
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'numbers.txt'), 'w') as fh:
        fh.write('\n'.join(log) + '\n')
    print('\n'.join(log))


if __name__ == '__main__':
    main()
