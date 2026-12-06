"""Measured publication figures, in the IEEE style of the quantized-FN figures (sic/ieee_style.py).

Single column, 3.5 in wide, serif text at 8 pt (7 pt for the time marks), vector PDF and 600 dpi PNG. The quantized
model is blue (sic/ieee_style.C_Q), as in sic/fn_compare.py. Orange is kept for the textbook FN model in that paper,
so the constant-current runs use a purple ramp, light to dark with the current.

Figure 1: J against the field from the gate voltage. Quantized model line with its parameter band, first I-V sweeps on
    fresh devices at several ramp rates, and constant-current runs with time marks (CC_RUNS).
Figure 2: field from the gate voltage against time for constant-current runs at several currents, with the calculated
    trap-free field, the ideal charging of the gate capacitance and the extrapolation to 10 ms for each current.

Field conversion: V_FB = 1.86 V and eps_ox = 8.02 from quasi-static C-V, t_ox = 55 nm, no oxide charge. Devices with
another flat-band voltage use V_G - shift (VFB_SHIFT for the constant-current runs, SWEEP_VFB_SHIFT for the sweeps).

Inputs (raw data stay outside the repository):
    PAPER_IV_DIR   I/V Sweep files (names as in SWEEPS)
    PAPER_CCS_DIR  ccs_1nA.txt, ccs_10nA.txt, ccs_100nA.txt, ccs_1uA.txt (missing files are skipped)
If PAPER_IV_DIR is not set, the figures are made from the exported data in figures/paper/data/*.csv.
Usage:  PAPER_IV_DIR=... PAPER_CCS_DIR=... python3 scripts/paper/paper_figures.py
        python3 scripts/paper/paper_figures.py            (from figures/paper/data)
Writes figures/paper/fig1_JE.{pdf,png,svg}, figures/paper/fig2_ccs_onset.{pdf,png,svg} and
figures/paper/numbers.txt. The plotted data are written to figures/paper/data/*.csv.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))                 # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(HERE, '..', 'measured'))     # measured-data helpers
sys.path.insert(0, os.path.join(HERE, '..', '..'))           # repository root (mosleak)
sys.path.insert(0, os.path.join(HERE, '..', '..', 'sic'))    # ieee_style
import pubstyle as ps  # noqa: E402
import fig03_JE_measured as f3  # noqa: E402
from report_20261203 import read, model, load_sweeps  # noqa: E402
import ieee_style as st  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

WIDTH = 3.5                       # in, IEEE single column
INK, BLUE, GRAY = st.INK, st.C_Q, '#6e6e6e'
NOTE = st.FS_TABLE                # pt, time marks and run labels
LEG = dict(frameon=True, framealpha=1.0, edgecolor='#999999', fancybox=False, borderpad=0.3, labelspacing=0.25,
           handletextpad=0.5, borderaxespad=0.4)
EXTRAP = (0, (3, 1, 1, 1))        # line style of the extrapolation to 10 ms

# Sweeps: file name key, ramp rate label, line style. All sweeps are drawn in INK.
SWEEPS = [('7', '22 V/s', '-'), ('1', '2.25 V/s', (0, (4, 1.5))), ('4', '0.096 V/s', (0, (1, 1.2)))]
# Flat-band voltage of a swept device minus 1.86 V, from the C-V of that device (V).
SWEEP_VFB_SHIFT = {'22 V/s': -0.55}

# Constant-current runs: one hue (purple), light to dark with the current. Orange is the textbook model in this paper.
RUN_COLOR = {'ccs_1nA.txt': '#a294cc', 'ccs_10nA.txt': '#7a68b3', 'ccs_100nA.txt': '#553c96', 'ccs_1uA.txt': '#2f1868'}
# Constant-current runs on Figure 1: file, label sides (time in s or 'end': 'above'; default 'below'), label shifts
# (MV/cm), and the end of the fit window (s) for the extrapolation to CC_EXTRAP_FROM before the first valid point
# (None: no extrapolation). The fit is V_G - V_0 ~ t^n from the first valid point to the end of the window.
# Each line is marked at the times in CC_MARKS that it covers. A line that ends before 1000 s is also marked at its end,
# rounded to the nearest second.
CC_C = 75e-12                     # F, gate capacitance from the charging ramp, used to drop charging points
CC_MARKS = [1e-2, 1.0, 10.0, 100.0, 1000.0]
CC_RUNS = [
    ('ccs_1uA.txt', {}, {6.0: -0.07}, None),
    ('ccs_100nA.txt', {}, {}, 0.1),
    ('ccs_10nA.txt', {1e-2: 'above'}, {1e-2: -0.05, 1.0: -0.02, 10.0: 0.04}, 1.6),
    ('ccs_1nA.txt', {1.0: 'above'}, {1e-2: -0.08, 10.0: -0.04, 100.0: 0.05, 1000.0: 0.08}, 16.0),
]
CC_EXTRAP_FROM = 1e-2            # s; every line starts here, measured or extrapolated
# Flat-band voltage of a device minus the V_FB used for the field (1.86 V), from the C-V of that device. The field of
# such a device at gate voltage V_G equals the model field at V_G - shift.
VFB_SHIFT = {'ccs_1nA.txt': -1.85, 'ccs_1uA.txt': -0.65, 'ccs_100nA.txt': 0.25}   # V

# Figure 2.
C_GATE = 78e-12                   # F
RUNS = [(1e-9, 'ccs_1nA.txt', '1 nA'), (1e-8, 'ccs_10nA.txt', '10 nA'),
        (1e-7, 'ccs_100nA.txt', '100 nA'), (1e-6, 'ccs_1uA.txt', '1 µA')]
LABEL = {f: lab for _, f, lab in RUNS}

OUT = os.path.join(ps.OUT, 'paper')
DATA = os.path.join(OUT, 'data')
EXPORT = {}                       # plotted data, written to figures/paper/data/<name>.csv


def safe(name):
    return ''.join(ch if ch.isalnum() or ch in '_-.' else '_' for ch in name.replace('µ', 'u').replace('/', 'per'))


def keep(name, **cols):
    EXPORT[name] = cols


def write_export():
    os.makedirs(DATA, exist_ok=True)
    for name, cols in EXPORT.items():
        n = max(len(np.atleast_1d(v)) for v in cols.values())
        a = np.full((n, len(cols)), np.nan)
        for j, v in enumerate(cols.values()):
            v = np.atleast_1d(np.asarray(v, float))
            a[:len(v), j] = v
        np.savetxt(os.path.join(DATA, safe(name) + '.csv'), a, delimiter=',', header=','.join(cols), comments='',
                   fmt='%.6e')


def load_csv(name):
    with open(os.path.join(DATA, safe(name) + '.csv')) as fh:
        r = csv.reader(fh)
        head = next(r)
        a = np.array([[float(x) for x in row] for row in r])
    return {h: a[:, j] for j, h in enumerate(head)}


def tlabel(t):
    return f'{t * 1e3:.0f} ms' if t < 1 else f'{t:.0f} s'


def trap_free(I, md):
    F0 = float(np.interp(np.log(I / f3.AREA), np.log(md['Jc']), md['Fc']))
    return F0, float(np.interp(F0, md['FG'], md['VG']))


def field(V, md):
    return f3.to_field(V, md['m']) / 1e8


def voltage(F, md):
    """Inverse of field(): gate voltage at the field F (MV/cm)."""
    return np.interp(F * 1e8, md['m']['F_ox'], md['m']['V_G'])


def log_axis(axis, minor=True):
    axis.set_major_locator(LogLocator(base=10, numticks=20))
    if minor:
        axis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    axis.set_minor_formatter(NullFormatter())


# ---------------------------------------------------------------------------------------------------------------------
# Data. build_raw() reads the measurement files; build_csv() reads the exported data. Both return the same dict.

def build_raw(iv_dir, ccs_dir, md, log):
    sw = load_sweeps(iv_dir, md)
    D = dict(sweeps=[], cc=[], runs=[])
    Fg = np.linspace(2.0, 5.5, 400)
    lo = np.exp(np.interp(Fg, md['band']['low'][0], np.log(md['band']['low'][1]), left=np.nan, right=np.nan))
    hi = np.exp(np.interp(Fg, md['band']['high'][0], np.log(md['band']['high'][1]), left=np.nan, right=np.log(1e4)))
    D['band'] = (Fg, lo, hi)
    D['fn'] = (md['Fc'], md['Jc'])
    first = '1' if '1' in sw else next(k for k, _, _ in SWEEPS if k in sw)
    D['floor'] = sw[first]['noise'] / f3.AREA
    for key, rate, sty in SWEEPS:
        if key not in sw:
            continue
        s = sw[key]
        # Start at the last point at or below the noise floor. The 22 V/s sweep never falls to the floor, because its
        # subtracted offset (-18 pA) drifts to zero near 12 V; it starts where its current exceeds three standard
        # deviations of its noise plus the size of that offset.
        lim = D['floor'] * f3.AREA if key != '7' else 3 * s['noise'] + abs(s['off'])
        low = np.nonzero(s['Jp'] * f3.AREA <= lim)[0]
        i0 = low[-1] if low.size else 0
        D['sweeps'].append(dict(rate=rate, sty=sty, V=voltage(s['Fp'][i0:], md), J=s['Jp'][i0:]))
        log.append(f'Sweep {key}: {rate}, measured rate {s["rate"]:.3g} V/s')
    for fname, sides, dx, fit_to in CC_RUNS:
        path = os.path.join(ccs_dir, fname)
        if not (ccs_dir and os.path.exists(path)):
            continue
        cc = read(path)
        t, V = cc['Time'], cc['V1']
        I_set = float(np.median(cc['I1']))
        use = (CC_C * np.gradient(V, t) / I_set < 0.2) & (V > 15) & (t >= CC_EXTRAP_FROM)
        V = V - VFB_SHIFT.get(fname, 0.0)
        tc, Vc = t[use], V[use]
        Fcc = field(Vc, md)
        F0, V0 = trap_free(I_set, md)
        tall, Fall, note = tc, Fcc, 'no extrapolation'
        if fit_to and tc[0] > CC_EXTRAP_FROM:
            early = tc <= fit_to
            n, lnA = np.polyfit(np.log(tc[early]), np.log(Vc[early] - V0), 1)
            te = np.logspace(np.log10(CC_EXTRAP_FROM), np.log10(tc[0]), 30)
            Fe = field(V0 + np.exp(lnA) * te ** n, md)
            tall, Fall = np.concatenate([te[:-1], tc]), np.concatenate([Fe[:-1], Fcc])
            note = (f'extrapolation V-V_0 ~ t^{n:.2f} fitted {tc[0] * 1e3:.0f} ms to {fit_to * 1e3:.0f} ms, '
                    f'F at {CC_EXTRAP_FROM * 1e3:.0f} ms {Fe[0]:.3f} MV/cm')
        D['cc'].append(dict(file=fname, t=tall, F=Fall, J=I_set / f3.AREA, ext=tall < tc[0]))
        log.append(f'Constant current {LABEL[fname]}: first valid point {tc[0] * 1e3:.1f} ms at {Fcc[0]:.3f} MV/cm, '
                   f'V_0 {V0:.2f} V ({F0:.3f} MV/cm), {note}, F at end {Fcc[-1]:.3f} MV/cm ({tc[-1]:.0f} s)')
    log.append('Current, trap-free field (MV/cm), trap-free V_G (V), onset time C V_0 / I (s), file')
    for I, fname, lab in RUNS:
        F0, V0 = trap_free(I, md)
        dv = VFB_SHIFT.get(fname, 0.0)
        t_on = C_GATE * (V0 + dv) / I
        tc = np.logspace(-4, np.log10(t_on), 200)
        Fch = np.clip(field(I * tc / C_GATE - dv, md), 0, None)
        r = dict(file=fname, F0=F0, V0=V0, t_on=t_on, tc=tc, Fch=Fch, tm=None)
        path = os.path.join(ccs_dir, fname)
        have = bool(ccs_dir) and os.path.exists(path)
        if have:
            d = read(path)
            ok = d['Time'] > 0
            r.update(tm=d['Time'][ok], Vm=d['V1'][ok], Fm=np.clip(field(d['V1'][ok] - dv, md), 0, None))
        D['runs'].append(r)
        log.append(f'{lab}, {F0:.3f}, {V0:.2f}, {t_on:.3g}, {fname if have else "none"}, V_FB shift {dv:+.2f} V')
    return D


def build_csv(md):
    D = dict(sweeps=[], cc=[], runs=[])
    b = load_csv('fig1_fn_band')
    D['band'] = (b['F_axis_MVcm'], b['J_low_Acm2'], b['J_high_Acm2'])
    s = load_csv('fig1_fn_simulation')
    D['fn'] = (s['F_axis_MVcm'], s['J_Acm2'])
    for key, rate, sty in SWEEPS:
        s = load_csv(f'fig1_sweep_{rate}')
        # Older exports have no V_G column; their field has no flat-band shift.
        V = s['V_G_V'] if 'V_G_V' in s else voltage(s['F_axis_MVcm'], md)
        D['sweeps'].append(dict(rate=rate, sty=sty, V=V, J=s['J_Acm2']))
    # The 2.25 V/s sweep starts at its last point at or below the noise floor, clipped to the floor.
    D['floor'] = float(load_csv('fig1_noise_floor')['J_Acm2'][0]) if os.path.exists(
        os.path.join(DATA, 'fig1_noise_floor.csv')) else float(D['sweeps'][1]['J'][0])
    for fname, _, _, _ in CC_RUNS:
        c = load_csv(f'fig1_constant_current_{LABEL[fname]}')
        D['cc'].append(dict(file=fname, t=c['t_s'], F=c['F_axis_MVcm'], J=float(c['J_Acm2'][0]),
                            ext=c['extrapolated'] > 0.5))
    for I, fname, lab in RUNS:
        c = load_csv(f'fig2_charging_{lab}')
        m = load_csv(f'fig2_measured_{lab}')
        ok = np.isfinite(m['t_s']) & np.isfinite(m['V_G_V'])
        # The field is computed again from V_G: older exports dropped NaN rows from the field column only.
        Vm = m['V_G_V'][ok]
        D['runs'].append(dict(file=fname, F0=c['trap_free_F_MVcm'][0], V0=c['trap_free_V_V'][0], t_on=c['t_on_s'][0],
                              tc=c['t_s'], Fch=c['F_axis_MVcm'], tm=m['t_s'][ok], Vm=Vm,
                              Fm=np.clip(field(Vm - VFB_SHIFT.get(fname, 0.0), md), 0, None)))
    return D


# ---------------------------------------------------------------------------------------------------------------------
# Figures.

def fig1(D, md, log):
    st.use()
    fig, ax = plt.subplots(figsize=(WIDTH, 3.1))
    Fg, lo, hi = D['band']
    ax.fill_between(Fg, lo, hi, color=BLUE, alpha=0.15, lw=0, zorder=1)
    keep('fig1_fn_band', F_axis_MVcm=Fg, J_low_Acm2=lo, J_high_Acm2=hi)
    Fc, Jc = D['fn']
    ax.semilogy(Fc, Jc, color=BLUE, lw=1.2, zorder=2, label='Quantized model')
    keep('fig1_fn_simulation', F_axis_MVcm=Fc, J_Acm2=Jc)
    floor = D['floor']
    keep('fig1_noise_floor', J_Acm2=[floor])
    for s in D['sweeps']:
        dv = SWEEP_VFB_SHIFT.get(s['rate'], 0.0)
        F = field(s['V'] - dv, md)
        ax.semilogy(F, np.clip(s['J'], floor, None), color=INK, ls=s['sty'], lw=1.0, zorder=3,
                    label=f'Sweep, {s["rate"]}')
        keep(f'fig1_sweep_{s["rate"]}', F_axis_MVcm=F, J_Acm2=s['J'], V_G_V=s['V'])
        if dv:
            log.append(f'Sweep {s["rate"]}: V_FB shift {dv:+.2f} V, field from V_G - ({dv:+.2f} V)')

    for c in D['cc']:
        fname = c['file']
        _, sides, dx, _ = next(r for r in CC_RUNS if r[0] == fname)
        col, lab = RUN_COLOR[fname], LABEL[fname]
        tall, Fall, Jcc, ext = c['t'], c['F'], c['J'], c['ext']
        if ext.any():
            k = int(np.nonzero(ext)[0][-1]) + 1                # first measured point
            ax.plot(Fall[:k + 1], np.full(k + 1, Jcc), color=col, lw=1.2, ls=EXTRAP, zorder=4)
            ax.plot(Fall[k:], np.full(len(Fall) - k, Jcc), color=col, lw=1.2, zorder=4)
        else:
            ax.plot(Fall, np.full(Fall.shape, Jcc), color=col, lw=1.2, zorder=4)
        ax.text(Fall[-1], Jcc * 1.6, lab, fontsize=NOTE, color=col, ha='right', va='bottom', zorder=6,
                bbox=dict(facecolor='white', edgecolor='none', pad=0.2))
        keep(f'fig1_constant_current_{lab}', t_s=tall, F_axis_MVcm=Fall, J_Acm2=np.full(Fall.shape, Jcc),
             extrapolated=ext.astype(float))
        marks = [(tm, sides.get(tm)) for tm in CC_MARKS if tall[0] <= tm * 1.06 and tm <= tall[-1] * 1.001]
        if tall[-1] < CC_MARKS[-1] * 0.999:
            marks.append((float(np.round(tall[-1])), sides.get('end')))
        for tm, side in marks:
            fm = float(np.interp(np.log(max(tm, tall[0])), np.log(tall), Fall))
            ax.plot(fm, Jcc, ls='none', marker='o', ms=3.0, mfc='white', mec=col, mew=0.8, zorder=5)
            up = side == 'above'
            ax.text(fm + dx.get(tm, 0.0), Jcc * (1.6 if up else 1 / 1.75), tlabel(tm), fontsize=NOTE,
                    color=col, ha='center', va='bottom' if up else 'top', zorder=6,
                    bbox=dict(facecolor='white', edgecolor='none', pad=0.2, alpha=0.85))

    ax.axhline(floor, xmax=0.33, color=GRAY, lw=0.6, ls=(0, (1, 2)), zorder=1)
    ax.text(2.62, floor * 1.3, 'Noise floor', fontsize=NOTE, color=GRAY, ha='left', va='bottom')
    ax.set_xlim(2.0, 5.0)
    ax.set_ylim(1e-9, 1e-1)
    ax.set_xlabel(r'Field from the gate voltage, $F_\mathrm{axis}$ (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(0.5))
    ax.xaxis.set_minor_locator(MultipleLocator(0.1))
    log_axis(ax.yaxis)
    handles, labels = ax.get_legend_handles_labels()
    c = RUN_COLOR['ccs_100nA.txt']
    handles.append(Line2D([], [], color=c, lw=1.2, marker='o', ms=3.0, mfc='white', mec=c, mew=0.8))
    labels.append('Constant current')
    leg = ax.legend(handles, labels, loc='lower right', handlelength=2.0, **LEG)
    leg.get_frame().set_linewidth(0.4)
    fig.tight_layout(pad=0.2)
    ps.save(fig, 'paper/fig1_JE')
    plt.close(fig)


def fig2(D, md):
    st.use()
    fig, ax = plt.subplots(figsize=(WIDTH, 2.9))
    t_range = (1e-4, 1e4)
    ext = {c['file']: c for c in D['cc']}
    for r in D['runs']:
        fname = r['file']
        col, lab = RUN_COLOR[fname], LABEL[fname]
        ax.semilogx(r['tc'], r['Fch'], color=col, lw=0.8, ls=(0, (1, 1.2)), zorder=2)
        keep(f'fig2_charging_{lab}', t_s=r['tc'], F_axis_MVcm=r['Fch'], trap_free_F_MVcm=[r['F0']],
             trap_free_V_V=[r['V0']], t_on_s=[r['t_on']])
        ax.plot(r['t_on'], r['F0'], ls='none', marker='o', ms=3.2, mfc='white', mec=col, mew=0.8, zorder=5)
        ax.hlines(r['F0'], t_range[0], r['t_on'], color=col, lw=0.8, ls=(0, (4, 2)), zorder=2)
        c = ext.get(fname)
        if c is not None and c['ext'].any():                    # extrapolation to 10 ms, as on Fig. 1
            k = int(np.nonzero(c['ext'])[0][-1]) + 1
            ax.semilogx(c['t'][:k + 1], c['F'][:k + 1], color=col, lw=1.2, ls=EXTRAP, zorder=4)
            ax.plot(c['t'][0], c['F'][0], ls='none', marker='o', ms=2.2, color=col, mec='white', mew=0.4,
                    zorder=5)
        if r['tm'] is None:
            continue
        tm, Fm = r['tm'], r['Fm']
        keep(f'fig2_measured_{lab}', t_s=tm, V_G_V=r['Vm'], F_axis_MVcm=Fm)
        # No line across a sampling gap (time ratio > 8): the 1 µA run has no point during its charging ramp.
        gap = np.where(tm[1:] / tm[:-1] > 8)[0] + 1
        tg, Fgap = np.insert(tm, gap, np.nan), np.insert(Fm, gap, np.nan)
        ax.semilogx(tg, Fgap, color=col, lw=1.0, marker='o', ms=1.6, markevery=2, zorder=4)
        fin = np.isfinite(Fm)
        ax.text(tm[fin][-1] * 1.4, Fm[fin][-1], lab, fontsize=NOTE, color=col, ha='left', va='center', zorder=6)
    ax.set_xlim(*t_range)
    ax.set_ylim(0, 5.2)
    ax.set_xlabel('Time after the start of the current (s)')
    ax.set_ylabel(r'Field from the gate voltage, $F_\mathrm{axis}$ (MV/cm)')
    log_axis(ax.xaxis, minor=False)
    ax.yaxis.set_major_locator(MultipleLocator(1))
    ax.yaxis.set_minor_locator(MultipleLocator(0.2))
    sty = [Line2D([], [], color=INK, lw=1.0, marker='o', ms=1.6, label='Measured'),
           Line2D([], [], color=INK, lw=1.2, ls=EXTRAP, label='Extrapolated to 10 ms'),
           Line2D([], [], color=INK, lw=0.8, ls=(0, (4, 2)), label='Trap-free field'),
           Line2D([], [], color=INK, lw=0.8, ls=(0, (1, 1.2)), label=f'Charging, {C_GATE * 1e12:.0f} pF'),
           Line2D([], [], ls='none', marker='o', ms=3.2, mfc='white', mec=INK, mew=0.8, label='$t = CV_0/I$')]
    leg = ax.legend(handles=sty, loc='lower right', handlelength=2.0, **LEG)
    leg.get_frame().set_linewidth(0.4)
    fig.tight_layout(pad=0.2)
    ps.save(fig, 'paper/fig2_ccs_onset')
    plt.close(fig)


def main():
    iv_dir = os.environ.get('PAPER_IV_DIR', '')
    ccs_dir = os.environ.get('PAPER_CCS_DIR', '')
    md = model()
    log = []
    if iv_dir:
        D = build_raw(iv_dir, ccs_dir, md, log)
    else:
        print('PAPER_IV_DIR is not set: figures from figures/paper/data.')
        D = build_csv(md)
        # Keep the numbers of the last run from the raw data; only the sweep shift lines are rewritten.
        old = os.path.join(OUT, 'numbers.txt')
        if os.path.exists(old):
            with open(old) as fh:
                log = [ln.rstrip('\n') for ln in fh if 'V_FB shift' not in ln or not ln.startswith('Sweep')]
    fig1(D, md, log)
    fig2(D, md)
    write_export()
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'numbers.txt'), 'w') as fh:
        fh.write('\n'.join(log) + '\n')
    print('\n'.join(log))


if __name__ == '__main__':
    main()
