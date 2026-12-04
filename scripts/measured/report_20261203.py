"""Figures and numbers for the short report of 2026-12-03 (HV SMU on the triaxial probe, fresh devices, 300 K).

Figure R1: I-V sweeps against the oxide field from the gate voltage, with the calculated Fowler-Nordheim line.
    Runs 1, 3, 7a: first sweep on three fresh devices, 50 mV steps, no delay (2.25 V/s).
    Run 2: second sweep on the device of run 1, about 20 s later.
    Run 4: first sweep on a fresh device with 0.5 s delay per step (0.096 V/s).
Figure R2: (a) constant-current stress at 100 nA, gate voltage against time, with the calculated trap-free voltage;
    (b) constant-voltage stress at 25 V, current density against time, with the calculated trap-free current.

Field conversion as in Figure 3: V_FB = 1.86 V and eps_ox = 8.02 from the quasi-static C-V of the first data set.
The instrument offset of each sweep (median current over 0-9 V) is subtracted.

Needs figures/data/fig03_model.csv, REPORT_IV_DIR (sweep files) and REPORT_T_DIR (ccs_100nA.txt, cvs_25V.txt).
Usage:  REPORT_IV_DIR=... REPORT_T_DIR=... python3 scripts/measured/report_20261203.py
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

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, MultipleLocator  # noqa: E402

OUT = os.path.join(ps.OUT, 'report_20261203')
I_REF = (1e-10, 1e-9, 1e-8, 1e-7, 1e-6)
RUNS = {'1': 'First sweep, device A', '2': 'Second sweep, device A', '3': 'First sweep, device B',
        '4': 'First sweep, device C, slow', '7a': 'First sweep, device D', '7b': 'First sweep, device E',
        '0a': 'Probe lifted'}


def read(path):
    rows = [ln.split('\t') for ln in open(path, encoding='latin-1').read().splitlines()]
    head = rows[0]
    d = np.array([[float(x) for x in r] for r in rows[1:] if len(r) >= len(head) and r[0].strip()])
    return {k: d[:, head.index(k)] for k in head}


def model():
    a = np.loadtxt(f3.CACHE, delimiter=',', skiprows=1)
    ok = np.isfinite(a[:, 3]) & (a[:, 3] > 0)
    band = np.genfromtxt(os.path.join(ps.OUT, 'data', 'fig04_fn_band.csv'), delimiter=',', skip_header=1,
                         dtype=None, encoding='utf-8')
    edges = {}
    for e in ('low', 'high'):
        r = [x for x in band if x[0] == e and x[4] > 0]
        edges[e] = (np.array([x[3] for x in r]), np.array([x[4] for x in r]))
    return dict(m=dict(V_G=a[:, 1], F_ox=a[:, 2] * 1e8), Fc=a[ok, 2], Jc=a[ok, 3], VG=a[:, 1], FG=a[:, 2],
                band=edges)


def load_sweeps(folder, md):
    out = {}
    for f in glob.glob(os.path.join(folder, 'I_V Sweep_*.txt')):
        if f.endswith('-s.txt'):
            continue
        name = os.path.basename(f)[len('I_V Sweep_'):].split('_')[0]
        d = read(f)
        V, I = d['V1'], d['I1']
        t = d['Time'] if 'Time' in d else np.full(V.shape, np.nan)   # some exports have no Time column
        drop = np.nonzero(np.diff(V) < -1.0)[0]
        k = drop[0] + 1 if drop.size else len(V)
        broke = bool(drop.size)
        V, I, t = V[:k], I[:k], t[:k]
        I, off = f3.remove_offset(V, I)
        noise = float(np.std(I[V <= 9]))
        keep = (I > 10 * max(noise, 3e-12)) & (V > f3.V_FB)
        # Plotted part: from the last point at or below the noise floor onward, so the curve rises out of the floor.
        below = np.nonzero((I <= noise) & (V > f3.V_FB))[0]
        start = below[-1] if below.size else 0
        Fp = f3.to_field(V[start:], md['m']) / 1e8
        Jp = np.clip(I[start:], noise, None) / f3.AREA
        out[name] = dict(V=V, I=I, t=t, off=off, noise=noise, broke=broke, V_end=V[-1], I_end=I[-1], Fp=Fp, Jp=Jp,
                         rate=np.median(np.diff(V)) / np.median(np.diff(t)), F=f3.to_field(V[keep], md['m']) / 1e8,
                         J=I[keep] / f3.AREA, Ik=I[keep], Vk=V[keep])
    return out


def at_current(s, md, I0):
    j = np.nonzero(s['Ik'] >= I0)[0]
    if not j.size:
        return np.nan, np.nan, np.nan
    V = s['Vk'][j[0]]
    F = f3.to_field(V, md['m']) / 1e8
    Fi = np.interp(np.log(I0 / f3.AREA), np.log(md['Jc']), md['Fc'])
    return V, F, F - Fi


CC_MARKS = [(1e-3, 'below'), (1e-2, 'above'), (0.1, 'below'), (1.0, 'above'), (10.0, 'below'), (80.0, 'below')]  # time (s), label side
CC_LABEL_DX = {1.0: 0.06}  # MV/cm, label shift that keeps the 1 s label off the sweep curve
CV_MARKS = [(1e-3, 'left'), (1e-2, 'left'), (0.1, 'below'), (1.0, 'above'), (10.0, 'left'), (100.0, 'left')]     # time (s), label side
CC_EXTRAPOLATE = True     # draw the extrapolation before the first valid point (solid; the caption states it)
CC_EXTRAP_FROM = 1e-3      # s, start of the extrapolated constant-current line
CC_FIT_TO = 0.1            # s, end of the early window used for the extrapolation


def fig_r1(sw, md, tdir=None):
    ps.use()
    fig, ax = plt.subplots(figsize=(ps.WIDTH_1COL, 3.0))
    ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    blue = ps.COLORS['blue']
    Fg = np.linspace(2.0, 5.5, 400)
    lo = np.exp(np.interp(Fg, md['band']['low'][0], np.log(md['band']['low'][1]), left=np.nan, right=np.nan))
    hi = np.exp(np.interp(Fg, md['band']['high'][0], np.log(md['band']['high'][1]), left=np.nan, right=np.log(1e4)))
    ax.fill_between(Fg, lo, hi, color=blue, alpha=0.18, lw=0, zorder=1)
    ax.semilogy(md['Fc'], md['Jc'], color=blue, lw=1.5, zorder=2, label='Fowler–Nordheim Simulation')
    styles = [('1', ps.COLORS['ink'], '-', 1.2, 'Sweep, 2.25 V/s'),
              ('4', '#00b894', '-', 1.4, 'Sweep, 0.096 V/s')]
    floor = sw['1']['noise'] / f3.AREA                    # rms noise of the first sweep below 9 V
    for name, c, ls, lw, lab in styles:
        if name in sw:
            ax.semilogy(sw[name]['Fp'], np.clip(sw[name]['Jp'], floor, None), color=c, ls=ls, lw=lw, zorder=3,
                        label=lab)
    if tdir:
        def tlabel(x):
            return f'{x * 1e3:.0f} ms' if x < 1 else f'{x:.0f} s'

        # Constant-current stress: J is fixed, the field from the gate voltage rises as charge is trapped.
        cc = read(os.path.join(tdir, 'ccs_100nA.txt'))
        t, V = cc['Time'], cc['V1']
        I_set = float(np.median(cc['I1']))
        C = 75e-12                                       # F, from the charging ramp
        frac = C * np.gradient(V, t) / I_set
        use = (frac < 0.2) & (V > 15)
        tc = t[use]
        Fcc = f3.to_field(V[use], md['m']) / 1e8
        Jcc = I_set / f3.AREA
        orange = ps.COLORS['orange']
        ax.plot(Fcc, np.full(Fcc.shape, Jcc), ls='-', lw=1.4, color=orange, zorder=4,
                label=f'Constant current, {I_set * 1e9:.0f} nA')
        # Extrapolation to earlier times: the voltage above the trap-free value, V_G - V_0, follows a power law of time
        # in the first data (fit up to CC_FIT_TO), so it goes to V_0 as t goes to 0.
        F0 = float(np.interp(np.log(Jcc), np.log(md['Jc']), md['Fc']))
        V0 = float(np.interp(F0, md['FG'], md['VG']))
        early = tc <= CC_FIT_TO
        n_cc, lnA = np.polyfit(np.log(tc[early]), np.log(V[use][early] - V0), 1)
        te = np.logspace(np.log10(CC_EXTRAP_FROM), np.log10(tc[0]), 30)
        Fe = f3.to_field(V0 + np.exp(lnA) * te ** n_cc, md['m']) / 1e8
        if CC_EXTRAPOLATE:
            ax.plot(Fe, np.full(Fe.shape, Jcc), ls='-', lw=1.4, color=orange, zorder=4)
            tcc = np.concatenate([te[:-1], tc])
            Fall = np.concatenate([Fe[:-1], Fcc])
        else:
            tcc, Fall = tc, Fcc
        for tm, side in CC_MARKS:
            tm = max(tm, tcc[0])
            fm = float(np.interp(np.log(tm), np.log(tcc), Fall))
            ax.plot(fm, Jcc, ls='none', marker='o', ms=3.0, mfc='white', mec=orange, mew=0.9, zorder=5)
            up = side == 'above'
            ax.text(fm + CC_LABEL_DX.get(tm, 0.0), Jcc * (1.5 if up else 1 / 1.7), tlabel(tm), fontsize=5.5, color=orange, ha='center',
                    va='bottom' if up else 'top', zorder=6,
                    bbox=dict(facecolor='white', edgecolor='none', pad=0.3, alpha=0.85))
        print(f'CCS extrapolation: V0 {V0:.2f} V, V-V0 ~ t^{n_cc:.2f} (fit {tc[0]*1e3:.0f} ms to {CC_FIT_TO} s), '
              f'F at {CC_EXTRAP_FROM*1e3:.0f} ms {Fe[0]:.3f} MV/cm, V {V0 + np.exp(lnA) * CC_EXTRAP_FROM ** n_cc:.2f} V')
        # Constant-voltage stress: the field from the gate voltage is fixed, the current falls as charge is trapped.
        cv = read(os.path.join(tdir, 'cvs_25V.txt'))
        Vset = float(np.median(cv['V1']))
        okv = (cv['I1'] > 0) & (np.abs(cv['V1'] - Vset) < 0.01)
        tv = cv['Time'][okv]
        Jcv = cv['I1'][okv] / f3.AREA
        Fcv = f3.to_field(Vset, md['m']) / 1e8
        purple = '#7b3294'
        ax.plot(np.full(Jcv.shape, Fcv), Jcv, ls='-', lw=1.4, color=purple, zorder=4,
                label=f'Constant voltage, {Vset:.0f} V')
        for tm, side in CV_MARKS:
            tm = min(max(tm, tv[0]), tv[-1])
            jm = float(np.exp(np.interp(np.log(tm), np.log(tv), np.log(Jcv))))
            ax.plot(Fcv, jm, ls='none', marker='s', ms=3.0, mfc='white', mec=purple, mew=0.9, zorder=5)
            x, y, ha, va = {'left': (Fcv - 0.05, jm, 'right', 'center'),
                            'right': (Fcv + 0.05, jm, 'left', 'center'),
                            'above': (Fcv + 0.04, jm * 1.1, 'left', 'bottom'),
                            'below': (Fcv + 0.04, jm / 1.1, 'left', 'top')}[side]
            ax.text(x, y, tlabel(tm), fontsize=5.5, color=purple, ha=ha, va=va, zorder=6,
                    bbox=dict(facecolor='white', edgecolor='none', pad=0.3, alpha=0.85))
    ax.axhline(floor, color=ps.COLORS['gray'], lw=0.8, ls=(0, (1, 2)), alpha=0.7, zorder=1)
    ax.text(2.62, floor * 1.25, 'Noise floor', fontsize=6, color=ps.COLORS['gray'], ha='left', va='bottom')
    ax.set_xlim(2.0, 5.0)
    ax.set_ylim(1e-9, 1e-1)
    ax.set_xlabel(r'Field from gate voltage, $F_{\mathrm{axis}}$ (MV/cm)')
    ax.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    ax.xaxis.set_major_locator(MultipleLocator(0.5))
    ax.xaxis.set_minor_locator(MultipleLocator(0.1))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc='lower right', fontsize=6.0, handlelength=2.2, borderaxespad=0.4, labelspacing=0.3,
              framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    fig.tight_layout(pad=0.3)
    ps.save(fig, 'report_20261203/figR1_iv_sweeps')
    plt.close(fig)


def fig_r2(tdir, md):
    cc = read(os.path.join(tdir, 'ccs_100nA.txt'))
    cv = read(os.path.join(tdir, 'cvs_25V.txt'))
    I_set = float(np.median(cc['I1']))
    J = I_set / f3.AREA
    F0 = float(np.interp(np.log(J), np.log(md['Jc']), md['Fc']))
    V0 = float(np.interp(F0, md['FG'], md['VG']))
    F25 = f3.to_field(25.0, md['m']) / 1e8
    J25 = float(np.exp(np.interp(F25, md['Fc'], np.log(md['Jc']))))
    ramp = (cc['V1'] > 2) & (cc['V1'] < 0.7 * V0)
    dvdt = np.polyfit(cc['Time'][ramp], cc['V1'][ramp], 1)[0]

    ps.use()
    fig, (a, b) = plt.subplots(2, 1, figsize=(ps.WIDTH_1COL, 4.6))
    for ax in (a, b):
        ax.grid(True, which='major', color='#e6e6e6', lw=0.5, zorder=0)
        ax.set_axisbelow(True)
        ax.xaxis.set_major_locator(LogLocator(base=10, numticks=20))
        ax.xaxis.set_minor_formatter(NullFormatter())
    a.semilogx(cc['Time'], cc['V1'], ls='-', marker='o', ms=2.5, lw=0.8, color=ps.COLORS['ink'], zorder=3,
               label=f'Measured, {I_set * 1e9:.0f} nA')
    a.axhline(V0, color=ps.COLORS['blue'], ls=(0, (4, 2)), lw=1.0, zorder=2,
              label=f'Calculated trap-free voltage ({V0:.2f} V)')
    a.set_xlim(3e-4, 200)
    a.set_ylim(0, 32)
    a.set_xlabel('Time after the start of the current (s)')
    a.set_ylabel(r'Gate voltage, $V_G$ (V)')
    a.legend(loc='lower right', fontsize=6.0, framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    a.text(0.02, 0.95, '(a)', transform=a.transAxes, ha='left', va='top', fontsize=8)

    ok = cv['I1'] > 0
    b.loglog(cv['Time'][ok], cv['I1'][ok] / f3.AREA, ls='-', marker='o', ms=2.5, lw=0.8, color=ps.COLORS['ink'],
             zorder=3, label='Measured, 25 V')
    b.axhline(J25, color=ps.COLORS['blue'], ls=(0, (4, 2)), lw=1.0, zorder=2,
              label=f'Calculated trap-free current ({J25:.2g} A/cm²)')
    b.set_xlim(3e-4, 200)
    b.set_ylim(1e-6, 10)
    b.set_xlabel('Time after the voltage step (s)')
    b.set_ylabel(r'Current density, $J$ (A/cm$^2$)')
    b.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    b.yaxis.set_minor_formatter(NullFormatter())
    b.legend(loc='lower left', fontsize=6.0, framealpha=0.9, facecolor='white', frameon=True, edgecolor='none')
    b.text(0.98, 0.95, '(b)', transform=b.transAxes, ha='right', va='top', fontsize=8)
    fig.tight_layout(pad=0.3, h_pad=0.8)
    ps.save(fig, 'report_20261203/figR2_transients')
    plt.close(fig)

    def v_at(tt):
        return float(np.interp(np.log(tt), np.log(cc['Time']), cc['V1']))

    def j_at(tt):
        return float(np.exp(np.interp(np.log(tt), np.log(cv['Time'][ok]), np.log(cv['I1'][ok])))) / f3.AREA

    knee_t = cc['Time'][np.argmax(np.gradient(np.gradient(cc['V1'], np.log(cc['Time'])), np.log(cc['Time'])) < -50)]
    return dict(I_set=I_set, J=J, F0=F0, V0=V0, C=I_set / dvdt, F25=F25, J25=J25,
                V_cc={tt: v_at(tt) for tt in (0.02, 0.1, 1, 10, 79.6)},
                J_cv={tt: j_at(tt) for tt in (0.001, 0.01, 0.1, 1, 10, 100)})


def main():
    ivdir, tdir = os.environ.get('REPORT_IV_DIR'), os.environ.get('REPORT_T_DIR')
    if not (ivdir and tdir):
        sys.exit('Set REPORT_IV_DIR and REPORT_T_DIR.')
    os.makedirs(OUT, exist_ok=True)
    md = model()
    sw = load_sweeps(ivdir, md)
    fig_r1(sw, md, tdir)
    tr = fig_r2(tdir, md)
    lines = ['I-V sweeps (offset subtracted; F_axis with V_FB 1.86 V, eps_ox 8.02)',
             'run, description, ramp (V/s), offset (pA), noise (pA), end, then V / F_axis / deficit at 1e-10..1e-6 A']
    for name in ('0a', '1', '2', '3', '4', '7a', '7b'):
        if name not in sw:
            continue
        s = sw[name]
        end = (f"hard breakdown after {s['V_end']:.2f} V" if s['broke'] else
               f"stopped at {s['V_end']:.2f} V, {s['I_end']:.2e} A")
        vals = []
        for I0 in I_REF:
            V, F, dF = at_current(s, md, I0)
            vals.append(f'{I0:.0e} A: {V:.2f} V / {F:.2f} / {dF:+.2f}')
        lines.append(f"{name}: {RUNS.get(name, '')}; {s['rate']:.3f} V/s; offset {s['off'] * 1e12:+.1f}; noise "
                     f"{s['noise'] * 1e12:.1f}; {end}")
        if name != '0a':
            lines.append('    ' + '; '.join(vals))
    lines.append(f"Constant current {tr['I_set'] * 1e9:.0f} nA ({tr['J']:.2e} A/cm2): trap-free F_int {tr['F0']:.3f} MV/cm, "
                 f"V_0 {tr['V0']:.2f} V; ramp capacitance {tr['C'] * 1e12:.0f} pF; V_G at "
                 + ', '.join(f'{k:g} s: {v:.2f} V' for k, v in tr['V_cc'].items()))
    lines.append(f"Constant voltage 25 V (F_axis {tr['F25']:.2f} MV/cm): trap-free J {tr['J25']:.3g} A/cm2; J at "
                 + ', '.join(f'{k:g} s: {v:.2e}' for k, v in tr['J_cv'].items()))
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(OUT, 'numbers.txt'), 'w') as fh:
        fh.write(txt + '\n')


if __name__ == '__main__':
    main()
