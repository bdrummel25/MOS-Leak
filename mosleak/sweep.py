"""Bias sweep in psi_S and J-E results (framework Section 9)."""
import numpy as np
from scipy.optimize import brentq

from .params import EPS0
from .sp import Device
from . import tunneling as tun


def _psi_fb(psi_S, Qs):
    """Root of Q_S(psi_S) = 0 by linear interpolation."""
    s = np.sign(Qs)
    k = np.nonzero(s[:-1] != s[1:])[0]
    if k.size == 0:
        raise RuntimeError('Q_S does not change sign on the psi_S grid; extend the grid toward depletion')
    k = k[0]
    return psi_S[k] - Qs[k] * (psi_S[k + 1] - psi_S[k]) / (Qs[k + 1] - Qs[k])


def sweep(p, psi_lo=-0.05, d_psi=0.01, F_stop=9e8, J_stop=1e7, quantum=True, dev=None, verbose=False):
    """Sweep psi_S from psi_lo until F_ox exceeds F_stop (V/m) or J exceeds J_stop (A/m^2).

    Returns a dict of arrays in SI units.
    """
    dev = Device(p) if dev is None else dev
    rows, psi_prev = [], None
    psi_S = psi_lo
    while True:
        sol = dev.solve_sp(psi_S, psi_prev) if quantum else dev.solve_classical(psi_S, psi_prev)
        J, _ = dev.current(sol)
        F = dev.oxide_field(sol['Qs'])
        rows.append((psi_S, sol['Qs'], F, J, dev.gate_voltage(sol['Qs'], psi_S),
                     sol.get('x_centroid', np.nan), sol.get('E', [np.nan])[0], sol.get('box_depth', np.nan)))
        if verbose:
            print(f'psi_S {psi_S:6.3f} V  F_ox {F / 1e8:6.3f} MV/cm  J {J / 1e4:9.3e} A/cm2')
        if F > F_stop or J > J_stop:
            break
        psi_prev = sol['psi']
        psi_S += d_psi
    a = np.array(rows)
    out = dict(psi_S=a[:, 0], Qs=a[:, 1], F_ox=a[:, 2], J=a[:, 3], V_G=a[:, 4], x_centroid=a[:, 5],
               E0=a[:, 6], box_depth=a[:, 7])
    psi_fb = _psi_fb(out['psi_S'], out['Qs'])
    k = int(np.searchsorted(out['psi_S'], psi_fb))
    solve = dev.solve_sp if quantum else dev.solve_classical
    psi_fb = brentq(lambda s: solve(s)['Qs'], out['psi_S'][k - 1], out['psi_S'][k], xtol=1e-7)
    V_FB = p.Phi_MS + psi_fb - p.Q_int / p.C_ox
    out.update(psi_S_FB=psi_fb, V_FB=V_FB,
               V_app=out['V_G'] + out['J'] * p.r_S,
               F_nominal=(out['V_G'] - V_FB) / p.t_ox)
    return out


def fn_reference(p, F):
    """Lenzlinger-Snow formula with phi_B = Delta E_C (A/m^2)."""
    return tun.fn_formula(F, p.dEc, p.m_ox)
