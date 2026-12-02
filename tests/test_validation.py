"""Validation checks (framework Section 10). Run with:  python3 -m pytest -q tests"""
from dataclasses import replace

import numpy as np
import pytest
from scipy.special import ai_zeros

from mosleak import Params, Device
from mosleak.fermi import fd_half
from mosleak.params import Q, HBAR, M0, EPS0
from mosleak.sp import bdd_eigs, node_weights
from mosleak import tunneling as tun


def test_fermi_integral_limits():
    assert fd_half(np.array([-20.0]))[0] == pytest.approx(np.exp(-20.0), rel=1e-6)
    eta = 60.0                                        # Sommerfeld expansion to second order
    exact = 4 / (3 * np.sqrt(np.pi)) * eta ** 1.5 * (1 + np.pi ** 2 / (8 * eta ** 2))
    assert fd_half(np.array([eta]))[0] == pytest.approx(exact, rel=1e-6)


def test_airy_levels_hard_wall():
    """Hard wall at x = 0 and U = F x: the levels are the Airy zeros (numerical test only)."""
    m, F = 0.2, 5e7                                   # m0, V/m
    x = np.concatenate([np.linspace(0, 2e-9, 201), np.linspace(2e-9, 120e-9, 1200)[1:]])
    U = F * x
    E, _ = bdd_eigs(x, U, np.full(len(x) - 1, m), -0.1, 0.5)
    a = -ai_zeros(3)[0]
    exact = (HBAR ** 2 / (2 * m * M0)) ** (1 / 3) * (Q * F) ** (2 / 3) * a / Q
    assert np.allclose(E[:3], exact, rtol=1e-3)


def test_wkb_triangle_equals_fn_exponent():
    m, phi, F = 0.35, 2.1, 4e8
    B = 4 * np.sqrt(2 * m * M0) * (phi * Q) ** 1.5 / (3 * Q * HBAR)
    S = tun.wkb_exponent(phi, F, 55e-9, m, 0.0, 6.7, franz=False)
    assert S == pytest.approx(B / F, rel=1e-6)


def test_franz_limits():
    S_par = tun.wkb_exponent(2.1, 4e8, 55e-9, 0.35, 0.0, 6.7, franz=False)
    S_big = tun.wkb_exponent(2.1, 4e8, 55e-9, 0.35, 0.0, 1e7, franz=True)
    assert S_big == pytest.approx(S_par, rel=1e-5)
    S_fr = tun.wkb_exponent(2.1, 4e8, 55e-9, 0.35, 0.0, 6.7, franz=True)
    assert S_fr / S_par == pytest.approx(0.900, abs=1e-3)       # framework Section 6.2 table


def test_lenzlinger_snow_limit():
    """Free-electron emitter (m_d = m0), 1D transmission, parabolic barrier, low T: J -> A F^2 exp(-B/F).

    The formula linearizes the WKB exponent near E_F, so the ratio approaches 1 as F decreases.
    """
    phi = 2.1
    p = Params(m_d=1.0, kpar=False, franz=False, T=20.0, dEc=phi + 6.0)
    ratio = [tun.current_3d(-6.0, F, p, V_G=50.0, E_top=0.5, n=20000) / tun.fn_formula(F, phi, p.m_ox)
             for F in (2e8, 4e8, 6e8)]
    assert ratio[0] == pytest.approx(1.0, abs=0.01)
    assert ratio[0] > ratio[1] > ratio[2] > 0.94


def test_detailed_balance():
    p = Params()
    E = np.array([-0.2, -0.05, 0.1])
    J = tun.subband_current(E, np.full(3, 1e14), -0.5, 3e8, p, V_G=0.0)
    assert np.allclose(J, 0.0, atol=1e-30)


@pytest.fixture(scope='module')
def dev():
    return Device(Params())


def test_gauss_law(dev):
    s = dev.solve_sp(0.75)
    i = dev.i0 - s['iB']
    w = node_weights(s['x_box'])
    Q_ox = -Q * np.sum(w[:i] * s['n'][:i])
    D0 = dev.p.eps_s * EPS0 * (s['psi'][0] - s['psi'][1]) / dev.hs[0]
    assert D0 == pytest.approx(-(s['Qs'] - Q_ox), rel=2e-3)


def test_neutral_bulk(dev):
    s = dev.solve_sp(0.75)
    Np, _ = dev.donors(s['psi'])
    n = s['n'][dev.i0 - s['iB']:]
    assert abs(s['psi'][-20]) < 1e-6
    assert n[-20] == pytest.approx(Np[-20], rel=1e-4)


def test_flat_band(dev):
    """psi_S,FB is small and positive: the quantum depletion at the wall needs a little accumulation."""
    from scipy.optimize import brentq
    fb = brentq(lambda s: dev.solve_sp(s)['Qs'], -0.01, 0.01, xtol=1e-7)
    assert 0.0 < fb < 0.005


def test_depletion_matches_classical(dev):
    q, c = dev.solve_sp(-0.03)['Qs'], dev.solve_classical(-0.03)['Qs']
    assert q == pytest.approx(c, rel=0.05)


def test_mesh_convergence():
    p = Params()
    a, b = Device(p), Device(p, h_fine=0.01e-9, h_max=0.125e-9)
    sa, sb = a.solve_sp(0.75), b.solve_sp(0.75)
    assert abs(sa['E'][0] - sb['E'][0]) < 1e-4
    assert a.current(sa)[0] == pytest.approx(b.current(sb)[0], rel=0.03)


def test_impact_frequency_behind_depletion_barrier():
    """A state below the interface band edge does not reach the oxide: its impact frequency is zero."""
    x = np.linspace(0, 50e-9, 501)
    U = 0.3 - 0.2 * x / x[-1]                         # depletion: U is largest at the interface
    nu = tun.impact_frequency(np.array([0.25, 0.35]), x, U, 0.2)
    assert nu[0] == 0.0 and np.isfinite(nu[1]) and nu[1] > 0
