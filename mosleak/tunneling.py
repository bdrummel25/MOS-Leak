"""Tunneling transmission, impact frequency and current density (framework Section 6).

Energies are in eV, fields in V/m, lengths in m, current densities in A/m^2.
"""
import numpy as np
from scipy.special import expit

from .params import Q, HBAR, M0

_GL_X, _GL_W = np.polynomial.legendre.leggauss(64)


def _gl(a, b):
    """Gauss-Legendre nodes and weights on [a, b] (broadcast over the shapes of a and b)."""
    a = np.asarray(a, float)[..., None]
    b = np.asarray(b, float)[..., None]
    return 0.5 * (b - a) * _GL_X + 0.5 * (b + a), 0.5 * (b - a) * _GL_W


def g_disp(u, c, Eg, franz):
    """hbar^2 kappa^2 / (2 m_ox) in eV (Section 6.2). u = U_ox - E, c = E_par m_d / m_ox."""
    if franz:
        return u * (1.0 - u / Eg) + c
    return u + c


def u_exit(c, Eg, franz):
    """Value of u at which kappa = 0 on the conduction-band side of the gap."""
    c = np.asarray(c, float)
    if franz:
        return 0.5 * Eg * (1.0 - np.sqrt(1.0 + 4.0 * c / Eg))
    return -c


def wkb_exponent(u0, F, t_ox, m_ox, c=0.0, Eg=6.7, franz=True):
    """2 * int kappa dx through a linear oxide barrier (Section 6.2).

    u0 is U_ox(0^-) - E at the GaN interface. F > 0 is the oxide field. In a linear barrier
    u(x) = u0 + F x for -t_ox <= x <= 0, so dx = du / F and the integral is done in u.
    Near the exit point the substitution u = u_e + s^2 removes the square-root end point.
    """
    u0, c = np.broadcast_arrays(np.asarray(u0, float), np.asarray(c, float))
    ue = u_exit(c, Eg, franz)
    ug = u0 - F * t_ox                                     # u at the gate interface
    pref = 2.0 * np.sqrt(2.0 * m_ox * M0 * Q) / HBAR / F    # 1/eV^(1/2) ... per unit of int sqrt(g) du
    out = np.zeros(u0.shape)
    tri = (u0 > ue) & (ug <= ue)                            # exit point inside the oxide (FN)
    trap = (u0 > ue) & (ug > ue)                            # trapezoidal barrier (direct tunneling)
    if np.any(tri):
        s, ws = _gl(0.0, np.sqrt(u0[tri] - ue[tri]))
        u = ue[tri][..., None] + s ** 2
        gi = np.clip(g_disp(u, c[tri][..., None], Eg, franz), 0, None)
        out[tri] = pref * np.sum(np.sqrt(gi) * 2 * s * ws, axis=-1)
    if np.any(trap):
        u, wu = _gl(ug[trap], u0[trap])
        gi = np.clip(g_disp(u, c[trap][..., None], Eg, franz), 0, None)
        out[trap] = pref * np.sum(np.sqrt(gi) * wu, axis=-1)
    return out


def impact_frequency(E, x, U, m_z):
    """Semiclassical impact frequency (Section 6.4), 1/s.

    E: state energies (eV). x, U: semiconductor nodes from the interface (x[0] = 0) to the end
    of the box. The classical path runs from the interface to the first turning point, or to
    the end of the box (Neumann wall). U is taken as linear in each cell, so each cell integral
    of 1/sqrt(E - U) is exact.
    """
    E = np.asarray(E, float)[:, None]
    h = np.diff(x)[None, :]
    Ua, Ub = U[None, :-1], U[None, 1:]
    da = np.clip(E - Ua, 0, None)
    db = np.clip(E - Ub, 0, None)
    dU = Ub - Ua
    flat = np.abs(dU) < 1e-12
    with np.errstate(divide='ignore', invalid='ignore'):
        cell = np.where(flat, h / np.sqrt(np.where(da > 0, da, 1.0)),
                        2 * h * (np.sqrt(da) - np.sqrt(db)) / np.where(flat, 1.0, dU))
    open_ = np.cumprod(E > Ua, axis=1).astype(bool)        # cells before the first turning point
    cell = np.where(open_ & (da > 0), cell, 0.0)
    tau_half = np.sqrt(m_z * M0 / (2 * Q)) * cell.sum(axis=1)   # one-way transit time (s)
    # A state below U(0^+) (depletion) does not reach the oxide classically. Its path through the GaN
    # depletion barrier is not modeled, so its impact frequency is set to zero.
    with np.errstate(divide='ignore'):
        return np.where(tau_half > 0, 1.0 / (2.0 * np.where(tau_half > 0, tau_half, 1.0)), 0.0)


def _par_grid(E_low, kT, n=320, span=40.0):
    """In-plane energy grid for each state: from 0 to (E_F - E_low)^+ + span kT."""
    top = np.clip(-np.asarray(E_low, float), 0, None) + span * kT
    t = np.linspace(0.0, 1.0, n)
    Ep = top[:, None] * t[None, :]
    w = np.full(n, 1.0 / (n - 1))
    w[0] = w[-1] = 0.5 / (n - 1)
    return Ep, top[:, None] * w[None, :]


def subband_current(E, nu, U0, F, p, V_G):
    """Net current density from each quantized state (Section 6.3), A/m^2.

    E: state energies (eV, E_F = 0). nu: impact frequencies (1/s). U0 = U(0^+) (eV). F: oxide field.
    The gate Fermi level is E_F,G = -V_G.
    """
    kT = p.kT
    E = np.asarray(E, float)
    EFG = -V_G
    if p.kpar:
        Ep, wp = _par_grid(E, kT)
        c = Ep * p.m_d / p.m_ox
        u0 = U0 + p.dEc - E[:, None] - Ep
        T = np.exp(-wkb_exponent(u0, F, p.t_ox, p.m_ox, c, p.Eg_ox, p.franz))
        Etot = E[:, None] + Ep
        df = expit(-Etot / kT) - expit(-(Etot - EFG) / kT)
        integral = np.sum(T * df * wp, axis=1)                # eV
    else:
        T = np.exp(-wkb_exponent(U0 + p.dEc - E, F, p.t_ox, p.m_ox, 0.0, p.Eg_ox, p.franz))
        integral = T * kT * (np.logaddexp(0, -E / kT) - np.logaddexp(0, (EFG - E) / kT))
    dos2d = p.g_v * p.m_d * M0 / (np.pi * HBAR ** 2)         # 1/(J m^2), spin and valleys included
    return Q * nu * dos2d * integral * Q


def current_3d(U0, F, p, V_G, E_top=None, n=320):
    """Net current density from a classical 3D electron gas at the interface (Section 6.5), A/m^2.

    The longitudinal energy E_z runs from U0 = U(0^+) to E_top (default E_F + 40 kT).
    """
    kT = p.kT
    E_top = 40 * kT if E_top is None else E_top
    if E_top <= U0:
        return 0.0
    t = np.linspace(0.0, 1.0, n)
    Ez = U0 + (E_top - U0) * t
    wz = np.full(n, (E_top - U0) / (n - 1))
    wz[0] = wz[-1] = 0.5 * wz[0]
    EFG = -V_G
    if p.kpar:
        Ep, wp = _par_grid(Ez, kT)
        c = Ep * p.m_d / p.m_ox
        u0 = U0 + p.dEc - Ez[:, None] - Ep
        T = np.exp(-wkb_exponent(u0, F, p.t_ox, p.m_ox, c, p.Eg_ox, p.franz))
        Etot = Ez[:, None] + Ep
        df = expit(-Etot / kT) - expit(-(Etot - EFG) / kT)
        inner = np.sum(T * df * wp, axis=1)
    else:
        T = np.exp(-wkb_exponent(U0 + p.dEc - Ez, F, p.t_ox, p.m_ox, 0.0, p.Eg_ox, p.franz))
        inner = T * kT * (np.logaddexp(0, -Ez / kT) - np.logaddexp(0, (EFG - Ez) / kT))
    pref = p.g_v * p.m_d * M0 / (2 * np.pi ** 2 * HBAR ** 3)
    return Q * pref * np.sum(inner * wz) * Q ** 2


def fn_formula(F, phi_B, m_ox):
    """Lenzlinger-Snow Fowler-Nordheim current density (Section 6.1), A/m^2. F in V/m, phi_B in eV."""
    h = 2 * np.pi * HBAR
    A = Q ** 3 / (8 * np.pi * h * phi_B * Q) / m_ox
    B = 4 * np.sqrt(2 * m_ox * M0) * (phi_B * Q) ** 1.5 / (3 * Q * HBAR)
    F = np.asarray(F, float)
    return A * F ** 2 * np.exp(-B / F)
