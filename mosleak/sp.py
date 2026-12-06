"""Schroedinger-Poisson solution of the GaN charge (framework Sections 4 and 5).

Energies in eV with E_F = 0 in the GaN. Potentials in V, lengths in m, charge in C/m^2.
psi(x) is measured from the neutral bulk; psi_S = psi(0) > 0 is accumulation.
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.special import expit

from .fermi import fd_half, fd_mhalf
from .params import Q, HBAR, M0, EPS0
from . import tunneling as tun


# ------------------------------------------------------------------------------------- mesh
def make_mesh(p, h_fine=0.02e-9, d_fine=2e-9, growth=1.05, h_max=0.25e-9, d_ox=3e-9, L=None):
    """Non-uniform mesh with the interface at a node (Section 5.1).

    Returns x (m) and the index i0 of the interface node. Oxide nodes cover [-d_ox, 0] at h_fine.
    """
    L = 12 * p.L_D if L is None else L
    d_ox = min(d_ox, p.t_ox)
    n_ox = int(round(d_ox / h_fine))
    x_ox = -h_fine * np.arange(n_ox, 0, -1)
    xs = [0.0]
    h = h_fine
    while xs[-1] < L:
        if xs[-1] >= d_fine:
            h = min(h * growth, h_max)
        xs.append(xs[-1] + h)
    return np.concatenate([x_ox, np.array(xs)]), n_ox


def bdd_eigs(x, U, m_cell, E_lo, E_hi):
    """BenDaniel-Duke eigenstates on a non-uniform mesh (Section 5.2).

    x: nodes. U: potential energy at the nodes (eV). m_cell: mass of each cell (m0).
    Dirichlet at x[0], Neumann at x[-1]. Returns energies (eV) and envelope functions on all
    nodes (column k is state k, with xi[0] = 0), normalized so that sum w xi^2 = 1.
    """
    h = np.diff(x)
    c = HBAR ** 2 / (2 * M0 * Q)                 # eV m^2
    t = c / (m_cell * h)                         # eV m
    w = np.empty(len(x) - 1)                     # unknowns are nodes 1 .. N-1
    w[:-1] = 0.5 * (h[:-1] + h[1:])
    w[-1] = 0.5 * h[-1]
    dH = np.empty(len(x) - 1)
    dH[:-1] = t[:-1] + t[1:]
    dH[-1] = t[-1]
    d = dH / w + U[1:]
    e = -t[1:] / np.sqrt(w[:-1] * w[1:])
    E, eta = eigh_tridiagonal(d, e, select='v', select_range=(E_lo, E_hi))
    xi = np.zeros((len(x), len(E)))
    xi[1:] = eta / np.sqrt(w)[:, None]
    return E, xi


def node_weights(x):
    h = np.diff(x)
    w = np.empty(len(x))
    w[1:-1] = 0.5 * (h[:-1] + h[1:])
    w[0] = 0.5 * h[0]
    w[-1] = 0.5 * h[-1]
    return w


# ------------------------------------------------------------------------------------- device
class Device:
    """Holds the mesh and solves the semiconductor at a given psi_S."""

    def __init__(self, p, n_kT_max=30.0, d_wall=30e-9, **mesh_kw):
        self.p = p
        self.kT = p.kT
        self.zeta = p.zeta
        self.x, self.i0 = make_mesh(p, **mesh_kw)
        self.xs = self.x[self.i0:]                       # semiconductor nodes, xs[0] = 0
        self.ws = node_weights(self.xs)
        self.hs = np.diff(self.xs)
        self.m_cell = np.where(np.arange(len(self.x) - 1) < self.i0, p.m_ox, p.m_z)
        self.E_max = n_kT_max * self.kT
        self.N2D = p.g_v * p.m_d * M0 * self.kT * Q / (np.pi * HBAR ** 2)   # m^-2 per unit log term, all valleys
        # classical density within d_wall of the Neumann wall at x = L (Section 5.3)
        self.wall = self.xs > self.xs[-1] - d_wall

    # ---------------------------------------------------------------- charge models
    def donors(self, psi):
        p = self.p
        a = (psi - self.zeta + p.E_d) / self.kT + np.log(p.g_D)
        Np = p.N_D * expit(-a)
        return Np, -Np * (1 - Np / p.N_D) / self.kT

    def n_classical(self, psi):
        eta = (psi - self.zeta) / self.kT
        return self.p.N_C * fd_half(eta), self.p.N_C * fd_mhalf(eta) / self.kT

    # ---------------------------------------------------------------- Poisson (Newton)
    def _newton(self, psi, psi_S, dens, tol=1e-11, maxit=300, step=0.1):
        eps = self.p.eps_s * EPS0
        h, w = self.hs, self.ws
        psi = psi.copy()
        psi[0], psi[-1] = psi_S, 0.0
        for _ in range(maxit):
            n, dn = dens(psi)
            Np, dNp = self.donors(psi)
            rho, drho = Q * (Np - n), Q * (dNp - dn)
            flux = eps * np.diff(psi) / h
            R = flux[1:] - flux[:-1] + w[1:-1] * rho[1:-1]
            ab = np.zeros((3, len(R)))
            ab[0, 1:] = eps / h[1:-1]
            ab[1] = -eps * (1 / h[1:] + 1 / h[:-1]) + w[1:-1] * drho[1:-1]
            ab[2, :-1] = eps / h[1:-1]
            d = np.clip(solve_banded((1, 1), ab, -R), -step, step)
            psi[1:-1] += d
            if np.max(np.abs(d)) < tol:
                return psi
        raise RuntimeError('Poisson Newton iteration did not converge')

    def charge(self, psi, n_s, n_ox=None, w_ox=None):
        """Q_S (C/m^2) from the charge integral (Section 5.5)."""
        Np, _ = self.donors(psi)
        Qs = Q * np.sum(self.ws * (Np - n_s))
        if n_ox is not None:
            Qs -= Q * np.sum(w_ox * n_ox)
        return Qs

    # ---------------------------------------------------------------- classical solve
    def solve_classical(self, psi_S, psi0=None):
        if psi0 is None:
            psi0 = psi_S * np.exp(-self.xs / self.p.L_D)
        psi = self._newton(psi0, psi_S, self.n_classical)
        n, _ = self.n_classical(psi)
        return dict(psi=psi, n=n, Qs=self.charge(psi, n), psi_S=psi_S, quantum=False)

    # ---------------------------------------------------------------- quantum solve
    def _oxide_potential(self, U0, F):
        """U_ox at the oxide nodes (eV), Section 2."""
        return U0 + self.p.dEc + F * self.x[:self.i0]

    def _box_start(self, U_ox):
        """Index of x_B (Section 5.1)."""
        p = self.p
        x_ox = self.x[:self.i0]
        kap = np.sqrt(2 * p.m_ox * M0 * Q * np.clip(U_ox, 0, None)) / HBAR
        xx = np.append(x_ox, 0.0)
        kk = np.append(kap, kap[-1])
        cum = np.concatenate([np.cumsum((0.5 * (kk[1:] + kk[:-1]) * np.diff(xx))[::-1])[::-1], [0.0]])[:-1]
        ok = (U_ox >= self._e_max(U_ox[-1]) + 0.05) & (cum <= 8.0)
        idx = np.nonzero(ok)[0]
        if idx.size == 0:
            raise RuntimeError('No valid oxide boundary: the states are not quasi-bound at this bias')
        return int(idx[0]), float(cum[idx[0]])

    def _e_max(self, U_ox0):
        """Top of the energy window (Section 5.2): E_F + n kT, but not above half the barrier at E_F."""
        return min(self.E_max, 0.5 * U_ox0)

    def _states(self, psi, F):
        """Eigenstates for the current potential and oxide field."""
        U_s = self.zeta - psi
        U_ox = self._oxide_potential(U_s[0], F)
        iB, depth = self._box_start(U_ox)
        self._depth = depth
        U = np.concatenate([U_ox, U_s])
        h_l, h_r = self.x[self.i0] - self.x[self.i0 - 1], self.hs[0]
        U[self.i0] = (h_l * (U_s[0] + self.p.dEc) + h_r * U_s[0]) / (h_l + h_r)   # cell-averaged at the interface
        E, xi = bdd_eigs(self.x[iB:], U[iB:], self.m_cell[iB:], U_s.min() - 0.01, self._e_max(U_ox[-1]))
        return E, xi, iB, U

    def solve_sp(self, psi_S, psi0=None, tol=1e-6, maxit=100):
        """Self-consistent Schroedinger-Poisson solve at psi_S (Section 5.6)."""
        p = self.p
        if psi0 is None:
            psi0 = self.solve_classical(psi_S)['psi']
        psi = psi0.copy()
        psi[0] = psi_S
        Qs = self.charge(psi, self.n_classical(psi)[0])
        for it in range(maxit):
            F = -(Qs + p.Q_int) / (EPS0 * p.eps_ox)
            E, xi, iB, U = self._states(psi, F)
            ns_idx = slice(self.i0 - iB, None)                 # semiconductor nodes inside the box arrays
            xi2 = xi[ns_idx] ** 2                              # nodes x states
            psi_k = psi.copy()

            def dens(ps, E=E, xi2=xi2, psi_k=psi_k):
                arg = (-E[None, :] + (ps - psi_k)[:, None]) / self.kT
                n = self.N2D * np.sum(xi2 * np.logaddexp(0, arg), axis=1)
                dn = self.N2D * np.sum(xi2 * expit(arg), axis=1) / self.kT
                nc, dnc = self.n_classical(ps[self.wall])
                n[self.wall], dn[self.wall] = nc, dnc
                return n, dn

            psi_new = self._newton(psi, psi_S, dens)
            Ni = self.N2D * np.logaddexp(0, -E / self.kT)
            n_ox = (xi[:self.i0 - iB] ** 2) @ Ni
            w_ox = node_weights(self.x[iB:self.i0 + 1])[:-1]
            n_s = dens(psi_new)[0]
            Qs = self.charge(psi_new, n_s, n_ox, w_ox)
            dpsi = np.max(np.abs(psi_new - psi))
            psi = psi_new
            if dpsi < tol:
                break
        else:
            raise RuntimeError(f'Schroedinger-Poisson loop did not converge at psi_S = {psi_S}')
        F = -(Qs + p.Q_int) / (EPS0 * p.eps_ox)
        E, xi, iB, U = self._states(psi, F)
        Ni = self.N2D * np.logaddexp(0, -E / self.kT)
        n_full = (xi ** 2) @ Ni
        n_full[self.i0 - iB:][self.wall] = self.n_classical(psi[self.wall])[0]
        x_box = self.x[iB:]
        xc = np.sum(node_weights(x_box) * x_box * n_full) / np.sum(node_weights(x_box) * n_full)
        return dict(psi=psi, Qs=Qs, F_ox=F, E=E, xi=xi, N=Ni, iB=iB, U=U, n=n_full, x_box=x_box,
                    x_centroid=xc, iterations=it + 1, psi_S=psi_S, quantum=True,
                    box_depth=self._depth)

    # ---------------------------------------------------------------- bias quantities
    def gate_voltage(self, Qs, psi_S):
        """V_G from energy conservation (Section 4.2), without psi_S,FB (absolute form)."""
        p = self.p
        return p.Phi_MS + psi_S - (Qs + p.Q_int) / p.C_ox

    def oxide_field(self, Qs):
        p = self.p
        return -(Qs + p.Q_int) / (EPS0 * p.eps_ox)

    def current(self, sol):
        """Net tunneling current density (A/m^2) for a converged solution."""
        p = self.p
        F = self.oxide_field(sol['Qs'])
        V_G = self.gate_voltage(sol['Qs'], sol['psi_S'])
        U0 = self.zeta - sol['psi_S']
        if F <= 0:
            return 0.0, None
        if sol['quantum']:
            nu = tun.impact_frequency(sol['E'], self.xs, self.zeta - sol['psi'], p.m_z)
            Ji = tun.subband_current(sol['E'], nu, U0, F, p, V_G)
            return float(np.sum(Ji)), dict(nu=nu, J_i=Ji)
        return float(tun.current_3d(U0, F, p, V_G)), None
