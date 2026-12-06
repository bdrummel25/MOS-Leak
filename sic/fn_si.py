"""FN leakage of SiO2 / n-Si (100) in accumulation, for comparison with SiC and GaN.

Same three calculations as sic/fn_sic.py: quantized accumulation layer, classical accumulation layer and the
conventional Lenzlinger-Snow formula with phi_B = Delta E_C.

Si (100) has six X valleys. They form two ladders of subbands:
  Delta-2: 2 valleys, confinement mass m_l = 0.916, in-plane mass m_t = 0.19 (isotropic).
  Delta-4: 4 valleys, confinement mass m_t = 0.19, in-plane mass sqrt(m_l m_t) = 0.417 (geometric mean).
mosleak handles one ladder, so this script subclasses Device. Each ladder has its own Schroedinger equation.
Both ladders share the self-consistent potential. The current is the sum over both ladders.
The classical calculation uses N_C of all six valleys (m_dos = 1.08 m0).

Writes sic/figures/fn_si.csv (about 11 min) and prints the ratios. sic/fn_compare.py plots the result.
Usage:  python3 sic/fn_si.py            (sweep)
        python3 sic/fn_si.py --replot   (print the ratios from fn_si.csv)
"""
import os
import sys
from dataclasses import dataclass, replace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, HERE)
from mosleak import Params  # noqa: E402
from mosleak import sp as spmod  # noqa: E402
import importlib  # noqa: E402
swmod = importlib.import_module("mosleak.sweep")
from mosleak import tunneling as tun  # noqa: E402
from mosleak.params import Q, HBAR, M0, KB  # noqa: E402
import fn_sic as fs  # noqa: E402

# (valleys, confinement mass, in-plane mass)
LADDERS = ((2.0, 0.916, 0.19), (4.0, 0.19, float(np.sqrt(0.916 * 0.19))))

SI = dict(
    dEc=3.15,         # SiO2/Si conduction-band offset (eV), internal photoemission
    m_ox=0.42, Eg_ox=8.9, eps_ox=3.9, t_ox_nm=50.0,   # same oxide as the SiC calculation
    eps_s=11.7, chi_s=4.05,
    m_z=0.916, m_d=0.19, g_v=2.0,                      # Delta-2 ladder; the device below adds Delta-4
    N_D_cm3=1e16, E_d=0.045, g_D=2.0,                  # P donors
    Phi_M=5.15,
)


@dataclass
class SiParams(Params):
    @property
    def N_C(self):
        """All six valleys."""
        s = sum(g * (mz * md * md) ** 0.5 for g, mz, md in LADDERS)
        return 2 * s * (M0 * KB * self.T / (2 * np.pi * HBAR ** 2)) ** 1.5


class SiDevice(spmod.Device):
    """Two ladders. The weight of each state (N2D_k / N2D_ref) is put in xi^2, so the parent solve_sp is unchanged."""

    def __init__(self, p, **kw):
        super().__init__(p, **kw)
        self.N2D = M0 * self.kT * Q / (np.pi * HBAR ** 2)          # per unit mass and valley
        self._mcell = [np.where(np.arange(len(self.x) - 1) < self.i0, p.m_ox, mz) for _, mz, _ in LADDERS]

    def _states(self, psi, F):
        U_s = self.zeta - psi
        U_ox = self._oxide_potential(U_s[0], F)
        iB, depth = self._box_start(U_ox)
        self._depth = depth
        U = np.concatenate([U_ox, U_s])
        h_l, h_r = self.x[self.i0] - self.x[self.i0 - 1], self.hs[0]
        U[self.i0] = (h_l * (U_s[0] + self.p.dEc) + h_r * U_s[0]) / (h_l + h_r)
        Es, xis, grp = [], [], []
        for k, (g, mz, md) in enumerate(LADDERS):
            E, xi = spmod.bdd_eigs(self.x[iB:], U[iB:], self._mcell[k][iB:], U_s.min() - 0.01,
                                   self._e_max(U_ox[-1]))
            Es.append(E)
            xis.append(xi * np.sqrt(g * md))
            grp.append(np.full(len(E), k))
        self._grp = np.concatenate(grp)
        return np.concatenate(Es), np.concatenate(xis, axis=1), iB, U

    def current(self, sol):
        p = self.p
        F = self.oxide_field(sol['Qs'])
        V_G = self.gate_voltage(sol['Qs'], sol['psi_S'])
        U0 = self.zeta - sol['psi_S']
        if F <= 0:
            return 0.0, None
        parts = []
        for k, (g, mz, md) in enumerate(LADDERS):
            pk = replace(p, g_v=g, m_z=mz, m_d=md)
            if sol['quantum']:
                E = sol['E'][self._grp == k]
                nu = tun.impact_frequency(E, self.xs, self.zeta - sol['psi'], mz)
                parts.append(float(np.sum(tun.subband_current(E, nu, U0, F, pk, V_G))))
            else:
                parts.append(float(tun.current_3d(U0, F, pk, V_G)))
        return float(sum(parts)), dict(J_ladder=parts)


def params():
    return SiParams(**SI)


def info(p, psi_S):
    """Share of electrons and current in each ladder at one bias point."""
    dev = SiDevice(p)
    sol = dev.solve_sp(psi_S)
    J, d = dev.current(sol)
    n_k = [np.sum(sol['N'][dev._grp == k] * g * md) for k, (g, _, md) in enumerate(LADDERS)]
    E = sol['E']
    return dict(F=dev.oxide_field(sol['Qs']) / 1e8, J=J / 1e4, share_n=np.array(n_k) / sum(n_k),
                share_J=np.array(d['J_ladder']) / J, E0=[E[dev._grp == k].min() for k in range(2)],
                EF_EC=-(dev.zeta - psi_S))


def table_rows(p, ox, sc):
    """Rows of the inset table in sic/fn_compare.py."""
    return [(f'Oxide: {ox}', None),
            (r'$\Delta E_C$', f'{p.dEc:g} eV'), (r'$m_{ox}$', f'{p.m_ox:.2f} $m_0$'),
            (r'$E_{g,ox}$', f'{p.Eg_ox:g} eV'), (r'$\varepsilon_{ox}$', f'{p.eps_ox:g}'),
            (r'$t_{ox}$', f'{p.t_ox_nm:g} nm'),
            (sc + r', $\Delta_2$/$\Delta_4$', None),
            (r'$g_v$', '/'.join(f'{g:g}' for g, _, _ in LADDERS)),
            (r'$m_z$', '/'.join(f'{mz:.2f}' for _, mz, _ in LADDERS) + ' $m_0$'),
            (r'$m_\parallel$', '/'.join(f'{md:.2f}' for _, _, md in LADDERS) + ' $m_0$'),
            (r'$\varepsilon_s$', f'{p.eps_s:g}'),
            (r'$N_D$', '10$^{' + f'{np.log10(p.N_D_cm3):.0f}' + '}$ cm$^{-3}$'), (r'$T$', f'{p.T:g} K')]


def main():
    p = params()
    path = os.path.join(fs.OUT, 'fn_si.csv')
    if '--replot' not in sys.argv or not os.path.exists(path):
        orig = swmod.Device
        swmod.Device = SiDevice
        # psi_lo is offset by 5 mV so that no grid point falls on the classical flat band (Q_S = 0)
        q = swmod.sweep(p, psi_lo=-0.055, d_psi=0.01, F_stop=1.35e9, quantum=True)
        c = swmod.sweep(p, psi_lo=-0.055, d_psi=0.01, F_stop=1.35e9, quantum=False)
        swmod.Device = orig
        fs.write_data(p, q, c, name='fn_si', title='SiO2/n-Si(100)')
    q, c = fs.read_data('fn_si')
    for F in (8.0, 9.0, 10.0, 11.0, 12.0):
        jq, jc, jf = fs.at(q, F), fs.at(c, F), swmod.fn_reference(p, F * 1e8) / 1e4
        print(f'Si {F:4.1f} MV/cm: J quantized {jq:.2e}, classical {jc:.2e}, conventional {jf:.2e} A/cm2; '
              f'quantized/classical {jq / jc:6.1f}, quantized/conventional {jq / jf:9.3g}')


if __name__ == '__main__':
    main()
