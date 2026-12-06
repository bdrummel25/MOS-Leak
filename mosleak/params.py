"""Physical constants and device parameters (framework Section 3).

Inputs use laboratory units (nm, cm^-3, eV, C/cm^2, ohm cm^2). Properties return SI values.
All material values are typical literature values adopted as defaults; see docs/model/framework.md, Section 3.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

Q = 1.602176634e-19      # C
HBAR = 1.054571817e-34   # J s
M0 = 9.1093837015e-31    # kg
EPS0 = 8.8541878128e-12  # F/m
KB = 1.380649e-23        # J/K


@dataclass
class Params:
    # Al2O3
    dEc: float = 2.1          # Al2O3/GaN conduction-band offset (eV)
    m_ox: float = 0.35        # tunneling mass in Al2O3 (m0)
    Eg_ox: float = 6.7        # Al2O3 band gap (eV), Franz dispersion
    eps_ox: float = 9.0       # static relative permittivity
    t_ox_nm: float = 55.0     # oxide thickness (nm)
    # GaN
    eps_s: float = 9.5        # static relative permittivity along c
    chi_s: float = 4.1        # electron affinity (eV)
    m_z: float = 0.20         # confinement mass along c (m0)
    m_d: float = 0.20         # in-plane (2D density-of-states) mass (m0)
    g_v: float = 1.0          # number of equivalent conduction-band valleys (GaN: 1)
    N_D_cm3: float = 1e16     # Si donor concentration (cm^-3)
    E_d: float = 0.017        # donor ionization energy (eV)
    g_D: float = 2.0          # donor degeneracy factor
    mu_n: float = 1000.0      # electron mobility (cm^2/V/s), series resistance only
    # gate and interface
    Phi_M: float = 5.15       # Ni work function (eV)
    Q_int_Ccm2: float = 0.0   # net fixed interface charge (C/cm^2)
    # vertical series path
    t_epi_um: float = 10.0    # 1e16 drift layer thickness (um)
    N_sub_cm3: float = 1e18   # n+ GaN substrate donor concentration (cm^-3)
    mu_sub: float = 250.0     # substrate electron mobility (cm^2/V/s), assumed
    t_sub_um: float = 350.0   # substrate thickness (um)
    rho_c: float = 1e-4       # back-contact specific resistance (ohm cm^2)
    # operating point and model options
    T: float = 300.0          # temperature (K)
    franz: bool = True        # Franz two-band dispersion in Al2O3 (Section 6.2)
    kpar: bool = True         # in-plane momentum conserved in tunneling (Section 6.2)

    # ---------------------------------------------------------------- derived values
    @property
    def kT(self):
        """Thermal energy (eV)."""
        return KB * self.T / Q

    @property
    def N_D(self):
        return self.N_D_cm3 * 1e6

    @property
    def t_ox(self):
        return self.t_ox_nm * 1e-9

    @property
    def Q_int(self):
        return self.Q_int_Ccm2 * 1e4

    @property
    def C_ox(self):
        """Oxide capacitance (F/m^2)."""
        return self.eps_ox * EPS0 / self.t_ox

    @property
    def m_dos(self):
        return (self.m_d ** 2 * self.m_z) ** (1 / 3)

    @property
    def N_C(self):
        """Effective density of states of the conduction band, all valleys (m^-3)."""
        return 2 * self.g_v * (self.m_dos * M0 * KB * self.T / (2 * np.pi * HBAR ** 2)) ** 1.5

    @property
    def L_D(self):
        """Extrinsic Debye length (m)."""
        return np.sqrt(self.eps_s * EPS0 * self.kT / (Q * self.N_D))

    @property
    def zeta(self):
        """E_C - E_F in the neutral bulk (eV), Fermi-Dirac statistics with donor ionization."""
        from .fermi import fd_half
        kT = self.kT

        def neutral(z):
            n = self.N_C * fd_half(np.array([-z / kT]))[0]
            ndp = self.N_D * expit(-((self.E_d - z) / kT + np.log(self.g_D)))
            return n - ndp

        return brentq(neutral, -0.5, 1.0, xtol=1e-12)

    @property
    def chi_ox(self):
        return self.chi_s - self.dEc

    @property
    def Phi_MS(self):
        """Metal-semiconductor work-function difference (V)."""
        return self.Phi_M - self.chi_s - self.zeta

    @property
    def r_S(self):
        """Specific series resistance of the vertical path (ohm m^2)."""
        rho_epi = 1 / (Q * self.N_D_cm3 * self.mu_n)          # ohm cm
        rho_sub = 1 / (Q * self.N_sub_cm3 * self.mu_sub)      # ohm cm
        r = rho_epi * self.t_epi_um * 1e-4 + rho_sub * self.t_sub_um * 1e-4 + self.rho_c  # ohm cm^2
        return r * 1e-4
