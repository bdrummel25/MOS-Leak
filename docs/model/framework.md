# MOS-Leak mathematical framework

**Structure.** Vertical Ni / ALD Al₂O₃ (55 nm) / n-GaN (0001) capacitor. The GaN is Ga-face and Si-doped to $N_D = 10^{16}\ \mathrm{cm^{-3}}$.
**Bias range.** Accumulation only, $V_G > V_{FB}$.
**Output.** Gate leakage current density $J$ as a function of the oxide field $F_{ox}$ and of the applied gate voltage $V_{app}$.
**Version.** 0.3 (2026-12-03). Version 0.2 added the Franz dispersion, conservation of the in-plane momentum, the vertical series path and the Python implementation. Version 0.3 updates the file paths after the repository reorganization and adds the temperature calculation. A shorter guide to the model is in [`README.md`](README.md).

---

## 1. Scope and stages

The simulator is built in stages. Each stage adds terms to the same equations, so earlier results stay valid as limits of later ones.

| Stage | Content | Status |
|---|---|---|
| 1 | Self-consistent Schrödinger–Poisson solution in GaN on a non-uniform mesh. Fowler–Nordheim tunneling from the quantized accumulation layer. Franz two-band dispersion in Al₂O₃. Conservation of the in-plane momentum. Series resistance of the vertical path. | Implemented in `mosleak/`. Figures 1 and 2. |
| 2 | Image-force barrier lowering. | On hold. Background in Section 11. |
| 3 | Interface states, border traps, defective GaOₓ interlayer. | Entry points in Section 12. |

Stage 1 is "ideal" in these ways. The oxide has no bulk charge and no traps. The interface has no states. The net fixed interface charge is zero. Electrons tunnel elastically.

Only accumulation is in scope. Under negative bias the GaN goes into deep depletion. Most of the voltage then drops in the GaN, and the oxide field stays below the Fowler–Nordheim range.

The framework follows the structure of the CHL analysis in the CHL_Overview repository (Rummel, Dhar and Kaplar, J. Appl. Phys. 139, 185708 (2026)). The common parts are listed below.

1. The surface potential $\psi_S$ is the independent variable. The semiconductor solve gives $Q_S(\psi_S)$.
2. The gate voltage follows from energy conservation, $V_G - V_{FB} = (\psi_S - \psi_{S,FB}) - Q_S/C_{ox}$.
3. The semiconductor charge comes from a Schrödinger–Poisson solve with Fermi–Dirac statistics. The CHL repository calls this model SP-FD.
4. The Schrödinger equation is the BenDaniel–Duke form on a finite-difference mesh. The mesh extends into the dielectric so that the wavefunction can penetrate the barrier.

MOS-Leak adds the tunneling current to this structure. No triangular-well approximation is used at any step.

---

## 2. Geometry, coordinates and sign conventions

The coordinate $x$ is normal to the interface. It points from the oxide into the GaN, which is the $[000\bar{1}]$ direction for a Ga-face surface.

| Region | Range of $x$ | Material |
|---|---|---|
| Gate metal | $x < -t_{ox}$ | Ni |
| Oxide | $-t_{ox} \le x \le 0$ | ALD Al₂O₃, $t_{ox} = 55$ nm |
| Drift layer | $0 \le x \le t_{epi}$ | n-GaN, $N_D = 10^{16}\ \mathrm{cm^{-3}}$ |
| Substrate and back contact | $x > t_{epi}$ | n⁺ GaN with an ohmic back contact |

The simulation domain in GaN ends at $x = L$, with $L \ll t_{epi}$. The GaN between $L$ and the back contact is neutral and enters only through the series resistance (Section 8).

The electron energy reference is the GaN Fermi level, $E_F = 0$. The electrostatic potential $\psi(x)$ is measured from the neutral GaN bulk, so $\psi(L) = 0$. The electron potential energy is

$$
U(x) = \zeta - q\psi(x), \qquad 0 \le x \le L,
$$

where $\zeta = E_C - E_F$ in the neutral bulk. In the oxide the conduction-band edge is

$$
U_{ox}(x) = \zeta - q\psi_S + \Delta E_C + q F_{ox}\, x, \qquad -t_{ox} \le x \le 0 .
$$

These are the sign rules.

- $\psi_S = \psi(0)$. A positive $\psi_S$ means accumulation of electrons at the GaN surface.
- $F_{ox} > 0$ means that the field points from the gate to the GaN. Then the oxide band edge decreases toward the gate, and electrons tunnel from the GaN into the oxide.
- $Q_S$ is the total semiconductor charge per unit area. It is negative in accumulation.
- $J > 0$ means that electrons flow from the GaN to the gate. Conventional current then flows from the gate terminal into the device.

---

## 3. Parameters

The material values are typical literature values. We adopt them as the defaults for this stage. Source citations for each value will be added in a later revision. The "range" column shows the spread that we expect in the literature, and the sensitivity runs will use it. In the code, all values are fields of `mosleak.Params`.

### 3.1 Material parameters

| Symbol | Quantity | Value | Range | Used in | Note |
|---|---|---|---|---|---|
| $\Delta E_C$ | Al₂O₃/GaN conduction-band offset | 2.1 eV | 1.6 – 2.5 eV | Barrier, Schrödinger | Depends on deposition, anneal and method. This value has the largest effect on $J$. |
| $m_{ox}$ | Electron mass in Al₂O₃ at the conduction-band edge | 0.35 $m_0$ | 0.2 – 0.45 $m_0$ | Franz dispersion, Schrödinger in oxide | Fit parameter in most reports. The same value as in CHL `fig03d`. |
| $E_g^{ox}$ | Al₂O₃ band gap (amorphous ALD) | 6.7 eV | 6.4 – 7.0 eV | Franz dispersion | |
| $\varepsilon_{ox}$ | Al₂O₃ static relative permittivity | 9.0 | 7.5 – 9.5 | Poisson, $C_{ox}$ | 8.02 ± 0.07 from quasi-static C–V of the measured devices; the measured-data scripts use 8.02. |
| $\varepsilon_{ox,\infty}$ | Al₂O₃ optical relative permittivity | 3.1 | 2.7 – 3.1 | Image force (on hold) | $n^2$ with $n = 1.65$ – $1.76$. |
| $E_g$ | GaN band gap, 300 K | 3.42 eV | 3.39 – 3.44 eV | Not used in Stage 1 | |
| $\chi_s$ | GaN electron affinity | 4.1 eV | 3.6 – 4.3 eV | $V_{FB}$ | Depends on surface preparation. |
| $\varepsilon_s$ | GaN static relative permittivity | 9.5 | 8.9 – 10.4 | Poisson | The 1D Poisson equation uses the component along $c$. Reports for that component range from 9.5 to 10.4. |
| $\varepsilon_{s,\infty}$ | GaN optical relative permittivity | 5.35 | 5.2 – 5.4 | Image force (on hold) | |
| $m_z$ | GaN electron mass along $c$ (confinement mass) | 0.20 $m_0$ | 0.19 – 0.22 $m_0$ | Schrödinger, impact frequency | GaN has one isotropic Γ valley, $g_v = 1$. |
| $m_d$ | GaN in-plane mass (2D density-of-states mass) | 0.20 $m_0$ | 0.20 – 0.23 $m_0$ | 2D density of states, in-plane momentum | |
| $m_{dos}$ | GaN 3D density-of-states mass | $(m_d^2 m_z)^{1/3}$ = 0.20 $m_0$ | | $N_C$ | |
| $\alpha_{np}$ | GaN conduction-band non-parabolicity | 0 (parabolic) | 0.19 – 0.37 eV⁻¹ | Later option | Matters when $E_F - E_C(0)$ approaches 0.5 eV. Section 7 shows that it does. |
| $E_d$ | Si donor ionization energy in GaN | 17 meV | 12 – 30 meV | Donor ionization | |
| $g_D$ | Donor degeneracy factor | 2 | | Donor ionization | |
| $P_{sp}$ | GaN spontaneous polarization | −0.029 C/m² | −0.029 to −0.034 | Section 4.3 | Bernardini, Fiorentini and Vanderbilt (1997). |
| $\mu_n$ | GaN electron mobility at $10^{16}\ \mathrm{cm^{-3}}$ | 1000 cm²/(V·s) | 500 – 1200 | Series resistance | |
| $\Phi_M$ | Gate work function (Ni) | 5.15 eV | 5.0 – 5.35 eV | $V_{FB}$ | Ideal Schottky–Mott alignment. |

### 3.2 Structure and operating parameters

| Symbol | Quantity | Value | Note |
|---|---|---|---|
| $t_{ox}$ | Oxide thickness | 55 nm | |
| $t_{epi}$ | Drift-layer thickness, $N_D = 10^{16}\ \mathrm{cm^{-3}}$ | 10 µm | From the device description. |
| $N_{sub}$ | n⁺ substrate donor concentration | $10^{18}\ \mathrm{cm^{-3}}$ | From the device description. |
| $\mu_{sub}$, $t_{sub}$ | Substrate electron mobility and thickness | 250 cm²/(V·s), 350 µm | Assumed. $\rho_{sub} = 1/(qN_{sub}\mu_{sub}) = 0.025$ Ω·cm. |
| $\rho_c$ | Back-contact specific resistance | $10^{-4}$ Ω·cm² | Assumed. |
| $T$ | Temperature | 300 K | |
| $Q_{int}$ | Net fixed interface charge | 0 | See Section 4.3. |

### 3.3 Derived values with the defaults

| Quantity | Value |
|---|---|
| $C_{ox} = \varepsilon_0\varepsilon_{ox}/t_{ox}$ | 144.9 nF/cm² |
| $N_C$ (300 K) | $2.24\times10^{18}\ \mathrm{cm^{-3}}$ |
| $\zeta = E_C - E_F$ in the bulk (Fermi–Dirac, donor ionization included) | 0.140 eV |
| Donor ionized fraction in the bulk | 0.983 |
| Debye length $L_D$ | 36.8 nm |
| $\Phi_{MS} = \Phi_M - \chi_s - \zeta$ | 0.910 V |
| $\psi_{S,FB}$ (Section 4.2) | 1.4 mV |
| $V_{FB}$ | 0.911 V |
| Specific series resistance $r_S$ (Section 8) | $1.6\times10^{-3}$ Ω·cm² |

---

## 4. Electrostatics and energy conservation

### 4.1 Gauss's law at the interface

The field in the neutral bulk is zero. Integration of Poisson's equation over the semiconductor gives the semiconductor-side displacement at the interface.

$$
\varepsilon_0 \varepsilon_s F_s(0^+) = -Q_S, \qquad Q_S = \int_0^L \rho(x)\,dx .
$$

The oxide has no bulk charge in Stage 1. A sheet charge $Q_{int}$ can sit at $x = 0$. Gauss's law across the interface then gives a uniform oxide field.

$$
\varepsilon_0 \varepsilon_{ox} F_{ox} = -Q_S - Q_{int} .
$$

The wavefunction tail puts a small electron charge inside the oxide. At 2–4 MV/cm, 0.8–1.6 % of the electrons are in the oxide. The model counts this charge in $Q_S$. The resulting error in the oxide potential is $Q_{pen}\,d_{pen}/(\varepsilon_0\varepsilon_{ox})$. For a penetration depth $d_{pen}$ of approximately 0.2 nm, this error is approximately 1 mV.

### 4.2 Energy conservation and the gate voltage

The electron energy at the gate side of the oxide must agree with the gate Fermi level, $E_{F,G} = -qV_G$. This condition gives the gate voltage.

$$
V_G = \Phi_{MS} + \psi_S - \frac{Q_S + Q_{int}}{C_{ox}} .
$$

The flat-band voltage is the gate voltage at which $Q_S = 0$. We define $\psi_{S,FB}$ as the root of $Q_S(\psi_S) = 0$.

$$
V_{FB} = \Phi_{MS} + \psi_{S,FB} - \frac{Q_{int}}{C_{ox}},
\qquad
V_G - V_{FB} = (\psi_S - \psi_{S,FB}) - \frac{Q_S(\psi_S)}{C_{ox}} .
$$

This is the CHL energy-conservation equation without the interface-trap term $\Delta V_{IT}$. Section 12 adds that term.

In a classical model with uniform doping, $\psi_{S,FB} = 0$. In the quantum model the wavefunction goes to almost zero at the interface. The electron density near the wall is then reduced even at zero band bending, and a small positive $\psi_S$ is necessary to make $Q_S = 0$. With $N_D = 10^{16}\ \mathrm{cm^{-3}}$ the solver gives $\psi_{S,FB} = 1.4$ mV. CHL uses the same definition.

The oxide field follows from $\psi_S$ without iteration.

$$
F_{ox}(\psi_S) = -\frac{Q_S(\psi_S) + Q_{int}}{\varepsilon_0\varepsilon_{ox}}
= \frac{V_G - V_{FB} - (\psi_S - \psi_{S,FB})}{t_{ox}} - \frac{Q_{int}}{\varepsilon_0\varepsilon_{ox}} .
$$

### 4.3 Polarization charge and its compensation

GaN has a spontaneous polarization along $c$, and amorphous Al₂O₃ has none. The step in polarization puts a bound sheet charge $\sigma_{pol} = P_{sp} = -2.9\times10^{-6}\ \mathrm{C/cm^2}$ at a Ga-face interface. In typical Al₂O₃/GaN structures, a positive fixed charge at the interface compensates almost all of $\sigma_{pol}$. The measured flat-band voltages support this, because they are much closer to $\Phi_{MS}$ than an uncompensated charge allows.

The model therefore uses one net quantity,

$$
Q_{int} = \sigma_{pol} + \sigma_{comp} + Q_f ,
$$

with the default $Q_{int} = 0$. This is full compensation.

The compensation does not have to be exact. A residual net charge of $10^{12}\,q\ \mathrm{cm^{-2}}$ shifts $V_{FB}$ by 1.1 V for $t_{ox} = 55$ nm. A measured $V_{FB}$ will set $Q_{int}$ when data are available.

$Q_{int}$ does not change $Q_S(\psi_S)$. At a given $F_{ox}$, a non-zero $Q_{int}$ changes the electron sheet density by $-Q_{int}/q$. For a residual of $10^{12}\ \mathrm{cm^{-2}}$ this is 5–10 % of the sheet density in the Fowler–Nordheim range.

---

## 5. Schrödinger–Poisson solution

### 5.1 Domain and mesh

| Domain | Range | Equation |
|---|---|---|
| Poisson | $0 \le x \le L$ | Poisson for $\psi(x)$ |
| Quantum | $x_B \le x \le L$ | BenDaniel–Duke Schrödinger equation |

The domain limits follow these rules.

- $L = 12\,L_D = 442$ nm. The potential at $L$ is flat in accumulation.
- $x_B < 0$ is in the oxide. It is the oxide node farthest from the interface that meets two conditions. First, $\int_{x_B}^{0}\kappa(x, E_F)\,dx \le 8$ with the parabolic $\kappa$. Second, $U_{ox}(x_B) \ge E_{max} + 0.05$ eV, where $E_{max}$ is the top of the energy window in Section 5.2. The second condition keeps the oxide conduction band out of the closed box, so the eigensolver finds no false oxide states. Section 6.4 explains why the closed boundary at $x_B$ is acceptable.

The interface $x = 0$ is a mesh node. Each mesh cell then contains one material only. The mesh is non-uniform.

- Spacing 0.02 nm in the oxide part (3 nm) and in the first 2 nm of GaN.
- Geometric growth with ratio 1.05 beyond 2 nm.
- Maximum spacing 0.25 nm.

The default mesh has 2045 nodes. Halving all spacings changes $J$ by 1.5 % (Section 10).

### 5.2 BenDaniel–Duke equation and its discretization

For the motion along $x$ with zero in-plane wavevector, the envelope function $\xi_i(x)$ satisfies

$$
-\frac{\hbar^2}{2}\frac{d}{dx}\left(\frac{1}{m(x)}\frac{d\xi_i}{dx}\right) + U(x)\,\xi_i = E_i\,\xi_i ,
$$

with $m(x) = m_z$ in GaN and $m(x) = m_{ox}$ in Al₂O₃. The equation keeps $\xi$ and $\xi'/m$ continuous at the interface.

Let node $j$ have spacings $h_{j-1} = x_j - x_{j-1}$ and $h_j = x_{j+1} - x_j$. Let $m_{j\pm1/2}$ be the mass of the cell on each side and $w_j = (h_{j-1}+h_j)/2$. The box-integration form is

$$
-\frac{\hbar^2}{2}\left[\frac{\xi_{j+1}-\xi_j}{m_{j+1/2}\,h_j} - \frac{\xi_j-\xi_{j-1}}{m_{j-1/2}\,h_{j-1}}\right] + w_j U_j \xi_j = E\, w_j \xi_j .
$$

At the interface node, $U_j$ is the average of $U(0^-)$ and $U(0^+)$, weighted by the two half-cells. The problem $\mathbf{H}\boldsymbol{\xi} = E\,\mathbf{W}\boldsymbol{\xi}$ becomes a standard symmetric tridiagonal problem with $\boldsymbol{\eta} = \mathbf{W}^{1/2}\boldsymbol{\xi}$. A tridiagonal eigensolver that selects an energy window gives all states in the window. The normalization is $\sum_j w_j \xi_{i,j}^2 = 1$.

The boundary conditions are $\xi(x_B) = 0$ and $d\xi/dx = 0$ at $L$.

The energy window runs from the minimum of $U(x)$ to

$$
E_{max} = \min\!\left(E_F + 30\,kT,\ \tfrac{1}{2}\left[U_{ox}(0^-) - E_F\right]\right).
$$

The first limit keeps all states with a non-negligible occupation. The second limit keeps $x_B$ far enough from the interface at the highest fields. The window includes the bound states of the accumulation well and the box-quantized continuum states. An increase of the first limit to $40\,kT$ changes $J$ by less than 0.1 %.

### 5.3 Electron density

Each eigenstate is a 2D subband with a parabolic in-plane dispersion. Its sheet density is

$$
N_i = \frac{g_s g_v\, m_d k T}{2\pi\hbar^2}\,\ln\!\left[1+\exp\!\left(\frac{E_F - E_i}{kT}\right)\right], \qquad g_s = 2,\ g_v = 1 .
$$

The electron density is

$$
n(x) =
\begin{cases}
\displaystyle\sum_i N_i\,|\xi_i(x)|^2, & x_B \le x \le L - d_w, \\[2ex]
N_C\,\mathcal{F}_{1/2}\!\left(\dfrac{E_F - U(x)}{kT}\right), & L - d_w < x \le L .
\end{cases}
$$

$\mathcal{F}_{1/2}$ is the normalized Fermi–Dirac integral of order 1/2. $N_C = 2\left(m_{dos}kT/2\pi\hbar^2\right)^{3/2}$.

The box-quantized continuum states represent the 3D electrons of the bulk. Their summed density agrees with the classical value to 0.01 % in the bulk. Near the Neumann wall at $L$, all box states have a maximum, and the quantum density rises to twice the bulk value within a few nm. This artifact would cancel the quantum depletion at the interface near flat band. The model therefore uses the classical density within $d_w = 30$ nm of the wall, where the potential is flat.

### 5.4 Donors and holes

The donor charge uses the local band edge.

$$
N_D^+(x) = \frac{N_D}{1 + g_D \exp\!\left[\left(E_F - U(x) + E_d\right)/kT\right]} .
$$

Holes are negligible in accumulation and are set to zero.

### 5.5 Poisson equation

$$
\frac{d}{dx}\left(\varepsilon_0\varepsilon_s \frac{d\psi}{dx}\right) = -q\left[N_D^+(x) - n(x)\right], \qquad 0 \le x \le L .
$$

The discretization uses the same box integration as Section 5.2. The boundary conditions are $\psi(0) = \psi_S$ and $\psi(L) = 0$.

The semiconductor charge is

$$
Q_S = q\int_{x_B}^{L}\left[N_D^+(x) - n(x)\right]dx ,
$$

with $N_D^+ = 0$ in the oxide.

### 5.6 Self-consistent loop

The oxide barrier in the Schrödinger equation depends on $F_{ox}$, and $F_{ox}$ depends on $Q_S$. The loop therefore updates the oxide part of $U(x)$ at each iteration.

1. Solve the classical Fermi–Dirac Poisson equation for the given $\psi_S$. Use it as the start potential $\psi^{(0)}$. In a sweep, use the solution at the previous $\psi_S$.
2. Build $U(x)$ in GaN from $\psi^{(k)}$. Build $U_{ox}(x)$ with $F_{ox}^{(k)} = -(Q_S^{(k)} + Q_{int})/(\varepsilon_0\varepsilon_{ox})$.
3. Solve the BenDaniel–Duke problem. Get $E_i^{(k)}$ and $\xi_i^{(k)}$.
4. Solve the Poisson equation by Newton iteration. Use the predictor–corrector density of Trellakis et al. (1997), in which the subband energies follow the local change of potential.

$$
n(x;\psi) = \sum_i |\xi_i^{(k)}(x)|^2\,\frac{m_d kT}{\pi\hbar^2}\ln\!\left[1+\exp\!\left(\frac{E_F - E_i^{(k)} + q\left[\psi(x) - \psi^{(k)}(x)\right]}{kT}\right)\right].
$$

5. Set $\psi^{(k+1)}$ to the Newton result. Return to step 2.
6. Stop when $\max_x|\psi^{(k+1)} - \psi^{(k)}| < 10^{-6}$ V.

The loop converges in 2–5 iterations at each bias point.

### 5.7 Outputs of the solve at each $\psi_S$

- $Q_S(\psi_S)$, $V_G(\psi_S)$ and $F_{ox}(\psi_S)$.
- Subband energies $E_i$, sheet densities $N_i$ and envelope functions $\xi_i(x)$.
- The potential $U(x)$ over the oxide and the semiconductor.

The same sweep also runs with the classical Fermi–Dirac density at all $x$. This second solve is the "classical accumulation layer" reference. The difference between the two solves shows the effect of quantum confinement.

---

## 6. Fowler–Nordheim tunneling current

### 6.1 Classical reference formula

The classical Fowler–Nordheim result in the form of Lenzlinger and Snow (1969) is

$$
J_{FN} = A F_{ox}^2 \exp\!\left(-\frac{B}{F_{ox}}\right),\qquad
A = \frac{q^3}{8\pi h\,\phi_B}\frac{m_0}{m_{ox}},\qquad
B = \frac{4\sqrt{2 m_{ox}}\,\phi_B^{3/2}}{3 q\hbar}.
$$

With $\phi_B = \Delta E_C = 2.1$ eV and $m_{ox} = 0.35\,m_0$, $A = 2.10\times10^{-6}\ \mathrm{A/V^2}$ and $B = 1.23\times10^{8}$ V/cm.

This formula comes from these assumptions.

1. The emitter is a 3D free-electron gas at $T = 0$, as in a metal.
2. All tunneling electrons are near one energy, and $\phi_B$ is the barrier at that energy.
3. The barrier is triangular, and the dispersion in the oxide is parabolic.
4. The transmission is the WKB exponent of that triangle, linearized near $E_F$.

For electrons from a GaN accumulation layer, assumptions 1 and 2 are not correct. The model computes these parts. It uses $J_{FN}$ only as a reference and as a test case (Section 10).

### 6.2 Transmission through the oxide

The model conserves the in-plane wavevector $k_\parallel$ when the electron enters the oxide. An electron in GaN with energy $E_z$ for the motion along $x$ has the in-plane energy $E_\parallel = \hbar^2k_\parallel^2/2m_d$. In the oxide, the Franz two-band dispersion gives the decay constant $\kappa$.

$$
\frac{\hbar^2\kappa^2}{2m_{ox}} = u\left(1 - \frac{u}{E_g^{ox}}\right) + E_\parallel\frac{m_d}{m_{ox}},
\qquad u = U_{ox}(x) - E_z - E_\parallel .
$$

The WKB transmission is

$$
T(E_z, E_\parallel) = \exp\!\left[-2\int_{x_2}^{0}\kappa(x)\,dx\right].
$$

$x_2$ is the exit point where $\kappa = 0$. If the exit point is beyond the gate, then $x_2 = -t_{ox}$ and the barrier is trapezoidal. The same expression then gives direct tunneling.

Two limits check this expression.

- For $E_g^{ox} \to \infty$, it becomes the parabolic form $\hbar^2\kappa^2/2m_{ox} = U_{ox} - E_z - E_\parallel(1 - m_d/m_{ox})$.
- For $E_\parallel = 0$, it becomes the Franz form $\hbar^2\kappa^2/2m_{ox} = u(1 - u/E_g^{ox})$.

In Stage 1 the oxide potential is linear, so $dx = du/(qF_{ox})$. The code computes the integral in $u$ with 64-point Gauss–Legendre quadrature. The substitution $u = u_e + s^2$ removes the square-root behavior at the exit point $u_e$.

The option `kpar=False` makes $T$ depend on $E_z$ only. The option `franz=False` gives the parabolic dispersion. At $F_{ox} = 3.1$ MV/cm the four combinations give these current densities with the quantized accumulation layer.

| Dispersion | In-plane momentum | $J$ (A/cm²) | Relative to the default |
|---|---|---|---|
| Franz | Conserved (default) | $1.97\times10^{-3}$ | 1 |
| Franz | Not conserved | $1.26\times10^{-3}$ | 0.64 |
| Parabolic | Conserved | $3.54\times10^{-4}$ | 0.18 |
| Parabolic | Not conserved | $1.87\times10^{-4}$ | 0.095 |

### 6.3 Background on the Franz dispersion

The WKB integral needs $\kappa(E)$, the imaginary wavevector of an electron in the oxide band gap. The parabolic form assumes that the conduction band stays parabolic into the gap. In a real insulator the imaginary branch connects the conduction band to the valence band. The Franz form is the two-band model with one mass for both bands. $\kappa$ is largest at mid-gap and goes to zero at both band edges. Near the conduction-band edge the parabolic and Franz forms agree. Deeper in the gap the Franz $\kappa$ is smaller, so the transmission is larger.

For a triangular barrier, the ratio of the Franz exponent to the parabolic exponent is as follows.

| $\phi$ | $E_g^{ox} = 6.4$ eV | $E_g^{ox} = 6.7$ eV | $E_g^{ox} = 7.0$ eV |
|---|---|---|---|
| 1.5 eV | 0.926 | 0.930 | 0.933 |
| 2.1 eV | 0.895 | 0.900 | 0.905 |

In the Fowler–Nordheim range the exponent is 15–30. A reduction of 7–10 % therefore increases $J$ by a factor of 3 to 20.

These questions are open for later discussion.

1. **The meaning of $m_{ox}$.** In the Franz form, $m_{ox}$ is the mass at the conduction-band edge. A parabolic fit gives a different "effective" $m_{ox}$. Masses from the two models cannot be exchanged.
2. **The valence-band mass.** The symmetric form uses one mass. A general two-band form uses separate conduction-band and valence-band masses. Data for amorphous ALD Al₂O₃ are limited.
3. **The shape of the FN plot.** The Franz form changes how $T$ depends on energy, and with it the curvature of the FN plot.
4. **The penetration region.** The Schrödinger equation in the oxide uses the parabolic mass. A consistent treatment of the penetration region with the Franz form is a separate question. The penetration region holds 1–2 % of the electrons, so the effect on $E_i$ is small.

### 6.4 Current from quantized states

In accumulation, the electrons at the interface occupy the subbands of Section 5. Each subband electron strikes the oxide barrier at a rate $\nu_i$. At each strike it passes with probability $T$. The net current from subband $i$ is

$$
J_i = q\,\nu_i\,\frac{m_d}{\pi\hbar^2}\int_0^\infty T(E_i, E_\parallel)\left[f(E_i + E_\parallel - E_F) - f(E_i + E_\parallel - E_{F,G})\right]dE_\parallel ,
\qquad J = \sum_i J_i ,
$$

where $f$ is the Fermi function and $E_{F,G} = -qV_G$. The second term is the reverse flow from the gate. In the Fowler–Nordheim range it is negligible. The model keeps it so that $J = 0$ when the two Fermi levels are equal. The integral uses 320 points from 0 to $(E_F - E_i)^+ + 40\,kT$.

The formula is an expression of the quasi-bound-state picture. The escape rate $\nu_i T$ equals $\Gamma_i/\hbar$, where $\Gamma_i$ is the level width. The closed boundary at $x_B$ shifts $E_i$ by an amount of the order of $\Gamma_i$. In the Fowler–Nordheim range $\Gamma_i \ll kT$, so the closed-box energies and the occupation of Section 5.3 are valid. The approach is that of Lo, Buchanan, Taur et al. (1999) for inversion layers in Si.

### 6.5 Impact frequency

The model uses the semiclassical impact frequency. It is the inverse of the classical round-trip time between the interface and the turning point $x_t$ in GaN.

$$
\nu_i = \left[\,2\int_0^{x_{t,i}} \sqrt{\frac{m_z}{2\left[E_i - U(x)\right]}}\;dx\right]^{-1},\qquad U(x_{t,i}) = E_i .
$$

For a box-quantized continuum state, the turning point is the Neumann wall, $x_t = L$. In each mesh cell $U$ is linear, so the cell integral is exact, including the cell with the turning point. For the ground subband at 2–4 MV/cm, $\nu_0 = 6\times10^{13}$ – $9\times10^{13}\ \mathrm{s^{-1}}$.

### 6.6 Continuum states and the classical reference

For box-quantized continuum states, $\nu_i \approx v_i/2L$ and the state spacing is $\Delta E \approx \pi\hbar v_i/L$. The sum in Section 6.4 then approaches the Tsu–Esaki integral.

$$
J_{3D} = \frac{q\, m_d}{2\pi^2\hbar^3}\int dE_z\int_0^\infty dE_\parallel\, T(E_z, E_\parallel)\left[f(E_z + E_\parallel - E_F) - f(E_z + E_\parallel - E_{F,G})\right].
$$

Thus one formula covers bound and continuum states.

The classical reference current uses $J_{3D}$ with the classical Fermi–Dirac potential. Its lower limit of integration is $E_z = U(0^+)$ and its upper limit is $E_F + 40\,kT$. This is the classical semiconductor-emitter model.

---

## 7. How quantum confinement changes the Fowler–Nordheim calculation

Figure 1 shows the result. The table gives the solver values at three oxide fields.

| $F_{ox}$ (MV/cm) | 2 | 3 | 4 |
|---|---|---|---|
| Sheet density $N_s$ (cm⁻²) | $9.9\times10^{12}$ | $1.5\times10^{13}$ | $2.0\times10^{13}$ |
| $\psi_S$, quantized (V) | 0.552 | 0.686 | 0.806 |
| $\psi_S$, classical (V) | 0.455 | 0.579 | 0.695 |
| $E_F - E_C(0)$, quantized (eV) | 0.41 | 0.55 | 0.67 |
| $E_F - E_C(0)$, classical (eV) | 0.32 | 0.44 | 0.55 |
| $E_0 - E_C(0)$ (eV) | 0.31 | 0.39 | 0.46 |
| Share of electrons in the ground subband | 0.86 | 0.86 | 0.85 |
| Share of $J$ from the ground subband | 0.20 | 0.52 | 0.63 |
| Barrier at $E_F$, $\Delta E_C - [E_F - E_C(0)]$, quantized (eV) | 1.69 | 1.55 | 1.44 |
| $J$, quantized (A/cm²) | $4.9\times10^{-11}$ | $5.8\times10^{-4}$ | 2.5 |
| $J$, classical (A/cm²) | $1.9\times10^{-12}$ | $4.9\times10^{-5}$ | 0.35 |
| $J_{FN}$ with $\phi_B = \Delta E_C$ (A/cm²) | $1.7\times10^{-20}$ | $3.0\times10^{-11}$ | $1.5\times10^{-6}$ |

The list below explains each effect and its direction.

**7.1 The energy of the tunneling electrons.** In accumulation the GaN surface is degenerate. The Fermi level is 0.4–0.7 eV above the interface band edge. The electrons near $E_F$ therefore see a barrier of 1.4–1.7 eV, not 2.1 eV. This is the reason that both models are 5 to 10 orders of magnitude above $J_{FN}$ with $\phi_B = \Delta E_C$. This effect is present in the classical model also. It comes from the low density of states of GaN.

**7.2 Confinement raises the electron energies further.** In the quantum model there are no states below the ground subband, which is 0.31–0.46 eV above $E_C(0)$. The 2D density of states then fixes $E_F - E_0$. For one subband, $E_F - E_0 = \pi\hbar^2 N_s/m_d$. At the same $N_s$, $E_F - E_C(0)$ is 0.09–0.12 eV larger than in the classical model. The barrier at $E_F$ is lower by this amount. This is the main reason that the quantized current is 7–26 times the classical current at the same $F_{ox}$.

**7.3 The effective barrier changes with field.** Each subband sees its own barrier. As $F_{ox}$ increases, $N_s$ increases, and the occupied energies move up relative to $U_{ox}(0^-)$. The barrier at $E_F$ decreases from 1.69 eV to 1.44 eV between 2 and 4 MV/cm. A plot of $\ln(J/F_{ox}^2)$ against $1/F_{ox}$ is therefore curved. A barrier that is extracted from its slope is smaller than $\Delta E_C$. A planned output of the simulator will report the extracted barrier, so that we can compare it with reported values on the same basis.

**7.4 The supply rate.** A 3D emitter supplies electrons through the incident flux of a continuum. A confined electron strikes the barrier at the discrete rate $\nu_i$, which depends on the well shape. The current is a sum of $J_i$ over the subbands. At low field the higher subbands and the continuum carry most of the current. At 4 MV/cm the ground subband carries 63 %.

**7.5 The oxide field at a given gate voltage.** The quantum model needs 0.10–0.11 V more band bending than the classical model for the same $N_s$. At a given $V_G$, energy conservation then gives a smaller $|Q_S|$ and a smaller $F_{ox}$. This effect reduces $J$ at a given $V_G$. It does not change $J$ at a given $F_{ox}$.

**7.6 The nominal field.** Measured data are often plotted against $(V_G - V_{FB})/t_{ox}$. Section 4.2 shows that this nominal field is larger than $F_{ox}$ by $(\psi_S - \psi_{S,FB})/t_{ox}$. At 3 MV/cm this difference is 0.12 MV/cm. The quantized curve rises 3.6 decades per MV/cm between 3 and 4 MV/cm. Thus the nominal field moves the curve by approximately 0.45 decade, which is a factor of 2.8.

**7.7 Penetration of the wavefunction into the oxide.** The finite barrier lets $\xi_i$ enter the oxide. The subband energies are then lower than for a hard wall. 0.8–1.6 % of the electrons are in the oxide at 2–4 MV/cm.

**7.8 The in-plane momentum.** With $m_d < m_{ox}$, conservation of $k_\parallel$ lowers the barrier for electrons with in-plane energy by $E_\parallel(1 - m_d/m_{ox}) = 0.43\,E_\parallel$. This raises $J$ by a factor of 1.6 (Section 6.2).

**7.9 What does not change.** GaN has a single isotropic Γ valley. There is no valley splitting and no choice between valley masses, as in Si.

**Caution.** $E_F - E_C(0)$ reaches 0.67 eV at 4 MV/cm. At these energies the non-parabolicity of the GaN conduction band is not negligible. A non-parabolic band has a larger density of states, which lowers $E_F - E_C(0)$ at a given $N_s$. It is the first candidate for a Stage 1 refinement.

---

## 8. Series resistance

### 8.1 Model

The voltage across the MOS stack is the applied voltage less the drop in the series path. In a vertical device the current crosses the gate area and flows down to the back contact, so the drop is a product of $J$ and a specific resistance.

$$
V_G = V_{app} - J\,r_S, \qquad
r_S = \rho_{epi}\,t_{epi} + \rho_{sub}\,t_{sub} + \rho_c, \qquad
\rho_{epi} = \frac{1}{qN_D\mu_n} = 0.62\ \Omega\,\mathrm{cm}.
$$

With the values in Section 3.2, $r_S = 6.2\times10^{-4} + 8.7\times10^{-4} + 1\times10^{-4} = 1.6\times10^{-3}$ Ω·cm². The current spreads out below the gate edge, so $\rho\,t$ is an upper limit for each layer.

Because $\psi_S$ is the sweep variable, $V_{app}$ follows directly from each point.

$$
V_{app}(\psi_S) = V_G(\psi_S) + J(\psi_S)\,r_S .
$$

No iteration is necessary.

### 8.2 Size of the effect

The drop $J r_S$ reaches 10 mV at 6.3 A/cm² and 0.1 V at 63 A/cm². Between 3 and 4 MV/cm, one decade of current needs 0.28 MV/cm, which is 1.5 V across 55 nm. Thus $R_S$ is negligible below approximately 10 A/cm².


$R_S$ does not change $J$ against the computed $F_{ox}$. It changes $J$ against $V_{app}$ and against any field that is calculated from $V_{app}$.

### 8.3 Displacement current in a voltage ramp

A ramped $J$–$V$ measurement also contains the displacement current $C\,dV/dt$. It sets a floor on the measured current. For $C_{ox} = 145$ nF/cm² and a ramp of 1 V/s, the floor is $1.4\times10^{-7}$ A/cm².

---

## 9. Bias sweep, outputs and figures

### 9.1 Procedure

`mosleak.sweep` does these steps.

1. Calculate $\zeta$ from bulk neutrality with Fermi–Dirac statistics and donor ionization.
2. Step $\psi_S$ from −0.05 V in steps of 0.01 V. Use the previous solution as the start.
3. At each $\psi_S$, do the self-consistent solve of Section 5 and calculate $V_G$, $F_{ox}$ and $J$.
4. Stop when $F_{ox} > 9$ MV/cm or $J > 10^3$ A/cm².
5. Find $\psi_{S,FB}$ from $Q_S(\psi_S) = 0$ with a root solver. Calculate $V_{FB}$.
6. Calculate $V_{app} = V_G + J r_S$ and the nominal field $(V_G - V_{FB})/t_{ox}$.

The same procedure with `quantum=False` gives the classical reference. A full quantum sweep takes approximately 3 min.

### 9.2 Figures

The figures are for publication. These rules apply to all of them.

- Single-column width (3.37 in), 8 pt sans-serif text, vector PDF and SVG, and PNG at 600 dpi.
- Each curve has its own line style as well as its own color, so it can be identified in grayscale and with color-vision deficiency.
- Labels name physical quantities with units. A legend identifies the curves in plain words. There are no annotations that need the context of this document.
- Each figure has a caption file with the parameters, and a CSV file with the plotted data.

| Figure | Script | Content |
|---|---|---|
| 1 | `scripts/model/fig01_JE.py` | $J$ against $F_{ox}$ for the quantized and the classical accumulation layer, and the Lenzlinger–Snow formula with $\phi_B = \Delta E_C$ |
| 2 | `scripts/model/fig02_band_diagram.py` | Band diagram at $F_{ox}$ = 4 MV/cm. (a) The full stack. (b) The interface region with the occupied subbands, $|\psi|^2$, the barrier at $E_F$ and the tunneling path. |

Figures 3–11 analyze measured data. `figures/README.md` lists all figures with their scripts, and `docs/measurements/measurement_comparison.md` describes the analysis. `scripts/model/calc_temperature.py` calculates the current at 300, 350 and 400 K.

Candidates for later figures are listed below. `docs/TODO.md` tracks them.

- The FN plot, $\ln(J/F_{ox}^2)$ against $1/F_{ox}$, with the extracted barrier.
- $J$ against $V_{app}$, with the effect of the nominal field and of $R_S$.
- Share of $J$ from each subband against $F_{ox}$.
- Sensitivity of $J$ to $\Delta E_C$ and $m_{ox}$ over their literature ranges.

---

## 10. Validation

`python3 -m pytest -q tests` runs the implemented checks.

| Check | Pass condition | Status |
|---|---|---|
| Fermi–Dirac integral | Non-degenerate limit and second-order Sommerfeld limit to $10^{-6}$ | Passes |
| Hard-wall well in constant field | $E_0$ – $E_2$ agree with the Airy-function zeros to 0.1 %. This is a numerical test only. The simulator does not use this approximation. | Passes |
| WKB integral | For a triangular parabolic barrier, the exponent equals $B/F_{ox}$ to $10^{-6}$ | Passes |
| Franz limits | $E_g^{ox} \to \infty$ gives the parabolic result. The exponent ratio at $\phi = 2.1$ eV, $E_g^{ox} = 6.7$ eV is 0.900. | Passes |
| Lenzlinger–Snow limit | Free-electron emitter, 1D transmission, parabolic barrier, 20 K. The ratio to $J_{FN}$ is 0.994 at 2 MV/cm and decreases slowly with field, as the linearization in the formula predicts. | Passes |
| Detailed balance | $J = 0$ when the two Fermi levels are equal | Passes |
| Gauss's law | $\varepsilon_0\varepsilon_s F_s(0^+)$ equals $-(Q_S - Q_{ox})$ to 0.2 % | Passes |
| Neutral bulk | $\psi$ and $n - N_D^+$ go to zero near $L$ | Passes |
| Flat band | $0 < \psi_{S,FB} < 5$ mV | Passes |
| Depletion | Quantum $Q_S$ agrees with classical $Q_S$ to 5 % at $\psi_S = -0.03$ V | Passes |
| Mesh convergence | Half spacing changes $E_0$ by less than 0.1 meV and $J$ by less than 3 % | Passes (1.5 %) |
| Escape rate | $\hbar\nu_iT$ against $\Gamma_i$ from a transfer-matrix quasi-bound state | Planned |
| WKB prefactor | Transfer-matrix $T(E)$ against WKB $T(E)$ through the same barrier | Planned |
| CHL consistency | $Q_S(\psi_S)$ against the CHL SP-FD tables with matching parameters | Planned |

---

## 11. Image-force barrier lowering (on hold)

This effect is not in the equations. This section records the physics and the open questions for a later discussion.

### 11.1 The image term

An electron in the oxide polarizes the materials around it. A classical image charge describes this polarization. Near the GaN interface the image term is

$$
U_{im}(x) = -\frac{q^2}{16\pi\varepsilon_0\varepsilon_i\,|x|}\,K_S,\qquad K_S = \frac{\varepsilon_{s,i} - \varepsilon_i}{\varepsilon_{s,i} + \varepsilon_i}.
$$

$\varepsilon_i$ is the oxide permittivity that applies to the moving electron. $\varepsilon_{s,i}$ is the matching GaN value. The image term rounds the top of the barrier and lowers it. For one interface and a uniform field the lowering is

$$
\Delta\phi = \sqrt{\frac{K_S\, q^3 F_{ox}}{4\pi\varepsilon_0\varepsilon_i}} .
$$

| Permittivities | $K_S$ | $\Delta\phi$ at 4 MV/cm | $\Delta\phi$ at 8 MV/cm |
|---|---|---|---|
| Optical ($\varepsilon_i = 3.1$, $\varepsilon_{s,i} = 5.35$) | 0.27 | 0.22 eV | 0.31 eV |
| Static ($\varepsilon_i = 9.0$, $\varepsilon_{s,i} = 9.5$) | 0.03 | 0.04 eV | 0.06 eV |

The gate image does not matter for injection from the GaN. At 2–4 MV/cm the electron leaves the barrier 4–9 nm from the GaN interface, which is more than 45 nm from the gate.

### 11.2 Why the optical permittivity is often used

The polarization of a dielectric has two parts.

1. The electron clouds of the atoms shift. This part responds in less than 1 fs. Alone, it gives the optical permittivity $\varepsilon_\infty$.
2. The ions move. This part responds on the time scale of the polar lattice vibrations. It adds to the first part and gives the static permittivity.

The image charge reaches its static value only if the ions have time to move while the electron is near a given position. The relevant comparison is between two times.

- The traversal time of the barrier, $\tau = \int m_{ox}\,dx/\hbar\kappa$. For barriers of 1.5–2.1 eV at 4–8 MV/cm, $\tau$ is 3–7 fs.
- The period of the longitudinal optical phonons. It is approximately 45 fs in GaN (92 meV) and approximately 40 fs in Al₂O₃ (approximately 100 meV).

The electron crosses the barrier in approximately one tenth of a phonon period. The ions cannot follow it, so only the electronic polarization acts. This argument supports $\varepsilon_\infty$ for the electron under the barrier.

The argument has limits. An electron that is bound in a GaN subband stays there for a long time, so its image interaction in GaN uses static values. The phonon spectrum of amorphous Al₂O₃ is broad. Some authors therefore use an intermediate permittivity, or a frequency-dependent image potential.

### 11.3 Open questions

1. Which permittivity applies, as above.
2. The classical image potential is infinite at $x = 0$. A model must cut it off or treat it quantum mechanically, and the result depends on the cut-off.
3. An electron in GaN is near a material with a lower permittivity. Its image term is repulsive and raises $E_i$. A consistent model includes the image term on both sides.
4. A fit of $\Delta E_C$ and $m_{ox}$ without image force partly absorbs the image lowering. Values from such fits are not transferable to a model with image force.

In the framework, image force adds $U_{im}(x)$ to $U_{ox}(x)$. The WKB integral would then use the mesh instead of the linear substitution of Section 6.2.

---

## 12. Entry points for Stage 3

| Effect | Where it enters |
|---|---|
| Interface states $D_{it}(E)$ | A charge $Q_{it}(\psi_S)$ adds to $Q_{int}$ in Gauss's law (Section 4.1). The term $\Delta V_{IT} = -Q_{it}/C_{ox}$ adds to energy conservation, as in CHL. Interface states can also be tunneling sources. |
| Border traps | Trapped charge in the oxide makes $F_{ox}$ non-uniform. The Poisson equation then extends into the oxide. Trap-assisted tunneling adds a current path through trap levels. Charge capture and emission make the $J$–$V$ curve depend on time and sweep direction. |
| GaOₓ interlayer | The oxide becomes a two-layer stack. Each layer has its own $\varepsilon$, $\Delta E_C$, $m$ and $E_g$. $U_{ox}(x)$ becomes piecewise linear, and the WKB integral runs over both layers. The BenDaniel–Duke mesh includes the interlayer. Defects in the interlayer add trap-assisted paths. |

---

## 13. Stage 1 assumptions

1. The GaN is in thermal equilibrium with one Fermi level. The tunneling current is too small to disturb the subband occupation. At $10^3$ A/cm² the escape rate per electron is still more than three orders of magnitude below $\nu_0$.
2. The oxide has no bulk charge, no traps and no interlayer.
3. The net fixed interface charge is zero. The polarization charge is fully compensated.
4. The GaN conduction band is parabolic with one isotropic Γ valley.
5. Tunneling is elastic and conserves $k_\parallel$.
6. The WKB approximation is valid. The planned transfer-matrix check will test this.
7. The Al₂O₃ dispersion is the symmetric Franz form. No image force is included.
8. Holes are absent.
9. The series resistance is a constant specific resistance of the vertical path.
10. All material parameters are the typical literature values of Section 3.

---

## 14. Open items

`docs/TODO.md` holds the full list, with every assumption that needs a check.

1. The substrate thickness and mobility, and the back-contact resistance. These set $r_S$. See `docs/TODO.md`.
2. The Franz dispersion, for a later discussion (Section 6.3).
3. Conservation of the in-plane momentum, for a later discussion (Section 7.8).
4. Image force, on hold (Section 11).
5. The non-parabolicity of the GaN conduction band (Section 7, caution).
6. The value of $Q_{int}$ from a measured $V_{FB}$.
7. Literature sources for each value in Section 3.1.

---

## 15. Code map

| Module | Content | Sections |
|---|---|---|
| `mosleak/params.py` | Constants, parameters, derived values ($\zeta$, $N_C$, $C_{ox}$, $\Phi_{MS}$, $r_S$) | 3 |
| `mosleak/fermi.py` | Fermi–Dirac integrals of order 1/2 and −1/2 | 5.3 |
| `mosleak/sp.py` | Mesh, BenDaniel–Duke eigensolver, Poisson Newton solver, self-consistent loop | 4, 5 |
| `mosleak/tunneling.py` | Franz and parabolic WKB exponent, impact frequency, subband and 3D currents, Lenzlinger–Snow formula | 6 |
| `mosleak/sweep.py` | Bias sweep, flat band, $V_{app}$, nominal field | 8, 9 |
| `scripts/model/fig01_JE.py`, `scripts/model/fig02_band_diagram.py` | Figures 1 and 2 | 9.2 |
| `scripts/model/calc_temperature.py` | Current at 300, 350 and 400 K | — |
| `scripts/measured/` | Figures 3–11 (measured data, see `docs/measurements/measurement_comparison.md` and `figures/README.md`) | — |
| `scripts/pubstyle.py` | Shared figure style | 9.2 |
| `tests/test_validation.py` | Validation checks | 10 |

---

## References

1. R. H. Fowler and L. Nordheim, Proc. R. Soc. Lond. A **119**, 173 (1928).
2. M. Lenzlinger and E. H. Snow, J. Appl. Phys. **40**, 278 (1969).
3. D. J. BenDaniel and C. B. Duke, Phys. Rev. **152**, 683 (1966).
4. F. Stern, Phys. Rev. B **5**, 4891 (1972).
5. A. Trellakis, A. T. Galick, A. Pacelli and U. Ravaioli, J. Appl. Phys. **81**, 7880 (1997).
6. R. Tsu and L. Esaki, Appl. Phys. Lett. **22**, 562 (1973).
7. S.-H. Lo, D. A. Buchanan, Y. Taur et al., IBM J. Res. Dev. **43**, 327 (1999).
8. W. Franz, in *Handbuch der Physik*, Vol. 17 (Springer, Berlin, 1956).
9. F. Bernardini, V. Fiorentini and D. Vanderbilt, Phys. Rev. B **56**, R10024 (1997).
10. I. Vurgaftman and J. R. Meyer, J. Appl. Phys. **94**, 3675 (2003).
11. A. S. Barker and M. Ilegems, Phys. Rev. B **7**, 743 (1973).
12. S. M. Sze and K. K. Ng, *Physics of Semiconductor Devices*, 3rd ed. (Wiley, 2007).
13. M. Büttiker and R. Landauer, Phys. Rev. Lett. **49**, 1739 (1982).
14. B. D. Rummel, S. Dhar and R. J. Kaplar, J. Appl. Phys. **139**, 185708 (2026).
