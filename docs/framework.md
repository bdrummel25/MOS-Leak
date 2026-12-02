# MOS-Leak mathematical framework

**Structure.** Metal / ALD Al₂O₃ / n-GaN (0001), Ga-face, Si-doped to $N_D = 10^{16}\ \mathrm{cm^{-3}}$.
**Output.** Gate leakage current density $J$ as a function of the oxide field $F_{ox}$ and of the applied gate voltage $V_{app}$.
**Version.** 0.1 (2026-12-02). This version covers Fowler–Nordheim tunneling with a self-consistent Schrödinger–Poisson solution of the GaN charge.

---

## 1. Scope and stages

The simulator is built in stages. Each stage adds terms to the same equations, so earlier results stay valid as limits of later ones.

| Stage | Content | Status |
|---|---|---|
| 1 | Self-consistent Schrödinger–Poisson solution in GaN on a non-uniform mesh. Fowler–Nordheim tunneling from the quantized accumulation layer. Lumped series resistance. | This document |
| 2 | Image-force barrier lowering. Franz two-band dispersion in Al₂O₃. | Background in Section 11. Not in the equations yet. |
| 3 | Interface states, border traps, defective GaOₓ interlayer. | Entry points in Section 12. |

Stage 1 is "ideal" in these ways. The oxide has no bulk charge and no traps. The interface has no states. The net fixed interface charge is zero by default. Electrons tunnel elastically.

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
| Gate metal | $x < -t_{ox}$ | Ni (assumed) |
| Oxide | $-t_{ox} \le x \le 0$ | ALD Al₂O₃ |
| Semiconductor | $0 \le x \le L$ | n-GaN, $N_D = 10^{16}\ \mathrm{cm^{-3}}$ |
| Back contact | $x = L$ | Ohmic, through the series resistance $R_S$ |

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
- $F_{ox} > 0$ means that the field points from the gate to the GaN. Then the oxide band edge decreases toward the gate, and electrons tunnel from GaN into the oxide. This document calls this direction substrate injection.
- $Q_S$ is the total semiconductor charge per unit area. It is negative in accumulation.
- $J > 0$ means that electrons flow from GaN to the gate. Conventional current then flows from the gate terminal into the device.

---

## 3. Parameters

All material values are assumptions for this stage. Each value needs a literature check before we compare with measurement. The "range" column shows the spread that we expect in the literature. The sensitivity runs will use these ranges.

### 3.1 Material parameters

| Symbol | Quantity | Value | Range | Used in | Note |
|---|---|---|---|---|---|
| $\Delta E_C$ | Al₂O₃/GaN conduction-band offset | 2.1 eV | 1.6 – 2.5 eV | Barrier, Schrödinger | Depends on deposition, anneal and method. This value has the largest effect on $J$. |
| $m_{ox}$ | Electron tunneling mass in Al₂O₃ | 0.35 $m_0$ | 0.2 – 0.45 $m_0$ | WKB, Schrödinger in oxide | Fit parameter in most reports. The same value as in CHL `fig03d`. |
| $E_g^{ox}$ | Al₂O₃ band gap (amorphous ALD) | 6.7 eV | 6.4 – 7.0 eV | Franz dispersion (Stage 2) | Not used in Stage 1. |
| $\varepsilon_{ox}$ | Al₂O₃ static relative permittivity | 9.0 | 7.5 – 9.5 | Poisson, $C_{ox}$ | |
| $\varepsilon_{ox,\infty}$ | Al₂O₃ optical relative permittivity | 3.1 | 2.7 – 3.1 | Image force (Stage 2) | $n^2$ with $n = 1.65$ – $1.76$. Not used in Stage 1. |
| $E_g$ | GaN band gap, 300 K | 3.42 eV | 3.39 – 3.44 eV | Holes, $V_{FB}$ check | |
| $\chi_s$ | GaN electron affinity | 4.1 eV | 3.6 – 4.3 eV | $V_{FB}$ | Depends on surface preparation. |
| $\varepsilon_s$ | GaN static relative permittivity | 9.5 | 8.9 – 10.4 | Poisson | The 1D Poisson equation uses the component along $c$. Reports for that component range from 9.5 to 10.4. |
| $\varepsilon_{s,\infty}$ | GaN optical relative permittivity | 5.35 | 5.2 – 5.4 | Image force (Stage 2) | Not used in Stage 1. |
| $m_z$ | GaN electron mass along $c$ (confinement mass) | 0.20 $m_0$ | 0.19 – 0.22 $m_0$ | Schrödinger, impact frequency | GaN has one isotropic Γ valley, $g_v = 1$. |
| $m_d$ | GaN in-plane mass (2D density-of-states mass) | 0.20 $m_0$ | 0.20 – 0.23 $m_0$ | 2D density of states | |
| $m_{dos}$ | GaN 3D density-of-states mass | $(m_d^2 m_z)^{1/3}$ = 0.20 $m_0$ | | $N_C$ | |
| $\alpha_{np}$ | GaN conduction-band non-parabolicity | 0 (parabolic) | 0.19 – 0.37 eV⁻¹ | Later option | Matters when $E_F - E_C(0)$ approaches 0.5 eV. |
| $E_d$ | Si donor ionization energy in GaN | 17 meV | 12 – 30 meV | Donor ionization | |
| $g_D$ | Donor degeneracy factor | 2 | | Donor ionization | |
| $P_{sp}$ | GaN spontaneous polarization | −0.029 C/m² | −0.029 to −0.034 | Interface charge | Bernardini, Fiorentini and Vanderbilt (1997). |
| $\mu_n$ | GaN electron mobility at $10^{16}\ \mathrm{cm^{-3}}$ | 1000 cm²/(V·s) | 500 – 1200 | $R_S$ estimate | |
| $\Phi_M$ | Gate work function (Ni) | 5.15 eV | 5.0 – 5.35 eV | $V_{FB}$, gate barrier | Ideal Schottky–Mott alignment. |

### 3.2 Structure and operating parameters

| Symbol | Quantity | Value | Note |
|---|---|---|---|
| $t_{ox}$ | Oxide thickness | 20 nm | Input |
| $A$ | Gate area | $7.85\times10^{-5}\ \mathrm{cm^2}$ | 100 µm diameter, input |
| $T$ | Temperature | 300 K | Input |
| $R_S$ | Lumped series resistance | 10 – 100 Ω | Input. See Section 8. |
| $Q_{int}$ | Net fixed interface charge | 0 | See Section 4.3. |

### 3.3 Derived values with the defaults

| Quantity | Value |
|---|---|
| $C_{ox} = \varepsilon_0\varepsilon_{ox}/t_{ox}$ | 398 nF/cm² |
| $N_C$ (300 K) | $2.24\times10^{18}\ \mathrm{cm^{-3}}$ |
| $\zeta = E_C - E_F$ in the bulk (Fermi–Dirac, donor ionization included) | 0.140 eV |
| Donor ionized fraction in the bulk | 0.983 |
| Debye length $L_D$ | 36.8 nm |
| $\Phi_{MS} = \Phi_M - \chi_s - \zeta$ | 0.91 V |
| Gate-side barrier $\Phi_M - \chi_{ox}$, with $\chi_{ox} = \chi_s - \Delta E_C$ | 3.15 eV |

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

The wavefunction tail puts a small electron charge inside the oxide. The model counts this charge in $Q_S$. The resulting error in the oxide potential is of the order $Q_{pen}\,d_{pen}/(\varepsilon_0\varepsilon_{ox})$. For a penetration depth $d_{pen}$ of approximately 0.2 nm, this error is below 1 mV when less than 1 % of the electrons are in the oxide.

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

In a classical model with uniform doping, $\psi_{S,FB} = 0$. In the quantum model it is not zero. The wavefunction goes to almost zero at the interface, so the electron density near the wall is reduced even at zero band bending. A small positive $\psi_S$ is necessary to make $Q_S = 0$. CHL uses the same definition.

The oxide field follows from $\psi_S$ without iteration.

$$
F_{ox}(\psi_S) = -\frac{Q_S(\psi_S) + Q_{int}}{\varepsilon_0\varepsilon_{ox}}
= \frac{V_G - V_{FB} - (\psi_S - \psi_{S,FB})}{t_{ox}} - \frac{Q_{int}}{\varepsilon_0\varepsilon_{ox}} .
$$

### 4.3 Polarization charge at the Ga-face surface

GaN has a spontaneous polarization along $c$. Al₂O₃ is amorphous and has none. The step in polarization puts a bound sheet charge at the interface. For a Ga-face surface this charge is negative.

$$
\sigma_{pol} = P_{sp} = -2.9\times10^{-6}\ \mathrm{C/cm^2} \quad (-1.8\times10^{13}\,q\ \mathrm{cm^{-2}}).
$$

Reports on Al₂O₃/GaN show flat-band shifts that are much smaller than $-\sigma_{pol}/C_{ox}$. The usual explanation is a positive fixed interface charge that compensates most of $\sigma_{pol}$. The model therefore uses

$$
Q_{int} = \sigma_{pol} + \sigma_{comp} + Q_f ,
$$

with a default of $Q_{int} = 0$. This default has a large effect. An uncompensated $\sigma_{pol}$ gives $F_{ox} = 3.6$ MV/cm at flat band and shifts $V_{FB}$ by +7.3 V for $t_{ox} = 20$ nm. A measured $V_{FB}$ will be used to set $Q_{int}$ when data are available.

$Q_{int}$ does not change $Q_S(\psi_S)$. It changes $F_{ox}$ and $V_G$ at a given $\psi_S$. Thus at a given $F_{ox}$, a non-zero $Q_{int}$ changes the electron sheet density. The $J$–$F_{ox}$ curve then also changes.

---

## 5. Schrödinger–Poisson solution

### 5.1 Domain and mesh

The model uses two overlapping domains on one mesh.

| Domain | Range | Equation |
|---|---|---|
| Poisson | $0 \le x \le L$ | Poisson for $\psi(x)$ |
| Quantum | $x_B \le x \le x_Q$ | BenDaniel–Duke Schrödinger equation |
| Classical | $x_Q < x \le L$ | Fermi–Dirac density from $U(x)$ |

Rules for the domain limits are as follows.

- $L$ is the larger of $10\,L_D$ and $W(\psi_S) + 5\,L_D$. $W$ is the depletion width for negative $\psi_S$.
- $x_Q$ is $x_n + 5\,L_D$. $x_n$ is the position where $|\psi| < 0.1\,kT/q$ in the classical start solution. The value is fixed during the self-consistent loop.
- $x_B < 0$ is in the oxide. Of two candidate points, $x_B$ is the one nearer to the interface. The first is the depth where $\int_{x_B}^{0}\kappa(x, E_F)\,dx = 8$. The second is the classical exit point for the energy $E_{max}$ of Section 5.2. The second condition keeps the oxide conduction band out of the closed box, so the eigensolver finds no false oxide states. Section 6.3 explains why the closed boundary at $x_B$ is acceptable.

The interface $x = 0$ is a mesh node. Each mesh cell then contains one material only. The mesh is non-uniform.

- Spacing $h \le 0.02$ nm within 2 nm of the interface, on both sides.
- Geometric growth with ratio $\le 1.05$ away from the interface.
- Spacing $\le 0.5$ nm up to $x_Q$ and $\le L_D/10$ beyond $x_Q$.

Mesh convergence is part of the validation (Section 10).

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

This is a generalized eigenproblem $\mathbf{H}\boldsymbol{\xi} = E\,\mathbf{W}\boldsymbol{\xi}$. $\mathbf{H}$ is symmetric and tridiagonal, and $\mathbf{W} = \mathrm{diag}(w_j)$. The substitution $\boldsymbol{\eta} = \mathbf{W}^{1/2}\boldsymbol{\xi}$ gives a standard symmetric tridiagonal problem. A tridiagonal eigensolver that selects an energy window gives all states up to $E_{max}$ at low cost. The normalization is $\sum_j w_j \xi_{i,j}^2 = 1$.

The boundary conditions are as follows.

- $\xi(x_B) = 0$ in the oxide.
- $d\xi/dx = 0$ at $x_Q$. This Neumann condition prevents an artificial depletion of electrons at $x_Q$.

The energy window is $E_{max} = E_F + 15\,kT$. All eigenstates below $E_{max}$ are kept. This includes the bound states of the accumulation well and the box-quantized continuum states above $U(x_Q)$.

### 5.3 Electron density

Each eigenstate is a 2D subband with a parabolic in-plane dispersion. Its sheet density is

$$
N_i = \frac{g_s g_v\, m_d k T}{2\pi\hbar^2}\,\ln\!\left[1+\exp\!\left(\frac{E_F - E_i}{kT}\right)\right], \qquad g_s = 2,\ g_v = 1 .
$$

The electron density is

$$
n(x) =
\begin{cases}
\displaystyle\sum_i N_i\,|\xi_i(x)|^2, & x_B \le x \le x_Q, \\[2ex]
N_C\,\mathcal{F}_{1/2}\!\left(\dfrac{E_F - U(x)}{kT}\right), & x_Q < x \le L .
\end{cases}
$$

$\mathcal{F}_{1/2}$ is the normalized Fermi–Dirac integral of order 1/2. $N_C = 2\left(m_{dos}kT/2\pi\hbar^2\right)^{3/2}$.

The continuum states in the box represent the 3D electrons of the bulk. In the limit of a long box, their summed density approaches the classical Fermi–Dirac value. The density is then continuous at $x_Q$ to within the residual oscillation of $|\xi_i|^2$.

### 5.4 Donors and holes

The donor charge uses the local band edge.

$$
N_D^+(x) = \frac{N_D}{1 + g_D \exp\!\left[\left(E_F - U(x) + E_d\right)/kT\right]} .
$$

Holes are set to zero. In GaN at 300 K the thermal generation of holes is negligible on any measurement time. Under negative bias the GaN surface goes into deep depletion and does not invert. Section 6.7 discusses this condition.

### 5.5 Poisson equation

$$
\frac{d}{dx}\left(\varepsilon_0\varepsilon_s \frac{d\psi}{dx}\right) = -q\left[N_D^+(x) - n(x)\right], \qquad 0 \le x \le L .
$$

The discretization uses the same box integration as Section 5.2. The boundary conditions are $\psi(0) = \psi_S$ and $\psi(L) = 0$. The charge in the oxide penetration region $x_B \le x < 0$ is added to $Q_S$ as described in Section 4.1.

The semiconductor charge is

$$
Q_S = q\int_{x_B}^{L}\left[N_D^+(x) - n(x)\right]dx ,
$$

with $N_D^+ = 0$ in the oxide. As a check, $Q_S$ must agree with $-\varepsilon_0\varepsilon_s F_s(0^+)$ to within the solver tolerance.

### 5.6 Self-consistent loop

The oxide barrier in the Schrödinger equation depends on $F_{ox}$. $F_{ox}$ depends on $Q_S$. The loop therefore updates the oxide part of $U(x)$ at each iteration.

1. Solve the classical Fermi–Dirac Poisson equation for the given $\psi_S$. Use it as the start potential $\psi^{(0)}$.
2. Build $U(x)$ in GaN from $\psi^{(k)}$. Build $U_{ox}(x)$ with $F_{ox}^{(k)} = -(Q_S^{(k)} + Q_{int})/(\varepsilon_0\varepsilon_{ox})$.
3. Solve the BenDaniel–Duke problem. Get $E_i^{(k)}$ and $\xi_i^{(k)}$.
4. Solve the Poisson equation by Newton iteration. Use the predictor–corrector density of Trellakis et al. (1997), in which the subband energies follow the local change of potential.

$$
n(x;\psi) = \sum_i |\xi_i^{(k)}(x)|^2\,\frac{m_d kT}{\pi\hbar^2}\ln\!\left[1+\exp\!\left(\frac{E_F - E_i^{(k)} + q\left[\psi(x) - \psi^{(k)}(x)\right]}{kT}\right)\right].
$$

5. Set $\psi^{(k+1)}$ to the Newton result. Return to step 2.
6. Stop when $\max_x|\psi^{(k+1)} - \psi^{(k)}| < 10^{-6}$ V and the relative change of $Q_S$ is below $10^{-6}$.

The predictor–corrector density gives the Newton step an approximate Jacobian of the quantum density. Without it, the outer loop tends to oscillate in strong accumulation.

### 5.7 Outputs of the solve at each $\psi_S$

- $Q_S(\psi_S)$, $V_G(\psi_S)$ and $F_{ox}(\psi_S)$.
- Subband energies $E_i$, sheet densities $N_i$ and envelope functions $\xi_i(x)$.
- The potential $U(x)$ over the oxide and the semiconductor.
- The charge centroid $x_{av} = \int x\,n\,dx \big/ \int n\,dx$.

The same solve also runs with the classical Fermi–Dirac density at all $x$. This second solve is the "no confinement" reference. The difference between the two solves shows the effect of quantum confinement.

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
3. The barrier is triangular, $U_{ox}(x) - E = \phi_B - qF_{ox}|x|$.
4. The transmission is the WKB exponent of that triangle.

For electrons from a GaN accumulation layer, assumptions 1 and 2 are not correct. The model therefore keeps only assumption 4, in a general form, and computes the rest. The model uses $J_{FN}$ only as a reference and as a test case (Section 10).

### 6.2 Transmission through the meshed oxide

For an electron with energy $E_z$ for its motion along $x$, the decay constant in the oxide is

$$
\kappa(x, E_z) = \frac{\sqrt{2 m_{ox}\left[U_{ox}(x) - E_z\right]}}{\hbar}, \qquad U_{ox}(x) > E_z .
$$

The WKB transmission is

$$
T(E_z) = \exp\!\left[-2\int_{x_2}^{x_1}\kappa(x, E_z)\,dx\right].
$$

$x_1 = 0$ is the interface. $x_2$ is the exit point where $U_{ox}(x_2) = E_z$. If $U_{ox}(-t_{ox}) > E_z$, then $x_2 = -t_{ox}$ and the barrier is trapezoidal. The same expression then gives direct tunneling, so no switch between regimes is necessary.

The integral uses the potential on the mesh nodes. The same integral will hold the Stage 2 changes. Image force changes $U_{ox}(x)$. The Franz dispersion changes $\kappa$.

The WKB formula does not include the prefactor that comes from the abrupt band step and the mass change at $x = 0$. A transfer-matrix calculation on the same mesh will measure this prefactor (Section 10). If it is not close to 1, the model will add a correction factor to $T$.

### 6.3 Current from quantized states

In accumulation, the electrons at the interface occupy the subbands of Section 5. Each subband electron strikes the oxide barrier at a rate $\nu_i$. At each strike it passes with probability $T(E_i)$. The current from subband $i$ is the sheet density times the escape rate. The model uses the net flow between the GaN and the gate.

$$
J_{S\to G} = q\sum_i \nu_i\, T(E_i)\,\frac{m_d kT}{\pi\hbar^2}\left\{\ln\!\left[1+e^{(E_F - E_i)/kT}\right] - \ln\!\left[1+e^{(E_{F,G} - E_i)/kT}\right]\right\},
\qquad E_{F,G} = -qV_G .
$$

The second term is the reverse flow from the gate. In the Fowler–Nordheim range it is negligible. The model keeps it so that $J = 0$ at $V_G = V_{FB}$ with equal Fermi levels. This is a detailed-balance check.

The formula is an expression of the quasi-bound-state picture. The escape rate $\nu_i T(E_i)$ equals $\Gamma_i/\hbar$, where $\Gamma_i$ is the level width. The closed boundary at $x_B$ shifts $E_i$ by an amount of the order of $\Gamma_i$. In the Fowler–Nordheim range $\Gamma_i \ll kT$. Thus the closed-box energies and the occupation of Section 5.3 are valid. The approach is that of Lo, Buchanan, Taur et al. (1999) for inversion layers in Si.

### 6.4 Impact frequency

The model uses the semiclassical impact frequency. It is the inverse of the classical round-trip time between the interface and the turning point $x_t$ in GaN.

$$
\nu_i = \left[\,2\int_0^{x_{t,i}} \sqrt{\frac{m_z}{2\left[E_i - U(x)\right]}}\;dx\right]^{-1},\qquad U(x_{t,i}) = E_i .
$$

For a box-quantized continuum state with $E_i > U(x_Q)$, the turning point is the Neumann wall, $x_t = x_Q$.

The integrand has an integrable singularity at $x_t$. The model integrates the last mesh cell analytically with a linear $U(x)$.

For the ground subband at oxide fields of 4–8 MV/cm, $\nu_0$ is of the order of $10^{14}\ \mathrm{s^{-1}}$.

A check uses the complex eigenvalue of the quasi-bound state. The transfer-matrix method gives this eigenvalue on the same mesh with an outgoing wave at the gate side. Its imaginary part is $-\Gamma_i/2$. We expect agreement with $\hbar\nu_i T(E_i)$ to within a factor that is close to 1.

### 6.5 Continuum states and the 3D limit

For box-quantized continuum states, $\nu_i = v_i/2x_Q$ approximately. The state spacing is $\Delta E \approx \pi\hbar v_i / x_Q$. The sum in Section 6.3 then approaches the Tsu–Esaki integral.

$$
J_{3D} = \frac{q\, m_d kT}{2\pi^2\hbar^3}\int T(E_z)\left\{\ln\!\left[1+e^{(E_F-E_z)/kT}\right] - \ln\!\left[1+e^{(E_{F,G}-E_z)/kT}\right]\right\}dE_z .
$$

Thus one formula covers bound and continuum states. No separate continuum term is necessary.

The "no confinement" reference current uses $J_{3D}$. Its lower limit of integration is $E_z = U(0^+) = \zeta - q\psi_S$. Its potential is the classical Fermi–Dirac solution. This is the classical semiconductor-emitter model. At $T \to 0$, with a free-electron emitter and a triangular barrier, $J_{3D}$ approaches the Lenzlinger–Snow form of Section 6.1.

### 6.6 In-plane motion

Section 6.3 assumes that $T$ depends only on $E_z$. Most Fowler–Nordheim analyses use this assumption. If the in-plane wavevector $k_\parallel$ is conserved and $m_d \neq m_{ox}$, an electron with in-plane energy $E_\parallel = \hbar^2k_\parallel^2/2m_d$ has

$$
\frac{\hbar^2\kappa^2}{2m_{ox}} = U_{ox}(x) - E_i - E_\parallel\left(1 - \frac{m_d}{m_{ox}}\right).
$$

For $m_d = 0.20\,m_0$ and $m_{ox} = 0.35\,m_0$, the barrier decreases by $0.43\,E_\parallel$. The subband current then needs an integral over $E_\parallel$.

$$
J_i = q\,\nu_i\,\frac{m_d}{\pi\hbar^2}\int_0^\infty T(E_i, E_\parallel)\left[f_S(E_i + E_\parallel) - f_G(E_i + E_\parallel)\right]dE_\parallel .
$$

Conservation of $k_\parallel$ in amorphous Al₂O₃ is not certain. The default is the 1D form. The $k_\parallel$-conserving form is an option for sensitivity runs.

### 6.7 Negative gate bias

For $V_G < V_{FB}$, the field direction reverses and electrons from the gate metal can tunnel into the oxide. The gate-side barrier is $\Phi_M - \chi_{ox} = 3.15$ eV. The emitter is the metal, so the 3D formula of Section 6.5 applies with the gate as the source.

For this device, gate injection is negligible. The GaN goes into deep depletion. The oxide field is then $|F_{ox}| = qN_DW/(\varepsilon_0\varepsilon_{ox})$. When the GaN surface field reaches its critical value of approximately 3.3 MV/cm, $|F_{ox}|$ is 3.5 MV/cm and $W$ is 17 µm. Thus the GaN breaks down, or the depletion reaches the substrate, before gate injection becomes measurable. Leakage under negative bias in real devices comes from other mechanisms, such as trap-assisted paths. Those are Stage 3 items.

---

## 7. How quantum confinement changes the Fowler–Nordheim calculation

This section lists each effect, the term that it changes, and its direction.

**7.1 The energy of the tunneling electrons.** Classically, the electrons at the interface fill states from $E_C(0)$ upward. In the quantum model there are no states below the ground subband $E_0$. The electrons fill each subband from $E_i$ to above $E_F$. At a given sheet density $N_s$, the 2D density of states fixes $E_F - E_0$. For one occupied subband,

$$
E_F - E_0 = \frac{\pi\hbar^2 N_s}{m_d} .
$$

Gauss's law gives $N_s \approx \varepsilon_0\varepsilon_{ox}F_{ox}/q$ when $Q_{int} = 0$. The table shows the values with the default parameters. The single-subband value is an upper limit, because higher subbands take some of the electrons.

| $F_{ox}$ (MV/cm) | $N_s$ (cm⁻²) | $E_F - E_0$, one subband (eV) | $J_{FN}$ reference (A/cm²) | Field change per decade of $J_{FN}$ (MV/cm) |
|---|---|---|---|---|
| 4 | $2.0\times10^{13}$ | 0.24 | $1.5\times10^{-6}$ | 0.28 |
| 6 | $3.0\times10^{13}$ | 0.36 | $9.5\times10^{-2}$ | 0.61 |
| 8 | $4.0\times10^{13}$ | 0.48 | 28 | 1.06 |

The energy $E_0 - E_C(0)$ adds to these values. Thus the electrons near $E_F$ are several hundred meV above the interface band edge. They see a barrier that is lower than $\Delta E_C$ by this amount. This is the largest single effect of confinement on $T$.

**7.2 The effective barrier changes with field.** Each subband sees its own barrier, $\phi_i = U_{ox}(0^-) - E_i$. As $F_{ox}$ increases, $N_s$ increases and the occupied energies move up relative to $U_{ox}(0^-)$. The effective barrier thus decreases as the field increases. A plot of $\ln(J/F_{ox}^2)$ against $1/F_{ox}$ is therefore curved. A barrier that is extracted from its slope is smaller than $\Delta E_C$. The simulator will report the extracted barrier, so that we can compare it with reported values on the same basis.

**7.3 The supply rate.** A 3D emitter supplies electrons through the incident flux of a continuum. A confined electron strikes the barrier at the discrete rate $\nu_i$, which depends on the well shape. The current is a sum of $N_i\nu_iT(E_i)$ over the subbands. It is not an integral over a 3D supply function.

**7.4 The oxide field at a given gate voltage.** The quantum charge centroid is of the order of 1 nm from the interface. The 2D density of states also requires more band bending for the same $N_s$. Thus $\psi_S$ is larger at a given $Q_S$. At a given $V_G$, energy conservation then gives a smaller $|Q_S|$ and a smaller $F_{ox}$ than the classical model. This effect reduces $J$ at a given $V_G$. It does not change $J$ at a given $F_{ox}$.

**7.5 The nominal field.** Measured data are often plotted against $(V_G - V_{FB})/t_{ox}$. Section 4.2 shows that this nominal field is larger than $F_{ox}$ by $(\psi_S - \psi_{S,FB})/t_{ox}$ when $Q_{int} = 0$. In strong accumulation, $\psi_S$ is approximately $\zeta + E_F - E_C(0)$, which is several hundred mV. With $t_{ox} = 20$ nm, the error in field can be several tenths of 1 MV/cm. At 4 MV/cm the table in 7.1 shows that 0.28 MV/cm is one decade of current. The simulator will therefore report $J$ against $F_{ox}$ and against the nominal field.

**7.6 Penetration of the wavefunction into the oxide.** The finite barrier lets $\xi_i$ enter the oxide. The subband energies are then lower than for a hard wall. The decay of $\xi_i$ in the oxide is the same physics as $T$. The mesh in Section 5.1 resolves it.

**7.7 Higher subbands and temperature.** Higher subbands have higher $E_i$ and lower barriers, but fewer electrons. Their share of $J$ depends on $F_{ox}$ and $T$. The sum in Section 6.3 includes all of them.

**7.8 What does not change.** GaN has a single isotropic Γ valley. There is no valley splitting and no choice between valley masses, as in Si. The confinement mass and the density-of-states mass are both close to $0.20\,m_0$.

The overall sign of the effect at a given $F_{ox}$ is an output of the model. Effects 7.1 and 7.2 increase $J$. Effect 7.3 can move $J$ in either direction. The simulator computes the quantum and classical currents at the same $F_{ox}$ and reports their ratio.

---

## 8. Series resistance

A series resistance should be in the model. It is in the current path, and it costs nothing to include. With this device it is small in most of the Fowler–Nordheim range. It becomes important only near the highest currents.

### 8.1 Lumped model

The voltage across the MOS stack is the applied voltage less the drop in the series path.

$$
V_G = V_{app} - J A R_S .
$$

$R_S$ contains the resistance of the GaN bulk, the substrate or lateral path, and the ohmic contact. For a vertical path through an epilayer of thickness $t_{epi}$,

$$
R_S \approx \frac{\rho\, t_{epi}}{A} + R_{sub} + R_c, \qquad \rho = \frac{1}{q N_D \mu_n} = 0.62\ \Omega\,\mathrm{cm}.
$$

For a lateral capacitor with a ring contact, the spreading resistance to the ring replaces the first term. The device geometry is not decided yet, so $R_S$ is an input.

Because $\psi_S$ is the sweep variable, $V_{app}$ follows directly from each point.

$$
V_{app}(\psi_S) = V_G(\psi_S) + J(\psi_S)\,A\,R_S .
$$

No iteration is necessary. The model then interpolates $J$ onto a grid of $V_{app}$.

### 8.2 Size of the effect

For a 100 µm diameter gate, the drop $JAR_S$ reaches 10 mV at the current densities in the table.

| $R_S$ (Ω) | $J$ for 10 mV (A/cm²) | $J$ for 100 mV (A/cm²) |
|---|---|---|
| 10 | 13 | 130 |
| 100 | 1.3 | 13 |

The table in Section 7.1 shows that one decade of current needs 0.28–1.06 MV/cm. This is 0.6–2.1 V across 20 nm. A drop below 0.1 V therefore changes $J$ at a given $V_{app}$ by much less than one decade. $R_S$ matters only at current densities above approximately 1 A/cm².

$R_S$ does not change $J$ against the computed $F_{ox}$. It changes $J$ against $V_{app}$ and against any field that is calculated from $V_{app}$.

### 8.3 Lateral drop in the accumulation layer

In a lateral capacitor, the current crosses the oxide over the full gate area. It then flows sideways in the accumulation layer to the gate edge. For a circular gate of radius $a$ with uniform $J$, the drop from the center to the edge is

$$
\Delta V_{lat} = \frac{J R_{sh} a^2}{4} ,
$$

where $R_{sh}$ is the sheet resistance of the accumulation layer. For $N_s = 2.5\times10^{13}\ \mathrm{cm^{-2}}$ and an assumed interface mobility of 200 cm²/(V·s), $R_{sh} \approx 1.2$ kΩ/sq. For $a = 50$ µm, $\Delta V_{lat} \approx 8$ mV per A/cm². This drop is small, and the model does not include it.

### 8.4 Displacement current in a voltage ramp

A ramped $J$–$V$ measurement also contains the displacement current $C\,dV/dt$. It is not a resistance, but it sets a floor on the measured current. For $C_{ox} = 398$ nF/cm² and a ramp of 1 V/s, the floor is $4\times10^{-7}$ A/cm². The simulator will report this floor so that comparisons with ramped data are fair.

---

## 9. Bias sweep and outputs

The procedure for one $J$–$E$ curve is as follows.

1. Calculate $\zeta$ from bulk neutrality with Fermi–Dirac statistics and donor ionization.
2. Make a grid of $\psi_S$ from depletion to strong accumulation. Refine the grid where $V_G(\psi_S)$ changes fast.
3. At each $\psi_S$, do the self-consistent solve of Section 5. Do the classical reference solve also.
4. Find $\psi_{S,FB}$ from $Q_S(\psi_S) = 0$. Calculate $V_{FB}$.
5. At each $\psi_S$, calculate $V_G$ and $F_{ox}$ (Section 4) and $J$ (Section 6).
6. Calculate $V_{app} = V_G + JAR_S$.
7. Interpolate onto the output grids.

The outputs are listed below.

- $J$ against $F_{ox}$, quantum and classical.
- $J$ against the nominal field $(V_{app} - V_{FB})/t_{ox}$.
- $J$ against $V_{app}$.
- The Fowler–Nordheim plot, $\ln(J/F_{ox}^2)$ against $1/F_{ox}$, with the extracted barrier.
- At selected biases, the band diagram, $|\xi_i|^2$, $E_i$, $N_i$, $\nu_i$ and $T(E_i)$.
- The contribution of each subband to $J$.

---

## 10. Validation

| Check | Pass condition |
|---|---|
| Neutral bulk | $\psi(L)$, $F(L)$ and the net charge at $L$ go to zero. |
| Gauss's law | $Q_S = -\varepsilon_0\varepsilon_s F_s(0^+)$ to within $10^{-6}$ relative. |
| Hard-wall well in constant field | With the oxide replaced by an infinite wall and a fixed linear potential, $E_i$ agrees with the Airy-function zeros to 0.1 %. This is a numerical test only. The simulator does not use this approximation. |
| Mesh convergence | Halving all spacings changes $E_0$ by less than 0.1 meV and $J$ by less than 1 %. |
| Classical limit | At weak accumulation and in depletion, the quantum $Q_S$ approaches the classical Fermi–Dirac $Q_S$, apart from the dark-space region. |
| Detailed balance | $J = 0$ when $V_G = V_{FB}$ and the two Fermi levels are equal. |
| WKB integral | For a triangular oxide barrier, the numerical exponent equals $B/F_{ox}$ to 0.1 %. |
| Lenzlinger–Snow limit | A 3D free-electron emitter at low $T$ gives $J_{FN}$ of Section 6.1. |
| Escape rate | $\hbar\nu_iT(E_i)$ agrees with $\Gamma_i$ from the transfer-matrix quasi-bound state. |
| WKB prefactor | Transfer-matrix $T(E)$ against WKB $T(E)$ through the same meshed barrier. |
| CHL consistency | With matching parameters, $Q_S(\psi_S)$ and $\psi_{S,FB}$ follow the same method as the CHL SP-FD tables. |

---

## 11. Background on the Stage 2 effects

The two effects in this section are not in the Stage 1 equations. This section explains them, gives their approximate size, and lists the open questions.

### 11.1 Image-force barrier lowering

An electron in the oxide polarizes the materials around it. A classical image charge describes this polarization. Near the GaN interface the image term is

$$
U_{im}(x) = -\frac{q^2}{16\pi\varepsilon_0\varepsilon_i\,|x|}\,K_S,\qquad K_S = \frac{\varepsilon_{s,i} - \varepsilon_i}{\varepsilon_{s,i} + \varepsilon_i}.
$$

$\varepsilon_i$ is the oxide permittivity that applies to a moving electron. $\varepsilon_{s,i}$ is the matching GaN value. Near the metal gate, the same form applies with $K_G = 1$. With two interfaces, the images repeat, and the full potential is an infinite series.

The image term rounds the top of the triangular barrier and lowers it. For one interface and a uniform field, the lowering is

$$
\Delta\phi = \sqrt{\frac{K_S\, q^3 F_{ox}}{4\pi\varepsilon_0\varepsilon_i}} .
$$

The size depends strongly on the choice of permittivity.

| Permittivities | $K_S$ | $\Delta\phi$ at 4 MV/cm | $\Delta\phi$ at 8 MV/cm |
|---|---|---|---|
| Optical ($\varepsilon_i = 3.1$, $\varepsilon_{s,i} = 5.35$) | 0.27 | 0.22 eV | 0.31 eV |
| Static ($\varepsilon_i = 9.0$, $\varepsilon_{s,i} = 9.5$) | 0.03 | 0.04 eV | 0.06 eV |

These are the open questions.

1. **Which permittivity applies.** The usual argument compares the tunneling time with the period of the lattice vibrations. A fast electron sees the optical value. A slow electron sees the static value. Under the barrier, the tunneling time is short, so many authors use the optical value. Some use an intermediate value.
2. **The divergence at $x = 0$.** The classical image potential is infinite at the interface. A model must cut it off or treat it quantum mechanically. The result of the cut-off depends on the choice of cut-off length.
3. **The image in GaN.** An electron in GaN is near a material with a lower permittivity. Its image term is repulsive. This term pushes the subband wavefunctions away from the interface and raises $E_i$. A consistent model includes the image term on both sides.
4. **Interaction with fitted parameters.** A fit of $\Delta E_C$ and $m_{ox}$ without image force partly absorbs the image lowering. Values from such fits are not transferable to a model with image force.

In the framework, image force adds $U_{im}(x)$ to $U_{ox}(x)$ in the WKB integral. It can also add the GaN-side term to $U(x)$ in the Schrödinger equation.

### 11.2 Franz two-band dispersion in Al₂O₃

The WKB integral needs $\kappa(E)$, the imaginary wavevector of an electron in the oxide band gap. The parabolic form of Section 6.2 assumes that the conduction band stays parabolic into the gap. In a real insulator the imaginary branch connects the conduction band to the valence band. Franz (1956) gives a two-band form.

$$
\kappa^2(u) = \frac{2m_{ox}}{\hbar^2}\,u\left(1 - \frac{u}{E_g^{ox}}\right),\qquad u = U_{ox}(x) - E_z .
$$

$\kappa$ is largest at mid-gap and goes to zero at both band edges. Near the conduction-band edge, the two forms agree. Deeper in the gap, the Franz $\kappa$ is smaller. The transmission is therefore larger.

For a triangular barrier, the ratio of the Franz exponent to the parabolic exponent is as follows.

| $\phi$ | $E_g^{ox} = 6.4$ eV | $E_g^{ox} = 6.7$ eV | $E_g^{ox} = 7.0$ eV |
|---|---|---|---|
| 1.5 eV | 0.926 | 0.930 | 0.933 |
| 2.1 eV | 0.895 | 0.900 | 0.905 |

In the Fowler–Nordheim range the exponent $B/F_{ox}$ is 15–30. A reduction of 7–10 % therefore increases $J$ by a factor of approximately 3 to 20.

These are the open questions.

1. **The meaning of $m_{ox}$.** In the Franz form, $m_{ox}$ is the mass at the conduction-band edge. A parabolic fit gives a different "effective" $m_{ox}$. Masses from the two models cannot be exchanged.
2. **The valence-band mass.** The symmetric form above uses one mass. A general two-band form uses separate conduction-band and valence-band masses. Data for amorphous ALD Al₂O₃ are limited.
3. **Shape of the FN plot.** The Franz form changes how $T$ depends on energy. The curvature of the FN plot then changes, and this curvature adds to the curvature from Section 7.2.

In the framework, the Franz form changes only $\kappa$ in Section 6.2. It does not change the electrostatics. The Schrödinger equation in the oxide uses the parabolic mass. A consistent treatment of the penetration region with the Franz form is a separate question for Stage 2.

---

## 12. Entry points for Stage 3

| Effect | Where it enters |
|---|---|
| Interface states $D_{it}(E)$ | A charge $Q_{it}(\psi_S)$ adds to $Q_{int}$ in Gauss's law (Section 4.1). The term $\Delta V_{IT} = -Q_{it}/C_{ox}$ adds to energy conservation, as in CHL. Interface states can also be tunneling sources. |
| Border traps | Trapped charge in the oxide makes $F_{ox}$ non-uniform. The Poisson equation then extends into the oxide, which the mesh already covers. Trap-assisted tunneling adds a current path through trap levels. Charge capture and emission make the $J$–$V$ curve depend on time and sweep direction. |
| GaOₓ interlayer | The oxide becomes a two-layer stack. Each layer has its own $\varepsilon$, $\Delta E_C$, $m$ and $E_g$. $U_{ox}(x)$ becomes piecewise linear, and the WKB integral runs over both layers. The BenDaniel–Duke mesh includes the interlayer. Defects in the interlayer add trap-assisted paths. |

---

## 13. Stage 1 assumptions

1. The GaN is in thermal equilibrium with one Fermi level. The tunneling current is too small to disturb the subband occupation.
2. The oxide has no bulk charge, no traps and no interlayer.
3. The net fixed interface charge is zero, including the polarization charge and its compensation.
4. The GaN conduction band is parabolic with one isotropic Γ valley.
5. Tunneling is elastic, and $T$ depends only on $E_z$. Section 6.6 gives the option to change this.
6. The WKB approximation is valid. The transfer-matrix check tests this.
7. No image force and no Franz dispersion are included.
8. Holes are absent. Under negative bias the GaN is in deep depletion.
9. Series resistance is a lumped constant.
10. All material parameters are assumed values from Section 3.

---

## 14. Open items for decision

1. The device geometry, vertical on n⁺ GaN or lateral with a ring contact. This sets the form of $R_S$.
2. The oxide thickness and the gate metal of the first data set.
3. The default for the in-plane motion in Section 6.6.
4. Literature sources for each value in Section 3.1, beginning with $\Delta E_C$ and $m_{ox}$.
5. The value of $Q_{int}$, preferably from a measured $V_{FB}$.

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
13. B. D. Rummel, S. Dhar and R. J. Kaplar, J. Appl. Phys. **139**, 185708 (2026).
