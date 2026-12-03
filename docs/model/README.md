# Fowler–Nordheim model: guide

This guide describes how the MOS-Leak model is built, which physical effects it includes, which it leaves out, and which assumptions it makes. The full derivations and numbers are in [`framework.md`](framework.md); each section below names the framework section that holds the details.

The model calculates the gate leakage current density of a Ni / ALD Al₂O₃ / n-GaN (0001) capacitor in accumulation. It uses literature parameters and has no fitted parameters. The measured data are compared with it as a fixed reference (see [`../research_plan.md`](../research_plan.md)).

---

## 1. What the model calculates

| Input | Output |
|---|---|
| Material and structure parameters (`mosleak.Params`) | For each surface potential $\psi_S$: the GaN charge $Q_S$, the oxide field $F_{ox}$, the gate voltage $V_G$, the subband energies and wavefunctions, and the tunneling current density $J$ |
| Temperature $T$ | The flat-band voltage $V_{FB}$, the applied voltage $V_{app} = V_G + J r_S$ and the nominal field $(V_G - V_{FB})/t_{ox}$ |
| Model options (`franz`, `kpar`, `quantum`) | The classical reference current and the Lenzlinger–Snow formula for comparison |

The main result is the curve $J(F_{ox})$, which is independent of $V_{FB}$. The curve $J(V_G)$ needs $V_{FB}$, which comes either from the work functions or from a measured value.

---

## 2. How the model is built

The calculation for one bias point has five steps. A bias sweep repeats them for increasing $\psi_S$.

```
 surface potential psi_S (independent variable)
        |
        v
 1. Mesh: non-uniform grid from 3 nm inside the oxide to 12 Debye lengths into the GaN       framework 5.1
        |
        v
 2. Self-consistent Schrodinger-Poisson solve in the GaN                                     framework 5.2-5.6
      - BenDaniel-Duke equation, wavefunctions penetrate into the oxide
      - 2D Fermi-Dirac occupation of the subbands, classical density near the far wall
      - Poisson equation with ionized donors, Newton iteration with a predictor-corrector
        |
        v
 3. Electrostatics: Q_S -> F_ox (Gauss's law), V_G (energy conservation)                     framework 4
        |
        v
 4. Tunneling current from each subband                                                      framework 6
      J_i = q * nu_i * (m_d / pi hbar^2) * integral T(E_i, E_par) [f_S - f_G] dE_par
      - nu_i: semiclassical impact frequency in the quantum well
      - T: WKB transmission with the Franz two-band dispersion and conserved in-plane momentum
        |
        v
 5. Series resistance: V_app = V_G + J r_S                                                   framework 8
```

The surface potential is the independent variable, as in the CHL analysis (framework Section 1). Each $\psi_S$ gives one self-consistent solution, from which $F_{ox}$, $V_G$ and $J$ follow without iteration on the gate voltage.

---

## 3. Effects included

| Effect | How the model treats it | Size of the effect | Framework |
|---|---|---|---|
| Degenerate accumulation layer | Fermi–Dirac statistics; the Fermi level is 0.4–0.7 eV above the interface band edge at 2–4 MV/cm | The barrier seen from $E_F$ is 1.4–1.7 eV instead of $\Delta E_C$ = 2.1 eV. $J$ is 5–10 orders of magnitude above the Lenzlinger–Snow formula with $\phi_B = \Delta E_C$. | 7.1 |
| Quantum confinement | Full Schrödinger–Poisson solve; no triangular-well approximation | Raises the occupied energies by 0.09–0.12 eV against the classical model. $J$ is 7–26 times the classical value at the same $F_{ox}$. | 7.2 |
| Field-dependent effective barrier | Each subband sees its own barrier, which falls as $N_s$ rises | The Fowler–Nordheim plot is curved; a barrier fitted to its slope is smaller than $\Delta E_C$ | 7.3 |
| Supply from discrete subbands | Impact frequency $\nu_i$ of each subband, continuum states included | The ground subband carries 20–63 % of $J$ at 2–4 MV/cm | 6.4–6.6, 7.4 |
| Wavefunction penetration into the oxide | BenDaniel–Duke equation on a mesh that extends 3 nm into the oxide | 0.8–1.6 % of the electrons are in the oxide; the subband energies are lower than with a hard wall | 5.2, 7.7 |
| Franz two-band dispersion in Al₂O₃ | $\hbar^2\kappa^2/2m_{ox} = u(1 - u/E_g^{ox})$ | Exponent 10 % smaller than parabolic; $J$ 5.6 times larger at 3.1 MV/cm | 6.2, 6.3 |
| Conservation of the in-plane momentum | In-plane energy adds $E_\parallel m_d/m_{ox}$ to the barrier term | $J$ 1.6 times larger than without conservation | 6.2, 7.8 |
| Band bending in the GaN | Energy conservation $V_G - V_{FB} = (\psi_S - \psi_{S,FB}) - Q_S/C_{ox}$ | The nominal field exceeds $F_{ox}$ by 0.12 MV/cm at 3 MV/cm | 4.2, 7.5, 7.6 |
| Reverse current from the gate | Second Fermi function in the current integral | Negligible in the Fowler–Nordheim range; gives $J = 0$ at equal Fermi levels | 6.4 |
| Temperature | Fermi functions, donor ionization, impact frequency | $J$(400 K)/$J$(300 K) = 3.6 at 2.4 MV/cm and 1.3 at 3.6 MV/cm (`scripts/model/calc_temperature.py`) | — |
| Series resistance | Constant specific resistance of the drift layer, substrate and back contact | Below 30 mV at all currents before breakdown | 8 |

---

## 4. Effects not included

| Effect | Status | Expected effect | Framework |
|---|---|---|---|
| Image-force barrier lowering | On hold | Lowers the barrier by roughly 0.3 eV with the optical permittivity, which raises $J$ by orders of magnitude. The choice of permittivity is open. Must be included or bounded before publication. | 11 |
| Non-parabolic GaN conduction band | Planned refinement | A larger density of states lowers $E_F - E_C(0)$ at a given $N_s$, which lowers $J$. Matters because $E_F - E_C(0)$ reaches 0.67 eV. | 7 (caution) |
| Oxide charge and traps | Out of scope for the ideal model | Trapped charge lowers the interface field. The measurements show that this causes the deviation from the model (`docs/measurements/`). | 12 |
| Interface states | Out of scope | Add charge $Q_{it}(\psi_S)$ and a gate-voltage term; can also be tunneling sources | 12 |
| GaOₓ or AlN interlayer | Out of scope | A two-layer barrier; a field-independent attenuation term lowers the apparent slope | 12 |
| Trap-assisted and Poole–Frenkel conduction | Out of scope | Parallel paths with weaker field dependence and thermal activation | 12 |
| Temperature dependence of material parameters | Not included | Band gaps, $\Delta E_C$ and masses keep their 300 K values; small effect over 300–400 K, larger at 100 K | — |
| Holes | Not needed | Absent in accumulation | 13 |

---

## 5. Assumptions

Each assumption, its consequence, and how it can be checked. The assumption list in the framework (Section 13) is the reference; `docs/TODO.md` Section 8 tracks the checks.

| Assumption | Consequence if wrong | Check |
|---|---|---|
| The GaN is in equilibrium with one Fermi level during tunneling | The occupation of the subbands would be depleted at high current | The escape rate per electron is more than 1000 times below $\nu_0$ up to $10^3$ A/cm² |
| Tunneling is elastic and conserves $k_\parallel$ | Different energy and momentum dependence of $T$ | Option `kpar=False` shows the size: factor 0.64 at 3.1 MV/cm |
| WKB transmission is valid | Error in the prefactor and in $T$ near the exit point | Transfer-matrix check (planned) |
| The Al₂O₃ dispersion is the symmetric Franz form | The exponent changes by up to 10 % | Option `franz=False`; data on the Al₂O₃ valence-band mass |
| The oxide is free of charge and its field is uniform | This is the ideal reference by design | The measurements quantify the deviation |
| Net fixed interface charge is zero (polarization compensated) | $V_{FB}$ shifts; $J(F_{ox})$ does not change | Measured $V_{FB}$ from C–V |
| The GaN conduction band is parabolic | $J$ is too high at high field | Non-parabolic model (planned) |
| The penetration region uses the parabolic oxide mass | Small change in $E_i$ (1–2 % of electrons in the oxide) | Compare with a Franz-matched mass |
| Literature parameter values | $\Delta E_C$ and $m_{ox}$ shift $J$ by orders of magnitude | Parameter band in Figure 4; independent measurement of $\Delta E_C$ |

---

## 6. Parameters

All parameters are fields of `mosleak.Params`. The framework, Section 3, lists each one with its expected range. The values that matter most:

| Parameter | Default | Range | Effect |
|---|---|---|---|
| `dEc` ($\Delta E_C$) | 2.1 eV | 1.6–2.5 eV | Largest effect on $J$ |
| `m_ox` | 0.35 $m_0$ | 0.2–0.45 $m_0$ | Second largest; the Franz mass is not interchangeable with a parabolic fit mass |
| `Eg_ox` | 6.7 eV | 6.4–7.0 eV | Franz dispersion only |
| `eps_ox` | 9.0 | 7.5–9.5 | 8.02 for the measured devices (C–V fit) |
| `t_ox_nm` | 55 nm | — | Converts voltage to field |
| `N_D_cm3` | $10^{16}$ cm⁻³ | — | Small effect in accumulation |
| `m_z`, `m_d` | 0.20 $m_0$ | 0.19–0.23 $m_0$ | Subband energies and supply |
| `Phi_M`, `chi_s` | 5.15, 4.1 eV | — | $V_{FB}$ only |
| `T` | 300 K | — | Fermi functions |

---

## 7. Numerical settings and validation

| Setting | Value | Test |
|---|---|---|
| Mesh spacing at the interface | 0.02 nm, growth 1.05, maximum 0.25 nm | Half spacing changes $J$ by 1.5 % |
| GaN domain | 12 Debye lengths (442 nm) | Neutral-bulk test |
| Top of the energy window | $E_F + 30\,kT$, or half the barrier at $E_F$ | 40 kT changes $J$ by less than 0.1 % |
| Classical density near the far wall | Last 30 nm | Flat-band and depletion tests |
| Closed boundary in the oxide | $\int\kappa\,dx \le 8$ at the top of the window | Gauss's-law test |
| Current integral | 320 points in $E_\parallel$; 64-point Gauss–Legendre in the WKB integral | Lenzlinger–Snow limit test |

`python3 -m pytest -q tests` runs 12 validation checks in about 20 s (framework Section 10): Fermi–Dirac limits, Airy levels, WKB against $B/F$, Franz limits, the Lenzlinger–Snow limit, detailed balance, Gauss's law, neutral bulk, flat band, depletion, mesh convergence and the impact frequency behind a depletion barrier. A transfer-matrix check of the transmission and the escape rate, and a comparison with the CHL tables, are planned.

---

## 8. How to use it

```python
from dataclasses import replace
from mosleak import Params, sweep

p = Params(eps_ox=8.02)                           # measured permittivity
r = sweep(p, d_psi=0.01, F_stop=9e8, J_stop=1e7)  # SI units: F_ox in V/m, J in A/m^2
J_Acm2 = r['J'] / 1e4
F_MVcm = r['F_ox'] / 1e8

r_par = sweep(replace(p, franz=False))           # parabolic dispersion
r_cls = sweep(p, quantum=False)                  # classical accumulation layer
r_hot = sweep(replace(p, T=400.0))               # 400 K
```

A full quantum sweep takes 1–4 min. The returned dictionary holds `psi_S`, `Qs`, `F_ox`, `J`, `V_G`, `V_app`, `V_FB`, `F_nominal`, the subband energy `E0`, the charge centroid `x_centroid` and the box depth. `mosleak.sweep.fn_reference(p, F)` gives the Lenzlinger–Snow formula.

For a single bias point, `mosleak.Device(p).solve_sp(psi_S)` returns the potential, the subband energies and wavefunctions, $Q_S$, $F_{ox}$ and the density, and `Device.current(sol)` the current.

---

## 9. Code map

| Module | Content | Framework |
|---|---|---|
| `mosleak/params.py` | Constants, parameters, derived values ($\zeta$, $N_C$, $C_{ox}$, $\Phi_{MS}$, $r_S$) | 3 |
| `mosleak/fermi.py` | Fermi–Dirac integrals of order 1/2 and −1/2 | 5.3 |
| `mosleak/sp.py` | Mesh, BenDaniel–Duke eigensolver, Poisson Newton solver, self-consistent loop, current at one bias | 4, 5 |
| `mosleak/tunneling.py` | WKB exponent (Franz and parabolic), impact frequency, subband and 3D currents, Lenzlinger–Snow formula | 6 |
| `mosleak/sweep.py` | Bias sweep, flat band, $V_{app}$, nominal field | 8, 9 |
| `tests/test_validation.py` | Validation checks | 10 |
| `scripts/model/` | Figures 1 and 2, temperature calculation | 9.2 |
