# MOS-Leak to-do list

The research plan (`docs/research_plan.md`) sets the priorities: items that test H1 against H2 come first.

Status key. `[ ]` is open. `[~]` has a first version that needs review. `[x]` is done.

---

## 1. Figures

- [x] Figure 1. $J$ against $F_{ox}$ (`scripts/model/fig01_JE.py`).
- [~] Figure 2. Band diagram in strong accumulation (`scripts/model/fig02_band_diagram.py`). Review the oxide field (4 MV/cm now), the panel layout, the subbands shown and the labels.
- [ ] Decide whether Figure 1 gets a second Fowler–Nordheim curve with the barrier at $E_F$ in place of $\Delta E_C$.
- [ ] FN plot, $\ln(J/F_{ox}^2)$ against $1/F_{ox}$, with the extracted barrier.
- [ ] $J$ against $V_{app}$, with the effect of the nominal field and of the series resistance.
- [ ] Share of $J$ from each subband against $F_{ox}$.
- [ ] Sensitivity of $J$ to $\Delta E_C$ and $m_{ox}$ over their literature ranges.
- [~] Figure 3. Measured $J$ against $F_{ox}$ with the model (`scripts/measured/fig03_JE_measured.py`). Needs `MEAS_DIR` for the raw data, which are not in the repository.
- [~] Figure 4. Poole–Frenkel fit at low field and calculated Fowler–Nordheim line with a parameter band and field-deficit arrows, for one sweep (R3C1_D9) (`scripts/measured/fig04_trapped_charge.py`). Needs `MEAS_DIR`, the Figure 3 model cache and `figures/data/fig04_fn_band.csv`.
- [~] Figure 5. Expected result of two back-to-back sweeps, the first to 5 MV/cm (`scripts/measured/fig05_two_sweeps.py`). Prediction from R3C1_D9, with the Poole–Frenkel and tunneling currents shifted by the stored charge. It is an upper limit (Figure 6).
- [~] Figure 7. Ramp-rate series on one device, 0 to 20 V, fast to slow (`scripts/measured/fig07_ramp_rate.py`). Needs `RATE_DIR`.
- [~] Figure 8. Bracketed ramp-rate series on D5_R3C2 (same script, `FIG=fig08_ramp_rate_bracketed`).
- [~] Figure 9. Figure 8 sweeps shifted to the onset of sweep 1 (`scripts/measured/fig09_onset_aligned.py`).
- [~] Figure 10. Ramp rates from 0.09 to 15 V/s on D5_R3C2, step sizes 50–500 mV (`scripts/measured/fig10_step_size.py`). Needs `RATE_DIR` and `STEP_DIR`.
- [~] Figure 13. Constant-current stress at 100 nA (`scripts/measured/fig13_constant_current.py`). Needs `CCS_FILE`.
- [x] 1.25 nF on the gate line: non-triaxial cabling on the MCSMU probe. HV SMU triaxial path: at most 5.5 pF open (`docs/measurements/instrument_setup.md`, Section 3).
- [ ] Constant-current stress at 10 nA and 1 µA on fresh devices, and at 350 and 400 K: fluence-driven or time-driven trapping (Section 4.7).
- [~] Figure 12. Trapped charge, injected fluence and capture spectrum from the 100 s transient, with one example kinetic model (`scripts/measured/fig12_trapping_fit.py`). Needs `TRANSIENT_FILE`.
- [ ] 100 s transients at more voltages and at 350 and 400 K on fresh devices: field and temperature dependence of the capture spectrum (Section 4.6).
- [~] Figure 11. Current transients at 21 and 25 V, one device per run (`scripts/measured/fig11_transients.py`). Needs `SAMPLING_DIR`.
- [ ] Transients on fresh devices, one voltage per device, for a J–E curve at fixed early time (Section 4.4).
- [x] Transients from 1 ms with the MCSMU, SIMULTANEOUS output sequence, base voltage and wait factors 0 (Section 4.4).
- [ ] Measure the offset with the probe lifted, before and after a sweep series (`docs/measurements/measurement_comparison.md` Section 4.2).
- [~] Figure 6. Measured back-to-back sweeps on D1_R2C2 (35 V, then 50 V), with the Figure 5 expectation (`scripts/measured/fig06_two_sweeps_measured.py`). Needs `TWO_SWEEP_DIR`.

## 2. Framework document

- [ ] Add the step-by-step comparison of the Fowler–Nordheim formula with the classical model to Section 6.1.
- [ ] Add a literature source for each value in Section 3.1.

## 3. Model work

- [ ] Transfer-matrix check of the escape rate $\hbar\nu_iT$ against the level width $\Gamma_i$.
- [ ] Transfer-matrix check of the WKB transmission and its prefactor.
- [ ] Compare $Q_S(\psi_S)$ with the CHL SP-FD tables for matching parameters.
- [ ] Non-parabolicity of the GaN conduction band. $E_F - E_C(0)$ reaches 0.67 eV at 4 MV/cm.
- [ ] Report the barrier that a fit of the FN plot gives.

## 4. Comparison with measurement (`docs/measurements/measurement_comparison.md`)

- [ ] Decide steady-state or time-dependent treatment of oxide trapping.
- [ ] Decide the border-trap description (energy and depth distribution, capture model, current or charge only).
- [ ] Interface-trap density from the quasi-static C–V (CHL method).
- [ ] Request sweep timing, repeated sub-breakdown sweeps (Figure 5 and `docs/measurements/measurement_comparison.md` Section 4), post-stress C–V, I–t and temperature data.
- [ ] Charge after stress: record the delay between the end of the stress and the start of the quasi-static C–V (recabling time), and measure an I–V onset shift on the same device at a known delay (`docs/research_plan.md`, Section 6).
- [ ] Repeat the two-sweep test with a fixed current range, a recorded time per point and a series of wait times (`docs/measurements/measurement_comparison.md` Section 4.1).
- [ ] Decide what the measured $V_{FB}$ shift means: work functions or fixed interface charge (±0.17 MV/cm on the field axis).

## 5. Publication

Working message: a calculated Fowler–Nordheim reference, with no fitted parameters, separates the ideal tunneling current from charge trapping. Parameters fitted to DC sweeps depend on ramp rate and stress history, so they describe the measurement and not the material.

- [ ] Fit-failure analysis. Apply the classical fit, $\ln(J/F^2)$ against $1/F$, to the existing sweeps. Show how the fitted $\Delta E_C$ and $m_{ox}$ change with ramp rate (Figures 7–10), sweep history (fresh against preconditioned) and device. No new data needed.
- [ ] Early-time J–E curves on fresh devices (one voltage per device), compared in slope and magnitude with the calculated line and its parameter band.
- [ ] Measure the model inputs independently: $t_{ox}$ (ellipsometry or TEM), $V_{FB}$ from C–V on the same devices, $\Delta E_C$ (XPS or internal photoemission on this process).
- [ ] Image-force lowering. Include it or bound its effect; reviewers will ask (framework Section 11).
- [ ] GaN non-parabolicity and the transfer-matrix check (Section 3 of this list).
- [ ] Device statistics: at least two fresh devices per condition, from more than one area of the wafer.
- [ ] (Not in the first paper: the FN model explains the 300 K data within its parameter band; see `paper/README.md`.) Temperature series at 300, 350 and 400 K, two devices per condition, C–V at each temperature; 100–200 K only if the result is inconclusive, to exclude two-step tunneling and Poole–Frenkel conduction, to test whether capture is thermally activated, and to test a bake as a reset (Section 4.5). Calculated tunneling reference: `scripts/model/calc_temperature.py`.
- [ ] Repeated stress on one device against fresh devices: pre-existing traps or traps created by stress.
- [ ] Literature check: classical FN fits in Al₂O₃/GaN papers (range of fitted $\Delta E_C$ and $m_{ox}$); charge trapping during FN injection in SiO₂; fast pulsed I–V on high-k oxides.
- [ ] Choose the venue (J. Appl. Phys. or IEEE Trans. Electron Devices for the full paper, Appl. Phys. Lett. for a short version).

## 6. Fast measurement setup (B1500A)

- [x] First-sample delay: set by the instrument wait time, which depends on the current range (10 µA: 40 ms, 100 µA: 7 ms, 1 mA: 3.85 ms with the MCSMU). With the wait factors at 0 and SIMULTANEOUS output, the step is at t = 0 and data are valid from 1 ms. Was: I/V-t sampling starts 5–6 ms after the run begins with both the HP SMU and the MCSMU, also at a 0.1 ms interval. Test whether EasyEXPERT accepts a negative Hold Time with linear sampling below 2 ms (the B1500A command set allows approximately −0.1 ms to −90 ms in that mode, to be confirmed), so that sampling starts before the step.
- [x] MCSMU load fault: an HP SMU protector was still in the cable path. Replaced. Was: MCSMU run at 20 V (13:51:21) stopped after 11 points. The current was at the 100 µA compliance and the voltage rose slowly (13.7 V at 4.8 ms, about 0.6 V/ms). With the probe lifted the MCSMU still sits at 100 µA, so the fault is in the MCSMU path, not in the devices. Isolate it part by part (output with nothing attached, then the bare cable, then each adapter or switch, then the probe arm), and run the B1500A self-test. Recheck the devices that were measured with the MCSMU using the HV SMU, 0 to 5 V.
- [ ] Stop condition: the Enable Delay must be longer than the time of the first sample (approximately 5 ms), or the run stops at the first point during charging.
- [ ] If the sampling test cannot start earlier, use a pulsed sweep (VPULSE) with the MCSMU at 0.1, 1 and 10 ms pulse widths, one width per fresh device.

## 7. Later discussions

- [ ] Franz two-band dispersion (framework Section 6.3).
- [ ] Conservation of the in-plane momentum (framework Section 7.8).
- [ ] Image-force lowering. On hold (framework Section 11).
- [ ] Stage 3. Interface states, border traps, defective GaOₓ interlayer (framework Section 12).

---

## 8. Assumptions to double-check

"Source" tells where the current value comes from. "User" means the device description in the project discussion. "Typical" means a typical literature value that has no citation yet. "Assumed" means a placeholder.

### 5.1 Device structure

| Check | Item | Current value | Source | How to check |
|---|---|---|---|---|
| [ ] | Oxide thickness | 55 nm | User | Ellipsometry or TEM. $C_{ox}$ from accumulation C–V must include the quantum correction. |
| [ ] | Oxide deposition and anneal | ALD Al₂O₃, amorphous, no anneal specified | Assumed | Process record. The anneal changes $\varepsilon_{ox}$, $\Delta E_C$, $E_g^{ox}$ and can crystallize the film. |
| [ ] | Gate metal stack | Ni | User | Process record. A Ni/Au stack does not change the model. |
| [ ] | Gate diameter | Not needed for $J$ | Unknown | Mask layout. Needed for current $I$ and for current spreading. |
| [ ] | Drift-layer doping | $10^{16}\ \mathrm{cm^{-3}}$, Si | User | C–V doping profile, $1/C^2$ against $V_G$. |
| [ ] | Drift-layer thickness | 10 µm | User | Growth record. |
| [ ] | Doping uniform up to the interface | Yes | Assumed | SIMS or a near-surface C–V profile. In SiC, the CHL analysis needed a donor-rich layer at the interface. |
| [ ] | Substrate doping | $10^{18}\ \mathrm{cm^{-3}}$ | User | Wafer data sheet. |
| [ ] | Substrate thickness | 350 µm | Assumed | Wafer data sheet or measurement. |
| [ ] | Substrate electron mobility | 250 cm²/(V·s) | Assumed | Wafer data sheet (resistivity). |
| [ ] | Back-contact specific resistance | $10^{-4}$ Ω·cm² | Assumed | TLM data, or a typical value for the contact metal. |
| [ ] | Surface polarity | Ga-face (0001) | User | Wafer data sheet. |
| [ ] | Interlayer between Al₂O₃ and GaN | None | Assumed | TEM or XPS. A GaOₓ interlayer is a Stage 3 item. |
| [ ] | Temperature | 300 K | Assumed | Measurement conditions. |

### 5.2 Material parameters

| Check | Symbol | Quantity | Current value | Range | Source | Note |
|---|---|---|---|---|---|---|
| [ ] | $\Delta E_C$ | Al₂O₃/GaN conduction-band offset | 2.1 eV | 1.6 – 2.5 eV | Typical | Largest effect on $J$. Depends on the process and the method of measurement. |
| [ ] | $m_{ox}$ | Electron mass in Al₂O₃ at the conduction-band edge | 0.35 $m_0$ | 0.2 – 0.45 $m_0$ | Typical | Most reports fit it with a parabolic dispersion. Such values are not the Franz mass. |
| [ ] | $E_g^{ox}$ | Al₂O₃ band gap | 6.7 eV | 6.4 – 7.0 eV | Typical | Used in the Franz dispersion. |
| [x] | $\varepsilon_{ox}$ | Al₂O₃ static relative permittivity | 9.0 (default); 8.02 for the measured devices | 7.5 – 9.5 | Fit to quasi-static C–V | 8.02 ± 0.07 with $t_{ox}$ = 55 nm (`docs/measurements/measurement_comparison.md`). |
| [ ] | $\varepsilon_{ox,\infty}$ | Al₂O₃ optical relative permittivity | 3.1 | 2.7 – 3.1 | Typical | Image force only (on hold). |
| [ ] | $E_g$ | GaN band gap, 300 K | 3.42 eV | 3.39 – 3.44 eV | Typical | Figure 2 only. |
| [ ] | $\chi_s$ | GaN electron affinity | 4.1 eV | 3.6 – 4.3 eV | Typical | Sets $V_{FB}$. |
| [ ] | $\varepsilon_s$ | GaN static relative permittivity along $c$ | 9.5 | 8.9 – 10.4 | Typical | Reports for the $c$-axis component range from 9.5 to 10.4. |
| [ ] | $\varepsilon_{s,\infty}$ | GaN optical relative permittivity | 5.35 | 5.2 – 5.4 | Typical | Image force only (on hold). |
| [ ] | $m_z$ | GaN electron mass along $c$ | 0.20 $m_0$ | 0.19 – 0.22 $m_0$ | Typical | Confinement mass. |
| [ ] | $m_d$ | GaN in-plane electron mass | 0.20 $m_0$ | 0.20 – 0.23 $m_0$ | Typical | 2D density of states and in-plane momentum. |
| [ ] | $\alpha_{np}$ | GaN non-parabolicity | 0 | 0.19 – 0.37 eV⁻¹ | Assumed | See Section 3 of this list. |
| [ ] | $E_d$ | Si donor ionization energy in GaN | 17 meV | 12 – 30 meV | Typical | Small effect at 300 K. |
| [ ] | $g_D$ | Donor degeneracy factor | 2 | | Typical | |
| [ ] | $\mu_n$ | Drift-layer electron mobility | 1000 cm²/(V·s) | 500 – 1200 | Typical | Series resistance only. |
| [ ] | $P_{sp}$ | GaN spontaneous polarization | −0.029 C/m² | −0.029 to −0.034 | Typical | Enters only through $Q_{int}$. |
| [ ] | $\Phi_M$ | Ni work function | 5.15 eV | 5.0 – 5.35 eV | Typical | The effective value on Al₂O₃ can differ from the vacuum value. |

### 5.3 Interface and oxide charge

| Check | Item | Current value | How to check |
|---|---|---|---|
| [ ] | Net fixed interface charge $Q_{int}$ | 0, full compensation of the polarization charge | Measured $V_{FB}$ against the calculated 0.91 V. |
| [ ] | Interface states | None | C–V and conductance data. Stage 3. |
| [ ] | Oxide bulk charge and border traps | None | C–V hysteresis. Stage 3. |

### 5.4 Model assumptions

| Check | Assumption | How to check |
|---|---|---|
| [ ] | GaN is in equilibrium with one Fermi level during tunneling. | The escape rate per electron is more than three orders below $\nu_0$ up to $10^3$ A/cm². Confirm for the final parameters. |
| [ ] | Tunneling is elastic. | Literature on Al₂O₃ leakage. Trap-assisted paths are a Stage 3 item. |
| [ ] | WKB transmission is valid. | Transfer-matrix check (Section 3 of this list). |
| [ ] | The GaN conduction band is parabolic. | Non-parabolic model (Section 3 of this list). |
| [ ] | The Al₂O₃ dispersion is the symmetric Franz form. | Later discussion. Data on the Al₂O₃ valence-band mass. |
| [ ] | The in-plane momentum is conserved. | Later discussion. |
| [ ] | The oxide penetration region uses the parabolic mass. | Compare $E_0$ with a Franz-matched mass. 1–2 % of the electrons are in the oxide. |
| [ ] | Holes are absent. | Valid in accumulation. |
| [ ] | The oxide field is uniform. | Valid without oxide charge. |
| [ ] | The series resistance is a constant. | Valid while the drop is small. Section 8 of the framework. |
| [ ] | No image force. | On hold. |

### 5.5 Numerical settings

These settings pass the validation tests in `tests/test_validation.py`. They need a new check only if the device changes.

| Check | Setting | Value | Test |
|---|---|---|---|
| [x] | Mesh spacing near the interface | 0.02 nm, growth 1.05, maximum 0.25 nm | Half spacing changes $J$ by 1.5 %. |
| [x] | GaN domain length | $12\,L_D$ = 442 nm | Neutral bulk test. |
| [x] | Top of the energy window | $E_F + 30\,kT$, or half the barrier at $E_F$ | $40\,kT$ changes $J$ by less than 0.1 %. |
| [x] | Classical density near the wall | Last 30 nm | Flat-band and depletion tests. |
| [x] | Closed boundary in the oxide | $\int\kappa\,dx \le 8$ at $E_F$ | Gauss's-law test. A transfer-matrix check is still open. |
