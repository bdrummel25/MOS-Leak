# Comparison with measured J–E data (2026-12-01 data set)

This note compares the Stage 1 model with measured I–V data and organizes the discrepancies. It is a working document for discussion. It does not change the model.

Figure 3 (`scripts/fig03_JE_measured.py`) shows the comparison. The raw data are not in the repository. The script reads them from the folder in the environment variable `MEAS_DIR`.

---

## 1. Data and conversion to oxide field

| Item | Value |
|---|---|
| Devices | Six I–V sweeps on five Ni / ALD Al₂O₃ / n-GaN capacitors (R2C2 twice, R3C1_D8, R3C1_D9, R4C1_D0, R4C1_D1). The two R2C2 sweeps are almost identical, so the second sweep was probably on a fresh dot with the same label. |
| Gate diameter | 275 µm, area $5.94\times10^{-4}$ cm² |
| I–V sweep | B1500A staircase, 0 to 50 V, steps of 0.1 or 0.25 V, no hold or delay time, compliance 1 or 8 mA. The files have no time data. The ramp rate was approximately 10 V/s (estimate from the operator). The timestamps give a lower limit of 1.3 V/s. |
| Noise level | 3 pA ($5\times10^{-9}$ A/cm²). The current is read after each step, so the displacement current $C\,dV/dt$ does not set the floor. |
| Quasi-static C–V | −10 V to +10 V and back, 20 sweeps on R1C3, R2C2, R3C1 and R4C2 |
| $V_{FB}$ | 1.86 V (given). The model value with the default work functions is 0.91 V. |
| $\varepsilon_{ox}$ | 8.02 ± 0.07 for $t_{ox}$ = 55 nm. The fit uses the accumulation capacitance from +6 to +10 V with the Schrödinger–Poisson series capacitance of the GaN. The fit error is 0.25 % rms. At +10 V the measured capacitance is 0.973 $C_{ox}$. |
| Series resistance | $r_S/A$ = 2.7 Ω. The drop is below 30 mV at all currents before breakdown, so it is negligible. |

The data and the model use the same conversion from $V_G$ to $F_{ox}$ (framework Section 4.2), with no fixed interface charge. The shift of $V_{FB}$ from 0.91 V to 1.86 V is assigned to the work-function difference. If a fixed negative interface charge of $7.6\times10^{11}$ cm⁻² causes the shift instead, every field in this note increases by 0.17 MV/cm.

---

## 2. Observations

The measured curves fall into four regions. The six devices agree closely in regions I to III.

| Region | $F_{ox}$ (MV/cm) | Measured $J$ (A/cm²) | Measured slope (decades per MV/cm) | Model slope | Observation |
|---|---|---|---|---|---|
| I | 2.0 – 2.6 | $5\times10^{-8}$ – $2\times10^{-6}$ | 1.7 – 3.2 | 7.8 | Measured current is above the model. Slope is much smaller. |
| II | 2.6 – 3.2 | $2\times10^{-6}$ – $3\times10^{-4}$ | 3.4 – 3.9 | 5.3 | Measured and model currents agree within a factor of 2 to 3, with no fit. |
| III | 3.3 – 5.2 | $10^{-3}$ – $2\times10^{-2}$ | 0.6 – 0.9 | 3 – 5 | Current nearly saturates. Small steps and drops in $J$ appear. At 4.4 MV/cm the model is 3 orders of magnitude higher. |
| IV | 5.2 – 8.0 | $2\times10^{-2}$ – 10 | 1.1 – 1.3 | | Steady rise up to hard breakdown. |

**Breakdown.** Hard breakdown occurs at 5.25, 6.16, 6.25, 6.34, 7.38 and 7.96 MV/cm. After breakdown the devices conduct through 2.2–3 kΩ.

**Field deficit in region III.** At each measured current, the model gives the same current at a lower field. The difference is 0.68–0.73 MV/cm at 4.0 MV/cm and 0.97–1.03 MV/cm at 4.4 MV/cm, for all six devices.

**C–V hysteresis.** In every quasi-static C–V sweep, the down sweep from +10 V is shifted to positive voltage. At $C = 0.5\,C_{max}$ the shift is +0.5 to +1.2 V. This shift corresponds to $4$ – $10\times10^{11}$ cm⁻² of negative charge at the interface. The second sweep on each device has a smaller shift (0.6–0.8 V instead of 0.9–1.2 V), and its up sweep starts 0.4–0.6 V more positive. Thus part of the charge stays trapped after the sweep to −10 V. At +10 V the oxide field is approximately 1.2 MV/cm, and no tunneling current is measurable. The electrons that are trapped in the C–V sweep therefore come from the GaN accumulation layer by direct exchange, not from Fowler–Nordheim injection.

---

## 3. Candidate explanations

The model has no traps and no oxide charge. Each candidate below breaks one of these assumptions. The list gives what each one does, the region that it can explain, where it enters the framework, and a measurement that tests it.

### 3.1 Negative charge trapped in the oxide bulk (from injected electrons)

- **Effect.** Electrons that tunnel into the Al₂O₃ conduction band can be captured by bulk traps. The trapped negative charge reduces the field at the GaN interface for a given $V_G$. The current then increases more slowly than the model, or saturates.
- **Size.** The region III deficit of 1.0 MV/cm needs $4.2\times10^{12}$ cm⁻² if the charge is at the interface, and $8.4\times10^{12}$ cm⁻² if its centroid is at mid-oxide. The charge that is needed increases with the injected fluence, as first-order capture predicts.
- **Regions.** III, and the steps and drops in $J$.
- **Framework.** Poisson's equation extends into the oxide with a trapped charge density $\rho_t(x)$. $U_{ox}(x)$ becomes non-linear, and the WKB integral uses the mesh. The trapped charge depends on the history: $dn_t/dt = (J/q)\,\sigma\,(N_t - n_t)$. The model then needs the time of each measured point, not only its voltage.
- **Test.** Two sweeps on the same device without breakdown, for example to 30 V. A lower current on the second sweep shows trapping. A C–V measurement after the I–V stress gives the trapped charge. Constant-voltage I–t measurements give the capture kinetics.

### 3.2 Border traps (near-interface oxide traps)

- **Effect.** Traps within approximately 1–3 nm of the interface exchange electrons with the GaN accumulation layer by direct tunneling. In accumulation, $E_F$ is far above their levels, and they fill. Their negative charge sits close to the interface, where it has the largest effect on the interface field (Section 3.1).
- **Evidence.** The C–V hysteresis traps 4–10×10¹¹ cm⁻² at fields where no tunneling current flows. This is the behavior of border traps.
- **Size.** $10^{12}$ cm⁻² at the interface reduces the interface field by 0.23 MV/cm. The C–V hysteresis alone accounts for 0.1–0.2 MV/cm.
- **Regions.** A part of III. Border traps can also give a trap-assisted path for current, which adds to region I.
- **Framework.** A trap density $N_{bt}(E, x)$ in the oxide penetration region. The occupation follows the GaN Fermi level with a tunneling time constant $\tau(x) = \tau_0\exp(2\kappa x)$. The charge enters Poisson's equation in the oxide. A trap-assisted current needs a two-step tunneling rate (GaN to trap to oxide conduction band or gate).
- **Test.** Frequency dispersion of C–V in accumulation. Hysteresis against the maximum C–V voltage and the sweep rate.

### 3.3 Interface traps

- **Effect.** Interface states take charge that would otherwise be free electrons in the accumulation layer. At a given $F_{ox}$, the free sheet density $N_s$ is then smaller, $E_F$ is lower and $J$ is lower. Interface states also change the conversion from $V_G$ to $F_{ox}$ through the term $\Delta V_{IT}$ in energy conservation.
- **Note.** In strong accumulation, $E_F$ is 0.4–0.7 eV above the interface conduction-band edge. Only interface states at those energies matter here, including states that are resonant with the conduction band.
- **Regions.** All regions, through the field conversion. Interface states cannot explain the saturation in region III by themselves, because they fill early in accumulation.
- **Framework.** $Q_{it}(\psi_S)$ in Gauss's law and energy conservation (framework Section 12). The quasi-static C–V gives $D_{it}$ with the CHL method.
- **Test.** CHL or High-Low analysis of the C–V data.

### 3.4 Other causes that are not trapping

| Cause | Effect | Region | Test |
|---|---|---|---|
| Trap-assisted tunneling or Poole–Frenkel conduction through bulk traps | Extra current with a small slope | I, IV | Temperature dependence. Fowler–Nordheim current depends weakly on temperature, and these mechanisms depend strongly on it. See Section 3.5. |
| Transient current from charging of slow traps | Extra current that depends on the sweep timing | Offset in accumulation | The external circuit sees only the fraction $d/t_{ox}$ of the charge that moves into a trap at depth $d$. For border traps at an estimated ramp rate of 10 V/s, this current is 2–3 pA. It explains the 2–4 pA offset between 3 and 12 V, but it is 20–1000 times too small for region I. |
| Positive charge from impact ionization or anode hole injection | Current increases faster near breakdown | IV | Post-stress C–V shift in the negative direction |
| $\Delta E_C$ and $m_{ox}$ | Shift and slope of the model curve | II | Fit in region II only, after trapping is controlled |
| Assignment of the $V_{FB}$ shift | ±0.17 MV/cm on the field axis | All | Work-function and $V_{FB}$ data from a thickness series |
| Image force | Lower barrier, higher model current | II | On hold (framework Section 11) |

### 3.5 Poole–Frenkel conduction

**Mechanism.** An electron in a bulk oxide trap escapes into the Al₂O₃ conduction band by thermal emission. The trap is charged when it is empty, so it holds the electron with a Coulomb potential. The field lowers this barrier.

$$
J_{PF} = q\,n_t\,\mu\,F\,\exp\!\left[-\frac{q}{kT}\left(\phi_t - \sqrt{\frac{qF}{\pi\varepsilon_0\varepsilon_r}}\right)\right]
$$

$n_t$ is the density of trapped electrons and $\mu$ is their mobility in the oxide. $\phi_t$ is the trap depth below the Al₂O₃ conduction band. $\varepsilon_r$ is the permittivity that the escaping electron sees. Emission is fast compared with ionic motion, so $\varepsilon_r$ should be the optical value, approximately 3 for Al₂O₃ (framework Section 11.2).

Fowler–Nordheim current is limited by injection at the GaN interface. Poole–Frenkel current is limited by transport through the oxide bulk. Poole–Frenkel conduction needs traps, so it is a defect mechanism, and it is not part of the ideal model.

**Slope test.** If the current is Poole–Frenkel conduction, $\ln(J/F)$ is linear in $\sqrt{F}$. The slope $s$ gives the permittivity, $\varepsilon_r = (q/\pi\varepsilon_0)\,(q/kTs)^2$. The test uses the oxide field from Section 1 at 300 K. The values in the table come from single sweeps with all points above zero current, as a first check by region.

| Region | $F_{ox}$ (MV/cm) | $\varepsilon_r$ from the slope | Reading |
|---|---|---|---|
| I | 2.0 – 2.6 | 2.1 – 3.2 (five sweeps), 8.6 (one sweep) | Agrees with the optical value, so it agrees with Poole–Frenkel conduction. The fit below refines this value. |
| II | 2.6 – 3.2 | 1.0 – 1.3 | Not physical. The slope is too steep for Poole–Frenkel conduction, which agrees with tunneling. |
| III | 3.8 – 5.0 | 14 – 33 | Not physical. This is the trapping plateau. |
| IV | 5.5 – 7.0 | 4.2 – 6.2 | Between the optical and static values. The test does not decide. The fit below gives 5.7 for R4C1_D0. |

**Fit in region I (Figure 4).** `scripts/fig04_poole_frenkel.py` fits $\ln(J/F) = a + b\sqrt{F}$ to one sweep, R4C1_D0, from 2.0 to 2.6 MV/cm. It uses the 33 points above 10 times the noise level (30 pA). The fit gives $\varepsilon_r$ = 3.0, which is the optical permittivity of Al₂O₃. Figure 4(a) shows the fit with the Fowler–Nordheim model. Above 2.6 MV/cm the measured current rises faster than the extended Poole–Frenkel line and turns toward the Fowler–Nordheim model. At one temperature the intercept $a$ cannot separate the trap depth from the density and mobility of the trapped electrons.

**Fit in region IV (Figure 4).** The same script fits R4C1_D0 from 5.3 to 6.1 MV/cm, just below its breakdown at 6.16 MV/cm. It uses 45 points. The fit gives $\varepsilon_r$ = 5.7. This value lies between the optical value (approximately 3) and the static value from C–V (8.0). Thus region IV does not show a clean Poole–Frenkel signature. Two causes can give this result. First, the current may be a mix of mechanisms. Second, the field axis does not include trapped charge. If the trapped charge changes across the fit range, the true field at the conducting traps differs from the axis value, and the slope changes. Temperature data and post-stress C–V are necessary to decide.

The sweep that reaches the highest field (the first R2C2 sweep, 7.96 MV/cm) is not suitable. Its current rises above the noise only at 2.42 MV/cm, and from there its local slope gives $\varepsilon_r \approx 1$, which agrees with tunneling. In the other sweeps the local value of $\varepsilon_r$ falls steadily with field. For example, in R3C1_D9 it falls from 6 near 2.0 MV/cm to 1.3 near 2.7 MV/cm. Thus no sweep has a wide range with a constant Poole–Frenkel slope. The value near 3 holds for the 2.0–2.6 MV/cm window, and the temperature data remain the necessary test.

Schottky emission over the GaN/Al₂O₃ barrier does not fit region I. For the same slope it gives $\varepsilon_r \approx 0.7$, and the barrier at $E_F$ is 1.4–1.7 eV high.

A slope test at one temperature can rule Poole–Frenkel conduction out, but it cannot prove it. Proof needs the temperature dependence. The activation energy of a Poole–Frenkel current falls linearly with $\sqrt{F}$, and that slope gives $\varepsilon_r$ a second time. A Fowler–Nordheim current depends weakly on temperature.

**Size.** With $\varepsilon_r = 3$, the barrier lowering is 0.62 eV at 2 MV/cm, 0.88 eV at 4 MV/cm and 1.07 eV at 6 MV/cm. Emission is significant on the time scale of a 10 V/s ramp when $\phi_t$ is roughly 1.0–1.4 eV at 2 MV/cm. This range is an order-of-magnitude estimate with a typical attempt frequency, not a fit.

**Role in the picture.** Poole–Frenkel emission is the escape step in two defect processes.

1. *Region I: a two-step leakage path.* An electron tunnels from the GaN into a border trap or a GaOₓ trap (Section 3.2). It then escapes into the Al₂O₃ conduction band by Poole–Frenkel emission. This path has a smaller field dependence than Fowler–Nordheim tunneling, which agrees with the excess current and the small slope in region I.
2. *Regions III and IV: the balance of trapped charge.* Bulk traps capture electrons from the Fowler–Nordheim current at the rate $\sigma J/q$ (Section 3.1). They release them by Poole–Frenkel emission at the rate $e_{PF}(F)$, which rises steeply with $\sqrt{F}$. The filled fraction in steady state is
$$
\frac{n_t}{N_t} = \frac{\sigma J/q}{\sigma J/q + e_{PF}(F)} .
$$
On the plateau (region III), capture is faster than emission. Trapped charge builds up, and the interface field stops rising. At higher field (region IV), emission catches up and the traps start to empty. The field deficit then shrinks, and the current rises again. This sequence would explain the S-shape of the measured curves. It is a hypothesis, and it needs the ramp-rate and temperature data as a test.

**Framework.** Poole–Frenkel conduction belongs to Stage 3 with the other trap effects. It enters as the emission rate in the bulk-trap occupation and as the second step of the trap-assisted current. The ideal Fowler–Nordheim model does not change.

**Test.** I–V at several temperatures, for example 300–450 K, with the ramp rate held constant. Compare $\ln(J/F)$ against $\sqrt{F}$ and the activation energy against $\sqrt{F}$ in regions I and IV.

---

## 4. Questions to settle before the model changes

1. **Steady state or time-dependent.** Oxide trapping (Section 3.1) depends on the injected charge, so a steady-state J–E model cannot reproduce region III. A time-stepping model follows the sweep. It needs the time of each point. The data files contain voltage and current only.
2. **What to fit.** Region II is the only region where the ideal model applies. A fit of $\Delta E_C$ and $m_{ox}$ there is possible. It will absorb any trapped charge that is present at those fields.
3. **Border-trap description.** The choices are the energy and depth distribution of $N_{bt}$, the capture model (elastic tunneling, or multiphonon capture as in the CHL work), and whether the traps carry current or only charge.
4. **Order of work.** One proposed order: (a) interface and border-trap charge in the electrostatics, (b) oxide trapping with time stepping, (c) trap-assisted current.
5. **Additional measurements.** Repeated sub-breakdown I–V sweeps on one device, C–V after I–V stress, constant-voltage I–t, sweep-rate dependence, and temperature dependence.
