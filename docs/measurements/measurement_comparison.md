# Comparison with measured J–E data (2026-12-01 data set)

This note compares the Stage 1 model with measured I–V data and organizes the discrepancies. It is a working document for discussion. It does not change the model.

Figure 3 (`scripts/measured/fig03_JE_measured.py`) shows the comparison. The raw data are not in the repository. The script reads them from the folder in the environment variable `MEAS_DIR`.

---

## 1. Data and conversion to oxide field

| Item | Value |
|---|---|
| Devices | Six I–V sweeps on five Ni / ALD Al₂O₃ / n-GaN capacitors (R2C2 twice, R3C1_D8, R3C1_D9, R4C1_D0, R4C1_D1). The two R2C2 sweeps are almost identical, so the second sweep was probably on a fresh dot with the same label. |
| Gate diameter | 275 µm, area $5.94\times10^{-4}$ cm² |
| I–V sweep | B1500A staircase, 0 to 50 V, steps of 0.1 or 0.25 V, no hold or delay time, compliance 1 or 8 mA. The files have no time data. The ramp rate was approximately 10 V/s (estimate from the operator). The timestamps give a lower limit of 1.3 V/s. |
| Noise level | 3 pA ($5\times10^{-9}$ A/cm²). The current is read after each step, so the displacement current $C\,dV/dt$ does not set the floor. |
| Current offset | The instrument adds a constant current offset of a few picoamperes, with a different value in each sweep (+1.9 to +3.7 pA in the six sweeps above, +0.8 and −2.2 pA in the two sweeps of Section 4.1). Each script subtracts the median current over 0–9 V from its sweep (`remove_offset` in `scripts/measured/fig03_JE_measured.py`). In this window $F_{axis}$ is below 1.3 MV/cm and the calculated tunneling current is below $10^{-20}$ A, so the true mean current is zero. |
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


**Why the data fall below the Fowler–Nordheim line.** The tunneling current, the Poole–Frenkel current and the noise are parallel contributions, so their currents add. Thus the measured current cannot be less than the tunneling current at the true field at the GaN interface, $F_{int}$. The field axis of Figures 3 and 4 is not $F_{int}$. It comes from $V_G$ with the assumption that the oxide holds no charge (Section 1). Call this value $F_{axis}$. If the oxide holds trapped electrons, the gate voltage also supports this charge. At the same $V_G$, the GaN then holds fewer electrons, and $F_{int} < F_{axis}$. The tunneling current depends on $F_{int}$, but the plot places each point at $F_{axis}$. The lower bound is therefore $J_{meas} \ge J_{FN}(F_{int})$, which can lie far below the plotted line $J_{FN}(F_{axis})$. Data below the line show that $F_{int} < F_{axis}$. The plateau needs a difference of 0.7–1.0 MV/cm, which is 3–4×10¹² cm⁻² of negative charge near the interface.

The difference appears only at higher field because the trapped charge comes from injected electrons, and the injection rises exponentially with field. The table gives the injected charge for R4C1_D0 at the estimated ramp rate of 10 V/s.

| $F_{axis}$ (MV/cm) | Injected electrons (cm⁻²) |
|---|---|
| 2.6 | 1×10¹² |
| 3.0 | 2×10¹³ |
| 3.3 | 2×10¹⁴ |
| 4.0 | 5×10¹⁵ |
| 4.4 | 2×10¹⁶ |

Up to approximately 3 MV/cm, too few electrons have passed through the oxide to trap 10¹² cm⁻², even if all were captured. The border traps hold some charge from the start, but only 0.1–0.2 MV/cm worth. Thus $F_{int} \approx F_{axis}$, and the data lie on or above the line. From 3.3 to 4.4 MV/cm the injected charge increases by a factor of 100. If one electron in $10^4$ to $10^3$ is captured, 3–4×10¹² cm⁻² builds up by 4–4.4 MV/cm. Then $F_{int}$ falls behind $F_{axis}$, and the data leave the line.

Other causes do not fit. Errors in $\Delta E_C$ or $m_{ox}$ move the whole line. They cannot give agreement at 2.6–3.2 MV/cm and a deficit of three orders of magnitude at 4.4 MV/cm. Series resistance and electron supply are excluded by large margins. Bulk-limited conduction (Section 3.5, case 3) also acts through space charge near the GaN, so it is a second way to make $F_{int} < F_{axis}$.

The Fowler–Nordheim line is a lower bound only on a true interface-field axis. On the gate-voltage axis, data below the line measure the charge that the oxide stores. A C–V measurement after a sweep that stops on the plateau tests this directly. With $C_{ox}$ = 129 nF/cm², 3–4×10¹² cm⁻² at the interface gives a flat-band shift of +3.7 to +5 V.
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
| Transient current from charging of slow traps | Extra current that depends on the sweep timing | Offset in accumulation | The external circuit sees only the fraction $d/t_{ox}$ of the charge that moves into a trap at depth $d$. For border traps at an estimated ramp rate of 10 V/s, this current is 2–3 pA. That is the size of the instrument offset, which the analysis subtracts (Section 1), and it is 20–1000 times too small for region I. |
| Positive charge from impact ionization or anode hole injection | Current increases faster near breakdown | IV | Post-stress C–V shift in the negative direction |
| $\Delta E_C$ and $m_{ox}$ | Shift and slope of the model curve | II | Fit in region II only, after trapping is controlled |
| Assignment of the $V_{FB}$ shift | ±0.17 MV/cm on the field axis | All | Work-function and $V_{FB}$ data from a thickness series |
| Image force | Lower barrier, higher model current | II | On hold (framework Section 11) |

### 3.5 Poole–Frenkel conduction

**How Poole–Frenkel conduction works.** The current comes from electrons that escape from traps in the oxide, with help from the field.

1. *The trap.* A defect in the oxide has an energy level in the band gap. A trapped electron sits $\phi_t$ below the Al₂O₃ conduction band. A Poole–Frenkel trap is positive when it is empty. The trapped electron therefore feels a Coulomb attraction, with the potential energy $-q^2/(4\pi\varepsilon_0\varepsilon_r r)$ at distance $r$.
2. *Escape without a field.* The electron leaves only by thermal energy, at the rate $\nu\exp(-q\phi_t/kT)$. Here $\nu \approx 10^{13}\ \mathrm{s^{-1}}$ is the attempt frequency. For $\phi_t$ = 1.2 eV at 300 K, the electron escapes approximately once per $10^7$ s.
3. *The field lowers the barrier.* The field adds $-qFr$ to the potential. On the downhill side, the Coulomb attraction and the field balance at some distance from the trap. The barrier maximum is there, lower than $\phi_t$ by
$$
\Delta\phi = \sqrt{\frac{qF}{\pi\varepsilon_0\varepsilon_r}} .
$$
The lowering goes as $\sqrt{F}$ because it comes from the crossing of a $1/r$ potential with a straight line. For $\varepsilon_r$ = 3, $\Delta\phi$ is 0.62 eV at 2 MV/cm and 0.88 eV at 4 MV/cm.
4. *The current.* The escape rate becomes $\nu\exp[-q(\phi_t - \Delta\phi)/kT]$. An emitted electron moves in the conduction band until it is trapped again, and then the process repeats. The current is the product of the trapped-electron density, their mobility, the field and the escape factor.
$$
J_{PF} = q\,n_t\,\mu\,F\,\exp\!\left[-\frac{q}{kT}\left(\phi_t - \sqrt{\frac{qF}{\pi\varepsilon_0\varepsilon_r}}\right)\right]
$$
5. *The permittivity.* The electron escapes faster than ions can move, so only the electron clouds polarize. Thus $\varepsilon_r$ should be the optical value, approximately 3 for Al₂O₃, and not the static value of 8.0 (framework Section 11.2).

| | Poole–Frenkel | Fowler–Nordheim |
|---|---|---|
| Limiting step | Escape from traps in the oxide bulk | Tunneling into the oxide at the GaN interface |
| How the electron passes the barrier | Thermal emission over a lowered barrier | Tunneling through a triangular barrier |
| Needs defects | Yes | No |
| Field dependence | $\exp(\sqrt{F})$ | $\exp(-B/F)$ |
| Temperature dependence | Strong | Weak |

Schottky emission is thermal emission over the barrier at an interface, with image-force lowering. Its lowering is $\sqrt{qF/4\pi\varepsilon_0\varepsilon_r}$, which is half the Poole–Frenkel value. For this reason the same slope gives different values of $\varepsilon_r$ for the two mechanisms.

Poole–Frenkel conduction needs traps, so it is a defect mechanism, and it is not part of the ideal model.

**Slope test.** If the current is Poole–Frenkel conduction, $\ln(J/F)$ is linear in $\sqrt{F}$. The slope $s$ gives the permittivity, $\varepsilon_r = (q/\pi\varepsilon_0)\,(q/kTs)^2$. The test uses the oxide field from Section 1 at 300 K. The values in the table come from single sweeps with all points above zero current, as a first check by region.

| Region | $F_{ox}$ (MV/cm) | $\varepsilon_r$ from the slope | Reading |
|---|---|---|---|
| I | 2.0 – 2.6 | 2.1 – 3.2 (five sweeps), 8.6 (one sweep) | Agrees with the optical value, so it agrees with Poole–Frenkel conduction. The fit below refines this value. |
| II | 2.6 – 3.2 | 1.0 – 1.3 | Not physical. The slope is too steep for Poole–Frenkel conduction, which agrees with tunneling. |
| III | 3.8 – 5.0 | 14 – 33 | Not physical. This is the trapping plateau. |
| IV | 5.5 – 7.0 | 4.2 – 6.2 | Between the optical and static values. The test does not decide. The fit below gives 5.7 for R4C1_D0. |

**Analysis method (Figure 4).** The analysis fits only what can be seen directly and does not fit the tunneling current. `scripts/measured/fig04_trapped_charge.py` uses one sweep, R3C1_D9. Of the sweeps whose region-I fit gives $\varepsilon_r$ near 3 (R3C1_D9, R4C1_D0, R4C1_D1), it reaches the highest field before breakdown (6.34 MV/cm).

1. *Poole–Frenkel fit at low field only.* The fit of $\ln(J/F) = a + b\sqrt{F}$ uses 2.0–2.6 MV/cm and the 29 points above 30 pA after the offset subtraction. It gives $\varepsilon_r$ = 2.9, close to the optical value. Without the offset subtraction it gives 3.1. Tunneling is negligible here, so this is the only range where Poole–Frenkel conduction can be seen directly.
2. *Calculated Fowler–Nordheim line, not fitted.* The Stage 1 model gives the line with $\Delta E_C$ = 2.1 eV and $m_{ox}$ = 0.35 $m_0$. A fit would turn the plateau into an "effective barrier" or an "effective mass" that looks like a material property but contains the trapped charge. The band in Figure 4(a) shows $\Delta E_C$ = 2.0–2.2 eV with $m_{ox}$ = 0.30–0.40 $m_0$. The full literature ranges (1.6–2.5 eV and 0.2–0.45 $m_0$) move the line by approximately 17 orders of magnitude at 3 MV/cm, so a band over them would carry no information.
3. *Field deficit and equivalent trapped charge.* For each measured point above 2.6 MV/cm, $F_{int}$ is the field at which the calculated line gives the measured current. The field deficit $F_{axis} - F_{int}$ gives the equivalent trapped charge at the interface, $N_{eq} = \varepsilon_0\varepsilon_{ox}(F_{axis} - F_{int})/q$. The script writes these values to `figures/data/fig04_trapped_charge.csv`. Figure 4 shows the field deficit as arrows and does not plot $N_{eq}$. Charge deeper in the oxide would need a larger amount.

| $F_{axis}$ (MV/cm) | $N_{eq}$ (cm⁻²) | Range from the band |
|---|---|---|
| 3.0 | $0.7\times10^{12}$ | −0.8 to 2.2 $\times10^{12}$ |
| 3.5 | $1.6\times10^{12}$ | 0.0 to 3.3 $\times10^{12}$ |
| 4.0 | $3.1\times10^{12}$ | 1.3 to 4.8 $\times10^{12}$ |
| 4.4 | $4.5\times10^{12}$ | 2.7 to 6.2 $\times10^{12}$ |
| 5.0 | $6.8\times10^{12}$ | 5.0 to 8.6 $\times10^{12}$ |
| 6.0 | $1.0\times10^{13}$ | 0.8 to 1.2 $\times10^{13}$ |

Below 3.5 MV/cm the band includes zero, so the trapped charge there is not resolved. From 4 MV/cm upward it is resolved for any parameter set in the band. At 4.4 MV/cm the values agree with the plateau estimate in Section 2. At 6 MV/cm, $10^{13}$ cm⁻² at the interface would shift $V_{FB}$ by approximately +12 V, which a post-stress C–V can test.

**A test that does not depend on the parameters.** Any Fowler–Nordheim curve through a measured point $(F, J)$ has the slope $d\log_{10}J/dF \approx [\ln(AF^2/J) + 2]/(F\ln 10)$. Its prefactor $A$ enters only through a logarithm. At 10⁻² A/cm² and 4.4 MV/cm the slope is 2.1–2.6 decades per MV/cm for $A$ within a factor of 10 of the default. The measured slope there is 0.6–0.9. Thus no single set of tunneling parameters reproduces the shape of the plateau. The calculated model gives a similar result. At the currents of region IV (0.03–0.3 A/cm²) its slope is 3.1–3.6 decades per MV/cm, and the measured slope is 1.1–1.3.

**Region IV.** The low slope in region IV agrees with tunneling if the interface field rises only 0.35–0.4 times as fast as $F_{axis}$. The rest of each increase in gate voltage goes to more trapped charge, approximately $3\times10^{12}$ cm⁻² per MV/cm (table above). This is a continuation of the plateau mechanism, and it needs no second conduction mechanism. An earlier Poole–Frenkel fit to region IV of R4C1_D0 (5.3–6.1 MV/cm) gave $\varepsilon_r$ = 5.7. That value is not the optical permittivity, so the fit tests only the functional form and is not evidence for Poole–Frenkel conduction. A Poole–Frenkel current can control the current at high field only if transport through the bulk becomes the slow step (case 3 below) or if stress creates a connected trap network.

**Literature values of $\Delta E_C$ and $m_{ox}$.** The slope of a classical Fowler–Nordheim plot fixes only the product $\sqrt{m_{ox}}\,\phi_B^{3/2}$. Most reported values of $m_{ox}$ come from such fits with $\phi_B$ taken from elsewhere. They therefore absorb whatever the classical formula leaves out: trapping, the degenerate quantized emitter, the Franz dispersion and errors in the field conversion. A reported $m_{ox}$ is an effective number for one sample and one analysis. Values of $\Delta E_C$ from internal photoemission or XPS are independent of tunneling, although these methods have their own uncertainties. The $m_{ox}$ part of the band is therefore a systematic uncertainty. If a calibration becomes necessary, take $\Delta E_C$ from an independent measurement on these samples and determine $m_{ox}$ from region II only, with the full model.

The sweep that reaches the highest field (the first R2C2 sweep, 7.96 MV/cm) is not suitable. Its current rises above the noise only at 2.42 MV/cm, and from there its local slope gives $\varepsilon_r \approx 1$, which agrees with tunneling. In the other sweeps the local value of $\varepsilon_r$ falls steadily with field, because the change from Poole–Frenkel conduction to tunneling is gradual. For example, in R3C1_D9 it falls from 6 near 2.0 MV/cm to 1.3 near 2.7 MV/cm. Thus no sweep has a wide range with a constant Poole–Frenkel slope. The value near 3 holds for the 2.0–2.6 MV/cm window, and the temperature data remain the necessary test.

Schottky emission over the GaN/Al₂O₃ barrier does not fit region I. For the same slope it gives $\varepsilon_r \approx 0.7$, and the barrier at $E_F$ is 1.4–1.7 eV high.

A slope test at one temperature can rule Poole–Frenkel conduction out, but it cannot prove it. Proof needs the temperature dependence. The activation energy of a Poole–Frenkel current falls linearly with $\sqrt{F}$, and that slope gives $\varepsilon_r$ a second time. A Fowler–Nordheim current depends weakly on temperature.

**Size.** With $\varepsilon_r = 3$, the barrier lowering is 0.62 eV at 2 MV/cm, 0.88 eV at 4 MV/cm and 1.07 eV at 6 MV/cm. Emission is significant on the time scale of a 10 V/s ramp when $\phi_t$ is roughly 1.0–1.4 eV at 2 MV/cm. This range is an order-of-magnitude estimate with a typical attempt frequency, not a fit.

**Poole–Frenkel and Fowler–Nordheim: add, oppose or limit.** An electron that Poole–Frenkel emission releases is in the Al₂O₃ conduction band. A tunneled electron is also there. Both drift to the gate, and bulk traps can capture both on the way. Thus they share the same path after they enter the conduction band. Current continuity decides how the two mechanisms interact. In steady state, every electron that reaches the gate entered the oxide from the GaN. The source of the trapped electrons gives three cases.

1. *Poole–Frenkel as a second entry path: the currents add.* A trap near the GaN refills from the GaN by tunneling (Section 3.2). It then releases the electron into the conduction band by Poole–Frenkel emission. This is a second path from the GaN into the oxide, in parallel with direct tunneling, so the two currents add. At low field the trap path is larger, because direct tunneling is negligible. This is region I. Above approximately 2.6 MV/cm, direct tunneling grows faster and becomes the larger part. In this sense Fowler–Nordheim tunneling takes over from Poole–Frenkel conduction (Figure 4(a)). Neither mechanism suppresses the other.
2. *Poole–Frenkel in the oxide bulk: no added current, but release of stored charge.* A bulk trap captures a tunneled electron, holds it and emits it again. This delays the electron but does not change the steady current. It changes the stored negative charge (Section 3.1). Capture builds up charge, which lowers the field at the GaN interface and suppresses tunneling. Poole–Frenkel emission removes this charge, so it works against the suppression. The filled fraction in steady state is
$$
\frac{n_t}{N_t} = \frac{\sigma J/q}{\sigma J/q + e_{PF}(F)} ,
$$
where $\sigma J/q$ is the capture rate and $e_{PF}(F)$ is the Poole–Frenkel emission rate, which rises steeply with $\sqrt{F}$. On the plateau (region III), capture is faster than emission. Trapped charge builds up, and the interface field stops rising. At higher field (region IV), emission catches up and the traps start to empty. The field deficit then shrinks, and the current rises again. This sequence would explain the S-shape of the measured curves. It is a hypothesis.
3. *Bulk-limited conduction: Poole–Frenkel conduction controls the current.* If the traps are dense, electrons spend most of their transit time in traps. Transport through the bulk is then slower than injection at the GaN. Electrons pile up near the GaN, and the field there falls until the injection equals what the bulk can carry. The measured current is then the bulk current, and the tunneling current adjusts to it. In this case Poole–Frenkel conduction limits Fowler–Nordheim tunneling through space charge. This is the change from interface-limited to bulk-limited conduction. It is a second possible cause of the plateau.

Thus Poole–Frenkel conduction adds to tunneling in case 1, opposes the trapping that suppresses tunneling in case 2, and controls the current in case 3. Temperature data separate the cases. A bulk-limited current (case 3) has a large activation energy on the plateau. Simple capture (case 2) gives a plateau that depends weakly on temperature but strongly on the ramp rate.

**Framework.** Poole–Frenkel conduction belongs to Stage 3 with the other trap effects. It enters as the emission rate in the bulk-trap occupation and as the second step of the trap-assisted current. The ideal Fowler–Nordheim model does not change.

**Test.** I–V at several temperatures, for example 300–450 K, with the ramp rate held constant. Compare $\ln(J/F)$ against $\sqrt{F}$ and the activation energy against $\sqrt{F}$ in regions I and IV.

---

## 4. Proposed experiment: two back-to-back sweeps (Figure 5)

A first sweep stops below breakdown, at 5 MV/cm. A second sweep then runs to breakdown. If the plateau comes from trapped charge that stays in the oxide, the second sweep shows a memory of the first. `scripts/measured/fig05_two_sweeps.py` builds the expected result from the measured sweep R3C1_D9 and the calculated Fowler–Nordheim line.

- At 5 MV/cm the field deficit is 1.53 MV/cm. This deficit corresponds to $6.8\times10^{12}$ cm⁻² of negative charge at the interface, and to 8.4 V of gate voltage.
- Below 5 MV/cm the stored charge lowers the interface field by 1.53 MV/cm at every point. The tunneling current shifts by this amount. The Poole–Frenkel current also shifts, because its path starts with tunneling from the GaN into near-interface traps, so its electron supply and field follow the interface field. The second sweep is therefore the low-field part of the first sweep, Poole–Frenkel and then tunneling, moved to higher field by 1.53 MV/cm. Above the shifted Poole–Frenkel region it has the steep slope of tunneling (3–4 decades per MV/cm), not the plateau of the first sweep. This slope test does not depend on $\Delta E_C$ or $m_{ox}$.
- The Poole–Frenkel fit cannot stay unchanged on the $F_{axis}$ scale. Extended to 5 MV/cm it gives approximately $5\times10^{-2}$ A/cm², which is more than the measured $2.3\times10^{-2}$ A/cm². A parallel path cannot carry more than the total current, so this check supports the shift of the Poole–Frenkel current with the interface field.
- Above 5 MV/cm trapping resumes, and the second sweep joins the first-sweep curve.

The assumptions are as follows. No trapped charge escapes between the sweeps. The second sweep adds little new charge below 5 MV/cm. The breakdown field does not change. The Poole–Frenkel current comes from the region-I fit of the first sweep, shifted with the interface field.

Other outcomes have these meanings.

| Second sweep | Meaning |
|---|---|
| Repeats the first sweep | The plateau is not stored charge. It is charge that empties as fast as it fills, or bulk-limited conduction (Section 3.5, case 3). |
| Partial shift that shrinks with the wait time | Part of the charge escapes. The shift against wait time gives the escape kinetics. The shift against temperature gives the trap depths. |
| More current at low field | Stress created new traps (stress-induced leakage current). |
| Shift to lower field | Positive charge was created, for example by hole injection from the gate side. |

The measured breakdown fields are 5.25–7.96 MV/cm, so a first sweep to 6 MV/cm destroys some devices. Stress levels of 4, 4.5 and 5 MV/cm on fresh devices give the trapped charge against the injected charge with few failures. A suggested sequence for each device is C–V, I–V to the stress level, C–V, a fixed wait, I–V past the stress level, and C–V. The time of each I–V point should be recorded. A C–V after the stress gives the flat-band shift from the same charge. For injection from the GaN, the I–V shift and the C–V shift weight the charge position in the same way, so they should agree. The depth of the charge needs injection from the gate, which deep depletion of the GaN prevents.

### 4.1 Measured result on D1_R2C2 (Figure 6)

`scripts/measured/fig06_two_sweeps_measured.py` plots two measured sweeps on one capacitor. The raw files stay out of the repository. The script reads them from `TWO_SWEEP_DIR`. The field conversion is the same as in Figures 3–5 ($V_{FB}$ = 1.86 V, $\varepsilon_{ox}$ = 8.02). The printed numbers are in `figures/data/fig06_two_sweeps_measured.txt`.

**Conditions.** The first sweep goes from 0 to 35 V. The second sweep goes from 0 to 50 V. Both use 50 mV steps with no hold time and no delay time. The second sweep started approximately 4 s after the end of the first sweep (operator). The time stamps in the instrument files are end times (Section 4.2), and they are 28 s apart. The second sweep therefore took approximately 24 s for 845 points, or approximately 28 ms per point. At the same period the first sweep took approximately 20 s, so its mean ramp rate is approximately 1.8 V/s, not the 10 V/s estimated for the six sweeps above. The instrument offset (+0.8 pA in the first sweep, −2.2 pA in the second sweep) is subtracted (Section 1). The second sweep reached the 1 mA current limit at 39.3 V ($F_{axis}$ = 6.62 MV/cm). Hard breakdown followed at 40.2 V while the instrument held the current limit.

| Quantity | Value |
|---|---|
| End of first sweep | 35.0 V, $F_{axis}$ = 5.85 MV/cm, $J$ = 0.15 A/cm² |
| Shift expected with the Figure 5 method | 2.14 MV/cm, $9.5\times10^{12}$ cm⁻² |
| Measured shift, $J$ = $1.7\times10^{-7}$ to $1.7\times10^{-4}$ A/cm² | 1.08 to 1.03 MV/cm, $(4.8$ to $4.6)\times10^{12}$ cm⁻² |
| Measured shift, $J$ = $1.7\times10^{-3}$ A/cm² | 0.99 MV/cm |
| Measured shift, $J$ = $1.7\times10^{-2}$ A/cm² | 0.51 MV/cm |
| Measured shift, $J$ = $5\times10^{-2}$ A/cm² | 0.17 MV/cm |
| Local slope at onset, first and second sweep | 4.7 decades per MV/cm in both |

**Observations.**

1. The second sweep shows a memory of the first sweep. The shift is to higher field, so the stored charge is negative. The sign agrees with electron trapping.
2. The shift is approximately half of the expected shift. At most half of the field deficit at the end of the first sweep stays in the oxide for the approximately 4 s between the sweeps.
3. The second sweep does not have the steep tunneling shape that Figure 5 expects. Up to approximately $10^{-4}$ A/cm² it is the first sweep moved by a nearly constant 1.03–1.08 MV/cm. It then has a plateau again, and it joins the first sweep near the end of the first sweep. Charge forms again in the second sweep below the earlier maximum field.
4. This device has no Poole–Frenkel current above the noise floor. The first sweep starts on the calculated Fowler–Nordheim line at $6\times10^{-8}$ A/cm² (2.43 MV/cm) and falls below it at once. A Poole–Frenkel fit over 2.3–2.8 MV/cm gives $\varepsilon_r$ = 0.8, which is not physical. Thus the expected curve in Figure 6 uses the tunneling current only.

**Interpretation.** Observations 2 and 3 together indicate two parts of the trapped charge.

- A slow part stays between the sweeps. It equals approximately $4.7\times10^{12}$ cm⁻² at the interface and causes the constant shift at low current.
- A fast part empties between the sweeps and fills again during the second sweep. It equals approximately the other half of the deficit at the end of the first sweep. Because it fills again, the second sweep repeats the shape of the first sweep.

Border traps near the GaN can be the fast part. Their charge can return to the GaN by tunneling within the approximately 4 s wait, and it returns faster when the stored charge itself pushes electrons toward the GaN at low gate voltage. Deeper bulk traps can be the slow part. A wait-time series separates the two parts. The shift at low current against the wait time gives the decay of the slow part. The charge at the end of the first sweep minus the stored charge gives the fast part.

**Current at low gate voltage.** After the offset subtraction, the mean current below 9 V is within ±1.1 pA of zero in both sweeps. Thus the low-voltage data show no current from electrons that leave the oxide. Such a current would be at most a few picoamperes and would be hard to separate from a change of the offset. At exactly 9.00 V the current of the second sweep steps up by approximately 6 pA, and its noise increases. This step is an instrument effect. It is far below the 30 pA level that the analysis uses, so it does not change Figure 6.

**Instrument range change.** In all eight sweeps in the two data sets the measured voltage leaves the 50 mV set-point grid when the current reaches $(1.2$ to $1.6)\times10^{-7}$ A. This is a change to a higher current range. In both sweeps of D1_R2C2 the slope decreases shortly after this point (first sweep at 3.36 MV/cm, second sweep at 4.38 MV/cm). Two causes are possible.

- Trapping depends on the injected charge, which is set by the current. Then the plateau starts at the same current in both sweeps for a physical reason.
- The time per point increases in the higher range. Then the ramp is slower above the range change, more charge is injected per volt, and the plateau is partly a result of the measurement timing.

A repeat with a fixed current range, or with a fixed delay per point that is longer than the integration time in every range, separates these two causes. The time of each point must be recorded.

**Effect on the analysis.** The method of Figures 4 and 5 assumes that the field deficit is stored charge. This result shows that only part of it stays for tens of seconds. The deficit at a point of a fast sweep is the charge present at that moment. It is not the charge that the oxide keeps. Figure 5 is the limit with no charge loss and no new charge. It sets an upper limit on the shift.

### 4.2 Ramp-rate series, 0 to 20 V (Figures 7 and 8)

`scripts/measured/fig07_ramp_rate.py` plots each series in the order measured. The script reads the raw files from `RATE_DIR`. The printed numbers are in `figures/data/fig07_ramp_rate.txt` and `figures/data/fig08_ramp_rate_bracketed.txt`. Both devices were fresh before the first sweep.

**Conditions.** All sweeps go from 0 to 20 V in 50 mV steps. They use a fixed 100 nA current range, the high-speed ADC with an integration time of one power-line cycle, and a 100 nA compliance. The time stamps in the instrument files are end times. A sweep with 0.1 s delay needs at least 40 s, and on D5_R3C2 such a sweep has a time stamp only 15 s before the time stamp of the next sweep. Two consecutive sweeps without delay end 13 s apart, so the step period without delay is at most 32 ms. The ramp rates are therefore lower limits of 1.5 V/s (no delay), 0.38 V/s (0.1 s) and 0.094 V/s (0.5 s). The wait between consecutive sweeps was a few seconds or less.

**Slope ratio.** The tables give the measured slope $d\log_{10}J/dF_{axis}$ divided by the slope of the calculated line at the same current. The slope is fitted over ±0.35 decades of current. If all of the current is tunneling, the ratio equals $dF_{int}/dF_{axis}$. One minus the ratio is then the part of each field increase that goes into new trapped charge, $4.4\times10^{12}$ cm⁻² per MV/cm × (1 − ratio).

**Figure 7, first device, order fast to slow.**

| Sweep | Delay (s) | Onset shift from sweep 1 at $10^{-10}$ A (MV/cm) | Shift at $3\times10^{-9}$ A (MV/cm) | Slope ratio at $10^{-9}$ A | Injected charge (cm⁻²) | Offset (pA) | Noise (pA) |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 0 | 0 | 0.65 | $1.7\times10^{14}$ | −2.6 | 5.9 |
| 2 | 0 | +0.10 | +0.06 | 0.73 | $1.2\times10^{14}$ | −3.8 | 7.1 |
| 3 | 0.1 | +0.15 | +0.13 | 0.68 | $2.4\times10^{14}$ | −6.0 | 3.5 |
| 4 | 0.5 | +0.21 | +0.22 | 0.61 | $4.6\times10^{14}$ | −7.7 | 3.6 |

**Figure 8, D5_R3C2, bracketed order.** Each slow sweep comes between two sweeps without delay.

| Sweep | Delay (s) | Onset shift from sweep 1 at $10^{-10}$ A (MV/cm) | Shift at $10^{-9}$ A (MV/cm) | Slope ratio at $3\times10^{-10}$ / $10^{-9}$ / $3\times10^{-9}$ A | Injected charge (cm⁻²) | Offset (pA) |
|---|---|---|---|---|---|---|
| 1 | 0 | 0 | 0 | 0.61 / 0.57 / 0.53 | $1.2\times10^{14}$ | −1.2 |
| 2 | 0 | +0.15 | +0.11 | 0.72 / 0.69 / 0.65 | $7.8\times10^{13}$ | −6.1 |
| 3 | 0.1 | +0.23 | +0.19 | 0.67 / 0.63 / 0.54 | $1.4\times10^{14}$ | −7.2 |
| 4 | 0 | +0.23 | +0.19 | 0.71 / 0.72 / 0.69 | $4.3\times10^{13}$ | −7.8 |
| 5 | 0.5 | +0.30 | +0.29 | 0.62 / 0.55 / 0.49 | $2.3\times10^{14}$ | −8.0 |
| 6 | 0 | +0.30 | +0.24 | 0.73 / 0.73 / 0.71 | $2.5\times10^{13}$ | −8.6 |

**Observations.**

1. *The onset slope depends on the ramp rate.* In Figure 8, sweeps 3 and 4 start from the same onset position, and so do sweeps 5 and 6. At $10^{-9}$ A the slope ratio is 0.63 for 0.1 s delay against 0.72 for the next fast sweep, and 0.55 for 0.5 s delay against 0.73. The difference increases with current. The new trapped charge per MV/cm at $10^{-9}$ A is therefore approximately $1.2\times10^{12}$ (fast), $1.6\times10^{12}$ (0.1 s) and $2.0\times10^{12}$ cm⁻² (0.5 s). Part of the trapping during a sweep comes from traps with response times between approximately 30 ms and 0.5 s.
2. *The first sweep on a fresh device has the lowest slope.* Its ratio is 0.53–0.61 on D5_R3C2. After the first sweep the fast sweeps settle at 0.69–0.73. Traps that keep their charge between sweeps fill mostly during the first sweep.
3. *A residual slope deficit remains.* The fast sweeps after the first sweep have a ratio of approximately 0.72 at all three currents, and it does not change from sweep 2 to sweep 6. This part either fills in less than one step (less than 32 ms) or does not come from trapping. The remaining explanations are fast border traps, a field-independent attenuation from an interlayer, two-step tunneling through traps and a flat-band error. A faster sweep, for example with larger steps, tests the first explanation. A temperature series separates the others.
4. *Stored charge increases with each fast-then-slow pair and then saturates.* The onset shift of the fast sweeps is 0, 0.15, 0.23 and 0.30 MV/cm, which is 0, 0.67, 1.0 and $1.3\times10^{12}$ cm⁻². The onset shift does not change from a slow sweep to the next fast sweep. It increases only from a fast sweep to the next slow sweep. A slow sweep spends a long time at low gate voltage before its onset (approximately 160 s for 0.5 s delay), so stored charge can leave before the onset. This loss can balance the charge that the slow sweep adds. The present data do not separate the two effects.
5. *Figure 7 needs this correction.* The fast-to-slow order of Figure 7 mixed the ramp rate with the stress history, so the slopes there seemed independent of the ramp rate. At equal current the slope ratios in Figure 7 (0.73, 0.68, 0.61 after sweep 1) follow the same trend as in Figure 8.
6. *The offset changes with stress.* On both fresh devices the offset starts near −1 to −3 pA and becomes −8 to −9 pA after a few sweeps. It does not depend on the delay. An offset from the instrument should not depend on the stress history. Part of this current may therefore come from the device, for example stored electrons that return to the GaN at low gate voltage. A sweep from 0 to 9 V with the probe lifted, before and after the series, measures the instrument part. The offset stays below the 30 pA analysis level, so it does not change the fields or slopes above.

**Sweeps shifted to a common onset (Figure 9).** `scripts/measured/fig09_onset_aligned.py` shifts each sweep of Figure 8 along the field axis so that its field at $10^{-10}$ A equals that of sweep 1. The shift removes the charge left by earlier sweeps. The remaining differences come from charge that is trapped during each sweep. The table gives the shifted field at $2.5\times10^{-9}$ A ($4.2\times10^{-6}$ A/cm²).

| Sweep | Delay (s) | Shift (MV/cm) | Shifted field at $2.5\times10^{-9}$ A (MV/cm) | Difference from the mean of sweeps 2, 4 and 6 (MV/cm) |
|---|---|---|---|---|
| 1 (fresh) | 0 | 0 | 2.866 | +0.064 |
| 2 | 0 | 0.145 | 2.808 | +0.006 |
| 3 | 0.1 | 0.209 | 2.836 | +0.034 |
| 4 | 0 | 0.225 | 2.803 | +0.001 |
| 5 | 0.5 | 0.293 | 2.873 | +0.071 |
| 6 | 0 | 0.290 | 2.796 | −0.006 |

- Below approximately $10^{-6}$ A/cm² all six sweeps lie on one curve. At the onset the stored charge from earlier sweeps is the only difference between them.
- The three fast sweeps after the first sweep agree within ±0.006 MV/cm up to the end of each sweep. A fast sweep on a preconditioned device is therefore reproducible.
- The slow sweeps separate from the fast sweeps above approximately $10^{-6}$ A/cm². At $4\times10^{-6}$ A/cm² the extra field is 0.034 MV/cm for 0.1 s delay and 0.071 MV/cm for 0.5 s delay. These values correspond to approximately $1.5\times10^{11}$ and $3.2\times10^{11}$ cm⁻² of extra charge trapped during the sweep.
- The fresh sweep 1 lies close to the 0.5 s sweep. A fresh device traps as much charge in a fast sweep as a preconditioned device traps in a sweep 16 times slower.
- The fast-to-slow series of Figure 7 gives the same order after the same shift (`RATE_DIR_CHECK` in the script).
- All shifted curves stay below the calculated line, with a lower slope. The shift removes only the stored charge. It does not remove the slope deficit of the fast sweeps (observation 3).

**Next step.** Sweeps to 25 V (4.1 MV/cm) reach the plateau region, where trapping is strongest. The current passes 100 nA near 21 V, so these sweeps need limited auto ranging with a 10 nA lowest range, PLC integration and a stop at compliance. Each sweep injects approximately 30 times more charge than a sweep to 20 V. A fresh device with the bracketed order and the same waits is the best design. The 20 V preconditioning in this section gives a reference: start the 25 V series after two fast 20 V sweeps, so that the first-sweep filling is complete.

### 4.3 Faster sweeps with larger steps (Figure 10)

`scripts/measured/fig10_step_size.py` compares the sweeps of Figure 8 with four later sweeps on D5_R3C2 without delay. These sweeps used 100, 200 and 500 mV steps and then one more 50 mV step. They were measured approximately 12 min after the Figure 8 series. The script reads the raw files from `RATE_DIR` and `STEP_DIR`. The printed numbers are in `figures/data/fig10_step_size.txt`.

**Method.** The ramp rates assume a step period of at most 32 ms for every step size, as measured with 50 mV steps. The time stamps of the later sweeps include waits, so they do not test this assumption. The 500 mV sweep has only four points between $3\times10^{-11}$ and $3\times10^{-10}$ A. Each sweep is therefore shifted so that it passes through the first sweep of Figure 8 at $3\times10^{-10}$ A. The slope measure is the field span from $3\times10^{-10}$ to $2.5\times10^{-9}$ A, which every sweep reaches. The slope ratio is the calculated span (0.141 MV/cm) divided by the measured span.

| Sweep | Step (mV) | Delay (s) | Ramp rate (V/s) | Time from $3\times10^{-10}$ to $2.5\times10^{-9}$ A (s) | Span (MV/cm) | Slope ratio |
|---|---|---|---|---|---|---|
| Figure 8, sweep 5 | 50 | 0.5 | ≈ 0.09 | ≈ 15 | 0.254 | 0.56 |
| Figure 8, sweep 3 | 50 | 0.1 | ≈ 0.38 | ≈ 3.2 | 0.222 | 0.64 |
| Figure 8, sweeps 2, 4, 6 and the last sweep | 50 | 0 | ≈ 1.5 | ≈ 0.7 | 0.191–0.203 | 0.69–0.74 |
| After the series | 100 | 0 | ≈ 3.1 | ≈ 0.35 | 0.198 | 0.71 |
| After the series | 200 | 0 | ≈ 6.2 | ≈ 0.16 | 0.187 | 0.76 |
| After the series | 500 | 0 | ≈ 15 | ≈ 0.07 | 0.188 | 0.75 |
| Figure 8, sweep 1 (fresh) | 50 | 0 | ≈ 1.5 | ≈ 0.8 | 0.244 | 0.58 |

**Observations.**

1. *The slope ratio stops rising above approximately 1.5 V/s.* From 0.09 to 1.5 V/s (1.2 decades) the ratio rises by 0.16, which is 0.13 per decade. From 1.5 to 15 V/s (1 decade) it rises by approximately 0.03. That change is close to the spread of the four 50 mV fast sweeps (±0.02). Below 1.5 V/s, the shifted curves separate above approximately $10^{-6}$ A/cm². Above 1.5 V/s they lie on one curve within the noise.
2. *Traps that respond in approximately 0.07–0.7 s contribute little.* Traps that respond in approximately 1–15 s contribute most of the rate-dependent charge in this current range.
3. *A larger step cannot test traps faster than one step period.* Each step lasts approximately 32 ms, so traps that respond in less than approximately 30 ms reach their steady state at every step, whatever the step size. The remaining slope ratio of approximately 0.75 therefore comes either from such fast traps or from a cause that is not trapping. These data cannot separate the two. A test of the fast traps needs a shorter integration time or current transients at fixed voltage with millisecond sampling. A temperature series tests the causes that are not trapping.
4. *Displacement current does not enter the measurement.* With 200 and 500 mV steps the mean current from 0 to 4.3 V is −2.6 and −2.8 pA after the offset subtraction. A displacement current would be positive and would grow with the step size.
5. *Recovery after 12 min.* The shift of the 100 mV sweep is 0.209 MV/cm, compared with 0.273 MV/cm for the last sweep of Figure 8, 12 min earlier. Approximately one quarter of the stored charge, $2.8\times10^{11}$ cm⁻², left the oxide in 12 min without bias. The 200 and 500 mV sweeps that followed have the same shift within 0.02 MV/cm. The last 50 mV sweep, approximately 2 min later, has a shift of 0.243 MV/cm.
6. *Small currents below the analysis level.* Several sweeps have a positive current of 10–18 pA between 4.4 and 5.2 V, and the 200 and 500 mV sweeps have approximately +10 pA between 5.3 and 9 V. Their origin is not known. They are below the 30 pA analysis level and do not change the results.

### 4.4 Current transients at fixed voltage (Figure 11)

`scripts/measured/fig11_transients.py` analyzes I/V-t sampling runs on three different capacitors, one transient per device (the 21 V repeat was on the same device as the first 21 V run). All three devices were fresh before their first run. Each HP SMU run steps the gate from 0 V to a fixed voltage and samples the current every 1 ms for 2 s. Settings: HP SMU, fixed 10 µA range and compliance, high-speed ADC with 10 samples per point, SMU filter off. The script reads the raw files from `SAMPLING_DIR`. The printed numbers are in `figures/data/fig11_transients.txt`. The order was 21 V, 21 V again on the same device, then 25 V on another device.

**Instrument behavior.** The first sample comes 5–6 ms after the start of a run, with a 1 ms interval and also with a 0.1 ms interval. The noise is 5–6 nA rms, and the current resolution is 0.5 nA. With this test, the earliest data are therefore at approximately 5 ms, and the smallest useful current is approximately 20 nA.

| Time (s) | 21 V: J (A/cm²) | 21 V: field deficit (MV/cm) | 25 V: J (A/cm²) | 25 V: field deficit (MV/cm) |
|---|---|---|---|---|
| 0.006 | $2.0\times10^{-4}$ | 0.37 | $5.8\times10^{-3}$ | 0.75 |
| 0.02 | $1.2\times10^{-4}$ | 0.41 | $2.7\times10^{-3}$ | 0.84 |
| 0.1 | $6.6\times10^{-5}$ | 0.47 | $1.1\times10^{-3}$ | 0.93 |
| 0.5 | $3.5\times10^{-5}$ | 0.52 | $4.0\times10^{-4}$ | 1.02 |
| 2 | $1.7\times10^{-5}$ | 0.57 | $1.7\times10^{-4}$ | 1.10 |

The field deficit is $F_{axis}$ minus the field at which the calculated Fowler–Nordheim line gives the measured current. One MV/cm corresponds to $4.4\times10^{12}$ cm⁻² of negative charge at the interface.

**Observations.**

1. *The current decays as a power of time with no early limit.* $J \propto t^{-0.4}$ at 21 V and $t^{-0.6}$ at 25 V, from 6 ms to 2 s. There is no flat part at early times. Trapping therefore continues below 6 ms, and the first sample is not free of trapping.
2. *The trapped charge grows linearly with the logarithm of time.* The deficit grows by 0.08 MV/cm per decade of time at 21 V and by 0.14 MV/cm per decade at 25 V. This is the behavior of traps with a wide distribution of capture times. At 21 V, a straight extrapolation to 0.1 ms gives approximately 0.22 MV/cm. The device was fresh, so this remainder is either trapping faster than 0.1 ms or a difference between the device and the calculated line.
3. *The charge stays after the run.* A repeat at 21 V gave a current at the noise floor (below approximately $3\times10^{-5}$ A/cm²) from the first sample. The charge trapped in 2 s did not leave during the wait at 0 V. Capture is fast because the current is large; emission at 0 V is slow.
4. *Trapping depends on the field, not only on the injected charge.* At 21 V the deficit reaches 0.57 MV/cm after $3.8\times10^{14}$ cm⁻² of injected electrons. At 25 V it is already 0.75 MV/cm after $5.3\times10^{14}$ cm⁻². At a higher field, more traps take part or each trap captures faster.
5. *Connection to the sweeps.* At 21 V the current at 6 ms ($2\times10^{-4}$ A/cm²) is roughly 5–10 times higher than the 50 mV sweeps on D5_R3C2 give near 21 V, extrapolated from 20 V. The devices differ, so this comparison is approximate. The sweep spends tens of seconds at lower voltages first, and the traps fill during that time. This supports the conclusion of Section 4.3: the remaining slope deficit of the fast sweeps comes from traps that fill faster than one sweep step.

**MCSMU run, 1 ms resolution.** A third device was measured at 25 V with the MCSMU, approximately 50 min after the HP SMU runs. The output sequence was SIMULTANEOUS, which allows a base voltage. The run held 15 V for 1 s and then stepped to 25 V. Other settings: 1 ms interval, fixed 100 µA range, one sample per point, Output Wait and Measurement Wait factors 0, filter off. The sample at the step (t = 0) is at the compliance during charging and is dropped.

- *Setup checks.* A 0 V run gives 17–20 nA rms noise on the 100 µA range. A step from 10 V to 14 V reaches 14.000 V by 1 ms, and the current is at the noise level from 1 ms on. Data from 1 ms are therefore valid. A 0.1 ms interval was not completed, because the run time was too long.
- *Agreement between two devices.* From 10 ms to 1 s, the field deficit of the MCSMU run is within 0.04 MV/cm of the HP SMU run at 25 V on another device (for example 0.749 against 0.790 MV/cm at 10 ms and 1.050 against 1.060 MV/cm at 1 s). Two devices, two source units and two step bases give nearly the same transient, so the spread between devices is small at this voltage.
- *Earlier times.* J is $2.8\times10^{-2}$ A/cm² at 1 ms, $1.7\times10^{-2}$ at 2 ms and $9.3\times10^{-3}$ at 5 ms. The deficit is 0.58, 0.63 and 0.70 MV/cm. The decay stays a power law, $t^{-0.66}$ to $t^{-0.70}$, from 1 ms to 1 s, with no flat part at early times. The deficit grows by 0.16–0.17 MV/cm per decade of time between 1 ms and 100 ms. Trapping therefore continues below 1 ms.
- *Deficit at 1 ms.* The device was fresh, so the deficit of 0.58 MV/cm at 1 ms ($2.6\times10^{12}$ cm⁻²) is charge trapped within the first millisecond, or a difference between the device and the calculated line. Fresh-device sweeps start on the calculated line at the onset (Figures 7–9), which favors trapping within 1 ms.
- *Extrapolation to zero deficit.* With the measured rates (0.17 MV/cm per decade at 25 V from 1 ms; 0.08 MV/cm per decade at 21 V from 5 ms), the deficit would reach zero at approximately 0.4 µs (25 V) and 0.1 µs (21 V). The data are therefore consistent with a current that starts on the calculated line and falls as charge is trapped. This extrapolation covers 3–5 decades of time and is not a measurement.

**Long transient, 100 s.** A fourth fresh device was stepped from 15 V to 25 V with the MCSMU and sampled on a logarithmic time scale for 100 s (2 ms interval setting, 19 samples averaged per point, first point at 0.48 ms).

| Time | J (A/cm²) | Field deficit (MV/cm) | Equivalent charge (cm⁻²) | Injected electrons (cm⁻²) |
|---|---|---|---|---|
| 0.48 ms | $2.0\times10^{-2}$ | 0.61 | $2.7\times10^{12}$ | $1.4\times10^{14}$ |
| 0.1 s | $9.8\times10^{-4}$ | 0.94 | $4.2\times10^{12}$ | $1.6\times10^{15}$ |
| 1.6 s | $1.6\times10^{-4}$ | 1.10 | $4.9\times10^{12}$ | $4.4\times10^{15}$ |
| 12.6 s | $4.2\times10^{-5}$ | 1.22 | $5.4\times10^{12}$ | $9.4\times10^{15}$ |
| 100 s | $1.3\times10^{-5}$ | 1.30 | $5.8\times10^{12}$ | $2.1\times10^{16}$ |

- *No plateau.* The deficit grows over 5.3 decades of time. Its rate per decade decreases slowly: 0.15 MV/cm (5–50 ms), 0.14 (0.05–0.5 s), 0.13 (0.5–5 s), 0.11 (5–50 s) and 0.10 (10–100 s). The trapping slows, but the traps are far from full after 100 s.
- *Agreement between devices.* From 5 ms to 2 s this device agrees with the two other 25 V devices within approximately 0.05 MV/cm.
- *Why the growth is logarithmic.* Each trapped electron lowers the interface field, and the tunneling current falls exponentially with that field. If capture is proportional to the injected current, the charge then grows as the logarithm of time even for one type of trap. The rate per decade of time is at most $1/s$, where $s$ is the slope of the calculated line in decades per MV/cm. At 25 V the current range here gives $s \approx 4.5$–6, so the limit is 0.17–0.22 MV/cm per decade. The measured rate (0.10–0.15) is below that limit and falls with time. Capture therefore also slows because the available traps are being used up, or because the captured charge repels further electrons. A plateau appears only when the traps that this field can reach are full; this needs more than $5.8\times10^{12}$ cm⁻² at 25 V. The plateau region of the first data set (Section 3) reached approximately $10^{13}$ cm⁻² at 6 MV/cm.
- *Current decay.* The same relation gives $J \propto t^{-n}$ with $n = s \cdot$(rate per decade) ≈ 0.6–0.7, which matches the measured exponent (0.56–0.66).

**Consequences for the test design.** Each transient leaves charge that stays for minutes or longer. Transients at several voltages on one device are therefore not independent. A clean J–E curve at a fixed early time needs one fresh device for each voltage, or one fresh device with transients in increasing voltage order and the stored charge from each run taken into account. With the MCSMU and a base voltage, data are valid from 1 ms.

### 4.5 Temperature series (planned)

`scripts/model/calc_temperature.py` calculates the tunneling current at 300, 350 and 400 K. Only the temperature in the Fermi functions changes; band gaps, band offsets, masses and permittivities keep their 300 K values. Output: `figures/data/calc_temperature.csv`.

| $F_{ox}$ (MV/cm) | $J$ at 300 K (A/cm²) | $J$(350 K)/$J$(300 K) | $J$(400 K)/$J$(300 K) | Apparent activation energy (meV) |
|---|---|---|---|---|
| 2.4 | $5.5\times10^{-8}$ | 1.61 | 3.58 | 132 |
| 2.6 | $1.3\times10^{-6}$ | 1.45 | 2.48 | 94 |
| 2.8 | $2.1\times10^{-5}$ | 1.36 | 1.96 | 70 |
| 3.0 | $2.3\times10^{-4}$ | 1.26 | 1.69 | 54 |
| 3.3 | $4.9\times10^{-3}$ | 1.19 | 1.47 | 40 |
| 3.6 | $6.5\times10^{-2}$ | 1.12 | 1.34 | 31 |

The tunneling current is not independent of temperature at the onset. Electrons in the thermal tail above the Fermi level see a thinner barrier, and at low field the barrier thickness changes quickly with energy. On the field axis the change is small: a factor of 3.6 at 2.4 MV/cm corresponds to approximately 0.08 MV/cm. The calculated values are the reference against which a measured temperature dependence is compared.

**What a temperature series tests.**

1. *The conduction mechanism at the onset.* Poole–Frenkel conduction and two-step tunneling through traps are thermally activated, typically with 0.2–1 eV. Between 300 and 400 K, 0.4 eV gives a factor of approximately 50. A measured early-time current that follows the table above supports tunneling. A much larger increase shows another path.
2. *The capture process.* Capture by elastic tunneling into border traps depends weakly on temperature. Capture with lattice relaxation (multiphonon capture) is thermally activated. Transients at several temperatures show which applies: with activated capture, the same deficit is reached at an earlier time at higher temperature.
3. *The emission process and trap energies.* Emission of stored electrons is usually more strongly activated than capture. Recovery at several temperatures gives the emission activation energy, which relates to the trap depth below the Al₂O₃ conduction band.
4. *A reset between measurements.* If a bake at a moderate temperature removes the stored charge, one device can be measured several times from the same state. The ALD deposition temperature sets the upper limit for such a bake.

**Required with each temperature.** A C–V curve at the same temperature for $V_{FB}$, because $V_{FB}$ and the field conversion change with temperature. The parameter changes with temperature (GaN band gap, $\Delta E_C$) are small over 300–400 K, but the model does not yet include them.

### 4.6 Trapped charge and capture kinetics from the 100 s transient (Figure 12)

`scripts/measured/fig12_trapping_fit.py` analyzes one transient: a fresh device, step from 15 V to 25 V ($F_{axis}$ = 4.07 MV/cm), 300 K, logarithmic sampling from 0.48 ms to 100 s. The script reads the data file from `TRANSIENT_FILE`. The printed results are in `figures/data/fig12_trapping_fit.txt`.

**Why a single kinetic fit is not a measurement.** The oxide most likely contains a broad distribution of traps in energy, depth and capture cross section. Many such distributions give the same $J(t)$. Fitted trap parameters are therefore not unique. The analysis separates what the data determine without a kinetic model from what a model only illustrates.

**Step 1: trapped charge and injected fluence, no kinetic model.** The calculated line (not fitted) converts each measured $J$ into an interface field $F_{int}$. The field deficit gives the trapped charge as an equivalent sheet density at the interface,

$$
N(t) = \frac{\varepsilon_0\varepsilon_{ox}}{q}\left[F_{axis} - F_{int}(t)\right],
$$

and the integral of $J$ gives the injected electron fluence $Q(t) = \int J\,dt/q$. The fluence before the first sample is estimated from the power law of the first 50 ms ($1.4\times10^{14}$ cm⁻²).

| Time | $J$ (A/cm²) | $N$ (cm⁻²) | $Q$ (cm⁻²) |
|---|---|---|---|
| 0.48 ms | $2.0\times10^{-2}$ | $2.7\times10^{12}$ | $1.4\times10^{14}$ |
| 0.1 s | $9.8\times10^{-4}$ | $4.1\times10^{12}$ | $1.6\times10^{15}$ |
| 1.6 s | $1.6\times10^{-4}$ | $4.9\times10^{12}$ | $4.5\times10^{15}$ |
| 100 s | $1.3\times10^{-5}$ | $5.8\times10^{12}$ | $2.1\times10^{16}$ |

**Step 2: capture spectrum.** If traps capture the injected electrons with first-order kinetics, a trap with cross section $\sigma$ is filled when $\sigma Q \approx 1$. The derivative $dN/d\log_{10}Q$ at fluence $Q$ is then the trap density per decade of cross section near $\sigma_{\mathrm{eff}} = 1/Q$. This needs no assumption about the shape of the distribution. It combines all traps that capture at that rate, whatever their energy or depth, and it gives the charge projected to the interface.

- From $\sigma_{\mathrm{eff}} \approx 1.4\times10^{-15}$ to $2\times10^{-16}$ cm², the density is $(1.6$–$1.7)\times10^{12}$ cm⁻² per decade, nearly constant.
- Toward $10^{-16}$ cm² it falls to approximately $1.4\times10^{12}$ cm⁻² per decade.
- Traps with $\sigma \gtrsim 7\times10^{-15}$ cm² are full before the first sample. They hold at least $2.7\times10^{12}$ cm⁻².
- Traps with $\sigma \lesssim 5\times10^{-17}$ cm² are not reached in 100 s.

The data therefore measure the capture spectrum over about two decades of cross section. A longer run, or a higher voltage, extends it to smaller cross sections; an earlier first sample extends it to larger ones.

**Step 3: one model that reproduces the data.** Capture into a log-uniform distribution of cross sections, $dN_i/dt = (J/q)\,\sigma_i\,(N_{t,i} - N_i)$, with $J$ from the calculated line at the lowered field, reproduces $J(t)$ from 0.48 ms to 100 s within 0.09 decades rms ($1.3\times10^{12}$ cm⁻² per decade). The current then starts at the calculated trap-free value and falls along the calculated line. This shows that H1 is consistent with the data. It does not identify the trap distribution.

**Limits.**

1. $N$ is the equivalent charge at the interface. A trap at distance $x$ from the GaN lowers the interface field by the fraction $(t_{ox} - x)/t_{ox}$ of its charge, so the real trap density is higher if the traps are not at the interface.
2. The capture spectrum assumes capture proportional to the injected current. Border traps that fill by direct tunneling from the GaN depend on time, not on fluence. Transients at several voltages and temperatures separate the two.
3. Energy and cross section cannot be separated from one transient at one field and temperature. The field and temperature dependence of the capture spectrum carries that information.

**Border traps already fill below the tunneling onset.** The quasi-static C–V sweeps of the first data set (−10 to +10 V, 1.4 MV/cm at +10 V) show a positive hysteresis of 0.8–1.2 V on the first sweep of a device and 0.6–0.8 V on a repeat. That is $(0.5$–$1.0)\times10^{12}$ cm⁻² of electrons captured from the GaN by border traps at fields where the tunneling current through the oxide is negligible. Consequences for this section:

1. The transients in this section started from a 1 s hold at 15 V. Border traps within tunneling distance of the GaN were therefore partly filled before the step, so $N(0) \neq 0$. Part of the $2.7\times10^{12}$ cm⁻² at the first sample comes from that hold. The statement that the current starts at the calculated trap-free value applies only to the traps that are not border traps.
2. Two populations contribute: border traps that exchange electrons with the GaN by direct tunneling (controlled by the field and by the position of their levels relative to the GaN Fermi level, filled even below the onset), and traps that capture the injected electrons above the onset. The capture spectrum $dN/d\log_{10}Q$ assumes the second kind only.
3. Test: vary the hold time at 15 V before the step (0, 1, 10, 100 s), or the hold voltage at fixed time, and record the deficit at the first sample. C–V to +15 V and back gives the border-trap charge at 15 V directly.

### 4.7 Constant-current stress (Figure 13)

`scripts/measured/fig13_constant_current.py` analyzes a constant-current stress on a fresh device: 1 nA for 1 s, then 100 nA ($1.68\times10^{-4}$ A/cm²) for 80 s, with the gate voltage recorded on a logarithmic time scale (MCSMU, current mode, 30 V compliance, stop at 29 V). The script reads the data file from `CCS_FILE`. The printed results are in `figures/data/fig13_constant_current.txt`.

**Principle.** If the current is Fowler–Nordheim tunneling, a fixed current needs a fixed interface field. Trapped negative charge then raises the gate voltage by the flat-band shift, $\Delta V_G = \Delta V_{FB} = qN_{eq}t_{ox}/(\varepsilon_0\varepsilon_{ox})$, with 1 V corresponding to $8.06\times10^{11}$ cm⁻². The injected fluence grows linearly with time. No current needs to be converted through the calculated line; the line gives only the trap-free reference voltage.

**Results.**

| Quantity | Value |
|---|---|
| Trap-free interface field at this current (calculated line) | 2.97 MV/cm |
| Trap-free gate voltage $V_0$ ($V_{FB}$ = 1.86 V) | 18.84 V |
| Total capacitance from the charging ramp (80 V/s at 100 nA) | 1.25 nF; the device oxide capacitance is 77 pF |
| $\Delta V_G$ at the first point with less than 20 % charging current (0.32 s, $Q = 6\times10^{13}$ cm⁻²) | 2.3 V ($1.9\times10^{12}$ cm⁻²) |
| $\Delta V_G$ at $Q = 10^{15}$ cm⁻² (1.3 s) | 4.2 V ($3.4\times10^{12}$ cm⁻²) |
| $\Delta V_G$ at $Q = 10^{16}$ cm⁻² (10 s) | 6.9 V ($5.6\times10^{12}$ cm⁻²) |
| $\Delta V_G$ at $Q = 8.3\times10^{16}$ cm⁻² (80 s) | 10.4 V ($8.4\times10^{12}$ cm⁻²) |
| Rise per decade of time (and of fluence) | 2.8 V (0.5–2 s) increasing to 3.9 V (32–80 s), i.e. $(2.2$–$3.2)\times10^{12}$ cm⁻² per decade |

1. *Trapping starts before the current reaches its set value.* Because of the 1.25 nF on the gate line, the voltage ramps at 80 V/s from about 1 V and spends about 0.1 s between 10 V and 19 V. When the charging current has fallen below 20 % of the forced current, the gate voltage is already 2.3 V above the trap-free value. Part of this is border-trap charge, which fills by tunneling from the GaN already below the onset (C–V hysteresis, Section 4.6); the rest is fast capture of injected electrons.
2. *The trapped charge grows with the logarithm of the fluence, slightly faster than logarithmic.* The rise per decade increases from 2.8 to 3.9 V. A smooth increase of the trap density per decade toward small cross sections describes the curve (rms 0.02 V with a quadratic term in $\log Q$); an added term linear in fluence, as from trap generation, fits less well (rms 0.17 V). Longer runs are needed to separate the two.
3. *No saturation at $8.4\times10^{12}$ cm⁻²* after $8\times10^{16}$ cm⁻² (0.013 C/cm²).
4. *Comparison with the fixed-voltage transient (Section 4.6).* At $Q \approx 10^{15}$ cm⁻² and a similar interface field (2.97 MV/cm here, about 3.1 MV/cm there), the constant-current rise is $2.2\times10^{12}$ cm⁻² per decade, against $1.7\times10^{12}$ cm⁻² per decade from the transient. The transient value comes from converting currents through the calculated line; the constant-current value does not. If the true slope of $J$ against the interface field is lower than the calculated slope, the transient underestimates the trapped charge by the ratio of the slopes. The ratio 1.7/2.2 ≈ 0.77 is close to the slope ratio of the fastest sweeps (about 0.75, Section 4.3). This can also be a difference between devices. Constant-current and fixed-voltage runs on neighboring devices, and a constant-current run without the extra capacitance, will test it.

**Next measurements.**

- Remove the extra capacitance (Section 3 of `instrument_setup.md`). The cause was non-triaxial cabling on the MCSMU probe (about 0.85 nF with the probe lifted). The triaxial HV SMU path adds at most 5.5 pF (probe lifted: 50 V within 2.73 ms at 100 nA), so with a device the ramp to the trap-free voltage takes about 15 ms at 100 nA. With 77 pF the ramp to 19 V takes 15 ms at 100 nA, so the trap-free voltage can be seen directly as a plateau before the rise.
- 10 nA and 1 µA on fresh devices: compare $\Delta V_G$ against fluence (capture of injected electrons) and against time (tunneling into border traps from the GaN).
- The same at 350 and 400 K.

---

## 5. Questions to settle before the model changes

1. **Steady state or time-dependent.** Oxide trapping (Section 3.1) depends on the injected charge, so a steady-state J–E model cannot reproduce region III. A time-stepping model follows the sweep. It needs the time of each point. The data files contain voltage and current only.
2. **What to fit.** Region II is the only region where the ideal model applies. A fit of $\Delta E_C$ and $m_{ox}$ there is possible. It will absorb any trapped charge that is present at those fields.
3. **Border-trap description.** The choices are the energy and depth distribution of $N_{bt}$, the capture model (elastic tunneling, or multiphonon capture as in the CHL work), and whether the traps carry current or only charge.
4. **Order of work.** One proposed order: (a) interface and border-trap charge in the electrostatics, (b) oxide trapping with time stepping, (c) trap-assisted current.
5. **Additional measurements.** Repeated sub-breakdown I–V sweeps on one device, C–V after I–V stress, constant-voltage I–t, sweep-rate dependence, and temperature dependence.
