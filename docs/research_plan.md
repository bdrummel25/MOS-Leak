# Research plan

**Version.** 2026-12-03. This plan replaces the open-ended measurement list. It states one central question, two competing hypotheses, the prediction of each hypothesis for each measurement, and the smallest data set that decides between them.

---

## 1. Central question

> Is the accumulation leakage of ALD Al₂O₃ on n-GaN (0001), below breakdown, ideal Fowler–Nordheim tunneling that is suppressed by charge trapped during the measurement, or does another conduction mechanism contribute?

Two questions follow from it.

- **Methods question.** Do Fowler–Nordheim parameters ($\Delta E_C$, $m_{ox}$) fitted to DC I–V data depend on how the data were taken? If the answer to the central question is "trapping", fitted parameters describe the measurement, not the material.
- **Trap question.** How do the traps that cause the deviation behave (density, capture and emission kinetics, temperature dependence)? This question is pursued only as far as the central question needs.

---

## 2. Hypotheses

**H1 (ideal tunneling with dynamic trapping).** The current that flows before any charge is trapped equals the calculated Fowler–Nordheim current, within the parameter band ($\Delta E_C$ = 2.1 ± 0.1 eV, $m_{ox}$ = 0.35 ± 0.05 $m_0$). All deviation of measured data from the calculated line comes from negative charge that the measurement itself traps in the oxide. The deviation therefore depends on the time and charge history of the measurement.

**H2 (additional conduction path).** Part of the current, or part of the slope deficit, comes from a mechanism other than elastic tunneling from the accumulation layer: trap-assisted (two-step) tunneling, Poole–Frenkel conduction, or a barrier changed by an interlayer. This part does not depend on the measurement history in the same way, and it usually depends strongly on temperature.

The calculated line is a fixed reference with no fitted parameters (`docs/model/`). The evidence so far favors H1 (Section 4).

---

## 3. Predictions and measurements

| Measurement | H1 predicts | H2 predicts | Status |
|---|---|---|---|
| **C–V (quasi-static), fresh device** | $V_{FB}$ and $\varepsilon_{ox}$ as inputs. Small hysteresis on a fresh device. | Same inputs. | Done on the first set ($\varepsilon_{ox}$ = 8.02; $V_{FB}$ = 1.86 V assumed). Needed on each device set and temperature. |
| **I–V at several ramp rates** | Fresh sweeps start on the calculated line. The deviation grows as the sweep gets slower and with the sweep history. At equal history, the slope at equal current falls with slower ramps. | A part of the deviation does not change with ramp rate or history. | Done at 300 K (Figures 7–10): slope ratio 0.56 (0.09 V/s) to 0.75 (15 V/s); fresh onsets on the line. About 25 % of the slope deficit remains at the fastest ramps. |
| **I–V–t at fixed voltage, fresh devices** | The current falls with time as charge is trapped. The trapped charge grows with the logarithm of time, at a rate at most $1/s$ per decade ($s$ = slope of the calculated line). Extrapolated to zero trapped charge, the current reaches the calculated line. | The current stays below the line even at the earliest times, or it does not follow the feedback relation. | Done at 300 K, 21 and 25 V (Figure 11). For the 100 s transient (Figure 12), a trapping model with the calculated line reproduces 0.5 ms to 100 s within 0.09 decades, and the capture spectrum is $(1.4$–$1.7)\times10^{12}$ cm⁻² per decade of cross section from $10^{-16}$ to $1.4\times10^{-15}$ cm². Earlier observations: power-law decay from 0.5 ms to 100 s, rate below $1/s$, exponent consistent with the feedback relation, devices agree within 0.05 MV/cm. Extrapolation to zero deficit at 0.1–0.4 µs (3–5 decades beyond the data). |
| **Charge after stress (I–V and C–V)** | The trapped charge from the I–V shift and from the C–V shift agree when both are measured after the same delay. | Disagreement, or no C–V shift. | Not done. See Section 5 for the timing problem. |
| **Temperature, 300, 350 and 400 K** | The early-time current at fixed field rises only as the model predicts: $J$(400 K)/$J$(300 K) = 1.3–3.6 at 2.4–3.6 MV/cm (apparent activation energy 30–130 meV). Trapping kinetics may change; the trap-free current does not. | Thermally activated paths grow more: about 7 times for 0.2 eV, 18 times for 0.3 eV and 130 times for 0.5 eV from 300 to 400 K, on a straight Arrhenius line. | Not done. Calculated reference: `scripts/model/calc_temperature.py`. |
| **Fit-failure analysis (existing data)** | Classical Fowler–Nordheim fits to sweeps give $\Delta E_C$ and $m_{ox}$ that change with ramp rate, history and device. | Fits give stable parameters. | Not done. Needs no new data. |

---

## 4. Evidence so far (300 K)

1. Fresh-device sweeps start on the calculated line at the current onset (Figures 7–9).
2. The deviation and the slope depend on ramp rate and stress history; fast sweeps on a preconditioned device are reproducible within ±0.006 MV/cm (Figures 8–10).
3. At a fixed voltage the current decays as $t^{-0.56}$ to $t^{-0.70}$ from 0.5 ms to 100 s with no plateau; the trapped charge reaches $5.8\times10^{12}$ cm⁻² after 100 s at 25 V (Figure 11).
4. The decay rate obeys the bound set by the slope of the calculated line, as H1 with current-driven capture predicts.
5. Open: the remaining slope deficit of the fastest sweeps (ratio about 0.75), and the 3–5 decade extrapolation of the transients. Both are explained by H1 if trapping continues below 0.5 ms, and by H2 otherwise. The temperature series at 300–400 K decides for any extra path with an activation energy above about 0.15 eV.

`docs/measurements/measurement_comparison.md`, Sections 4.1–4.5, holds the analysis.

---

## 5. Measurement matrix

Smallest data set that answers the central question. Use fresh devices unless stated.

| Step | Measurement | Devices | Temperatures | Purpose |
|---|---|---|---|---|
| 1 | Quasi-static C–V, fresh | Each device used in steps 2–4, or a sister device on the same die | 300, 350, 400 K | $V_{FB}$ and $\varepsilon_{ox}$ for the field axis at each temperature |
| 2 | I–V at three ramp rates, bracketed order (fast, slow, fast, slower, fast) | 2 per temperature | 300, 350, 400 K | Ramp-rate and history dependence; fit-failure analysis |
| 3 | I–V–t, step from 15 V to the target, 0.5 ms to 100 s, logarithmic sampling | One per voltage, two or three voltages (for example 21, 23, 25 V), two devices per voltage | 300, 350, 400 K | Early-time J–E curves at fixed times; extrapolation to zero trapped charge |
| 4 | Charge after stress: I–V onset shift and C–V shift at the same recorded delay | 1–2 per temperature | 300 K first | Independent measure of the trapped charge |
| 5 | Recovery: onset shift against time at 0 V (and at 400 K) | Devices from step 3 | 300, 400 K | Emission kinetics; possible reset by a bake |

**Not needed for the central question:** breakdown statistics and the ramp-rate dependence of the breakdown field. Breakdown sets only the upper field limit and belongs in a separate reliability study.

**Temperature notes.**
- First series: 300, 350 and 400 K. Three temperatures test whether the current follows a straight Arrhenius line; two cannot.
- Sensitivity: from 300 to 400 K the calculated tunneling current rises by 1.3–3.6 times. An extra path with 0.1 eV rises by 2.6 times and cannot be separated; 0.2 eV (7 times) is marginal; 0.3 eV and above is clear. Device-to-device variation (0.03–0.05 MV/cm, about a factor 1.5 in current) requires two devices per condition.
- 400 K also speeds up emission, which helps the recovery measurement and tests whether a short bake resets a device.
- Each temperature needs its own C–V for $V_{FB}$.
- **Conditional: 100–200 K.** Add only if the 300–400 K result is inconclusive (an increase between the two predictions, or a slope deficit whose temperature dependence is unclear). From 300 to 100 K the change in $1/kT$ is about eight times larger than from 300 to 400 K, so even a 0.1 eV path would drop by about 2000 times, and emission of stored charge stops. Costs: cryogenic probe station, donor freeze-out in the drift layer (series resistance), 100 K material parameters in the model, frost.

---

## 6. Practical constraints

**Charge after stress.** Changing the cabling from the I–V setup to quasi-static C–V takes time, and part of the trapped charge leaves during that time. A post-stress C–V therefore measures only the charge that remains after the delay. To keep the comparison valid:

1. Record the time from the end of the stress to the start of the C–V, and the duration of the C–V sweep.
2. Measure the I–V onset shift on the same device after the C–V, with a short sweep that stays near the onset (for example to $10^{-10}$ A), and record its time. The two charge values are then compared at known delays. The recovery measurement (step 5) gives the correction between them.
3. If the instrument can switch between I–V and C–V without recabling (for example through a switching unit), use that, and keep the delay as short and as fixed as possible.
4. The C–V sweep itself biases the device into depletion, which can empty traps near the interface. Start the C–V from accumulation if possible and keep the sweep the same for every device.

**Sampling limits** (`docs/measurements/instrument_setup.md`). Data are valid from about 0.5–1 ms after the voltage step with the MCSMU. Noise is about 20 nA rms on the 100 µA range; lower ranges are needed for the 21–22 V transients.

**Device variation.** Fresh-device onsets agree within about 0.03 MV/cm and 25 V transients within 0.05 MV/cm. Use at least two devices for each condition in the final data set.

---

## 7. Paper structure

The paper is organized as a test of H1 against H2.

1. **Introduction.** Classical Fowler–Nordheim fits are widely used to extract $\Delta E_C$ and $m_{ox}$ from Al₂O₃/GaN leakage. The extracted values scatter. State the central question and the two hypotheses.
2. **Model.** The calculated reference: Schrödinger–Poisson accumulation layer, Franz dispersion, in-plane momentum, no fitted parameters. The parameter band. What the model includes and leaves out (image force bounded or included).
3. **Devices and methods.** Process, C–V for $V_{FB}$ and $\varepsilon_{ox}$, ramp-rate I–V, I–V–t, temperatures (300–400 K).
4. **Results.**
   - Ramp-rate and history dependence (H1 prediction 1).
   - Transients at fixed voltage and the feedback relation (H1 prediction 2).
   - Charge after stress from I–V and C–V (H1 prediction 3).
   - Temperature dependence at 300, 350 and 400 K against the calculated reference (the H1/H2 decision).
5. **Consequence for parameter extraction.** Fits to the same device under different conditions give different "material parameters".
6. **Conclusion.** Which hypothesis the data support, and the recommended method: compare with a calculated reference and measure the time dependence.

---

## 8. Related documents

- `docs/model/README.md`: how the model is built, its effects and assumptions.
- `docs/model/framework.md`: full derivations, parameters and validation.
- `docs/measurements/measurement_comparison.md`: analysis of all measured data so far.
- `docs/measurements/instrument_setup.md`: B1500A settings and lessons learned.
- `docs/TODO.md`: task list, including the publication items.
