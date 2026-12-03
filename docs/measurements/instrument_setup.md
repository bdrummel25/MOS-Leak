# Instrument setup (Keysight B1500A, EasyEXPERT)

Settings that produced valid data in this project, and the problems found on the way. Menu names follow EasyEXPERT classic tests and can differ between versions.

Device: Ni / ALD Al₂O₃ (55 nm) / n-GaN capacitor, 275 µm gate diameter (area $5.94\times10^{-4}$ cm², oxide capacitance about 77 pF). Gate positive (accumulation), back contact to ground.

---

## 1. I–V sweeps (I/V Sweep classic test)

| Setting | Value | Reason |
|---|---|---|
| Unit | HV SMU or HP SMU, V mode, VAR1 | |
| Step | 50 mV (100–500 mV for faster ramps) | Field resolution 0.009 MV/cm per 50 mV |
| Ramp rate | Set by the delay per step: Hold time applies only to the first point | Ramp rate = step / (delay + step period) |
| ADC | HS ADC, **PLC** mode, factor 1 | Fixed integration time (one line cycle) in every range; rejects 50/60 Hz pickup. AUTO mode changes the integration time with the range. |
| Current range | **FIXED 100 nA** for sweeps that stop near 100 nA; LIMITED with 10 nA lowest range for sweeps to breakdown | Avoids range changes, which add settling time and change the ramp rate within a sweep |
| Compliance | 100 nA for low-field sweeps; 1 mA for breakdown sweeps | |
| Sweep status | Stop at compliance for low-field sweeps | CONTINUE AT ANY holds the current at compliance for the rest of the sweep and keeps injecting charge |
| Filter | ON for sweeps | |

**Measured step period** with Delay = 0, 1 PLC and a fixed range: at most 32 ms. Ramp rates: ≥ 1.5 V/s (50 mV), ≥ 0.38 V/s (0.1 s delay), ≥ 0.094 V/s (0.5 s delay).

**Time stamps** in the data files ("Test time") are the **end** times of the tests.

**Current offset.** Each sweep has a constant offset of a few pA (−9 to +4 pA observed). It changes from sweep to sweep and became more negative with stress on two fresh devices. The analysis subtracts the median current over 0–9 V of each sweep (`remove_offset` in `scripts/measured/fig03_JE_measured.py`). A probe-lifted run before and after a series would separate the instrument part.

**Noise** with the fixed 100 nA range: 6–7 pA without delay, 3.5 pA with delay. The analysis uses currents above 30 pA.

---

## 2. Current transients (I/V-t Sampling classic test), MCSMU settings used so far

These settings produced the transients of Figures 11 and 12 on the MCSMU probe, which has non-triaxial cabling. New runs use the HV SMU on the triaxial probe (Section 4). The 15 V base hold partly fills the border traps before the step (`measurement_comparison.md`, Section 4.6).

| Setting | Value | Reason |
|---|---|---|
| Unit | **MCSMU** (HP SMU for data after about 5 ms) | Shorter settling |
| Output Sequence | **SIMULTANEOUS** | Enables the Base value: the output holds Base for the Base Hold Time and steps to Source at t = 0 |
| Base / Base Hold Time | 15 V / 1 s | Small step from below the current onset; the base injects almost no charge |
| Source | Target voltage | |
| Linear/Log | LOG10 for long runs (interval must be ≥ 2 ms); LINEAR for 0.1–1 ms intervals | |
| Hold Time | 0 s | |
| Current range / compliance | FIXED, 100 µA | Lower ranges have longer settling and wait times |
| ADC | HS ADC, MANUAL, factor 1–19 | Larger factor lowers the noise but needs a longer interval |
| Advanced: Output Wait and Measurement Wait factors | **0** | With factor 1 the first sample came 3.9 ms (1 mA range), 7 ms (100 µA) or 40 ms (10 µA) after the step |
| Advanced: SMU Filter | OFF | The filter slows the voltage step |
| Advanced: Bias Hold after Measurement | OFF | Output returns to 0 V after each run |
| Measurement (ADC dialog) | Force and Compliance Sides, where offered | Records V1, which shows when the step is complete |
| Stop condition | I1 > 90 % of compliance, **Enable Delay longer than the charging time** (1 ms) | Otherwise the run stops on the charging current at the first sample |

**Validity.** A 10 V to 14 V reference step (no tunneling current) reaches 14.000 V by 1 ms, and the current is at the noise level from 1 ms on. With LOG10 sampling and averaging, the first valid point came at 0.48 ms. Drop samples taken before V1 reaches the set value (the analysis does this).

**Noise.** 17–20 nA rms on the MCSMU 100 µA range with one sample per point; 5–6 nA rms on the HP SMU 10 µA range with 10 samples per point.

**Each transient changes the device.** Trapped charge stays for minutes or longer at 0 V. Use one fresh device per transient.

---

## 3. Problems found and their causes

| Symptom | Cause | Fix |
|---|---|---|
| MCSMU at 100 µA compliance with the voltage rising slowly, also with the probe lifted | The HP SMU protector was still in the cable path | Remove the protector; isolate faults by testing the output, the bare cable, each adapter and the probe arm in turn |
| First sample 5–40 ms after the step | Instrument settling wait, which depends on the current range | Wait factors 0 and SIMULTANEOUS output |
| Error: "Sampling interval for I/V-t LOG10 sampling must be between 0.002 s and 65.535 s" | Logarithmic sampling needs an interval of at least 2 ms | Use LINEAR for shorter intervals |
| 0.1 ms linear sampling very slow to run | Large number of points | Use 1 ms linear or LOG10 sampling |
| Base field not editable | Output Sequence was SEQUENTIAL | Use SIMULTANEOUS |
| Plot shows only part of a noise run | Logarithmic Y axis hides zero and negative currents | Use a linear Y axis for noise runs |
| Constant-current run on the MCSMU probe: the gate voltage ramps at 80 V/s at 100 nA (1.25 nF on the gate line; the device has 77 pF). Probe lifted: about 0.85 nF. | Non-triaxial cabling on the MCSMU probe | Use the HV SMU with triaxial cabling. Probe-lifted test on that path: 100 nA reaches 50 V within 2.73 ms, so the path adds at most 5.5 pF. With a device the ramp is set by the device (about 77 pF, about 1300 V/s at 100 nA) and reaches the trap-free voltage (about 19 V) in about 15 ms. An earlier 72 pF result on the HP SMU came from a wrongly connected cable. |
| Slope change near $1.2\times10^{-7}$ A in early sweeps | Automatic range change (voltage readback leaves the set-point grid) | Fixed range |

---

## 4. HV SMU on the triaxial probe: constant current and constant voltage (I/V-t Sampling)

The constant-current and the constant-voltage tests both use the HV SMU on the probe with triaxial cabling. The path adds at most 5.5 pF (Section 3). The speed of a constant-current run is set by the device capacitance (about 77 pF), not by the instrument; at 100 nA the gate reaches the trap-free voltage (about 19 V) in about 15 ms.

### 4.1 Settings common to both tests

| Setting | Value | Reason |
|---|---|---|
| Channel | HV SMU (Channel tab), triaxial probe | Low path capacitance, guarded |
| Output Sequence | SIMULTANEOUS | Enables the Base value |
| Base Hold Time | 1 s | |
| Base | 0 V (voltage mode) or 0 A (current mode) | Both tests start from the same state. A base near 15 V partly fills the border traps before the step. |
| Hold Time | 0 s | |
| Advanced: Output Wait and Measurement Wait factors | 0 | No settling wait before the first sample |
| Advanced: SMU Filter | OFF | Faster step |
| Advanced: Bias Hold after Measurement | OFF | Output returns to 0 V after the run |
| ADC | HS ADC, MANUAL, factor 19 | Averaging lowers the noise; LOG10 sampling allows it |
| Sampling | LOG10, interval 2 ms, 49 samples for about 80 s (more samples for a longer run) | LOG10 needs an interval of at least 2 ms |
| List Display | Time, V1, I1 | Exported columns |

### 4.2 Constant current

| Setting | Value |
|---|---|
| Mode | I |
| Base | 0 A |
| Source | 100 nA (also 10 nA and 1 µA, on further fresh devices) |
| Compliance | 30 V on devices (breakdown is about 40 V); 50 V only with the probe lifted |
| Voltage measurement range | LIMITED |
| Stop condition | V1 > 29 V, Enable Delay 1 ms |

The recorded current is the set value. The analysis subtracts the charging current $C\,dV/dt$, with $C$ from the slope of the initial voltage ramp.

### 4.3 Constant voltage

| Setting | Value | Reason |
|---|---|---|
| Mode | V | |
| Base | 0 V | Same start as the constant-current test |
| Source | 25 V (21 and 23 V on further fresh devices) | |
| Compliance | 100 µA | Charges about 77 pF to 25 V in about 20 µs |
| Current range | FIXED 100 µA | The early current at 25 V is about 12 µA, which a 10 µA range would clip; automatic ranging adds delays. If the HV SMU has no 100 µA range, use the smallest fixed range of at least 20 µA. |
| Measurement | Force and Compliance Sides, where offered | Records V1, which confirms the step |
| Stop condition | I1 > 90 µA, Enable Delay 1 ms | The delay keeps the charging current from stopping the run |

### 4.4 Checks before device runs (HV SMU, constant voltage)

1. Noise: Base 0 V, Source 0 V, 100 µA range. The MCSMU gave about 20 nA rms with one sample per point; factor 19 should give several times less.
2. Settling: Base 10 V, Source 14 V (no tunneling current). The time at which the current reaches the noise level is the earliest valid point.

### 4.5 Device runs

One fresh device per run; record the device name.

| Run | Test | Purpose |
|---|---|---|
| 1 | Constant voltage, 0 → 25 V | Comparison with the earlier MCSMU 100 s transient |
| 2 | Constant current, 100 nA | Repeat from 0 A |
| 3 onward | Constant current at 10 nA and 1 µA; constant voltage at 21 and 23 V | Capture of injected electrons (curves coincide against fluence) or direct border-trap filling (curves coincide against time); field dependence |

### 4.6 Status

Constant current at 100 nA on the HV SMU (one device): the gate voltage ramps to the onset in about 15 ms and then rises steadily to 30 V over about 100 s. From 4 s to 32 s it agrees within 0.05–0.13 V with the earlier MCSMU run on another device, although that ramp took about 0.25 s.

### 4.7 Safety

The HV SMU can source very high voltages. Keep the voltage compliance at 30 V on all device runs. The B1500A interlock is needed above about 42 V (to be confirmed); these runs stay below it.

## 5. Quasi-static C–V

Used for $\varepsilon_{ox}$ (8.02 ± 0.07 for 55 nm) and $V_{FB}$. Changing from the I–V cabling to the C–V setup takes time, so a C–V after stress measures only the charge that remains after that delay. Record the delay and compare with an I–V onset shift measured at a known delay (`docs/research_plan.md`, Section 6).

---

## 6. Raw data

Raw measurement files are not in the repository. The scripts read them from folders given by environment variables:

| Variable | Content | Used by |
|---|---|---|
| `MEAS_DIR` | First data set (six sweeps, quasi-static C–V) | Figures 3–5 |
| `TWO_SWEEP_DIR` | Two back-to-back sweeps on D1_R2C2 | Figure 6 |
| `RATE_DIR` | Ramp-rate series (first device; D5_R3C2 bracketed series) | Figures 7–10 |
| `STEP_DIR` | Step-size series on D5_R3C2 | Figure 10 |
| `SAMPLING_DIR` | I/V-t sampling files, several folders separated by `:` | Figure 11 |
| `TRANSIENT_FILE` | The 100 s fixed-voltage transient | Figure 12 |
| `CCS_FILE` | The constant-current stress run | Figure 13 |
