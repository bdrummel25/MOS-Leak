# Paper: trap-limited Fowler–Nordheim leakage in Ni / ALD Al₂O₃ / n-GaN capacitors

This folder describes the paper. It states the intent, the outline, the figure plan and the inputs. It also lists what is done and what is open. The literature to collect is in `literature.md`.

The target journal is J. Appl. Phys. or a journal with a similar format.

## 1. Intent

**Claim.** We measure the gate leakage of Ni / ALD Al₂O₃ (55 nm) / n-GaN capacitors in accumulation. Fowler–Nordheim (FN) tunneling from the GaN accumulation layer explains this leakage. Electrons that the measurement itself traps in the oxide reduce the current. We do not need an additional conduction path (Poole–Frenkel conduction or trap-assisted tunneling).

**Support for the claim.**

1. **An FN model with no fitted parameters.**
   - The model solves the GaN accumulation layer with a self-consistent Schrödinger–Poisson calculation.
   - It includes the Franz two-band dispersion in Al₂O₃ and conserves the in-plane momentum.
   - It uses the published ΔE_C and m_ox. The C–V measurement gives ε_ox and V_FB.
   - The textbook (Lenzlinger–Snow) FN equation with φ_B = ΔE_C is 10⁶–10⁹ times too low for this structure. The main reason is the degenerate accumulation layer: E_F is 0.4–0.7 eV above E_C at the interface.
2. **The measured J–E curve depends on how it is measured.** Measured curves are always to the right of the FN simulation, and the distance increases as the sweep rate decreases. At 0.096, 2.25 and 22 V/s, a slower sweep injects more charge before a given field and traps more electrons. The 22 V/s sweep is within 0.03–0.13 MV/cm of the simulation from 1 nA to 10 nA.
3. **Constant-current stress.**
   - The gate charges as a 75 pF capacitor until the calculated trap-free voltage V₀. This happens at t = CV₀/I, as calculated, for 1 nA to 1 µA.
   - After that time, the voltage rises only because of trapped charge.
   - At 1 nA and 10 nA, the rise depends on the injected charge Q alone, within 7 %. At 100 nA and 1 µA, where the field is above about 3.2 MV/cm, the rise at equal Q is 1.5–1.6 times larger.

**Consequences.**

- A J–E curve from a single slow sweep does not give a material property, so fits of barriers, masses or Poole–Frenkel trap depths to such curves are biased.
- FN-onset or FN-plot extraction with the textbook equation is not valid for n-GaN in accumulation.
- A textbook FN fit can match the measured current, but its parameters are not material values. Gonçalez Filho et al. (2026) fit PEALD Al₂O₃ (50 nm) on n-GaN with φ_b = 2.0 eV and m_T = 0.18 m₀. The textbook equation with these values is within a factor of 0.5–4 of our simulation from 2 to 3 MV/cm. Our simulation uses ΔE_C = 2.1 eV and m_ox = 0.35 m₀. The low fitted mass therefore takes the place of the degenerate accumulation layer.

**Position against the closest papers.** The PDFs are in `papers/` in the package.

- Bisi et al. (2016) report the same phenomena on MOCVD Al₂O₃ (25 nm). They call the current above 3.3 MV/cm (V_G/t_ox) a "parasitic" conduction and do not identify it. With V_FB and ψ_S subtracted, their onset is at about 2.4–3.0 MV/cm and 10⁻⁸·⁵ A/cm². Our trap-free simulation gives 10⁻⁸ A/cm² at 2.3 MV/cm. Their ΔV_FB follows I_G, as H1 predicts.
- Gonçalez Filho et al. (2026) state that FN dominates in Al₂O₃ up to about 3 MV/cm, and that trapping flattens the J–E curve at average fields. This is H1 in qualitative form, so H1 alone is not new. Our new results are the trap-free FN calculation with no fitted parameters, the sweep-rate dependence, and the constant-current analysis. Their current is almost independent of temperature from 25 °C to 150 °C below 3 MV/cm. This supports tunneling and our decision to omit a temperature series.
- Gonçalez Filho et al. also find Poole–Frenkel emission in Al₂O₃ above 5.5 MV/cm (φ_T = 0.87 eV). Our data stop at about 4.3 MV/cm, so we do not contest this. Schroeder (2015) shows that a straight Poole–Frenkel plot alone does not identify the mechanism. We cite it where we argue against Poole–Frenkel fits at lower fields.

**Scope decision.** This paper has no measurements at more than one temperature. The FN model explains the data within its parameter band, so there is no reason to look for other mechanisms. The discussion must state this decision and the residual differences (Section 6).

## 2. Outline

1. **Introduction.**
   - ALD Al₂O₃ is the common gate dielectric on GaN.
   - Published leakage analyses use Poole–Frenkel conduction, trap-assisted tunneling, or textbook FN fits.
   - Trapping in Al₂O₃ on GaN is well known: positive-bias instability, Bisi et al. (2016), and Gonçalez Filho et al. (2026).
   - Bisi et al. attribute the high-field current to an unidentified "parasitic" conduction. Gonçalez Filho et al. fit the textbook FN equation and state that trapping flattens the curve.
   - The question: is the "extra" behavior of the leakage only FN current reduced by charge that the measurement traps? Can a model with no fitted parameters show this quantitatively?
2. **Devices and methods.**
   - Ni / ALD Al₂O₃ 55 nm / n-GaN (0001), N_D = 1×10¹⁶ cm⁻³, area 5.94×10⁻⁴ cm².
   - Quasi-static C–V, I–V sweeps at three rates, and constant-current stress at four currents, all on fresh devices.
   - Instrument settings are in `docs/measurements/instrument_setup.md`.
3. **FN model.**
   - The Schrödinger–Poisson accumulation layer, the quantized subbands, the Franz dispersion, the WKB transmission, and in-plane momentum conservation.
   - The parameters and the band ΔE_C ± 0.1 eV, m_ox ± 0.05 m₀.
   - The comparison with Lenzlinger–Snow.
   - Figures A and B.
4. **C–V and interface-region traps.** Figure C.
   - ε_ox = 8.02 ± 0.07 and V_FB = 1.86 V. These convert V_G to F_axis.
   - D_IRT from the quasi-static C–V.
   - Hysteresis: about 4–10×10¹¹ cm⁻² of electrons are trapped at fields near 1.2 MV/cm, where no FN current flows. This is direct exchange with the accumulation layer.
   - Pre- and post-stress C–V give the charge that stays after a constant-current run.
5. **Results.**
   - Figure D (J–E): the sweep-rate dependence, the 22 V/s sweep near the simulation, the repeat device within 2.3 %, and the constant-current lines with time marks.
   - Figure E (constant-current onset): charging to V₀ at CV₀/I, then the rise from trapped charge.
   - Table: the rise ΔV(Q) for the four currents.
6. **Discussion.**
   - H1 (trap-limited FN) against H2 (an additional conduction path).
   - Why a single J–E curve is not a material property.
   - The relation to Bisi et al., Gonçalez Filho et al. (2026) and Schroeder (2015). Put the onset of Bisi et al. on the simulation after the V_FB and ψ_S correction. Show that the textbook fit of Gonçalez Filho et al. (m_T = 0.18 m₀) gives the same current as the simulation with m_ox = 0.35 m₀.
   - Field-dependent capture at more than about 3.2 MV/cm.
   - Residual difference: the 22 V/s sweep is above the simulation below about 2.4 MV/cm. This is inside the parameter band.
   - Device-to-device V_FB: relative to 1.86 V, the flat-band voltage is 1.85 V lower on the 1 nA device, 0.65 V lower on the 1 µA device and 0.25 V higher on the 100 nA device. With its own V_FB, each line is right of the simulation. State how V_FB was measured for each device, and check V_FB on the 10 nA device.
   - Limitations: device count, and no temperature series.
7. **Conclusions.**

## 3. Figures

| Paper figure | Content | Status | Source |
|---|---|---|---|
| A. Band diagram | FN tunneling from the quantized accumulation layer. Subbands and \|ψ\|², the barrier at E_F, the tunneling path, the Franz (non-parabolic) imaginary band in Al₂O₃ against the parabolic one. | **Draft exists.** `figures/fig02_band_diagram.*` shows the subbands and the tunneling path. Add the Franz dispersion panel (κ(E), two-band against parabolic) and use ε_ox = 8.02. | `scripts/model/fig02_band_diagram.py` |
| B. FN simulator | How the simulator works and what each effect does: quantized against classical accumulation, Franz against parabolic, and the Lenzlinger–Snow line with φ_B = ΔE_C. | **Draft exists.** `figures/fig01_JE.*` uses ε_ox = 9.0. Change to 8.02, and add a flow chart or a breakdown of the 10⁶–10⁹ factor (accumulation-layer E_F, quantization ×7–26, Franz ×5.6). | `scripts/model/fig01_JE.py`, `docs/model/framework.md` |
| C. C–V with D_IRT | Quasi-static C–V of a representative device (two consecutive sweeps), ε_ox and V_FB, D_IRT against energy, hysteresis. Later: pre- and post-stress C–V. | **To do.** Data are in the package. The method (CHL) is in `docs/TODO.md`. | new script |
| D. J–E | `figures/paper/fig1_JE.*` | **Done.** | `scripts/paper/paper_figures.py` |
| E. Constant-current onset | `figures/paper/fig2_ccs_onset.*` | **Done.** | `scripts/paper/paper_figures.py` |

The captions of D and E are in `figures/paper/captions.md`. The key numbers are in `figures/paper/numbers.txt`, and the plotted data are in `figures/paper/data/*.csv`.

## 4. Data

Raw data stay outside the repository. The package `paper_package.zip` holds them, together with a copy of this repository. Each raw file keeps its instrument settings file (`-s.txt`). The I–V sweep files carry a key after `I_V Sweep_` (1, 4, 6, 7), which `scripts/paper/paper_figures.py` uses.

| Data | Files | Use |
|---|---|---|
| Sweep 0.096 V/s | `raw_data/iv_sweeps/I_V Sweep_4_12_3_2026 4_49_41 PM_.txt` | Figure D |
| Sweep 2.25 V/s | `raw_data/iv_sweeps/I_V Sweep_1_12_3_2026 4_42_23 PM_.txt` | Figure D |
| Sweep 22 V/s | `raw_data/iv_sweeps/I_V Sweep_7_12_4_2026 10_22_18 AM_.txt` | Figure D |
| Sweep 22 V/s, second device | `raw_data/iv_sweeps_repeat/I_V Sweep_6_12_4_2026 10_18_50 AM_.txt` | Repeat; agrees within 2.3 % |
| Constant current 1 nA, 10 nA, 100 nA, 1 µA | `raw_data/constant_current/ccs_*.txt` (the original names are in `raw_data/README.md`) | Figures D and E |
| Quasi-static C–V | `raw_data/cv/`: 20 sweeps, devices R1C3, R2C2, R3C1, R4C2 (12/1/2026) | Figure C, ε_ox |
| Papers | `papers/`: Bisi et al. (2016), Gonçalez Filho et al. (2026), Schroeder (2015), Lenzlinger and Snow (1969). Not in the repository. | Literature, Section 6 |
| Not used | `raw_data/iv_sweeps_not_used/`: 12 V/s sweep (2 PLC, 1 nA range boundary), sweep on a pre-stressed device, other sweeps from 12/3, 25 V constant-voltage run | Kept for reference |

**Representative C–V device.** R1C3, device DCP_1, sweeps at 3:15:57 PM and 3:18:09 PM. Of the nine devices with two consecutive sweeps, it changes least between them: the up sweep moves +0.21 V and the hysteresis is 0.97 V, then 0.81 V. It also has the largest accumulation capacitance (C_max = 0.99 C_ox). The first sweep covers ±9.8 V, and the second covers ±10 V.

## 5. Open items

- [ ] Pre- and post-stress C–V on the constant-current devices. Record the delay between the end of the stress and the C–V.
- [ ] Repeat the 2.25 V/s sweep on a second fresh device (0.05 V step, 1 PLC, 100 nA range boundary, Time in the export).
- [ ] Figure C: D_IRT analysis script.
- [ ] Figures A and B: update to ε_ox = 8.02, and add the Franz dispersion panel and the breakdown of the factor.
- [ ] The gate capacitance from the charging ramps is 74–75 pF. Figure E uses 78 pF. Decide which value to show, and state the source.
- [ ] Literature: collect the papers in `literature.md` and check the entries that are marked "verify".
- [ ] Optional: predict the three sweeps from a trap model fitted to the constant-current runs, with no new parameters. This is the strongest quantitative test of H1.

## 6. Reproduce the figures

```bash
pip install -r requirements.txt
```

```bash
PAPER_IV_DIR=raw_data/iv_sweeps PAPER_CCS_DIR=raw_data/constant_current python3 scripts/paper/paper_figures.py
```

The model line comes from `figures/data/fig03_model.csv` and the band from `figures/data/fig04_fn_band.csv`. `scripts/measured/fig03_JE_measured.py` recalculates the model line.
