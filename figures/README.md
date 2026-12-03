# Figures

Each figure has a PDF, SVG and PNG (600 dpi) file, a caption file (`*_caption.md`) and the plotted or printed numbers in `data/`. Scripts for Figures 3–11 need raw data folders (see `docs/measurements/instrument_setup.md`, Section 5).

| Figure | Script | Content | Inputs |
|---|---|---|---|
| 1 | `scripts/model/fig01_JE.py` | Calculated $J$ against $F_{ox}$: quantized and classical accumulation layer, Lenzlinger–Snow formula | Model only (`--replot` uses `data/fig01_JE.csv`) |
| 2 | `scripts/model/fig02_band_diagram.py` | Band diagram at 4 MV/cm with subbands and tunneling path | Model only |
| 3 | `scripts/measured/fig03_JE_measured.py` | Six measured sweeps with the calculated line | `MEAS_DIR` (`--replot` uses `data/fig03_model.csv`) |
| 4 | `scripts/measured/fig04_trapped_charge.py` | One sweep (R3C1_D9): Poole–Frenkel fit at low field, calculated line with parameter band, field deficit | `MEAS_DIR` |
| 5 | `scripts/measured/fig05_two_sweeps.py` | Expected result of two back-to-back sweeps if all charge stays (upper limit) | `MEAS_DIR` |
| 6 | `scripts/measured/fig06_two_sweeps_measured.py` | Measured back-to-back sweeps on D1_R2C2 | `TWO_SWEEP_DIR` |
| 7 | `scripts/measured/fig07_ramp_rate.py` | Ramp-rate series, fast to slow, first device | `RATE_DIR` |
| 8 | `scripts/measured/fig07_ramp_rate.py` with `FIG=fig08_ramp_rate_bracketed` | Bracketed ramp-rate series on D5_R3C2 | `RATE_DIR` |
| 9 | `scripts/measured/fig09_onset_aligned.py` | Figure 8 sweeps shifted to a common onset | `RATE_DIR` |
| 10 | `scripts/measured/fig10_step_size.py` | Ramp rates 0.09–15 V/s (delay and step size), common onset | `RATE_DIR`, `STEP_DIR` |
| 11 | `scripts/measured/fig11_transients.py` | Current transients at 21 and 25 V on fresh devices, 0.5 ms to 100 s | `SAMPLING_DIR` |
| 12 | `scripts/measured/fig12_trapping_fit.py` | 100 s transient: measured current, trap-free current, example trapping model; capture spectrum $dN/d\log_{10}Q$ | `TRANSIENT_FILE` |
| 13 | `scripts/measured/fig13_constant_current.py` | Constant-current stress at 100 nA: gate-voltage shift and equivalent trapped charge against injected fluence | `CCS_FILE` |

`data/calc_temperature.csv` comes from `scripts/model/calc_temperature.py` (calculated current at 300, 350 and 400 K).
