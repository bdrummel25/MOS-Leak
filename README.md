# MOS-Leak

MOS-Leak calculates the ideal gate leakage of vertical Ni / ALD Al₂O₃ / n-GaN (0001) capacitors in accumulation and compares it with measurements. The first devices have a 55 nm oxide and Si doping of 1×10¹⁶ cm⁻³.

The model solves the GaN accumulation layer with a self-consistent Schrödinger–Poisson calculation on a non-uniform mesh, without a triangular-well approximation. The Fowler–Nordheim current comes from the quantized subbands, with the Franz two-band dispersion in Al₂O₃ and conservation of the in-plane momentum. The model has no fitted parameters. The measurements test whether the deviation of measured leakage from this calculated line comes from charge trapped during the measurement (`docs/research_plan.md`).

## Repository layout

| Path | Content |
|---|---|
| `mosleak/` | Model package (Schrödinger–Poisson solver, tunneling, bias sweep) |
| `tests/` | Validation checks of the model |
| `scripts/model/` | Model figures (1, 2) and calculations |
| `scripts/measured/` | Analysis of measured data (Figures 3–11) |
| `scripts/pubstyle.py` | Shared figure style |
| `figures/` | Figures, captions and plotted data; index in `figures/README.md` |
| `docs/` | Documentation; index in `docs/README.md` |
| `paper/` | Paper plan, outline, figure plan and literature list (`paper/README.md`) |
| `scripts/paper/` | Publication figures (`figures/paper/`) |

## Documentation

| Document | Content |
|---|---|
| `docs/research_plan.md` | Question, hypotheses, measurement matrix, paper structure |
| `docs/model/README.md` | How the model is built, effects, assumptions, use |
| `docs/model/framework.md` | Full mathematical framework and validation |
| `docs/measurements/measurement_comparison.md` | Analysis of the measurements |
| `docs/measurements/instrument_setup.md` | Instrument settings and lessons learned |
| `docs/TODO.md` | Task list |

## Use

```bash
pip install -r requirements.txt
```

```bash
python3 -m pytest -q tests
```

```bash
python3 scripts/model/fig01_JE.py --replot
```

```python
from mosleak import Params, sweep
r = sweep(Params(eps_ox=8.02))        # dict with psi_S, F_ox, J, V_G, V_app, V_FB (SI units)
```

Figure scripts for measured data read the raw files from folders given by environment variables (`docs/measurements/instrument_setup.md`, Section 5). Raw data are not in the repository.

## Model stages

| Stage | Content | Status |
|---|---|---|
| 1 | Schrödinger–Poisson solve, Fowler–Nordheim tunneling with Franz dispersion and in-plane momentum conservation, series resistance | Implemented, validated (12 tests) |
| 2 | Image-force barrier lowering | On hold; must be included or bounded before publication |
| 3 | Interface states, border traps, interlayer | Entry points in `docs/model/framework.md`, Section 12 |
