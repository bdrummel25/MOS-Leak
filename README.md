# MOS-Leak

MOS-Leak is a gate-leakage (J–E) simulator for vertical Ni / ALD Al₂O₃ / n-GaN (0001) capacitors in accumulation. The first device has a 55 nm oxide and Si doping of 1×10¹⁶ cm⁻³.

The simulator solves the GaN charge with a self-consistent Schrödinger–Poisson model on a non-uniform mesh. It does not use a triangular-well approximation. The Fowler–Nordheim current comes from the quantized accumulation layer, with the Franz two-band dispersion in Al₂O₃ and conservation of the in-plane momentum. The structure of the semiconductor solve follows the CHL analysis in the CHL_Overview repository.

## Use

```
pip install -r requirements.txt
python3 -m pytest -q tests              # validation checks, about 20 s
python3 scripts/fig01_JE.py             # Figure 1, full sweep, about 4 min
python3 scripts/fig01_JE.py --replot    # redraw Figure 1 from figures/data/fig01_JE.csv
python3 scripts/fig02_band_diagram.py   # Figure 2, band diagram at 4 MV/cm, about 1 min
```

```python
from mosleak import Params, sweep
r = sweep(Params(t_ox_nm=55.0))        # dict with psi_S, F_ox, J, V_G, V_app, V_FB (SI units)
```

## Contents

| Path | Content |
|---|---|
| `docs/framework.md` | Mathematical framework, parameter table, validation, open items |
| `docs/TODO.md` | To-do list, with every assumption that needs a check |
| `mosleak/` | Solver package |
| `scripts/` | One script per figure, and the shared figure style |
| `figures/` | Figures (PDF, SVG, PNG), captions, and the plotted data in `figures/data/` |
| `tests/` | Validation checks |

## Stages

| Stage | Content | Status |
|---|---|---|
| 1 | Schrödinger–Poisson solve, Fowler–Nordheim tunneling with Franz dispersion and in-plane momentum conservation, series resistance | Implemented. Figures 1 and 2. |
| 2 | Image-force barrier lowering | On hold. Background in the framework, Section 11. |
| 3 | Interface states, border traps, defective GaOₓ interlayer | Entry points in the framework, Section 12. |

All material parameters are typical literature values. Section 3 of the framework lists them with their expected ranges.
