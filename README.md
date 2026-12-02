# MOS-Leak

MOS-Leak is a gate-leakage (J–E) simulator for metal / ALD Al₂O₃ / n-GaN (0001) capacitors. The first device has Si doping of 1×10¹⁶ cm⁻³.

The simulator solves the GaN charge with a self-consistent Schrödinger–Poisson model on a non-uniform mesh. It does not use a triangular-well approximation. The tunneling current comes from the quantized accumulation layer. The structure of the semiconductor solve follows the CHL analysis in the CHL_Overview repository.

## Documents

- [`docs/framework.md`](docs/framework.md) gives the mathematical framework, the parameter table and the validation plan.

## Stages

| Stage | Content | Status |
|---|---|---|
| 1 | Schrödinger–Poisson solve, Fowler–Nordheim tunneling, lumped series resistance | Framework written. Code not started. |
| 2 | Image-force barrier lowering, Franz two-band dispersion in Al₂O₃ | Background in the framework, Section 11 |
| 3 | Interface states, border traps, defective GaOₓ interlayer | Entry points in the framework, Section 12 |

All material parameters are assumed values at this time. Section 3 of the framework lists them with their expected ranges.
