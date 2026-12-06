# FN leakage in SiO₂ / 4H-SiC

This directory is separate from the GaN paper. It applies the same simulator to a Ni / SiO₂ / n-4H-SiC (0001)
capacitor in accumulation. It shows how much the leakage changes when the accumulation layer is quantized
instead of classical, and how both compare with the conventional Fowler–Nordheim formula.

## Run

```bash
python3 sic/fn_sic.py
```

The full sweep takes a few minutes. `python3 sic/fn_sic.py --replot` redraws the figure from
`sic/figures/fn_sic.csv`.

## Output

| File | Content |
|---|---|
| `sic/figures/fn_sic.{png,pdf,svg}` | (a) J against the oxide field for the three calculations. (b) Ratio of the quantized current to the classical and conventional currents. |
| `sic/figures/fn_compare.{png,pdf,svg}`, `fn_compare_caption.md` | IEEE double-column figure and its caption. J against the oxide field for (a) SiO₂/Si (100), (b) SiO₂/4H-SiC and (c) Al₂O₃/GaN. Each panel has an inset table of the values used. Run `python3 sic/fn_compare.py` after `fn_si.py` and `fn_sic.py`. |
| `sic/figures/band_diagram_{gan,sic}.{png,pdf,svg}`, `band_diagram_{gan,sic}_caption.md` | IEEE double-column figure (7.16 in, serif, 8 pt, 600 dpi PNG) and its caption, one for each example. (a) Conventional FN model: all electrons tunnel from E_C(0) through φ_B = ΔE_C. (b) Quantized accumulation layer: one barrier per subband. (a) and (b) have no numbers. (c) Calculated example with the subbands that carry at least 5 % of J. `gan`: Al₂O₃/n-GaN at 3 MV/cm (E₀ 56 %, E₁ 27 %, E₂ 7 %). `sic`: SiO₂/n-4H-SiC at 4 MV/cm (E₀ 85 %, E₁ 7 %). Run `python3 sic/band_diagram.py gan` or `python3 sic/band_diagram.py sic [F_ox in MV/cm]`. |
| `sic/figures/fn_si.csv` | Si sweep from `fn_si.py`. Si (100) is calculated with two ladders of subbands (Δ₂: g_v = 2, m_z = 0.92, m_∥ = 0.19; Δ₄: g_v = 4, m_z = 0.19, m_∥ = 0.42) that share one self-consistent potential. ΔE_C = 3.15 eV, same SiO₂ values as for SiC. |
| `sic/figures/fn_gan.csv` | GaN sweep for `fn_compare.py`, with ε_ox = 8.02 |
| `sic/figures/fn_sic.csv` | ψ_S, F_ox, J, V_G, E_F − E_C at the interface and E₀ − E_F for each bias point |

## The three calculations

1. **Quantized accumulation layer.** A self-consistent Schrödinger–Poisson solution gives the subbands. The
   current is a sum over subbands of the impact frequency, the 2D density of states and the WKB transmission.
2. **Classical accumulation layer.** A Poisson solution with Fermi–Dirac statistics gives a 3D electron gas. The
   tunneling model is the same as in calculation 1.
3. **Conventional formula.** The Lenzlinger–Snow FN formula with φ_B = ΔE_C, a parabolic band and a free-electron
   emitter.

Calculations 1 and 2 use Franz two-band dispersion in SiO₂ and conserve the in-plane momentum.

## Parameters

The values are typical literature values. They are in `SIC` at the top of `fn_sic.py`.

| Parameter | Value | Note |
|---|---|---|
| ΔE_C (SiO₂/4H-SiC) | 2.7 eV | Internal photoemission |
| m_ox | 0.42 m₀ | Lenzlinger–Snow |
| E_g (SiO₂) | 8.9 eV | Franz dispersion |
| ε_ox | 3.9 | |
| t_ox | 50 nm | |
| ε_SiC (along c) | 10.0 | |
| Mass along c (M–L) | 0.33 m₀ | Confinement mass |
| In-plane mass | 0.42 m₀ | √(0.58 × 0.31) |
| Valley degeneracy g_v | 3 | Three M valleys |
| N_D | 10¹⁶ cm⁻³ | N donors, E_d = 0.07 eV |

## Assumptions specific to SiC

- For the (0001) surface, the mass along c is the same in all three M valleys. So the three valleys give one
  ladder of subbands with a degeneracy of 3.
- The in-plane mass is anisotropic (0.58 m₀ and 0.31 m₀). The model uses the geometric mean for the density of
  states and for the in-plane momentum term.
- The in-plane wave vector is counted from the valley minimum. The M valleys are at the zone boundary, so this is
  the envelope-function approximation. It is the same approach that is usual for the X valleys of Si.
- No interface traps, no fixed charge and no image force.

## Figure style

`sic/ieee_style.py` holds the common style of `fn_compare.py` and `band_diagram.py`: 7.16 in wide, serif text at 8 pt (7 pt in the inset tables), 600 dpi PNG, and one color for each model (quantized blue, classical dark gray, conventional FN teal). Warm colors are kept for the measured constant-current runs in `scripts/paper/paper_figures.py` (crimson ramp).

## Code change in `mosleak`

The parameter `g_v` (valley degeneracy) was added to `mosleak.Params`, with a default of 1. It multiplies the 3D
and 2D densities of states and the current prefactors. With `g_v = 1`, the GaN results do not change.

## Results (default parameters)

| F_ox (MV/cm) | E_F − E_C (eV) | J quantized (A/cm²) | J classical (A/cm²) | J conventional (A/cm²) | Quantized / classical | Quantized / conventional |
|---|---|---|---|---|---|---|
| 6 | 0.33 | 1.5×10⁻³ | 1.1×10⁻⁴ | 3.0×10⁻⁷ | 13.6 | 5.2×10³ |
| 7 | 0.36 | 1.0×10⁻¹ | 9.2×10⁻³ | 4.4×10⁻⁵ | 11.1 | 2.3×10³ |
| 8 | 0.40 | 2.4 | 2.6×10⁻¹ | 1.9×10⁻³ | 9.3 | 1.3×10³ |
| 9 | 0.43 | 2.8×10¹ | 3.5 | 3.7×10⁻² | 7.9 | 7.6×10² |
| 10 | 0.46 | 2.0×10² | 2.9×10¹ | 4.0×10⁻¹ | 6.9 | 5.0×10² |

E_F − E_C is at the interface. The lowest subband is 0.01–0.03 eV below E_F over this range.
