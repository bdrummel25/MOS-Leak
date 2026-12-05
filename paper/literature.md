# Literature to collect

Status:
- **Found** means the search in this project located the paper, and the link was seen.
- **Verify** means the reference comes from memory. Check the authors, the year and the pages before you cite it.

## A. Closest prior work (must be addressed in the paper)

| Reference | Status | Why it matters |
|---|---|---|
| D. Bisi, S. H. Chan, X. Liu, R. Yeluri, S. Keller, M. Meneghini, G. Meneghesso, E. Zanoni, U. K. Mishra, "On trapping mechanisms at oxide-traps in Al₂O₃/GaN metal-oxide-semiconductor capacitors," Appl. Phys. Lett. **108**, 112104 (2016). doi:10.1063/1.4944466 | Found, PDF in `papers/` | MOCVD Al₂O₃ (25 nm, 1000 °C anneal) on n-GaN, Al/Au gate. Low field: displacement current from near-interface traps, I_G ∝ t⁻¹. Above V_CRIT = 8 V (3.3 MV/cm as V_G/t_ox) they report "parasitic leakage" and a positive ΔV_FB that follows I_G (Fig. 4b). ΔV_FB is 2.85 V after 1 ks at 12 V and recovers very slowly. They do not identify the high-field conduction. With V_FB and ψ_S subtracted, their onset is about 2.4–3.0 MV/cm at 10⁻⁸·⁵ A/cm². Our trap-free simulation gives 10⁻⁸ A/cm² at 2.3 MV/cm. This is the main paper for the H2 interpretation. |
| W. Gonçalez Filho, M. Borga, K. Geens, M. A. Khan, D. Cingu, U. Chatterjee, S. Decoutere, W. Knaepen, S. Kizir, P. Arnou, B. Bakeroot, "Poole–Frenkel emission and bulk charge trapping in AlON deposited on GaN and comparison to Al₂O₃," J. Appl. Phys. **139**, 024101 (2026). doi:10.1063/5.0281468 | Found, PDF in `papers/` | PEALD Al₂O₃ and AlON (50 nm) on n-GaN (5×10¹⁸ cm⁻³), TiN gate, 25–150 °C. The field is (V_G − φ_MS − ψ_S)/t_ox with ψ_S ≈ 0. Al₂O₃: textbook FN up to about 3 MV/cm with φ_b = 2.0 ± 0.2 eV and m_T = 0.18 ± 0.05 m₀, almost independent of temperature. Poole–Frenkel above 5.5 MV/cm with φ_T = 0.87 eV and ε_opt = 2.77. They state that trapping flattens the curve at average fields in both films, and they show double-sweep hysteresis. The textbook equation with their Al₂O₃ values is within a factor of 0.5–4 of our simulation (ΔE_C = 2.1 eV, m_ox = 0.35 m₀) from 2 to 3 MV/cm. This is the closest qualitative statement of H1 and the most similar film. |
| "Metal-oxide barrier extraction by Fowler–Nordheim tunnelling onset in Al₂O₃-on-GaN MOS diodes," https://www.researchgate.net/publication/260538303 | Found (authors, journal: verify) | Gives ΔE_C = 2.13 eV from the FN onset. Check how the GaN side is modeled. Our result says the textbook FN is 10⁶–10⁹ times off for n-GaN. |
| H. Schroeder, "Poole–Frenkel-effect as dominating current mechanism in thin oxide films—An illusion?!," J. Appl. Phys. **117**, 215103 (2015). doi:10.1063/1.4921949 | Found, PDF in `papers/` | Simulation of MIM stacks with thermionic injection and drift–diffusion in the film. With one trap type, the Poole–Frenkel effect does not give the Poole–Frenkel slope and is mostly negligible. Only exact compensation with a shallow compensating trap gives the slope. Conclusion: Poole–Frenkel as the dominant mechanism in films of about 30 nm is improbable. It does not treat a semiconductor accumulation layer or tunneling injection. |

## B. Al₂O₃ on GaN: parameters, interface and trapping

| Reference | Status | Use |
|---|---|---|
| S. Ganguly et al., "Barrier height, interface charge and tunneling effective mass in ALD Al₂O₃/AlN/GaN HEMTs," https://www.researchgate.net/publication/252043479 | Found (authors, venue: verify) | Tunneling mass and barrier from Ni/Al₂O₃/Ni diodes; FN above about 5 MV/cm. |
| "Status of Aluminum Oxide Gate Dielectric Technology for Insulated-Gate GaN-Based Devices," Materials **15**, 791 (2022). doi:10.3390/ma15030791 | Found | Review: ΔE_C, D_it, trapping, PBTI. |
| A. Lagger et al., "Towards understanding the origin of threshold voltage instability of AlGaN/GaN MIS-HEMTs," IEEE IEDM (2012) or IEEE Trans. Electron Devices (2014) | Verify | Oxide traps near the interface with a wide distribution of time constants. |
| T.-L. Wu et al. (imec), PBTI in GaN MIS-HEMTs, defect-band model | Verify | Defect band in the oxide; capture depends on the field. |
| del Alamo group (MIT), PBTI in GaN MOSFETs with oxide directly on GaN: https://mtlsites.mit.edu/users/alamo/pdf/2016/RC-254%20slides.pdf | Found (slides) | Recoverable trapping in existing oxide traps, and new traps at harsh stress. Find the journal version. |
| M. Choi, A. Janotti, C. G. Van de Walle, "Native point defects and dangling bonds in α-Al₂O₃," J. Appl. Phys. **113**, 044501 (2013) | Verify | Trap levels in Al₂O₃. |
| T. Hashizume group (Hokkaido), Al₂O₃/GaN interface states from C–V | Verify (pick 1–2 papers) | D_it and D_IRT methods on GaN. |
| "Influence of carbon impurities and oxygen vacancies in Al₂O₃ film on Al₂O₃/GaN MOS capacitor characteristics," AIP Advances **8**, 105103 (2018) | Found | Border traps; flat-band shift from electrons injected out of the accumulation layer. |
| "Impact of oxygen precursor flow on the forward bias behavior of MOCVD-Al₂O₃ dielectrics grown on GaN," J. Appl. Phys. **122**, 174101 (2017) | Found | Forward-bias leakage and trapping in Al₂O₃ on GaN. |

## C. FN tunneling theory and corrections

| Reference | Status | Use |
|---|---|---|
| M. Lenzlinger, E. H. Snow, "Fowler–Nordheim tunneling into thermally grown SiO₂," J. Appl. Phys. **40**, 278 (1969). doi:10.1063/1.1657043 | Found, PDF in `papers/` | The textbook equation used for comparison. Emission from Si, Al and Mg into SiO₂ (640–5000 Å) over five decades. The accumulated Si is treated as a metal, the field is V/t_ox, and the mass in the forbidden gap is a constant, fitted m*. Image-force lowering uses the static ε = 3.9. The FN slopes give m* = 0.42 (Si), 0.39 (Al) and 0.48 (Mg). The temperature dependence needs m* ≈ 0.95, and the paper does not resolve this conflict. The currents are 5–10 times below theory, which they attribute to trapping. Each device is first stressed for 2 h at 10⁻¹⁰ A/cm², and the current falls by about ten times. The high-current part of the I–V curve injects that charge in less than 1 s. Trapping therefore continues during the sweep and can change the FN slope. Our simulator differs in five points. It uses a quantized emitter with GaN masses and Franz dispersion. It conserves in-plane momentum and integrates Fermi–Dirac at T. It includes ψ_S and V_FB, and it has no fitted parameter. It includes no image force. |
| W. Franz, two-band (Franz) dispersion in the forbidden gap, Handbuch der Physik **17** (1956) | Verify | Non-parabolic imaginary band in Al₂O₃. |
| Z. A. Weinberg, "On tunneling in metal-oxide-silicon structures," J. Appl. Phys. **53**, 5052 (1982) | Verify | Image force and emitter effects on FN in MOS. |
| K. F. Schuegraf, C. Hu, quantum corrections to FN from an accumulation layer (IEEE TED, early 1990s) | Verify | Si precedent for quantization corrections to FN. |
| L. F. Register, E. Rosenbaum, K. Yang, "Analytic model for direct tunneling current in polycrystalline silicon-gate MOS devices," Appl. Phys. Lett. **74**, 457 (1999) | Verify | Tunneling from quantized subbands in Si. |
| K. Li et al., "Compact modeling of gate leakage phenomenon in GaN HEMTs," SISPAD 2020: https://in4.iue.tuwien.ac.at/pdfs/sispad2020/SISPAD2020_11-2.pdf | Found | Schrödinger–Poisson with FN for HEMT gates. This is the closest GaN modeling work. |
| "Modeling the reverse gate-leakage current in GaN-channel HFETs: realistic assessment of Fowler–Nordheim and leakage at mesa sidewalls," IEEE (2018): https://ieeexplore.ieee.org/abstract/document/8396838/ | Found | FN in III-nitride gates. |

## D. Trapping during FN injection (SiO₂ method)

| Reference | Status | Use |
|---|---|---|
| Y. Nissan-Cohen, J. Shappir, D. Frohman-Bentchkowsky, "Trap generation and occupation dynamics in SiO₂ under charge injection stress," J. Appl. Phys. **60**, 2024 (1986) | Verify | ΔV against injected charge, capture cross section, trap generation. |
| D. J. DiMaria, electron trapping and trap generation in SiO₂ (several papers, 1970s–1990s) | Verify (pick 1–2) | Field-dependent trapping. |
| "Analysis of the trapping characteristics of silicon dioxide after Fowler–Nordheim degradation," Solid-State Electron. (1991): https://www.sciencedirect.com/science/article/abs/pii/003811019190032T | Found | Trapped charge and centroid from the FN and flat-band shifts. |
| "Influence of the oxide charge build-up during Fowler–Nordheim stress on the current–voltage characteristics of MOS capacitors," J. Non-Cryst. Solids (1995): https://www.sciencedirect.com/science/article/abs/pii/0022309395001336 | Found | Trapped charge changes the measured I–V. This is the SiO₂ form of our argument. |
| "Charges trapped throughout the oxide and their impact on the Fowler–Nordheim current in MOS devices": https://www.academia.edu/93952390 | Found (journal: verify) | Effect of a distributed trapped charge on the FN current. |
| "Charge trapping in high-k gate dielectrics: a recent understanding," ECS (2006): https://iopscience.iop.org/article/10.1149/1.2193904 | Found | Transient trapping and measurement timing in high-k stacks. |
| "Charge trapping analysis of metal/Al₂O₃/SiO₂/Si gate stack for emerging embedded memories": https://faculty.iitmandi.ac.in/~satinder/files/Journals/43.pdf | Found | Constant-current stress on Al₂O₃ to give trap density and centroid. |

## E. C–V interface-trap methods (Figure C)

| Reference | Status | Use |
|---|---|---|
| R. Castagné, A. Vapaille, combined high-low frequency (CHL) method (1971) | Verify | D_it from quasi-static and high-frequency C–V. |
| E. H. Nicollian, J. R. Brews, *MOS Physics and Technology* (Wiley, 1982) | Verify (standard) | Methods and the definition of the trap terms. |
| A GaN-specific D_it method paper (deep levels, slow traps, photo-assisted C–V), for example from the Hashizume or Mishra groups | Verify (choose) | Why standard D_it methods have limits on wide-bandgap semiconductors. |
