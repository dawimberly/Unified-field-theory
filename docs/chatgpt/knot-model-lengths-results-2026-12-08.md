> **SEE ERRATA (review 4):** [errata-claude-review-4-2026-12-08.md](errata-claude-review-4-2026-12-08.md) (Claude review 4, PHY-142, 2026-12-08). Do not use c·τ_c = 0.04–0.27 nm as a derived length (τ_c 0.35–0.9 as is UNSOUND as a window), and do not use L₀ = 0.28 nm or the g = 1 lengths as derived (ASSUMED conditional inputs).

# PHY-139 results: does the knot model produce a gravity-smearing length in (10.6 nm, 43 µm]? (2026-12-08, PRELIMINARY)

Prereg: [knot-model-lengths-prereg-2026-12-08.md](knot-model-lengths-prereg-2026-12-08.md) (commit e753d36, pushed before any number was computed). Script: [physics/phy139_model_lengths.py](physics/phy139_model_lengths.py). Raw: `/workspace/uft-work/runs/phy139/` (inputs.txt, results.json, run.log). Under [METHODS.md](METHODS.md). The τ_c working paper was not touched.

**Verdict: FAIL.** None of the 14 pre-registered candidates (19 eligible values) lands in (10.6 nm, 43 µm], and nothing eligible comes within ×2 of 21 µm. The closest eligible value is 9.7 nm, ×1.09 below the lower edge, and that edge is a tradeoff boundary rather than a prediction. The ×2 band around 21 µm is missed by at least ×2000.

## Candidate table (DERIVED from the cited inputs; "x to window" is the factor to the nearest edge)
| ID | Length and reason (from the prereg) | Value | Eligible | In window | ×  to window | ×  from 21 µm |
|---|---|---|---|---|---|---|
| A1 | c·τ_c, causal distance during one release; τ_c = 0.35 / 0.9 / 0.14572 as | 0.105 nm / 0.270 nm / 0.0437 nm | yes | out (below) | 101 / 39 / 243 | 2.0e5 / 7.8e4 / 4.8e5 |
| A2 | √(ħτ_c/m_e), electron spreading length over one release | 6.4 pm / 10.2 pm / 4.1 pm | yes | out | 1.7e3 / 1.0e3 / 2.6e3 | 3.3e6 / 2.1e6 / 5.1e6 |
| B1 | knot rms size, PHY-106 (ħ̃ = 0.15–3) | 1.14–7.13 pm | yes (range does not straddle) | out | 9.3e3 – 1.5e3 | 1.8e7 – 3.0e6 |
| B2 | PHY-91 Mode A L₀ (grid A / C); rms 2.185 L₀ | 0.280 / 0.284 nm; 0.612 / 0.621 nm | yes | out | 38 / 37; 17 / 17 | 7.5e4 / 7.4e4; 3.4e4 / 3.4e4 |
| C1 | ħc/E_lock, E_lock = 0.1286 m_e c² = 65.7 keV (the knot's own barrier) | 3.0 pm | yes | out | 3.5e3 | 7.0e6 |
| C2 | ħc/IE, He 24.59 eV / H₂ 15.43 eV | 8.03 nm / 12.8 nm | **no (per target)** | He out (×1.32 below); H₂ in | – | 2.6e3 / 1.6e3 |
| C3 | PHY-90 L₀ at g = 1 (He / H₂); rms 2.185 L₀ | 0.55 / 0.88 µm; 1.21 / 1.93 µm | **no (free g)** | in | – | 38 / 24; 17 / 10.9 |
| C4 | FeGe mapping: L = κA/D; knot ≈ 11 nm | 2.78 nm; 11 nm | **no (one material)** | 2.78 nm out; 11 nm in | – | 7.6e3; 1.9e3 |
| D1 | λ = 2πL₀/ω, magnon gap ω = 0.433 (longest freely radiated wavelength) | 4.06 nm | yes | out (×2.6 below) | 2.6 | 5.2e3 |
| D2 | same, 2×rotor ω = 0.708 | 2.49 nm | yes | out (×4.3 below) | 4.3 | 8.5e3 |
| D3 | same, tilt ω = 0.181 (longest internal period, bound) | 9.72 nm | yes | out (×1.09 below) | 1.09 | 2.2e3 |
| E1 | √(R_ModeA · ℓ_P) | 1.0e-22 m | yes | out | 1.1e14 | 2.1e17 |
| E2 | √(c·0.9 as · ℓ_P) | 6.6e-23 m | yes | out | 1.6e14 | 3.2e17 |
| E3 | ƛ_C · m_P/m_e (the hierarchy length; α_G = (m_e/m_P)²) | 9.2e9 m | yes | out (above) | 2.2e14 | 4.4e14 above |

Looking at the table as a whole:
- **Eligible: 0 of 19 values in the window.** Under the prereg's baseline (log-uniform over 10⁻²⁰–10⁻³ m, p = 0.21 per candidate) about 3 of 14 would be expected by chance, so this is not "suspiciously absent"; the model's lengths simply cluster at pm–nm.
- **Ineligible but in the window (not a pass):** C3 (PHY-90, g = 1: 0.55–1.93 µm), C2 H₂ (12.8 nm) and C4 FeGe (11 nm). The PHY-90 g = 1 values are 11–38× below 21 µm, so they would not reach the ×2 band either, even if they were allowed. They also carry the incompatibility PHY-90 and PHY-91 already found: the knot is 2.7×10³ too light for m_e c² and the barrier anchors disagree by 2.7×10³.
- **The nearest eligible candidate (D3, 9.7 nm) is not a hit.** Its 9% shortfall is smaller than the lattice artefact in the tilt frequency (translation modes sit at 0.03–0.05 in ω against 0.181, so ±17–28%; PHY-110). A finer grid could move it in or out. It is a bound mode that does not radiate, so the reason I wrote for it is weak. And even if it were in, it would sit at the 10.6 nm edge, ×2.2e3 from 21 µm. It does not change the verdict.

## What the model would need (DERIVED context)
- c·τ_c reaches 10.6 nm only if τ_c = 35 as, which is ×39 above the top of the model's own 0.35–0.9 as window (and above the repo's attoclock ceiling, UNVERIFIED this session). It reaches 21 µm only at τ_c = 70 fs, ×7.8e4 above 0.9 as.
- Mode A's L₀ would have to be ×7.5e4 larger to give 21 µm.
- E3 shows that the only gravity-related combination of m_e and m_P that is natural in the model overshoots by ×4.4e14.

## Honest reading
- The model has no length scale of its own (PHY-90, 91, 106). Every SI length here is the model's dimensionless size multiplied by an inserted constant: m_e, α or the measured τ_c window. The knot-related lengths all come out at pm–nm because those constants are atomic or electron-scale. There is no route in the model to the tens-of-µm scale without a new input.
- The single closest-to-window items are exactly those that need a hand-set choice or a specific target (g = 1, a He or H₂ ionization energy, FeGe). None of them is a prediction, and none lands within ×2 of 21 µm.
- **Consequence for the classical-gravity line:** the 21 µm value remains a holographic (reduced-Planck CKN) number with no link to the knot model. The knot model and the CQ-gravity candidate are independent; this run gives no support for connecting them.
- **What a passing length would have predicted:** nothing here to report, since nothing passed. For reference, a length at 21 µm predicts what PHY-137 found: gravity weaker than Newton by about 2.5% at 20 µm plate separation, 1.2% at 30 µm and 0.6% at 40 µm, and a decoherence rate of at least 7.6×10³ s⁻¹ for a 10⁻¹⁴ kg mass held in a 1 µm superposition for 1 s. A length in the sub-µm range, like the ineligible C3 values, would be far below Eöt-Wash reach (52 µm and up); its decoherence prediction would need a new run, not claimed here.

## Labels
- **CITED (fetched this session; `runs/phy139/inputs.txt`):** NIST CODATA 2022 for c, ħ, m_e, m_e c², ℓ_P, m_P, ƛ_C, G and α; NIST WebBook for the He and H₂ ionization energies (24.58741 eV and 15.42593 eV); Sainadh et al. arXiv:1707.05445 for 7.13 as per degree.
- **REPO (read this session from the committed notes cited in the prereg, not re-derived):** the τ_c window 0.35–0.9 as, 0.14572 as, the barrier/knot ratio 0.1286, the knot sizes, the Mode A L₀, the mode frequencies, the FeGe numbers and the window edges 10.6 nm / 43 µm / 21.04 µm.
- **DERIVED:** every length in the table and the factors.
- **ASSUMED:** the physical reasons for each candidate, the Mode A identification (its dipole check fails) and t₀ = L₀/c.
- **UNVERIFIED:** the repo's 10.3 as attoclock ceiling (not re-fetched) and the grid sensitivity of D1–D3. PRELIMINARY.
