> **SEE ERRATA:** [errata-claude-review-3-2026-12-08.md](errata-claude-review-3-2026-12-08.md) (Claude review 3, 2026-12-08). PHY-134: SOUND WITH CORRECTIONS (assumed readings; conditional on LVK).

> **SEE ERRATA (PHY-148):** [errata-claude-review-phy147-2026-12-08.md](errata-claude-review-phy147-2026-12-08.md) (Claude review of PHY-147, 2026-12-09). **Variant M's "allowed down to ℓ = 1e-15 m" is WRONG:** it used a continuum sphere, which is invalid for ℓ ≪ interatomic spacing. PHY-147 finds −5.6 dex at 1 fm.


**FAIL (PRELIMINARY): classical (CQ) gravity stays ALLOWED for every kernel smearing ℓ in (10.6 nm, 1 mm] under the primary variant G. The mesoscopic data alone never conflict at any ℓ. The N^{2/3} packing factor (CITED, not derived) is the missing factor that decides it; any factor N^p with p ≥ ≈0.30 would close the whole range.**

# PHY-134 results: does correctly scaled CQ gravity already conflict with mesoscopic measurements for ℓ > ℓ*? (2026-12-08, PRELIMINARY)

Prereg: `cq-gravity-mesoscopic-data-prereg-2026-12-08.md` (commit 7cb16ec, pushed before any comparison). Code: `physics/cq_mesoscopic.py`. Plot: `physics/cq_mesoscopic_2026-12-08.png`. Raw data and logs: `/workspace/uft-work/runs/phy134/`. Conventions: PHY-130 v3 (uniform sphere, Gaussian kernel e^{−k²ℓ²}, no N factor by default). Coarse pass, 20 log-spaced ℓ above ℓ* (ℓ* = 10.64 nm), capped at 1 mm.

## Rule (from the prereg)
RULED OUT at ℓ if no D2 fits under every floor and every ceiling; otherwise ALLOWED. PASS = whole range ℓ > ℓ* ruled out. FAIL = any ℓ > ℓ* allowed (then report the window). Variant G adds the LVK ceiling D2 ≤ 1.3e-66 (PHY-130 consistent, primary). Variant M uses mesoscopic data only.

## Gates (all passed)
- G1: ℓ* reproduces 10.64 nm. G2: the LPF ceiling reproduces OS26's 1.0e-55 (ratio 0.997). G3: the small-s decoherence functional matches the J₂ form (ratio 1 − 6e-8 and 1 − 3e-8). G4: ⟨1/r⟩ and J₂ match the asymptotics (R≫ℓ: 6/(5R), 3√π/(8π²R⁴ℓ); R≪ℓ: 1/(√πℓ), 1/(16π^{3/2}ℓ⁵)) to within 0.05 %.
- A first run had a rounding error in the quadratic roots (cancellation, visible as steps in the LPF floor). Fixed with the stable form lo = 2B/(Ė+√·); the verdict did not change. All numbers here come from the fixed run.

## Scaling (DERIVED)
- Decoherence rate for separation s: Γ = K_P[I(0)−I(s)]/(c³D). Floor on D ∝ M²/R³ for R≫ℓ and ∝ M²/(8π^{3/2}ℓ³) for R≪ℓ≪s; this is why the floor collapses as ℓ³ above R.
- Diffusion (D2): acceleration noise is independent of M, S_a = c³D2⟨1/r⟩/(24π), with ⟨1/r⟩ = 6/(5R) (R≫ℓ) or 1/(√πℓ) (R≪ℓ). Force noise ∝ M². Heating Ė₂ = A·D2.
- D0 localisation heating: Ė₀ = B/D2, B ∝ M J₂, J₂ ∝ 1/(R⁴ℓ) (R≫ℓ) or 1/ℓ⁵ (R≪ℓ). Because of the tradeoff D2·D0 ≥ 1, total heating AD + B/D ≥ 2√(AB), so each experiment gives a floor and a ceiling on D2 from its measured heating.
- At 8 nm the PHY-130 floor is reproduced (Pedalino floor at ℓ = 1 nm is 1.6e-64 vs LVK 1.3e-66, ruled out).

## Data used (all fetched this session; see prereg table for labels)
Pedalino 2026 coherence (floor); Delić 2020, Magrini 2021, Tebbenjohanns 2021 nanosphere heating; Hofer 2023 microsphere force noise (the "1 order above thermal" reading is ASSUMED); LISA Pathfinder acceleration noise (OS26 Eq 80–81); LVK ceiling (OS26 table). Delić's mass is borrowed from Magrini (ASSUMED). No torsion/Cavendish data was fetched (not used).

## Floors and ceilings on D2 (variant G)
| ℓ | binding floor | value | LVK ceiling | margin (decades) |
|---|---|---|---|---|
| 1 nm | Pedalino | 1.6e-64 | 1.3e-66 | −2.1, RULED OUT (below ℓ*) |
| 17.8 nm | Pedalino | 2.9e-67 | 1.3e-66 | 0.66 |
| 100 nm | Pedalino | 5.8e-70 | 1.3e-66 | 3.4 |
| 0.56 µm | LPF D0-heating | 1.0e-70 | 1.3e-66 | 4.1 |
| 10 µm | LPF D0-heating | 5.5e-72 | 1.3e-66 | 5.4 |
| 1 mm | LPF D0-heating | 5.5e-74 | 1.3e-66 | 7.4 |

- The binding floor is Pedalino coherence from ℓ* up to about 180 nm, then the LPF D0-heating floor (≈ 5.5e-77/ℓ[m]) to 1 mm. Other heating floors are lower (Hofer 2.2e-70 at 100 nm; nanospheres below 1e-73).
- Variant M (no LVK): the binding ceiling is the LPF force noise, 1.0e-55. Margin 11.5 decades at 17.8 nm, 15 at 0.56 µm, 18 at 0.56 mm. Allowed down to ℓ = 1e-15 m. So below ℓ*, the PHY-130 closure rests on the LVK ceiling, not on mesoscopic data.
- No single experiment's feasible interval is empty. Ratio of the minimum possible tradeoff heating 2√(AB) to the measured heating: nanospheres ≲ 1e-16, Hofer ≲ 4e-11, LPF 1.5e-6 at ℓ = 1 nm falling as ℓ^(−1/2).

## Verdict
**Variant G: FAIL.** 20 of 20 grid points above ℓ* are allowed. Allowed window: (10.6 nm, 1 mm] (first allowed grid point 17.8 nm). Tightest point: ℓ = 17.8 nm, where Pedalino's floor (2.9e-67) sits 0.66 decades below the LVK ceiling. **Which data point binds:** Pedalino coherence for ℓ* < ℓ ≲ 180 nm; LPF heating (D0 side) for ℓ ≳ 180 nm. Variant M: allowed everywhere.

## Sensitivities
- Unsmeared diffusion kernel, −1σ heating, and the B2 ceiling: window unchanged (all 20 allowed).
- **N^{2/3} packing factor (CITED from OP25/Grudka, not derived here; PHY-130 v2 found it cannot be derived from a smeared density): all ℓ > ℓ* are ruled out (PASS).** A factor N^p on the floors closes the whole range for p ≥ ≈0.30 (coarse step 0.01). N: Pedalino 7.5e3, nanospheres 3e7–8e7, Hofer 1.8e16, LPF 6e24.
- **This is the factor that would decide the verdict.** With no N factor the answer is FAIL; with N^{2/3} it is PASS. I did not pick one. Settling whether a smeared-density derivation gives an N power (and which) is the next question.

## PHY-133 micron number
Γ_min = K_P[I(0)−I(s)]/(c³D) for the Bose-type micron object, evaluated at D = 1.3e-66: 1.33e12 s⁻¹ (ℓ = 1 nm) and 1.11e12 s⁻¹ (100 nm). This reproduces PHY-133's ~1e12 s⁻¹, so the arithmetic was right, and right as a conditional on the LVK ceiling. It was too high as a statement about what measurements force: with only mesoscopic data (D ≤ 1.0e-55) the floor is 17 s⁻¹ (1 nm) and 14 s⁻¹ (100 nm), lower by about 7.7e10. Even so, 14 s⁻¹ is ~50 times a 0.29 s⁻¹ environmental rate, so a micron-scale superposition would still discriminate (matches the PHY-133 B2 ratio of 50).

## Caveats
Continuum uniform sphere is fine for ℓ > 10 nm ≫ atomic spacing. The LPF OS26 convention has a factor-2 slip (irrelevant at the margins seen). The extension of the PHY-130 functional to micron objects is untested. The grid is coarse (20 points, 0.25 dex steps). All results are PRELIMINARY and no independent review has been done.
