> **SEE ERRATA (review 4):** [errata-claude-review-4-2026-12-08.md](errata-claude-review-4-2026-12-08.md) (Claude review 4, PHY-142, 2026-12-08). **g = 1 and L₀: UNSOUND as derived quantities;** OK only as ASSUMED conditional inputs. g = 1 was set by hand; PHY-91's g = 1.363 differs from it by 36 %, and the two anchors disagree by 2.7×10³.

# Does anchoring the release barrier to an ionization energy fix the SI scale? (PHY-90, 2026-12-06)

Script [`physics/barrier_anchor.py`](physics/barrier_anchor.py), results [`physics/barrier_anchor_results.txt`](physics/barrier_anchor_results.txt),
fetched inputs [`physics/barrier_anchor_inputs_2026-12-06.txt`](physics/barrier_anchor_inputs_2026-12-06.txt).

**Verdict: FAIL.** One energy anchor fixes the model *energy* unit only. A length (hence time) unit needs a second dimensionless coupling
g = B/(ħc) that nothing in the model or the anchor fixes. The only parameter-free-looking choice (g = 1) gives a knot 0.55 µm in L₀, t₀ = 1.85 fs,
a model time unit 9× *longer than the 200 as pulse*, far outside the fitted regime, and a knot rest energy 2.7×10³ below m_e c². No unique unfitted ΔD results.

## Inputs (fetched this session, 2026-12-06)
- **CITED** NIST Chemistry WebBook (evaluated): He IE = 24.58741 eV; H₂ IE = 15.42593 ± 0.00005 eV. (The NIST ASD ionization-energy form rejected my
  query parameters, so the WebBook was used; H₂ and He are the two targets of the paper's delay data, Grundmann H₂ and Ossiander He.)
- **CITED** CODATA 2022 (NIST allascii): c, ħ (exact), m_e c² = 0.510 998 950 69 MeV, a₀.
- **Committed model values (DERIVED earlier in the repo):** knot energy 1.2025 and pinned-180° barrier 0.15469 (grid B) → **barrier/knot = 0.1286**
  (grid C 0.1338, not converged); rms size 2.185 L₀; fold-like delay law D = B r^(−β) with β = 0.258 (0.171–0.327 over the threshold bracket),
  B = 7.10 (**FITTED** to the model's own delays, not to attoseconds). Energies are in Sutcliffe units, NORM = 1/(32√2 π²) (**CITED**).

## Derivation
1. (**DERIVED**) With the committed functional E = ∫[A(∂n)² + (B/2)|∂n×∂n|² + …] and code A = B = 1: L₀ = √(B/A), E₀ = √(AB), so **E₀ L₀ = B**.
2. (**ASSUMED**, option 1) barrier = measured IE. Barrier in E₀ units = 0.15469/NORM = 69.09, so E₀ = IE/69.09:
   **He: E₀ = 0.3559 eV; H₂: 0.2233 eV**. The implied knot energy is IE/0.1286: **He 191.1 eV; H₂ 119.9 eV** (DERIVED).
3. Consistency check: m_e c²/E_knot = **2.7×10³ (He), 4.3×10³ (H₂)** (grid C: 2.8×10³, 4.4×10³). The two natural energy anchors (atomic IE, electron rest
   energy) cannot both hold: the barrier/knot ratio is fixed at 0.129, so a keV-scale barrier is needed for an MeV-scale knot (PHY-89: 66 keV).
4. **The extra input.** Energy gives E₀ only. A length needs B in physical units. In natural units B is a dimensionless coupling (like 1/e² in Skyrme
   models), so **B = g ħc with g free**. L₀ = g ħc/E₀, t₀ = L₀/c (t₀ = L₀/c is **ASSUMED**, as in PHY-89).
   - He: **t₀ = g × 1850 as**, L₀ = g × 554 nm. H₂: t₀ = g × 2948 as, L₀ = g × 884 nm.
   - g = 1 (**ASSUMED**: "knot is one ħ-scale quantum of action", the choice that needs no number): L₀ = 554 nm = 1.05×10⁴ a₀, rms knot size 1.21 µm.
   - ħ itself does not emerge; g is the free parameter that replaces "which length". It is a coupling, not a derived constant.

## Predicted delay (DERIVED given the ASSUMED g; D = t₀·B·(3t₀/τ)^(−β), D ∝ g^(1−β))
| g | t₀ (as) (He) | T_model(200 as) | D(200) (as) | D(600) (as) | ΔD (as) | regime |
|---|---|---|---|---|---|---|
| 1 | 1850 | 0.11 | 5570 | 7395 | 1826 | fit needs T ≥ 80; **delay ≫ pulse, meaningless** |
| 10⁻² | 18.5 | 10.8 | 183 | 243 | 60 | outside fit |
| 10⁻³ | 1.85 | 108 | 33.1 | 44.0 | 10.9 | inside fit 80–800 |
| 10⁻⁴ | 0.185 | 1.1×10³ | 6.0 | 8.0 | 2.0 | extrapolated |
| 10⁻⁶ | 0.00185 | 1.1×10⁵ | 0.20 | 0.26 | 0.065 | far extrapolated |

Over the threshold bracket (β 0.17–0.33) ΔD changes by a further factor of 2–3. H₂ is the same table with t₀ × 1.59 and ΔD × 1.41, so even at fixed g the two targets give
different delays; a universal release time does not follow from a per-target barrier. The slow-passage law applies only for T_model ≥ 80, i.e. t₀ ≤ 2.5 as, i.e.
**g ≤ 1.4×10⁻³ (He)**; the model supplies no argument for such a small coupling.

## Comparison with 0.35–0.9 as (after the derivation)
- g = 1: D(200 as) = 5.6 fs formal, not meaningful and about 4 orders above the window; the model's time unit exceeds the pulse.
- Only a fit of g reaches the window: D(200 as) = 0.35–0.9 as needs g = 2.2–7.8×10⁻⁶ (He), t₀ = 0.004–0.014 as, **post-hoc, a FIT, not a prediction**.
  For reference L₀ = a₀ corresponds to g = 9.5×10⁻⁵ (He), which gives D(200) ≈ 5.8 as (the PHY-89 Bohr row).
- The paper's kill criterion |ΔD| < 0.1 as is met only for g ≲ 2×10⁻⁶ (He), again a choice of g.

## Pass/fail
No self-consistent scale: (a) a second free dimensionless input g is required; (b) the g-free-looking choice g = 1 gives a model time unit longer than the experiment
and a knot 10⁴ a₀ wide and 2.7×10³ too light; (c) ΔD spans 0.06 → 1800 as over the g range, with no principle selecting g. An honest "one anchor does not fix a scale" is the result.
What would convert this to a prediction: a derivation of the Skyrme coefficient B/ħc (or a physical L₀ such as a measured DMI/stiffness of the vacuum medium), plus a converged barrier.

**Labels:** CITED: NIST IEs, CODATA, Sutcliffe NORM. DERIVED: E₀, knot energy, mismatch factors, D(g) tables given choices. ASSUMED: barrier = IE, B = għc, t₀ = L₀/c,
unit damping, P2/P3 pulse map, drive depth 1.5 Ω_c, extrapolation of the power law. FITTED: B_fit, β to the model's own delays; post-hoc g window. UNVERIFIED: any physical value of g;
extrapolated rows (T > 800). The barrier is the phase-pinned 180° static barrier on grid B (not grid-converged), not the dynamical release threshold. No outreach.
