# Errata from Claude's review of PHY-145: OS26 n = 0 squeeze (PHY-146, 2026-12-08)

> **Correction (PHY-148):** Claude retracts r* ≈ 84–117 fm as an overstatement (nucleons counted incoherently). With a smeared m̂ the nucleus is coherent for ℓ ≳ 2 fm; decoherence-only edge ~0.2 pm. See [errata-claude-review-phy147-2026-12-08.md](errata-claude-review-phy147-2026-12-08.md).


- **Review:** Claude's referee review of [PHY-145 results](os26-n0-squeeze-results-2026-12-08.md) (results 2eb769d, prereg 80b53da), as relayed by Dan on 2026-12-08. Previous errata: [PHY-144](errata-claude-review-phy143-2026-12-08.md).
- **Scope:** this note records the review. The PHY-145 results note is not rewritten; it gets a one-line "SEE ERRATA" pointer at the top. No new physics was run. **The τ_c working paper was not edited.**
- **Status:** PRELIMINARY.

## Verdict (review): **SOUND WITH CORRECTIONS**
Claude independently reproduced the exclusion:
- Panda, κ = 1/8: Claude −6.08 dex, PHY-145 −5.90 dex.
- Pedalino: Claude −6.04 dex.

Report both. **Precise label:** OS26 n = 0 (ultra-local), universal Φ-independent kernels, unsmeared Newton drift, m̂ resolved at ≲ 80 fm — **EXCLUDED** (≈ −6 dex).

## 1. Errors, ranked

**Significant**
1. **CORRECTION (retracted sentence).** The PHY-145 results note said Claude's "12.6 orders open" (PHY-144) was "consistent with a bulk-density treatment". **This is WRONG; retract it.**
   - Claude's PHY-144 script used the nucleon form factor, i2/(2π²r_N³) with i2 = 4.712, equal to m_N²/V_N per nucleon (3/4π = 0.2387 both sides).
   - A bulk-density treatment would have been about **+8 dex MORE open** (+8.2 with LPF inputs), not closed.
   - The gap is from the inputs:
     - Claude used OSSW's 2022 σ_a = 1e-7 m s⁻² at T = 100 s and λ ≤ 10 s⁻¹ for 1e-24 kg.
     - PHY-145 used LPF 1.74 fm s⁻²/√Hz (about −18 dex in σ_F²) and Panda λ ≤ 0.058 s⁻¹ (about −1.6 dex after mass scaling).
     - Claude's m_N = 1e-26 kg adds +0.8 dex.
     - The net is about −6.4, which is consistent with PHY-145.
   - No verdict impact.
2. **OS26 ↔ OSSW mapping stays ASSUMED** (the factor-2 κ bracket and the G-placement). Reopening the exclusion would need a 1e6 mapping error, which is implausible. OS26's scalar channel D·C ≥ 25/18 only makes κ larger, so the exclusion is stronger.
3. **A1 is conservative, not post-hoc.** Nucleon resolution is the coarsest defensible choice for a δ kernel, and sub-nucleon (quark/gluon) structure only raises ∫m². An exponential profile at the same rms radius gives ∫ρ² ≈ 1.5× the homogeneous sphere, so the shape is not critical.

**Minor**
- The sphere-for-cube substitution and the correlation c are each ≲ 0.3 dex.
- Using the differential ASD for a single test mass is conservative by up to 2×.
- Taking 0.5 as Panda's zero-time baseline contrast makes λ_max slightly generous, which is conservative.

## 2. Combining the bounds through D0·D2 ≥ κ
Legitimate under A2. D0 ≤ D0_max(Panda) and D2 ≤ D2_max(LPF) force the product below κ, which is a direct contradiction. It requires one universal, Φ-independent pair (D0, D2) coupling to the same m̂ for atoms and test masses. Tensor-channel decoherence would only add to λ. **Not covered:** Φ-dependent or species-dependent kernels.

## 3. Recompute (Claude, independent)
- **D2_max = 3.2e-13** (3 force axes, single TM). Divided by 3 axes and 2 TMs it gives **4.8e-13**, matching PHY-145.
- I_self = 24πM²/(5R) equals Claude's 8M²i0/R with i0 = 3π/5, which is identical.
- 346 s⁻¹ per nucleon and 4.6e4 s⁻¹ for Cs both reproduce.

## 4. Literature check (reviewer)
- **Confirmed by Claude:** LPF 1.74 ± 0.05 fm s⁻²/√Hz above 2 mHz (PRL 120, 061101) and (6 ± 1)×10 fm s⁻²/√Hz at 20 µHz.
- **Precedent:** LPF data have been used to bound a CSL collapse rate to ≲ 3e-8 s⁻¹. This supports the method but not the specific numbers.
- **UNVERIFIED-by-reviewer:** the TM mass of 1.928 kg and 46 mm size; Panda's contrast 2.86 ± 1.00 % at 70 s and Δz = 1.9 µm; Pedalino's V = 0.10 ± 0.01 and 172 kDa; CODATA; the OSSW Eq 42/E16/38 forms and the OS26 quotes.
- **Conversions checked:** Panda λ_max = 0.058 s⁻¹ is arithmetically right, and the 2σ-low contrast is the correct direction. Pedalino's λt ≤ 1 is conservative. D2_max is independent of M (I ∝ M²); only R matters.

## 5. What survives of CQ gravity
- **Smeared-coupling models,** where m̂ and the Newton drift are smeared together at ℓ ≳ 100 fm. This is the Gaussian family of the earlier chain, whose window needs re-derivation.
- **Non-covariant OSSW-type kernels (n = 1, Diósi–Penrose),** not yet re-squeezed with LPF.
- **Φ-dependent kernels.**
- The covariant, unsmeared version of OS26 is dead.
- r* ≈ 84–117 fm is an **LVK-independent route to a lower bound on ℓ.**

## 6. Next check (NOT run)
Run the PHY-145 squeeze on the **smeared Gaussian kernel with smeared drift, as a function of ℓ**, with the same LPF/Panda inputs. This tests the candidate theory without the LVK ceiling and gives the window a first LVK-independent lower edge. Second: n = 1 (Diósi–Penrose) with the same inputs.
