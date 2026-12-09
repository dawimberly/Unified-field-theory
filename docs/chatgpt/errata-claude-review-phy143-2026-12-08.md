# Errata from Claude's review of PHY-143: power-law D0 vs unsmeared Newton drift (PHY-144, 2026-12-08)

- **Review:** Claude's referee review of [PHY-143 results](powerlaw-d0-results-2026-12-08.md) (results commit 3294364, prereg a6ad5b2), as relayed by Dan on 2026-12-08. Previous errata: [review 4 (PHY-142)](errata-claude-review-4-2026-12-08.md).
- **Scope:** this note records the review. The PHY-143 results note is not rewritten; it gets a one-line "SEE ERRATA" pointer at the top. No new physics was run for this errata. **The τ_c working paper was not edited.**
- **Status:** PRELIMINARY.

## Verdict (review): **SOUND WITH CORRECTIONS**

Restated finding: **"the 35–50 µm Eöt-Wash edge is conditional on a faster-than-power-law D0"** (correct).
- The PHY-143 PASS covers **OSSW's non-covariant (non-relativistic) model**, not OS26. n ≠ 0 kernels violate OS26 condition 2(a) (ultra-local noise).
- "25 orders" is downgraded to a **necessary-condition floor** (incoherent √N terms only).

## 1. Errors, ranked

**Fatal:** none.

**Significant (changes the verdict's scope)**
1. **n = 0 (the only OS26-covariant member) PASS is not established.**
   - Claude computed the saturated product λσ_F² for n = 0 with a coherent 1 kg test mass (R = 3 cm). Result: **2.7e-26 vs 1e-13 allowed**, about **12.6 orders open** at OSSW's 2022 inputs.
   - With an illustrative σ_a = 1e-14 m s⁻² (Claude's own number, unsourced: **UNVERIFIED**) it flips to **−1.4 orders, i.e. excluded**.
   - This is consistent with OSSW's statement that the δ kernel is ruled out (Cavendish).
   - Finite integrals ≠ allowed amplitude.
2. **The PASS rests on n = 1 (Diósi–Penrose), which OSSW already analysed.** Given the prereg disclosure (OSSW App D/F read before the rule was written), the primary rule ("at least one n") could not fail. The informative outputs are the **Branch P FAIL**, the **Cauchy–Schwarz floor**, and the **Gaussian-specific edge**.
3. **Branch M's amplitude is set by r_N, not ℓ.** It is UV-dominated at k ~ 1/r_N and depends on the homogeneous-sphere assumption (ASSUMED). "Open by 29 orders" is conditional on that.
4. **OS26 vs OSSW normalisation is unreconciled.**
   - OSSW with D1 = ½δ gives D2 ≥ 1/(8D0), which is correct.
   - OS26's D0 ≥ 64π²G²/D2 vs (8πG)²/2 = 32π²G² is a factor of 2, and G sits in D1 in one framework but in the Hamiltonian in the other.
   - The PHY-143 parenthetical calling OS26's ultra-local kernel the "n = 0 member" is **UNVERIFIED**.
   - No power counting or order of magnitude changes.

**Minor**
- The recomputed Diósi–Penrose upper bound is 2.2e-11 vs the quoted 1e-9 (1.6 orders, inside the prereg's 2-order rule).
- "Open by 29 orders" subtracts quantities with different units (kg·s·m⁻¹ vs kg²·s·m⁻¹). It works only because M_B = 1 kg is hidden. Likewise, the any-kernel floor gives λσ_F² (kg²m²s⁻⁵) vs λ(M_Bσ_a)² only if the product is written consistently.
- Claude reproduced I = 2.25, the floor 4.6e-39, 25.3 orders, 2.2e-11, 1e-40 and 29.4 orders; confirmed the Cauchy–Schwarz derivation and the 4π/k Fourier factor, with units kg²m²s⁻⁵ on both sides.

## 2. Positivity step
Correct for translation-invariant, Φ-independent kernels with a local D1 = ½δ (relies on A2 and OSSW Eq 38, which Claude did not verify itself). The saturating "1/8" matches OSSW Eq 23. See error 4 for the OS26 mismatch.

## 3. The 1 fm cutoff (A1)
- It does **not** smuggle in µm-scale smearing. Smearing nucleon-scale Newtonian forces at 1 fm is untestable and is not the ≥ 1 µm drift smearing the prereg forbids.
- It is **weak**: the result becomes UV-dominated at k ~ 1/r_N.
- **Branch P is cleaner**: with point constituents no kernel works, and the drift must fall faster than 1/k², so the Eöt-Wash edge is general.
- **Reporting rule:** keep Branch M primary, but label every headline **"conditional on A1"** and report Branch P next to it.

## 4. Literature check (reviewer)
- **Confirmed by Claude:** only that the prereg and results docs quote OSSW and OS26 as stated, plus the script's arithmetic.
- **Recalled, not checked (UNVERIFIED-by-reviewer):** OSSW Eq 23, 30, 38, 42, E16, App D and F15–F18; OS26 Eq 5 and condition 2(a); the "ruled out by precision Cavendish experiments" statement; the 2022 experimental inputs.

## 5. Falsifiability
Generic CQ gravity is not killable at lab scale. The squeeze λσ_F² ≥ floor(kernel, regulator) kills kernel-specific models only. For n = 0 with modern noise levels it may already do so. The earlier ℓ-window and the "kill test" are Gaussian-conditional.

## 6. Next check (NOT run)
Redo the **n = 0 (OS26) squeeze with coherent terms and current data** (LISA Pathfinder or torsion acceleration noise; Pedalino-class λ bounds), to decide whether OS26's own theory is open or closed.
