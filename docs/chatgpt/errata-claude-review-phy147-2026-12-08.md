# Errata from Claude's review of PHY-147: Gaussian-smeared CQ ℓ window (PHY-148, 2026-12-09)

- **Review:** Claude's referee review of [PHY-147 results](gaussian-ell-squeeze-results-2026-12-08.md) (results 113d4bf, prereg 7971850), as pasted by Dan on 2026-12-09. Previous errata: [PHY-146](errata-claude-review-phy145-2026-12-08.md).
- **Scope:** this note records the review. The original results notes are not rewritten; each affected one gets a one-line "SEE ERRATA" pointer at the top. No new physics was run. **The τ_c working paper was not edited.**
- **Status:** PRELIMINARY.

## Verdict (review): **SOUND WITH CORRECTIONS**
- The window is nonempty, and the squeeze is correct as a decoherence-only calculation.
- With the missing D0-heating channel, the lower edge moves from ~0.2 pm to ~20 pm (ESTIMATE). This does not change the PASS verdict.

## 1. Errors, ranked

**Significant (moves the lower edge, not the verdict)**
1. **D0-localisation heating of the LPF test mass is missing.** PHY-134 had this as the "LPF D0-heating floor".
   - For ℓ between the nuclear radius and the atomic spacing, the Au/Pt nuclei act as incoherent point lumps, so ∫|∇ρ_ℓ|² ∝ N·M_nuc²/ℓ⁵.
   - With D0 at its trade-off minimum, κ/D2_max ≈ 2.6e11, Claude's back-of-envelope run gives a heating lower edge of **ℓ ≈ 18–27 pm**. That is about 100× above the 0.2 pm decoherence edge.
   - It is robust: ℓ_min ∝ factor^(1/5), so an O(10) slip moves it by about 1.6×. Claude varied c0 over 0.5–2 and κ over 1/8–1/4.
   - **Label: ESTIMATE / UNVERIFIED**, pending a proper run with the real TM composition (Au/Pt) and structure.
   - Consequence: the Gaussian window becomes ≈ [~20 pm (heating estimate), 35–50 µm] instead of [≈ 0.1–0.3 pm, 35–50 µm].
2. **PHY-134 Variant M's "allowed down to 1e-15 m" is wrong.** It used a continuum sphere, which is invalid for ℓ ≪ the interatomic spacing. PHY-147 contradicts it (−5.6 dex at 1 fm). Claude notes it missed this in review 3.
3. **Covariance.** Smearing m̂ in the rest frame breaks OS26's covariance, so "ultra-local" holds only in terms of m_ℓ. The model is non-covariant, with an explicit frame dependence that is negligible at v ≪ c.

**Minor**
- "Most favourable D2" holds only within the one-parameter family. A two-scale model (drift scale ℓ_d ≳ ℓ_0/√2, kernel scale ℓ_0) would shift the edges by an O(1) factor in ℓ. Not derived.

## 2. Checks that passed (Claude, independent)
- **Panda edge, analytic:** ℓ³ = κ/[D2·λ/(2M²/(8π^{3/2}))] gives 2.14e-13 m (κ = 1/8) and 2.69e-13 m (κ = 1/4), matching PHY-147's 2.2e-13 and 2.8e-13.
- **LPF integral:** I = 24πM²/(5R) = 1964, D2_max = 4.83e-13.
- **Cross-chain:** the Pedalino margin at 1 nm is +9, both in PHY-147 and from PHY-130 (−2.09) plus the 11-dex gap between LVK (1.3e-66) and LPF (~1e-55). The OSSW ↔ OS26 unit conversion, 4.8e-13·(4πG)²/c³ ≈ 1e-56, lands near the LPF value. The two frameworks are consistent where they overlap.
- **Inputs:** nucleus 1.2·133^{1/3} = 6.1 fm; cluster 172 kDa of Na at 0.97 g/cm³ gives R = 4.1 nm. Pedalino's Δx = 133 nm is not binding below about 0.1 µm.

## 3. Coherence regimes
PHY-147 is right and Claude's PHY-145 comment was wrong. With a Gaussian-smeared m̂, overlapping smeared nucleon densities add their amplitudes, so the nucleus is coherent for ℓ ≳ 2 fm, giving A² = 1.8e4 above about 6 fm. **Claude retracts the r* ≈ 84–117 fm** from its PHY-145 review (recorded in PHY-146). That figure came from counting nucleons incoherently and overstated the edge. The decoherence-only edge is ~0.2 pm.

## 4. Saturated D2 and positivity structure
Saturated D2 = κ/D0 is legitimate and the most favourable choice, since any larger D2 only tightens LPF. With L = m_ℓ, D1 ∝ e^{−k²ℓ²/2} per vertex, D0 ∝ e^{−k²ℓ²} and D2 constant. The PHY-136/137 assignment (D1, D2 ∝ e^{−k²ℓ²}) gives the same force-noise integrand e^{−k²ℓ²}|m̃_B|²/k² and the same erf(r/2ℓ)/r potential.

## 5. Literature status (reviewer)
- **Confirmed by Claude (previous turn):** LPF 1.74 ± 0.05 fm s⁻²/√Hz above 2 mHz.
- **TM mass and size (1.928 kg, 46 mm):** PHY-147 confirmed them from arXiv 1606.03637, which Claude did not fetch; it matches Claude's recollection.
- **Not confirmed by Claude (UNVERIFIED-by-reviewer):** Panda's contrast and 70 s, Pedalino's V = 0.10 ± 0.01, and the OSSW/OS26 equations.

## 6. Falsifiability
- In principle yes, but **only on the upper side**, via the Eöt-Wash edge (35–50 µm, −α limit unseen).
- The squeeze margins grow as ℓ³, then ℓ⁵ (+11 dex at 1 nm, +27 dex at 35 µm), so better noise or decoherence data lift the lower edge only slightly.
- The lower edges (0.2 pm decoherence, ~20 pm heating, 10.6 nm LVK-conditional) concern matter structure, not testable gravity. For ℓ below about a micron, gravity is indistinguishable from Newton by any force test.
- The model makes a definite prediction only if ℓ lies in the last decade or so below 50 µm.

## 7. Next checks (NOT run)
- **First (cheaper):** a proper D0-heating run with the real LPF test-mass composition and structure, to turn the 18–27 pm estimate into a result.
- **Second (decisive for the chain):** derive from OS26 (p. 13, the Φ variance that "would need smearing") whether that smoothing smears the **coupling** m̂, as PHY-147 assumes, or only the **D0 kernel**. The second reading gives D2 ∝ e^{+k²ℓ²} and restores the original exclusion.
