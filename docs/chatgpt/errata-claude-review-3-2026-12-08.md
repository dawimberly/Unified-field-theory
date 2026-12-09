# Errata from Claude's independent review 3 of brief 3: classical-gravity chain PHY-130 to PHY-137 (2026-12-08)

- **Review:** Claude's referee review of `claude-brief-3-2026-12-08.md` (brief commit 577458a), as relayed by Dan on 2026-12-08.
- **Scope:** this note records the review and our own check of its headline claim. The original results notes are not rewritten; each affected one gets a one-line "SEE ERRATA" pointer at the top. Only the brief itself is corrected, in two minor places.
- **Status:** PRELIMINARY.

## 0. Our own check of the fatal claim: we agree with Claude

CKN (hep-th/9803132) Eq 2: L³Λ⁴ ≲ L M_P², so Λ ≲ √(M_P/L). The smearing length is ℓ = 1/Λ ≳ √(L/M_P), with M_P = √(ħc/G) in inverse-length natural units (ℓ_P = 1/M_P = √(ħG/c³)).

The reduced mass is smaller: M_red = M_P/√(8π). So √(L/M_red) = √(L/M_P)·(8π)^{1/4}. **Using the reduced mass therefore makes ℓ larger by (8π)^{1/4} = 2.239, not smaller.**

Numerical check, using constants from the NIST pages and the Planck 2018 abstract fetched in PHY-136 (L = c/H0 = 1.3725e26 m; de Sitter L_dS = c/(H0√Ω_Λ), Ω_Λ = 0.685):

| Case | Primary √(L·ℓ_P) | Reduced (correct direction) ×(8π)^{1/4} | PHY-136 variant (wrong direction) ×(8π)^{−1/4} |
|---|---|---|---|
| Horizon L = c/H0 | 47.10 µm | **105.5 µm** | 21.04 µm |
| de Sitter L_dS | 51.77 µm | **115.9 µm** | 23.12 µm |

- Reproducing 21.04/23.12 µm from √(L·ℓ_P) would need M² → 8πM², i.e. G → G/8π. No convention supports that.
- Both corrected values are above every ℓ_max from PHY-137 (Gaussian 43–50 µm, Lorentzian 38 µm, top-hat 45–69 µm). So they are excluded by Eöt-Wash in all kernels and by both methods.
- **Verdict: Claude is right.** We committed.

## 1. FATAL: PHY-136 is UNSOUND (review)

- The reduced-Planck conversion was applied in the wrong direction (see §0).
- Corrected values: 47.1 → 105 µm; de Sitter variant 51.8 → 116 µm. Both are excluded by Eöt-Wash.
- The 21.04 and 23.12 µm values are invalid.
- **Pre-existing rule.** The PHY-136 prereg already said "A candidate counts as passing only if its primary form is inside the window." The variants were sensitivities, and the PHY-136 results note still reported "PASS by the letter of the rule".
  - With the inversion corrected, the primaries are CKN 47 µm and dark-energy cutoff 88 µm. Both are excluded by Eöt-Wash in PHY-137.
  - So no zero-parameter principle lands in the window, and **PHY-136 FAILS its own rule**.
- **The stated candidate theory (ℓ ≈ 21 µm) is dead as a natural prediction.**

## 2. Significant (review)

1. **"Drift must be smeared" → relabelled ASSUMED (Gaussian family).**
   - Positivity, D2 ≥ D1²/(2D0), forces drift smearing only when D0 and D2 share a Gaussian cutoff.
   - A power-law-tailed D0 might allow an unsmeared Newtonian drift. If so, Eöt-Wash no longer constrains CQ, and the ≈ 43 µm upper edge disappears.
2. **LVK-conditional results.**
   - These are the sub-ℓ\* closure, the PHY-133 kill test and the PHY-136 predictions.
   - All are conditional on the OS26 LVK scalar ceiling, 1.3e-66, which holds only in OS26's covariant model.
   - With the mesoscopic-only ceiling (1e-55), the micron-diamond floor drops by about 11 orders (PHY-134: 1.3e12 → 17 s⁻¹), and the kill test no longer kills.
3. **OP25 energy budget, ℓ ≳ 10² m** (OP25 Eq 3.53; heavily caveated by the authors). It can't be dismissed. **Open conflict:** taken at face value it excludes the whole window.
4. **47 µm Gaussian exclusion is soft.**
   - M1: α_eff = 2.7 vs limit 1.9, a factor of 1.4.
   - M2 makes no call.
   - Quote ℓ_max as roughly **35–50 µm**.
   - The deficit corresponds to α < 0, so the −α limit matters. It is unseen (supplemental material, 403).
5. **4πG vs 8πG factor.** Oppenheim's slides write the back-reaction coupling as D1 ∝ 8πG_N. A (4πG)² vs (8πG)² slip is 0.6 dex.
   - Near ℓ\* the margin scales as ℓ⁻³, so ℓ\* would shift by a factor of about 1.6, to roughly 7–17 nm.
   - Not verdict-changing.

## 3. Minor (review), fixed in the brief only

- **Brief §7.** It quoted the Eöt-Wash result as "λ < 38.6 µm". This is the paper's own wording (Lee et al.: "…must have λ < 38.6 µm"), meaning the allowed Yukawa ranges are below 38.6 µm. To avoid the ambiguity, it now reads "excluded for λ ≥ 38.6 µm".
- **Brief §5.** Removed the stray line "**Verdict: UNDETERMINED BY THEORY was not needed.** …".
- Also noted:
  - Claude checked our 0.2 % slab deficit at 52 µm by hand and got 0.18 %.
  - The table asymptotics are consistent.

## 4. Per-run verdicts (review)

| Run | Verdict |
|---|---|
| PHY-130 v1 | UNSOUND (anchored to a mis-normalised 1e-71) |
| PHY-130 v2 | UNSOUND as a verdict (flips with the volume convention: +1.62, −0.96, −2.32 dex); the normalisation work is useful |
| PHY-130 v3 | SOUND WITH CORRECTIONS (ℓ\* conditional on LVK and on 4π/8π, to a factor of about 1.6) |
| PHY-133 | SOUND WITH CORRECTIONS (kill test conditional on LVK) |
| PHY-134 | SOUND WITH CORRECTIONS (assumed readings; conditional on LVK) |
| PHY-135 | SOUND WITH CORRECTIONS (clarify the smearing convention: the coupling δ_ℓ and the kernel e^{−k²ℓ²} must not both be applied) |
| **PHY-136** | **UNSOUND** |
| PHY-137 | SOUND WITH CORRECTIONS (47 µm Gaussian exclusion soft; Lorentzian and top-hat properly excluded) |

## 5. Convention ruling (review)

**Post-hoc tuning, and the stated justification pointed the wrong way.**
- CKN fixes only a scaling, ℓ ~ √(L·ℓ_P), up to O(1) factors. It does not fix a Planck-mass convention.
- Honest scatter: about 20–110 µm.
- Every honest version of the holographic scale (47–116 µm) is excluded by Eöt-Wash, if the drift is smeared.

## 6. Current standing (review)

- **CQ is not dead.**
- **ℓ is a free parameter in about (10 nm, 35–45 µm).**
  - The bottom edge is conditional on the model: LVK ceiling, 4π/8π.
  - The top edge depends on the kernel, and on whether the drift must be smeared.
- **No natural, zero-parameter principle fixes ℓ in the window.**

## 7. Literature status (review)

- **Confirmed by Claude from sources it fetched:** CKN (parametric wording), OP25, Grudka 2402.17844, OSSW23 (qualitative), Oppenheim's slides (D1 ∝ 8πG_N).
- **Unconfirmed, author-attested:**
  - all OS26 (2605.05375) specifics: Eq 92–102, 25/18, 1.3e-66, 3.3e-67, 1e-55, ratio ≤ 4;
  - Pedalino inputs;
  - Lee 2020 numbers and supplement;
  - the levitated-particle data (Hofer, Delić, Magrini, Tebbenjohanns);
  - Gerlich flight time, LORW23, the Bose witness, and the explicit CKN Eq 1–2 text.

## 8. Suggested next step (Claude; NOT approved, NOT run)

In OS26's own normalisation, derive whether a power-law-tailed D0 permits an unsmeared Newtonian drift with finite D2. That decides whether the upper edge exists at all. If it does, fit the Eöt-Wash torque data directly.
