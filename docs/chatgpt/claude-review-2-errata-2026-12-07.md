# Claude review 2: summary and label errata (PHY-118 part 1, 2026-12-07)

Claude (another AI) reviewed brief 2, [claude-brief-2-2026-12-07.md](claude-brief-2-2026-12-07.md) (commit `839f3f2`). Dan pasted the review into chat; it is summarised here from that paste.

- Claude read the PDF only. It ran nothing and did not touch the repo.
- Every item below is a **downgrade or rewording**. No new claims are made.
- An "Erratum 2026-12-07 (Claude review 2)" line has been added at the top of each affected note, and INDEX has been updated.

## Overall verdict of the review
- **Reframe:** treat the project as **hopfion dynamics in chiral magnets, with no particle-physics claims**.
- **Novelty:** the FeGe breathing-line prediction is low/expected. Sub-gap breathing/shape modes of chiral-magnet solitons are generic, so "micromagnetics predicts micromagnetics".
- **Two flags Claude itself stressed as weaker than a first summary implied:**
  - the isovector spin-bath idea is a **conjecture** (no computation);
  - the evenly spaced 1.14 / 2.23 / 3.32 GHz lines are a **flag, not a finding**.

  A longer window and an amplitude-halving run would settle the second flag; PHY-118 part 2 does this.

## Label corrections

1. **PHY-112 (B)**, [vacuum-medium-ruleout](vacuum-medium-ruleout-2026-12-07.md):
   - "DERIVED" becomes **"derived for couplings to O(3)-invariant densities"**.
   - The base Lagrangian already has an O(1) preferred frame: the DMI term κ n·∇×n and the Zeeman term fix one. So the vacuum reading was excluded *before* the medium test.
   - **Open, untested conjecture:** an isovector bath (coupling G n·φ, like spin pumping) absorbing isospin angular momentum.
     - Its zero-isospin-chemical-potential state is a preferred state in **isospin space**, not spacetime, so the Lorentz-violation bounds of PHY-112 (C) do not apply to it.
     - "No preferred frame" would hold only for spacetime.
     - Suggested test: PHY-110/112 with an isovector φ in place of the scalar.
2. **Spin-½ rotor (PHY-99/100)**, [fermionic-quantization](fermionic-quantization-2026-12-06.md), [rotor-spectrum](rotor-spectrum-2026-12-06.md):
   - The **sector choice is ASSUMED**: the Π-odd Finkelstein–Rubinstein sector is imposed, and there is no Hopf term.
   - **J = ½ dominance is DERIVED given that choice.** Brief 2's "DERIVED within the model" is withdrawn.
   - **Open:** ħ̃ω_rot ≈ 0.5 × 0.354 ≈ 0.18 at ħ̃ = 0.5 exceeds the relaxed barrier 0.142–0.161, so the single-well/adiabatic language is shaky.
3. **PHY-114**, [fege-rotor-resonance](fege-rotor-resonance-2026-12-07.md):
   - "0.82 (model) vs 0.84 (FeGe) of the gap" is **generic and not like-for-like**.
     - The FeGe gaps quoted are γB with k_z excluded, not the DMI-reduced gap.
     - The model sits at h = M/κ² = 4, while the Q = 1 window in PHY-115 was h ≤ 0.2.
     - Sub-gap shape modes at 0.8–0.9 of the gap are generic (for example the φ⁴ kink shape mode at √3/2 of the gap).
   - **Rotor → breathing is an interpretation, not a derivation of equivalence.** In the model the inertia comes from the ṅ² term; in LLG the dynamics are gyrotropic.
4. **PHY-116**, [fege-hopfion-demag](fege-hopfion-demag-2026-12-07.md):
   - "S1 FITTED" becomes **"two-point extrapolation"**.
   - "Field-flat" (R1) becomes **"field dependence not resolved"**: a 0.23 GHz shift against 0.4–0.67 GHz resolution.
   - The masked Hopf integral is **not a topological invariant with free surfaces** (nor with strings ending on them).
   - The 1.14 / 2.23 / 3.32 GHz equal spacing (Δ ≈ 1.09 GHz) is **flagged as a possible window/sinc artifact**.
   - **The object changed between PHY-114, 115 and 116** (2D tube cross-section, then pinned-slab hopfion, then free-surface ring + string), so their lines are not a sequence of refinements of one mode.
5. **PHY-113**, [fege-lock-release-prediction](fege-lock-release-prediction-2026-12-07.md):
   - The **GHz conversions are not meaningful**: the model knot is 11 nm, against ≥ 70 nm for FeGe hopfions.
   - The 240–5300 GHz range is just the spread in α.
   - In LLG a lattice rotation acts as a **Barnett field plus advection**, not as a pendulum torque.
6. **PHY-104**, [hysteresis-pendulum](hysteresis-pendulum-2026-12-06.md): "matches" becomes **"within 14%"** (η_c ≈ 0.82 vs the nominal ω₀ = 0.717).
   **PHY-103**, [inertia-check](inertia-check-2026-12-06.md): the leftover **10–15% gap to Krusch–Speight stays open**.
7. **Duplicate PHY-111 label:** the mode-spectrum note [knot-mode-spectrum](knot-mode-spectrum-2026-12-07.md) (`8352002`) is **PHY-110 Step A**. Its title and INDEX entry are fixed. PHY-111 is only the shear-thickening medium (`6b11974`).

Brief 2 itself also carries an erratum line pointing here.
