# Errata from Claude's review of PHY-170 (PHY-171, 2026-12-10, PRELIMINARY)

Reviews: [knot-gravity-prereg/prereg-2026-12-10.md](knot-gravity-prereg/prereg-2026-12-10.md) (0b788d9), [knot-gravity-prereg/results-2026-12-10.md](knot-gravity-prereg/results-2026-12-10.md) (f37e1c6). Records Claude's review faithfully and verbatim below. Figures of the reviewer are Claude's; our checks are in the Disposition.

## Claude's review (verbatim)

Verdict: SOUND WITH CORRECTIONS. The FAIL is right and the arithmetic is right. But the test cannot pass for any effective field theory, so it is a restatement of the hierarchy problem, not a model-specific kill. One of the three failing clauses is unfair as written. I read all five files; I didn't open the repo's other notes.

1. Errors, ranked

Significant: the test has no power to pass.

- Your prereg predicted the FAIL by dimensional analysis. α_G = g₀ε²(v/Λ)², and passing needs Λ ≈ M_Planck (your own Λ/m_e ≈ 6×10²², M_P/m_e = 2.4×10²²).
- That says "the model contains M_P". It would fail identically for the Standard Model plus induced gravity. The 46–51 orders are a range over arbitrary Λ choices, not a measure of the model.
- State the result as the theorem-level inequality, not as a model-specific kill.

Significant: clause (i) is unfair, and the model fixes a cutoff anyway.

- The model bounds its own UV. The O(3) σ-model strong-coupling scale is ≈ 4πv ≈ 13v, which is your NDA row. My quick one-loop estimate of the λ Landau pole, at λ = 1 and ignoring the n coupling, is about 10⁴ v. Neither is in the repo, so check it.
- Since α_G ∝ Λ⁻², the best case is the largest admissible Λ. At 4πv the result is 2.5×10³ to 6×10³. At a Landau-pole cutoff it is ~10⁻², still ~42 orders above target.
- So clause (ii) alone decides the verdict, with no cutoff-counting needed. The 100v row sits above the model's own cutoff and is inadmissible. The Λ = v row has m_σ = √2 v > Λ and R ≈ 1/Λ, so it is also inconsistent.

Minor:

- "Outside the window by 46–51 orders" is measured from the target. From the window's upper edge (10× target) it is 45.4–49.7.
- "Natural α_G of order 10⁴–10⁵" disagrees with your own table (4×10⁵ to 9×10⁵ at Λ = v).
- Clause (iii) is about M2 but (c) computes G from M1, which has a different action. It is a legitimate FAIL for "can the lock/release model host gravity", but it is not a clause of (c).
- The same unit map gives v ≈ 2 keV and a knot radius ≈ 0.1 nm, which kills the electron identification before gravity does.

2. Hierarchy from λ

Your conclusion is right, but the argument should be stronger than "ASSUMED heat-kernel structure". The leading Λ² coefficient is mass-independent. λ enters only through m_σ² = 2λv² in a subleading m² ln term. To compete with Λ², λ would need to be ≳ (Λ/v)², far beyond perturbativity, and m_σ would sit above the cutoff. The only other routes are a tuned cancellation of 1/G to ~45 digits, or a species count N ~ 10⁴⁵ (the S0 has N = 4). Say this explicitly.

3. Weinberg–Witten, and the rule

- WW is applied correctly but is mis-scoped. S0 is Lorentz-invariant with a conserved covariant T_μν. So there is no massless composite spin-2 state in its flat-space spectrum. That is a statement about states.
- It does not touch Sakharov induced gravity, where the graviton is the metric fluctuation. That is why the cutoff clause does the real work.
- WW's escape route is M2's, not S0's. WW assumes a Lorentz-covariant T_μν, and M2 is not covariant. Emergent-gravity scenarios with a preferred frame escape WW. The cost is the O(1) Lorentz violation you already excluded in PHY-112C.
- I'm recalling WW from memory and haven't fetched the paper, and neither have you (you cite a Wikipedia excerpt).

4. Lock/release covariant completion

"None in the repo" is a statement about the repo, not about the physics, and you flag that. A completion does exist in outline. The DMI term contracts an internal index with a spatial one, so it needs a background triad. Zeeman needs only an internal vector. A triad is a background frame, the same O(1) preferred frame as in PHY-112C. So restate clause (iii) as "the only completions have an O(1) preferred frame, already excluded", not as "no completion found".

5. Arithmetic

I checked everything:

- ε values: 32π² = 315.83. The Sutcliffe mapping E = 1.204/(2·NORM) = 268.9 is correct. I derived it: E = (v√κ/2)(A + B/2) with L = √κ/v. The relaxed 251.2 is plausible.
- α_G rows: all 18 reproduce. 2π×251.2² = 3.97×10⁵ at Λ = v, ÷157.9 gives 2.5×10³ at 4πv, ÷10⁴ gives 40 at 100v. The target 1.7518×10⁻⁴⁵ matches.
- Required Λ/v = 1.5×10²⁵: correct.
- κ edge and required κ: κ_min = 1/(16π²) = 6.33×10⁻³, α = 18.2 there, required κ = 6.1×10⁻⁴⁹. All reproduce.
- ε robustness: ε ≳ 200 for any κ = 1 knot, so no numerics can move it.

6. Next check

Derive the model's maximum cutoff: the one-loop λ Landau pole, with the n–ρ coupling, plus the NDA scale. Then restate the verdict as "α_G^pred ≥ X for every cutoff the model allows". That replaces the arbitrary Λ rows and the cutoff-counting clause with a derived bound. After that, close the gravity branch.

## Disposition (ours, 2026-12-10)

All of Claude's points are accepted. No new compute for this errata; the only arithmetic is re-reading the saved PHY-170 numbers (run.log) and one-line checks of Claude's figures, recorded below.

| # | Point (Claude) | Disposition |
|---|---|---|
| 1 | The FAIL holds, but as a theorem-level hierarchy statement, not a model-specific kill | **Accepted.** Restated verdict: the committed FAIL stands, but it says that passing needs Λ ≈ M_Planck, which fails for any EFT plus induced gravity, the Standard Model included. It is not a kill specific to the knot model. The "clean kill of 'gravity from the knot model'" wording in the PHY-170 results and INDEX is withdrawn and replaced by "FAIL: theorem-level hierarchy statement". |
| 2 | Clause (i), cutoff-counting, is unfair; the model bounds its own UV | **Accepted.** Clause (i) is withdrawn as unfair. The model's own UV bound is the NDA scale ≈ 4πv ≈ 13v; Claude's one-loop estimate of the λ Landau pole (λ = 1, n coupling ignored) is ≈ 1e4 v (reviewer's figure, UNVERIFIED, not in the repo). Clause (ii) alone decides the verdict. The Λ = 100v row sits above the model's own cutoff and is inadmissible; the Λ = v row has m_σ = √2 v > Λ and R ≈ 1/Λ and is inconsistent. Only the NDA row (Λ = 4πv) is admissible as written: α_G^pred = 2.5e3–6.0e3 (DERIVED, from run.log). |
| 3 | "46–51 orders" measured from the target | **Accepted.** From the window's upper edge (10× target) it is 45.4–49.7 orders (46.35–50.73 from the target). Checked from the saved run.log range 39.66 to 9.40e5. |
| 4 | "Natural α_G of order 1e4–1e5" disagrees with the table | **Accepted.** It should read 4e5–9e5 at Λ = v (2.5e3–6e3 at 4πv). |
| 5 | Clause (iii) concerns M2, not (c) | **Accepted.** Clause (iii) is a legitimate FAIL for "can the lock/release model host gravity" but is not a clause of part (c). |
| 6 | Unit map gives v ≈ 2 keV and a knot radius ≈ 0.1 nm | **Accepted.** With E(Q = 1) = m_e c² = 510 998.95 eV and ε = 251–316, v = m_e c²/ε = 1.6–2.0 keV (DERIVED), and R = √κ/v ≈ ħc/v ≈ 0.1 nm. This kills the electron identification first (the repo already had it failing PHY-101/106). |
| 7 | λ argument strengthened | **Accepted.** The leading Λ² coefficient is mass-independent; λ enters only through m_σ² = 2λv² in a subleading m² ln term; to compete with Λ², λ would need ≳ (Λ/v)², beyond perturbativity and with m_σ above the cutoff. The other escapes are a tuned cancellation of 1/G to about 45 digits or a species count N ∼ 1e45 (S₀ has N = 4). |
| 8 | Weinberg–Witten re-scoped | **Accepted.** WW applies to states only: S₀ has no massless composite spin-2 state in its flat-space spectrum. It does not touch Sakharov induced gravity, where the graviton is the metric fluctuation. The escape needs a preferred frame, which PHY-112C already excluded ([vacuum-medium-ruleout-2026-12-07.md](vacuum-medium-ruleout-2026-12-07.md)). WW is from memory and not fetched, by us or by Claude: UNVERIFIED. |
| 9 | Clause (iii) restated | **Accepted.** "None in the repo" is a statement about the repo. Restated: the only completions of the DMI term need a background triad, which is an O(1) preferred frame, already excluded by PHY-112C (Zeeman needs only an internal vector). This is a restatement of the clause, not of the FAIL. |
| 10 | Arithmetic reproduced | **Accepted.** Claude reproduced all ε values, all 18 α_G rows, the target, Λ/v ≈ 1.5e25, and the κ edge and required κ. |
| 11 | Claude's next check | **Recorded, not yet approved by Dan.** Derive the model's maximum cutoff (the one-loop λ Landau pole with the n–ρ coupling, plus the NDA scale), then state "α_G^pred ≥ X for every cutoff the model allows", then close the gravity branch. Not started. |

**Reviewer figures (Claude), labelled:** NDA ≈ 4πv ≈ 13v; λ Landau pole ≈ 1e4 v (one-loop, n coupling ignored, UNVERIFIED); α_G at 4πv 2.5e3–6e3 (matches our run.log 2.51e3–5.95e3); α_G at the Landau-pole cutoff ∼1e-2, ∼42 orders above target (our check: 4.0e-3–9.4e-3, i.e. 42.4–42.7 orders from the target, 41.4–41.7 from the window edge: consistent with "∼42"); 45.4–49.7 orders from the window edge (confirmed: 45.35–49.73).

**Unchanged:** the preregistered FAIL of part (c); every number in the PHY-170 results table. PRELIMINARY.
