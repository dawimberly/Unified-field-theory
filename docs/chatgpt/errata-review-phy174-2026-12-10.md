# Errata from the independent review of PHY-174 (2026-12-10, PRELIMINARY)

Reviews: [running-coupling-prereg/prereg-2026-12-10.md](running-coupling-prereg/prereg-2026-12-10.md) (590d6d5), [running-coupling-prereg/results-2026-12-10.md](running-coupling-prereg/results-2026-12-10.md) (5988825). Dan pasted this review, from an independent reviewer that may or may not be Claude, and accepted its corrections. The review content is recorded as pasted, with no new computation. Reviewer figures are the reviewer's. The PHY-174 results file gets a correction block appended; its original text is not edited.

## Independent review (content as pasted by Dan)

**Verdict: SOUND WITH CORRECTIONS.** Part A clears the preregistered numerical window, but the archived script does not enforce the full validation gate. Part B fails the preregistered prediction requirement because the model supplies no admissible starting value for the hierarchy calculation. That leaves the physical question about κ open.

### Corrections, all accepted

1. **Part A reproduces. The ±1.5 window is fair for a coarse positive control.**
   - Starting from α_s(M_Z) = 0.1180, the reviewer independently reproduced the 5→4→3 running and matching at m_b(m_b) and m_c(m_c). The top threshold is never crossed.
   - Inverting the preregistered truncated PDG expression at m_c gives 339.96 MeV, with 328.07–352.00 MeV from the stated input uncertainty alone. Using the exact implicit solution of the same two-loop beta function and the same matching gives 359.02 MeV. Both pass.
   - ALPHA's lattice determination of 341(12) MeV is a useful literature cross-check, though the close central values should not be read as precision validation.
   - The window compares a scheme-dependent RG scale to a physical mass and allows a factor of 4.48 either way. It establishes the hadronic scale, with α_s supplied by measurement.
   - Correct the one-loop wording too: 142.54 MeV is 6.58× below m_p and 1.47× below the acceptance floor. The factor of about 2.4 is the two-loop to one-loop ratio.

2. **The 8.77 e-fold pole is correct for the isolated real scalar.**
   - With V ⊃ λρ⁴/4 = λ_S ρ⁴/4!, λ_S = 6λ. The standard dλ_S/dlnμ = 3λ_S²/(16π²) gives dλ/dlnμ = 9λ²/(8π²).
   - Setting λ(v) = 1 gives ln(Λ_pole/v) = 8.773, or Λ_pole/v ≃ 6.46×10³.
   - This is a formal one-loop UV pole. The calculation omits the other fields and derivative interactions in Candidate 0, so the full model's beta function and physical cutoff remain undetermined. The 4πv comparison is an NDA estimate.

3. **Scope the asymptotic-freedom claim and correct the κ argument.**
   - Coleman–Gross (PRL 31, 851) establishes the need for non-Abelian gauge fields for perturbative asymptotic freedom about a Gaussian UV fixed point in the conventional four-dimensional renormalizable theories it treats.
   - Candidate 0's F_μν[n] is composite. Faddeev–Niemi and Gies start from an underlying SU(2) Yang–Mills theory, so their results supply no standalone UV completion for Candidate 0.
   - An additive log for an EFT Wilson coefficient can yield a formal zero, but that zero can move under finite renormalization and does not establish a physical scale or a fixed point.
   - The sign convention also needs an explicit correction: Pich's Γ_i gives dL_i/dlnμ = −Γ_i/(16π²), opposite the sign assigned to Γ in the hypothetical κ flow.
   - Finally, ln(4π) is the estimated UV headroom above v. It puts no bound on downward running from a valid starting scale. Running from M_P using this EFT would still require a justified UV matching calculation.

4. **Keep the Part B preregistered FAIL and label what failed. Use "FAIL — no admissible prediction."** That is the correct decision under the stated rule.
   - The isolated λ route separately fails the required IR direction.
   - The κ route was unevaluated physically because its beta function, matching value, and link to an observable were missing.
   - The script's any(adm.values()) and False makes PASS impossible regardless of the inventory, so the evidence for the decision comes from the documented inventory.

5. **Record a process deviation and qualify the original PASS.**
   - Git confirms the preregistration precedes the results commit.
   - Removing an explanatory line is editorial. Tightening an input assertion changes what the script accepts, so it deserved a dated amendment and a preserved first-run script and log. The disclosure helps, but the reviewer could verify only the final version.
   - There is a separate gate defect: the prereg requires one-loop validation in each flavor region, while the script checks only n_f = 5 and prints the result without enforcing it in the verdict. The reviewer's independent checks for n_f = 5, 4, 3 all agreed with the closed form to better than 1.1×10⁻¹⁴ relative. That supports the arithmetic. The archived run remains procedurally incomplete.

6. **Narrow the diagnosis to the inputs required by each claim.**
   - Across these entries, the common finding is that the tested model supplies no independently fixed inputs sufficient to predict the claimed physical observable.
   - PHY-168 has internal dimensionless outputs but lacks a successful unfitted identification with a measured observable.
   - PHY-170 lacks a model-derived gravity coupling or induced-gravity cutoff.
   - The PHY-172 preregistration identifies no independently fixed junction exponent.
   - PHY-174 lacks an admissible RG boundary value and a physical matching prescription for the hierarchy.
   - In Candidate 0, v = 1 can set units. With the kinetic normalization fixed, λ = κ = 1 are choices of dimensionless couplings.

## Disposition (ours, 2026-12-10)

All six corrections are accepted. No new compute was run for this errata; the numbers below are read from the review, the saved run.log and the committed files.

| # | Point | Disposition |
|---|---|---|
| 1 | Part A reproduces; window fair for a coarse positive control; one-loop wording | **Accepted.** Our 340.0 MeV matches the reviewer's 339.96 MeV for the truncated PDG inversion (same convention). The exact implicit two-loop solution (359.02 MeV, reviewer's figure) also passes. One-loop wording corrected: 142.5 MeV is 6.58× below m_p and 1.47× below the acceptance floor. The ~2.4× we wrote is the two-loop to one-loop ratio (340.0/142.5 = 2.39). The ALPHA lattice 341(12) MeV cross-check is the reviewer's, not fetched by us: UNVERIFIED. The ±1.5 window compares a scheme-dependent RG scale Λ^(3) with a physical mass, and allows a factor of 4.48 either way. So Part A establishes the hadronic scale with α_s supplied by measurement, not a prediction from the model. |
| 2 | 8.77 e-fold pole | **Accepted.** Correct for the isolated real scalar (λ_S = 6λ, λ(v) = 1). It is a formal one-loop UV pole. Candidate 0's other fields and derivative interactions are omitted, so the full beta function and physical cutoff are undetermined. The 4πv comparison is an NDA estimate. |
| 3 | Asymptotic-freedom scope and κ | **Accepted.** The "only nonabelian gauge theories are AF" statement is scoped to Coleman–Gross (PRL 31, 851, cited by the reviewer, not fetched by us: UNVERIFIED): perturbative AF about a Gaussian UV fixed point in conventional 4D renormalizable theories. Candidate 0's F_μν[n] is composite, so that statement does not settle it. Faddeev–Niemi and Gies start from SU(2) Yang–Mills and give no standalone UV completion for Candidate 0. A formal zero of an EFT Wilson-coefficient additive log can move under finite renormalization and is not a physical scale. Sign: Pich's Γ_i gives dL_i/dlnμ = −Γ_i/(16π²), opposite to the sign used in our hypothetical κ flow. ln(4π) is UV headroom above v and puts no bound on downward running. Running from M_P would need a justified UV matching. |
| 4 | Part B label | **Accepted.** Part B is labelled **"FAIL — no admissible prediction"**. The isolated λ route separately fails the IR direction. The κ route is physically unevaluated (no beta function, matching value or observable link). The script line anyPass = any(adm.values()) and False hard-codes FAIL, so the verdict rests on the documented inventory, not on the script's logic. |
| 5 | Process deviation and gate defect | **Accepted.** Git: prereg 590d6d5 (16:20 CST) precedes results 5988825 (16:21 CST). Formal amendment, dated 2026-12-10: after the first run the script had a loose input assertion tightened and an explanatory output line removed. Tightening an assertion changes what the script accepts, so it needed a dated amendment and a preserved first-run script and log. Neither was done; the first-run script and log were not preserved, and only the final version is verifiable. Recorded as a process deviation. Gate defect: the prereg's code check asks for one-loop validation in **each** flavour region. The script checks only n_f = 5 and prints the result without enforcing it in the verdict. The reviewer's independent n_f = 5, 4, 3 checks agree with the closed form to better than 1.1×10⁻¹⁴ relative, which supports the arithmetic. The archived run remains procedurally incomplete. |
| 6 | Narrowed diagnosis | **Accepted.** The common finding across PHY-168, PHY-170, PHY-172 and PHY-174 is that the tested model supplies no independently fixed inputs sufficient to predict the claimed physical observable. PHY-174 specifically lacks an admissible RG boundary value and a physical matching prescription for the hierarchy. In Candidate 0, v = 1 sets units. With the kinetic normalization fixed, λ = κ = 1 are choices of dimensionless couplings. |

**Restated verdicts.**
- **Part A:** clears the preregistered numerical window (known physics), with a qualified PASS: the archived script does not enforce the full validation gate, and the post-run script edit was not amended or preserved.
- **Part B:** FAIL — no admissible prediction. The κ physics question stays open.

PRELIMINARY.
