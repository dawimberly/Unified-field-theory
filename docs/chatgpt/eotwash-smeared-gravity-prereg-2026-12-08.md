# PHY-137 pre-registration: is CQ gravity with Newtonian coupling smeared at ℓ consistent with Eöt-Wash 2020? (2026-12-08, PRELIMINARY)

Written and pushed before any candidate is compared with the data. Raw material: `/workspace/uft-work/runs/phy137/`.

## Sources fetched this session
- **Lee, Adelberger et al., arXiv:2002.11761 (PRL 124, 101101, 2020).** CITED from it:
  - Pt test bodies; detector 54 µm and attractor 99 µm thick; 10 µm BeCu isolation foil; data at s = 52 µm–3.0 mm.
  - 95 torque measurements, fitted with 17 nuisance parameters.
  - Yukawa scanned at 66 values of λ from 5 µm to 9 mm. The 95 % (2σ) |α| limit is in Fig. 5, and "any gravitational-strength Yukawa … λ < 38.6 µm".
  - The ±α limits and torque values are in the Supplemental Material, which I could not fetch (the APS supplemental URL returned 403). So no residual fit is possible; I fall back to mapping onto the published curve.
- **Kapner et al. 2007, hep-ph/0611184** (|α| = 1 at λ = 56 µm). Context only.
- **Oppenheim et al. 2022, 2203.01982, Eq 29–31** (positivity [[2D2, D1],[D1†, D0]] ≥ 0) and **OS26, 2605.05375**. Neither paper fixes a smearing kernel shape. OSSW23 only says a smearing procedure is "implicitly understood".

## The exclusion curve (how obtained)
- Fig. 5 is vector graphics. I extracted the lower-left edge of the green "this work" polygon from the PDF drawing commands (pymupdf), with axes calibrated from the plot frame: λ from 2e-6 to 1e-3 m, |α| from 1e-3 to 1e6.
- This is digitised from vector paths, not eyeballed. Validation: the extracted curve must give |α| = 1 at λ = 38.6 µm within 2 %.
- Label: CITED (digitised). Expected digitisation error < 2 % in λ.
- Limitation: the curve is the |α| limit. The −α limit (our sign) is in the unfetched Supplement and is ASSUMED equal.

## Model (fixed now)
- **Smearing in the Newtonian coupling.** PHY-136 (DERIVED from OSSW23 positivity): if D0 and D2 are smeared, D1 must be too. The point-mass potential is V(r) = −G m1 m2 ∫ d³k/(2π)³ (4π/k²) K̃(k) e^{ik·r}.
- **Kernels**, all with the same ℓ defined by K̃ ≈ 1 − k²ℓ² at small k (equal second moment):
  - **Primary, Gaussian** (PHY-130/134/136): K̃ = e^{−k²ℓ²}, giving V = −G m1 m2 erf(r/2ℓ)/r.
  - **Alt 1, Lorentzian** ("Yukawa-like"): K̃ = 1/(1 + k²ℓ²). This gives V = −G m1 m2 (1 − e^{−r/ℓ})/r, which is *exactly* a Yukawa with α = −1, λ = ℓ.
  - **Alt 2, top-hat:** each mass smeared uniformly over a sphere of radius √5 ℓ, so K̃ = F(k√5ℓ)².
- **Sign.** Smearing removes attraction at short range, like a Yukawa with α < 0. It is compared with the |α| limit (ASSUMED sign-symmetric, see above).
- **Geometry.** The anomalous (short-range) torque is approximated as ∝ the anomalous force between two infinite Pt slabs (t1 = 54 µm, t2 = 99 µm) at gap s. The geometric factor is common to every short-range anomaly, so it cancels when comparing the smearing anomaly with Yukawa anomalies (ASSUMED; valid for ranges ≪ hole size, so used only for s, λ ≤ 300 µm).
  - Normalised slab anomaly: a(s) = [I(s) − I(s+t1) − I(s+t2) + I(s+t1+t2)]/(2π t1 t2), where I(x) = ∫_x^∞ Φ and Φ(z) = 4∫_0^∞ cos(kz)(1 − K̃)/k² dk.
  - For a Yukawa of strength α: a = α λ² e^{−s/λ}(1 − e^{−t1/λ})(1 − e^{−t2/λ})/(t1 t2).

## Mapping methods (fixed now)
- **M1, effective Yukawa (FITTED, 2 points).** Choose (λ_eff, α_eff) so that α_eff·a_Y(s; λ_eff) equals a_smear(s) at s = 52 and 72 µm. EXCLUDED if α_eff > α_lim(λ_eff); else ALLOWED.
- **M2, pointwise dominance (bracketing).** Over s ∈ [52, 300] µm, compare a_smear(s) with each boundary Yukawa B_λ(s) = α_lim(λ)·a_Y(s; λ), λ ∈ [6 µm, 300 µm] (curve points).
  - EXCLUDED if some B_λ ≤ a_smear at every s: the anomaly is everywhere at least as large as a Yukawa already at the 95 % boundary.
  - ALLOWED if some B_λ ≥ a_smear at every s.
  - Otherwise M2 makes no call.
  - Assumption: χ² grows monotonically with a pointwise larger same-sign anomaly (ASSUMED; nuisance parameters could partly absorb it).

## Decision rule (Dan's, fixed now)
- Per candidate, primary kernel (Gaussian): EXCLUDED/ALLOWED by M1. If M2 makes the opposite call → **UNDECIDED** (name what data settle it). If M2 agrees or makes no call → M1's call stands, and I state whether M2 confirmed it.
- **ℓ_max** = the largest allowed ℓ under each method and kernel; scanned on a 1 µm grid from 5 to 120 µm.
- Candidates (from PHY-136): 21.04, 23.12, 47.10, 51.77, 88.08 µm.
- Theory **SURVIVES** if ≥ 1 candidate is ALLOWED (or UNDECIDED, reported as such). **DEAD** if none.
- Kernel alternatives are a sensitivity check. If one flips a candidate, it is flagged "kernel-dependent" but the primary call is not overridden.
- Validation gates (must pass before verdicts are quoted):
  - V1: the digitised curve gives α_lim(38.6 µm) = 1 ± 2 %.
  - V2: the Lorentzian kernel reproduces the analytic Yukawa slab anomaly (α = −1, λ = ℓ) to < 1 %.
  - V3: the Gaussian slab anomaly computed numerically from Φ agrees with the closed form 8πℓ²·i²erfc(x/2ℓ) for I(x) to < 1 %.

## Disclosure
- Before writing this, I saw the digitised curve (it crosses |α| = 1 at ≈ 38.4 µm) and the PHY-136 one-point estimate ℓ_max ≈ 33 µm.
- I have not computed any candidate's α_eff or slab anomaly.
- Labels: DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED. Results PRELIMINARY.
