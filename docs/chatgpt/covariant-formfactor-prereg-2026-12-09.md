# PHY-155 preregistration: can a Lorentz-invariant form factor f(p^2) on a conserved matter vertex rescue the smeared-coupling window? (2026-12-09)

**Status:** PREREGISTRATION, committed and pushed before the literature fetch, the derivation and any numerics. PRELIMINARY. Labels CITED / DERIVED / ASSUMED / UNVERIFIED.

## 1. The one question
Is there a Lorentz-invariant scalar f(p^2), p^2 = k^2 - omega^2/c^2, such that T^{mu nu} -> f(box) T^{mu nu} on a conserved, reciprocal matter vertex (shared coupling) meets all of:
- **(a) static limit (omega = 0):** |f(k^2)|^2 decays fast enough that the decoherence / heating / X-ray integrals of PHY-147/149/151 converge for l in [6 nm, 50 um]. Required decay (to be stated explicitly in the results): the point-nucleus moment int d^3k k^2 |f|^2 converges iff |f| = o(k^{-5/2}); the Gaussian shape is not required for convergence but changes O(1) coefficients.
- **(b) timelike momenta:** |f| bounded for real p^2 < 0 (Claude's obstruction: exp(-l^2 p^2/2) grows there).
- **(c) near the light cone:** the suppression needed for keV X-ray and nuclear-scale probes holds; to be settled by deriving which (k, omega) each observable actually samples.
- **(d) positivity:** the PHY-153 scalar Schur condition D0|f|^2 D2 >= D1^2 |f|^2 holds with white bare D2 (shared coupling), and D0|f(p^2)|^2 is a positive-definite (Bochner) kernel in spacetime.

## 2. Disclosure
- Claude's obstruction (PHY-154): with p^2 = k^2 - omega^2/c^2, exp(-l^2 p^2/2) gives the static Gaussian but grows on timelike momenta and leaves near-null momenta unsuppressed.
- Prior results (PHY-147/149/151) used a frame-fixed spatial Gaussian, f = exp(-k^2 l^2 / 2), omega-independent. PHY-153/154 left covariance open.
- **Before writing these rules I had formed an expectation (from planning, not computed) that the answer is NO:** F(0) = 1 on the entire light cone for any f(p^2), and the X-ray emission samples noise at frequency omega = c k_gamma with momentum Q >> 1/l, i.e. p^2 = Q^2 - k_gamma^2, which includes a near-null shell. The rules below are written so that this expectation can fail.

## 3. Decision rule (fixed before deriving)
- **YES:** an explicit f(p^2) satisfying (a)-(d) is exhibited and checked (numerically where needed), including that the X-ray observable, evaluated with the actual sampled momenta, still gives an edge in the PHY-151 range (within a factor 2 of 6.2 nm) or a stated new edge below the 35-50 um upper edge.
- **NO:** (i) a proof or cited theorem that no f(p^2) can satisfy (a)+(b)+(c) jointly, **or** (ii) (c) fails for every f(p^2) (generically) while an observable already used in PHY-147/149/151 requires it. The consequence for the window (new edge or closure) is then computed for illustrative bounded f.
- **NEW AVENUE:** (a), (b), (d) can be met and (c) is required by no used observable; then state what it predicts differently from the frame-fixed model.
- Also reported: whether the obstruction survives if f depends on p^2 and a fixed timelike vector (frame-fixed; does not count as YES).

## 4. Method
1. Fetch the nonlocal-gravity literature (Tomboulis; Biswas-Gerwick-Koivisto-Mazumdar; Modesto) for the timelike-growth issue, and a source for the analytic-function (Hardy-space / log-integral) constraint on causal responses.
2. Derive the momenta sampled by each observable: LPF force noise, heating of the test mass, atom/molecule interferometer decoherence, XENONnT X-ray emission (soft-photon / Larmor picture: force noise PSD at omega_gamma).
3. Small script physics/phy155_covariant_formfactor.py: exact X-ray moment I_cov = int d^3Q Q^2 |f(Q^2 - k_gamma^2)|^2 for illustrative f, ratio to the frame-fixed moment, and the resulting edge at 1, 10, 100 keV from D0_max = D0_min = kappa/D2_max (kappa = 1/8, c = 0, c0 = 1, XENONnT 95% in Penrose convention). Inputs are PHY-151 values.
4. Verdict per section 3. No tuning; no new X-ray spectral fit.
