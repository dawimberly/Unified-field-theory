# Gravitational clock transfer: ordered spectral-tail criterion

Continuation, 2026-11-28. Starting checkpoint read in full: noncommuting-clock-domain-threshold-2026-11-28.md (libfile_b7c71589ac908191a3ce4b3eff82a4c9). Recent Library listing revealed no newer checkpoint. Also read weighted-shear-and-edge-obstruction and constraint-emergence-bounded-verdict. No repository writes, paid compute, new oscillator scans, or subagents.

## Source audit

Read Chandrasekaran https://arxiv.org/html/2611.34924v1 sections containing (4.20)-(4.27), and Appendix C.2 (C.9)-(C.17). This is a November 2026 preprint; peer review is not established. No new model test was performed. The calculations below are spectral reformulations of the specified operators, conditional on their positive self-adjoint realizations and measurable forms, not new claims that their composite fields exist.

The shear is one quarter the integral of s times [(derivative z1)^dagger derivative z1 + (derivative z2)^dagger exp(2 z1) derivative z2]. The fields are evaluated on the constrained canonical embedding. The normalized area operator rho_y is sqrt(A) times the square root of the normalized positive operator weight in (4.24). Write a=int rho_y dOmega and B_y=rho_y a^(-1/2). The clock form is exactly

Q[psi]=int dOmega dv ||exp(Xi_y(v)/2) B_y psi||².

Neither B_y nor Xi may be replaced by a scalar independent Gaussian variable. Positivity of Xi does not justify exponentiating a noncommuting lower comparison to one oscillator component.

## Exact transfer calculation

On the natural inverse-area domain let chi_y=B_y psi and let E_yv be the spectral measure of Xi_y(v). Define the positive measure

mu_psi(F)=int dOmega dv <chi_y,E_yv(F)chi_y>.

Its total mass is m_psi=(1-epsilon) A ||a^(-1/2)psi||², using the ordered identity int rho_y²=A I. This keeps all correlations between area and shear. Tonelli and the scalar identity exp(x)=1+int_0^x exp(t)dt give the exact criterion

Q[psi]=m_psi+int_0^infinity exp(t) mu_psi((t,infinity))dt.

For a shear cap C the upper endpoint is C. Consequently the cap-removal problem is exactly exponential integrability of this area-dressed spectral tail. Dense domain follows if a dense linear set in the inverse-area domain satisfies this integrability condition. A sufficient condition on each such vector is mu_psi((t,infinity)) <= K_psi exp(-(1+eta_psi)t), eta_psi>0. A lower bound k exp(-t) for all sufficiently large t forces divergence for that vector. These sufficient bounds are not necessary; at exponent one polynomial corrections decide integrability. Excluding one Gaussian does not establish nondensity.

A second sufficient route is a uniform capped bound sup_C Q_C[psi]<infinity for every vector of a dense linear set. Conversely a dense single-operator domain for each Xi is insufficient. The area dressing must be inside the estimate.

## What Appendix C establishes and what remains missing

(C.11) bounds Q_C above by exp(C) times m_psi; it is not uniform in C. (C.13) explicitly retains the projection onto the closure M of the limiting form domain. Thus the capped resolvent construction by itself does not prove M equals the Hilbert space.

(C.15b) and (C.16c-d) control classical phase-space functions against a Gaussian Wigner density. The exact quantum expectation instead requires the Weyl symbol of the operator resolvent and the ordered area factors. Functional calculus is not generally ordinary composition of Weyl symbols. (C.15c-e) are order-by-order local expansions; coefficient bounds on a compact ball do not supply a summed remainder uniform in cap, L and the Gaussian tails. This audit identifies the estimate still needed; it does not prove that such an estimate is false.

Precise missing relation: a nonperturbative uniform bound connecting the exact area-dressed spectral measure above (or exact capped quantum resolvent expectation) to the classical focusing-tail measure, including the Weyl remainder outside the local expansion ball and its dependence on the shear cap. Alternatively give a direct dense-set exponential-tail estimate without Wigner comparison.

Decision: close direct transfer of the oscillator threshold as a route to a theorem about gravity. Retain the exact ordered spectral-tail criterion as a conditional diagnostic. No canonical equivalence, invariant reduced subspace, or uniform quadratic sandwich with controlled exponential functional calculus has been established. The source's claimed gravitational construction is neither disproved nor independently validated here.

## Existing emergence candidate

The previously specified tensor candidate with positive Gaussian kinetics, curvature-square potential, vector Gauss constraint and finite C² penalty is explicitly retired by constraint-emergence-bounded-verdict. Its extra transverse trace oscillator survives; reviving it by tuning a penalty would violate that branch decision. The currently inspected clock checkpoints specify diagnostics, not a complete microscopic emergence Hamiltonian. Therefore no new emergence dynamics or parameter fit is introduced in this batch. Established GR is preserved as the target consistency limit, not claimed derived.

## Precise next calculation

Resolve the earliest still-open fully specified microscopic candidate from prior saved checkpoints before choosing new dynamics. For this source-specific audit, obtain explicit finite-resolution constrained functions z^alpha(iota(phi)) and f_S(iota(phi)), their reduced symplectic matrix and a positive self-adjoint composite realization. Then estimate the area-dressed spectral tails on a dense set, or bound the exact resolvent-symbol remainder uniformly. Do not repeat oscillator scans or substitute classical Wigner positivity for this estimate. No numerical checks were run in this batch; the tail identity follows analytically from the spectral theorem and Tonelli under the stated realization assumptions.
