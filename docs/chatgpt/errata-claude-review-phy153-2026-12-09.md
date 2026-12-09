# Errata from Claude's review of PHY-153 (PHY-154, 2026-12-09, PRELIMINARY)

Reviews: [os26-smearing-prereg-2026-12-09.md](os26-smearing-prereg-2026-12-09.md), [os26-smearing-results-2026-12-09.md](os26-smearing-results-2026-12-09.md). This note records Claude's review faithfully. No compute. Labels: CITED (Claude's statement or paper quoted by Claude), DERIVED, ASSUMED, UNVERIFIED.

## Overall verdict: **SOUND WITH CORRECTIONS**
- OS26 p. 13 is about the coincident-time variance of Phi only. There is no spatial smearing of either m-hat or D0.
- **UNDETERMINED** is the right preregistered label for which spatial extension to choose.
- The equations OS26 actually uses are definite: local stress-energy coupling and ultra-local bare kernels.
- Claude independently recovers the **~-6 dex exclusion** for that static universal-kernel model, using PHY-145's inputs:
  - From Eq 94: D2_PHY = D_scalar/[2(8 pi G)^2] and D0_PHY = (8 pi G)^2(alpha - beta)/8.
  - OS26 Eq 102: D0_PHY D2_PHY = D_scalar C_scalar/8 >= 25/144.
  - This gives **-6.04 dex (Panda)** and **-6.01 dex (Pedalino)**. Secondary decoherence can only tighten it.
  - This uses the shared universal coefficients and PHY-145's nucleon-resolution model.
- The **~6 nm to 35-50 um window survives only for the separate, frame-fixed shared-coupling model.**

## Ranked errors
1. **Fatal (if anyone claims it) — UNSOUND:** "The scalar positivity calculation shows the Gaussian window is a completion of full OS26." It only covers complete positivity of the specified scalar Markovian step. OS26's vector-sector, conservation and gauge issues remain open. The conditional Newtonian window survives.
2. **Significant — UNSOUND as stated:** "Both spatial readings violate condition 2(a)." KERNEL-ONLY changes the diffusion covariance and does violate 2(a). COUPLING can keep D2 ultra-local but introduces a spatially nonlocal matter vertex and a preferred foliation. Both leave OS26's metric-only ansatz, for different reasons.
3. **Significant:** G_eff = G g^2 follows only with the **same g on source and probe** (Braccini). Recorded as Claude states it.
4. **Significant — SOUND WITH CORRECTIONS:** "KERNEL-ONLY gives the PHY-145 exclusion, and mixed smearing behaves like KERNEL-ONLY."
   - The uncut kernel-only Gaussian has a genuine UV obstruction.
   - **PHY-153's displayed force integral omits the Poisson k^-4.** The force-noise weight is k_i^2/k^4 times the probe mass form factor and the Fourier measure. The divergence survives that correction: with a Gaussian nucleon of width r_N the radial self integral diverges for l >= r_N.
   - Below r_N, Gaussian smearing relaxes the short-distance decoherence ceiling by at most about **0.45 dex**, far short of six dex.
   - A separately imposed UV cutoff invalidates the divergence argument and needs its own force-noise integral.
   - Drift-only smearing (case III): the minimum D2 falls as e^{-k^2 l^2}, but the interferometer still sees local D0. LPF probes the centimetre-scale body, and in PHY-145's sphere model even two Gaussian factors reduce its force-noise integral by less than **1.6e-5** for l <= 50 um. The six-dex gap survives over that interval.
5. **Minor — UNSOUND:** "the trade-off is condition 2(a)" and "the 1e2 m cutoff is matter smearing." The cutoff is on the integrated gravitational-wave energy estimate after Eq 91, printed p. 19. Neither changes the verdict.
6. **Drop the 84-117 fm reopening claim from PHY-153.** That extrapolation counts nucleons incoherently where smearing makes the nucleus coherent, an issue the project's own errata (PHY-146/148) already flag.

## Equation readings
- **Page 13, Eqs 56-60 — SOUND.** Eq 56 is continuity in probability; Eqs 57-58 show a variable tied to white noise has independent time slices; Eqs 59-60 apply this to a stochastic Poisson constraint; the paragraph then identifies <Phi(t)Phi(t)> ~ delta(0) and argues a fourth-order Phi-dot^2 term restores continuity. It is a temporal regularity argument and supplies no spatial form factor.
- **Eqs 4-5 and conditions 1, 2(a), 2(b) — SOUND.** Eq 4 uses phi^2 in both real terms. Eq 5 uses the stress-energy difference in the decoherence term and the branch average in the drift. The following paragraph permits a more general D2'(x,y) in principle, then selects a local D2 and states the separate trade-off D0 >= (8 pi G_N)^2 D2^-1. Condition 1 is PSD, 2(a) ultra-locality, 2(b) that the noise determines the geometry up to gauge.
- **Eqs 93-97 — SOUND WITH CORRECTIONS.** Eq 93 has the local (Delta m)^2 term. Eq 94 integrates out psi, leaving white quasi-static Poisson-source diffusion and a 1/k^4 secondary decoherence term. Eqs 95-96 check the mixed bra-ket term and give 3 alpha - 8 beta > 0. Eq 97 integrates out Phi, producing the Newtonian 1/k^2 interaction and a changed 1/k^4 coefficient. The inverse powers come from eliminating fields; the bare matter coupling remains local.

## Positivity and the three cases
- **The scalar inequality D0|g_f|^2 D2 >= D1^2|g_d|^2 is SOUND.** Proof (Claude): for a fixed classical record and one real Fourier component, terms linear in either branch and one-branch terms factor out of the Schur kernel; the remaining factor is e^{bxy} with b = (1/4)(D0|g_f|^2 - D1^2|g_d|^2/D2). For b >= 0 the power series gives a sum of positive rank-one kernels; for b < 0 two distinct mass labels give a negative 2x2 principal determinant. A tensor extension also needs PSD on the physical record space and a check that the backreaction lies in the support of D2 where it has null directions.
- **Case I, shared coupling g_d = g_f = g — SOUND.** For a Gaussian, g is nonzero at every finite k and cancels from the inequality; white D2 is allowed when the bare D0 is white.
- **Case II, kernel-only — SOUND WITH CORRECTIONS** (see item 4: missing Poisson k^-4; divergence for l >= r_N; at most ~0.45 dex relaxation below r_N; UV-cutoff variant needs its own integral).
- **Case III, drift-only — SOUND WITH CORRECTIONS** (see item 4: LPF force-noise integral reduced by less than 1.6e-5 for l <= 50 um).

## Covariance and Braccini
- **Appendix C** does more than mention a preferred frame: Eq C1 gives a local inverse diffusion matrix using a preferred timelike vector; Eqs C8-C12 give a nonlocal projected alternative; timelike support is a separate option. None supplies a shared Gaussian matter vertex. **Appendix A**: projection and inversion can give different propagators when the diffusion matrix is unconserved.
- **Braccini et al. (arXiv 2611.38148)** implement COUPLING as an assumption: Eqs 1-4 start with Galilean dynamics and use the same m_g = m * g at both ends of the Newtonian interaction and in the dissipator; Eqs 6-7 give the total matter-noise kernel, including the 1/k^4 contribution generated by white classical source noise. With the same g on source and probe, G_eff = G|g|^2. They do not derive that smearing from OS26.

## Net for the project
- OS26 taken literally (local stress-energy coupling, ultra-local bare kernels): **excluded, about -6 dex** (Claude: -6.04 / -6.01 dex).
- The [~6 nm, 35-50 um] window: survives only for the separate, frame-fixed, shared-coupling model (Braccini-style assumption), not as a completion of full OS26.
- The 84-117 fm reopening statement is withdrawn for PHY-153.

## Next check (Claude)
Test a conserved, reciprocal matter vertex in the linearized covariant action, through both the static and near-light-cone limits, with the full positivity block (Appendix A: conservation and projection; Appendix C: physical modes). Concrete obstruction already found: e^{-l^2 p^2/2} with p^2 = k^2 - omega^2/c^2 gives the static Gaussian, but grows on timelike momenta and leaves near-null momenta unsuppressed. Any candidate that survives needs a fresh X-ray calculation before the 6 nm edge can carry over.
