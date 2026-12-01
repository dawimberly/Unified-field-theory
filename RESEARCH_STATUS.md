> **Scope note (2026-12-01).** This file is the status page for **side track (c)**, the spin-2 / induced-gravity program. The repository's core claim is the finite release time τ_c. See [docs/ROADMAP.md](docs/ROADMAP.md).

# Research checkpoint

## Goal
Derive a healthy universal gravitational response from quantum dynamics, recovering Einstein gravity at low energy. No solution or discovery is established.

## Current calculational scope
Free, minimally coupled, leading-N auxiliary-metric determinant with stationary cosmological contacts. The raw baseline has no bare curvature terms; explicitly labeled regulator comparisons add the previously specified linear/quadratic scalar and spin-2 matching polynomials, without adopting a physical UV action. This is not yet demonstrated to be equivalent to the constrained CEV path integral with its clock fields and measure. Constituent M=1. Four-species PV spectra z=[1,L,2L,5L+1], L=3,5,10,30,100, with first three signed moments vanishing.

## Completed checks
- Full momentum scalar kernel in finite D has an exact zero at Q_E^2=4M^2/(D-2), not a derivative-expansion artifact.
- Identical on-shell constituent scalar source traces vanish at that same zero, cancelling it in that exchange channel. Unequal-mass probes need not cancel it; vacuum stability does not follow.
- Three raw PV spectra have subthreshold scalar poles with positive connected Euclidean source residues. Exact coefficient/sign arguments now give complete extra-zero counts within |q|<4: one for raw L=3,5,10, none for raw L=30,100; one for all five explicitly Lref=10 matched spectra. The later cut-boundary argument now gives complete global counts for these five raw and explicitly matched spectra; see the latest batch.
- Full 4D 10x10 metric Hessian, with bubble and stationary contacts, passes longitudinal Ward checks in 40 cases (maximum absolute residual about 1.9e-13). Scalar projection K0=2A/3 agrees.
- Sixteen finite-D longitudinal/trace tensor checks agree with the corresponding scalar kernel.
- Physical-only continuum scalar weights are positive analytically below the first PV threshold, confirmed in 750 samples. The spin-2 inverse cut sign is positive there too.
- Above regulator thresholds each tested PV spectrum develops negative scalar spectral weight. PV is not thereby a physical unitary UV completion.

- Fixed four-species no-bare-curvature spin-2 determinant: the Genocchi-Hermite representation makes K2/q a positive Stieltjes transform and excludes additional first-sheet spin-2 poles. For the five explicitly Lref=10 matched kernels, the complete additional-zero counts are now 1,1,0,2,2 (L=3,5,10,30,100), from exact real-sign and local-existence certificates plus the Stieltjes restriction. This does not establish constrained-CEV equivalence or physical viability.

## Open problems
1. Define and compare source-dependent constrained and auxiliary generating functionals on the same regular finite-regulator branch before transferring leading-N response. Distinguish a source for the already defined composite from eliminating the metric after source deformation. The primary-literature runaway/order-reduction comparison remains pending access.
2. Lorentzian contour from the microscopic metric path integral, rather than only Euclidean sign calibration.
3. Constrained metric/clock-field measure equivalence.
4. Physical matching across regulator prescriptions. Formal Einstein and independent curvature-squared kernel matching, including its covariant dictionary, is explicit; a common regulated source functional and the remaining UV data are not thereby fixed. Separately setting bare terms to zero does not identify one physical theory.
5. Interacting scalar mixing, 1/N corrections, and eventual nonlinear gravity/universality checks for the extended model.

## Latest bounded batch (2026-10-30 US Central)
See experiments/research_decision_2026_10_30/DECISION_MEMO.md, MEASURE_SCALING.md and evidence.json.
- Read all three saved conditional research notes and the current frequency checkpoint. Produced a concrete source-functional input contract and compared constrained/source matching, a stochastic physical-regulator candidate, controlled EFT, and special-contour routes without adopting a new model.
- Derived a conditional fixed-regulator large-N sensitivity filter. With a regular common saddle and an N-independent fixed-component auxiliary measure, its field-dependent log factor is order one in an order-N action. A regular order-one kernel correction shifts a simple leading pole by order 1/N; it does not generically erase it.
- Kept the distinct leading source effect explicit: local source conversion contributes order 1/N to metric covariance, the same order as the leading connected metric two-point function. A field-dependent H0^-1 insertion remains inside the matter integral until averaged; it is not an automatic source-independent constant.
- Counted exceptions rather than assuming them away: N-species matter-measure products, order-N weights, singular maps/saddles, contour/branch changes, cutoff/N joint limits, and nonanalytic corrections can invalidate that filter. Its hypotheses have not been established for constrained CEV.
- Real local metric polynomials cannot reverse the sign of the unchanged scalar inverse/source cut density. Therefore a local counterterm scan is not a cure for the saved negative continuum intervals.
- No old tests were repeated and no new numerical checks were run or claimed. These are conditional analytic derivations and a research decision memo, not a chosen measure, completed 1/N calculation, physical-health result or unification.
- New primary-paper retrieval again failed temporarily; no unseen paper content was imported and the literature comparison remains pending. Useful symbolic definition-level work remains, so the task is not fully blocked.

## Next bounded work batch
Derive the source-deformation matching hierarchy on the existing nonsingular algebraic auxiliary branch, keeping the regulated reduced measure symbolic. Compare adding a source for G(phi) after elimination with eliminating g after adding the auxiliary source; make the source-dependent constraint and local contact differences explicit beyond quadratic order if controlled. This is preparatory source-definition algebra, not a physical three-graviton amplitude or a new interaction/quantum-loop calculation. Finish the primary-literature contour/order-reduction comparison when access returns. Do not repeat completed pole inventories or select a physical measure, stochastic theory or special Lorentzian contour as a routine step.

## Working policy
Keep established literature, reproduced calculations, assumptions, and speculation distinct. Agreement between AI assistants is not independent verification. Preserve unsuccessful tests and corrections. Do not infer ghost freedom from one residue, or unification from consistency checks. Do not add a material/spin interaction solely to fit a desired conclusion.

## Automated continuation
Hourly task: Advance gravity research. Resume from this checkpoint and latest experiment reports. Avoid routine user notifications; request input only for consequential model choices, genuine access blockers, or major results requiring review. Work in bounded runs, not an implied continuously running process. No paid compute or unrelated projects.

## November 1 discussion and field-stability update (uploaded November 2)

See [the dated batch](bots/gpt/research_batches/2026-11-01/README.md) and [discussion handoff](bots/gpt/research_batches/2026-11-01/DISCUSSION_AND_HANDOFF.md).

The user prefers preserving GR's tested behavior while considering generalizations of quantum dynamics, and is not attached to a particular model or interpretation. The separate Candidate-0 field study found that a size minimum is not a full equilibrium. Grid relaxation was under-resolved; a smooth topology-preserving family improved its energy by 9.7838%, but an omitted orientation deformation still lowers it. All 76 restricted parameter curvatures were positive; this does not establish full field stability. No collapse mechanism, particle identification, gravitational dynamics or unification was derived.

The prior CEV/source-functional findings and open measure, contour, regulator, and interaction questions above remain preserved. This upload did not rerun those calculations or start a background continuation task. Full computation archives are linked; the raw 72-file staging transfer is explicitly incomplete.


## Interacting FFZ benchmark

See the [November 21 review packet](bots/gpt/research_batches/2026-11-21-ffz/README.md) for the external-metric Wess–Zumino calculation, exact and numerical checks, and the open three-loop Newton test.
