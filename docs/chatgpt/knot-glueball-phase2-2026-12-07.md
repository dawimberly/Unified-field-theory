# PHY-119 phase 2: pre-registered SU(2) glueball test of rigid-rotor Faddeev–Skyrme knots (2026-12-07, PRELIMINARY)

**Verdict: FAIL.** The test was applied exactly as pre-stated in [phase 1](knot-glueball-phase1-2026-12-07.md) §5, with no changes to the rule, the data set or the knot list. Four predicted levels below 2 m0 have no same-J SU(2) lattice level within 5%. **One caveat on inputs:** my own 2D relaxation did **not** produce converged inertia tensors in the time cap (details below). So the moments of inertia used are the **published** ones (Amari et al. 2025 Table S1, CITED), not an independent recomputation. The independent re-check that phase 1 promised is therefore missing (honest gap). The FAIL margins (6–17%) are far larger than any plausible inertia error.

## Inputs (all from sources fetched this session)
- **Lattice:** SU(2) continuum, Athenodorou & Teper, [arXiv:2106.00364](https://arxiv.org/abs/2106.00364) Table 34 (M/√σ), CITED. 0++ 3.781(23), 0++* 6.126(38), 2++ 5.349(20), 2++* 7.22(6). In m0 units: 1, 1.620(14), 1.415(10), 1.910(20). Window below 2 m0.
- **Knots** (axial, Amari et al., [arXiv:2503.16810](https://arxiv.org/abs/2503.16810) Table S1, CITED):

| knot | M/M1 | V11 | U33 |
|---|---|---|---|
| Q1 (1,1) | 1 | 372.17 | 227.78 |
| Q2 (2,1) | 447.20/274.79 = 1.627 | 968.33 | 267.72 |
| Q2 (1,2) | 508.16/274.79 = 1.849 | 1203.1 | 398.09 |

- **Validation of the masses** against Sutcliffe 2007 ([0705.1468](https://arxiv.org/abs/0705.1468) Table 2, full 3D, CITED): E(A2,1)/E(A1,1) = 1.967/1.204 = 1.634, against Amari's 1.627. They agree to 0.4%.
- **Rotor** (Amari eq. 4): E = M + J(J+1)/(2V11) + (K3²/2)(1/U33 − ℓ²/V11), with P = (−1)^J and |ℓK3| ≤ J.
- **One parameter**, FITTED: the rotor scale c, set so that Q1 J=2 K3=0 lands at 1.415 m0. That gives c = 0.415·372.17/3 = 51.45 (m0 × inertia units).

## Predicted levels vs SU(2) lattice (DERIVED)

| knot, J^P, K3 | predicted / m0 | nearest same-J lattice | Δ | within max(3%, 2σ)? |
|---|---|---|---|---|
| Q1, 0+ | 1 (unit) | 0++ 1 | — | defines unit |
| Q1, 2+, 0 | 1.415 (fit) | 2++ 1.415 | — | fitted |
| Q1, 2+, 1 | 1.459 | 2++ 1.415 | +3.1% | no (3–5% band) |
| Q1, 2+, 2 | 1.590 | 2++ 1.415 | +12% | **no, >5%** |
| Q2(2,1), 0+ | 1.627 | 0++* 1.620 | +0.4% | yes |
| Q2(2,1), 2+, 1 | 1.776 | 2++* 1.910 | −7.0% | **no, >5%** |
| Q2(2,1), 2+, 0 | 1.787 | 2++* 1.910 | −6.4% | **no, >5%** |
| Q2(1,2), 0+ | 1.849 | 0++* 1.620 | +14% | **no, >5%** |
| Q2(1,2), 2+, 0 | 1.977 | 2++* 1.910 | +3.5% | no (3–5% band) |
| Q2(1,2), 2+, 1/2 | 2.02 / 2.15 | — | — | above window |

Lattice side: 0++ and 2++ are inputs; 0++* is matched. 2++* (1.910) is **unmatched** within 3% (the nearest prediction is 1.977, at +3.5%). By the pre-stated rule this is a **FAIL**: four predicted levels lie more than 5% from any same-J lattice level, and one lattice level is unmatched.

**Rescue check (not a test, just arithmetic on the same numbers):** keeping only K3 = 0 states (the colour-singlet conjecture from phase 1) still fails. Q2(2,1) 2+ sits at 1.787 (−6.4%) and Q2(1,2) 0+ at 1.849 (+14%). The striking Q2/Q1 = 1.627–1.634 against 1.620 match is a single hit. Phase 1 estimated chance odds of about 1 in 4 to 1 in 8 for such a hit.

**Does it point anywhere new?** No. It closes the door on rigid-rotor Faddeev–Skyrme knots as the SU(2) glueball spectrum. The only success is one ratio that chance explains about as well, and every simple selection rule leaves misses of 6–14%.

## Our own relaxation (honest record; numerical, not physics)
Script: [physics/phy119_axial_hopfion_rotor.py](physics/phy119_axial_hopfion_rotor.py). 2D axisymmetric relaxation, box 7.5, h = 0.2 / 0.1 / 0.07, L-BFGS, nice -n 19 (PHY-118 left alone). Gradients were checked against finite differences.
- The first two discretisations (bilinear cells; nodal central differences) let the Q=1 knot **unwind to the vacuum** through lattice zero modes: the hourglass mode, and odd/even decoupling at the axis. The third (links + corner stencils) holds Q=1 at h = 0.1 in a probe (degree −0.97). But in the full run the coarse h = 0.2 pass unwound Q1 and Q2(1,2), and the finer grids inherited the vacuum.
- Q2(2,1) survived. But its energy grows with refinement (2.85, then 3.56, then 4.00 at h = 0.2/0.1/0.07), which signals an unresolved, axis-singular structure. Our absolute normalisation also comes out about 2× Sutcliffe's (Q1 probe E = 2.44 against 1.204), unresolved. U33/V11 for Q1 (probe) is 0.39, against Amari's 0.61. **None of our numbers are converged, so none are used** (UNVERIFIED).
- Fixing this means seeding from a converged coarse field on a larger grid (or using the toroidal-coordinate ansatz) instead of coarse-to-fine interpolation, plus a ring-radius constraint during early relaxation. I estimate about 1 hour more. It's only needed if someone wants the independent inertia check. It cannot rescue the verdict: moving the FAIL levels inside 3% would need inertia errors of about 30–200%.

## Labels
- CITED: lattice masses, Sutcliffe energies, Amari masses and inertia tensors.
- FITTED: c (one parameter).
- DERIVED: predicted levels and Δ.
- UNVERIFIED: our own relaxation numbers (not converged, not used).
- PRELIMINARY overall. Rule, data and knot list are unchanged from phase 1.
