# PHY-84: A hopfion on a crystalline hypersphere (2026-12-05)

**Question (Dan):** if particles are knots locked to "nodes in a crystalline hypersphere", does a crystal-like 3-sphere give the knot discrete favoured orientations, and does the tilt/reorientation found in PHY-83 then go in **steps**? Do the steps survive refinement toward a smooth 3-sphere, and is the Q = 1 knot even stable on such a lattice?

Script: [`physics/hopfion_hypersphere_lattice.py`](physics/hopfion_hypersphere_lattice.py) · Results: [`physics/hopfion_hypersphere_lattice_results.txt`](physics/hopfion_hypersphere_lattice_results.txt) · Plots: [landscape](physics/hopfion_hypersphere_landscape.png), [rigid ramp](physics/hopfion_hypersphere_ramp.png), [full-field ramp](physics/hopfion_hypersphere_fieldramp.png)

## Short answer

1. **Favoured orientations: YES, and they are forced by the crystal's symmetry (DERIVED).** On the 600-cell the knot's energy versus orientation has exactly 20 minima, on the 20 three-fold axes, with saddles on the 30 two-fold axes and maxima on the 12 five-fold axes. On the 24-cell there are 8 minima (three-fold axes). The landscape is a pure l = 6 harmonic on the 600-cell (icosahedral) and l = 4 + 6 on the 24-cell (octahedral); all other harmonics are zero to numerical precision.
2. **Steps: YES for a rigid knot under a slowly rotating orienting field (DERIVED in an ASSUMED rigid-knot model).** At field strength H ≈ 1–3 × the landscape depth the knot axis sticks, then jumps; on the 600-cell the jump at H = dE is **41.4°**, the angle between neighbouring three-fold axes (41.81°, DERIVED), with forward/backward hysteresis of ≈ 100° of field angle. On the 24-cell the jumps are 60–66°, three per turn, hysteresis ≈ 15° of field angle. At H = 30 dE the motion is smooth with zero hysteresis.
3. **Refinement: the crystal steps are a lattice effect and shrink as the point set refines (DERIVED/FITTED).** In the continuum the round 3-sphere is SO(4)-symmetric and the landscape is exactly flat. On random (Delaunay) point sets the orientation anisotropy falls from 3.4 % (N = 600) to 1.9 % (2400) to 1.0 % (9600) of the knot energy, ∝ N^−0.44 (FITTED, 3 points), and the icosahedral-type l = 6 part falls ∝ N^−1.2 (FITTED). On exactly icosahedral refinements the depth falls from 1.8 % (N = 120) to 0.45 % (N = 600) and 0.57 % (N = 1440). Random sets also give sticky steps (disorder pinning), but irregular ones, not a crystal pattern.
4. **Honest negative — Q = 1 is NOT stable on any lattice tested.** The exact Hopf map is a stationary point of the 600-cell energy (DERIVED: projected gradient 10⁻¹⁵), but it is a saddle with 114 (R = 1) to 147 (R = 0.5) unstable directions out of 240, even at R = 0.5 where Ward proved the continuum Hopf map is stable (stable iff R ≤ √2, CITED). Small-step gradient flow from the Hopf map unwinds it to the uniform state (E → 0, Hopf alignment A → 0) on the 24-cell, 600-cell, 600- and 1440-point symmetric orbits and the 600-point random set, at every R tried (0.5, 1, 2). **First sign of a crossover at the finest symmetric set:** on the 7200-point orbit set at R = 0.5, the knot was still there after the full 30 000 flow steps (A = 0.987), with its energy down from 402.4 to 268.3 and the run **not converged** (UNVERIFIED whether it is a true local minimum or a slow unwinding; R = 1 and the 9600-point random set were still running at write-up).
   **So, in this model, a lattice coarse enough to give strong crystal steps is too coarse to hold the knot at all.** Where the knot may first survive (N ≈ 7200, spacing ≈ 0.14 R), the crystal's orientation preference is already below about 1 % of the knot energy. The steps found in (2) are steps of a *frozen-shape* knot, not of a knot the lattice can actually keep.

## What was simulated

| Item | Choice | Label |
|---|---|---|
| Space | unit-radius 3-sphere S³ (compactified R³ is S³; Ward works on S³ of radius R) | CITED (Wikipedia Hopf fibration; Ward hep-th/9811176) |
| Crystals | 24-cell (24 vertices, 96 edges, 96 triangles); 600-cell (120 vertices, 720 edges, 1200 triangles, edge 1/φ = 0.618034) — counts reproduced exactly | CITED (Wikipedia 24-cell, 600-cell, fetched 2026-12-05); DERIVED check |
| Refinement controls | (a) uniform random points, N = 600, 2400, 9600, edges/triangles from the spherical Delaunay triangulation (convex hull in R⁴); (b) point sets with exact right-2I symmetry {a·p·b : a ∈ G_L, b ∈ 2I}, N = 600 (G_L = C₁₀), 1440 (G_L = 2T), 7200 (G_L = 2I), generic p fixed once | ASSUMED |
| Field | unit 3-vector n at each vertex q (unit quaternion) | ASSUMED |
| Knot | Hopf map n = q m q* (Wikipedia: ω ↦ ω k ω*), axis m ∈ S² | CITED |
| Energy | E₂ = w₂ Σ_edges (1 − n_i·n_j), E₄ = w₄ Σ_triangles (n_i·(n_j×n_k))², the lattice version of Ward's Skyrme–Faddeev energy with c₂ = c₄ = 1 | ASSUMED discretisation |
| Normalisation | w₂, w₄ set so the exact Hopf map gives Ward's continuum values ∫E₂ = 16π²R, ∫E₄ = 16π²/R (from E₂ = 8/R², E₄ = 8/R⁴ density, CITED) | ASSUMED calibration (not a fit to any result) |
| Radius scan | R = 0.5, 1, √2, 2, 3 (Ward: Hopf map unstable iff R > √2) | scan, not tuned |
| Orienting field | E_H = −H ê·m_est with m_est = (1/N) Σ R(q_i)ᵀ n_i (equals m for the Hopf map); ê rotates once around and back | ASSUMED generic torque |
| Q proxy | Hopf alignment A = |m_est| (1 for the Hopf map, 0 for a uniform field) | UNVERIFIED as a charge measurement |

A spatial rotation of S³ is q ↦ a q b; for the Hopf map this gives a q b m b̄ q̄ ā, i.e. a global rotation of n (energy-neutral) times a new axis m' = b m b̄. So the knot's orientation relative to the crystal is a point m on an ordinary sphere S² (DERIVED). That is the space the landscape lives on.

## Discrete Hopf fibrations (check against the cited geometry)

With m on a symmetry axis, the Hopf map sends the crystal's vertices to a few points of S², and each fibre is a great-circle ring of vertices (DERIVED, matching CITED):

| Crystal | m on 2-fold axis | m on 3-fold axis | m on 5-fold axis |
|---|---|---|---|
| 24-cell | 6 rings of 4 | **4 hexagons** (CITED: 4 hexagons) | — |
| 600-cell | 30 rings of 4 | 20 hexagons | **12 decagons** (CITED: 12 decagons) |

## 1. Orientation landscape of the rigid Hopf knot (R = 1)

**DERIVED (exact):** if the vertex set and edge set are invariant under right multiplication by a group whose rotations act irreducibly on R³ (2T, 2O, 2I), then E₂(m) = const − mᵀMm with M invariant, so M ∝ 1 (Schur) and **E₂ is exactly flat**. Numerically E₂ ranges over 1×10⁻¹³ on both polytopes. All orientation preference comes from E₄, a degree-6 polynomial in m.

| Lattice | N | E(min) | saddle | E(max) | depth dE | dE / E | harmonic content | minima |
|---|---|---|---|---|---|---|---|---|
| 24-cell | 24 | 211.315 (3-fold) | — | 518.374 (coord. axis) | 306.8 | 97 % | l = 4 (83), l = 6 (9.8), rest < 0.04 | 8, all on 3-fold axes |
| 600-cell | 120 | 313.8095 (3-fold) | 314.6923 (2-fold) | 319.4593 (5-fold) | 5.65 | 1.8 % | **pure l = 6** (1.5; rest < 2×10⁻⁴) | 20, all on 3-fold axes |
| random Delaunay | 600 | | | | | 3.4 % | l = 2 dominant (disorder) | irregular |
| random Delaunay | 2400 | | | | | 1.9 % | l = 2 dominant | irregular |
| random Delaunay | 9600 | | | | | 1.0 % | l = 2 dominant | irregular |
| continuum S³ | ∞ | | | | 0 | 0 | flat (SO(4) symmetry) | none |

(Units: Ward's, c₂ = c₄ = 1; the continuum Hopf map has E = 16π²(R + 1/R) = 315.83 at R = 1, CITED.)

- **600-cell barrier** between neighbouring minima (3-fold → 2-fold saddle → 3-fold): **0.883** = 0.28 % of the knot energy (DERIVED). Neighbouring minima are 41.81° apart (DERIVED).
- **A twist on Dan's picture:** the favoured orientation is where the knot's fibres run through the crystal's vertices as **hexagonal rings** (the 24-cell's minimum is exactly its cited 4-hexagon Hopf fibration). On the 600-cell, the famous 12-decagon fibration (5-fold axis) is the **worst** orientation, the energy maximum.
- **Exactly symmetric refinements** (right-2I-symmetric point sets, symmetrised Delaunay graph; stage `landscape_orb`): E₂ flat to 10⁻¹³ and the landscape is again pure l = 6, as symmetry requires, but the depth falls from 1.8 % (600-cell, N = 120) to 0.45 % (N = 600) and 0.57 % (N = 1440); the N = 7200 symmetric landscape was still running at write-up. **Which axes win is not universal:** the N = 600 set prefers the 5-fold axes (E = 314.91 vs 316.11 at 2-fold, 316.33 at 3-fold), the N = 1440 set prefers the 3-fold axes again (315.18 vs 315.46 and 316.99). The favoured orientations are fixed by the crystal's symmetry *group*, but which family of axes is lowest depends on the crystal's details (DERIVED).

## 2. Does reorientation go in steps? (rigid knot, rotating field)

ASSUMED rigid-knot model: the knot keeps the exact Hopf shape and only its axis m moves, in E(m) − H m·ê(θ), with ê turning once round (θ: 0 → 360°) and back, quasi-statically (local minimum tracked at each 2° step). H is scanned in units of the landscape depth dE (no tuning).

| Lattice | H/dE | jumps (excluding initial settle) | jump size | hysteresis |
|---|---|---|---|---|
| 24-cell | 0.3 | 0 | — knot stays pinned, never follows | — |
| 24-cell | 1 | 3 forward + 3 back | 63–66° | forward jumps at field 97°, 187°, 278°; back at 263°, 173°, 82° |
| 24-cell | 3 | 3 + 3 | 60° | same pattern |
| 24-cell | 30 | 0 | smooth, lag ≤ 3.4° | none |
| 600-cell | 0.3 | 0 | pinned | — |
| 600-cell | 1 | 1 + 1 | **41.4°** (= neighbouring 3-fold axes, 41.81°) | forward at 231°, back at 129° |
| 600-cell | 3 | 5 forward + 6 back | 14–53° | ≈ 35° of field angle |
| 600-cell | 30 | 0 | smooth, lag ≤ 4.8° | none |
| random 2400 | 1 | irregular sticks and slips | — | yes (disorder pinning) |
| random 2400 | 3, 30 | 0 | smooth | none |

**DERIVED (model):** stepwise, hysteretic reorientation happens whenever the orienting torque is comparable to the crystal's barrier (H ~ dE). With H ≫ dE the knot turns smoothly. Since dE → 0 under refinement (section 1), for any fixed physical H **the steps disappear as the crystal is refined** toward a smooth S³.

## 3. Is Q = 1 stable on a crystalline S³? (honest negative)

**Hessian at the exact Hopf map** (3-fold orientation, a stationary point by symmetry; Riemannian Hessian on (S²)^N by finite differences of the analytic gradient, gradient checked to 10⁻¹⁰ relative):

| Lattice | R = 0.5 | R = 1 | R = √2 | R = 2 | R = 3 |
|---|---|---|---|---|---|
| 24-cell (48 dof) | 13 unstable | 13 | 13 | 17 | 17 |
| 600-cell (240 dof) | 147 unstable | 114 | 53 | 20 | 15 |

(3 exact zero modes each = global rotation of n, as expected.) Continuum (Ward, CITED): **0** unstable directions for R ≤ √2. The lattice adds a large number of unstable directions, most of them at small R where the 4th-order term dominates — the opposite of the continuum, where the 4th-order term is what stabilises the knot.

**Small-step gradient flow** (no spin rotated by more than 0.01 rad per step, start = Hopf map + 0.1 % noise):

| Lattice | N | R = 0.5 | R = 1 | R = 2 |
|---|---|---|---|---|
| 24-cell | 24 | unwound (E 185.8 → 0, A → 0) | unwound | unwound |
| 600-cell | 120 | unwound (E 390.7 → 0) | unwound | unwound |
| symmetric orbit (hull graph) | 600 | unwound | unwound | unwound |
| random Delaunay | 600 | unwound | unwound | unwound |
| symmetric orbit (hull graph) | 1440 | unwound | unwound | — |
| random Delaunay | 2400 | unwound (A = 0.020) | unwound (A = 0.021) | — |
| symmetric orbit (hull graph) | 7200 | **knot kept so far**: A = 0.987, E 402.4 → 268.3, not converged at 30 000 steps | still running | — |
| random Delaunay | 9600 | still running | still running | — |

"Unwound" = final energy 0.000 and A < 0.03: the knot is gone and n is uniform.

The N = 7200 survivor's energy, 268.3, is above the proven Hopf-number bound K·Q^{3/4} = 168.6 (DERIVED from Ward's quoted constant C = 1/(8√2 π⁴ 3^{3/4}), CITED, proven for R³) but below Ward's conjectured bound 32π² = 315.8. So either the lattice energy undercounts or the knot is partly unwinding (UNVERIFIED).

**Why (DERIVED estimate):** the Hopf map turns n by twice the S³ angle, so between neighbouring vertices n turns by 72° on the 600-cell and 120° on the 24-cell (mean-spacing estimate: 37° at N = 600, 23° at N = 2400, 15° at N = 9600). A lattice texture whose neighbours differ by tens of degrees does not carry a protected Hopf number: there is no energy barrier separating it from the uniform state. The continuum protection (Vakulenko–Kapitanski bound E ≥ K Q^{3/4}, CITED via Ward) needs a smooth field.

## Verdict

| Question | Answer | Label |
|---|---|---|
| Discrete favoured orientations on a crystalline S³? | Yes: 20 (600-cell) / 8 (24-cell) minima on the 3-fold axes, fixed by symmetry | DERIVED |
| Stepwise, hysteretic tilting? | Yes, for a rigid knot when torque ~ barrier; jumps = angle between neighbouring minima | DERIVED in ASSUMED rigid model |
| Survive refinement? | No: anisotropy → 0 (∝ N^−0.44 on random sets, exactly 0 in the continuum); steps vanish for fixed torque | DERIVED / FITTED |
| Is Q = 1 stable on the crystal? | No on every lattice up to N = 2400 (unstable saddle, unwinds, every R). First possible survival at N = 7200, R = 0.5 (not converged) | DERIVED (this discretisation); N = 7200 UNVERIFIED |
| Supports "knots locked to crystal nodes"? | **Not in this model.** Strong crystal locking and a surviving knot are mutually exclusive at these resolutions. | — |

Connection to PHY-83: PHY-83's flat-space knot released by a smooth tilt (pitchfork), not a fold. A crystal would turn that smooth tilt into steps only if the crystal's barrier is comparable to the driving torque — but then the knot is a few lattice spacings across and, here, falls apart.

## Caveats

- The lattice energy is one simple discretisation (unweighted edges and triangles). Area/volume-weighted (cotangent-type) versions could change the coarse-lattice stability numbers; the symmetry results (flat E₂, l = 6 landscape, minima on 3-fold axes) do not depend on the weights as long as they respect the crystal symmetry. UNVERIFIED for other discretisations.
- The rigid-knot ramp freezes the knot's shape; the full-field ramp (field_ramp stage) mostly shows the knot unwinding (600-cell, A drops to 0.01 at H = dE) or being held up by the orienting field itself (24-cell at H = 10 dE, A = 1.00), so it does not test locking cleanly.
- The orienting field is a generic torque, not derived from any physical coupling (ASSUMED).
- A is a proxy for Q (UNVERIFIED); a lattice Hopf invariant was not computed.
- The symmetric-orbit flows used the plain hull graph (before the symmetrisation fix); the orbit landscapes in the results file use the symmetrised graph.
- "Crystalline hypersphere" was implemented as a crystal **on** the 3-sphere of space. A crystal in an extra dimension, or a crystal in the internal (target) sphere, are different models not tested here.

## Sources fetched this session (2026-12-05)

- Wikipedia, *600-cell*: 120 vertices, 720 edges, 1200 faces, vertex coordinates, edge 1/φ ≈ 0.618, 12 decagons ×6 great polygons, H₄ order 14400, unit icosians.
- Wikipedia, *24-cell*: 24 vertices, 96 edges, 96 triangular faces, edge = radius, discrete Hopf fibration of 4 hexagons.
- Wikipedia, *Hopf fibration*: S³ → S², fibres are linked great circles, quaternion form ω ↦ ω k ω*, one-point compactification.
- R. S. Ward, *Hopf solitons on S³ and R³*, arXiv:hep-th/9811176: energy E = ∫(c₂ E₂ + c₄ E₄), Hopf map E₂ = 8/R², E₄ = 8/R⁴, E = 16π²(R + 1/R), unstable iff R > √2, Vakulenko–Kapitanski bound.

## Next steps

1. Finish the N = 7200 (R = 1) and N = 9600 flows (they were left running, writing to /tmp/hyper_s3/flow_orb7200_0.5,1.0.txt and flow_rand9600_0.5,1.0.txt), run them to convergence, and then measure Q stability at higher resolution (N ≳ 10⁴–10⁵) and with area-weighted lattice energy, to find the N where the knot first survives, and measure the crystal barrier at that N (the decisive number for Dan's idea).
2. A lattice Hopf invariant (preimage linking) instead of the A proxy.
3. Full-field ramps on a lattice where Q = 1 survives, with a physically motivated torque (e.g. the PHY-83 push).
4. Alternative "crystal" placements: crystal in the target sphere (anisotropy in n), or in an extra dimension.

## Addendum (7:05 PM CST): final background runs

All three background runs finished; raw lines copied verbatim from /tmp/hyper_s3.

- Symmetric N=7200, R=0.5: E 402.442 -> 268.348 after 29,999 steps, alignment 0.987, Hopf-like local minimum kept. R=1.0: UNWOUND (E -> 0).
- Random N=9600: R=0.5 kept (E 308.307, alignment 0.993); R=1.0 kept (E 260.664, alignment 0.891).
- Symmetric N=7200 orientation landscape (R=1): relative anisotropy 1.009e-05 (vs 4.49e-03 at N=600, 5.73e-03 at N=1440); E4 range 0.0032 out of ~315.8.

Conclusion (DERIVED from these runs): the first lattices where the Q=1 knot survives (N=7200 symmetric at R=0.5, N=9600 random) have crystal orientation pull of order 1e-5 of the knot energy, about 500x weaker than on the coarse lattices that showed strong steps. In this discretization, crystal-locked stepwise tilting and a surviving knot do not coexist. Caveats from the main write-up still apply (equal-weight discretization, alignment stand-in for Q, unconverged flows).
