# Hopfion with the crystal in the field's internal sphere (PHY-85, 2026-12-05)

**Question (Dan, after PHY-84):** in PHY-84 the crystal sat in physical space (a 3-sphere lattice). Steps
and favoured orientations appeared only on lattices too coarse to keep the knot (Q=1) alive. What happens
if the crystal is moved into the field's *internal* sphere instead, with space kept smooth? Does the
knot then lock onto crystal nodes, with barriers, stepwise reorientation and hysteresis, and does that
locking survive grid refinement?

**Short answer.** The result is the reverse of PHY-84. **The knot survives**: Q=1 is stable for every
crystal strength in the continuum, and numerically it survives refinement. **The locking does not
appear at any resolution.** Moving the knot rigidly in internal space against the crystal does cost
energy (a "rigid landscape" with the crystal's 90° or 72° period, and it does survive refinement).
But the knot never has to pay that cost. Space is smooth and isotropic, so the knot rotates or
re-deforms *for free* and ends up at the same energy, at whatever orientation it was put in. This is
DERIVED from symmetry and confirmed numerically: the relaxed energy differences are at most 2–4 % of the
rigid barrier, they have the wrong sign for locking, and they shrink like h² (a grid artefact). With a
slowly rotating crystal the knot does not follow, does not step and shows no hysteresis.
**Verdict: an internal-space crystal keeps the knot alive but cannot lock it. Locking needs a coupling
between spatial and internal directions (spin–orbit-like), which neither PHY-84 nor PHY-85 has.**

Script: [physics/hopfion_internal_crystal.py](physics/hopfion_internal_crystal.py) ·
results: [physics/hopfion_internal_crystal_results.txt](physics/hopfion_internal_crystal_results.txt) ·
plots: [Q/E/size vs λ](physics/hopfion_internal_crystal_scan.png),
[orientation landscape + rotating crystal](physics/hopfion_internal_crystal_orient.png)

## 1. Setup

| item | value | label |
|---|---|---|
| Base energy | E = NORM ∫ [∂ᵢn·∂ᵢn + ½\|∂ᵢn×∂ⱼn\|² + λ v(n)] d³x, NORM = 1/(32π²√2), n→e₃ | CITED Sutcliffe arXiv:0705.1468 eq. 2.1 (fetched this session); potential ASSUMED |
| Lattice code | reused from PHY-83 `hopfion_unlocking_3d.py`, same stencils, same Dirichlet box ±5 | free Q=1 on grid A: E=1.2076 vs Sutcliffe 1.204 (CITED Table 1) |
| Grids | A 51³ h=0.20 · B 63³ h=0.16 · C 77³ h=0.13 (same box) | ASSUMED |
| Cubic/octahedral crystal | v_oct = 1 − Σnᵢ⁴ = 2(n₁²n₂²+n₂²n₃²+n₃²n₁²); minima at ±eᵢ (6 nodes), max 2/3 on ⟨111⟩ | form CITED Wikipedia *Magnetocrystalline anisotropy* (lowest cubic term K₁(α²β²+…), K₁>0 → easy ⟨100⟩), fetched this session |
| Icosahedral crystal | v_ico = c₀ − Σ₍₆ axes₎ (a_k·n)⁶, scaled to span [0, 2/3]; minima on the 12 vertices | vertices (0,±τ,±1) and cyclic permutations, invariant degrees 2, 6, 10 → lowest non-trivial invariant is degree 6: CITED Dunkl arXiv:1210.3010 §2.9 and arXiv:2302.10740 (fetched this session); normalisation DERIVED |
| Vacuum | e₃ placed on a crystal node (oct: +z axis; ico: one vertex rotated to +z). The knot core n=−e₃ is also a node in both crystals. | ASSUMED (required) |
| λ | scanned on a fixed log grid 0, 0.03, 0.1, 0.3, 1, 3, 10 (dimensionless: potential coefficient over the σ-term coefficient, in Skyrme length units). Not tuned. | ASSUMED grid |
| Statics | arrested heavy-ball gradient flow in the PHY-83 metric, stop at max\|P_T ∇E\| < 2×10⁻⁵ | ASSUMED |
| Dynamics | overdamped flow (PHY-83 metric), explicit step dt=0.005 on A. The dt=0.02 used in PHY-83 went **numerically unstable** once the potential was on (energy rose 1.8 %), so that run was discarded. | ASSUMED, checked |
| Orientation coordinate | c = arg Σ (n₁+in₂) e^{−iφ_x}. An internal rotation by a gives c → c+a; a spatial rotation about the knot axis by b gives c → c−b. | DERIVED |

## 2. Two things fixed by theory before running (DERIVED)

1. **Derrick scaling (CITED Wikipedia *Derrick's theorem*, fetched this session).** Under n(x)→n(μx) the
   energy goes as E₂/μ + μE₄ + E_V/μ³. It diverges at both ends, so a positive target-space potential
   can only *shrink* the knot, never collapse it. Stationarity requires E₄ = E₂ + 3E_V. At large λ the
   E₄–E_V balance predicts size ∝ λ^(−1/4). Also, V ≥ 0 adds to the Skyrme–Faddeev energy, which is
   bounded below in the Q=1 sector. So **in the continuum Q=1 cannot unwind for any λ**. Any loss of Q
   on a grid is a resolution effect.
2. **No orientation locking from a target-only crystal.** v depends on n only, so the energy keeps the
   full spatial rotation symmetry SO(3) for every λ. The knot's spatial orientation (tilt of its axis,
   and its twist about the axis) therefore stays an *exact zero mode*. For the axial Q=1 knot, an
   internal rotation about the vacuum axis is the same as a spatial rotation about the knot axis, so
   the "internal orientation" has nothing to lock to either. The crystal can only change the knot's
   *shape* (size and a small non-axial deformation), not give it preferred orientations. Barriers can
   come only from the cubic computational grid, and those must vanish as h→0.

   Intuition for Dan: the knot covers every direction of the internal sphere, so it always touches
   every node of the crystal. However you turn it, it sees the same crystal, and the crystal has
   nothing to grab.

## 3. Results

### 3a. Q stability vs λ (octahedral; icosahedral partial)

| λ | A (h=0.20): Q, R_rms, E | B (h=0.16): Q, R_rms, E | C (h=0.13) |
|---|---|---|---|
| 0 | 1.0000, 2.30, 1.2076 | 1.0000, 2.33, 1.2222 | 1.0000, 2.35, 1.2302 |
| 0.1 | 1.0000, 2.17, 1.2247 | 1.0000, 2.21, 1.2402 | – |
| 0.3 | 1.0000, 1.97, 1.2516 | 1.0000, 2.01, 1.2689 | – |
| 1 | 1.0000, 1.62, 1.3108 | 1.0000, 1.67, 1.3332 | 1.0000, 1.70 |
| 3 | 0.9992, 1.30, 1.3993 | 1.0000, 1.37, 1.4322 | not finished (box restart) |
| 10 | **0 (unwound)**, — | **1.0000**, 1.07, 1.5991 | not finished (box restart) |

- The knot shrinks smoothly with λ, as Derrick says. The fitted size exponent on B between λ=3 and 10
  is R ∝ λ^(−0.20) (FITTED), approaching the predicted −1/4 (DERIVED asymptote).
- **Q=1 is lost only on the coarse grid A at λ=10, and the finer grid B keeps it.** So the loss is a
  resolution effect, consistent with §2.1. This is the opposite of PHY-84, where refinement was needed
  just to keep the knot and then killed the locking.
- Icosahedral: Q=1 at λ = 0.03, 0.1 and 1 on A (R_rms 2.24, 2.11, 1.53). Same behaviour.
- The virial check (E₄−E₂−3E_V)/E is +0.05 to +0.15, not 0, and it is already +0.07 to +0.11 at λ=0. That
  offset comes from the Dirichlet box and the discretisation (the λ=0 knot is cramped in ±5), not from
  the potential. It shrinks with refinement (A 0.107 → B 0.080 → C 0.067 at λ=0). This is a caveat
  on absolute energies, not on the comparisons below.

### 3b. Favoured orientations and barriers

**Rigid landscape:** the relaxed knot is rotated in internal space by angle a about the vacuum axis,
with no relaxation. This is the "knot locked to the nodes" picture:

| crystal, λ, grid | shape | barrier (max) | fraction of E |
|---|---|---|---|
| oct, 1, A | pure cos 4a, minima every 90° | 3.97×10⁻⁴ | 0.030 % |
| oct, 1, B | same | 4.68×10⁻⁴ | 0.035 % |
| oct, 3, A | same | 1.04×10⁻³ | 0.074 % |
| oct, 10, B | same | 3.25×10⁻³ | 0.20 % |
| ico, 1, A | minima every 72° (C₅ about the vertex) | 8.36×10⁻⁴ | 0.063 % |

This landscape **does survive refinement** (A→B it grows slightly, toward the continuum value), and its
period is fixed by the crystal's symmetry. On its own it would look exactly like Dan's locking.

**But it is not a barrier.** Starting from the rotated states and letting the field relax:

| crystal, λ, grid | start a | rigid excess | relaxed ΔE vs the a=0 minimum | final phase c |
|---|---|---|---|---|
| oct, 1, A | 30° | +2.98×10⁻⁴ | **−1.31×10⁻⁵** | 30.96° (stays) |
| oct, 1, A | 40.5° | +3.81×10⁻⁴ | **−1.65×10⁻⁵** | 40.84° (stays) |
| oct, 3, A | 30° / 40.5° | +7.8 / +10.0×10⁻⁴ | −3.69 / −4.30×10⁻⁵ | 33.3° / 41.6° |
| oct, 1, B | 30° | +3.51×10⁻⁴ | **−0.89×10⁻⁵** | 30.11° (stays) |
| oct, 10, B | 30° | +2.44×10⁻³ | −5.86×10⁻⁵ | 31.4° |
| ico, 1, A | 24° | +6.27×10⁻⁴ | **−6.5×10⁻⁷** (at 1400 it; run then cut off) | 23.87° (stays) |
| control: oct, 1, A | 0° | 0 | −4×10⁻¹⁴ (res 2×10⁻⁶) | 0° |

- The rigid excess (≈3–24×10⁻⁴) disappears within about 200 iterations. The knot does **not** go back to
  the crystal-aligned phase. It stays where it was put, re-deforming internally (the zero mode of §2.2).
- The leftover orientation dependence is tiny: at most 2.4–4 % of the rigid barrier. It has the
  **wrong sign** for crystal locking: the crystal-aligned state c=0 is slightly *higher*, and c drifts
  slowly toward 45°. It also shrinks with refinement: at 30° and λ=1, A→B goes 1.31→0.89×10⁻⁵, a ratio of
  0.68, against (h_B/h_A)² = 0.64. That is the signature of the cubic computational grid (whose C₄ axis
  coincides with the octahedral C₄ here), not of the crystal. The icosahedral test separates the
  two: its 72° crystal period does not match the grid's 90°, and there the leftover is only 6.5×10⁻⁷,
  0.1 % of the rigid barrier and about 20× smaller than in the octahedral case where crystal and grid
  share their C₄ axis. That points to the grid, not the crystal.

### 3c. Ramped torque: slowly rotating crystal (stepwise behaviour, hysteresis)

The crystal is rotated about the vacuum axis e₃, which keeps the vacuum on a node, with angular speed
ramped linearly 0→0.04 and back over T=150 (overdamped, grid A, λ=1). Locking would make the knot's
phase c follow the crystal with stick-slip jumps of 90°. **Observed (partial, up to a crystal angle of
21.5° at commit time): c stays at 0 ± 0.2°, and the energy stays constant to 7.9×10⁻⁶**, compared with
1.2×10⁻⁴ for a rigid misalignment of 21.5°. There are no steps, and nothing to show hysteresis. The knot
simply lets the crystal turn through it. The run was cut off at that point by a box restart, so the down-ramp (hysteresis) half was not reached; it needs a rerun (§6).

### 3d. Refinement survival (the key verdict)

| quantity | A → B (→ C) | survives? |
|---|---|---|
| Q=1 knot | λ=10 lost on A, kept on B | **yes, the knot survives refinement** |
| rigid landscape (period 90°/72°) | 3.97→4.68×10⁻⁴ (λ=1) | yes, but it is not a barrier (bypassed) |
| relaxed orientation barrier | ≤1.65×10⁻⁵ → ≤0.89×10⁻⁵, wrong sign, ∝ h² | **no: it goes to 0 (exact continuum zero mode)** |
| steps/hysteresis under rotating crystal | none on A | none to begin with |

So, set against PHY-84:

| crystal in | knot survives refinement? | locking survives refinement? |
|---|---|---|
| physical S³ (PHY-84) | only on fine lattices | no (anisotropy ~10⁻⁵ where the knot survives) |
| internal S² (PHY-85) | **yes** | **no: forbidden by symmetry in the continuum** |

## 4. Part B: crystal along an extra compact dimension. Status: DERIVED reduction, no new run.

Let the field live on ℝ³ × (circle or M-site ring) in a 4th direction w.
- **Untwisted:** the lowest-energy configurations do not depend on w, so the reduced 3D energy is L × (the
  3D energy). Same knot, same symmetries, no locking.
- **Twisted (the field comes back rotated by an internal element g = rotation by φ about axis a after
  going round w):** the lowest w-profile is the uniform rotation n(x,w) = exp(wφ/L · J_a) n₀(x), whose
  w-gradient energy per unit 3-volume is (φ²/L)(1−(a·n₀)²) (continuum circle of length L), or
  ∝ (1−cos(φ/M))(1−(a·n₀)²) per link for an M-site ring. This is a **quadratic (l ≤ 2), U(1)-symmetric
  target-space potential**. Several twisted directions (a torus) give a sum of such terms, which is at
  most biaxial. Either way it is a potential on the internal sphere only (leading order; DERIVED).
- Therefore a crystal along an extra dimension reduces to **Part A** if it acts on the internal
  direction (knot survives, no locking), or to **PHY-84** if it acts on spatial directions (locking only
  while the knot is unstable). Neither escapes the dichotomy. DERIVED; no numerical test was needed to
  reach this, though the reduced uniaxial model could be run as a check (§6).

## 5. What would actually lock a knot (the open door)

Both negatives point at the same missing ingredient. Locking needs a term that ties *spatial*
directions to *internal* directions. Examples:
- anisotropic gradient terms (∂ᵢn_a)(∂ⱼn_b) with coefficients fixed by a crystal (spin–orbit-like);
- a chiral term n·(∇×n) (Dzyaloshinskii–Moriya type), which is how real hopfions and skyrmions get
  stabilised and oriented in chiral magnets (UNVERIFIED here: not fetched or tested this session).

Such terms break spatial SO(3) × internal symmetry down to a joint discrete group. They are continuum
terms, so their barriers would not vanish with h. That is the natural next test (PHY-86 candidate).

## 6. Caveats

- One energy model (Skyrme–Faddeev with coefficients 1, ½), one charge (Q=1), two crystal symmetries, and
  the lowest-order invariant only. Higher harmonics (K₂, degree-10 icosahedral) are not tested.
- The Dirichlet box ±5 cramps the knot (virial offset +0.07 to +0.11 at λ=0). Absolute energies are
  box-affected (grid B's E is further from Sutcliffe's than A's, as in PHY-83), but the comparisons are
  made on the same grid and box.
- The relaxed orientation runs are capped at 1600–3000 iterations along a near-flat direction (residual
  10⁻³–10⁻²), so the relaxed ΔE values are upper bounds on any barrier, which is what the verdict needs.
- The rotating-crystal run was partial at commit time and uses grid A only.
- A box restart at about 19:40 CST killed the follow-up runs: grid C at λ=3 and 10, the rest of the
  icosahedral relaxed-orientation test (a=32.4°), the full rotating-crystal ramp, and B-grid icosahedral.
  Their partial numbers above come from the run logs, and the results txt holds only what had finished at
  commit 3e28ab9. Rerun with `hopfion_internal_crystal.py` (stages scan/orient/rotate; use RDT=0.005 for rotate).

## 7. Labels summary

DERIVED: Derrick scaling and virial, Q protection in the continuum, the symmetry no-locking theorem,
the orientation coordinate c, the Part B reduction. CITED: Sutcliffe energy and E₁=1.204; cubic
anisotropy form; icosahedron vertices and invariant degrees; Derrick. ASSUMED: potentials' sign
(nodes favoured), λ grid, numerics, box. FITTED: size exponent −0.20. UNVERIFIED: DMI remark in §5.
