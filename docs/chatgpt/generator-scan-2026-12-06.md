# Is the 12–17% residual a convention bug in L_z + λ I_z? (PHY-102, 2026-12-06, PRELIMINARY)

Script [`physics/generator_scan.py`](physics/generator_scan.py), results [`physics/generator_scan_results.txt`](physics/generator_scan_results.txt).
Post-processing only, on the saved relaxed minimisers (κ = 0.5, M = 1, grids A/B/C; also κ = 0, 0.25, 0.75 where saved) and on the unrelaxed A_{1,1} ansatz as a control. No paper edit.

**Question (one).** Claude's review suggested the 12–17% residual of the diagonal generator (PHY-93, PHY-100 erratum) may be a convention bug, because the invariant combination for a Q = 1 axial knot depends on the winding weights. Scan G(λ) = L_z + λ I_z over λ ∈ [−2, 2] and report λ_min, the residual floor, and whether it shrinks with the grid.

## Verdict (PRELIMINARY)

**Something else: a Dirichlet-cube / tail artefact. Not a convention bug, and not a failure of axisymmetry of the knot.**
- λ_min is **+0.991 (A), +0.994 (B), +0.996 (C)** for the relaxed κ = 0.5 knot, on the full box — already at the expected value +1, not at −1, 2, or any other winding weight. The floor at λ_min is the same as at λ = +1 to three digits. λ = −1 is the *worst* point (residual ≈ 1).
- The 17% full-box floor **does not go to 0** and **does not shrink with h** (r_L = 0.171, 0.174, 0.176 on A, B, C). About 90% of ||(L_z+I_z)n|| lives at r > 3.5, in the Zeeman tail against the cube faces.
- **Inside the knot (r < 2.5, size R ≈ 2.2)** the same residual shrinks roughly as h²: r_L = 4.2%, 2.8%, 1.9% on A, B, C, and λ_min → 1 (0.988, 0.992, 0.995). That is the behaviour of a smooth axisymmetric field plus finite-difference error, not a wrong λ or a missing winding.
- So earlier results that used λ = +1 (PHY-99 kinematics, PHY-100 inertia and J-weights, PHY-101 bound) **do not need re-deriving.** The 12–17% figures were inflated by the box tail and should not be read as a 12–17% error in the knot's symmetry.

## Definitions (DERIVED)

- **L_z n = (y ∂_x − x ∂_y)n**, the generator of a right-hand active spatial rotation: n'(x) = n(R_z(−α)x). Same operator as PHY-93 and PHY-100.
- **I_z n = ê₃ × n**, the generator of a right-hand isospin rotation about the vacuum axis e₃. Same as PHY-93/100.
- **G(λ) = L_z + λ I_z.** For the A_{1,1} ansatz (Sutcliffe arXiv:0705.1468, W ∝ (x+iy)×(z-even profile), Hopf charge Q = mn with (m,n) = (1,1)), a spatial rotation by α is cancelled by an isospin rotation by +α (CITED Krusch–Speight hep-th/0503067, and the ansatz phase). Expected λ = +1.
- **Norm (amplitude, not squared), volume-weighted L2:** ||F|| = √(Σ_{a,x} F_a(x)² ΔV).
  Primary residual r(λ) = ||G(λ)n|| / (||L_z n|| + ||I_z n||). Also r_L(λ) = ||G(λ)n|| / ||L_z n||, which is the 17% figure of PHY-93 at λ = +1.
- Derivatives: central differences with periodic wrap (as PHY-93/100). A one-sided-edge variant gave the same numbers to the reported precision.
- λ_min is the exact minimiser of ||G||², λ = −⟨L,I⟩/⟨I,I⟩, checked on a fine λ grid around that value.

## Numbers (DERIVED, PRELIMINARY)

Full box, relaxed κ = 0.5 (the 17% number):

| grid | h | λ_min | r(λ_min) | r(λ=+1) | r(λ=−1) | r_L(λ=+1) | ||I||/||L|| |
|---|---|---|---|---|---|---|---|
| A | 0.20 | +0.9912 | 0.0855 | 0.0856 | 0.996 | 0.1707 | 0.994 |
| B | 0.16 | +0.9941 | 0.0876 | 0.0876 | 0.996 | 0.1744 | 0.991 |
| C | 0.13 | +0.9958 | 0.0886 | 0.0886 | 0.996 | 0.1762 | 0.989 |

κ = 0, grid A: λ_min = +0.990, r_L(+1) = 0.137. So the full-box floor is already there without DMI (the mass term and the cube are enough). It grows with κ (0.148 at 0.25, 0.210 at 0.75, grid A) as the knot and its tail get larger.

Inside the knot, λ = +1:

| case | r_L (r < 2.5) | λ_min (r < 2.5) | r_L (full box) |
|---|---|---|---|
| κ = 0.5 A | 0.0418 | +0.9876 | 0.1707 |
| κ = 0.5 B | 0.0280 | +0.9921 | 0.1744 |
| κ = 0.5 C | 0.0194 | +0.9948 | 0.1762 |
| κ = 0 A | 0.0482 | +0.9870 | 0.1374 |
| unrelaxed ansatz A / B / C, r < 2.0 (inside the profile kink) | 0.0507 / 0.0323 / 0.0213 | 0.971 / 0.981 / 0.987 | — |

The ansatz residual on the full grid is concentrated at the linear-profile kink r = L = 2.3 and also shrinks with h (r_L = 0.204, 0.175, 0.152). That is a control: even a continuum-axisymmetric field has a nonzero FD residual, which falls as the grid is refined.

Kinetic-energy amplitude (the PHY-100 inner product, √I(G,G)/√I(L,L) at λ = +1): full box 0.122, 0.120, 0.120 on A, B, C (the "12%", does not shrink); inside r < 2.5: 0.0505, 0.0325, 0.0217 (shrinks like the L2 number).

Sanity: I about e₁ or e₂ does not cancel L_z (best r ≈ 0.13–0.22, λ ≈ 0). Sampled r(λ) on [−2, 2] has a single minimum at λ ≈ +1 and a maximum at λ = −1.

## Why the full-box floor sits at the boundary

The box is a cube with Dirichlet n = e₃ on the faces. A cube is not invariant under continuous rotations about z, and the Zeeman tail of the relaxed knot reaches those faces (n is not yet e₃ in a neighbourhood of the boundary). So (L_z + I_z)n cannot vanish there, and this contribution dominates the global L2 and kinetic norms. Masking the outer 20% of the box already cuts r_L from 0.17 to 0.07; cutting at the knot radius r = 2.5 cuts it to the shrinking 2–4% above. Switching from periodic-wrap to one-sided face derivatives did not change the numbers: the dirty layer is thicker than one cell.

This is consistent with PHY-99: the *finite* C₂ and C₄ rotations (lattice-exact) leave the saved fields invariant to ~10⁻¹⁶. The knot is axisymmetric as far as the grid's own symmetry allows. The continuum generators are just a bad probe of that fact once the cube tail is included.

λ_min on the full box inches toward +1 with refinement (0.991 → 0.996) but the floor does not fall, because the tail artefact is not a finite-difference error in the knot.

## Earlier results

No re-derivation is required.
- **PHY-99:** the residual symmetry is still the (α, α) diagonal rotation. Loop parities and the FR argument are unchanged.
- **PHY-100 / PHY-101:** inertias and the rotor spectrum used λ = +1, which is the correct combination. The 12% kinetic residual was the box tail in a different norm, not a 12% error on the knot; the physical inertia is dominated by the core, where the residual is a few percent and shrinking. A small tail contamination of the full-box inertia integrals is a caveat, not a reason to redo the spectrum or the e* bound.

## Caveats

- "Inside the knot" is a radial cut at 2.5 (near the measured rms size 2.2), not a sharp topological boundary.
- I did not rerun relaxation in a spherical domain, which would be the clean numerical test that the tail artefact vanishes.
- I did not recompute the PHY-100 inertia with a radial mask; the possible shift is unmeasured (UNVERIFIED).
- Grids A/B/C share the same box size (~±5), so this is not a test of residual vs box size.

Labels: CITED: KS winding for A_{1,1}; Sutcliffe ansatz. DERIVED: scan, floors, radial split, grid trend. ASSUMED: none beyond the saved fields and the generator conventions stated above. FITTED: none. UNVERIFIED: residual in a spherical box, size of the inertia-tail shift. No outreach.
