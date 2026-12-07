# Does a translating Q=1 hopfion make an emergent electric field that separates charge? (PHY-107, 2026-12-06, PRELIMINARY)

**One question.** Move the saved relaxed minimiser (κ=0.5, M=1; κ=0, M=1 control) rigidly along z and along x, compute the emergent electrodynamic E-field, and say whether it separates *charge*, *spin*, or *nothing*. Script `physics/moving_knot_efield.py`, output `physics/moving_knot_efield_results.txt`. Coarse grids A (h=0.2) and C (h=0.13, κ=0.5 only). Labels: DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED. No paper edit.

## Source (CITED, fetched this session)
Schulz et al., Nature Phys. 8, 301 (2012), arXiv:1202.1176, eq. (1): **B^e_i = (ħ/2) ε_ijk n·(∂_j n×∂_k n), E^e_i = ħ n·(∂_i n×∂_t n)**; a majority spin carries emergent charge q^e = −½, a minority spin +½; one skyrmion carries flux ∫B^e·dσ = −4πħ; a drifting texture gives **E^e = −v_d × B^e**. (The task text quoted ħ/2 and ħ/4; that is a factor-2 convention. I used the source's, ħ=1; every number scales trivially.) Rigid translation n(x−vt), i.e. ∂_t n = −(v·∇)n, is ASSUMED (first pass, no back-reaction, no drag, no relaxation). Lengths are Sutcliffe model units; **E values are per unit v** (E ∝ v exactly for rigid motion). Mapping the model length to a physical length is UNVERIFIED, so no SI voltages are quoted.

## Verdict (PRELIMINARY)
A moving knot makes a real, sizeable but **neutral, local** emergent E-field. It separates **spin**, not electric charge: the field has opposite sign for ↑ and ↓ conduction electrons (q^e=±½), but both carry the same real electric charge, so a spin-balanced electron population feels zero net emergent force and no real charge separation appears. Real charge separation needs a spin-polarised carrier population (a Hall-type voltage ∝ polarisation; ASSUMED standard picture, not computed here). Opposite *spinless* test charges (e.g. ions) have q^e=0 and feel nothing. The net integrals over the whole knot (monopole, uniform ∫E, dipole) vanish within the coarse-grid noise, so it is no static-electricity source in the sense of a net charge or net dipole. The only non-zero results are local patterns (below).

## Results (DERIVED from the results file; per unit v, ħ=1)
**B^e of the static knot.** max|B|=8.5 (A, κ=0.5), 8.1 (C), 10.8 (A, κ=0). Disc flux of B_z at z=0: R=1: +10.5 (A), +11.4 (C) → crosses zero near R≈3 and the whole plane is ≈0 (−1.2 A, −0.45 C; closed linked field lines). Compare one skyrmion quantum 4π=12.6: the core disc carries ≈0.83–0.91 of it. ∇·B is not exactly zero on the coarse grid: relative 9.5% (A), 3.2% (C), 15% (κ=0 A), a discretisation error.

**E = −v×B check.** With the same derivative operator it holds identically (rel err 0). An independent check with ∂_t n from a cubic-interpolated shifted field agrees with the analytic ∂_t n to 2.4%/4.7% (A, v∥z / v∥x), 0.9%/1.7% (C), 3.2%/6.4% (κ=0 A). So the code implements the cited formula.

**Net quantities (all conditionally convergent: B decays like a dipole, so integrals depend on the cut-off, grid and box):**
- ∫B d³x over the whole box: −1.7 (A), −0.7 (C), −2.0 (κ=0 A), vs ∫|B| ≈ 93–113, i.e. ≲2%. Hence ∫E d³x = −v×∫B is ≲2% of ∫|E| (≈77–90): **no net uniform emergent field**.
- Emergent charge density ρ_e=∇·E = v·(∇×B): total ∫ρ_e (r<4.5) = +0.10 (A), +0.10 (C), −0.14 (κ=0); for v∥x it is 0.000. The core is negative and a shell compensates it: v∥z, r<3: −2.4 (A), −3.0 (C), −2.6 (κ=0); r<4: ≈0. **Monopole = 0.**
- Dipole of ρ_e (r<4.5): v∥z ≈0 (−0.005 A, −0.008 C, 0 κ=0); v∥x along y: +0.12 (A), −1.25 (C), +1.29 (κ=0 A) but −12.9/−16.2 at r<3, so it is cut-off-dependent and **consistent with 0 at the ±1 level**, not a stable dipole.

**Local pattern for v∥z (axis of the knot).** E is mostly radial (E_ρ<0 for v along +z): mean E_ρ at ρ=1: −4.1 (A, κ=0.5), −4.3 (C), −4.6 (κ=0); at ρ=2: −0.67/−0.80/−0.61; at ρ=3: ≈−0.03/−0.04/−0.04. ∫E_x over the x>0 half of r<4.5 = −22.2 (A), −24.2 (C), −20.7 (κ=0) (equal and opposite for x<0, so zero net). So for spin ↑ (q^e=+½) the force points toward the axis, for ↓ outward: a **radial spin-separation** pattern (the sign depends on n-orientation and ħ-sign convention of the source). Azimuthal part: circulation ∮E·dl at z=0 for κ=0.5: ρ=1: +2.87 (A), +1.90 (C); ρ=2: +1.05/+0.86; ρ=3: +0.12/+0.10; **for κ=0 it is exactly 0** (E purely radial). So the DMI-twisted knot also circulates the emergent field, a κ-dependent effect; A and C differ by ~50% in the core (the saved κ=0.5 fields are not fully converged, see PHY-103: A max gradient 2.7e-3; UNVERIFIED which is closer).

**Motive force along straight lines (∫E·dl, ×q^e=±½ per spin, |s|<4.5):**
- v∥z: lines along x, y, z through the centre give 0 (symmetry); offset lines ±0.65 to ±0.89 (x/y), 0 along z.
- v∥x: line along y through the centre: +7.7 (A, κ=0.5), +8.1 (C), +8.6 (κ=0): this equals v×∫B_z dy and is robust; it reverses sign at ~1 length unit transverse offset (−2.25 A, +2.1 C: not robust in sign), and lines along z give +8.1/+9.4 at offset 1.0 (A/C). So a spin-↑ electron crossing the knot perpendicular to its motion gets an emergent kick of order ħ v × 8 /L (L the model length), the ↓ electron gets the opposite sign.
- For comparison a skyrmion in a chiral magnet gives the same effect with flux 4π per length; here the hopfion has no net flux through a plane, so no *net* emergent EMF across the whole sample accumulates (whole-plane flux ≈ 0), only a core EMF.

## What would separate real charge
Only an imbalance of spin populations: net force on the carrier fluid ∝ (n↑−n↓) × ½E^e, all electrons pushed the same way, giving a Hall-like real voltage that is **also zero on average over the knot** (∫E≈0, monopole 0) except for the local ±core-versus-shell pattern. So a knot's translation produces spin accumulation/transverse spin currents rather than static electric charge; any real voltage would have to come from spin-polarised conduction plus a spin-dependent scattering profile, which this model does not contain.

## Honest negatives and limits
- Rigid translation only (ASSUMED); a real knot also deforms, radiates, and has relativistic/inertia corrections (PHY-103: M_translation ≈ E).
- Coarse grids (∇·B error 3–15%); integrals of B and E are cut-off-dependent because of the 1/r³ tails; "zero net" means within ±2% of ∫|E|, not exactly zero.
- Results are in model units with ħ=1; the 1202.1176 formulae are for conduction electrons adiabatically following the texture, an ASSUMED analogy for this field theory (nothing here says the Skyrme–Faddeev n is a magnetisation or that electrons couple to it).
- No physical-length mapping (UNVERIFIED), so no SI numbers.
- κ=0.5 minimisers A and C disagree by up to ~50% in the azimuthal circulation: treat that number as indicative.
