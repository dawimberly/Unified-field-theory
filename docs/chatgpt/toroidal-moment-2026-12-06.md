# Toroidal (anapole) moment of the hopfion's emergent current (PHY-92, 2026-12-06)

Script [`physics/toroidal_moment.py`](physics/toroidal_moment.py), results [`physics/toroidal_moment_results.txt`](physics/toroidal_moment_results.txt), sources
[`physics/toroidal_moment_inputs_2026-12-06.txt`](physics/toroidal_moment_inputs_2026-12-06.txt). Follows PHY-91 (db1bf63), same emergent field and identifications I1–I5 (all ASSUMED).

**Verdict: FAIL as an anchor (inconclusive for the scale), positive as a model prediction.** The knot has a **nonzero toroidal moment**, but **no measured electron anapole target exists**, so
it cannot fix L₀ or g. The system stays at 2 equations for 3 unknowns, and α does not emerge.

## Result 1: T is nonzero and nearly coherent (DERIVED, numerical)
Convention (SI form without 1/c; Wikipedia's Gaussian form has 1/(10c), **CITED**): T = (1/10)∫[(r·j) r − 2r² j] d³x, j = ∇×B/μ₀, B the emergent field.
By parts (B decaying) T = (1/2μ₀)∫ r×B d³x, i.e. the toroidal (azimuthal) part of B; the direct and identity forms agree to numerical precision on every grid.
- T_x = T_y = 0 (to 10⁻¹⁵); **T_z (code units, lengths in L₀, B and j unscaled)** = **−43.23 (h = 0.20), −46.74 (0.16), −48.65 (0.13)**. The sign is a handedness convention.
- Nearly coherent: |T_z| is 0.986–0.988 of ½∫|(r×B)_z|, and only 0.7 % of that integral lies near the box edge, so box truncation is not the issue.
- **Convergence:** successive changes −3.51, −1.91 (ratio 0.54, order p ≈ 2.5). Richardson with that order gives −51.5 (5.8 % beyond the finest grid); with p = 2, −52.3. So T converges more slowly than I did,
  stays the same sign and size, but is **not yet grid-converged: the finest grid is ~6–8 % from the extrapolated value** (UNVERIFIED asymptotics; the three relaxations are not nested).
- The dipole vanishes (PHY-91) while T does not; T is therefore the leading multipole of the emergent current. (No higher multipole was needed.)

## Result 2: no measured target
Searches this session (Wikipedia "Toroidal moment" and "Electron electric dipole moment", Phys. Rev. Research zgh6-4tfh abstract; see sources file) give: the anapole form factor F₄ of the electron "would, if nonzero, be the anapole moment";
a Dirac particle acquires one through the weak interaction (Zel'dovich 1957, CITED qualitative); the nuclear anapole of Cs was measured (1997); direct quantitative measurement of any toroidal dipole "has eluded" physicists. **No measured electron anapole value was found.** I give none and quote no
standard-model number from memory (UNVERIFIED if one exists). So T has no target: it is only a prediction.

## Counting
Unknowns E₀, L₀, q (3). Equations: knot energy = m_e c² (I4) and B_coef = ħc/(32πα_q) from I1+I2 → **2**. The dipole equation is dead (I → 0, PHY-91). T adds none.
So there is a one-parameter family in α_q: L₀ = [E_norm/(32π NORM α_q)] λ̄_C; **α does not emerge** and nothing was forced. Inserting the measured α closes it (L₀ ≈ 0.28 nm, as in PHY-91).
Under the family, T_phys = c q L₀² T_code/(8π α_q) falls steeply with α_q (−1.0×10⁻²⁷ A m³ at α_q = α, −1.5×10⁻³⁰ at 0.1; grid C). A measured electron T would fix α_q, but none exists.

## Candidate prediction (CONDITIONAL on I1, I2, I4, α inserted, t₀ = L₀/c; labeled DERIVED given those)
T_z = ħL₀²T_code/(2eμ₀) = **−0.89, −0.98, −1.03 ×10⁻²⁷ A m³** (grids A, B, C), extrapolating to about **−1.2×10⁻²⁷ A m³** (T_code −51.5; L₀ ≈ 0.285 nm). In units of μ_B·λ̄_C that is ~3×10⁸.
Since no one has measured an electron anapole and the identification of the knot with the electron's charge and field is ASSUMED, this is a number the model would predict, not a check. The delay result from PHY-91 (ΔD ≈ 6.6 as for the α-inserted scale) is unchanged and still in tension with the paper's bounds.

## Pass/fail
Not a unique unfitted scale: the extra equation we hoped for (a measured moment) does not exist. What would change this: a sourced measured or standard-model anapole of the electron (then T_phys(α_q) = target fixes α_q, L₀ and g, with a testable overdetermination if combined with the α-free dipole replaced by T), or an emergent electric sector.

**Labels:** CITED: T definition (Wikipedia, Gaussian form), CODATA, Zel'dovich qualitative statement. DERIVED: T identity, T_code values, family in α_q, conditional SI values. ASSUMED: I1–I5 as PHY-91, SI form without 1/c, t₀ = L₀/c. FITTED: only the delay law (unchanged). UNVERIFIED: extrapolated T, any measured/theoretical electron anapole, the identification of the knot with the electron. No outreach.
