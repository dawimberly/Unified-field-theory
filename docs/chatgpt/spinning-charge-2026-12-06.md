# Does a spinning hopfion carry an emergent electric charge? (PHY-93, 2026-12-06)

Script [`physics/spinning_charge.py`](physics/spinning_charge.py), results [`physics/spinning_charge_results.txt`](physics/spinning_charge_results.txt). Follows PHY-91 (db1bf63) and PHY-92 (80d25a2); same emergent field and flux identification I1–I5 (all ASSUMED).
Constants are the CODATA 2022 values fetched this session (`physics/em_anchor_inputs_2026-12-06.txt`, NIST allascii, 2026-12-06 18:38 CST); no new constant was needed.

**Verdict: FAIL.** The net emergent charge is zero for any spin rate (Gauss's law), so it supplies no equation. The system stays at 2 equations for 3 unknowns, α does not emerge, and no new delay was computed.

## Setup (DERIVED)
E_i = n·(∂_t n × ∂_i n); with B from PHY-91 it obeys ∂_t B = −∇×E and ∇·B = 0. Rigid motions: spatial rotation about z, ∂_t n = ω(y∂_x − x∂_y)n; isospin rotation about e₃, ∂_t n = ω ẑ×n.
- **Isorotation alone is not a free symmetry.** The Zeeman term allows it, the DMI term does not (it breaks space and isospin rotations to the diagonal; PHY-87), so it moves the orientation c over the lock barrier. Fields were computed instantaneously, per unit ω.
- **Combined (diagonal) rotation = the residual symmetry** (best sign s = +0.99 ≈ +1: residual 1.4–1.6 vs 17 % of the generator for s = +1, and 10× worse for s = −1). Ideally ∂_t n = 0 and nothing spins. The 17 % residual does not shrink with h (0.170, 0.174, 0.176); its cause is unresolved (UNVERIFIED: incomplete relaxation, res ≈ 2.7×10⁻³, or a real non-axisymmetric part).

## Net charge (DERIVED, numerical)
Q_e = ∫∇·E d³x is the flux of E through a sphere at infinity. E vanishes where n → e₃ (exponentially), so **Q_e = 0 for any ω**. Numerically (per unit ω, grids A, B, C):
- Isorotation alone: the whole-box sum is 10⁻¹⁵ (trivially, periodic differences). The ball integral Q(r < R) = 45, 22, 11, 5.9, 2.7 (A) for R = 2, 3, 3.5, 4, 4.5: **it falls with R** (e-fold length 0.77–0.78 L₀, identical on all grids, 6.9 at R = 4 on C), so it is a flux through a finite sphere, not a net charge; naive extrapolation to R = 10 gives ~3×10⁻³ (UNVERIFIED, box ±5).
- Combined residual rotation: E is small and shrinks with h (max|E| 0.277, 0.172, 0.113); Q(r < 4) = −0.015 on all grids (a few ×10⁻³ of ∫|∇·E|), consistent with 0.
- **Leading multipoles:** the electric dipole d_z = 2.8, 1.7, 1.0 ×10⁻⁴ (isorotation) and −7.1, −4.5, −2.8 ×10⁻⁵ (combined) and the quadrupole Q_zz = 0.39, 0.26, 0.17 and −1.6, −1.0, −0.67 all fall as ~h², i.e. vanish in the continuum within resolution. The only sizeable moment is the spherical second moment ∫ρr² ≈ −400 (isorotation), which is not a far-field multipole. So there is no nonzero leading electric multipole to match either.

## What would fix ω, and the count
- ω would be fixed by spin J = Iω = ħ/2 (ASSUMED) with ħ_code = 1/g. I computed I = 318, 337, 347 (sigma + quartic kinetic terms for isorotation, ASSUMED Lorentz-invariant partner; the committed collective-rotor value in PHY-87 is 71.2, a different definition, UNVERIFIED). Since Q_e = 0 for any ω, ω enters no equation and was not converted to SI.
- **Unknowns:** E₀, L₀, q (3). **Equations:** knot energy = m_e c² (I4), B_coef = ħc/(32πα_q) (I1+I2) → 2. "Charge = e" would read 0 = e. The dipole and toroidal moments (PHY-91/92) gave no target. **α does not emerge** (no value was derived; nothing was inserted or forced). Inserting the measured α would only reproduce PHY-91 Mode A (L₀ ≈ 0.28 nm, ΔD ≈ 6.6 as, in tension with the paper), a result that does not use charge.

## Delay
Not recomputed: the system does not close, and the only available scale is the already-reported α-inserted one.

## Pass/fail
Pass would need a unique, unfitted scale with α emerging. Not met: no net charge, no multipole target, so the extra equation does not exist. Honest negative: in this emergent-gauge picture the knot is a charge-neutral (flux-quantised) object; the electron's charge would have to come from somewhere else, e.g. a different identification of the charge (not ∫∇·E), a coupled fermion zero mode, or a genuinely dynamical gauge field (not tried).

**Labels:** CITED: CODATA constants. DERIVED: Faraday identity, Gauss argument (Q_e = 0), numerical fluxes, multipoles, the count. ASSUMED: I1–I5, rigid rotation, spin J = ħ/2, kinetic terms for I, t₀ = L₀/c. FITTED: delay law only (not used). UNVERIFIED: cause of the 17 % symmetry residual, the extrapolations beyond R = 4.5, the I definition. No outreach.
