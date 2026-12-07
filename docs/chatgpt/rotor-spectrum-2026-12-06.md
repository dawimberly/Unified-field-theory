# How close to a pure J = 1/2 is the fermionic ground state? (PHY-100, 2026-12-06, PRELIMINARY)

> **Erratum 2026-12-07 (Claude review 2):** J = ½ dominance is DERIVED given the ASSUMED Π-odd sector choice (imposed; no Hopf term). Open: ħ̃ω_rot ≈ 0.18 at ħ̃ = 0.5 exceeds the relaxed barrier 0.142–0.161, so the single-well/adiabatic treatment is shaky. (The 12% residual erratum below was resolved by PHY-102.) See [claude-review-2-errata-2026-12-07.md](claude-review-2-errata-2026-12-07.md).

Builds on PHY-99 ([`fermionic-quantization-2026-12-06.md`](fermionic-quantization-2026-12-06.md), 3adcb67). Scripts:
[`physics/rotor_spectrum.py`](physics/rotor_spectrum.py) (inertia, DMI tensor), [`physics/rotor_spectrum_solve.py`](physics/rotor_spectrum_solve.py)
(SU(2) spectrum); outputs `physics/rotor_spectrum_inertia_results.txt`, `physics/rotor_spectrum_results.txt`, `physics/rotor_spectrum_inputs.json`.
One question, coarse pass (grid A) plus grid C because it was cheap. Saved relaxed minimisers κ = 0.5, M = 1 (and κ = 0 control). No paper edit.

## Answer (PRELIMINARY)

**The ground state is almost pure J = 1/2 unless the quantum scale is small.** The result depends on one number the model does not fix,
the dimensionless ħ̃ = ħ/(E_unit · L_unit) (c = 1), and only through ε = ħ̃² / (a·|P⊥|) (a = transverse inertia, P⊥ = DMI pinning strength):

| ħ̃ (grid C) | ε | J = 1/2 weight | J = 3/2 | J = 5/2 | fermion–boson splitting | lowest gap (odd) |
|---|---|---|---|---|---|---|
| 0.15 | 0.35 | 0.614 | 0.346 | 0.039 | +0.0000 | 0.029 |
| 0.25 | 0.96 | 0.883 | 0.115 | 0.002 | +0.0021 | 0.039 |
| 0.35 | 1.9 | 0.963 | 0.037 | 0.0002 | +0.0152 | 0.039 |
| 0.50 | 3.8 | 0.9905 | 0.0095 | – | +0.0560 | 0.039 |
| 1.0 | 15 | 0.9994 | 0.0006 | – | +0.319 | 0.038 |
| 2.0 | 61 | 1.0000 | – | – | +1.379 | 0.038 |

Grid A (smaller knot, 10 % low barrier): J = 1/2 weight 0.680, 0.917, 0.975, 0.994, 0.9996 at the same ħ̃ values; splitting +0.0000, +0.0040, +0.0216, +0.069, +0.363; lowest gap 0.028–0.035.
All energies in model units (Sutcliffe energy units, where the knot's static energy E ≈ 1.19; ħ̃ = 1 means ħ = E_unit·L_unit).
Basis convergence: J_max 13/2 vs 21/2 agrees to 5 digits in E₀ and J-weights. The J-weight, splitting and gap numbers are DERIVED within the stated model; ħ̃ is not fixed
(Dan's preference: constants should emerge; this one does not, so the result is a one-parameter family, ASSUMED range).

- **Weight above 99 % in J = 1/2 once ε ≳ 4 (ħ̃ ≳ 0.5 here); about 88–92 % at ħ̃ = 0.25; about 60–70 % at ħ̃ = 0.15.** In the classical limit (ħ̃ → 0) the knot is
  a localised pinned wavepacket and the J = 1/2 weight falls (DERIVED trend).
- **Fermion–boson splitting** is the zero-point rotational energy of the Π-odd sector. For ħ̃ ≳ 0.5 it is ≈ ħ̃² · 0.31 (grid C), a large fraction of the knot's
  mass (0.32 vs E ≈ 1.19 at ħ̃ = 1: the collective-coordinate picture is then strained, UNVERIFIED limit). For ħ̃ ≲ 0.2 it collapses to a tunnelling splitting
  below 10⁻³ (the Bloch-phase-π picture of PHY-99).
- **Lowest gap.** The first excited level of the odd sector is 0.034–0.039 above the ground state and almost independent of ħ̃ at ħ̃ ≳ 0.5.
  It is the splitting inside the J = 1/2 quartet (m, k = ±1/2) by the DMI, first order ≈ 0.75|P⊥| (DERIVED). The next gap, to J = 3/2, scales as ħ̃²: the
  even-sector gap is 0.77 at ħ̃ = 1 (C).
- **Ground-state quantum number.** The conserved q = m − k (the diagonal rotation) equals 0 for the lowest state in both sectors at ħ̃ = 0.25 and 1.0 (DERIVED;
  PHY-99 had ASSUMED this).

## Inputs

**Inertia (DERIVED, rigid rotations; kinetic term ASSUMED).** Kinetic energy T = NORM ∫ [|ṅ|² + Σᵢ|ṅ × ∂ᵢn|²], i.e. KS eq. 5.1 at λ = 1 (CITED form, fetched this
session; applying it to our model with DMI and Zeeman is ASSUMED, neither term has time derivatives). I = 2T/ω². Generators: spatial rotation Sₐ, isospin about e₃ (I_z).

| | I_xx = I_yy (a) | I_zz (b) | I_z,I_z | mixed S_z,I_z | off-diagonal xy | (S_z + I_z) vs S_z: squared T-norm ratio (amplitude ratio) |
|---|---|---|---|---|---|---|
| grid A | 1.152 | 0.703 | 0.712 | −0.702 | < 1e-16 | 1.5 % (12 %) |
| grid C | 1.293 | 0.780 | 0.778 | −0.773 | < 1e-16 | 1.4 % (12 %) |

(κ = 0 control, grid A: a = 0.963, b = 0.547.) The diagonal generator S_z + I_z should annihilate the knot. In the kinetic norm its squared ratio is 1.4–1.5 %, i.e. a **12 % amplitude residual**. That is the same size as PHY-93's 17 % generator residual, so the two measures agree and the residual is a real feature of the lattice fields' continuum generator (cause still unresolved; the exact lattice C₂/C₄ invariance of PHY-99 is a different test). **Erratum:** an earlier draft of this note called it 1.4 % and said PHY-93 used a different measure; that was wrong, 1.4 % was a squared ratio.
A and C differ by 12 % (a) and 11 % (b); C is the better estimate.
**Check against KS Table 2 (CITED, λ = 1, rational-map ansatz, Q = 1): a* = 418.8, b* = 369.7, M* = 275.0.** In the same integral units ours at κ = 0 are a = 215, b = 122 (E = 282.7
vs M* = 275.0 agrees). So our inertias are 2× (a) and 3× (b) smaller than KS's. Likely reasons: KS's Hopf-image knot is a different, more extended configuration, and our Zeeman mass
term and Dirichlet box cut the long tails (UNVERIFIED). I could not resolve this; if the true inertia were 2–3× larger, ε would grow by the same factor and the J = 1/2 weight would be closer to 1 at fixed ħ̃.
A PHY-87-style kinetic term (mass density 1, no quartic) gives smaller inertia (a = 0.44, b = 0.36, grid C) and J = 1/2 weights 0.977, 0.998, 0.9999 at ħ̃ = 0.25, 0.5, 1.0.

**Pinning potential (DERIVED, rigid and unrelaxed).** For a spatial rotation R of the knot, V(R) = κ·NORM·Σ_{jl} R_{jl} M_{jl}, M_{jl} = ε_{ijk}∫ nᵢ ∂_l n_k (exactly linear in R,
because only the DMI term changes). M is diagonal to 10⁻³: V = P⊥(R_xx + R_yy) + P_z R_zz, with P⊥ = −0.0460, P_z = −0.0045 (A) and −0.0505, −0.0061 (C).
Checks: V(1) = −0.09643 equals the committed E_DMI at A; V(R_x(±90°)) − V(1) = +0.05046 (A) / +0.05657 (C) and V(R_x(180°)) − V(1) = +0.10093 / +0.11313 match the PHY-99
lattice rotations to all digits; V(R_z(π)) − V(1) = 0.18386 matches the PHY-87 rigid phase barrier 0.1839. Since P⊥ ≫ P_z, V ≈ P⊥·tr R: a nearly isotropic well in the rotation angle, total depth ≈ 4|P⊥| ≈ 0.18–0.20.
Relaxation lowers this (PHY-87: relaxed/rigid 0.47–0.73 at 60°), so the true pinning is weaker and the J = 1/2 weight is, if anything, higher (UNVERIFIED).

**Spectrum.** H = ħ̃²[(J(J+1) − k²)/2a + k²/2b] + V(R) on SU(2) in the Wigner-D basis |J m k⟩ (m: space-fixed, k: body-fixed), V matrix elements by Fourier decomposition + Gauss quadrature
and validated against a brute-force dense integration (worst difference 1e-15; V Hermitian). Π-odd = half-odd J, Π-even = integer J (PHY-99, CITED KS Sec. 4).
Even sector: J = 0 weight 0.998 at ħ̃ = 1, 0.61 at 0.25 (C), i.e. the boson behaves the same way.

## Why only in half steps? (Dan's question)

The knot's orientation space is rotations, i.e. SU(2). Wave functions on it are classified by J, and the allowed J are exactly the integers (0, 1, 2, …) and the half-odd integers
(1/2, 3/2, 5/2, …), never anything else; J changes in whole steps of 1 within a family. The Π-odd (fermionic) condition ψ(−g) = −ψ(g) picks the half-odd family, the Π-even condition picks the integer
family. So the "half steps" are just the fermion family 1/2, 3/2, 5/2: consecutive allowed values are 1 apart, and the whole family is shifted by 1/2 from the integers. The potential then mixes J → J ± 1, which is why
the ground state is mostly 1/2 with small 3/2, 5/2 admixtures and never, for example, a "1". (DERIVED from SU(2) representation theory, CITED KS for the Π rule.)

## Caveats and honest negatives

- **ħ̃ is not determined** by the model; no verified anchor was used. The headline "J = 1/2 weight" is a function of ħ̃, not a number. For ħ̃ ≳ 0.5 it is > 99 %, but there the fermionic rotational energy (≈ 0.3·ħ̃²) approaches the knot's mass-scale deformation energies, so the rigid-rotor picture may fail (UNVERIFIED; centrifugal distortion not computed).
- **Rigid orbit only.** No internal vibration/deformation modes, no relaxation of the knot when it rotates, no coupling of rotor to isospin dynamics beyond the single orbit G/K.
- **Kinetic term ASSUMED** (relativistic Skyrme–Faddeev form); inertia is 2–3× below KS's rational-map values (unresolved).
- **Grids A and C only**, not converged against each other (≈ 10 %), saved minimisers residual ~10⁻³.
- No relation to the τ_c paper or the charge/spectral-flow question.

Labels: CITED: KS hep-th/0503067v2 (kinetic form eq. 5.1, Π rule, Table 2). DERIVED: inertia, V(R), spectra. ASSUMED: kinetic term for our model, ħ̃ range. FITTED: none. UNVERIFIED: inertia mismatch cause, rigid vs relaxed, validity at large ħ̃.
