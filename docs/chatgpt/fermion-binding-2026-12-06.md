# Does a Dirac fermion bind to the hopfion? (PHY-95, 2026-12-06), PRELIMINARY

Script [`physics/fermion_binding.py`](physics/fermion_binding.py) (+ [`physics/fermion_binding_plot.py`](physics/fermion_binding_plot.py)), results [`physics/fermion_binding_results.txt`](physics/fermion_binding_results.txt),
plot [`physics/fermion_binding.png`](physics/fermion_binding.png), data `physics/fermion_binding_h0{4,6}.json`. Repo notes only; the τ_c paper is not edited (Dan's rule, 2026-12-06).

**Verdict: PASS on binding and localization (preliminary, coarse grids); no zero crossing.** In the knot background, a ± pair of levels sits well inside the mass gap
(|E| = 0.33–0.55 g on the h = 0.4 grid for g ≥ 1), with 73–100 % of its norm inside the knot radius. The vacuum control has no in-gap state. Over g = 0.5–4 no level crosses zero.

## Setup (stated exactly)
- **Hamiltonian (ASSUMED coupling):** H = α·p + g Σₐ nₐ(x) βτₐ, with 8 components (4 Dirac × 2 isospin), ħ = c = 1, lengths in L₀, g in 1/L₀. α, β are in the Dirac representation and τₐ are isospin Pauli matrices.
  The six matrices {α₁,α₂,α₃, βτ₁,βτ₂,βτ₃} anticommute (checked numerically, error 0), so in the vacuum n = e₃: H² = p² + g², a gap of exactly g (DERIVED).
- **Doubling:** symmetric differences plus a Wilson term W = (r/2h)Σ(2 − S⁺ − S⁻), r = 1, multiplied by Γ₇, the seventh anticommuting matrix (ASSUMED choice). In the vacuum H² = Σ sin²(kh)/h² + g² + W², so the lattice gap edge stays exactly g and doublers get mass ≥ 2r/h (DERIVED; confirmed: the control gives min|E| = g to 10⁻⁵ at every g). The Wilson term breaks the continuum chiral (Γ₇) symmetry.
- **Background (fixed):** the committed relaxed κ = 0.5 knot `base_A_k0.5.npy`, subsampled to 26³, h = 0.4 (main) and 17³, h = 0.6 (resolution check), box ±5 (n = e₃ on the faces), periodic.
- **Solver:** ARPACK smallest eigenvalues of the sparse H², then Rayleigh–Ritz with H for signed E. Only pairs with residual |Hv − Ev| < 10⁻⁴ are kept (achieved residual ≈ 10⁻¹³). Shift-invert LU was too slow (3D fill-in). LOBPCG gave identical levels in a g = 1 cross-check. Multiplicities could be under-counted (UNVERIFIED).
- **Charge:** ASSUMED to be the fermion's U(1) number. Only binding and localization are tested here.

## Results (h = 0.4, 26³; the h = 0.6 values in brackets)
| g (1/L₀) | control gap edge | lowest knot \|E\| | \|E\|/g | norm in r < R (R = 2.185 L₀) | participation volume Vₚ (box 1125) | next level \|E\|/g |
|---|---|---|---|---|---|---|
| 0.5 | 0.500 | 0.403 | 0.81 [0.81] | 0.29 | 324 | 0.93 (Vₚ ≈ 960, delocalized) |
| 1 | 1.000 | 0.426 | 0.43 [0.49] | 0.73 | 53 | 0.82 |
| 2 | 2.000 | 0.656 | **0.33** [0.43] | 0.94 | 15 | 0.65 |
| 3 | 3.000 | 1.347 | 0.45 [0.53] | 0.99 | 9 | 0.65 |
| 4 | 4.000 | 2.183 | 0.55 [0.61] | 1.00 | 7 | 0.68 |
- **Control (n = e₃):** lowest |E| = g exactly, norm in r < R = 0.038 (the uniform value), Vₚ = 1125 (the whole box): no in-gap states.
- **Knot:** the lowest level is an exact ± pair. A second, ~4-fold level and further levels also enter the gap for g ≥ 1 (all 12 converged levels are in-gap for g ≥ 2). Localization grows with g (Vₚ shrinks 324 → 7, about 1/g³-like).
- **Spectral flow:** |E|/g has a minimum near g ≈ 2 (0.33) and then rises. The absolute |E| rises monotonically (0.40 → 2.18). **No level crosses zero** for g = 0.5–4. A crossing between grid points cannot be excluded (5 coarse g values), but the lowest |E| never comes within 0.4 L₀⁻¹ of zero.
- **Resolution:** going from h = 0.6 to 0.4 lowers the minimum |E|/g from 0.43 to 0.33. Levels move by 10–30 %, so the numbers are not converged (PRELIMINARY); the qualitative result (in-gap, localized, absent in the control) is the same on both.

## Literature (fetched this session, CITED)
- Ran, Hosur & Vishwanath, arXiv:1003.1964, "Fermionic Hopf solitons and Berry's phase in topological surface superconductors". This is a 3-component mass vector in 3D, so structurally close to our six-matrix form. Interpolating from a trivial texture to the Hopf texture, "exactly one pair of ±E eigenvalues are pumped through zero energy", and the Hopf texture "is a fermion".
  Our scan varies g at fixed texture, not the texture, so it is not the same test. A texture interpolation (n → e₃ ↔ knot) would be the direct analogue (not done).
- Amari, Iida & Sawado, arXiv:1910.10431 (2+1-D Skyrme–Faddeev / baby skyrmions): the number of levels crossing zero equals the topological charge, and the crossing levels are normalizable.
- Amari, Sawado et al., JHEP06(2024)057 (arXiv:2403.10149): spectral flow when soliton size is increased, with localization emerging and avoided crossings.

## Pass/fail
**Pass** by the stated criterion: a clearly localized in-gap bound state that is absent in the control. It is **preliminary**, because the grids are coarse (h = 0.4–0.6, not converged), the Wilson term is an ASSUMED choice and multiplicities are UNVERIFIED. **No zero crossing** in the g scan. Whether a mode crosses zero under texture interpolation, as Ran et al. found for their model, is open.
What it would mean if it holds: the knot can trap a charged fermion, which gives the "charged build" (knot + bound fermion) a concrete starting point. It does not yet fix L₀, g or α (the count from PHY-91–94 is unchanged; g here is a new Yukawa coupling, ASSUMED free).

**Labels:** CITED: the three arXiv papers (fetched). DERIVED: the vacuum gap, the Wilson-Γ₇ gap preservation, the table. ASSUMED: the coupling form, Γ₇ Wilson term, fixed background (no back-reaction), charge = fermion number. UNVERIFIED: convergence in h, multiplicities, crossings between scanned g values. No paper edits; no outreach.
