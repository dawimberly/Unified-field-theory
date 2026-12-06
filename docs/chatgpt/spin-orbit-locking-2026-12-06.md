# Spin–orbit-type coupling as a hopfion lock (PHY-87, 2026-12-06)

Continues PHY-83 (`hopfion-unlocking-3d-2026-12-05.md`), PHY-84 (`hopfion-hypersphere-lattice-2026-12-05.md`) and
PHY-85 (`hopfion-internal-crystal-2026-12-05.md`). Script: [`physics/spin_orbit_locking.py`](physics/spin_orbit_locking.py).
Code reused from `physics/hopfion_unlocking_3d.py` (PHY-83, c8d5dd7: Skyrme–Faddeev lattice kernels, spectral Hopf charge,
A₁,₁ ansatz) and `physics/hopfion_internal_crystal.py` (PHY-85, 3e28ab9: phase coordinate c, axis tilt, size).

**Question.** PHY-84 locked the knot only by destroying it, and PHY-85 kept the knot but could not lock it,
because space stayed perfectly round. Does a term that ties the field's internal directions to directions in
space, with no spatial lattice, give orientation barriers that survive full relaxation, with Q = 1 intact?

## 1. Definition (milestone 1)

Field n: R³ → S², n → e₃ at infinity (Dirichlet box, as PHY-83/85). Energy, in Sutcliffe's units
(normalisation NORM = 1/(32√2 π²), **CITED** Sutcliffe arXiv:0705.1468, E(Q=1) = 1.204):

  E = NORM ∫ [ ∂ᵢn·∂ᵢn + ½|∂ᵢn × ∂ⱼn|² + κ n·(∇×n) + M (1 − n₃)/2 ] d³x

- **Coupling term (main choice, candidate (a)):** κ n·(∇×n) = κ ε_{ijk} nᵢ ∂ⱼ nₖ. This is the isotropic (bulk,
  Bloch-type) Dzyaloshinskii–Moriya / Lifshitz term. **CITED** form and spin–orbit origin: Moriya 1960, as summarised
  in Wikipedia "Dzyaloshinskii–Moriya interaction" (fetched 2026-12-06); DMI + Zeeman hopfions in chiral magnets:
  Sutcliffe arXiv:1806.06458 (fetched 2026-12-06).
- **Exactly what couples to what:** the internal component nᵢ is paired with the spatial derivative direction j
  through ε_{ijk}: n₁ couples to ∂₂n₃ − ∂₃n₂, n₂ to ∂₃n₁ − ∂₁n₃, n₃ to ∂₁n₂ − ∂₂n₁. Internal axis a is tied to
  spatial axis i = a (the "M_{ai} = δ_{ai}" choice of the brief, contracted with ε).
- **Vacuum stabiliser M(1 − n₃)/2 (ASSUMED, M = 1).** It is required, not optional. Linearising about e₃
  (n ≈ e₃ + (u, v, 0)), the e₃·∇×n piece is a total derivative, and a circular helix of wavenumber q costs
  q² ∓ κq + M/4 per unit amplitude² (**DERIVED**). So the uniform vacuum is stable only if **κ² < M**
  (κ_max = 1 for M = 1). Without M, any κ ≠ 0 makes the uniform vacuum decay into a helix. This matches Sutcliffe
  1806.06458, who notes that DMI destroys the uniform ground state of a bulk chiral magnet.
- **Coupling values fixed in advance (ASSUMED, not tuned):** κ = 0.25, 0.5, 0.75 (¼, ½ and ¾ of κ_max), plus the
  control κ = 0.
- **Discretisation (DERIVED):** central-difference curl; E_DMI = h³ Σ n·curl_c n; the density gradient is
  2κ curl_c n. This was checked by finite differences to 1×10⁻⁸ relative error (`check` stage).

### Residual symmetry (DERIVED)

- κ = 0: SO(3)_space × SO(3)_internal, broken to SO(3)_space × SO(2)_internal by the vacuum e₃.
- κ ≠ 0: n·∇×n is invariant only under *simultaneous* rotation of x and n, the diagonal SO(3). The vacuum e₃
  breaks this to the **diagonal SO(2) about z** (spatial rotation by β together with internal rotation by β).
  Parity (x → −x) flips the sign of the term, so the knot acquires a handedness.
- Orientation coordinates of the Q = 1 knot: the phase c = arg Σ (n₁ + i n₂) e^{−iφ} (internal rotation by a gives
  c → c + a; spatial rotation about z by b gives c → c − b), plus 2 axis-tilt angles. The axial A₁,₁ hopfion is
  itself invariant under the diagonal rotation (a = b). So **the only symmetry left is exactly the knot's own
  stabiliser, and none of its three orientation modes is a symmetry any more.** At κ = 0, c is an exact zero
  mode; at κ ≠ 0 it is not.
- **Shape of E(c) (DERIVED).** Write n₁ + i n₂ = ψ. Under internal rotation, ψ → e^{ia}ψ. In ε_{ijk}nᵢ∂ⱼnₖ, the
  terms with i, k both transverse are invariant (Im ψ*∂₃ψ), and terms with i = k = 3 vanish, so the remaining
  terms are linear in ψ. Hence for the rigidly rotated knot, **E(c) = E₀ − κ|X| cos(c − c₀), a pure first
  harmonic** with |X| ≠ 0 generically (for the axial knot, X contains ∫∂_ρn₃ Im(ψ e^{−iφ}), which does not vanish).
  So the term gives **one preferred phase per 2π**, a single well with a barrier of 2κ|X| between successive
  2π copies of the same state. It does not give several inequivalent locked directions. Under a torque that turns
  c, this is a tilted washboard, which depins through a saddle-node (fold) when the torque exceeds max dE/dc.
- **Why not (b):** interfacial (Néel) DMI κ[n₃∇·n − (n·∇)n₃] keeps the same diagonal SO(2) and only shifts c₀ by
  90°. A generic fixed matrix M_{ai}, or (b2) DMI plus a cubic internal crystal (residual diagonal C₄), adds higher
  harmonics, but several distinct minima would then need a tuned ratio of the two strengths. Choice (a) has one
  parameter whose range is set by a derived bound, so it is the clean test. The PHY-85 lesson is satisfied: the
  residual group no longer contains spatial-only or internal-only rotations, so **locking is not forbidden by
  symmetry**.

### Derrick scaling and Q protection (DERIVED)

- Under n(x) → n(x/L): E(L) = L·E₂ + E₄/L + L²·E_DMI + L³·E_Z.
  - The stationary condition is the virial E₄ = E₂ + 2E_DMI + 3E_Z, with E_DMI < 0 for the preferred handedness.
  - **Shrinking:** E₄/L dominates as L → 0 for any κ, so the DMI term (∝ L²) cannot drive collapse.
  - **Expanding:** L³E_Z (E_Z > 0) dominates as L → ∞, so there is no runaway expansion. At intermediate L the
    negative L² term favours a *larger* knot than at κ = 0.
- **Energy bound.** Subtract the total derivative e₃·∇×n. Then
  |κ(n − e₃)·∇×n| ≤ κ·√(2(1 − n₃))·√2|∂n| ≤ α|∂n|² + κ²(1 − n₃)/α. With α < 1 this is dominated by
  |∂n|² + M(1 − n₃)/2 when **κ² < αM/2**. So for κ² < M/2 the energy is ≥ E₄ + (1 − α)E₂ > 0, and a
  Vakulenko–Kapitansky-type bound ∝ |Q|^{3/4} survives (with a reduced constant).
  - Sufficient condition: κ < 0.707. Necessary condition (vacuum stability): κ < 1.
  - κ = 0.25 and 0.5 are inside the sufficient bound. κ = 0.75 lies between the two bounds, so its Q protection is
    not proven (UNVERIFIED) and is monitored numerically.
- **Does DMI make unwinding cheaper?** In the continuum, no: unwinding needs a point where the gradients diverge, and
  the E₄/L term still dominates there. The DMI can lower the effective σ-model stiffness by at most a factor
  (1 − α). On the lattice, unwinding through a lattice-scale core is a grid effect; Q is measured at every point.

## 2. Relaxed orientation scan (milestone 2)

(see below)
