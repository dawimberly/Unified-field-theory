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

Grid A (51³, h = 0.20, box ±5, same as PHY-83/85), M = 1, κ = 0, 0.25, 0.5, 0.75 (fixed in advance).
Full numbers are in [`physics/spin_orbit_locking_results.txt`](physics/spin_orbit_locking_results.txt); the plot is
[`physics/spin_orbit_locking_scan.png`](physics/spin_orbit_locking_scan.png).

### Free minima (DERIVED, grid A, not converged to tol: residual 1.5–2.9×10⁻³ after 3500 iterations; energy drift < 10⁻⁵ per 1000 iterations)

| κ | E | E_DMI | Q | rms size R | c₀ | virial offset (E₄−E₂−2E_D−3E_Z)/E |
|---|---|---|---|---|---|---|
| 0 | 1.26566 | 0 | 1.0000 | 1.988 | (free) | +0.100 |
| 0.25 | 1.23208 | −0.0375 | 1.0000 | 2.067 | 90.0° | +0.091 |
| 0.5 | 1.18956 | −0.0964 | 1.0000 | 2.185 | 89.9° | +0.085 |
| 0.75 | 1.13363 | −0.1951 | 1.0000 | 2.350 | 89.8° | +0.092 |

- The DMI selects one phase, c₀ = 90° (Bloch-type handedness, DERIVED). The knot grows with κ, as the Derrick
  analysis predicts, and Q = 1 holds at every κ, including κ = 0.75, which lies outside the proven bound.
- The virial offset of +0.09 to +0.10 is the same Dirichlet-box cramping seen in PHY-85 (+0.07 to +0.11), not a new
  effect.

### Rigid rotation (DERIVED)

Rotating the relaxed knot rigidly in internal space gives exactly **E(c) − E₀ = |E_DMI|(1 − cos(c − c₀))**, a pure
first harmonic as predicted in Sec. 1:
- the barrier at c₀ + 180° is 0.0782, 0.1839 and 0.3408 for κ = 0.25, 0.5 and 0.75, which is 2|E_DMI| to four digits;
- that is 6–30 % of the knot energy;
- the maximum restoring torque is τ_ref = |E_DMI|.

Control: at κ = 0 the rigid and relaxed curves are flat to 10⁻¹⁶. Internal rotation is an exact symmetry there, even on
the lattice.

### Relaxed scan, holding only c (DERIVED where converged)

| κ | offset | relaxed ΔE | rigid ΔE | relaxed/rigid | dE/dc (multiplier) | Q | tilt | \|S\|/\|S₀\| | residual |
|---|---|---|---|---|---|---|---|---|---|
| 0.25 | 60° | 0.01418 | 0.01955 | 0.73 | 0.0248 | 1.0000 | 0.6° | 0.89 | 9×10⁻⁴ |
| 0.5 | 60° | 0.02658 | 0.04594 | 0.58 | 0.0436 | 1.0000 | 4.3° | 0.78 | 5×10⁻³ |
| 0.75 | 60° | 0.04019 | 0.08514 | 0.47 | 0.0599 | 1.0000 | 18.3° | 0.66 | 1.3×10⁻² |
| 0.25 | 120° | (0.046) | 0.0587 | — | ≈0 | 1.0000 | 43° | 0.004 | 1.1 (failed) |
| 0.5 | 120° | (0.054) | 0.1379 | — | ≈0 | 1.0000 | 11° | 0.03 | 2.3 (failed) |
| 0.75 | 120° | (0.105) | 0.2555 | — | ≈0 | 1.0000 | 6° | 0.009 | 2.5 (failed) |

- **At 60°, a restoring energy and torque survive relaxation with Q = 1**, at 47–73 % of the rigid value.
  Relaxation removes more of it as κ grows. These are upper bounds on the constrained minimum, because the runs
  are not fully converged.
- **At 120° the orientation coordinate itself breaks down.** c is the phase of the global sum
  S = Σ(n₁ + i n₂)e^{−iφ}. Instead of turning as a whole, the relaxing knot redistributes its internal twist, so
  different parts of the tube sit at different phases. |S| then collapses to 0.4–3 % of its starting value, c is
  undefined, and the constraint fails: the run ends with c on the other side, near c₀ − 60°. The bracketed energies
  are values passed through during this escape, not constrained minima. They are **upper bounds (UNVERIFIED as
  saddles)** on the barrier along that route: 0.046, 0.054 and 0.105, which is 59 %, 30 % and 31 % of the rigid
  barrier, with Q = 1 throughout.
- **Pinning the axis as well (c plus the two axis moments T_x = T_y = 0) did not cure this.** In a 300-iteration
  test at κ = 0.5 and 135°, |S| still fell to 0.11 |S₀| and c flipped (not committed as a result). The failure is in
  the internal twist distribution, not in the tilt.
- **What this means:** the relaxed landscape along the knot's internal phase is softer than the rigid one by a
  factor of about 2–3 at κ ≥ 0.5. It is not shown to vanish. Its top cannot be measured with a single global phase
  coordinate, which would need a path method (string or nudged elastic band) instead. **Relaxed barrier: a lower
  bound > 0 is not proven by the scan alone.** The ramp below is the direct test of trapping.

## 3. Torque ramp (milestone 3, run because the scan shows a relaxed restoring torque)

Setup:
- Overdamped G-metric gradient flow, the same dynamics as PHY-83 (ASSUMED overdamped). The drive is −τ(t)·c(n), a
  torque on the internal phase.
- τ is ramped linearly 0 → 1.5 τ_ref → 0 over a total time T. τ_ref = |E_DMI| is the rigid threshold, fixed before
  any ramp (DERIVED).
- Runs: κ = 0.5 at T = 60 and 180; κ = 0.25 at T = 60. Grid A.
- Plot: [`physics/spin_orbit_locking_ramp.png`](physics/spin_orbit_locking_ramp.png).

| run | up-ramp response | onset of running, τ/τ_ref (up) | last running, τ/τ_ref (down) | Q at end | end state |
|---|---|---|---|---|---|
| κ = 0.5, T = 180 | elastic: c = 21.6° at 0.25, 56° at 0.5 | 0.58 | 0.38 | 1.0000 | relocked, c ≡ 3° (mod 360), \|S\| = 0.98 |
| κ = 0.5, T = 60 | elastic: 16° at 0.25, 43° at 0.5 | 0.70 | 0.33 | 1.0000 | relocked, c ≡ 11°, \|S\| = 0.98 |
| κ = 0.25, T = 60 | elastic: 9° at 0.25, 25° at 0.5 | 1.25 | 0.85 | 1.0000 | never completed a slip; back to c = 18°, \|S\| = 1.00 |

"Running" means |dc/dt| > 60°/time unit or |S| < 0.6 |S₀| (ASSUMED criterion).

- **Trapping (DERIVED):** at small torque, c responds elastically and returns, as it would in a well. The rigid well
  would give c = asin(τ/τ_ref) = 14.5° at 0.25 and 30° at 0.5. At κ = 0.5 the response is softer, consistent with
  the relaxed softening above.
- **Release and relock:** at κ = 0.5 the knot releases at 0.58–0.70 τ_ref and runs for many turns. It relocks into the
  same single well on the way down, at 0.33–0.38 τ_ref, and **Q stays 1 throughout** (0.99999847 and 1.0000008 at the
  end).
- **Hysteresis:** up-onset > down-relock in both runs, so there is a loop. The gap shrinks from 0.37 to 0.20 τ_ref as
  the ramp is made 3× slower. A 1-D overdamped washboard has no static hysteresis, so with two rates this loop
  **cannot be separated from ramp-rate lag (UNVERIFIED as true hysteresis)**.
- **Steps:** each slip is a 2π return to the *same* state. This is a counter, not a switch between distinct
  directions.
- **Release delay vs ramp rate:** the onset moves from 0.70 to 0.58 τ_ref as the ramp slows 3× (T = 60 → 180).
  Turning that into an exponent needs the relaxed static threshold, which is unknown (the scan failed at the top),
  and at least 3 rates. **Exponent not determined.**
- **Measurement caveat:** while the knot runs, |S| falls to about 0.17–0.19 |S₀|. The drive's gradient ∝ 1/|S| then
  grows, and the unwrapped phase count is aliased: the large negative totals in the results file are not physical
  turn counts. So the global-phase drive is itself only well-posed near the well.

## 4. Verdict

| requirement | PHY-84 (crystal in space) | PHY-85 (internal crystal) | **PHY-87 (DMI, spin–orbit type)** |
|---|---|---|---|
| knot stays knotted | no (unwinds) | yes | **yes: Q = 1.0000 in every run, κ ≤ 0.75, through slips** |
| orientation locking | yes, lattice artefact | no, forbidden by symmetry | **yes, one well per 2π; relaxed restoring torque survives with Q = 1 (47–73 % of rigid at 60°); top of the relaxed barrier not measured** |
| step-like release | yes | no | **yes at κ = 0.5: release at 0.58–0.70 τ_ref, relock at 0.33–0.38 τ_ref; 2π slips to the same state** |
| hysteresis | yes (lattice) | no | **loop seen, not separated from rate lag (UNVERIFIED)** |
| release delay law | — | — | **not determined** |

**Summary:** this is the first configuration in the PHY-83–87 series where the knot both survives and is held in an
orientation by a smooth, lattice-free term. The symmetry reason is DERIVED: DMI leaves only the diagonal rotation,
which is the knot's own stabiliser, so no orientation mode stays free. What it gives is a *single* preferred
handedness (a washboard), not several locked directions. The relaxed barrier is substantially softer than the
rigid one, through an internal-twist redistribution channel, and its height is not yet pinned down.

**Labels:**
- DERIVED: the symmetry analysis, the first-harmonic form, the Derrick and vacuum bounds, the grid-A numbers.
- ASSUMED: M = 1, the κ values, the overdamped dynamics, the global-phase drive, the running criterion.
- CITED: Sutcliffe normalisation and E(Q=1); DMI form and origin; DMI + Zeeman hopfions in chiral magnets.
- FITTED: none.
- UNVERIFIED: the relaxed barrier height; the 120° upper bounds; true (static) hysteresis; Q protection at κ = 0.75
  (outside the proven bound).

## 5. Caveats and what would need to change

- **Grid A only.** No grid-B convergence check was run (time). Free minima are not converged to tol (residual
  ~2×10⁻³), but their energies are stable to < 10⁻⁵. The box ±5 cramps the knot (virial +0.09). With M = 1 the
  vacuum decay length is 2, so the Dirichlet box is marginal.
- **The relaxed barrier top needs a path method** (string or NEB between c₀ and c₀ + 2π, with Q tracked) in place of a
  global-phase constraint, which fails once the knot redistributes its twist.
- **Ramps:** at least 3 rates and grid B are needed for a delay exponent, an underdamped run to test real
  hysteresis, and a better-posed drive. For example, rotate the DMI axis or apply a physical rotating field instead of
  a torque on the global phase.
- **Several distinct locked directions** (not one well per 2π) would need extra harmonics. Examples are DMI plus an
  internal cubic or icosahedral crystal (residual diagonal C₄ or C₅), or an anisotropic M_{ai}, and both bring a
  second strength ratio. Choosing that ratio to get multiple minima would be tuning unless something fixes it.
- **Not run:** tilt-axis scan, grid B, κ = 0.75 ramp, underdamped ramp, path-method barrier, constrained points at
  90°, 135° and 180°.
