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

Rotating the relaxed knot rigidly in internal space gives exactly **E(c) − E₀ = A(1 − cos(c − c₀))**, a pure
first harmonic as predicted in Sec. 1 (the 90° value is exactly half the 180° value):
- the barrier 2A at c₀ + 180° is 0.0782, 0.1839 and 0.3408 for κ = 0.25, 0.5 and 0.75;
- the maximum rigid restoring torque is A = 0.0391, 0.0919 and 0.1704.
- **Erratum (2026-12-06 follow-up):** the first version of this section said 2A = 2|E_DMI| "to four digits" and that the
  rigid threshold is |E_DMI|. That is wrong: |E_DMI| = 0.0375, 0.0964 and 0.1951, so A/|E_DMI| = 1.04, 0.953 and
  0.873. The difference is the rotation-invariant Im ψ*∂₃ψ part of the DMI identified in Sec. 1. The ramps keep
  τ_ref ≡ |E_DMI| = 0.09643 (κ = 0.5) as a fixed unit, chosen before any ramp. The true rigid threshold is
  0.953 τ_ref.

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
- τ is ramped linearly 0 → 1.5 τ_ref → 0 over a total time T. τ_ref = |E_DMI| is a fixed unit (≈ the rigid threshold; 0.953 τ_ref exactly, see erratum), fixed before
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

## 6. Follow-up (2026-12-06): barrier top by the string method, and ramps at six rates

Scripts: [`physics/spin_orbit_string.py`](physics/spin_orbit_string.py) (string method) and
[`physics/spin_orbit_followup.py`](physics/spin_orbit_followup.py) (analysis). Results:
[`physics/spin_orbit_followup_results.txt`](physics/spin_orbit_followup_results.txt). Plots:
[`physics/spin_orbit_path.png`](physics/spin_orbit_path.png) and
[`physics/spin_orbit_ramp_rates.png`](physics/spin_orbit_ramp_rates.png). All runs use κ = 0.5. The κ = 0.25 path was not
run (time).

### 6.1 Why a closed loop has a real barrier

**CITED:** Krusch & Speight hep-th/0503067 (fetched 2026-12-06). π₁ of the Q-sector configuration space is Z₂, and the
2π rotation loop is noncontractible for odd Q.

**DERIVED:** for the axial knot, internal rotation by a equals spatial rotation by −a. So the 2π internal-phase slip
(the minimum back to itself) is a noncontractible loop for Q = 1. Its lowest possible maximum is a genuine min-max saddle
with E > E₀, because the set of minima (translations) is contractible. The string runs therefore look for the lowest
loop in that class. On the lattice this topology holds only approximately.

### 6.2 String method

Method:
- Closed path from n₀ to n₀, with images started from the rigid phase rotation 2πk/K.
- Each step is a G-metric gradient step per image, then the images are re-spaced to equal L² arclength.
- Nothing else is constrained.
- The algorithm is the simplified string method of E, Ren and Vanden-Eijnden (2007, not fetched; only the algorithm is
  used).

Initialisations (ASSUMED): unperturbed; random noise 0.01; and two symmetry-breaking seeds, a(x) = 2πk/K +
(π/2) sin(πk/K) g(x), with g = tanh(z/0.7) or g = tanh((ρ − ρ_ring)/0.7).

| run (grid A unless noted) | K | iterations | barrier (top image) | parabolic top | / rigid barrier 0.18386 | coherence at saddle | Q along path |
|---|---|---|---|---|---|---|---|
| unperturbed | 12 | 500 | 0.16925 | 0.16925 | 0.921 | 0.690 | 0.99998–1.00000 |
| unperturbed | 18 | 300 | 0.16923 | 0.16923 | 0.920 | 0.690 | (checked at start only) |
| noise 0.01 | 12 | 700 | 0.16925 | 0.16925 | 0.921 | 0.690 | 0.99998–1.00000 |
| seed z | 12 | 300 | 0.16924 | 0.16926 | 0.920 | 0.690 | (start only) |
| seed ρ | 12 | 1000 | 0.16587 | 0.16924 | 0.902 (top falls between images) | 0.681 | 0.99998–1.00000 |
| **seed ρ** | **18** | **1000** | **0.16917** | **0.16930** | **0.920** | **0.687** | **0.99998–1.00000** |
| **grid B (63³, h = 0.16)**, unperturbed | 12 | 400 | **0.15468** | 0.15468 | **0.791** (rigid B = 0.19548) | 0.659 | 1.00000 |

- **Relaxed barrier (DERIVED, grid A): ΔE = 0.1692 ± 0.0001 = 0.920 of the rigid barrier.** This holds across image
  count (K = 12 → 18) and all four starting paths. The last-checkpoint drift is ≤ 6×10⁻⁵, though the residual is not
  driven to a tolerance.
- **Q stays 1** (≥ 0.99998) at every image.
- **Saddle character: a coherent rotation.**
  - The saddle sits at c ≈ c₀ + 180°, the opposite handedness.
  - The phase advances smoothly through 360° along the path.
  - Phase coherence |S|/|S₀| falls only to 0.68–0.69, because the twist spreads moderately.
  - There is no localized twist, no |S| → 0, and no partial unwinding (min n₃ ≈ −1 at every image).
  - The asymmetric seeds relaxed back onto the same symmetric saddle.
- **Grid convergence: not converged.** Grid B gives 0.1547 (0.79 of its rigid 0.1955), which is −8.6 % in barrier
  height. The barrier is positive on both grids. The continuum value is UNVERIFIED; a grid-C run is needed.
- **Rule check:** the barrier is positive and converged in image count, with Q ≈ 1, so it **counts on grid A**. It is
  **not grid-converged**.
- **Correction to Sec. 2:** the low "escape" energies there (0.054 at κ = 0.5) came from states with |S| ≈ 0. None of
  the string runs, including the seeded ones, found a 2π loop through such states. Those states are not on a lower
  noncontractible loop; they are a failure of the global-phase constraint.

### 6.3 Torque ramps at six rates (protocol and running criterion unchanged from fd6e40c)

| T | rate r = 3/T (τ_ref per unit time) | release, up (τ/τ_ref) | relock, down | gap | sampling ± | Q at end |
|---|---|---|---|---|---|---|
| 20 | 0.150 | 0.975 | 0.300 | 0.675 | 0.075 | 1.000000 |
| 40 | 0.075 | 0.787 | 0.337 | 0.450 | 0.037 | 1.000001 |
| 60 | 0.050 | 0.700 | 0.325 | 0.375 | 0.025 | 1.000001 |
| 120 | 0.025 | 0.612 | 0.400 | 0.212 | 0.013 | 1.000000 |
| 180 | 0.0167 | 0.583 | 0.383 | 0.200 | 0.008 | 1.000000 |
| 360 | 0.0083 | 0.542 | 0.013 | 0.529 | 0.004 | 1.000002 |

τ_ref = |E_DMI| = 0.09643 (fixed unit). The rates span 18×.

- **Threshold from the path (DERIVED):** the maximum finite-difference dE/dc along the K = 18 string is
  F_c = 0.0820 = 0.851 τ_ref.
  - **Release happens below this threshold for 5 of 6 rates** (0.54–0.79 τ_ref).
  - The fold-law overshoot (F_release − F_c) is therefore negative, and **no fold fit against the path threshold is
    possible.**
- **What actually releases (DERIVED from the ramp histories):**
  - The running criterion is triggered by coherence falling below 0.6 |S₀|, not by passing the saddle.
  - The energy above E₀ never exceeds 0.094–0.100 during any run, which is well below the 0.169 saddle.
  - By the Z₂ argument (6.1), none of these "slips" can be a genuine noncontractible 2π rotation (conditional on the
    string saddle being the global min-max).
  - They are the drive −τc winding the measured phase around the |S| = 0 singularity of the global-phase coordinate,
    while the knot deforms (|S| ≈ 0.2–0.3) and keeps Q = 1.
  - **The global-phase torque does not drive the physical slip.** The ramp tests a deformation instability of the driven
    knot.
- **FITTED (free threshold):** release = F + A r^p gives F = 0.482 ± 0.007 τ_ref and p = 0.734 ± 0.039 (leave-one-out
  range 0.707–0.799).
  - The delay exponent (release − F)/r ∝ T^(1−p) is **0.27 ± 0.04**.
  - The fold expectation (overdamped, delay ∝ T^(1/3), overshoot ∝ r^(2/3)) is 1.7σ away.
  - The pitchfork expectation (delay ∝ T^(1/2)) is 6σ away.
  - So it is fold-like within 2σ, but the "fold" belongs to the deformation branch at F ≈ 0.48 τ_ref, not to the 0.85
    τ_ref rotation saddle. It is **not** a test of the barrier-switch premise P1.
- **Hysteresis vs lag:**
  - From T = 20 to 180 the gap shrinks (0.68 → 0.20) and relock rises (0.30 → 0.40), which looks like ramp lag.
  - At T = 360 the knot stays in a low-coherence running state (|S| ≈ 0.2) on the way down until τ ≈ 0.1 τ_ref, so the
    gap jumps back up to 0.53.
  - The 3-parameter fit gap = g₀ + B r^q does not converge (g₀ is unconstrained). A pure power law with g₀ = 0 gives
    q = 0.21 ± 0.21 (FITTED), which is not significant.
  - **Verdict: undetermined.** Relock is non-monotonic in rate, so the gap neither extrapolates cleanly to zero (lag)
    nor to a fixed nonzero value. The T = 360 behaviour suggests a long-lived deformed driven state (UNVERIFIED), and it
    is again tied to the ill-posed drive.

### 6.4 Updated verdict

- **The DMI lock is real on grid A:** a coherent-rotation saddle at 0.169 (92 % of rigid), image-count converged, with
  Q = 1 along the whole slip path.
- On grid B the barrier is 0.155 (79 % of rigid). It is still positive, but its height is not converged.
- The torque-ramp protocol is unsuitable for measuring release from this barrier. It releases a deformation mode at
  about 0.5 τ_ref instead, so its fold-like exponent (0.27 ± 0.04, FITTED) and hysteresis say nothing about the lock.
- A physical drive is needed: a rotating DMI axis, or a rotating in-plane field, which couples to the knot as a whole.

**Not run:**
- κ = 0.25 path.
- Grid-B seeded string; grid B with K = 18; grid C.
- Climbing image (the top is resolved by K = 18 plus a parabolic estimate instead).
- Ramps with a physical drive; underdamped ramps; ramps on grid B.

## 7. Physical drive and grid convergence (2026-12-06, second follow-up)

Scripts: [`physics/spin_orbit_drive.py`](physics/spin_orbit_drive.py) (drive),
[`physics/spin_orbit_gridconv.py`](physics/spin_orbit_gridconv.py) (grid helpers) and
[`physics/spin_orbit_drive_report.py`](physics/spin_orbit_drive_report.py) (analysis). Results:
[`physics/spin_orbit_drive_results.txt`](physics/spin_orbit_drive_results.txt). Plots:
[`physics/spin_orbit_drive_ramp.png`](physics/spin_orbit_drive_ramp.png) and
[`physics/spin_orbit_barrier_grid.png`](physics/spin_orbit_barrier_grid.png). All runs use κ = 0.5 and overdamped
dynamics.

### 7.1 Drive: chosen and fixed before any run

**Option (a): the DMI's internal frame rotates about the vacuum axis by α(t)**, so E_α[n] = E₀[R_α n]. Physically, the
chiral (spin–orbit) environment that sets the knot's handedness slowly turns.
- **Exact transformation (DERIVED):** in the frame co-rotating with the DMI, the dynamics is the same G-metric flow plus
  a uniform rigid rotation Ω e₃ × n, with Ω = α̇.
- **Why it is physical:** this is the symmetry generator applied pointwise. Unlike the PHY-87 phase torque −τc, it has
  no 1/|S| singularity and does not wind the measured phase directly; the knot has to lag the frame and climb the
  landscape.
- **Collective estimate (DERIVED):** ċ = Ω − (dE/dc)/I with I = ⟨v, Gv⟩h³ = 110.21, where v = e₃ × n₀ is the rigid
  rotation mode. This gives Ω_c(est) = F_c/(NORM·I) = 0.3323 from the string threshold F_c = 0.0820.
- **Strength set a priori (ASSUMED):** Ω ramps 0 → 1.5 Ω_c(est) → 0 over a total time T, with T = 40, 80, 120, 160,
  240, 400 and 800 (a 20× span).
- **Criterion (from the brief):** release is the moment the lag passes 180° (the saddle position); a genuine slip is
  the lag passing 360°. E − E₀, coherence and Q are recorded at those moments.

### 7.2 True static threshold (DERIVED, constant-drive bracket over 150 time units)

| Ω / Ω_c(est) | 0.85 | 0.95 | 1.05 | 1.15 | 1.20 | 1.25 | 1.35 |
|---|---|---|---|---|---|---|---|
| outcome | locked, lag 50.5° | locked, 58.5° | locked, 68.4° | locked, 85.9° | slips (first 180° at t = 72.8) | slips (t = 38.8) | slips (t = 23.4) |

- **Ω_c,true = 1.175 ± 0.025 Ω_c(est).** The rigid-mode friction I underestimates the real (deforming) knot's
  resistance by about 18 %.
- As a cross-check, Ω/sin(lag) from the locked runs gives 1.10–1.13 (ASSUMED sinusoidal well).

### 7.3 Ramps: genuine releases over the barrier

| T | rate dΩ/dt (Ω_c(est) per unit time) | released? | release Ω/Ω_c(est) (lag 180°) | on | max E − E₀ before release | min coherence | 2π slips | last slip on the down-ramp | Q range |
|---|---|---|---|---|---|---|---|---|---|
| 40 | 0.075 | **no** (max lag 96°) | — | — | 0.093 | 0.79 | 0 | — | 1.00000 |
| 80 | 0.0375 | yes | 1.162 | down | 0.1695 | 0.67 | 1 | 1.162 | 0.99998–1.00000 |
| 120 | 0.025 | yes | 1.385 | down | 0.1704 | 0.64 | 1 | 1.385 | 1.00000 |
| 160 | 0.0187 | yes | 1.466 | down | 0.1723 | 0.62 | 1 | 1.466 | 0.99999–1.00000 |
| 240 | 0.0125 | yes | **1.448** | up | 0.1756 | 0.59 | 2 | 1.227 | 1.00000 |
| 400 | 0.0075 | yes | **1.364** | up | 0.1763 | 0.58 | 3 | 1.273 | 0.99999–1.00000 |
| 800 | 0.00375 | yes | **1.290** | up | 0.1764 | 0.58 | 6 | 1.214 | 1.00000 |

- **A genuine release over the barrier happens (DERIVED).**
  - In every run with T ≥ 80, E − E₀ climbs to 0.170–0.176. That is above the grid-A string upper bound (0.169) and
    above the grid-B/C saddle estimates (0.155 and 0.161).
  - The orientation then really advances by 2π, Q stays at 0.99998–1.00000, and the knot relocks into the same well
    after each slip.
  - Switching is **step-like: discrete 2π slips**, from 1 at fast ramps up to 6 at T = 800.
- **Coherence > 0.8 is never met during a slip** (minimum 0.58–0.67). This cannot be met by any over-the-barrier path:
  the saddle itself has coherence 0.66–0.69 (string and pinned point). The criterion as written is too strict. The knot
  stays knotted, with min n₃ ≈ −1, and is not unwinding.
- At fast ramps (T ≤ 160) the release comes after the drive peak, on the down-ramp. Those runs are not quasi-static.

### 7.4 Delay exponent (FITTED)

Delay is measured from the moment the drive crosses Ω_c,true on the up-ramp to the moment the lag passes 180°, and fitted
as delay = B r^(−β) over all 6 releasing rates:

| threshold used (Ω_c(est) units) | β | vs fold 1/3 | vs pitchfork 1/2 |
|---|---|---|---|
| 1.175 (mid) | **0.258 ± 0.024** | −3.2σ | −10σ |
| 1.15 (low end) | 0.326 ± 0.028 | −0.3σ | −6σ |
| 1.20 (high end) | 0.171 ± 0.020 | −8σ | −17σ |

- The 3 up-ramp releases alone, against the mid threshold, give β ≈ 0.28 (overshoot slope ≈ 0.72; computed by hand
  from the table).
- **Verdict:** β = 0.26 ± 0.02 (stat) +0.07/−0.09 (threshold). Fold-like, and within the threshold bracket of 1/3.
  **The pitchfork (1/2) is excluded at ≥ 6σ for every threshold in the bracket.**
- This is consistent with a saddle-node (washboard) depinning of a single well, the fold law assumed in premise P1.
  The bracket on the static threshold dominates the error.
- Caveats: grid A only, overdamped dynamics, no noise.

### 7.5 Hysteresis vs lag

- Release on the up-ramp minus the last slip on the down-ramp gives a gap of 0.221, 0.091 and 0.076 Ω_c(est) at
  r = 0.0125, 0.0075 and 0.00375.
- Both ends stay **above** Ω_c,true = 1.175 and approach it from above as the ramp slows, as overdamped
  saddle-node depinning predicts with no bistability.
- **No true hysteresis is seen. The behaviour is consistent with ramp lag** (gap shrinking toward 0). An extrapolated
  g₀ is not fitted: there are only 3 up-ramp points.
- The underdamped set, where real hysteresis would be expected, was **not run** (time).

### 7.6 Barrier vs grid (κ = 0.5)

| grid | h | rigid barrier | string saddle | phase pinned at c₀+180°, relaxed | pinned / rigid |
|---|---|---|---|---|---|
| A | 0.20 | 0.1839 | 0.1692 (plain-gradient string, upper bound) | 0.1424 plateau (iterations 500–1500, coherence 0.66), then rolls off to 0.135 at coherence 0.50 (not converged) | 0.77 (plateau) |
| B | 0.16 | 0.1955 | **0.1540** (seeded, 18 images, 600 iterations, drift 7×10⁻⁴); 0.1547 (unperturbed, 12 images) | **0.1547** (residual 1.1×10⁻³, coherence 0.66, Q = 1.0000) | **0.791** |
| C | 0.13 | 0.2018 | — | **0.1609** (3000 iterations, residual 3.5×10⁻⁴, coherence 0.665, Q = 1.0000) | **0.797** |

Bases: A residual 2.7×10⁻³; B refined to 2.3×10⁻³ (6000 iterations); C started from B, 4000 iterations, residual
2.0×10⁻³, Q = 1.0000.

- **Correction to Sec. 6.** The grid-A string value 0.1692 was not converged. Its plain gradient flow is slow, and the
  heavy-ball phase-pinned relaxation reaches 0.142 at the same symmetric point. On grid B the pinned point and the string
  agree (0.1547 vs 0.1540). So the grid-A "0.92 of rigid" ratio is withdrawn; the better estimate is about 0.77–0.79.
- **Trend:** the barrier/rigid ratio settles at **0.79–0.80 on B and C**. The absolute barrier rises with refinement
  (0.142 → 0.155 → 0.161, as does the rigid barrier). So the absolute height is **not converged**, but it is positive
  and growing.
- On grid A, the phase-pinned state at c₀ + 180° loses coherence (0.5) and keeps falling. This is the coarse-grid
  low-coherence channel seen before. It does not appear on B within 3000 iterations.

### 7.7 Updated verdict

- With a physical drive (the chiral frame rotating), **the DMI-locked knot does what the target needs**: it stays
  trapped below a static threshold Ω_c,true; releases over a real barrier in discrete 2π steps with Q = 1; and relocks
  into the same well.
- The release delay follows a **fold-like law: β = 0.26 ± 0.02 (+0.07/−0.09), pitchfork excluded**.
- What it does **not** give: several distinct locked directions (one handedness only), true hysteresis in overdamped
  dynamics, or a converged absolute barrier.
- Grid-A drive numbers carry the grid-A barrier error, which is about 10 % below grid B/C.

**Not run:**
- Underdamped ramps.
- Drive ramps on grid B.
- A finer threshold bracket (between 1.15 and 1.20).
- A heavy-ball string or climbing image.
- A grid-C string (only the phase-pinned single point was run).
- κ = 0.25 and 0.75 drives.

## 8. Inertia test: does a true up/down gap survive at low rate? (lean run, PRELIMINARY)

Script [`physics/spin_orbit_inertia.py`](physics/spin_orbit_inertia.py), results
[`physics/spin_orbit_inertia_results.txt`](physics/spin_orbit_inertia_results.txt), plot
[`physics/spin_orbit_inertia.png`](physics/spin_orbit_inertia.png). One question, one pass, grid A, κ = 0.5, M = 1.

- **Model (DERIVED):** same rotating-DMI-frame drive as Sec. 7, but second-order dynamics n_tt = −P∇E_α − η n_t (mass
  density 1, plain gradient, dt = 0.02, as PHY-83 underdamped).
- **Damping (ASSUMED, one value, not scanned):** η = 0.2. The rotor has I₀ = 71.2 and stiffness ≈ F_c/NORM = 25.9, so
  ω₀ ≈ 0.6 and η = ω₀/3 gives Q ≈ 3: clearly underdamped, but not ringing indefinitely.
- **Drive scale (a priori, ASSUMED):** Ω ramps 0 → 1.5 Ω_ud → 0, with Ω_ud = (F_c/NORM)/(η I₀) the rigid-friction estimate.
  The true inertial threshold turned out lower (see below). Ramp times T = 50, 100, 200, 400.
- **Release** = first time the lag passes 180° on the up-ramp. **Recapture** = Ω at the last odd-multiple-of-180° crossing
  on the down-ramp. Both definitions are fixed from Sec. 7.

| T | rate (Ω_ud per time) | release Ω/Ω_ud | recapture | gap | 2π slips | Q range |
|---|---|---|---|---|---|---|
| 50 | 0.0600 | 0.744 | 0.720 | 0.024 | 11 | 1.00000 |
| 100 | 0.0300 | 0.708 | 0.336 | 0.372 | 24 | 1.00000 |
| 200 | 0.0150 | 0.675 | 0.447 | 0.228 | 48 | 1.00000 |
| 400 | 0.0075 | 0.643 | 0.387 | 0.257 | 98 | 0.99998–1.00001 |

- Q stays 1 throughout, and the energy exceeds the saddle (max E − E₀ = 0.25–0.33). Every run slips many times.
- **Extrapolation (FITTED, preliminary):**
  - A linear fit in rate over all four gives gap(0) = 0.34 ± 0.11 Ω_ud, but the T = 50 point is a fast-ramp outlier that
    leverages the fit.
  - Over the three slowest rates the gap is flat, not shrinking: mean 0.29 ± 0.04 (standard error of three
    points, FITTED). The overdamped runs went 0.22 → 0.09 → 0.08.
  - Release still falls slowly with rate (0.74 → 0.64), while recapture sits near 0.34–0.45.
- **Verdict: preliminary, leaning true hysteresis.** With inertia, the up/down gap stays at about 0.25–0.35 Ω_ud as the rate
  falls 8×, as a Stewart–McCumber-type retrapping gap would. It is not proven, because:
  - the recapture values are noisy (0.34, 0.45, 0.39), with no monotone trend;
  - the lowest rate is only 8× below the fastest;
  - one damping value was tried;
  - rates this low still have release drifting down, so an exact zero-rate gap is not established.
- **Caveats:** grid A only (barrier ~10 % low vs B/C); no noise; the true inertial threshold is below the Ω_ud estimate
  (release at 0.64–0.74); grid B was **not** run because the result is promising but not clean enough to justify it.
  **Not run:** a second η, a quasi-static recapture scan with constant-Ω holds, noise.

## 8.1 Firm-up of the inertia gap (lean, PRELIMINARY)

Script [`physics/spin_orbit_inertia_robust.py`](physics/spin_orbit_inertia_robust.py) (runs from `spin_orbit_inertia.py`),
results [`physics/spin_orbit_inertia_robust_results.txt`](physics/spin_orbit_inertia_robust_results.txt), plot
[`physics/spin_orbit_inertia_robust.png`](physics/spin_orbit_inertia_robust.png). Same setup as Sec. 8 (grid A, κ = 0.5,
η = 0.2 ASSUMED, rates in Ω_ud per time). Added: a slower rate, T = 800 (rate 0.00375), and repeats with perturbed initial
fields.

| rate | n runs | release | recapture | gap |
|---|---|---|---|---|
| 0.0600 | 1 | 0.744 | 0.720 | 0.024 |
| 0.0300 | 1 | 0.708 | 0.336 | 0.372 |
| 0.0150 | 4 (unperturbed + 3 kicks of 3×10⁻²) | 0.675 ± 0.000 | 0.447 ± 0.000 | 0.228 ± 0.000 |
| 0.0075 | 2 (unperturbed + 1 kick of 10⁻⁴) | 0.643 ± 0.000 | 0.387 ± 0.000 | 0.257 ± 0.000 |
| 0.00375 | 3 (kicks of 10⁻⁴) | 0.618 ± 0.000 | 0.419 ± 0.000 | 0.199 ± 0.000 |

- **Reproducibility (DERIVED from the runs): the recapture is exactly reproducible.** All repeats agree to the printed
  3 digits, even with a 3×10⁻² random kick to the initial field (lag histories agree to about 10⁻⁴ relative). The
  dynamics is deterministic and damped, so a kick relaxes before the drive acts, and the "scatter" of 0 is not a real
  noise estimate. **True independent scatter is UNVERIFIED: it needs thermal or driven noise, which was not run.**
- The 3×10⁻² kicks temporarily lowered the initial Q checkpoint (0.998 at t = 0) before relaxing back to 1. Q is
  1.0000 ± 0.0001 at every later checkpoint in all runs.
- **Gap versus rate:** 0.372, 0.228, 0.257, 0.199 for the four slowest rates. Release keeps falling (0.708 → 0.618) and
  recapture stays at 0.34–0.45, so the gap does not close within 8×; it shrinks slowly.
- **Extrapolation (FITTED, unweighted linear in rate; error from rate-to-rate residuals, since run scatter is 0):**
  - Rates ≤ 0.03 (4 points): gap(0) = **0.18 ± 0.03** (2 degrees of freedom).
  - Rates ≤ 0.015 (3 points): gap(0) = **0.21 ± 0.05** (1 degree of freedom).
  - Both are nonzero at about 5σ (4 points) and 4σ (3 points).
  - The mean of the three slowest rates is 0.23, with a spread of means of 0.04.
- **Verdict: preliminary, leaning true hysteresis, now somewhat firmer.** The gap is repeatable, shrinks more slowly than
  the overdamped case did (0.22 → 0.08), and extrapolates to a nonzero 0.18–0.21 Ω_ud. The linear form is ASSUMED; a
  slowly closing gap (for example logarithmic in rate) cannot be excluded by 8× of range.
- **Caveats:**
  - Recapture is not monotone in rate (0.336, 0.447, 0.387, 0.419).
  - The errors have 1–2 degrees of freedom.
  - The perturbations were deterministic-relaxing.
  - One η and grid A only.
  - **Not run:** 0.0019 (about 30 minutes of wall time), noise, a second η, grid B.

## 8.2 Thermal noise on the underdamped gap (lean, PRELIMINARY)

Script [`physics/spin_orbit_noise.py`](physics/spin_orbit_noise.py) (variant of `spin_orbit_inertia.py`), analysis
[`physics/spin_orbit_noise_report.py`](physics/spin_orbit_noise_report.py), results
[`physics/spin_orbit_noise_results.txt`](physics/spin_orbit_noise_results.txt), plot
[`physics/spin_orbit_noise.png`](physics/spin_orbit_noise.png). Wall time about 6 minutes (8 runs in parallel).

- **Noise model (DERIVED, with a stated limit):** a Langevin kick on the collective rotor mode only, with the FDT-consistent
  rotor kick dω = √(2 η kT dt / I₀)·ξ (mass I₀ = 71.2, friction η = 0.2). The other modes stay at T = 0.
- **Why not field-level noise (DERIVED estimate):** equipartition on all 51³ × 2 lattice modes at kT = 0.02 × barrier
  would put about 10⁵ unnormalised energy units into the field, against a knot energy of about 380. It would melt the knot
  and say nothing about the lock. The rotor-only choice therefore tests thermal escape over the phase barrier, not
  field-level thermodynamics (UNVERIFIED that other modes would not matter).
- **Temperatures (ASSUMED):** kT = 0.02 and 0.05 × the grid-A rigid barrier 0.18386, i.e. kT = 0.0037 and 0.0092 in
  normalised units. 4 independent noise seeds each. One rate only (0.015, T = 200), to fit the budget.

| kT / barrier | n | release | recapture | gap | Q |
|---|---|---|---|---|---|
| 0 (Sec. 8, deterministic) | 4 identical | 0.675 | 0.447 | 0.228 | 1.0000 |
| 0.02 | 4 | 0.678 ± 0.022 | 0.466 ± 0.046 | 0.212 ± 0.042 | ≥ 0.99999 |
| 0.05 | 4 | 0.674 ± 0.033 | 0.472 ± 0.020 | 0.202 ± 0.023 | ≥ 0.99998 |

(± is the sample standard deviation of the 4 seeds; standard errors of the gap are 0.021 and 0.012.)

- **Real scatter (DERIVED from the runs):** about 0.02–0.03 in release and 0.02–0.05 in recapture, per run. Every run
  slipped 47–51 times with Q = 1.
- **Gap survives, shrinks only slightly:** 0.228 (T = 0) → 0.21 ± 0.04 → 0.20 ± 0.02. The shift is within 1–1.5σ of the
  seed scatter, so no thermal closing is detected at these temperatures. The small shrinkage is the expected sign
  (UNVERIFIED as real). Recapture rises a little (0.447 → 0.47) while release stays put.
- **Verdict: preliminary, the nonzero gap survives small rotor noise** (gap more than 8σ from zero in standard errors at
  both temperatures). **Not shown:** a rate-to-0 extrapolation under noise (one rate only), which is exactly where activated
  escape should erode a gap. Larger kT (≥ 0.1 barrier) was not run.
- **Caveats:** rotor-only noise; grid A, η = 0.2, one rate; 4 seeds; no field-level thermal test, no second rate, no
  grid B.

## 8.3 Does thermal escape erode the gap at slow rates? (lean, PRELIMINARY)

Script [`physics/spin_orbit_noise_slow_report.py`](physics/spin_orbit_noise_slow_report.py) (runs from
`spin_orbit_noise.py`), results [`physics/spin_orbit_noise_slow_results.txt`](physics/spin_orbit_noise_slow_results.txt),
plot [`physics/spin_orbit_noise_slow.png`](physics/spin_orbit_noise_slow.png). Same noise as Sec. 8.2 (rotor-only
Langevin, FDT with η = 0.2), kT = 0.05 × the grid-A rigid barrier (ASSUMED), grid A, κ = 0.5. Seeds: 4 at rate 0.015
(from 8.2), 3 at 0.0075, 2 at 0.00375. Wall time for the new runs: 18 minutes, over the 10–15 minute budget, because the
slowest runs are long (T = 800, 40,000 steps).

| rate | seeds | release | recapture | gap (mean ± std) | deterministic gap | Q min |
|---|---|---|---|---|---|---|
| 0.015 | 4 | 0.674 ± 0.033 | 0.472 ± 0.020 | **0.202 ± 0.023** | 0.228 | 0.99998 |
| 0.0075 | 3 | 0.642 ± 0.014 | 0.443 ± 0.041 | **0.199 ± 0.036** | 0.257 | 0.99999 |
| 0.00375 | 2 | 0.570 ± 0.002 | 0.376 ± 0.056 | **0.193 ± 0.058** | 0.199 | 0.99993 |

- **The gap does not trend toward zero under noise.** It is 0.20, 0.20, 0.19 across a 4× rate range. Over the same range
  the noisy gap sits at 0.88, 0.77 and 0.97 of the deterministic gap, with no monotone shrinking.
  - Release falls with rate (0.67 → 0.57), as in the deterministic runs.
  - Recapture falls too (0.47 → 0.38), so the difference stays constant.
- **Extrapolation (FITTED, a trend only):** linear in rate, unweighted, 3 rates, 1 degree of freedom: gap(0) = 0.19, slope
  0.7 ± 0.2. The formal error of ±0.002 is not credible (1 degree of freedom, and the per-rate standard errors are
  0.012, 0.021 and 0.041). A fair uncertainty is about ±0.04 (ASSUMED, the largest per-rate standard error).
- **Q:** 1.00000 to 0.99993 at every checkpoint, with 95–201 slips per run.
- **Verdict: preliminary, the gap survives at the slowest rates tested at this kT.** There is no sign of thermally activated
  erosion over a 4× rate range. The per-rate scatter is large enough (0.02–0.06) that a decline of up to about 0.05 could be
  hidden, and the n = 2 point is weak.
- **Caveats:** rotor-only noise; one temperature (0.05 × barrier, so activation is weak: the activation exponent is
  barrier/kT ≈ 20); grid A; one η; the slowest rate has only 2 seeds. Not run: higher kT, field-level noise, rates below
  0.00375.
