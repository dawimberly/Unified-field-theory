# 3D hopfion unlocking (depinning) simulation (PHY-83, 2026-12-05)

- **Question:** paper v5.9 Sec. 8 predicts the release delay D ∝ T_r^(1/3). That rests on premise P1 (ASSUMED): release is a switch over a barrier, i.e. a fold (saddle-node). Does a real 3D hopfion, locked on a defect and then pushed by a ramped drive, release through a fold? Which delay exponent comes out?
- **Builds on:** [ramp-time-law](ramp-time-law-2026-12-05.md) (PHY-79): an overdamped fold gives p = 1/3, an inertial fold 1/5, and noise can invert the trend. [hopfion-nucleation](hopfion-nucleation-3d-2026-12-02.md): the validated Skyrme–Faddeev stencil.
- **Script:** [physics/hopfion_unlocking_3d.py](physics/hopfion_unlocking_3d.py) (numpy + numba + scipy). **Results:** [physics/hopfion_unlocking_3d_results.txt](physics/hopfion_unlocking_3d_results.txt). **Raw JSON:** [physics/data/hopfion_unlocking_3d/](physics/data/hopfion_unlocking_3d/). **Plots:** [statics](physics/hopfion_unlocking_3d_statics.png), [delays](physics/hopfion_unlocking_3d_delay.png).
- **Labels:** DERIVED, CITED (fetched 2026-12-05), ASSUMED, FITTED, UNVERIFIED. Nothing was tuned toward 1/3.

## 0. Verdict (plain)

1. **No fold in this model.** The pinned hopfion never reaches a translational depinning threshold in the range we could reach. Along the fixed-P (constrained) path, the restoring force F = dE₀/dP climbs monotonically: to F = 0.611 on the untilted branch (dF/dP ≥ 0.0052), and to F = 0.656 on the tilted branch (dF/dP ≥ 0.0051). Neither branch has a maximum, so there is no fold (DERIVED, grid A). Under drive, the hopfion stretches and inflates rather than slipping off the defect: M = ∫(1−n₃)/2 rises from 35 to 56, E₀ climbs past the free-hopfion energy, and Q stays at 1.000.
2. **The first instability is a symmetry-breaking tilt, which is a pitchfork, not a fold.** The untilted pinned state (ring normal along z) goes unstable at F_p ∈ [0.320, 0.342] (DERIVED bracket; FITTED linear extrapolation 0.325). The unstable mode is antisymmetric under z → −z: the ring centroid leaves the z = 0 plane and the ring tips over. Meanwhile the branch carries on smoothly through F_p (dF/dP > 0, no turning point). A fold, by contrast, ends its branch, with the soft mode inside the branch's own symmetry sector. So this is a pitchfork. Past F_p, the hopfion jumps to a separate tilted branch: ring normal ≈ (−0.90, 0, 0.43), centroid z = 0.39. That branch has lower energy for all F ≳ 0.30, and from F ≈ 0.29 up the two branches coexist. The transition is therefore subcritical, or first-order. **After the jump the hopfion is still locked.** "Release" here is a reorientation from one locked state to another.
3. **Delay exponent through that transition (underdamped, η = 0.01, grid A): p = 0.26 ± 0.01 (FITTED, σ = 10⁻⁴), with a systematic range of 0.26–0.32.** Over T_r = 30–1000 (1.5 decades), local slopes are 0.27, 0.25, 0.25. A fit with a free threshold, t_hit = aT_r + AT_r^p, gives p = 0.261 ± 0.012 and puts the threshold at F_p = 0.3242 ± 0.0011. That agrees with the static estimate of 0.325, two independent ways. Cutting the noise to σ = 10⁻⁶ makes the delay 1.30–1.39× longer and gives p = 0.28. The delay is set by the noise seed, as a dynamic pitchfork's must be. Taking the threshold at the ends of the static bracket moves p to 0.30–0.32 (lower end) or makes it ill-defined (upper end).
4. **Overdamped exponent: not determined.** Only one valid overdamped ramp finished: T_r = 300, D = 541 at |z_c| > 0.05. Overdamped gradient flow in 3D costs about 10× more per unit time here. Runs at T_r = 1000 and 3000 were still going when the session ended.
5. **Two resolutions.** Grid A is 51³ with dx = 0.20; grid B is 63³ with dx = 0.16, in the same ±5 box. Free hopfion energy is 1.2076 on A and 1.2222 on B, against Sutcliffe's 1.204 (CITED); that is +0.3% and +1.5%. Static positions at fixed F agree to 0.5% (X_B − X_A = −0.005 to −0.007). The tilt threshold has **not** converged: B is more unstable, with λ = −0.041 against −0.032 at F = 0.513 and −0.049 against −0.040 at F = 0.563, and its 2-point extrapolation gives F_p ≈ 0.25 against 0.325 on A. The pitchfork character, meaning the antisymmetric unstable mode on a smooth branch, is the same on both grids. The threshold value depends on resolution at the 20–25% level. No ramps were run on grid B.

**Meaning for paper Sec. 8 / P1.** This is the first concrete 3D field model of lock and release, and it does **not** support P1 as written. Here the release-like event is a symmetry-breaking (pitchfork) instability. It is not a barrier fold. Its slow-passage delay is controlled by noise or imperfection: in the dynamic-pitchfork literature it scales as √(ε|log σ|) for overdamped motion (CITED Berglund & Gentz), so the overdamped prediction is p = 1/2 with a log of the noise. Our inertial WKB estimate is p = 1/3 times (log)^(2/3) (DERIVED below). The measured underdamped exponent of 0.26–0.32 is close to 1/3. But in this model it comes from an inertial pitchfork, not from an overdamped fold. **So a measured 1/3 would not single out the fold.** In this model its size also depends on the noise level. Sec. 8's T_r^(1/3) law stays a conditional prediction for a fold. This simulation gives no evidence that hopfion release is a fold. It shows that at least one natural lock-and-release setup is not one. Suggested paper action, for Dan to decide (the paper was not edited): state in Sec. 8 that P1 failed its first concrete 3D test, and list the pitchfork alternatives: p = 1/2·log (overdamped) or ≈ 1/3·log^(2/3) (inertial), noise-dependent.

## 1. Model (ASSUMED unless marked)

- Energy (CITED Sutcliffe arXiv:0705.1468, eq. 2.1): E = (1/32π²√2) ∫ [∂ᵢn·∂ᵢn + ½|∂ᵢn × ∂ⱼn|²] d³x, with n → e₃. The Q = 1 A₁,₁ energy is 1.204 at Δx = 0.1 on 151³ with Dirichlet boundaries (Table 1). Sutcliffe calls this a ~1% underestimate of a true value ≈ 1.21.
- Lock: V_pin = −U₀ exp(−r²/2w²)(1−n₃)/2, a local reversed Zeeman-like well, with U₀ = 3 and w = 1 in unnormalized density units.
- Drive: V_drv = −F·clip(x, −3, 3)(1−n₃)/2, a Zeeman field gradient. It saturates at |x| = 3 so the vacuum stays stable. The drive energy is exactly −F·P with P = ∫clip(x)(1−n₃)/2. So minima at fixed P trace the whole static landscape, E_F(P) = E₀(P) − FP, with Lagrange multiplier F_eff = dE₀/dP (DERIVED).
- Lattice: forward-difference σ term, four-corner Skyrme term (the repo's validated stencil), Dirichlet n = e₃ on the 2 outer layers.
- Dynamics:
  - Overdamped: gradient flow in the friction metric G = 1 − ℓ²∇² with ℓ² = 0.25 and dt = 0.02. This is a positive-definite metric, which keeps it a gradient flow.
  - Underdamped: n_tt = −P_T δE/δn − η n_t, with η = 0.01 and dt = 0.025. dt = 0.0125 gives identical growth to 4 figures (checked).
  - Noise floor at temperature T = σ²/2. Overdamped runs use displacement noise; underdamped runs use a Langevin force on the velocity (fluctuation–dissipation).

## 2. Results (DERIVED unless marked; numbers from the results file)

**Validation.**
- Grid A: free E = 1.20764 (E/1.204 = 1.0030), Q = 1.00000. Pinned, the binding is 20.71.
- Grid B: free E = 1.22216 (1.0151). Pinned, the binding is 21.14.

**Untilted constrained path (grid A, 34 points, P = 0–62.9).**
- F rises from 0 to 0.611 and X from 0 to 1.47. M goes from 35.4 to 45.2. dF/dP lies between 0.0052 and 0.0133. No fold.
- An extension point at P = 63.9 gives F = 0.623, still rising.
- Between P* = 66 and 68 the constrained state jumped to the tilted branch: F 0.611 → 0.417, E₀ 534.60 → 533.04, centroid z 0 → 0.39, and the ring normal turned from (0, 0, 1) to (−0.90, 0, 0.43).

**Tilted branch (19 points, P = 42.5–104.7).**
- F runs from 0.292 to 0.656 and keeps rising (min dF/dP = 0.0051). No fold.
- E₀ reaches 553.6, above the free hopfion's 539.4, and M grows to 55.9. Q = 1.0000.
- E_F(tilted) − E_F(untilted) at equal F: −0.02 (F = 0.30), −0.42 (0.35), −1.06 (0.40), −2.01 (0.45), −3.23 (0.50), −4.67 (0.55), −6.31 (0.60).

**Tilt-sector stability (inertial growth test; λ = −(s² + ηs)).**

| F | 0.297 | 0.320 | 0.342 | 0.366 | 0.439 | 0.513 | 0.563 |
|---|---|---|---|---|---|---|---|
| A: growth of a 10⁻⁶ seed | none | none | ×600 (weak) | λ = −0.0072 | −0.0187 | −0.0323 | −0.0403 |
| B | – | – | – | – | – | −0.0414 | −0.0491 |

- Linear fit on grid A: λ slope = −0.170, F_p = 0.325 (FITTED).
- A free power fit gives β = 1.08 ± 0.13. Near-linear softening fits a pitchfork; a fold's soft mode would go as √.
- **Superseded:** an earlier first-order "tiltrate" test seeded a z-shift and fitted its decay. It reported stability up to F ≈ 0.61 on A and β = 1.09. It missed the unstable tilt mode, which carried little of the seed. It is kept in the results file only for the record. The conclusion that the mechanism is a pitchfork does not depend on it.

**Ramps (start F₀ = 0.2551 on the stable untilted branch, v = 0.2/T_r, cap F = 1.0, delay D = t_hit − (F_p − F₀)/v with F_p = 0.325).**

| regime, σ | T_r | 30 | 100 | 300 | 1000 | p (FITTED) |
|---|---|---|---|---|---|---|
| underdamped, 10⁻⁴, \|z_c\| > 0.05 | D | 63.3 | 87.6 | 114.8 | 155.8 | 0.256 ± 0.004; free-threshold 0.261 ± 0.012 |
| underdamped, 10⁻⁴, \|z_c\| > 0.2 | D | 68.9 | 96.4 | 127.9 | 175.2 | 0.265 ± 0.003; free-threshold 0.272 ± 0.009 |
| underdamped, 10⁻⁶, \|z_c\| > 0.05 | D | – | 113.9 | 154.8 | 216.4 | 0.279 |
| overdamped, 10⁻⁴, \|z_c\| > 0.05 | D | – | – | 541.4 | (running) | not determined |

- Every jump kept Q = 1.0000.
- The quoted ± values are fit standard errors on a deterministic-plus-noise run with one seed. The honest systematic comes from the F_p bracket, the detection level and the noise level: p ≈ 0.25–0.32 for underdamped motion.
- **Rejected runs** are kept in /tmp only:
  - Underdamped ramps with displacement noise heated the lattice, and the tilt then came at fixed times.
  - Ramps started from F = 0.611 or 0.563 began on an already-unstable state. Their delays do not depend on T_r.

**Theory for comparison.**
- Overdamped dynamic pitchfork with additive noise σ and sweep ε: paths leave the unstable equilibrium during [√ε, c√(ε|log σ|)] after the bifurcation (CITED Berglund & Gentz, arXiv:math/0008208). In ramp time this gives D ∝ T_r^(1/2) |log σ|^(1/2).
- Inertial pitchfork x'' = c v s x (DERIVED, WKB): the growth exponent is ∫√(cvs) ds = (2/3)√(cv) s^(3/2). Setting it equal to L = ln(z_det/z_seed) gives D = (3L/2)^(2/3) (cv)^(−1/3) ∝ T_r^(1/3) L^(2/3). For L ≈ 8.5→13 the noise factor is (13/8.5)^(2/3) = 1.33, against 1.30–1.39 measured. The measured p ≈ 0.26 sits a little below 1/3. The likely cause (UNVERIFIED) is that slower ramps let the soft tilt mode build up more thermal amplitude before threshold, which lowers L.
- Fold exponents for contrast (REPO PHY-79): 1/3 overdamped, 1/5 inertial.

## 3. Caveats

- One pin/drive design (Zeeman-like coupling to n₃), one pin size and one hopfion orientation family. Under this drive the hopfion prefers to grow rather than translate. A drive that couples to position without rewarding growth might give a true depinning fold. Not tested.
- The tilt threshold isn't converged in resolution (A gives 0.325, B ≈ 0.25). Ramps ran on grid A only, with one noise seed per point.
- The overdamped exponent is undetermined. The underdamped range covers 1.5 decades, not 2. A T_r = 3000 run was in progress.
- Box ±5 with Dirichlet walls. At X ≈ 1.5–2 the inflated hopfion reaches |x| ≈ 3.5–4, near the drive saturation at 3 and the clamp at 4.6. That may affect the tilted branch at large P.

## 4. What remains (not done)

1. Overdamped tilt ramps at T_r = 1000 and 3000 (both started), plus 30 and 100 with the corrected start, to get the overdamped exponent. The prediction is ≈ 1/2.
2. Underdamped T_r = 3000 and 10⁴, to reach 2+ decades. Several noise seeds per T_r for error bars.
3. Grid B: the tilt threshold at F < 0.5 and the same ramp set. Ideally a third resolution (dx = 0.13) to converge F_p.
4. A depinning test with a drive that doesn't inflate the hopfion: a force coupled to the soliton centre, or a moving pin. This would check whether a translational fold exists at all.
5. Proper Hessian spectra (Lanczos is implemented in `hessian_lowest` but was too slow on a shared box).

## 5. Sources (fetched 2026-12-05)

- Sutcliffe, *Knots in the Skyrme–Faddeev model*, arXiv:0705.1468: eq. 2.1 energy, Table 1 E(Q=1) = 1.204, Δx = 0.1 on 151³, "around E = 1.21".
- Chu, Lin & Tsai, arXiv:2311.07242: saddle-node delay "proportional to the two-thirds power of the sweep rate" (the fold law, for contrast).
- Berglund & Gentz, *Pathwise description of dynamic pitchfork bifurcations with additive noise*, arXiv:math/0008208 (PTRF 122, 341 (2002)): exit during [√ε, c√(ε|log σ|)] after the bifurcation.
- y* = 2.338107410460 computed with scipy (DERIVED). REPO: PHY-79 exponents (fold 1/3 overdamped, 1/5 inertial).
