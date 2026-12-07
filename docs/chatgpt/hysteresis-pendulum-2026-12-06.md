# PHY-104: is the release/relock hysteresis just the textbook driven pendulum? (lean, PRELIMINARY)

> **Erratum 2026-12-07 (Claude review 2):** "matches" (η_c vs RCSJ) → within 14% (η_c ≈ 0.82 vs ω₀ = 0.717). See [claude-review-2-errata-2026-12-07.md](claude-review-2-errata-2026-12-07.md).

**One question:** does the PHY-87 gap (0.18–0.23 of Ω_ud at η = 0.2, Sec. 8–8.3 of
[spin-orbit-locking-2026-12-06.md](spin-orbit-locking-2026-12-06.md)) follow the generic underdamped driven-pendulum (RCSJ,
Stewart–McCumber) behaviour, so that it is set by the assumed η, or is it knot-specific? Raised by the external (Claude) review.
No τ_c paper edits. Wall time ≈ 22 min on a shared, loaded box. Labels: DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED.

Files (all in `physics/`): `pendulum_ode.py` + `pendulum_ode_results.txt`, `pendulum_static.py` + `pendulum_static_results.txt`,
`pendulum_pde.py` (full-field runs), `pendulum_report.py` + `pendulum_pde_results.txt`, plot `pendulum_scan.png`.

## 1. Mapping to Stewart–McCumber (DERIVED + CITED)

- **Source (CITED, fetched this session):** Singh, Mathey, Amico, *Hysteresis in Atomic Josephson Junctions*, arXiv:2609.19260
  (Sept 2026). Their RCSJ Eq. 4 is Ĩ = sin φ + α ∂_τφ + ∂_τ²φ with α = 1/√β_C, τ = ω_J t, and for β_C ≫ 1 the retrapping
  current is I_r/I_c ≃ 4/(π√β_C), "obtained by balancing the work done by the bias during one phase rotation against the dissipated energy".
- **Our rotor (DERIVED from the PHY-87 equations):** lag θ = α_frame − φ_rotor, imposed frame rate Ω(t). Rotor equation
  φ_tt = ω₀² sin θ − η φ_t gives **θ_tt + η θ_t + ω₀² sin θ = ηΩ + Ω̇**, i.e. exactly the RCSJ pendulum with bias
  **i = ηΩ/ω₀² = Ω/Ω_ud** (so Ω_ud is the critical "current"), **α = η/ω₀ = 1/√β_C**, **β_C = (ω₀/η)² = Q²**.
  The only difference from a constant-current sweep is the extra Ω̇ term (a ramp kick of size i̇/η).
- **ω₀ (DERIVED from PHY-87 output):** ω₀² = Ω_ud·η = 0.514, ω₀ = 0.717, so η = 0.2 means **β_C = 12.9 (Q = 3.6)**. Note: the PHY-87 text
  quoted ω₀ ≈ 0.6 (Q ≈ 3) from "F_c/NORM = 25.9"; the code constants (F_c = 0.0820, NORM = 1/(32√2π²)) give 36.6, hence 0.717. Minor, but the text number was off.
- **Sine potential is ASSUMED** (the real rigid-rotor torque is not exactly sinusoidal; the relaxed barrier is ≈ 0.3 of the rigid one on grid A, from the barrier-grid results).

## 2. Pure pendulum (DERIVED, numerical)

Constant-bias retrapping current by bisection (`pendulum_static_results.txt`):

| α = η/ω₀ | β_C | i_r (numeric) | 4α/π (CITED asymptote) | ratio |
|---|---|---|---|---|
| 0.05 | 400 | 0.0636 | 0.0637 | 0.999 |
| 0.20 | 25 | 0.2521 | 0.2546 | 0.990 |
| 0.50 | 4.0 | 0.597 | 0.637 | 0.94 |
| 0.90 | 1.23 | 0.920 | 1.146 | 0.80 |
| 1.10 | 0.83 | 0.992 | 1.401 | 0.71 |

- The cited 4/(π√β_C) law is reproduced (within 1 % for β_C ≥ 25). **Hysteresis vanishes at α_c ≈ 1.15 (β_C,c ≈ 0.76, η_c ≈ 0.82 here).**
  The numerical value is limited by the very slow approach to the homoclinic orbit (±0.05 in α); I did not fetch a literature value, so none is quoted.
- Pendulum prediction at the PHY-87 value η = 0.2 (β_C = 12.9): i_r = 0.35, i.e. a **quasi-static gap 1 − i_r = 0.65** of Ω_ud.
  Driven with the same T = 200 ramp, the ODE gives release 1.08, recapture 0.35 (gap 0.73).

## 3. Full-field damping scan (DERIVED, deterministic, grid A, κ = 0.5, T = 200, one run per η)

Same code as PHY-87 with η a parameter (Ω_ud = (F_c/NORM)/(η I₀) rescaled so the ramp is always i = 0 → 1.5 → 0; rate 0.015 Ω_ud per unit time).
η = 0.2 is the existing PHY-87 run. Q (Hopf charge) stayed ≥ 0.9999 in every run.

| η | β_C | PDE release | PDE recapture | **PDE gap** | slips | ODE gap (same ramp) | pendulum static i_r |
|---|---|---|---|---|---|---|---|
| 0.05 | 206 | 0.213 | 0.177 | **0.036** | 230 | 0.69 | 0.089 |
| 0.10 | 51 | 0.402 | 0.300 | **0.102** | 106 | 0.74 | 0.176 |
| 0.20 | 12.9 | 0.675 | 0.447 | **0.228** | 48 | 0.73 | 0.348 |
| 0.40 | 3.2 | 1.017 | 0.813 | **0.204** | 18 | 0.66 | 0.651 |
| 0.60 | 1.43 | 1.203 | 1.053 | **0.150** | 8 | 0.26 | 0.877 |
| 0.80 | 0.80 | 1.311 | 1.236 | **0.075** | 4 | 0.13 | 0.994 |
| 1.00 | 0.51 | 1.380 | 1.149 | 0.231 | 3 | 0.04 | 1.000 |
| 1.60 | 0.20 | 1.497 | 1.497 | **0.000** | 1 | −0.05 | 1.000 |

## 4. Verdict (PRELIMINARY)

**Mostly a generic pendulum effect: the gap exists because of the assumed η, and there is no evidence of knot-specific hysteresis. But the knot is a poor, non-ideal pendulum.**

What agrees with RCSJ:
- **Existence is controlled by damping.** The gap is present for Q ≳ 1, falls to 0.075 at η = 0.8 (RCSJ critical η_c ≈ 0.82 with the nominal ω₀ — a match at this coarse resolution, UNVERIFIED as more than coincidence) and is 0 at η = 1.6 (one slip, release at the ramp peak).
- **The headline gap is an η choice.** The PDE gap is a broad maximum (0.20–0.23) at η ≈ 0.2–0.4 and 0.04–0.10 at η ≤ 0.1. η = 0.2 sits at the top of that curve. The PHY-87 value is not a robust number; it needs η from the field equations (radiation damping), which this run does not provide.
- **Recapture has the right size** at η ≤ 0.2 (PDE 0.18/0.30/0.45 vs pendulum 0.09/0.18/0.35 static, 0.13/0.26/0.35 same-ramp ODE): same order, same sign of trend.

What disagrees (the part that could be knot-specific or just non-rotor modes):
1. **Wrong scaling at small η.** The textbook gap grows toward 1 as η → 0 (i_r ∝ η, factor-2 per halving). The PDE gap *shrinks* (0.23 → 0.10 → 0.04) because the release falls to 0.2–0.4 while the pendulum release stays at ~1 (0.8–1.1). The knot lets go far below the rigid-rotor threshold when underdamped.
2. **Retrapping is sublinear in η:** PDE recapture 0.177, 0.300, 0.447 for η = 0.05, 0.1, 0.2 (log slope ≈ 0.6–0.8) versus linear for the pendulum, and about 2× the pendulum static i_r at the lowest η. (Caveat: at η = 0.05 the ramp is not quasi-static, i̇/η = 0.3.)
3. **Release at high η is above nominal** (1.3–1.5 at η ≥ 0.8; pendulum 1.0–1.2) and release at low η is below it, so no single torque scale fits: the one-parameter fit (FITTED, restoring torque scale s = 0.86) leaves rms 0.25 mismatch per number, with residuals changing sign across η (release −0.46 at η = 0.05 to +0.29 at η = 1.6). The knot's effective torque and friction depend on η, so it is not a fixed sine rotor with friction ηI₀. UNVERIFIED cause: coupling to non-rotor internal modes and the non-sinusoidal rigid torque.
4. η = 1.0 gap of 0.23 is a ramp/definition artifact (3 slips, near-critical, the same non-monotone noise appears in the ODE at η ≥ 1.2 for T = 200); not counted.

**So:** the PHY-87 up/down gap does not by itself support a special knot property. It is what an underdamped inertial rotor does, with the knot's internal flexibility reshaping the numbers. This answers the Claude review's point 3 in its favour on the qualitative question; the quantitative deviations are open but are not evidence of new physics.

## 5. Caveats and not run
- One run per η, deterministic, T = 200 only; the pendulum comparison used the same ramp, but the PDE is not quasi-static at small η. Grid A only, κ = 0.5, no noise.
- Sine potential and the rotor-only reduction are ASSUMED; the effective potential of the real knot was not extracted.
- Not run: PDE at a second ramp rate (to separate ramp kicks from true inertial release), the real rotor potential U(θ) in the ODE, η from radiation damping (PHY-104 sibling runs), and a literature value for α_c to check my ≈ 1.15.
- Box was shared with other runs (load ≈ 9–11); all runs finished within the cap; nothing was tuned.
