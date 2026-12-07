# Does coupling the knot to a gapless medium give damping and bring back lock/release? (PHY-110, 2026-12-07, PRELIMINARY)

**Question.** Couple the hopfion n (κ=0.5, M=1, grid A, full kinetic term, **no damping added to n**) to a gapless medium field φ (massless, sound speed c_s) with absorbing layers far from the knot. Does an effective damping η_eff emerge? Does lock/release with a hysteresis gap return under the PHY-87 rotating-DMI drive?

Script: `physics/medium_damping.py`. Report: `physics/medium_damping_report.py`. Results: `physics/medium_damping_results.txt`.

## The coupling (ASSUMED form, justified)

- **DERIVED.** Rotating the knot in isospin about e₃ (the rotor) leaves the exchange, quartic and Zeeman densities unchanged. Only the DMI density ρ = κ m·∇×m changes linearly. Any coupling to "the energy density" therefore couples to the rotor only through ρ. So ρ is the simplest density that sees the rotor.
- **First try (honest negative).** We tried L_int = −G φ(ρ−ρ₀) with c_s = 0.25 and G = 0.42–0.73. It was **unstable**. The static polarisation energy (∝ −G²/c_s²) softens the knot, and the energy in φ grows. Outputs are kept in `runs/med/static_coupling_unstable/`.
- **Used for results.** L_int = +G ρ φ_t, the density coupled to the phase rate, as for a superfluid phase. A static knot then does not source φ, and the source term is −G dρ/dt.
- **G is one new constant.** It is put in by hand and is **not emergent**. The same is true of c_s.

## Step 1: η_eff (DERIVED, golden rule / Caldeira–Leggett)

η_eff(ω) = G² ω² A(ω/c_s) / (16π² c_s³ I), where A(k) = ∫dΩ |ρ̃₁(k Ω̂)|², ρ₁ = ∂ρ/∂θ_rotor, and I = 2⟨u,Mu⟩h³ = 318.

At c_s = 0.25, η_eff/G² takes these values:

| ω | η_eff/G² |
|---|---|
| 0.1 | 2.3e-6 |
| 0.2 | 4.3e-4 |
| 0.3 | 1.26e-2 |
| 0.36 | 3.6e-2 |
| 0.5 | 9.0e-2 |
| 0.72 | 6.4e-2 |

The response is strongly frequency-selective. It is suppressed as ω⁶ at low ω, because the monopole of ρ₁ is ≈0 and the leading term is dipolar. It peaks where the sound wavelength matches the knot size (k ≈ 2). At c_s = 0.18 the peak is tuned onto the rotor: η_eff/G² = 0.123 at ω = 0.354.

**DERIVED corollary.** A knot locked and co-rotating with the frame has static invariant densities, so dρ/dt = 0 and **steady co-rotation does not radiate** for any symmetric scalar coupling. Only oscillations of the lag around the lock point are damped.

**2ω (Dan's "waste wavelength").** A coupling to a quadratic density (e.g. |∂ₜn|²) radiates at 2ω. Its damping goes as θ₀² and vanishes for small oscillations, so it cannot give linear damping (DERIVED scaling). In PHY-111, 2ω_rotor = 0.708 lies above the magnon gap, so this channel also radiates into n's own continuum.

## Step 2: numerics

The medium grid is 101³ (h = 0.2, ±10) with the knot grid embedded in it. φ has a sponge for r > 8; n has none. The time step is dt = 0.04, run to T = 50 or 80.

### Ringdown (kick Ω₀ = 0.05, lag amplitude ≈ 8°) — FITTED vs DERIVED

| G | c_s | η_eff fitted (peaks / LS damped cosine) | η_eff DERIVED (ω=0.36 / ω_fit) | fitted/derived |
|---|---|---|---|---|
| 0 | 0.25 | 0.000 / 0.000 | 0 | – (energy drift 6e-6) |
| 0.8 | 0.25 | 0.017 / 0.016 | 0.023 / 0.024 | 0.7 |
| 1.2 | 0.25 | 0.033 / 0.028 | 0.052 / 0.046 | 0.55–0.7 |
| 0.65 | 0.18 (tuned) | 0.050 / 0.046 | 0.053 / 0.054 | 0.9 |
| 2.0 | 0.25 | NaN: **numerical instability at t≈35** | 0.145 | – |

- **An effective damping does emerge** from a lossless coupling plus far-field absorption. The FITTED values agree with the DERIVED η_eff to within a factor of 0.55–0.9. Energy closes to within about 1e-5, with φ carrying the loss.
- **Is the dependence on g only through η_eff? Roughly, but not exactly.** Two runs had the same DERIVED η ≈ 0.05: G = 1.2 at c_s = 0.25, and G = 0.65 at c_s = 0.18. Their fitted damping differs by about 1.5×.
  - The likely reason is that the medium dresses the rotor and pulls ω down (LS fit gives ω ≈ 0.32–0.35 at G = 1.2). Because η(ω) is steep, that lowers η. At ω = 0.32, η_eff ≈ 0.03 for G = 1.2, which fits. UNVERIFIED: the fits cover only about 3 periods, and the amplitude beats with the tilt mode.
  - So to leading order the dynamics depend on (G, c_s) only through η_eff, **evaluated at the dressed frequency**.
- G ≳ 2 at c_s = 0.25 blows up. The explicit coupling has a stability ceiling, which caps the reachable η at about 0.05–0.1.

### Drive (PHY-87/109 rotating-DMI frame, Ω ramp 0 → 0.8 → 0)

| run | max \|lag\| | release / recapture | gap |
|---|---|---|---|
| G=1.2, T=40 | 135° | **no release** | none |
| G=2.0, T=40 | 77° | **no release** (G=2 is unstable in the ringdown, so treat this as unreliable) | none |
| G=1.2, T=80 | 60° (≈30° at the peak Ω=0.8) | **no release** | none |

PHY-109 baseline (no medium, η=0, T=40): **inertial release on the down-ramp, no relock**.

- With the medium, the down-ramp lag swing is damped and the T=40 inertial release **is suppressed** at G=1.2 (max lag 135°, below 180°).
- **Lock/release with a hysteresis gap does not come back.** On the slow ramp the knot follows the frame up to Ω = 0.8 with a modest lag (≈30° at the peak) and never slips. This matches the DERIVED corollary: co-rotation is radiationless, so there is no velocity-dependent drag to drive a release. The PHY-87 drag-driven release needed a damping that acts on steady rotation, which the medium does not provide.
- Energy:
  - At the drive peak, almost all of the work goes into the knot (W = 0.52 → ΔHn = 0.49 for T=40, G=1.2).
  - After the ramp, φ holds 0.13 of energy that is still in flight. At c_s = 0.25 it has not yet reached the sponge, so only 8e-4 has been absorbed.
  - Closure on the T=40 drive is poor: about 0.12 of W = 0.36 is unaccounted for. The suspected cause is the explicit, first-order-in-dt treatment of the dρ/dt source. CAVEAT. The T=80 run is worse: W_end = 0.28 against ΔHn 0.03 + φ 0.05 + absorbed 0.013. The work bookkeeping, or the integrator with this coupling, does not close, so **the energy split is UNVERIFIED**. The release/no-release result does not depend on it.

## Resonance-tuned medium (from PHY-111)

PHY-111 found these conditions: 2ω_tilt ≈ ω_rotor (2.3% apart) and 2ω_rotor above the gap. A gapless medium cannot be tuned to a single line. The closest equivalent is placing the peak of A(ω/c_s) on the rotor, which happens at c_s ≈ 0.18. That gives the strongest damping per G² (η/G² = 0.12 vs 0.036 at c_s = 0.25), and it is the run closest to the DERIVED value (ratio 0.9). We did not run a drive with it.

## Verdict (PRELIMINARY)

- **Yes:** an effective linear damping of the rotor's lag oscillations emerges. It follows η_eff = G²ω²A(ω/c_s)/(16π²c_s³I) to within a factor of about 1.5 and is strongly frequency-selective.
- **No:** lock/release with a hysteresis gap does not return under the slow rotating-DMI ramp. Steady co-rotation is radiationless in the medium for symmetric scalar couplings (DERIVED), and the numerics agree (no release at T=40 or T=80). The medium removes the inertial overshoot release seen at zero damping in PHY-109, but it does not create a drag-driven one.
- G (and c_s) are new constants put in by hand, not emergent.

## Caveats

- Coarse, single grid. Ringdowns cover only about 3 periods. The static coupling is unstable, the phase-rate coupling is unstable for G ≳ 2, and the T=40 drive closure error is about 30%. At c_s = 0.25, radiation has not reached the sponge within T=40.
- The shear-thickening variant (Step 3) was not run.
- No τ_c paper edits.
