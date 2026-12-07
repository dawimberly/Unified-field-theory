# Lock/release under the rotating DMI frame at field-allowed damping, and where the drive energy goes (PHY-109, 2026-12-06, PRELIMINARY)

**One question.** With damping at the level the field equations allow (PHY-105: η_eff/ω ≲ 2×10⁻³; the rotor at ω≈0.36 sits below the gap 0.433), does PHY-87's lock/release under the rotating DMI frame survive, and where does the drive energy go? Script `physics/zero_damping_drive.py` (full second-order Skyrme–Faddeev dynamics with the Lorentz-invariant kinetic term, the PHY-105 integrator, plus the PHY-87/104 rotating-frame drive E_α[n] = E₀[R_α n]). Report `physics/zero_damping_report.py`, results `physics/zero_damping_results.txt`. Grid A (51³, h=0.2, box ±4.6), κ=0.5, M=1. Labels: DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED. No paper edit.

## Set-up
- Runs: η = 0, 0.002, 0.01 with the ramp Ω: 0 → 0.8 → 0 over T=100 (Ω̇ = 0.016). Also η=0 with a faster ramp, T=40 (Ω̇ = 0.04), at dt = 0.04 and as a dt check at dt = 0.02. Ω_max = 0.8 ≈ 1.85 ω_gap (ASSUMED), so the drive crosses the gap.
- Sponge: σ = (d−3.6)² on the outer 1 length unit (ASSUMED). This is **not far** from the knot (rms radius 2.2): a 71³ box with the sponge at ≥5 did not fit the 25-min cap. Honest negative.
- Energy budget (DERIVED): drive work W = ∫Ω ∂E_α/∂α dt = ΔH_lab + sponge loss + η loss.
  - Rotor energy = whole-field projection of the velocity on the rotation zero mode e₃×n (kinetic) + lock potential A(1−cos φ), with 2A = 0.18386 (PHY-87).
  - "Radiated" = cumulative sponge absorption (a lower bound on radiation, and also contaminated by drag on the knot's own tail; see caveats).
  - "Non-rotor" = ΔH_lab − rotor = internal modes + centrifugal deformation + radiation still in flight.
- Closure W − (ΔH + losses) is first order in dt (halves from dt 0.04 → 0.02: 0.027 → 0.013 at t=20, 0.081 → 0.040 at t=25). It is a time-step error, not missing physics. Below Ω ≈ 0.5 it is <3% of W. At the drive peak (T=100) it is ~10%; accumulated to the end it reaches ~40% of the net W. Every fraction below carries that error.

## Results (DERIVED from the results file)
**1. Lock/release at T=100: no release at all, for η = 0, 0.002, 0.01.** The knot follows the rotating frame: at the peak Ω=0.8 its rotor rate is Ω_k = −0.772 (sign = following), max |lag| 45–52°, and Hopf charge Q = 1.00000. The runs are almost identical across η; only the η-loss differs (0 / 0.057 / 0.279 of the energy by the end). **No release means no relock and no gap.** PHY-87's release mechanism (a drag torque ηIΩ exceeding the lock torque) has no force at field-allowed η.

**2. Faster ramp (T=40, η=0): release on the down-ramp only (inertial overshoot), and no relock.** The frame decelerates faster than the lock torque can decelerate the spinning knot. The lag passes 180° at Ω=0.19 (dt 0.04) / 0.22 (dt 0.02, reproduced), and at the end the knot is still spinning at −0.67 while the frame has stopped. Without dissipation there is nothing to retrap it within the run. Min coherence 0.41–0.61, Q = 1.00000 (stays knotted).

**3. Energy budget, T=100, η=0** (η=0.002/0.01 within 1–3 points, except the η column):

| moment | W (drive work) | rotor | non-rotor in box | radiated (sponge) | η-loss | closure error |
|---|---|---|---|---|---|---|
| drive peak (t=50, Ω=0.8) | 0.680 | 0.425 (62.5%) | 0.118 (17.4%) | 0.066 (9.8%) | 0 | 0.070 (10%) |
| end (t=100, Ω=0) | 0.502 (net; max W 0.985 at t≈58, part handed back on ramp-down) | 0.007 (1.3%) | 0.020 (3.9%) | 0.257 (51%) | 0 | 0.219 (44%) |

For reference, the knot rest energy is 1.19, so the peak input is ~0.6 of the knot mass.
- **While driven, the energy is mostly in the rotor** (62–75% at the peak in all runs: T=40 73%, dt 0.02 75%). It is reversible: on ramp-down the rotor hands it back to the drive (W falls from 0.985 to 0.50).
- **What does not come back is mostly what reached the sponge** (51% of the net work), plus an unresolved closure share. Internal (non-rotor) energy is small at the end (2–4%), but large while spinning fast. Non-rotor energy vs Ω on the up-ramp: 0.002 (Ω<0.4), 0.011 (0.45–0.5), 0.026 (0.5–0.6), 0.050 (0.6–0.7), 0.089 (0.7–0.8). That is centrifugal stretching plus internal modes, mostly undone on ramp-down.
- **Sponge absorption rate vs Ω:**

| Ω | <0.2 | 0.2–0.3 | 0.3–0.4 | 0.4–0.45 | 0.45–0.5 | 0.5–0.6 | 0.6–0.7 | 0.7–0.8 |
|---|---|---|---|---|---|---|---|---|
| rate | 1.3×10⁻⁵ | 1.0×10⁻⁴ | 1.5×10⁻⁴ | 3.1×10⁻⁴ | 5.6×10⁻⁴ | 1.3×10⁻³ | 2.8×10⁻³ | 5.8×10⁻³ |

  The rise is steep (×2 per 0.05 near the gap) but **smooth: no sharp onset at ω_g = 0.433** is visible. With the sponge only ~1.4 knot radii out, sub-gap tail drag and above-gap radiation are not separated (UNVERIFIED split).

**4. Frequency content ("waste wavelength"), probe proxy.** n₁+in₂ at r≈3.2 (4 probes), 16-unit windows. Near field and radiation are mixed, so this is a proxy only.
- At Ω ≈ 0.64–0.70 the spectrum peaks at ω ≈ 0.79 ≈ the knot's own rotation rate (fundamental). The 2Ω share is 0.00–0.04 there and 0.13–0.20 at Ω ≈ 0.38–0.60.
- At low Ω the dominant line is ω ≈ 0.39, near the rotor/gap band (ringing of the sub-gap bound mode). In those windows 2Ω falls inside the same band, so the 2Ω number (0.5–0.75) is not separable.
- **Second-harmonic "waste waves" are a minor share (≲20%) wherever they can be distinguished.** The shed energy is dominantly at the fundamental rotation frequency. I did not resolve the sponge flux itself by frequency (honest negative).

## Comparison with PHY-104
PHY-104 (sigma-model kinetic term, η = 0.05–1.6) found the up/down gap shrinking as η→0 (0.23 → 0.10 → 0.04) because release fell far below the rigid threshold; internal modes were suspected. Here, with the full kinetic term and η ≤ 0.01:
- the up-ramp release disappears entirely at Ω̇ = 0.016, and lag ≤ 62° even at Ω̇ = 0.04;
- the knot follows the frame and stores the work as rotor kinetic energy.

So the PHY-87/104 lock/release is a **damping-made effect**: with field-allowed damping there is no drag-driven release and no hysteresis gap. Internal modes do take up energy (up to 0.09–0.19, about 15–25% of the input, at Ω ≳ 0.6), but they do not trigger release at these ramp rates. The only release is inertial overshoot during fast deceleration, and it does not relock without dissipation.

## Honest negatives and caveats
- **Sponge not far** (starts 3.6, knot rms 2.2): it damps the spinning knot's extended tail, so "radiated" mixes true radiation with tail drag. dE_out(r>3) reaches 0.50 at Ω=0.8, mostly the knot's own co-rotating tail.
- **First-order time-step closure error** up to ~10% at the peak and ~40% accumulated by the end; it halves with dt. One dt check, T=40 only.
- Grid A only, one Ω_max (0.8, ASSUMED), two ramp rates, no noise. The probe spectra are a proxy. The T=40 dt=0.02 run finished: lag −306° and still spinning at −0.67 at t=40, the same as dt=0.04 (−284°, −0.67).
- The rotor/internal split uses one rigid lock potential A(1−cos φ) (ASSUMED shape).
