# Does a shear-thickening medium bring back lock/release with a hysteresis gap? (PHY-111, 2026-12-07, PRELIMINARY)

**Question.** Follow-up to PHY-110 (ebfe27a). Dan's idea is that the vacuum is a non-Newtonian fluid. If the medium has a rest frame and a drag that grows with rate, does lock/release with a gap return under the PHY-87 rotating-DMI drive, with no damping term on n?

Setup: grid A, κ=0.5, M=1, full kinetic term. Slow ramp Ω 0 → 0.8 → 0 over T=100.

Files:
- Script: `physics/shear_thickening_medium.py`
- Report: `physics/shear_thickening_report.py`
- Results: `physics/shear_thickening_results.txt`

## Model (ASSUMED; the simplest stable form we could justify)

- The medium is an ultra-local field ψ(x,t), a 3-vector at each site. It is tied to n elastically and relaxes viscously:
  - L_int = −(G/2)|n−ψ|², which is conservative and is the only coupling to n;
  - ν(s) ψ_t = G(n−ψ), with s = |ψ_t|;
  - ν(s) = ν₀(1 + (s/s_c)^p).
- p>0 makes the medium shear-thickening. p=0 is the Newtonian control.
- This is a Maxwell/Kelvin element at each point. The lab is the medium's rest frame: ψ stays put unless the knot drags it.
- ψ is updated by exact exponential relaxation, which is unconditionally stable.

**Constants set by hand (all new, none emergent):** G = 8, ν₀, s_c and p. The lab rest frame is also an assumption.

**DERIVED: low-rate limit.** ψ ≈ n − (ν/G) n_t, so the force on n is about −ν n_t. The Newtonian medium is therefore exactly a viscous drag on n relative to the medium's rest frame, with a Debye roll-off when Ωτ > 1 (τ = ν/G). **Honest point:** this does put an η on n by hand. It just moves it into ν₀ and gives it a rest frame. What is new is the rate dependence (ν(s)) and the memory (τ).

**Rigid-rotor estimate (DERIVED).** Drag torque = NORM⟨u,u⟩h³ νΩ = 0.1595 νΩ. Setting this equal to F_c = 0.082 gives Ω_rel ≈ 0.51/ν.

## Results (slow ramp T=100, Ω_max = 0.8)

| run | ν₀, s_c, p | lag (°) at Ω = 0.2 / 0.4 / 0.6 / 0.8, up-ramp | release | recapture | gap |
|---|---|---|---|---|---|
| Newtonian | 0.3, –, 0 | 15 / 19 / 28 / 42 | **none** | – | – |
| Newtonian | 1.0, –, 0 | 26 / 48 / 82 / 161 | Ω = 0.774 (just after the peak) | Ω = 0.541 (2 slips) | **0.234** |
| thickening | 0.3, 0.3, 2 | 16 / 30 / 67 / 162 | Ω = 0.781 | Ω = 0.518 (2 slips) | **0.262** |
| thickening | 0.15, 0.2, 2 | 14 / 27 / 63 / 151 | Ω = 0.765 | relocks right after 1 slip | ≈0 |

- **Release does come back once the medium has a rest frame,** with drag on steady co-rotation. Unlike PHY-110, every release and relock happens with no damping term on n. In all three releasing runs the threshold sits right at the top of the ramp (Ω ≈ 0.77–0.78, about 1–2 time units after the peak at 0.8). So Ω_max = 0.8 barely reaches it.
- **Nonlinear signature:** the thickening medium lags less than the matched Newtonian ν=1 at low Ω (16° vs 26° at Ω=0.2) but catches up by 0.8 (162° vs 161°). The lag-vs-Ω curve is convex, so the pre-release creep is sharper.
- **Is the gap set by the nonlinearity? No, not appreciably.** The thickening run with ν₀ = 0.3 gives gap 0.262, against 0.234 for Newtonian ν = 1, which has about the same effective ν at the release rate (ν(0.5) ≈ 1.1). The Newtonian control at the same ν₀ = 0.3 does not release at all. So the gap follows the effective viscosity at the release rate, not the exponent p. The 0.03 difference has no error bar (single runs).
- **Hysteresis mechanism:** while slipping, the knot's own lab-frame rotation drops to |Ω_k| ≈ 0.24–0.29 against Ω ≈ 0.65. Because the drag acts relative to the medium, it falls as well (for the thickening medium, ν falls too). The knot relocks only once Ω falls to about 0.52–0.54. This is the RCSJ/pendulum picture of PHY-104.
- **Tilt–rotor 2:1 near-resonance (from PHY-110 Step A): no role.** The tilt measure stays at 0.000 (below 5e-4) in every run, even though the slip frequency Ω−|Ω_k| sweeps 0.06–0.70 and so passes 0.181 and 0.354. The drive and the medium keep the axial symmetry, and no seed breaks it. With noise, or an off-axis perturbation, it could matter (UNVERIFIED).

## Energy closure (honest negative)

The bookkeeping W = ΔH_n + ΔE_c + D **does not close**. The end mismatch is −0.28 to −0.38 for the releasing runs and −0.96 for Newtonian ν = 0.3, set against W ≈ 1.4–1.8; the books show more energy than the drive put in.

A dt check (Newtonian ν₀ = 0.3, a fast T=20 ramp to t=10) gives a mismatch of −0.0178 at dt = 0.04 and −0.0085 at dt = 0.02. It halves with dt, so it is a **first-order time-splitting error**, not a sign error. It builds up with the dissipation, and D is probably overestimated. The energy split is therefore **UNVERIFIED**. The release and recapture Ω values may shift at smaller dt; no dt=0.02 drive run was done.

## Verdict (PRELIMINARY)

- A medium with a rest frame brings back lock/release with a hysteresis gap of about 0.23–0.26 in Ω, with no damping term on n.
- That is because such a medium is, at low rate, a drag on n relative to the medium frame (DERIVED). The "no η by hand" condition is only satisfied formally: ν₀ plays η's role.
- Shear thickening changes the shape of the creep before release, not the gap. The gap tracks the effective viscosity at the release rate.
- The 2:1 tilt–rotor resonance stays dormant in these symmetric runs.

## Caveats

- Single grid and single runs. The release threshold sits at the top of the ramp (Ω_max = 0.8), and the time step is coarse (closure error about 20–60%).
- The medium is ultra-local, with no propagation or stiffness. The lab rest frame is ASSUMED.
- No τ_c paper edits.
