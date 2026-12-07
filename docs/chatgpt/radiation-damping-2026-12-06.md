# Radiation damping of the knot's rotor mode (PHY-105, 2026-12-06, PRELIMINARY)

Script [`physics/radiation_damping.py`](physics/radiation_damping.py), results [`physics/radiation_damping_results.txt`](physics/radiation_damping_results.txt) (+ `.json`).
Coarse grids only (h = 0.2). No τ_c paper edit.

**Question (one).** The reduced rotor model (PHY-87, Sec. 8) ASSUMED damping η = 0.2 (Q ≈ 3). The external review said that in vacuum the only damping is radiation, so η should come from the field equations. What effective damping does the knot's rotor (internal-phase libration) mode get from radiating field waves in the full second-order Skyrme–Faddeev dynamics?

## Verdict (PRELIMINARY)

**η from radiation is essentially zero. The rotor mode sits below the field's mass gap, so it can't radiate at linear order.**
- **DERIVED gap.** Linear waves about the vacuum e₃ obey ω² = k² ∓ κk_z + M/4, so ω_g = √(M − κ²)/2 = **0.433** (κ = 0.5, M = 1). Checked numerically: the ±k_z splitting came out as 0.249 / 0.497 / 0.989 against 2κk = 0.25 / 0.5 / 1.0.
- **FITTED rotor frequency, full kinetic term:** ω = 0.358 to 0.366, so **ω/ω_g ≈ 0.83–0.85, below the gap.** The second harmonic (≈ 0.72) is above the gap.
- **FITTED damping, full kinetic term.** κ = 0.5, M = 1, kick 7.7°, sponge S0 = 1, width 1.5:

  | box | γ (amplitude) | η_eff = 2γ | Q = ω/η_eff |
  |---|---|---|---|
  | ±4.6 | 1.9×10⁻³ | 3.8×10⁻³ | ≈ 95 |
  | ±6.6 | 1.5×10⁻⁴ | 3×10⁻⁴ | ≈ 1200 |

  From the energy loss in the ±6.6 box (3% of the oscillation energy over t = 54): η_eff ≲ 6×10⁻⁴, Q ≳ 600.
- **The measured damping is a box artefact, not radiation.** It drops about 12× when the box grows from ±4.6 to ±6.6. In the small box it doesn't change when the kick amplitude is tripled (γ = 1.92×10⁻³ at 21°). Second-harmonic radiation would scale as amplitude², so the residual is linear in amplitude, as you'd get from the sponge damping the knot's slowly decaying evanescent tail (decay length ~2, and the sponge starts at 3.1 in the small box). Below the gap, true linear radiation is zero (DERIVED: a discrete mode below the continuum). Second-harmonic emission ∝ amplitude² is allowed but too small to resolve here.
- **Bound (FITTED, coarse): η_eff/ω ≲ 2×10⁻³ (Q ≳ 600) and still falling with box size,** against PHY-87's ASSUMED η/ω₀ = 1/3. **The assumed η = 0.2 overstates the vacuum damping by more than 100×.**
- **What this does to PHY-87 hysteresis (UNVERIFIED, not run):** in the textbook driven-pendulum (Stewart–McCumber) picture, smaller damping gives a *larger* up/down gap, not none. So the hysteresis isn't killed. But the review's point stands: the gap size was set by the assumed η, not by knot physics. With vacuum damping ≈ 0, release/recapture would instead be governed by the drive rate and any non-radiative loss (e.g. energy left in other internal modes), which this run did not measure.

## Control: σ-model kinetic only (quartic kinetic term dropped)

Without the quartic kinetic term the rotor inertia is about 2.2× smaller (0.319 vs 0.712, PHY-100), so ω = 0.49–0.53 is **above** the gap (ω/ω_g ≈ 1.13–1.22). Even then, the fitted damping depends strongly on the sponge and the box:

| box | S0 | width | γ | Q |
|---|---|---|---|---|
| ±4.6 | 1 | 1.5 | 5.2×10⁻³ | 50 |
| ±4.6 | 4 | 1.5 | 2.1×10⁻² | 13 |
| ±4.6 | 1 | 3.0 | 3.8×10⁻² | 7 |
| ±6.6 | 1 | 1.5 | 1.2×10⁻³ | 211 |

Near threshold the emitted waves have k_z ≈ 0.03 (wavelength ≫ box), so these boxes can't resolve true radiation. These numbers are box/sponge-contaminated upper bounds, not a measurement. Also amplitude-independent (16.8° gives Q = 47).

## Method

- **Lagrangian** (unnormalised density, c = 1): L = t − e, with t = |ṅ|²(1 + Σᵢ|∂ᵢn|²) − Σᵢ(ṅ·∂ᵢn)² = |ṅ|² + Σᵢ|ṅ×∂ᵢn|². This is the Lorentz-invariant Skyrme–Faddeev kinetic term. CITED form: Krusch & Speight, hep-th/0503067, ℒ = ½∂_μn·∂^μn − (λ/4)(∂_μn×∂_νn)², fetched this session; our static energy is twice theirs at λ = 1. DMI and Zeeman break Lorentz invariance, so keeping that kinetic term is ASSUMED, as in PHY-100.
- **Energy e** as in spin_orbit_locking.Model: σ + Skyrme–Faddeev + κ n·curl n + M(1−n₃)/2, with κ = 0.5 and M = 1 ASSUMED, as PHY-87.
- **Integrator** (DERIVED): Hamiltonian form p = 2M(n)ṅ, ṗ = (∂T/∂n)|_ṅ − δE/δn − σ(x)p, projected on the tangent plane. The 3×3 mass matrix is solved per site. Symplectic Euler with dt = 0.04. Energy drift without sponge was 2×10⁻⁶ over t = 4.
- **Sponge** σ = S0((d − (L_in − W))/W)², with d the max-norm distance (ASSUMED shape).
- **Start:** the saved grid-A minimiser (box ±5, interior ±4.6). The ±6.6 box (N = 71) used it resampled and relaxed for 3000 steps, with E converged to 10⁻⁶.
- **Kick and fit:** ṅ = Ω₀ e₃×n with Ω₀ = 0.05 (≈ 8°) or 0.15 (≈ 21°). Track c(t), the PHY-87 orientation phase. ω comes from zero crossings and γ from log peak amplitudes (FITTED).

## Caveats

- Coarse h = 0.2 only. Only two box sizes for the full kinetic run, and the ±6.6 run is short (t = 54, about 3 periods), so its γ is noisy: the first and second halves disagree.
- Only one sponge setting for the full kinetic run.
- The model's ħ, size and units are not fixed (PHY-89/101), so η is in model units. Q is the unit-free comparison.
- PHY-87's own dynamics used a different kinetic normalisation (mass density 1, no quartic piece). In those units the gap would be ω_g = √2·0.433 = 0.61 and ω₀ ≈ 0.6, right at threshold. That's another reason PHY-87's frequency regime is not the physical one.
- Grid-A barrier is ~10% low (PHY-87), so ω may be slightly low. ω/ω_g = 0.83 leaves margin.
