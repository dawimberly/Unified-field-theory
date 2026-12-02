# Fluctuation pile-up + knot-lock capture: where would a particle's fixed size come from? (2026-12-02)

Script: [physics/fluctuation_pileup_capture.py](physics/fluctuation_pileup_capture.py) (numpy only, fixed seed, about 4 min). Labels: **DERIVED**, **ASSUMED**, **CITED** (fetched 2026-12-02), **FITTED**, **UNVERIFIED**. Every spectrum and setting was fixed before the runs. Nothing was tuned.

Context: Dan's update says the non-Newtonian superfluid is a **separate 4th-dimensional layer**, not the quantum vacuum. In his picture, a rogue wave is many fluctuations lining up (constructive interference), and a knot lock captures that pile-up into a particle. This test does not need the fluid to be the vacuum.

## Plain summary

When lots of random little waves add up, they sometimes stack into one tall spike. We checked this on the computer in 1, 2 and 3 dimensions. Spikes show up exactly as often as the standard textbook formula says, but each one fades away within about one wave period: piling up alone never makes anything that lasts. Then we added a "lock," a rule that makes the field snap into a stable shape once a spike crosses a threshold. Every captured object came out *identical*: the same energy to four decimal places, no matter how noisy the input, what kind of noise, or how strong the friction. The random pile-up only decides *how many* get caught. *What* gets caught (its size and energy) is set entirely by the lock. That is good news for Dan's picture, because a fixed, particle-like size is what you want. But it means the lock is doing the real work, and the lock is where the physics has to be specified. Dan's angle knob, requiring the incoming waves to line up within a cone, has a clear fingerprint. Narrowing the cone makes captures rarer *exponentially*, far faster than the cone's size shrinks.

## Sources (fetched 2026-12-02)

- **Rogue criterion** (Wikipedia, *Rogue wave*): "waves with … heights more than twice the significant wave height (H_s or SWH), or crest heights … exceeding H_s by 1.25 times." **H_s** (Wikipedia, *Significant wave height*): "four times the standard deviation of the surface elevation"; individual heights are "well approximated by a Rayleigh distribution." For H_s = 10 m, "1 in 100 will be larger than 15.1 m; 1 in 1000 … 18.6 m." These match P(H > h) = exp(−2h²/H_s²) (DERIVED check), which gives P(H > 2H_s) = e⁻⁸ = 3.35×10⁻⁴.
- **Space-time extremes** (Fedele, [arXiv:1501.03370](https://arxiv.org/abs/1501.03370)): the sea surface is a Gaussian random field. Pr{η_max > z} ≈ ⟨EC⟩ "provided that z is sufficiently high … EC counts the number of local maxima." The 3D form is (16M₃ξ² + 4M₂ξ + M₁) exp(−8ξ²).
- **Rice formula** (Wikipedia, *Rice's formula*): the mean number of level crossings, "one of the most important results in the applications of smooth stochastic processes."
- **Adler EC density** (Adler, *On excursion sets, tube formulas and maxima of random fields*, Ann. Appl. Prob., eq. 3.2.6; Worsley, McGill [morse.pdf](https://www.math.mcgill.ca/keith/morse/morse.pdf), eq. 3.4): ρ_N(u) = e^{−u²/2σ²} det(Λ)^{1/2} / ((2π)^{(N+1)/2} σ^N) · He_{N−1}(u/σ). With N = 1 this "is Rice's formula."
- **Kibble–Zurek kinks** (Laguna & Zurek, [gr-qc/9607041](https://arxiv.org/abs/gr-qc/9607041)): V(φ) = (φ⁴ − 2εφ² + 1)/8, Langevin φ̈ + ηφ̇ − φ_xx + V′ = ϑ, and "n ≈ (η/τ_Q)^{1/4} ≈ 1/(f ξ̂) … with f ∼ 8."
- **Oscillons** (Copeland, Gleiser & Müller, [hep-ph/9503217](https://arxiv.org/abs/hep-ph/9503217)): "localized, non-singular, time-dependent … although unstable, are extremely long-lived … naturally appear during the collapse of subcritical bubbles." Amin et al., [arXiv:1106.3335](https://arxiv.org/abs/1106.3335): "massive, long-lived, localized excitations … copious oscillon generation."
- **Derrick's theorem** (Wikipedia): stationary localized scalar solutions are unstable for n ≥ 3. Hobart's version is valid for n ≥ 2. Copeland et al. add: "Derrick's theorem forbids the existence of static solutions for models involving only real scalar fields … Topological conservation laws guarantee the stability" of defects such as Nielsen–Olesen vortices.

## Results

### A. Linear pile-ups match the textbook rates (DERIVED vs CITED)
Counts of upcrossings (1D) or local maxima (2D/3D) above uσ, against the Rice/Adler prediction:

| Field | u = 3 sim / theory | u = 4 sim / theory |
|---|---|---|
| 1D Gaussian / narrowband / power-law | 2223/2225, 2099/2250, 1672/1740 | 66/67, 72/68, 44/53 |
| 2D same three | 201/200, 101/107, 176/182 | 10/8, 3/4.3, 5/7.3 |
| 3D same three | 486/510, 120/115, 796/811 | 19/29, 6/6.5, 38/46 |

At u = 2 the 2D/3D maxima overshoot the EC, as expected, because the EC equals the number of maxima only at high threshold. Rogue criterion in 1D records of about 4×10⁵ waves: P(H > 2H_s) = 2.4×10⁻⁴ (narrow band), 1.9×10⁻⁴ (moderate) and 3.5×10⁻⁵ (broad), against the Rayleigh value of 3.35×10⁻⁴. The Rayleigh law is the narrow-band limit and overestimates for broader spectra.

### B. Unlocked pile-ups do not last (DERIVED)
The exact Gaussian regression is E[φ(x₀,t) | φ(x₀,0) = u] = u·ρ(t), with ρ(t) = ΣP cos ωt / ΣP. The measured decay of 3σ pile-ups matches it, for example 0.687 vs 0.680 at t = 2. Half-life: t½ ≈ 0.8/(c k₀) for non-dispersive waves and ≈ 3.4/k₀ in natural units for dispersive (ω = k²/2) waves. In both cases a pile-up fades within about one correlation time.

### C. Angle-cone gate: an exponential fingerprint (DERIVED)
ASSUMED rule: count a lump as "aligned" if the field built *only* from modes within a cone of half-angle θ around a direction exceeds A_lock = 3σ_total. The simulation matches the Adler density of the filtered field (2D: 388/388, 51/47, 4/5; 3D: 404/416, 10/10). Relative to no gate, the predicted rate is:

| θ | 2D power fraction f | 2D rate ratio | 3D f | 3D rate ratio |
|---|---|---|---|---|
| 60° | 0.667 | 1.2×10⁻¹ | 0.501 | 2.4×10⁻² |
| 45° | 0.502 | 1.3×10⁻² | 0.293 | 5.1×10⁻⁵ |
| 30° | 0.333 | 1.2×10⁻⁴ | 0.135 | 1.0×10⁻¹² |
| 15° | 0.167 | 1.3×10⁻¹⁰ | 0.034 | 2.1×10⁻⁵⁵ |

The rate falls like exp(−A²/(2fσ²)), exponentially in 1/(solid-angle fraction), not in proportion to it. This is the testable signature of Dan's angle knob. A tight cone makes capture essentially impossible unless the pile-up amplitude grows to match, which would make the cone a tuning knob.

### D. A nonlinear lock gives identical particles (DERIVED)
Setup: 1D φ⁴ with the Laguna–Zurek potential, started in the φ = −1 vacuum with Gaussian noise of amplitude σ = 0.35–0.8. Two spectra and two damping strengths (η = 0.2 and 1.0, ASSUMED energy loss) were used.
- Initial barrier crossings match Rice, for example 332 vs 325.
- **Capture count depends on everything:** 0 to 248 kinks survive at t = 300, depending on σ, spectrum and damping. Stronger damping catches far fewer.
- **Captured energy depends on nothing:** all 609 isolated kinks had energy 0.6663 with a spread below 10⁻⁴, against the analytic M = 2/3 = 0.6667. The small offset comes from the ±8 integration window and the grid.
- Kinks are topological and do not decay on their own. Close pairs annihilate, which is the slow decline in the counts.

### E. Freezing a linear lump is not particle-like (DERIVED)
If a lump above A_lock is simply frozen, its height is random: 3.32 ± 0.27 at A_lock = 3σ, so "energy" ∝ h² has a coefficient of variation of 0.17. It also shifts with the chosen threshold.

### F. Higher dimensions need topology (DERIVED + CITED)
- **2D φ⁴ (scalar lock):** captured φ > 0 bubbles shrink. At σ = 0.6 the area fraction is 2% at t = 25 and 0 by t = 50. At σ = 0.8 large connected domains coarsen slowly (30% → 8% by t = 200). No static scalar lumps form, consistent with Derrick/Hobart. Oscillons are long-lived but metastable.
- **2D complex field (vortex lock):** every vortex carries winding *exactly* ±1, for both spectra, and the net winding is 0. The number of vortices depends on the noise (97+97 vs 236+236 at t = 20) and falls as pairs annihilate (18+18 and 13+13 at t = 300). A vortex's energy grows like π ln(R/ξ) (DERIVED from v = 1/r). Its *charge* is quantized, but its energy is not fixed in an unbounded medium. A knotted, Hopf-charged texture with a Skyrme-type term (the repo's hopfion track) is the 3D version that has both a fixed charge and a finite energy (CITED in repo: Faddeev–Skyrme energies).

## Key question answered

**Do captured lumps get a fixed, quantized size and energy independent of the noise?** Yes, if and only if the lock is nonlinear or topological. The fixed value is set by the lock's parameters (here M = 2/3 in model units). The pile-up statistics set only the capture *rate* (and Kibble–Zurek-type density), never the captured object's properties. A purely linear threshold-freeze inherits the noise and is not particle-like.

## What is new vs standard

- **Standard (CITED):** Rayleigh/Rice/Adler pile-up statistics; defect and kink nucleation from fluctuations (Kibble–Zurek); oscillon formation; fixed soliton energies; Derrick's obstruction.
- **New here (DERIVED, modest):** the angle-gated capture rule and its rate law, exp(−A²/(2fσ²)) with f equal to the cone's solid-angle power fraction, checked against Adler with filtered moments. It is a clean, falsifiable fingerprint, but it describes Dan's *rule*, not evidence that nature uses it.

## Verdict

**Viable as a mechanism, with the lock carrying the physics.** Constructive interference supplies only transient spikes at Gaussian rates. Particle-likeness comes entirely from a nonlinear or topological lock: kinks in 1D, vortices/defects in 2D, and in 3D a knotted texture that evades Derrick. Dan's angle gate is a distinctive, exponentially steep rate law. Nothing here fixes the lock's energy scale or ties it to τ_c (that scale stays a free parameter, as in the earlier hopfion and rogue-wave tests).

## Next tests

1. 3D: nucleate Hopf-charged knots from noise in a Faddeev–Skyrme or two-component GP model. Do captured knots share one energy per Hopf charge (the repo's E ≈ 1.22 Q^{3/4})?
2. Apply the angle gate inside the nonlinear model (anisotropic noise vs isotropic). Does the exponential 1/f law survive the nonlinear lock?
3. Kibble–Zurek quench rate: test the n ∝ τ_Q^{-1/4} scaling with the lock, so that capture density, not energy, is the measurable link to noise.
4. Add a non-Newtonian (shear-thickening) term to the fluid layer and check whether it changes the lock or only the rate.
