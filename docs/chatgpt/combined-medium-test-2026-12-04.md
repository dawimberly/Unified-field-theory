> **SEE ERRATA (review 4):** [errata-claude-review-4-2026-12-08.md](errata-claude-review-4-2026-12-08.md) (Claude review 4, PHY-142, 2026-12-08). **Emergent EM: SOUND WITH CORRECTIONS.** Validation of known results in assumed models; polarizations are model-set; no constant (α) is derived.

# Stage 3: one combined medium — condensate + compact U(1) flux strings (PHY-70, 2026-12-04)

Script: [physics/combined_medium_test.py](physics/combined_medium_test.py) · report: [physics/combined_medium_report.py](physics/combined_medium_report.py) · raw tables: [physics/combined_medium_results.txt](physics/combined_medium_results.txt) · checkpoints `/tmp/em3/*.json` (not committed).

## Verdict (plain)
- **Q1 — do the light cone and sound cone coincide without tuning? No.** In one simulation both cones are sharp and match their own predictions to ≤ 0.31 %, but their ratio is c_γ/c_s = √(κ0/(ε0 g))·n0^{(p−1)/2}. That is a free combination of couplings: we measured 0.996, 0.706 and 1.41 for three choices. Meeting GW170817 would take κ0/(ε0 g) = 1 to about 10⁻¹⁵. Nothing in the model enforces that, so it is fine tuning.
- **Q2 — does the photon see the acoustic metric? Partly, and only the density part.** With stiffness ∝ density (p = 1), light is delayed by a condensate density dip exactly as WKB predicts (refraction, the conformal factor). But a moving condensate drags sound and **does not drag light**: in the same flow, the phonon Doppler splitting is 0.760 (prediction 0.7605) and the photon's is 0.0000. So there is no frame dragging, no ergoregion and no acoustic horizon for light. The medium is **bi-metric, not "one metric for both"**.
- **Q3 — can a point defect end flux lines (carry charge)? Yes, but only as magnetic monopoles of the compact sector.**
  - These monopoles are finite-energy, stable and Coulombic. In the coupled medium they are **pinned to condensate vortex cores** (binding ≈ 4 κ0), but they are beads on the vortex, not endpoints.
  - Electric charges (ice-rule / Gauss-law defects) are allowed but static. Making them dynamical needs added charged matter.
  - If that matter condenses (the charged-condensate control), the photon is Higgsed (gap m_γ = q√(n0/ε0)), the sound mode becomes gapped too, and monopoles are confined (linear potential). The confined pair annihilates on relaxation.
  - A hedgehog in a 3-component order parameter has linearly divergent energy. Hopfions stay neutral.

## Sources fetched this session (CITED)
- LIGO/Virgo, Fermi-GBM, INTEGRAL, *Gravitational waves and gamma-rays from a binary neutron star merger: GW170817 and GRB 170817A*, arXiv:1710.05834 (ApJL 848, L13). The delay is +1.74 ± 0.05 s, which gives −3×10⁻¹⁵ ≤ (v_GW − v_EM)/v_EM ≤ +7×10⁻¹⁶.
- M. Visser, *Acoustic black holes: horizons, ergospheres and Hawking radiation*, gr-qc/9712010 (CQG 15, 1767), and Barceló–Liberati–Visser, *Analogue gravity*, Living Rev. Rel. (eq. for ds² = (ρ0/c)[−c²dt² + (dx − v dt)²]). Sound sees a metric built from density, sound speed **and flow velocity**: "a moving fluid will drag sound waves along with it."
- Liberati–Visser–Weinfurtner, gr-qc/0510125 (CQG 23, 3129), and Weinfurtner–Liberati–Visser, gr-qc/0605121 (LNP 718, 115). In 2-component BECs the excitations are generically bi-metric / pseudo-Finsler, and mono-metricity requires tuning the couplings (e.g. equal background speeds, equal intra-couplings, zero cross-coupling).
- Stage-2 sources (compact U(1), Coulomb phase, DeGrand–Toussaint monopoles) are as cited in [string-net-photon-test-2026-12-04.md](string-net-photon-test-2026-12-04.md).

## Model (ASSUMED)
This is a 3D periodic lattice with spacing 1 and ħ = m = 1. The fields are a condensate ψ on sites and a compact U(1) gauge sector (A, E) on links:

H = Σ_x [½ Σ_i |e^{−iqA_i}ψ_{x+i} − ψ_x|² + g/2 (|ψ|² − n0)²] + Σ_l E_l²/(2ε0) + Σ_p κ0 n(x_p)^p (1 − cos B_p)

- **p = 0:** the sectors are decoupled (the control). **p = 1:** the local condensate density sets the gauge stiffness. This is the minimal local coupling, and the gauge energy feeds back on ψ through κ0 e_B(x).
- **q = 0:** neutral condensate. **q ≠ 0:** charged condensate, the Anderson–Higgs control.
- **Real time:** a symplectic split (E half-kick, A drift, RK4 for ψ, E half-kick) with dt = 0.05.
  - Neutral runs: the Gauss law ∇·E = 0 holds to 3×10⁻¹⁷.
  - Charged runs: ∇·E + q n is the exact Noether constraint (DERIVED). The integrator lets it drift linearly in dt (4.0, 2.0 and 1.0 ×10⁻⁴ at dt = 0.05, 0.025 and 0.0125 over t = 10), reaching 4×10⁻² by t = 240 at q = 0.6. This is a numerical error, not physics. The gap below still matches theory to 3×10⁻⁴.
- **Statics** use the same energy. Monopole pairs are built from the lattice Coulomb field plus a 2π Dirac string, then relaxed by gradient descent on the compact energy. A quadratic (Villain/London) variant is solved exactly in Fourier space with fixed sources.
- **Predictions (DERIVED):**
  - c_s = √(g n0), from the Bogoliubov law ω² = ε_k(ε_k + 2g n0) with ε_k = 2 sin²(k/2).
  - c_γ = √(κ0 n0^p/ε0), with ω_γ = c_γ·2 sin(k/2).
  - With a background flow e^{ik_b x}: ω± = √(ε_k cos k_b (ε_k cos k_b + 2g)) ± sin k_b sin k.
  - Charged case: ω_γ² = (κ0/ε0)·4 sin²(k/2) + q² n0/ε0.

## Q1 — light cone vs sound cone (same simulation, N = 32 and 48)
Small noise is seeded in both sectors. Each mode's frequency is the FFT peak in time, with dω = 0.026. The lowest k is 2π/N.

| run | g | κ0 | p | c_s meas (pred) | c_γ meas (pred) | c_γ/c_s meas (pred) | N |
|---|---|---|---|---|---|---|---|
| A "hand-matched" | 1 | 1 | 1 | 1.0028 (1) | 0.9987 (1) | 0.9959 (1) | 32 |
| A | 1 | 1 | 1 | 1.0015 | 0.9992 | 0.9977 (1) | 48 |
| B | 1 | 0.5 | 1 | 1.0028 | 0.7081 (0.7071) | 0.7061 (0.7071) | 32 |
| B | 1 | 0.5 | 1 | 1.0015 | 0.7059 | 0.7048 | 48 |
| C decoupled | 0.5 | 1 | 0 | 0.7148 (0.7071) | 0.9987 (1) | 1.397 (1.414) | 32 |
| C decoupled | 0.5 | 1 | 0 | 0.7079 | 0.9992 | 1.412 | 48 |
| D | 2 | 1 | 1 | 1.4136 (1.4142) | 0.9987 (1) | 0.7065 (0.7071) | 32 |

- **DERIVED:** in all 13 runs, every one of the 8 measured frequencies per run (4 k × sound/photon) matches its own predicted dispersion to ≤ 0.31 %, at the limit set by FFT resolution. The ω/k offsets from 1 at the lowest k are lattice and Bogoliubov dispersion and shrink from N = 32 to N = 48.
- **DERIVED:** the ratio follows √(κ0/(ε0 g)) (p = 1) whatever the density. With p ≠ 1 it also varies as n^{(p−1)/2}. The two cones are set by **independent couplings**: g (contact interaction) and κ0/ε0 (flux-string tension and inertia). Nothing in the medium ties them together. Row A coincides only because I set κ0 = ε0 g by hand.
- **Even when hand-matched, the cones split at finite k (DERIVED).** Bogoliubov sound is super-linear and the lattice photon sub-linear. At k = 0.785 (N = 32, m = 4): ω_s = 0.8201 and ω_γ = 0.7658, a 6.9 % mismatch. At k = 0.196 the mismatch is 0.46 %.
- **GW170817 (CITED bound; in Dan's picture the graviton is the condensate's sound):**
  - (c_s − c_γ)/c_γ must lie in [−3×10⁻¹⁵, +7×10⁻¹⁶].
  - **DERIVED:** that requires κ0/(ε0 g) = 1 within −1.4×10⁻¹⁵ / +6×10⁻¹⁵. This is a tuning at the 10⁻¹⁵ level with no symmetry enforcing it in this model.
  - It is consistent with the CITED Liberati–Visser–Weinfurtner result that a shared light cone in a multi-component condensate requires tuning.
- **Dispersion side of the bound (DERIVED from the CITED bound, ASSUMED representative GW frequency 100 Hz):**
  - Even with exact matching, the Bogoliubov term gives Δv/v ≈ (kℓ)²/8 with ℓ = ħ/(m c_s).
  - Staying under 7×10⁻¹⁶ needs kℓ < 7.5×10⁻⁸, i.e. ℓ ≲ 4 cm for λ̄ = c/(2π·100 Hz) ≈ 477 km.
  - This is not a problem if ℓ is microscopic.
- **Honest negative:** coincidence of the cones is **not an output** of the combined medium. It has to be imposed.

## Q2 — does the photon see the acoustic metric?
**(a) Flow — the key test.** The condensate carries uniform flow v = sin k_b = 0.383 (k_b = 2π·2/32 and 2π·3/48).

| run | sound splitting (ω₊ − ω₋)/k at lowest k: meas (pred) | photon splitting/k |
|---|---|---|
| N32, p = 1 | 0.7598 (0.7605) | 0.0000 |
| N48, p = 1 | 0.7615 (0.7632) | 0.0001 |
| N32, p = 0 | 0.7598 (0.7605) | 0.0000 |

- **DERIVED:** sound is Doppler-shifted at every k, matching the CITED acoustic metric's (dx − v dt) structure (pred. ω± in the model section). Light in the same medium is untouched: its splitting is 0.0000.
- The reason is structural (DERIVED from H). A neutral condensate couples to the gauge sector only through n, never through the superfluid velocity, so no v·(E×B)-type term exists.
- Adding one by hand would be a second tuning (its coefficient must equal the acoustic one).
- **Consequences for a draining vortex (DERIVED from (a) and (b), not separately simulated):** light would see only the density dip of the core, i.e. refraction. There would be no ergoregion, no horizon and no frame dragging, all of which phonons do get (CITED Visser).

**(b) Density dip — refraction (quasi-1D, Nx up to 768).** A Gaussian potential dip (width w_d) gives a ground-state density minimum n_min. Right-moving phonon and photon pulses are sent through it. Each delay is measured against a flat-density run and compared with WKB, Δt = ∫(1/c(x) − 1/c0)dx.

| Nx | w_d | p | κ0 | n_min | photon delay (WKB) | phonon delay (WKB) |
|---|---|---|---|---|---|---|
| 256 | 12 | 1 | 1 | 0.503 | 7.502 (7.492) | 6.268 (7.492) |
| 384 | 12 | 1 | 1 | 0.503 | 7.487 (7.492) | 6.373 (7.492) |
| 256 | 12 | 1 | 0.5 | 0.503 | 10.787 (10.596) | 6.277 (7.492) |
| 384 | 12 | 1 | 0.5 | 0.503 | 10.743 (10.596) | 6.383 (7.492) |
| 256 | 12 | 1 | 1 (V0 = 0.3) | 0.701 | 3.807 (3.828) | 3.275 (3.828) |
| 512 | 24 | 1 | 1 | 0.501 | 14.743 (15.020) | 13.474 (15.020) |
| 768 | 24 | 1 | 1 | 0.501 | 14.761 (15.020) | 13.629 (15.020) |
| 256 | 12 | **0** | 1 | 0.503 | **0.000** (0) | 6.277 (7.492) |

- **DERIVED:** with p = 1 the photon is delayed by the condensate's density dip as WKB predicts (to 0.1–2 %). With p = 0 (decoupled) it does not notice the dip at all.
- In the hydrodynamic limit the p = 1 photon equation ε0 Ä_y = ∂_x(κ0 n ∂_x A_y) is the **same equation** as the phonon-phase equation φ̈ = g ∂_x(n ∂_x φ) (DERIVED). So for density alone the two share a conformal optical geometry, up to the constant ratio of Q1.
- The phonon delay falls short of WKB (84–85 % at w_d = 12, 90–91 % at w_d = 24). It approaches WKB slowly as the feature widens, which I attribute to Bogoliubov dispersion and quantum pressure (DERIVED direction, not separately decomposed).
- **2-size check:** the delays are stable from Nx = 256 to 384 and from 512 to 768 (photon within 0.6 %, phonon within 1.7 %).

**Answer to Q2:** the photon sees n(x), the static, density-only part of the acoustic metric. It does not see v(x). That is **two metrics**, not one: g_acoustic(n, v, c_s) for sound and a static conformal metric (n only) for light.

## Q3 — point defects that end flux lines
**(a) Compact-sector monopole pair, uniform condensate (q = 0), N = 16 and 24, compact energy relaxed.**
- The DeGrand–Toussaint count is exactly ±1 at the two ends, at every d ≥ 3. At d = 2 the pair annihilates during relaxation (lattice barrier).
- The fit E(d) = a − b[G_L(d) − d²/(2N³)] uses the lattice Green function plus the torus uniform-flux term (DERIVED; checked exactly against the Fourier quadratic solver, rms 0.0000):
  - N = 16: b = 40.22 → κ_eff = b/4π² = 1.019, rms 0.0024. A linear fit gives rms 0.070.
  - N = 24: b = 40.05 → κ_eff = 1.014, rms 0.0024. A linear fit gives rms 0.098, and its slope halves (0.162 → 0.093) as N grows, so it is not a string tension.
- **FITTED:** the pair energy at infinite separation is a ≈ 8.8–9.0 κ0, about 4.5 κ0 per monopole. These are finite-energy Coulomb particles that terminate the flux lines of the compact sector.

**(b) Coupling to a condensate vortex (p = 1).** κ(x) = κ0 n(x), with n = r²/(r² + 2) for a straight z-vortex (ASSUMED frozen profile).

| N | E(monopole on vortex core) | E(pair far from core) | E(uniform) | binding |
|---|---|---|---|---|
| 16 | 4.173 | 8.064 | 8.635 | 3.89 |
| 24 | 4.101 | 8.352 | 8.602 | 4.25 |

- **DERIVED:** monopoles are strongly attracted to vortex cores, where the gauge stiffness vanishes, at roughly half the pair energy. They bind as **beads** on the vortex.
- **DERIVED (topology):** a vortex of a single neutral condensate cannot end in the bulk, so a monopole cannot be a vortex **endpoint** in this medium. The "monopole at a vortex endpoint" candidate fails. A bound bead is what exists.

**(c) Electric charges (DERIVED).** With q = 0 the dynamics conserve ∇·E exactly (3×10⁻¹⁷). Ice-rule violations, the electric charges of the emergent photon, are therefore allowed but frozen sectors: infinitely massive, with no dynamics. To make them move, charged matter (q ≠ 0) has to be added.

**(d) Higgs control — the charged condensate.**
- **Photon gap (real time):**
  - q = 0.3: ω_γ(k_min) = 0.3579 vs pred 0.3584.
  - q = 0.6: ω_γ = 0.6315 (pred 0.6312) at N = 32, and 0.6143 (pred 0.6141) at N = 48. That is m_γ → q√(n0/ε0) = 0.6.
  - The density mode is gapped too: it becomes the longitudinal plasmon, at 0.6143 vs pred √(ω_B² + q²n0/ε0) = 0.6142. **The massless sound cone is lost along with the photon.**
- **Monopole potential, quadratic London model with fixed sources and m² = q²J** (slope = FITTED string tension σ, size-independent):

  | q | σ (N = 16) | σ (N = 24) |
  |---|---|---|
  | 0 | 0.159 | 0.092 (N-dependent, Coulomb) |
  | 0.3 | 0.876 | 0.848 |
  | 0.6 | 2.471 | 2.461 |
  | 1.0 | 5.020 | 5.017 |

  This is confinement: flux is squeezed into an Abrikosov string. The q = 0.3 row moves 3 % between sizes because its penetration depth 1/q ≈ 3.3 is not ≪ N.
- **Compact model plus a charged London condensate (q = 1, J = 1):** relaxation **annihilates the monopole pair at every separation**, d = 2…8 (N = 16) and d = 2…12 (N = 24). With q = 0 the pair survives at every d ≥ 3. The confining force beats the lattice barrier.

**(e) Hedgehog in a 3-component order parameter, n̂ = r̂ (DERIVED).**
- The lattice gradient energy grows linearly with radius: slope 11.99 (N = 16) and 12.38 (N = 24), against the continuum ½∫|∇r̂|² = 4πR (slope 12.566).
- It is not a finite-energy particle without an extra gauge field (that would be the 't Hooft–Polyakov structure, which needs an SU(2)-type sector, not present here). Its emergent (Berry) charge is magnetic.

**(f) Hopfions (DERIVED, stage 2).** Smooth n̂ textures have divergence-free Berry flux, so Hopfions carry no charge. They stay neutral.

## What is and isn't established
- **Established in this model:**
  - Photon and phonon coexist in one medium, each with a sharp cone.
  - Light refracts in condensate density gradients when the stiffness follows density.
  - Stable, finite-energy Coulomb point defects exist (compact monopoles) and pin to vortex cores.
  - A charged condensate Higgses the photon, gaps the phonon and confines monopoles.
- **Not established / negative:**
  - The cones coincide only by tuning (10⁻¹⁵ for GW170817).
  - Light is not dragged by condensate flow, so the medium is bi-metric.
  - No dynamical electric charges exist without extra charged matter.
  - Monopoles cannot terminate condensate vortices.
  - The hedgehog is not finite-energy.

## Next test
A model in which one microscopic stiffness sets both cones, so that c_γ = c_s is forced by structure rather than chosen. For example, the photon could be built from the condensate's own phase-defect (vortex-string) network in a Coulomb (string-net) phase, so that its κ/ε ratio is fixed by g and n0. The test would measure c_γ/c_s and whether flow drags the photon. Variant: a coupling to the superfluid velocity, v·(E×B), and whether any symmetry fixes its coefficient to the acoustic value.

## Erratum (2026-12-04, from external audit)

**Claim (ChatGPT audit): charged-condensate runs start from a state that violates Gauss's law. TRUE, but small, and the gap result survives.**
- Code: `physics/combined_medium_test.py`, `stage_cones()`, original lines 117–131. For q ≠ 0 the initial E is transverse (∇·E = 0) but ψ carries 1e-3 relative noise, so the conserved constraint G = ∇·E + q n (`Medium.gauss`, line 85–87) starts at q·δn ≠ 0. The old code only reported G after subtracting its mean (the uniform jellium part, which is intended). The residual was 2.6e-3 (q = 0.3) and 5.2e-3 (q = 0.6) at t = 0, i.e. not zero.
- The original text above says the drift of G to 4×10⁻² at t = 240 "is a numerical error, not physics". That attribution is **withdrawn**: most of that growth came from starting off the constraint surface.
- Fix: `stage_cones()` now adds the longitudinal field E_L,i = −conj(b_i)·q·δn_k/|b|² (b_i = 1 − e^{−ik_i}) so that G(x) − mean = 0 exactly at t = 0 (`--project 1`, default). `--project 0` reproduces the old start.

**Impact (rerun, N = 32 full length T = 240, dt = 0.05; same seed; DERIVED/FITTED).**

| q | N | G dev start / end (old) | G dev start / end (projected) |
|---|---|---|---|
| 0.3 | 32 | 2.6e-3 / 4.5e-3 | 3e-16 / 1.9e-5 |
| 0.6 | 32 | 5.2e-3 / 4.1e-2 | 6e-16 / 1.8e-4 |

- With the projected start, the constraint holds to 2×10⁻⁵ (q = 0.3) and 2×10⁻⁴ (q = 0.6) over t = 240, 200× smaller than before. The residual drift is the integrator's (RK4 for ψ with a leapfrog for A, E), still not zero.
- Photon gap, lowest k (FFT peak, dω = 0.026), old → projected, with theory √(4 sin²(k/2) + q²):

  | q | old | projected | theory |
  |---|---|---|---|
  | 0.3 | 0.3579 | 0.3580 | 0.3584 |
  | 0.6 | 0.6315 | 0.6315 | 0.6312 |

  All four photon modes (m = 1–4) and all four sound modes agree to 4 decimals between old and projected at both q. The longitudinal plasmon (sound branch) is likewise unchanged (0.6318 at q = 0.6).
- N = 48, q = 0.6 (also rerun): G dev 5.2e-3 → 4e-16 at start, end 4.2e-2 (old) → 1.9e-4 (projected). Photon gap 0.6143 (old) and 0.6143 (projected) vs theory 0.6141; modes m = 1–4 agree to ≤ 1e-4.
- **Conclusion: the Higgs result (photon gap m_γ = q√(n0/ε0), sound gapped into the plasmon) is unchanged.** Only the description of the Gauss-law drift changes.
- Scope checks (DERIVED by reading the code): the neutral runs (q = 0) hold ∇·E = 0 to 1e-17 and are unaffected. The static monopole-pair relaxations (Higgs control (d)) use fixed sources and are not time evolutions. The "photon gap = c_s·M/√β" result in the fluid-vs-string-net note comes from exact eigenvalues of a Stückelberg dynamical matrix (`fluid_vortex_photon_test.py`, `stueck_modes()`, line 26–41), which has no initial state, so the Gauss-law start does not touch it.

Raw output: `/tmp/em5/cones/`; text copy in `physics/audit_erratum_results.txt`.
