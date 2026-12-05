# Lock/release as a local phase switch: does the flip time predict τ_c? (PHY-71, 2026-12-04)

- **Hypothesis (Dan, ASSUMED):** a hopfion lock/release is a *local* switch between two phases of one medium: the fluid-ordered (superfluid) phase, in which vortices/knots are localized, particle-like objects, and the vortex-condensed (proliferated) phase. The question is whether the time for that local flip predicts the paper's release delay τ_c = 0.35–0.9 as **without tuning**.
- **Script:** [physics/phase_switch_tau_c.py](physics/phase_switch_tau_c.py) (NumPy only; stages `uniform`, `hyst`, `quench --grid A..F`, `scales`). **Tables:** [physics/phase_switch_results.txt](physics/phase_switch_results.txt). **Checkpoints:** `/tmp/phase` (not committed). Fixed seeds; each 2D run takes about 6 s.
- **Builds on:** [emergent-em-test](emergent-em-test-2026-12-04.md), [string-net-photon-test](string-net-photon-test-2026-12-04.md), [combined-medium-test](combined-medium-test-2026-12-04.md), [fluid-vs-stringnet-test](fluid-vs-stringnet-test-2026-12-04.md), [tau-c-mechanism-search](tau-c-mechanism-search-2026-12-01.md), [do-si-do-deep-dive](do-si-do-deep-dive.md), [published-data-tests](published-data-tests-2026-11-30.md).
- **Labels:** DERIVED (computed here), CITED (quoted from a source fetched 2026-12-04, §8), REPO(commit/file) (carried from an earlier committed result), ASSUMED (modelling choice), FITTED (a value chosen or read off to match something), UNVERIFIED. Nothing is tuned to τ_c.

## 0. Verdict (plain)

1. **The window is not predicted. It can only be hit by choosing a parameter (FITTED).** Every switching time the model produces has the form τ = F × ħ/μ (= F × ξ/c_s) or F′ × R/c_s. Here μ (the medium's energy scale), the damping γ, the region size R, the drive strength, the ramp time and the noise level are all free. Over the scanned range the measured times give F from 0.12 to above 20, unbounded near a threshold (DERIVED). Landing in 0.35–0.9 as needs μ/F = 0.73–1.88 keV, or R/F′ = 0.10–0.27 nm if c_s = c. Nothing in the medium fixes either.
2. **No independent scale selects the window.** The Compton time is 272× below it and ħ/Ry is 54× above it. a₀/c is 2× below, and 2a₀/c = 0.353 as sits right on the lower edge, but that is the known numerology hit, p ≈ 0.86 in REPO tau-c-mechanism-search. Five of ten tabulated K-shell binding energies (Ne, Na, Mg, Al, Si) give ħ/E_K inside the window. K edges grow steadily with Z, so *some* element has to land there, and an element-dependent time is not the universal τ_c the paper assumes. These are **coincidences, not predictions**.
3. **The upper edge is itself ħ/E_probe.** Fork A's ceiling is τ₀ ≲ (ħ/E_e)·√(1/V−1), with ħ/E_e = 896 zs (REPO do-si-do-deep-dive §1). Any model whose release time is ħ/(energy deposited by the probe) lands near the upper edge by construction. That is circular, not support.
4. **The phase switch is not universal.** In the model, the release time depends on drive strength (3.1–4.6× at fixed γ in the scan), ramp time (5.7×), and region size when damping is absent (4.7×). It also has a threshold and critical slowing in the first-order variant. The paper's τ_c is ASSUMED universal, the same for every atom, shell and energy (REPO ROADMAP). So the phase-switch picture contradicts that assumption rather than deriving it. That gives a testable signature (§6), but it is not a derivation of τ_c.
5. **Asymmetry and hysteresis come out naturally (DERIVED, qualitative).** Re-locking (re-ordering) is slower than unlocking by 1.6–30× with damping. In the first-order variant there is real memory: if the drive is only partly returned (r_back = 0.9), the region stays released indefinitely, with 24 trapped vortex windings. The *ratio*, however, is also set by free parameters, and its sign flips without damping (lock 0.5–1.3× unlock).
6. **A structural problem with the mapping (DERIVED from CITED duality and REPO stage 4).** In the 2D particle–vortex dual, the *superfluid* phase is where the dual photon is massless; vortex condensation is the Higgs (Mott-insulating) phase, where it is **gapped** (CITED Senthil–Son–Wang–Xu §2). In 3D the condensed vortex strings make all three modes massive (REPO fluid-vs-stringnet, gap c_s·M/√β). So "released = vortex-condensed = wave-like" puts the gapless waves on the wrong side. The consistent reading is reversed: a *locked* particle is a localized vortex-condensed (gapped) bubble inside the ordered medium, and release is that bubble healing and radiating gapless sound. Either way, the times belong to the same ħ/μ and R/c_s families with free coefficients, so the verdict above does not change.
7. **Coherent reading is already excluded.** The switch is a smooth causal relaxation, not an all-pass. If it acts coherently on the electron amplitude, it is the kind of kernel already excluded for τ_c above ~21–113 zs (REPO ROADMAP, cross-track synthesis). It can survive only in the incoherent / pure-delay reading.

**Honest negative:** the local phase switch does **not** predict τ_c. It gives a dimensional family τ ~ ħ/μ with free μ, plus non-universal drive dependence.

## 1. What τ_c is in the repo (REPO)

- **Observable.** τ_c is the mean of a finite, ASSUMED-universal release time of a bound electron after a probe "opens the lock" (an exponential release kernel with lock/unlock hysteresis τ₊ ≠ τ₋; ROADMAP l.11; do-si-do-deep-dive §1). In H₂ two-centre photoemission (Grundmann et al. 2020), independent exponential site release with means τ± gives the birth-time shift Δt = [arctan(ω_eτ₊) − arctan(ω_eτ₋)]/ω_e ≈ d cosβ/(1+(ω_eτ₀)²) and a visibility factor F = [1+(ω_eτ₀)²]⁻¹.
- **Upper number 0.76–0.90 as (fork A, conditional ceiling).** With observed visibility V_obs ≈ 0.50–0.58 and unsuppressed visibility ≤ 1: τ₀ ≲ 896 zs·√(1/V_obs − 1) (do-si-do-deep-dive l.31). 896 zs = 1/ω_e = ħ/E_e. The two ends are two visibility benchmarks, not a confidence interval. Fork B (shared release) has no such ceiling.
- **Lower number 0.35 as.** This is the T5 bound |d| < 350 zs (95 %) on an extra *angle-dependent* odd term in the H₂ birth delay, after comparison with correlated TDSE (Liang et al. 2021, via the Grundmann thesis Fig. 12.4C; published-data-tests T5, commit ee733ec). It replaced the earlier 425 zs.
- **Status.** 0.35–0.9 as is a **motivating range of ceilings**: not a measurement, not a window, and not a lower bound on an isotropic τ_c. The only real ceiling on a universal τ_c is the attoclock, 10.3 as at 95 % (ee733ec, 0b41390). Coherent minimum-phase kernels are excluded for τ_c ≳ 21–113 zs; the pure-delay / clock-offset branch is allowed anywhere under the attoclock ceiling (all-pass-precision-requirements, tau-c-mechanism-search).

## 2. Model (ASSUMED)

A stochastic damped Gross–Pitaevskii / time-dependent Ginzburg–Landau field in 2D, units ħ = m = 1, bulk μ = m c_s² = 1, so c_s = 1 and ξ ≡ ħ/(m c_s) = 1. The time unit is ξ/c_s = ħ/μ:

  ∂_tψ = −(i+γ)[−½∇²ψ + μ_loc(|ψ|²) ψ] + η,  ⟨ηη*⟩ = 2γT δ(x−x′)δ(t−t′)

- **Second order (continuous):** μ_loc = |ψ|² − ε. Here ε = 1 outside a disk of radius R. *Unlock:* inside the disk ε → −ε_d (the disordered phase). *Lock:* ε → +1.
- **First order (barrier):** μ_loc = r − 2|ψ|² + |ψ|⁴, i.e. f = rn − n² + n³/3. This is bistable for 0 < r < 1, with coexistence at r = 3/4, the ordered spinodal at r = 1, and the disordered spinodal at r = 0. Outside the disk r = −1 (ordered). *Unlock:* r → r_in > 1. *Lock:* r → −1, or only part-way, to r_back (memory test).
- **Observables:** the disk-mean density relative to the locked value. t_unlock50 is the time to fall to 50 %; t_lock50 and t_lock90 are the times to recover to 50 % and 90 %. The vortex count is the number of 2π phase windings on plaquettes inside 0.8R.
- **Numerics:** 96² grid with dx = 0.5 (L = 48 ξ), dt = 0.02 split-step (exact kinetic step plus midpoint RK2), smooth disk edge of width 0.5ξ. The time in the released phase is 30 ξ/c_s.
- **What γ is.** γ is the coupling to whatever absorbs the released energy (a bath). With γ = 0 the switch is purely conservative.

## 3. Derived switching-time formulas (DERIVED)

**Uniform mode, second order.** With n = |ψ|²:
- Unlock obeys n′ = −2γ n(n + ε_d), which gives
  **τ_unlock(½) = (ħ/μ) · ln[(1+2ε_d)/(1+ε_d)] / (2γ ε_d)**.
  For ε_d ≫ 1 this tends to (ln 2/2γ) · ħ/(ε_d μ), i.e. ħ over the deposited energy, divided by γ.
- Lock obeys logistic growth from the noise floor n₀:
  **τ_lock(½) = (ħ/μ) · ln[(1−n₀)/n₀] / (2γ)**,
  which depends on the noise logarithmically.
- These formulas match direct ODE integration to 4 digits (`uniform` stage). The uniform lock/unlock ratio at n₀ = 10⁻³ is 9.5, 17.0 and 47.0 for ε_d = 0.25, 1 and 4, independent of γ.

**Real space, second order.** Re-locking is front- and flow-limited rather than logistic. The surrounding ordered medium refills the disk:
- With γ = 0.3: t_lock50 = 2.82, 5.37 and 7.96 for R = 4, 8 and 12, i.e. ≈ 0.64 R/c_s + 0.25 (a slope read off three points, so descriptive).
- With γ = 0 (no bath): unlock is drainage by sound, t_unlock50 = 2.81, 8.40 and 13.21, ≈ 1.3 R/c_s. For R ≥ 8 the disk never drains fully (n_min = 0.12–0.22).

**First order.** Near the ordered spinodal r = 1 + δ, μ_loc ≈ (n−1)² + δ. This saddle-node bottleneck gives **τ ≈ (ħ/μ)·π/(4γ√δ)**, a δ^(−1/2) divergence (critical slowing). Numerically the time to n = 0.1 is 31.5, 19.3 and 11.1 for δ = 0.01, 0.03 and 0.1. The fitted exponent is −0.45, approaching −½ as δ → 0. Below threshold (δ < 0) there is **no release at all** in mean field.

**General form.** τ_release = (ħ/μ) · F(ε_d or δ, γ, R/ξ, ramp/(ħ/μ), T/μ). There is no parameter-free number in F.

## 4. 2D simulation results (DERIVED; single runs, seed spread ≤ 0.4 % for unlock and ≤ 2 % for lock, from seeds 1–3)

| run | t_unlock50 | t_lock50 | t_lock90 | lock50/unlock50 | windings released / end |
|---|---|---|---|---|---|
| 2nd, γ=0.1, ε_d=0.25 | 2.76 | 5.75 | 9.33 | 2.1 | 0 / 0 |
| 2nd, γ=0.1, ε_d=1 | 1.83 | 6.18 | 9.69 | 3.4 | 10 / 0 |
| 2nd, γ=0.1, ε_d=4 | 0.74 | 6.53 | 10.00 | 8.8 | 116 / 0 |
| 2nd, γ=0.3, ε_d=0.25 | 1.16 | 4.45 | 7.94 | 3.8 | 6 / 0 |
| 2nd, γ=0.3, ε_d=1 (reference) | 0.67 | 5.37 | 9.43 | 8.0 | 66 / 0 |
| 2nd, γ=0.3, ε_d=4 | 0.25 | 5.90 | 10.12 | 23.6 | 113 / 0 |
| 2nd, γ=1, ε_d=0.25 | 0.37 | 2.25 | 4.06 | 6.1 | 11 / 0 |
| 2nd, γ=1, ε_d=1 | 0.20 | 3.16 | 6.98 | 15.8 | 65 / 0 |
| 2nd, γ=1, ε_d=4 | 0.12 | 3.66 | 8.76 | 30.5 | 112 / 0 |
| ref, R=4 / R=12 | 0.61 / 0.68 | 2.82 / 7.96 | 4.53 / 16.02 | 4.6 / 11.7 | 2 / 188 |
| ref, ramp 2 / ramp 8 | 1.70 / 3.81 | 6.39 / 9.86 | 10.43 / 13.46 | 3.8 / 2.6 | 67 / 65 |
| ref, T=10⁻⁵ / 10⁻² | 0.68 / 0.66 | 5.39 / 5.30 | 9.49 / 9.32 | 7.9 / 8.0 | 27 / 83 |
| 2nd, γ=0, R=4 / 8 / 12 | 2.81 / 8.40 / 13.21 | 3.57 / 4.85 / 6.52 | 5.11 / 9.79 / 11.03 | 1.27 / 0.58 / 0.49 | ≈1 / 0 |
| 1st, γ=0.3, r_in=1.25 / 2 / 4 | 1.53 / 0.75 / 0.33 | 2.42 / 2.58 / 2.72 | 4.12 / 4.29 / 4.47 | 1.6 / 3.4 / 8.2 | 49 / 77 / 110 |
| 1st, r_in=2, R=4 / 12 | 0.65 / 0.76 | 1.33 / 3.75 | 2.05 / 7.08 | 2.0 / 4.9 | 4 / 218 |

**Checks.**
- The 2D unlock reproduces the uniform formula where flow is unimportant: 0.67 vs 0.676 (γ=0.3, ε_d=1) and 0.20 vs 0.203 (γ=1, ε_d=1).
- It deviates where it should. With weak damping, GP flow helps drain the disk (2.76 vs 3.65 at γ=0.1, ε_d=0.25). For very fast quenches the release is limited by the smooth edge and the sampling (0.12 vs 0.073).

**Memory / hysteresis (grid E, first order, r_in = 2, partial relock to r_back).**

| r_back | 0.0 | 0.5 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|
| t_lock50 | 4.10 | 6.79 | 10.76 | 20.37 | **never** (n_end = 0.02, 24 trapped windings) |

The lock time diverges as r_back approaches a threshold between 0.8 and 0.9. Proximity to the ordered bulk lets the R = 8 disk re-order slightly past the bulk coexistence point 0.75 (finite-size effect, UNVERIFIED in detail).

**Mean-field sweep loop.**
- At sweep rate 10⁻³: switch up at r = 1.03, switch down at r = −0.21 (width 1.25).
- At rate 10⁻²: up at 1.15, down at −0.72 (width 1.87).

The loop width depends on the drive rate and on the noise floor (ASSUMED 10⁻⁹). That is rate-dependent hysteresis, as Dan's carabiner-gate picture requires.

**Vortices.** In the released phase the disk holds 2–218 windings, scaling with area and drive. That is proliferation, but its density is set by the noise T as well (27 at T = 10⁻⁵ vs 83 at 10⁻²), so the drive alone does not fix how "wave-like" the released phase is. After a full relock all windings annihilate (0 at the end of every full-relock run).

## 5. Map to physical scale (inputs CITED; arithmetic DERIVED)

- **Window.** ħ/τ = **0.731–1.881 keV**; cτ = **0.105–0.270 nm = 1.98–5.10 a₀** (ħ = 6.582119569×10⁻¹⁶ eV s, c = 299 792 458 m/s, a₀ = 5.29177210544×10⁻¹¹ m, CITED NIST).
- **Requirement.** For τ = F·ħ/μ, the window needs μ = F × (0.73–1.88 keV). With F from 0.12 to above 20 from the scan, μ could be anything from about 90 eV to beyond 38 keV. **μ and F are both free → FITTED.**
- **If the medium's sound speed is c (ASSUMED for a spacetime medium):** ξ = ħ/(m c) and μ = m c², so the medium quantum would need a mass of F × (0.73–1.88) keV/c². No such mass appears anywhere in the repo's medium.
- **If m = m_e (ASSUMED):** ξ = ƛ_C and ħ/μ = ħ/(m_e c²) = 1.29 zs, so F would have to be 270–700, i.e. chosen.
- **Size-limited (γ = 0):** τ ≈ 1.3 R/c_s needs R/c_s ≈ 0.27–0.69 as. With c_s = c that is R = 0.08–0.21 nm, about 1.5–3.9 a₀. R is free (the repo's earlier knot-untying result was likewise tunable: r₀ ≈ 2–3×10⁻²¹ m, REPO ROADMAP l.90).

**Independently motivated scales (`scales` stage):**

| scale | time | vs window |
|---|---|---|
| Compton time ħ/(m_ec²) | 0.00129 as | 272× below |
| λ_C/c | 0.0081 as | 43× below |
| a₀/c | 0.1765 as | 1.98× below |
| 2a₀/c | 0.353 as | in (lower edge; REPO numerology, p ≈ 0.86) |
| ħ/Ry (H 1s, 13.6 eV) | 48.4 as | 54× above |
| ħ/E_K, C / N / O / F | 2.32 / 1.61 / 1.21 / 0.94 as | above by 2.6 / 1.8 / 1.35 / 1.05× |
| ħ/E_K, Ne / Na / Mg / Al / Si | 0.756 / 0.615 / 0.505 / 0.422 / 0.358 as | **in** (coincidence: element-dependent, and K edges rise monotonically with Z, so a crossing is guaranteed) |

## 6. Falsifiers and what the idea adds beyond τ_c

The phase-switch reading makes predictions that differ from a universal constant τ_c (DERIVED in the model; the mapping of drive to experiment is ASSUMED):

1. **Drive dependence.** For a strong drive, τ_unlock ∝ ħ/(γ × energy deposited). The delay should *shrink* as the deposited energy or intensity grows. A delay that is constant across photon energy and intensity, at a precision better than its predicted variation, falsifies the switch reading. Note: τ = ħ/E with coefficient 1 is already excluded by helium (REPO cdd9855). With a free coefficient 1/γ, a quantitative helium check needs γ, which is not fixed (UNVERIFIED).
2. **Threshold and critical slowing (first-order variant).** If the drive couples through the angle of incidence, as Dan's knot-locking picture says, then ε_d = ε(θ) (the cos²θ projection is ASSUMED). The model then predicts no release below a threshold angle and a delay diverging as (drive − threshold)^(−1/2) just above it. That gives a sharp angular signature. The H₂ T5 bound constrains only an *odd* angular term (|d| < 350 zs). An even-in-angle law needs the separate P₂ fit, which has not been done (UNVERIFIED).
3. **Ramp dependence.** The delay grows with the drive's rise time (0.67 → 3.81 ξ/c_s for ramps 0 → 8). Prediction: shorter attosecond pulses give a shorter delay. A pulse-duration-independent delay falsifies it.
4. **Memory.** A partial reset leaves the region released (r_back = 0.9 run). Prediction: in pump–probe sequences, a second probe arriving before full relock would see no new delay. That is in principle testable with two-pulse sequences (not designed here).
5. **Coherence.** Any detection of a coherent minimum-phase-type release kernel above ~21–113 zs is already excluded (REPO). If the switch is coherent, it is dead now.

**What would rescue it as a prediction:** an independent derivation of μ (or of R and c_s) and of γ from the medium. For example, γ could come from the radiation impedance into the photon sector, which the stage-3/4 notes found to be a free speed ratio. That derivation would have to give F·ħ/μ in 0.35–0.9 as before anyone looks at the window. Nothing in today's chain fixes those numbers.

## 7. Limitations

- 2D only; a classical field with additive noise; the bath is a single constant γ; the smooth edge and dt limit resolution of the fastest quenches (≈ 0.1 ξ/c_s).
- 3D knot (hopfion) unwinding was not simulated here. The repo's 3D hopfion runs (hopfion-nucleation-3d-2026-12-02) found size-tunable times, which does not change the conclusion.
- One seed per grid point, with a seed spread at the reference points.
- The 2D "disordered = vortex-condensed" identification follows from the cited duality. The coarse TDGL field cannot distinguish a vortex plasma from a featureless normal state except through the winding count.

## 8. Sources fetched this session (CITED, 2026-12-04)

- **NIST CODATA** (physics.nist.gov/cgi-bin/cuu/Value): ħ = 1.054571817×10⁻³⁴ J s; ħ = 6.582119569×10⁻¹⁶ eV s; c = 299 792 458 m/s; a₀ = 5.29177210544×10⁻¹¹ m; α = 7.2973525643×10⁻³; m_ec² = 0.51099895069 MeV; R_∞hc = 13.605693122990 eV; λ_C = 2.42631023538×10⁻¹² m; ħc = 197.3269804 MeV fm.
- **X-ray Data Booklet, Table 1-1** "Electron binding energies, in electron volts" (xdb.lbl.gov/Section1/Table_1-1a.htm), K 1s: H 13.6, C 284.2, N 409.9, O 543.1, F 696.7, Ne 870.2, Na 1070.8, Mg 1303.0, Al 1559.6, Si 1839.
- **Senthil, Son, Wang, Xu**, "Duality between (2+1)d quantum critical points", arXiv:1810.05174 (Phys. Rep. 827, 1 (2019)), §II. Quotes: "the free Maxwell theory describes a single linear dispersing massless mode just as the Goldstone theory"; "we can hope to recover the symmetry preserving (Mott insulating) phase … by proliferating the vortices. Formally this corresponds to the Higgs phase"; "in the superfluid phase the charges are condensed but the vortices are costly. In the insulating phase on the other hand the charge is gapped but the vortices have 'condensed'."
- **del Campo & Zurek**, "Universality of Phase Transition Dynamics: Topological Defects from Symmetry Breaking", arXiv:1310.1600 (abstract): the Kibble–Zurek mechanism describes nonequilibrium dynamics near critical slowing down and "estimate[s] the density of defects as a function of the quench rate". It is used here only qualitatively; KZ exponents were not tested.
- **REPO carried:** τ_c definition and bounds (do-si-do-deep-dive §1; published-data-tests T5, ee733ec, 0b41390), coherent-kernel exclusion (ROADMAP, cross-track synthesis), helium ħ/E exclusion (cdd9855), 2a₀/c numerology p ≈ 0.86 (tau-c-mechanism-search), photon gap c_s·M/√β (fluid-vs-stringnet).
