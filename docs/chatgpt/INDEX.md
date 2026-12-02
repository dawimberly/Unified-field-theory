# ChatGPT Physics research index

**Conversation date range** 2025-03-30 to 2026-12-01 (recovered records)

**UNVERIFIED** This index catalogs the recovered Hopfion capture rule, field-stability and induced-gravity research. **ASSUMED** The original hypotheses remain working premises where the archive treated them as such. **UNVERIFIED** Missing conversation dates, provisional claims and incomplete citation locations remain open.

## Latest checkpoint — December 1, 2026

- [Cross-track synthesis and repo map (PHY-56)](cross-track-synthesis-2026-12-01.md), [script](physics/cross_track_synthesis.py), [Roadmap](../ROADMAP.md).
  - **Map:** the release time τ_c is the one core claim. The superfluid, hopfion, spin-2, dark-energy and solved-math tracks are separate optional side tracks, each with a status.
  - **DERIVED pairwise map:** none of the 15 pairs links the core to a side track. Three side-track links are real: superfluid↔hopfion (Babaev–Faddeev–Niemi exact σ-model map), superfluid↔dark energy (Volovik, qualitative), spin-2↔dark energy (a shared, unsolved tadpole).
  - **Combination #1 (CITED Hilbert/Kramers–Kronig delay↔cross-section relation, Kheifets 2025 and arXiv:2301.03697, plus XERT Si/Au absolute attenuation):** the coherent minimum-phase reading that the keV proposal relied on predicts 74–99 % keV photoabsorption suppression. That is excluded, giving τ_c < 48–69 zs. Generic positive kernels allow S(5 keV) ≤ 14–56 zs; a contrived 2-population kernel allows up to 264 zs.
  - **Combination #2 (all-pass corollary):** E_1/2 = 2ħ/τ_c, S(5 keV) = 224–829 zs.
  - **Combination #3 (Margolus–Levitin):** τ_c cannot be a full bound→free time below 1.15–2.95 keV.
  - **Dead ends:** reconnection timescale = atomic time/2π = 3.85 as (a coincidence); Anderson–Higgs/analogue/LIV (excluded ≥10²²); decoherence (tunable); lock vs dark energy (10⁵–10⁷ off).
  - **Follow-up (same day, literature check):** the missing-flux loophole is **closed** (§9 of the synthesis). XERT subtraction and calorimetry alone cannot close it, but Si photodiode ionization vs cryogenic radiometers (1 % at 5 keV → τ_c < 21 zs) and the SACLA XGMD (photoions/photoelectrons) vs the AIST radiometer (within 4 % at 4.4–13.8 keV → conservative gas bound τ_c < 113 zs) would have seen a 29–99 % ionization deficit. Solid-state-only caveat weakened.

- [Working paper (PHY-57): Causality and absolute photoionization bounds on a universal photoemission release time](../paper/release_time_bounds.pdf), [source](../paper/release_time_bounds.tex), [notes](../paper/README.md). arXiv-style working paper (Dan Wimberly; 1 December 2026, revised the same day). Collects the min-phase exclusion ($\tau_c<48$/$69$ zs attenuation; $<113$ zs gas; $<21$ zs Si) for any $\tau_c$ above those bounds; restates $0.35$--$0.9$ as as a motivating range (not a lower bound on isotropic $\tau_c$; only real ceiling is the attoclock, $10.3$ as at $95\%$); Sainadh $1.8$ as is a Yukawa--Coulomb TDSE limit, not a bound on $\tau_c$; Margolus--Levitin with $h\nu$ (thresholds $1.15$--$2.95$ keV as photon energy); the causal all-pass as a *delay* (inner function; attoclock sign no longer distinguishes it from a clock offset); and full references with DOIs/arXiv ids. Novelty of applying KK to a universal release kernel is labelled unverified beyond literature searches. Not submitted.

- [All-pass keV streaking and attoclock precision requirements](all-pass-precision-requirements-2026-12-01.md), [script](physics/allpass_streaking_spec.py), [figure](figures/allpass_streaking_signature.png). Replaces the keV half of [precision-requirements-2026-11-30.md](precision-requirements-2026-11-30.md) (excluded minimum-phase kernel). **CITED** NIST ħ, c, m_e c², a_0; Ji–Kheifets arXiv:2301.03697 (UHP analyticity); Wigner 1955; LCLS-II-HE fact sheet and 2026 talks; Driver et al. 2024 (including SI ~10 as and c-VMI “few hundred eV”); Yan et al. 2024 (EuXFEL 9 keV, 200 as); SwissFEL Aramis 1.77–12.4 keV and <10 fs (all fetched 2026-12-01). **DERIVED** The causality-compatible all-pass is the Blaschke factor H = (E − iγ)/(E + iγ), not the PHY-56 form (1 − ix)/(1 + ix), which has a UHP pole. |S| is unchanged from synthesis §4 (224–829 zs at 5 keV; 322–888 zs at 12.8 keV); the signed delay is a *delay* (revised the same day; a causal all-pass cannot be an advance). Best pair: 10–100 eV vs the highest available fast line; scan through E_1/2 = 1.46–3.76 keV (E = kinetic energy assumed; the keV-test spec is conditional on that). 3σ at 0.35 as needs 74.5 zs at 5 keV (×134 vs 10 as) or 107 zs at 12.8 keV (×93). Wigner −a_0/v = −28 as at 10 eV does not exclude a 0.90 as delay; sum rules are automatic for |H| = 1. Weakness: no mechanism for a universal amplitude zero; a slow-electron delay falling at high E also resembles ordinary Wigner delay. Attoclock magnitude spec unchanged (σ ≤ 0.213 as, ×30); the attoclock sign no longer distinguishes all-pass from the clock-offset branch (both are delays; the −10.6 as residual is the wrong sign for both). Best magnitude test remains the attoclock; the two-line keV scan is now the *only* discriminator — LCLS-II-HE / EuXFEL, next-generation (timing gap plus keV imaging).

- [Mechanism search for τ_c (PHY-58)](tau-c-mechanism-search-2026-12-01.md), [script](physics/tau_c_mechanisms.py). 21 candidates; none predicts a universal τ_c in the motivating range. Revised the same day: Abraham–Lorentz has the *wrong* sign for a causal all-pass (an acausal advance); the 2a₀/c numerological target predicts **+0.0495° for both branches** (a delay), distinguished only by keV half-saturation at γ* = 3728.9 eV.

- [Hopfion knot locking: particle properties without tuning?](hopfion-knot-locking-tests.md) and [script](physics/hopfion_knot_tests.py) — "do-si-do" in earlier docs = metaphor for hopfion knot locking. **CITED** Sutcliffe 2007 Faddeev–Skyrme energies Q=1–16, Vakulenko–Kapitansky/Ward bound, Faddeev–Niemi glueball proposal, Morningstar–Peardon 1999 and Athenodorou–Teper 2020 lattice glueballs, Buniy–Kephart, Adkins–Nappi–Witten, Manko–Manton–Wood, Lau–Manton, Gillard–Harland–Speight, AME2020, Babaev et al., Hall et al., Kleckner–Irvine, Kleckner–Kauffman–Irvine, Finkelstein–Rubinstein, Krusch–Speight, Jehle, Bilson-Thompson (all fetched 2026-12-01). **DERIVED** Hopfion energy ratios are parameter-free (E ≈ 1.22 Q^{3/4}) and fail the glueball spectrum: 2⁺⁺/0⁺⁺ off by 6.7σ (MP) / 17.5σ (AT), 3 classical states vs 15–20 glueballs; the only hit (Q=3 within 0.4%) lands on different J^PC in the two lattice sets with look-elsewhere p ≈ 0.1 (**coincidence**). Buniy–Kephart's tight-knot fit is matched by random masses 22% of the time. Hopfion binding as nuclei is 38–155× too large; Skyrmions (3 fitted params) get ¹²C band-slope ratio to 3% but binding ×19 too large. GP knot untying t ≈ 0.6 (r₀/ξ)² ξ/c reaches 0.35–0.9 as only with r₀ ≈ 2–3×10⁻²¹ m chosen by hand (consistent with 0eedd10: τ_c is not a vacuum property). Odd-Q hopfions can be fermions (spin ½ locked to isospin ½), but no lepton mass ratio emerges (μ/e needs Q ≈ 1200). Untie:retie 9.6:1 per reconnection; pure σ-model knots never unlock. Next test: collective-coordinate J^PC spectrum of Q=1,2 hopfions vs lattice.

- [Rogue-wave release test (2026-12-02)](rogue-wave-release-test-2026-12-02.md) and [script](physics/rogue_wave_release_test.py) — **CITED** Peregrine 1983 (3× peak), Akhmediev breather and MI gain (Chin–Ashour–Belić 1510.08586, 1607.04504), Benjamin–Feir, Malomed 2D/3D collapse, Salman 2013 (Hasimoto: vortex filament → focusing NLS), Bludov–Konotop–Akhmediev matter rogue waves, Romero-Ros 2024 Peregrine in repulsive two-component BEC, Donley 2001 collapse, Chin et al. Feshbach review, Solli 2007. **DERIVED** Defocusing GP is MI-stable (×1.67) while focusing grows ×10⁴ with rates matching theory to 0.014; Peregrine reaches 3.00000 and is exactly time-symmetric (no hysteresis); onset ∝ ln(1/seed). A vacuum-wide attractive fluid is **excluded** (light unstable every 0.1–0.3 nm; 2D/3D collapse). **Verdict: viable with a new assumption** — rogue Kelvin-wave breathers on a knotted vortex (Hasimoto) with reconnection as the one-way step; angle has no counterpart; time scale **FITTED** (r₀ ≈ 5–8×10⁻²¹ m or U ≈ 0.7–1.9 keV), so τ_c is not predicted. Consistent with the 48–125 zs minimum-phase bounds (|H|=1 per event). Next: GP trefoil-knot breather + reconnection simulation.

- [Superfluid + superconducting spacetime as the 4th dimension](superfluid-superconducting-spacetime.md) and [script](physics/superfluid_spacetime_checks.py) — **CITED** Volovik, Barceló–Liberati–Visser, Zloshchastiev, Huang, Babaev–Sudbø–Ashcroft ("superconducting superfluid"), Weinberg–Witten, PDG 2024, LHAASO, Liberati–Maccione, Planck, Eöt-Wash, MICROSCOPE (all fetched 2026-12-01). **DERIVED** A GP superfluid (defocusing cubic NLS, globally well posed) with quantized vortices regulates blowup, but a photon-phonon needs a healing length ξ < 2.3×10⁻³² m (LHAASO E_LIV,2 > 10⁻³ M_Pl). A viscous/non-Newtonian (dissipative) vacuum is constrained to ℓ_ν ≤ 5×10⁻⁶⁵ m. The vacuum is a superconductor for W/Z (Meissner lengths 2.5/2.2×10⁻¹⁸ m) but not for light (EM penetration length > 2×10¹¹ m). Mass = reactive stiffness (inductance), not resistance; gravity is not drag (MICROSCOPE η ~ 10⁻¹⁵). "Fluid = 4th dimension" is coherent only as emergent time (a preferred frame, Planck-suppressed); the KK-phase reading contradicts a massless photon; a bulk extra dimension is < 30 μm. **Honest negative:** τ_c = 0.35–0.9 as cannot be a vacuum property (excluded ×10²² as healing time, ×10⁵⁴ as viscoelastic relaxation).

- [Audit of repo assumptions against 2026 settled mathematics](solved-math-2026-audit.md) — **CITED** (sources re-fetched this session). Alpöge's Lean proof of the Riemann hypothesis, including GRH for Dirichlet L-functions, was certified by the Lean FRO and Mathlib on 21 November 2026; Clay still lists it Active, with no prize. OpenAI's 8 September forced Navier–Stokes blowup addresses Clay C and D; Clay called it "apparently been settled" on 11 September, still lists it Active, and has awarded no prize. The 20 November unforced (A/B) claim is **UNVERIFIED** (numerical certificate unreleased). A 2026 Yang–Mills existence construction does not prove the mass gap. **DERIVED** from a full-tree search: no repo calculation assumes RH or NS regularity, so nothing is confirmed or contradicted. ζ(2), ζ(3), ζ(9) and "Riemann" as tensor or quadrature are not RH. "Mass gap" hits are laboratory mass ratios, not Jaffe–Witten. The hypersphere multi-fluid churn is an **ASSUMED** mapping, not Navier–Stokes; if it were a literal smooth continuum fluid, a regulator would be needed, and the repo already has candidate cutoffs (Planck, compactification, chronon, lattices) that are not derived as NS regulators.

- [Daily status 2026-12-01](daily-status-2026-12-01.md) — **UNVERIFIED** No new analytic insight or numerical result on the isolation-suppression / correlated-trial problem. Independent-product trial remains the strongest explicit upper bound. Open next: small-$F$ DMRG / exact inter-edge diagonalisation, local-doubles variational CC, or shallow algebraic quantum-expander circuit trial on $F=4$–$6$.

## Latest checkpoint — November 30, 2026

- [Precision requirements for the τ_c window](precision-requirements-2026-11-30.md) and [script](physics/precision_requirements.py) — **DERIVED** Testing τ_c = 0.35–0.9 as needs a total σ ≤ 0.213 as for 95% exclusion (0.117 as for 3σ at 0.35 as). Attoclock (H, 770 nm): ×30 overall; intensity scale ≤ 0.27 % (the best demonstrated 1 % leaves a 0.44 as floor), TDSE/Yukawa offsets ≤ 0.017°, ≈650× data. Longer λ shrinks the angular signal. keV streaking: ×54+ at 5 keV. H₂ angle: tests only an angle term; settling the +106 zs residual needs 35 zs (×3.5: 4× events, zero point ±0.006 au). The best target is the attoclock spec.

- [Published-data tests for a finite release delay](published-data-tests-2026-11-30.md), [script](physics/published_data_tests.py) and vector-extracted data ([attoclock](physics/data/sainadh2019_fig3_vector.csv), [H₂ thesis](physics/data/grundmann2022_fig12_vector.csv)) — Hypothesis-neutral. **VECTOR/FITTED** H-atom attoclock (Sainadh 2019; exact Fig. 3 values from the NSF PAR manuscript; 10 % intensity systematic from the thesis): exp − Coulomb TDSE = −10.6 ± 6.3 as, the wrong sign for a delay. A universal τ_c ≳ 10.3 as is excluded in both conventions (E≈0 reading); the window is allowed and needs about 44× better precision. H₂ slope vs correlated TDSE (Grundmann thesis Fig. 12.4C): d = +106 ± 124 zs (0.9σ), so |d| < 350 zs (was 425). CO stereo is ~53× too coarse, the W(110) chain cancels, and the HHG lock/unlock test is not testable. Open-data search: no Source Data for the attoclock; Grundmann Zenodo 3899920 was already used. No anomaly attributable to a release delay.

- [Experimental proposal: universal photoemission release time τ_c](release-delay-experiment-proposal.md), [prediction script](physics/make_release_delay_prediction.py) and [figure](figures/release_delay_prediction.png) — **ASSUMED** hypothesis (universal exponential release, τ_c window 425 zs–0.9 as from H₂ ceilings; the H₂ angle effect is 1.3σ, not significant). **DERIVED** In the same pulse and atom, a fast photoelectron emerges *earlier* than a 10 eV one by S = 87–206 zs (τ_c=425 zs) to 410–727 zs (0.9 as) at 1.5 keV (phase/group), growing ∝E² and saturating at τ_c above E_1/2=ħ/τ_c (0.73–1.55 keV, group). Detection needs 1σ ≈ 0.03–0.3 as. **CITED** The best keV method (LCLS angular streaking, Driver 2024 Nature) is at ≲10 as systematic and <5 as reference theory, and HHG streaking (Ossiander 2017) at about 1 as for ≤113 eV photons, so it is **not feasible today** (gap about 30–350×). A null at 0.1 as would exclude the whole window. No gravitational claim.

- [Chronon τ_c = do-si-do release time?](chronon-release-time-link.md) and [check script](physics/check_chronon_release_link.py) — **DERIVED** The H₂ data give only ceilings (fork A τ₀ ≲ 0.76–0.90 as; |d₁| < 425/489 zs; d=0 allowed), so they do not fix τ_c. These readings give f_c ≈ 1.8–3.7e17 Hz, mc² ≈ 0.73–1.55 keV and a 1.3–2.7 Å range: not radiable as GWs, graviton-mass reading excluded by 3e25, and gravitational-strength Yukawa, stellar-cooling and atomic bounds trivially safe. The energy-dependent τ=ħ/E is excluded by Ossiander 2017 He direct/shake-up delays (χ² 96–568 vs 1.34) and is circular (F=1/2 ≡ V=0.50). A universal τ_c is excluded only above about 6–9 as (ASSUMED kernel transfer); H₂-scale τ_c gives ≤9 zs in He, so it is allowed but untested. Prediction: 0.03–0.7 as extra delay between 10 eV and keV photoelectrons. The gravitational link is relabeling. No spin-2 or quantum-gravity result.

- [Chronon–graviton pairing: polarization content and detector geometry](chronon-graviton-polarization-proposal.md) and [rank/conditioning check](physics/check_gw_polarization_rank.py) — **ASSUMED** proposal readings (pairing, massless/massive clock scalar, æther-like time vector, pure time-step discreteness). **DERIVED** A scalar⊗graviton pair adds no polarization (0⊗2=2). Every differential interferometer has F_b=−F_l (traceless D), so no interferometer network separates breathing from longitudinal (max rank 5). Coplanar arms span ≤3 (single-arm) or 2 (differential) however many there are. HLVK has rank 4 (H1–L1 overlap −0.891). Nine 3D "tic-tac-toe" single-arm (clock-referenced) readouts reach rank 6, all-six-mode median condition number 2.8. A Planck-time or Caldirola chronon scalar is too heavy to radiate in any GW band, and Planck-scale dispersion sits 20–60 orders below GWTC-3 bounds. **CITED** GW170814 tensor over scalar >1000; GWTC-3 log10 B_S/T=−4.24±0.30 but mixed tensor–scalar not excluded; O3 Ω_S≤2.1e-8; GW170817 |Δv/v|≲1e-15; m_g≤2.42e-23 eV. **UNVERIFIED** chronon coupling Lagrangian, transient h_b/h_+ ratio bound, single-arm noise. No spin-2 or quantum-gravity result.

- [Correlated amplitudes and connectivity terms for the cycle backbone](correlated-and-connectivity-backbone-2026-11-30.md) — **DERIVED** Non-product flip matrix elements are derived. Strict degree constraints kill the flip term. Degree-weighted Gibbs amplitudes, reduced exactly to a single-mode problem at large N, lower B to 1.089834 and F′ to 1.089029, both below the old product benchmark 1.094304, but B still loses to F′ by 8.05e-4, with gap ≥ 25/790272 for every degree weighting. Triangle avoidance widens the gap at finite N, and stiffness weighting gains below 1e-7. The KMS closed-path term favours the fragments for every g_B>0. An ASSUMED component-count penalty flips the sign at g_c≈0.039, which is tuning-by-construction. A Fiedler reward is non-extensive. **UNVERIFIED** Other correlated families, other parameters and the unrestricted ground state remain open. This is not a full-model no-go.

- [Entangled (graph-dependent) scalar on the connected cycle backbone](entangled-scalar-cycle-backbone-2026-11-30.md) — **DERIVED** (exact sampling, F=2,4,8) Conditional Gaussian scalars χ_G, including the exact flip-overlap penalty det(Ω_AΩ_B)^{1/4}/det((Ω_A+Ω_B)/2)^{1/2}, lower every trial by about 5e-4 per site. The fragments gain slightly more, so the backbone gap widens: B−F′ is 8.38e-4 ± 8e-6 at F=8, against 8.28e-4 for the common scalar. Even the penalty-free lower bound over ALL graph-dependent scalars with these product amplitudes leaves B 5.4e-4 above F′. The overlap penalty eats about 60% of the λ=1 Jensen gain. **UNVERIFIED** The large-F limit (leading-order estimate about 8.3e-4), correlated or nonproduct amplitudes and the unrestricted ground state remain open. This is not a full-model no-go.

- [Adaptive common scalar for the connected cycle backbone](adaptive-scalar-cycle-backbone-2026-11-30.md) — **DERIVED** Optimizing the graph-independent scalar for the mean stiffness S̄=I+(1-p)L_B+p(NI-J) does not close the gap. In the large-F limit at unit parameters, the backbone reaches 1.094980733 (alpha*≈0.133344). The equally optimized fragment trial reaches 1.094165883 (alpha*≈0.133238), and the original benchmark is 1.094303781. The backbone loses by 8.15e-4 to the relaxed fragment trial and by 6.77e-4 to the original benchmark. An exact Hermite/fourth-moment bound shows the backbone is higher at every alpha and every N against a same-D fragment control, with optimized gap ≥ 25/790272. **UNVERIFIED** Graph-dependent scalars on connected backbones, correlated additions and the unrestricted ground state remain open. This is not a full-model no-go.

- [Grok handoff: adaptive scalar calculation](GROK_HANDOFF_2026-11-30.md) — **ASSUMED** Next-task specification: optimize the common scalar state for the dressed mean stiffness, compare both the original and equally relaxed fragment benchmarks, and retain actual component observables. No new analytic result is claimed by this handoff.

- [Daily status 2026-11-30](daily-status-2026-11-30.md) — **UNVERIFIED** No new analytic insight or numerical result. Isolation-suppression / correlated-trial problem remains open; independent-product trial remains the strongest explicit upper bound among examined constructions. Open: small-$F$ DMRG / exact inter-edge diagonalisation, local-doubles variational CC, shallow algebraic quantum-expander circuit trial on $F=4$–$6$.

## Latest checkpoint — November 29, 2026

- [Connected backbones: coherent dressing energy obstruction](connected-backbone-energy-obstruction-2026-11-29.md) — **DERIVED** Actual connectivity is one for a degree-preserving cycle backbone with coherent nonedge additions. More generally, every connected triangle-free six-regular backbone in this specified frozen-Gaussian, independent uniform-dressing family has asymptotic excess at least 25/8998912 above the product benchmark. **UNVERIFIED** Adaptive scalar states and correlated dressing remain open.

- [Cyclic regrouping: reference-isolation loophole](cyclic-regrouping-isolation-loophole-2026-11-29.md) — **DERIVED** An explicit permutation of the product trial has exactly zero OLD-reference isolation, bounded mean degree, and excess energy O(1/F), while its actual twelve-site component fraction tends to exp(-12 alpha)>0 and its connectivity probability tends to zero. The literal unrestricted reference-block version of (A) is satisfied; it is not connected-space emergence. **UNVERIFIED** Competitive partition-independent suppression of small components remains open.

- [Interior relaxation: missing-bond density bound](interior-defect-density-bound-2026-11-29.md) — **DERIVED** At unit parameters, arbitrary scalar states, internal additions and internal coherences cannot evade the isolation gap if expected reference-bond removal is subextensive. A full-state conditional bound gives necessary positive damaged-block and missing-bond densities for any potential escape. **UNVERIFIED** Competitive finite-density rearrangements remain open.

- [Isolation no-go with arbitrary scalars and fixed interiors](scalar-relaxed-isolation-nogo-2026-11-29.md) — **DERIVED** At unit parameters and W>=0, arbitrary graph-dependent scalar states and graph–scalar entanglement obey a positive isolation-energy gap with fixed interiors: p_isol tending to zero implies liminf(e-e_product)>=2/14175. One 454-by-454 algebraic matrix and 454 exact rational row inequalities certify the star bound. **UNVERIFIED** Interior relaxation and other parameters remain open.

- [Isolation no-go in the fixed-interior, fixed-scalar sector](isolation-nogo-fixed-sector-2026-11-29.md) — **DERIVED** At unit parameters, every state with fixed $K_{6,6}$ interiors and fixed fragment scalar vacuum satisfies $e-e_{\rm product}\ge271/45360+(23/120)p_{\rm isol}-\sqrt{p_{\rm isol}(1-p_{\rm isol})}/\sqrt{12}$. Hence $p_{\rm isol}\to0$ implies $\liminf(e-e_{\rm product})\ge0.005974\ldots$. Construction (A) is ruled out inside this sector. The new checkpoint above removes the fixed-scalar restriction; interior relaxation remains open.
- [Large-F isolation scaling and the variational decision point](large-F-isolation-scaling-2026-11-29.md) — **DERIVED** Logarithmic barrier for product and mean-field soft penalty; soft-correction series through $O(\varepsilon^8)$; F=4 exact trade-off. Binary decision point formulated.
- [Correlated and entangled trial states for normalized flips](correlated-entangled-trial-exploration-2026-11-29.md) — Independent product strongest explicit upper bound among simple entangled constructions; expander and stabilizer routes examined.
- [Normalized flips: first verdict](normalized-flips-first-verdict-2026-11-28.md) — Bounded mean degree, extensive lowering, vanishing bare-fragment weight; residual isolation under independent links.

**Next calculation:** Optimize the scalar state for the dressed mean stiffness and compare actual component observables and energy. **DERIVED** A truly connected six-regular backbone with its own frozen Gaussian and independent uniform nonedge dressing cannot match the product benchmark; this is a restricted variational obstruction, not a full-model no-go. **UNVERIFIED** Adaptive Gaussian/scalar states, correlated additions and unrestricted connected ground states remain open.

### Added checkpoint archive

- [Cross-track synthesis (PHY-56)](cross-track-synthesis-2026-12-01.md) · [Roadmap](../ROADMAP.md)
- [Hopfion knot locking tests](hopfion-knot-locking-tests.md)
- [Superfluid + superconducting spacetime](superfluid-superconducting-spacetime.md)
- [Audit of repo assumptions against 2026 settled mathematics](solved-math-2026-audit.md)

- [Daily status 2026-12-01](daily-status-2026-12-01.md)

- [Precision requirements for the τ_c window](precision-requirements-2026-11-30.md)

- [Published-data tests for a finite release delay](published-data-tests-2026-11-30.md)

- [Experimental proposal: universal photoemission release time τ_c](release-delay-experiment-proposal.md)

- [Chronon τ_c = do-si-do release time?](chronon-release-time-link.md)

- [Chronon–graviton pairing: polarization content and detector geometry](chronon-graviton-polarization-proposal.md)

- [Correlated amplitudes and connectivity terms for the cycle backbone](correlated-and-connectivity-backbone-2026-11-30.md)

- [Entangled (graph-dependent) scalar on the connected cycle backbone](entangled-scalar-cycle-backbone-2026-11-30.md)

- [Adaptive common scalar for the connected cycle backbone](adaptive-scalar-cycle-backbone-2026-11-30.md)

- [Daily status 2026-11-30](daily-status-2026-11-30.md)

- [Connected backbones: coherent dressing energy obstruction](connected-backbone-energy-obstruction-2026-11-29.md)

- [Cyclic regrouping: reference-isolation loophole](cyclic-regrouping-isolation-loophole-2026-11-29.md)

- [Interior relaxation: missing-bond density bound](interior-defect-density-bound-2026-11-29.md)

- [Isolation no-go with arbitrary scalars and fixed interiors](scalar-relaxed-isolation-nogo-2026-11-29.md)

- [Isolation no-go in the fixed-interior, fixed-scalar sector](isolation-nogo-fixed-sector-2026-11-29.md)
- [Large-F isolation scaling and the variational decision point](large-F-isolation-scaling-2026-11-29.md)
- [Correlated and entangled trial states for normalized flips](correlated-entangled-trial-exploration-2026-11-29.md)
- [Normalized flips: first verdict](normalized-flips-first-verdict-2026-11-28.md)
- [Fixed-flip thermodynamic obstruction](fixed-flip-thermodynamic-obstruction-2026-11-28.md)
- [Global degree-sensitive bound](global-degree-bound-2026-11-28.md)

(Full archive list retained in repository history.)

### Reproducible checks

- [Rogue-wave release test](physics/rogue_wave_release_test.py) — **DERIVED** split-step NLS MI stability/instability, Peregrine and Akhmediev checks, 2D collapse, Hasimoto time scale, knob map (numpy, fixed seed).

- [Hopfion knot-locking tests](physics/hopfion_knot_tests.py) — **DERIVED** Faddeev–Skyrme ratio, glueball χ²/look-elsewhere, Buniy–Kephart look-elsewhere, binding fractions, lepton Q, GP unknotting-time checks (stdlib, fixed seed).

- [Correlated-amplitude and connectivity-term checks](physics/check_correlated_and_connectivity.py) — **DERIVED** Non-product flip formula (exact enumeration), single-mode degree-weighted optimum with MCMC verification, stiffness and triangle weightings, KMS cycle counts, Erdős–Rényi component formula and g_c passed.

- [Entangled-scalar cycle-backbone sampling checks](physics/check_entangled_scalar_backbone.py) — **DERIVED** Gaussian overlap formula (grid integral), λ² overlap expansion, exact-sampled energies with control variates, actual connectivity/C_12, and lower-bound positivity passed.

- [Adaptive-scalar cycle-backbone checks](physics/check_adaptive_scalar_backbone.py) — **DERIVED** Mean-stiffness identity, full versus closed-form spectra, scalar optimality, exact degree/triangle sums, finite-N energies, converged large-F limits and rigorous gap inequalities passed.

- [Connected-backbone spectra and exact energy checks](physics/check_connected_backbone.py) — **DERIVED** Actual connectivity, degree/triangle identities, full versus Bloch spectra, Gaussian spring traces and rational triangle/gap constants passed.

- [Exact cyclic regrouping and occupation checks](physics/check_partition_shift.py) — **DERIVED** Edge permutation, reference boundaries, actual component counts, rational triangle expectations, and external-degree formulas passed; thermodynamic claims follow from the analytic derivation.

- [Interior-defect constants and independent Python star verification](physics/check_interior_defects.py) — **DERIVED** All 454 inherited rows and exact defect coefficients passed with the Python standard library.

- [Exact scalar-relaxed star verifier](physics/verify_scalar_relaxed.mjs) and [integer witness](physics/scalar-relaxed-isolation-witness.json) — **DERIVED** 454 BigInt integer rows and 454 reduced-rational rows passed; Node CLI execution and a separate Python Fraction row implementation also passed. Independent second-CAS proof auditing remains **UNVERIFIED**.

- [Global graph bound](physics/check_global_bound.py)
- [Fixed-flip scaling](physics/check_flip_scaling.py)
- [Normalized sparse links](physics/check_normalized_links.py)

## Claim labels

- **DERIVED** — calculations conditional on stated inputs, including the present no-go.
- **ASSUMED** — model premises (unit parameters, fixed interiors, fixed scalar vacuum).
- **UNVERIFIED** — extension beyond the fixed sector; gravitational emergence claims.
