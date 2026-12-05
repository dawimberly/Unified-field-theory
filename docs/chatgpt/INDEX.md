# ChatGPT Physics research index

**Conversation date range** 2025-03-30 to 2026-12-01 (recovered records)

**UNVERIFIED** This index catalogs the recovered Hopfion capture rule, field-stability and induced-gravity research. **ASSUMED** The original hypotheses remain working premises where the archive treated them as such. **UNVERIFIED** Missing conversation dates, provisional claims and incomplete citation locations remain open.

## Latest checkpoint — December 1, 2026

- [Compact U(1), rank-2 energy sourcing and equivalence-principle test (2026-12-04)](stringnet-rank2-ep-test-2026-12-04.md); scripts: [audit reruns](physics/stringnet_rank2_audit_checks.py), [lattice test](physics/stringnet_rank2_ep_test.py)
  - **DERIVED:** the local scalar-charge constraint fails for ordinary Maxwell energy. The neutralized reduced model has independent speeds, extra helicities and coupling-dependent probe response.
  - **Status (after 5eaa969):** the two compact-U(1) bugs this audit flagged were already fixed in that erratum, with no change to reported conclusions.
  - **DERIVED verification:** the lattice-test headline numbers reproduce on this box, including $N=64$ shared $\eta=+2.3319\%$ and mismatched $\eta=-48.8340\%$. Those percentages come from a reduced model that already failed its local consistency checks.

- [DAN'S HYPOTHESIS: collapse of the wave function may cause gravity (2026-12-04)](collapse-sources-gravity-2026-12-04.md); script: [estimates](physics/collapse_gravity_estimates.py), [output](physics/collapse_gravity_results.txt)
  - **CITED prior art:** Tilloy–Diósi 1509.08705 (collapse signal sources Newtonian gravity; no self-interaction) and 1706.01856 (least decoherence reproduces the Diósi–Penrose model, so the "gravity → collapse" and "collapse → gravity" arrows give the same master equation); Kafri–Taylor–Milburn 1401.0946; Oppenheim 1811.03116 / 2203.01982.
  - **CITED limits:** Gran Sasso R0 ≥ 0.54×10⁻¹⁰ m (2111.13490) and λ < 5.2×10⁻¹³ s⁻¹ at r_C = 10⁻⁷ m (2107.11237); LISA Pathfinder 3.8×10⁻⁹, Neptune 6.6×10⁻¹¹, cantilever 2.0×10⁻¹⁰ (2203.04231).
  - **DERIVED:** minimal-decoherence λ ≈ 10⁻²³ s⁻¹ (unconstrained); steady-gravity window ~7.9 decades below the X-ray bound; Bose-scale masses decohere in ~13 ms under a DP/PLD-type kernel.
  - **BMV:** a collapse-only (classical-field) source predicts no gravity-mediated entanglement; a null cannot discriminate it from other classical-gravity models, and entanglement would falsify it.
  - **Distinctive vs Tilloy–Diósi:** only the lock/release mechanism and the strong event-only ontology (not yet formalized). Open: relativistic extension, heating, what sets the collapse rate, τ_c link (UNVERIFIED).

- [Stage 4: keep the fluid vs drop the fluid — head-to-head (PHY-71, 2026-12-04)](fluid-vs-stringnet-test-2026-12-04.md); scripts: [route A](physics/fluid_vortex_photon_test.py), [route B](physics/stringnet_gravity_test.py), [report](physics/fluid_vs_stringnet_report.py), [tables](physics/fluid_vs_stringnet_results.txt)
  - **CITED:** Weinberg–Witten (PLB 96, 59; via Wikipedia and Loebbert 2008); Gu–Wen 0907.1203 (helicity ±2, ω ∝ k³); Xu cond-mat/0602443 (ω ∼ k²); Pretko 1606.08857 (rank-2 table) and 1702.07613 (fracton gravity, WW evasion); Rasmussen–You–Xu 1601.08235; Franz cond-mat/0607310; Baym cond-mat/0305294 (Tkachenko/inertial).
  - **DERIVED, A1 (exact dual spectra, N = 16/24):** condensing the superfluid's own vortex strings gives 3 massive modes. The photon gap is √α·M = c_s·M/√β, so the photon is gapless only when the superfluid is gone (α = 0). Speeds √(UM²) vs √(αβ) are free.
  - **FITTED, A2 (2D GP vortex lattice, 2 sizes):** sound is gapped at 0.0498 vs 2Ω = 0.0503/0.0505. The only soft mode is Tkachenko (0.96–1.02 of Baym at the lowest k, sub-linear). There is no photon.
  - **DERIVED, B1:** rank-2 U(1) spectra reproduce Pretko's 5/4/3/2 modes (linear, linear, k², k³). Exactly helicity ±2 only with ω ∝ k³; linear options bring ±1 modes at 0.71 or 0.5 of the speed.
  - **DERIVED, B2–B4:**
    - B-field energy slows one polarization (0.940 vs pred 0.939/0.942); E-field energy of equal density does nothing (1.0000).
    - Charges feel only ε, monopoles only 1/κ (shifts −0.22 vs −0.28 for a 30 % profile); universality only if ε = 1/κ by hand.
    - Monopole self-lensing ∝ r^−4.3, not 1/r.
  - **Verdict:** dropping the fluid gets closer (it keeps a 2-polarization photon and Coulomb's law; spin-2 is possible only as an added rank-2 field). Keeping the fluid kills the photon (Higgs). Neither gives universal gravity.
  - **Next:** a rank-1 + rank-2 lattice model whose rank-2 Gauss charge is the EM energy density; test speed ratio and equivalence.

- [Stage 3: one combined medium — condensate + compact U(1) flux strings (PHY-70, 2026-12-04)](combined-medium-test-2026-12-04.md) and [script](physics/combined_medium_test.py) / [report](physics/combined_medium_report.py) / [tables](physics/combined_medium_results.txt)
  - **Model (ASSUMED):** a GP condensate ψ coupled locally to a compact U(1) Coulomb-phase gauge sector. Stiffness κ0 n^p; q = 0 neutral, q ≠ 0 the charged Higgs control. Real time at N = 32/48 and quasi-1D Nx = 256–768; statics at N = 16/24.
  - **CITED:** GW170817 1710.05834 (−3×10⁻¹⁵ ≤ Δv/v ≤ 7×10⁻¹⁶); Visser gr-qc/9712010 and Living Rev. (the acoustic metric includes the flow v); Liberati–Visser–Weinfurtner gr-qc/0510125 and gr-qc/0605121 (mono-metricity needs tuning).
  - **DERIVED, Q1:** both cones match theory to ≤ 0.31 %, but c_γ/c_s = √(κ0/(ε0 g)) is free (measured 0.996, 0.706, 1.41). GW170817 needs κ0/(ε0 g) = 1 within ~10⁻¹⁵: tuning. Hand-matched cones still split by 6.9 % at k = 0.785.
  - **DERIVED, Q2:** flow Doppler-splits sound by 0.760/k (pred 0.7605) and the photon by 0.0000, so light is not dragged. With p = 1 the photon's delay through a density dip equals WKB to 0.1–2 %, and is 0 with p = 0. The photon sees density only: bi-metric, not one metric.
  - **DERIVED/FITTED, Q3:**
    - Compact monopoles are finite-energy (≈ 4.5 κ0 each) and Coulombic: κ_eff = 1.019 / 1.014 at N = 16 / 24, rms 0.0024.
    - They pin to vortex cores (binding 3.9 / 4.3) as beads, not endpoints (vortices can't end).
    - Electric (ice-rule) charges are static.
    - The charged condensate gaps the photon (0.6143 vs pred 0.6141) and the phonon, and confines monopoles (σ = 0.85, 2.46, 5.02 at q = 0.3, 0.6, 1.0, size-independent). Compact pairs annihilate.
    - The hedgehog energy is ∝ R (slope 12.38 vs 4π). Hopfions are neutral.
  - **Verdict:** photon and phonon coexist and light refracts on density, but the cones coincide only by tuning and light ignores flow. The only finite-energy charges are monopoles; dynamical electric charge needs added matter, and its condensation Higgses everything.
  - **Next:** build the photon from the condensate's own vortex-string network so a single stiffness fixes both cones; test c_γ/c_s and flow drag.

- [Stage 2: compact U(1) "condensed strings" — photon, Coulomb, coupling, monopoles (PHY-69, 2026-12-04)](string-net-photon-test-2026-12-04.md) and [script](physics/string_net_photon_test.py) / [report](physics/string_net_photon_report.py)
  - **Model:** 4D Wilson-action Monte Carlo at L = 8 and 12, plus a real-time classical lattice simulation at N = 16 and 24.
  - **CITED:** Levin–Wen cond-mat/0407140; Hermele–Fisher–Balents cond-mat/0305401; Arnold et al. hep-lat/0210010 (β_T = 1.0111331(21), α_T = 0.19(1)); Crean et al. 2403.07739; Jersák et al. hep-lat/9903034; Franz cond-mat/0607310.
  - **DERIVED, photon:** exactly 2 degenerate transverse modes with ω² = Σ 4 sin²(k/2) (53/53 k, error 3×10⁻¹⁵), confirmed in real time within resolution on both sizes. The Gauss law holds to 10⁻¹⁵. A hot monopole plasma (0.11 per cube) kills the photon.
  - **DERIVED, force:** in the Coulomb phase, lattice-Coulomb fits give α_R = 0.114, 0.082, 0.067 and 0.046 at β = 1.1, 1.3, 1.5 and 2.0; linear fits fail by χ² ~ 10⁴. The confined control is linear, with σ = 0.87, 0.67 and 0.53 at β = 0.8, 0.9 and 0.95. L = 8 and 12 agree to 1–2.5 %.
  - **DERIVED, coupling and monopoles:** α_R is a free, smooth function of β (bounded by α_T ≈ 0.19), and 1/137 is a choice. Monopoles are emergent: 0.16–0.24 per cube when confined, dropping ×12 at the transition to ≤ 0.013.
  - **Verdict:** a string-net / compact U(1) vacuum gives real Maxwell EM with 2 polarizations and Coulomb charges, but no fixed α. Plain superfluid vortex condensation would instead Higgs (Franz). Hopfions are neutral, since charges are string ends.
  - **Next:** a combined condensate + ice-rule flux model (photon cone vs sound cone; flux-terminating defects).

- [Emergent EM from the superfluid's own motion? (PHY-68, 2026-12-04)](emergent-em-test-2026-12-04.md) and [script](physics/emergent_em_test.py) / [report](physics/emergent_em_report.py)
  - **Model:** defocusing GP, no field added by hand.
  - **CITED:** Senthil–Son–Wang–Xu 1810.05174 (e² = 4π²K); Beekman et al. 1603.04254; Franz cond-mat/0607310 (Kalb–Ramond strings); Levin–Wen cond-mat/0407140 (string-net photons); Baym cond-mat/0305294 (Tkachenko); Roberts–Grant / Zuccher–Caliari (U = κ/4πR [ln 8R/ξ − 0.615]); NIST α⁻¹ (reference only). All fetched 2026-12-04.
  - **DERIVED, 2D:**
    - The pair energy is log (2D Coulomb). Local slopes reach ±2π s₁s₂ to 2–6 % at d = 16–24, giving e² = 38.5 vs 39.48. The charge ∝ circulation ratio is 2.014.
    - The E×B drift is exact: Δv/v_b = 1.0000.
    - The dynamics are first-order (Magnus, massless lowest-Landau-level charges): there is no Coulomb acceleration.
    - Close pairs annihilate, with 89–95 % of the vortex energy going into sound.
  - **DERIVED, 3D:**
    - Rings follow Roberts–Grant to 0.95–0.995 (grids within 0.6 %).
    - The on-axis field is Biot–Savart to about 10 %.
    - Leapfrog agrees early but diverges once a ring shrinks to a few ξ.
    - There are no point charges and no 1/r².
  - **DERIVED, photon test:** Bogoliubov is matched to below resolution, with 1 longitudinal polarization. The transverse current scales ε² (×99.6), so there is no transverse mode and no photon.
  - **DERIVED, coupling:** charge quantization is exact, but the coupling is a free dial: α_v = 2π/g̃ (2D) or 0.0997 (n₀a³)^−½ (3D). It is strongly coupled in the GP regime; 1/137 would need g̃ ≈ 861.
  - **Verdict: partly.** 2D electrostatics-like vortex physics and 3D magnetostatics-like loop kinematics, but no Maxwell EM. That needs transverse rigidity or a string-net condensate.
  - **Next:** a Levin–Wen-type compact U(1) Coulomb-phase model (count transverse modes, string-end potential, coupling).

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

- [Hopfion nucleation in 3D (2026-12-02)](hopfion-nucleation-3d-2026-12-02.md) and [script](physics/hopfion_nucleation_3d.py) — Faddeev–Skyrme O(3) with a Skyrme term: can vacuum noise lock into a Q_H ≠ 0 hopfion, and does the angle-cone gate change the rate? **CITED** Sutcliffe 0705.1468 E(Q=1)=1.204; Whitehead/Battye–Sutcliffe Hopf invariant; Aminneborg astro-ph/9208003 (texture rates). **DERIVED** Validation holds: relaxed A_{1,1} has Q=+1.000 and E=1.211–1.228 (0.6–2.0% above 1.204, consistent with Sutcliffe's ~1% underestimate) on 48³–96³. Nucleation: 0/96 survivors with |Q|>0.5 from Gaussian/shell noise (σ=0.5–4, 8 seeds). Injection control: a planted Q=1 hopfion plus the same noise also unwinds (12/12), so the nucleation null is not a demonstration that a nucleated knot would have been kept. Cone gate (64 runs): 0/64 survivors; a narrow cone suppresses initial ⟨b²⟩ and |Q₀| when it also cuts power (same direction as exp(−A²/2fσ²), not a rate test because the isotropic rate is already zero). **Verdict:** validation passed; spontaneous knot-lock from vacuum fluctuations is not seen in this ensemble; the hopfion basin under this flow is small; the cone cuts initial twist only when it removes power.

- [Fluctuation pile-up + knot-lock capture (2026-12-02)](fluctuation-pileup-capture-2026-12-02.md) and [script](physics/fluctuation_pileup_capture.py) — fluid = separate 4th-dim layer (Dan, 2026-12-02). **CITED** Rayleigh/H>2Hs, Fedele space-time extremes, Rice, Adler/Worsley EC density, Laguna–Zurek kinks, Copeland–Gleiser–Müller and Amin et al. oscillons, Derrick/Hobart. **DERIVED** Linear pile-up counts match Rice/Adler in 1D/2D/3D (e.g. 2223 vs 2225 at 3σ) and fade within ~one correlation time. A φ⁴ lock gives identical captures: 609 kinks at E = 0.6663 (spread <1e-4) vs M = 2/3 across noise amplitudes, spectra and damping; only the count (0–248) depends on the noise. A linear freeze inherits the noise (CV 0.17). 2D scalar bubbles vanish (Derrick); vortex windings are exactly ±1. Angle-cone gate: rate ∝ exp(−A²/2fσ²), exponential in 1/(solid-angle fraction) — new, falsifiable fingerprint. **Verdict:** viable mechanism; the particle-like quantum comes from the lock, not the pile-up; scale still free.

- [Photon wake vs ripple (2026-12-02)](photon-wake-test-2026-12-02.md) and [script](physics/photon_wake_test.py) — **CITED** Kelvin 19.47°, Frank–Tamm, LHAASO 2106.12350 (Crab E_cut > 750 TeV, E_LIV1 > 1.42e33 eV), Fermi GRB 090510 / Vasileiou (E_QG,1 > 7.6 E_Pl), Klinkhamer–Schreck (−2e-16 < κ̃_tr < 6e-20), Crab 2.0 kpc. **DERIVED** (ASSUMED Frank–Tamm adaptation) α_g(1−c_s²/c²) < 8.5e-42 from Crab PeV photon survival; implied dispersion ~1e22 below GRB timing limits; a wake would need |n−1| ~ 1 to give τ_c (excluded by ~1e41). **Verdict:** observable wake excluded; invisible wake or c_s ≥ c ripple allowed but inert; no contribution to τ_c.

- [Rogue-wave release test (2026-12-02)](rogue-wave-release-test-2026-12-02.md) and [script](physics/rogue_wave_release_test.py) — **CITED** Peregrine 1983 (3× peak), Akhmediev breather and MI gain (Chin–Ashour–Belić 1510.08586, 1607.04504), Benjamin–Feir, Malomed 2D/3D collapse, Salman 2013 (Hasimoto: vortex filament → focusing NLS), Bludov–Konotop–Akhmediev matter rogue waves, Romero-Ros 2024 Peregrine in repulsive two-component BEC, Donley 2001 collapse, Chin et al. Feshbach review, Solli 2007. **DERIVED** Defocusing GP is MI-stable (×1.67) while focusing grows ×10⁴ with rates matching theory to 0.014; Peregrine reaches 3.00000 and is exactly time-symmetric (no hysteresis); onset ∝ ln(1/seed). A vacuum-wide attractive fluid is **excluded** (light unstable every 0.1–0.3 nm; 2D/3D collapse). **Verdict: viable with a new assumption** — rogue Kelvin-wave breathers on a knotted vortex (Hasimoto) with reconnection as the one-way step; angle has no counterpart; time scale **FITTED** (r₀ ≈ 5–8×10⁻²¹ m or U ≈ 0.7–1.9 keV), so τ_c is not predicted. Consistent with the 48–125 zs minimum-phase bounds (|H|=1 per event). Next: GP trefoil-knot breather + reconnection simulation.

- [Polar-jet / rotating-sink test (2026-12-04)](polar-jet-test-2026-12-04.md) and [script](physics/polar_jet_test.py) — Does a defocusing GP superfluid with a spinning sink launch a polar outflow, analogously to Blandford–Znajek jets? **CITED** Blandford & Znajek 1977 (magnetic field lines supported by disc currents; paraboloidal beaming); Visser gr-qc/9712010 (draining-bathtub horizon r=|A|/c, ergo √(A²+B²)/c; vortex filament + line sink); Schützhold–Unruh gr-qc/0205099; Torres et al. 1612.06180 (water-vortex superradiance, max 20% at 3.70 Hz; condition 2πf<mΩ). **DERIVED** No jet: every draining run has strictly inward current (max outward j_r and axial j_z ≤ 0). No-rotation inflow is isotropic (polar/eq = 1.000); a vortex *lowers* polar inflow (0.774 for ℓ=1, 0.510 for ℓ=2) because the core is under-dense. An ergo-region is present for any vortex, even with no sink, but it is polar-extended (vortex-line swirl, not Kerr). A horizon appears for G₀≥4, and already at the poles for ℓ=1, G₀=1. Phonons: one co-rotating weak-drain channel (ℓ=1, G₀=1, m=+1, k₀=0.3) has R=1.019 vs R=0.860 without rotation, but the same wave is absorbed on the stronger drain (G₀=4, R=0.857) and no G₀=4 channel has R>1. Not a detection. Flux ratios agree to ≲0.4% at h=0.125 (polar r_h not converged). **Verdict:** a pure superfluid does not replace the magnetic field BZ jets need.
- [Polar-jet stage 2: field + Kerr-like dragging (2026-12-04)](polar-jet-field-test-2026-12-04.md) and [script](physics/polar_jet_field_test.py) — Same GP rotating draining sink coupled to a frozen poloidal field (uniform or split monopole, charged-fluid minimal coupling, test-field limit) and to Lense–Thirring / Kerr-like dragging. **CITED** Tchekhovskoy–Narayan–McKinney 0911.2228 (BZ P=kΦ²a²/16M², BZ2 P=kΦ²Ω_H², k_mono=1/6π, k_para≈0.044; BZ 1977 via that paper); Lense–Thirring potential A∝S×r/r³ (Wikipedia; gives dragging ∝ sinθ/r², not sin²θ/r² — both run); London depth λ_L=√(m/μ0nq²). **DERIVED** No mass outflow in any of 27 runs (all j_r<0). A kinematic outward, polar-favoured (×1.75 per sr) rotational Poynting term exists for ℓ=1 in a uniform field, but scales ≈Ω_H^0.74 per inflow (absolute ℓ2/ℓ1 = 0.60 vs BZ2 ×4) and ≤linearly in Φ (not Φ²); net cap flux is outward only if B0<3q (free parameter). Monopole geometry is equator-favoured. LT dragging on ℓ=0 is exactly inert; on ℓ=1 it suppresses inflow (Q8 18.3→12.2). Kerr-like drag changes inflow ≤5% and slightly *toward* the poles. Fluxes converged ≲0.5% at h=0.125 (horizon radius/Ω_H shift 7–9%). **Verdict: honest negative** — frozen-field coupling cannot make BZ's B_φ∝ΩΦ. Next: self-consistent GP–Maxwell / force-free with field-line winding and Meissner screening.


- [Superfluid + superconducting spacetime as the 4th dimension](superfluid-superconducting-spacetime.md) and [script](physics/superfluid_spacetime_checks.py) — **CITED** Volovik, Barceló–Liberati–Visser, Zloshchastiev, Huang, Babaev–Sudbø–Ashcroft ("superconducting superfluid"), Weinberg–Witten, PDG 2024, LHAASO, Liberati–Maccione, Planck, Eöt-Wash, MICROSCOPE (all fetched 2026-12-01). **DERIVED** A GP superfluid (defocusing cubic NLS, globally well posed) with quantized vortices regulates blowup, but a photon-phonon needs a healing length ξ < 2.3×10⁻³² m (LHAASO E_LIV,2 > 10⁻³ M_Pl). A viscous/non-Newtonian (dissipative) vacuum is constrained to ℓ_ν ≤ 5×10⁻⁶⁵ m. The vacuum is a superconductor for W/Z (Meissner lengths 2.5/2.2×10⁻¹⁸ m) but not for light (EM penetration length > 2×10¹¹ m). Mass = reactive stiffness (inductance), not resistance; gravity is not drag (MICROSCOPE η ~ 10⁻¹⁵). "Fluid = 4th dimension" is coherent only as emergent time (a preferred frame, Planck-suppressed); the KK-phase reading contradicts a massless photon; a bulk extra dimension is < 30 μm. **Honest negative:** τ_c = 0.35–0.9 as cannot be a vacuum property (excluded ×10²² as healing time, ×10⁵⁴ as viscoelastic relaxation).

- [Audit of repo assumptions against 2026 settled mathematics](solved-math-2026-audit.md) — **CITED** (sources re-fetched this session). Alpöge's Lean proof of the Riemann hypothesis, including GRH for Dirichlet L-functions, was certified by the Lean FRO and Mathlib on 21 November 2026; Clay still lists it Active, with no prize. OpenAI's 8 September forced Navier–Stokes blowup addresses Clay C and D; Clay called it "apparently been settled" on 11 September, still lists it Active, and has awarded no prize. The 20 November unforced (A/B) claim is **UNVERIFIED** (numerical certificate unreleased). A 2026 Yang–Mills existence construction does not prove the mass gap. **DERIVED** from a full-tree search: no repo calculation assumes RH or NS regularity, so nothing is confirmed or contradicted. ζ(2), ζ(3), ζ(9) and "Riemann" as tensor or quadrature are not RH. "Mass gap" hits are laboratory mass ratios, not Jaffe–Witten. The hypersphere multi-fluid churn is an **ASSUMED** mapping, not Navier–Stokes; if it were a literal smooth continuum fluid, a regulator would be needed, and the repo already has candidate cutoffs (Planck, compactification, chronon, lattices) that are not derived as NS regulators.

- [Daily status 2026-12-01](daily-status-2026-12-01.md) — **UNVERIFIED** No new analytic insight or numerical result on the isolation-suppression / correlated-trial problem. Independent-product trial remains the strongest explicit upper bound. Open next: small-$F$ DMRG / exact inter-edge diagonalisation, local-doubles variational CC, or shallow algebraic quantum-expander circuit trial on $F=4$–$6$.

- [Daily status 2026-12-02](daily-status-2026-12-02.md) — **UNVERIFIED** No new analytic insight or numerical result on the isolation-suppression / correlated-trial problem. Independent-product trial remains the strongest explicit upper bound. Open next: small-$F$ DMRG / exact inter-edge diagonalisation, local-doubles variational CC, or shallow algebraic quantum-expander circuit trial on $F=4$–$6$.

- [Daily status 2026-12-03](daily-status-2026-12-03.md) — **UNVERIFIED** No new analytic insight or numerical result on the isolation-suppression / correlated-trial problem. Independent-product trial remains the strongest explicit upper bound. Open next: small-$F$ DMRG / exact inter-edge diagonalisation, local-doubles variational CC, or shallow algebraic quantum-expander circuit trial on $F=4$–$6$.
- [Daily status 2026-12-04](daily-status-2026-12-04.md) — **UNVERIFIED** No new analytic insight or numerical result on the isolation-suppression / correlated-trial problem. Independent-product trial remains the strongest explicit upper bound. Open next: small-$F$ DMRG / exact inter-edge diagonalisation, local-doubles variational CC, or shallow algebraic quantum-expander circuit trial on $F=4$–$6$.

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

- [Hopfion nucleation 3D](physics/hopfion_nucleation_3d.py) — **DERIVED** Skyrme–Faddeev energy (corner-averaged E4) and spectral Hopf charge, arrested-Newton relaxation of A_{1,1}, random-noise nucleation, injection control, angle-cone gate (numpy, fixed seeds).

- [Fluctuation pile-up capture](physics/fluctuation_pileup_capture.py) — **DERIVED** Gaussian-field peak counts vs Rice/Adler, pile-up lifetimes, angle-cone gate, φ⁴ kink capture energies, 2D bubbles and vortex windings (numpy, fixed seed).

- [Photon wake test](physics/photon_wake_test.py) — **DERIVED** Mach/Cherenkov geometry, adapted Frank–Tamm loss bound, KK dispersion estimate, τ_c link (stdlib).

- [Rogue-wave release test](physics/rogue_wave_release_test.py) — **DERIVED** split-step NLS MI stability/instability, Peregrine and Akhmediev checks, 2D collapse, Hasimoto time scale, knob map (numpy, fixed seed).

- [Polar-jet / rotating-sink test](physics/polar_jet_test.py) — **DERIVED** axisymmetric defocusing GP with an absorbing spherical sink and a quantized vortex; mass/energy flux vs angle, acoustic horizon and ergo map, Bogoliubov phonon scattering, closed-system conservation and linear-vs-nonlinear checks (numpy).
- [Polar-jet stage 2 field/dragging test](physics/polar_jet_field_test.py) — **DERIVED** axisymmetric GP sink with minimal-coupling azimuthal vector potential (uniform/monopole), Lense–Thirring and Kerr-like dragging, steady-Ampère B_φ, ideal-closure Poynting split (rotational vs advective), field-off/spin-off controls (numpy).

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

