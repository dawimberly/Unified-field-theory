# Roadmap: one core claim, five optional side tracks

**Date** 2026-12-01 (America/Chicago). **Purpose** This page is the map of the repository. One claim is the **core**. Everything else is a **side track**: separate, optional, and independent of the core. A failure in one track says nothing about the others, and no track borrows support from another unless the [cross-track synthesis](chatgpt/cross-track-synthesis-2026-12-01.md) shows a real shared equation, scale, or observable.

Labels used throughout the repo: **DERIVED** (computed from stated inputs by a committed script), **ASSUMED** (a modelling choice or hypothesis), **CITED** (quoted from a source fetched in the session named), **FITTED** (a parameter fit to data), **UNVERIFIED** (not established). No file was deleted or moved in this reorganization. Every path below is unchanged; this page only links them.

---

## Core claim: a finite particle-to-wave release time τ_c

**Statement (ASSUMED hypothesis).** A bound electron is a locked configuration. When a probe opens the lock, the electron is not released instantly. It is released over a finite, **universal** time τ_c (the same for every atom, shell, and energy), and the gate shows lock/unlock hysteresis. This grew out of Dan's original angle-of-incidence idea.

**Where it stands (2026-12-01).**
- **Motivating range:** τ_c ≈ **0.35–0.9 as** is a range of H₂ ceilings, not a window and not a lower bound on an isotropic τ_c (the 0.35 as edge is |d| < 350 zs on an angle-dependent term; REPO, commits 0b41390 and ee733ec). The only real ceiling on a universal τ_c is the attoclock, 10.3 as at 95 %.
- **No anomaly** attributable to a release delay appears in any open data.
- **New, 2026-12-01: causality splits the claim into branches** (revised the same day for a single sign convention: e^{−iEt/ħ}, UHP analyticity, τ_g = +ħ ∂φ/∂E). See the [cross-track synthesis, Sec. 3](chatgpt/cross-track-synthesis-2026-12-01.md#3-ranked-combination-1-causality-hilbert-dichotomy--absolute-x-ray-attenuation) and the [working paper](paper/release_time_bounds.pdf).
  - **Excluded:** a *coherent* minimum-phase exponential release kernel acting on the electron amplitude, for *any* τ_c above ~21–113 zs, independently of the motivating range. This is the reading that produced the proposal's keV signature. It would suppress keV photoabsorption by 74–99 % in that range, but measured attenuation agrees with theory to about 5 %, which gives τ_c < 48–69 zs; ionization tests give <113 zs (gas) and <21 zs (Si photodiode).
  - **Alive:** a *pure time translation* (a global clock offset, H = exp(i E τ_c/ħ)), visible only to an absolute clock referenced to the field, and allowed anywhere under the attoclock ceiling.
  - **Alive:** a unit-modulus ("all-pass") coherent reading, whose causal form is an energy-dependent *delay* (not an advance). The two-line keV scan is the only discriminant versus the clock offset.
  - **Alive but contrived:** a two-population kernel (p is an amplitude weight; at p ≈ 0.016 the delayed flux is only p² ≈ 0.03%).

**Status: alive, constrained.**

### Reading order for the core

1. **Origin and model**
   - [angle-of-incidence.md](chatgpt/angle-of-incidence.md): the original minimum-energy coupling angle idea (**DERIVED**: the angle does not fix α).
   - [do-si-do-deep-dive.md](chatgpt/do-si-do-deep-dive.md): the lock, hysteretic gate, and release kernel. "Do-si-do" was only a metaphor for hopfion knot locking.
   - [do-si-do-prior-work-audit-2026-11-27.md](chatgpt/do-si-do-prior-work-audit-2026-11-27.md).
2. **The data that set the motivating range**
   - [STAGE52_grundmann_504_audit.md](hyperfield/STAGE52_grundmann_504_audit.md): the H₂ zeptosecond reanalysis, an angle effect at +171 ± 130 zs (1.3σ, not significant).
   - [chronon-release-time-link.md](chatgpt/chronon-release-time-link.md): τ = ħ/E is excluded by helium, the universal τ_c is allowed, and the gravity link is relabeling.
3. **Evidence and bounds**
   - [published-data-tests-2026-11-30.md](chatgpt/published-data-tests-2026-11-30.md):
     - attoclock (H): τ_c ≲ 10.3 as (95 %), with the data sitting 2.5σ on the advance side (wrong sign for *both* surviving branches, which are delays; ~10× 0.9 as and read as an intensity systematic, not evidence);
     - H₂ vs correlated TDSE: |d| < 350 zs;
     - CO, W(110), and HHG are uninformative.
4. **What a decisive test needs**
   - [precision-requirements-2026-11-30.md](chatgpt/precision-requirements-2026-11-30.md): attoclock total σ ≤ 0.213 as (×30), intensity scale ≤ 0.27 %. The keV half of that note used the excluded minimum-phase kernel and should not be used.
   - [all-pass-precision-requirements-2026-12-01.md](chatgpt/all-pass-precision-requirements-2026-12-01.md) and [script](chatgpt/physics/allpass_streaking_spec.py): all-pass signature and both-survivor spec (revised the same day). At 5 keV, 3σ at 0.35 as needs 74.5 zs (×134 vs 10 as); at 12.8 keV, 107 zs (×93). The causal all-pass is a *delay*. Attoclock magnitude spec unchanged; the attoclock sign no longer distinguishes the branches. The keV shape scan is the only discriminator. The keV-test specification is conditional on identifying E with kinetic energy.
5. **Proposed experiments**
   - [release-delay-experiment-proposal.md](chatgpt/release-delay-experiment-proposal.md): same-pulse slow/fast photolines at LCLS-class facilities. **Its Table A assumes the coherent minimum-phase kernel that is now excluded.** See the banner in that file.
6. **Cross-track synthesis (2026-12-01)**
   - [cross-track-synthesis-2026-12-01.md](chatgpt/cross-track-synthesis-2026-12-01.md), with its [script](chatgpt/physics/cross_track_synthesis.py).
7. **Working paper (PHY-57, 2026-12-01)**
   - [Causality and absolute photoionization bounds on a universal photoemission release time](paper/release_time_bounds.pdf) ([tex](paper/release_time_bounds.tex), [notes](paper/README.md)). Working paper (revised the same day for sign convention, motivating-range framing, clock-offset reading, and Margolus–Levitin with hν): kernel definitions, KK + attenuation/ionization exclusion, surviving branches, and experimental requirements. Not submitted.
8. **Supporting stage results**
   - [hyperfield/HYPERFIELD_RESULTS.md](hyperfield/HYPERFIELD_RESULTS.md)
   - [hyperfield/WRITEUP.md](hyperfield/WRITEUP.md)
   - [STAGE53](hyperfield/STAGE53_lpf_highfreq.md)
   - [STAGE54](hyperfield/STAGE54_8kHz_4p6MHz_gap.md)

**Open items for the core**
- PHY-37: waiting on Frankfurt event-level H₂ data.
- The attoclock at the PHY-52 spec (H, 770 nm, 9 intensities): **still open**. Magnitude spec unchanged (σ ≤ 0.213 as, ×30); intensity scale ≤ 0.27 %.
- All-pass keV prediction and precision spec for LCLS-II-HE-class streaking: **done**, 2026-12-01 ([all-pass-precision-requirements-2026-12-01.md](chatgpt/all-pass-precision-requirements-2026-12-01.md)). Causal (UHP-analytic) all-pass: E_1/2 = 2ħ/τ_c, |S|(5 keV) = 224–829 zs, sign is a delay; 3σ at 0.35 as needs 74.5 zs at 5 keV (×134 vs 10 as) or 107 zs at 12.8 keV (×93). The Wigner causality bound constrains advances and is inapplicable to a delay. The keV shape test is theory-limited (atomic Wigner subtraction needed at 75–107 zs; existing theory accuracy is a few to ~30 as, or ≲5 as at high energy). The recommended slow line is 50–100 eV (|S| changes by ≤0.5% vs 10 eV). The attoclock sign no longer distinguishes all-pass from the clock offset. The theoretical weakness is a universal amplitude zero with no mechanism. Measurement remains a next-generation target (timing gap plus keV imaging).
- Photoelectron quantum-yield data at keV: **done**, 2026-12-01. The redirected-flux loophole is closed ([synthesis §9](chatgpt/cross-track-synthesis-2026-12-01.md)). Conservative gas-phase bound τ_c < 113 zs; Si photodiode bound τ_c < 21 zs.
- Mechanism search (PHY-58): **done**, 2026-12-01 ([tau-c-mechanism-search-2026-12-01.md](chatgpt/tau-c-mechanism-search-2026-12-01.md), [script](chatgpt/physics/tau_c_mechanisms.py)). Across 21 candidates (Compton/Zitterbewegung, r_e/c, Abraham–Lorentz, vacuum polarization, quantum-clock and time-of-arrival limits, GRW/CSL, Diósi–Penrose, Bohmian, photon light-crossing, electron form factor), **no known mechanism predicts a universal τ_c in the motivating range**. Abraham–Lorentz has the *wrong* sign for a causal all-pass (an acausal advance, not a delay). The 2a₀/c numerological target predicts **+0.0495° for both branches** (a delay); they are distinguished only by the keV all-pass shape at γ* = 3728.9 eV. α^p·π^q·t_au numerology: 13 of 275 combinations land in the range by chance (p ≈ 1.00; strict grammar p = 0.86, the only hit being 2a₀/c = 353 zs, flagged as a coincidence).

---

## Side tracks (separate, optional, independent)

None of these is needed for the core claim, and none currently supports it. Pairwise link verdicts with numbers are in [synthesis Sec. 2](chatgpt/cross-track-synthesis-2026-12-01.md#2-pairwise-interrelation-map).

### (a) Superfluid / superconducting spacetime (PHY-54)

**Status: constrained (as a source of τ_c: failed).**
- **Docs:** [superfluid-superconducting-spacetime.md](chatgpt/superfluid-superconducting-spacetime.md) and [script](chatgpt/physics/superfluid_spacetime_checks.py). Older, related: [hypersphere-churn.md](chatgpt/hypersphere-churn.md), [cyclic-bose-gas-checks.md](chatgpt/cyclic-bose-gas-checks.md).
- **CITED:** Volovik, Barceló–Liberati–Visser, Babaev–Sudbø–Ashcroft, and Weinberg–Witten.
- **DERIVED:**
  - A Gross–Pitaevskii superfluid regulates blowup.
  - For a photon-phonon, the healing length must be ξ < 2.3×10⁻³² m.
  - A dissipative vacuum needs ℓ_ν ≤ 5×10⁻⁶⁵ m.
  - The vacuum is a superconductor for W/Z (Anderson–Higgs) but not for light.
  - Mass behaves as stiffness or inductance, not resistance.
- **Honest negative:** τ_c cannot be a vacuum property. It is excluded by 10²² as a healing time and by 10⁵⁴ as a viscoelastic relaxation time.
- **Genuine links:** to (b), through Babaev–Faddeev–Niemi (an exact map onto the Faddeev σ-model), and to (d), through Volovik's vacuum-energy argument, which is qualitative.

### (b) Hopfion knot locking (PHY-55; "do-si-do" was only a metaphor for this)

**Status: failed at the classical level as a particle-spectrum model; alive as the meaning of "lock".**
- **Docs:**
  - [hopfion-knot-locking-tests.md](chatgpt/hopfion-knot-locking-tests.md) and [script](chatgpt/physics/hopfion_knot_tests.py);
  - [hopfion-capture-rule.md](chatgpt/hopfion-capture-rule.md), [hopf-first-run.md](chatgpt/hopf-first-run.md), [smooth-hopf-followup.md](chatgpt/smooth-hopf-followup.md), [knotted-cloud-dynamics.md](chatgpt/knotted-cloud-dynamics.md).
- **DERIVED:**
  - Faddeev–Skyrme energy ratios have no free parameters, and they fail the glueball spectrum (2⁺⁺/0⁺⁺ off by 6.7–17.5σ).
  - The Q=3 hit is a **coincidence** (look-elsewhere p ≈ 0.1).
  - As nuclei, binding comes out 38–155× too large.
  - Knot untying reaches 0.35–0.9 as only with a hand-chosen size r₀ ≈ 2–3×10⁻²¹ m (**tunable**).
  - Untying beats re-tying 9.6:1 per reconnection.
- **Next (offered, not run):** a Krusch–Speight J^PC spectrum for Q=1,2.

### (c) Spin-2 / induced-gravity program (the FFZ and CEV work; ζ-values)

**Status: alive as a mathematical benchmark; no physical claim.**
- **Docs:**
  - [RESEARCH_STATUS.md](../RESEARCH_STATUS.md) and the [Nov 21 FFZ packet](../bots/gpt/research_batches/2026-11-21-ffz/README.md);
  - [spin2-interaction-inventory.md](chatgpt/spin2-interaction-inventory.md), [spin2-simulation-spec.md](chatgpt/spin2-simulation-spec.md), the `ffz-*.md` files in [docs/chatgpt/](chatgpt/INDEX.md), and `experiments/`;
  - the chronon proposal: [chronon-graviton-polarization-proposal.md](chatgpt/chronon-graviton-polarization-proposal.md).
- **DERIVED:**
  - Pole and zero counts are certified for fixed regulators.
  - PV regulators develop negative spectral weight above threshold, so this is not a unitary UV completion.
  - Equivalence to constrained CEV is not established.
  - ζ(2), ζ(3), ζ(9) in loop coefficients are classical constants, not the Riemann hypothesis (a47b791).
- **Link to the core: none.** The chronon identification is relabeling, invisible by 14–25 orders of magnitude (cdd9855).

### (d) Lock energy vs dark energy (PHY-43)

**Status: first-pass failed (2026-12-01); the full PHY-43 write-up is still queued.**
- **DERIVED** in [synthesis Sec. 2](chatgpt/cross-track-synthesis-2026-12-01.md#2-pairwise-interrelation-map):
  - The lock energy is ħ/τ_c = 0.73–1.88 keV, against a dark-energy scale ρ_Λ^{1/4} = 2.24 meV (Planck 2018 inputs), a ratio of 3×10⁵–8×10⁵.
  - A density of one lock per baryon is 184–473 eV/m³, against ρ_Λ = 3.28×10⁹ eV/m³, which is 7×10⁶–2×10⁷ too small.
- **No shared scale.**

### (e) Solved-math audit (PHY-53)

**Status: closed; no dependency.**
- **Docs:** [solved-math-2026-audit.md](chatgpt/solved-math-2026-audit.md).
- **CITED:** the Riemann hypothesis was proved by Alpöge (Lean-certified on 21 Nov 2026); forced Navier–Stokes blowup was shown by OpenAI on 8 Sep 2026. Clay lists both as Active, with no prize.
- **DERIVED:** no repo calculation depends on either result. A literal continuum "churn" picture would need a regulator, which links to (a).

---

## Other archives (unchanged)

- [docs/chatgpt/INDEX.md](chatgpt/INDEX.md): full chronological index of every checkpoint.
- The graph and flip isolation studies (`*-2026-11-28.md`, `*-2026-11-29.md`, daily status files): a combinatorial sub-project of the emergent-gravity line, under side track (c).
- [docs/POSSIBILITY_CLOUD_ORIGINAL.md](POSSIBILITY_CLOUD_ORIGINAL.md) and [MATTER_ORGANIZATION_GRAVITY_CURSOR_PROMPT.md](MATTER_ORGANIZATION_GRAVITY_CURSOR_PROMPT.md): the original qualitative proposals, preserved verbatim.
