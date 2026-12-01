# Cross-track interrelation map and synthesis (PHY-56, 2026-12-01)

**Date** 2026-12-01 (America/Chicago). **Script** [`physics/cross_track_synthesis.py`](physics/cross_track_synthesis.py): NumPy only, about 1 s, ALL PASS. **Map** [../ROADMAP.md](../ROADMAP.md).

**Goal (Dan).** Find proven or strong established results that have not been applied together in this particular way, where combining them makes progress on the **core claim**: a universal finite release time τ_c. The interval 0.35–0.9 as is a **motivating range** of H₂ ceilings, not a window and not a lower bound on an isotropic τ_c (the 0.35 as edge is |d| < 350 zs on an angle-dependent term). The only real ceiling on a universal τ_c is the attoclock, 10.3 as at 95 %. The minimum-phase exclusion below holds for any τ_c above ~21–113 zs, independently of that range.

> **Revision, 1 December 2026 (same day).** A sign-convention inconsistency in the first 1 December draft (and in the working paper at `af3a1fe`) is corrected here and in [release_time_bounds](../paper/release_time_bounds.pdf): one convention (e^{−iEt/ħ}, UHP analyticity, τ_g = +ħ ∂φ/∂E) is used throughout. The causal all-pass is a **delay**, not an advance. Magnitudes |S| were already computed with the positive delay +2 τ_a/(1+x²) in `cross_track_synthesis.py` and are unchanged. The attoclock sign no longer distinguishes the two surviving principal branches. The “rate-level” label on the incoherent branch is dropped: that branch is a pure time translation (a global clock offset).

**Labels.**
- **DERIVED:** computed by the script from the inputs.
- **CITED:** quoted from a source fetched on 2026-12-01 (Sec. 7).
- **REPO(commit):** a value carried over from an earlier committed analysis.
- **ASSUMED:** a modelling choice.
- **FITTED:** none in this document.
- **UNVERIFIED:** not established.

Tolerances (5 %, 10 %, 3 %) were fixed from the cited accuracy statements before the comparisons were run. Nothing is tuned.

## 1. Bottom line

1. **The tracks are mostly not interrelated.** Of the 15 pairs among the core and the five side tracks, **none** gives the core a genuine shared equation, scale, or observable. Among the side tracks, three links are real:
   - superfluid ↔ hopfion: an exact field-theory map, Babaev–Faddeev–Niemi;
   - superfluid ↔ dark energy: Volovik's vacuum-energy argument, qualitative only;
   - spin-2 ↔ dark energy: a shared, unsolved vacuum-energy tadpole.
   None of the three touches τ_c.
2. **The most productive combination is not between our tracks.** It is between the core claim and an established result from outside: **causality, meaning that the photoionization amplitude is analytic, so its phase and log-modulus are Hilbert transforms of each other.** Combined with precision absolute X-ray attenuation data, this gives a rigid, zero-parameter test that has already been run.
   - **It excludes the reading of the core claim that the keV proposal relied on** (coherent, minimum-phase exponential release). In that reading any τ_c in (or above) the motivating range would suppress keV photoabsorption by 74–99 % (and the exclusion holds for any τ_c above ~21–113 zs, independently of the range). The data agree with theory to about 5 %, which gives **τ_c < 48 zs** (5 % tolerance) or **< 69 zs** (10 %).
   - **The 'missing flux goes to another absorption channel' loophole is closed** (§9). Photon attenuation alone cannot close it, but photoion/photoelectron yields and silicon-photodiode ionization, compared with cryogenic radiometers, agree with theory to 1–4 % at 1.5–14 keV, in gas and in silicon. A 74–99 % diversion of photoelectric flux would have been seen. Conservative gas-phase bound: **τ_c < 113 zs** (Ar K at 4.4 keV, 4 %). Tighter ionization bound: **τ_c < 21 zs** (Si photodiode at 5 keV, 1 %).
   - **Three readings survive:**
     - a **pure time translation** (a global clock offset, H = exp(i E τ_c/ħ)), visible only to an absolute clock referenced to the field, and allowed anywhere under the attoclock ceiling;
     - an **all-pass** coherent reading, with a modified keV signature;
     - a contrived **two-population** kernel.
3. **The quantum speed limit (Margolus–Levitin)** shows that a 0.35–0.9 as process cannot be a complete bound→free orthogonalisation unless the mean energy above the ground state is ≥ 1.15–2.95 keV. That includes the 800 eV H₂ *photon* energy that motivated the range, where τ_ML = 1.292 as (the 735 eV kinetic energy would have given the slightly weaker 1.407 as). Using the energy above the ground state (hν) moves the thresholds down and reinforces the conclusion. "Release" must therefore be a lag of an already-formed outgoing wave, not the particle→wave transition itself.
4. **Dead ends (ruthless):**
   - vortex-reconnection irreversibility: a dimensional coincidence;
   - Anderson–Higgs + analogue gravity + Lorentz-violation (LIV) bounds: excluded by ≥ 10²²;
   - decoherence timescales: no universal number;
   - the tunnelling-time / Larmor-clock literature: barrier-specific, standard QM;
   - lock energy ↔ dark energy: 10⁵–10⁷ off.

## 2. Pairwise interrelation map

Tracks:
- **C** = core (τ_c);
- **F** = superfluid/superconducting spacetime (PHY-54);
- **K** = hopfion knot locking (PHY-55);
- **S** = spin-2 / induced gravity / ζ;
- **D** = lock energy vs dark energy (PHY-43);
- **M** = solved-math audit (PHY-53).

"Link" means a shared equation, a shared scale within an order of magnitude without a hand-chosen parameter, or a shared observable.

| Pair | Link? | Evidence (numbers) |
|---|---|---|
| C–F | **No** | Read as a healing time, τ_c is excluded by ≥ 10²². Read as viscoelastic relaxation, by ≥ 10⁵⁴ (REPO 0eedd10). The two tracks share the word "release" only. |
| C–K | **No rigid link (tunable)** | Untying hits the motivating range only with r₀ ≈ 2–3×10⁻²¹ m chosen by hand (REPO 20bda62). Untie:retie 9.6:1 is a qualitative hysteresis analogue. With electron parameters, the reconnection time is (a.u. of time)/2π = 3.85 as, and the motivating range needs δ/(A·a₀) = 0.30–0.48, an O(1) choice (§5.1). **Coincidence.** |
| C–S | **No** | The chronon identification is relabeling, invisible to gravity tests by 14–25 orders (REPO cdd9855). |
| C–D | **No** | ħ/τ_c = 731–1881 eV vs ρ_Λ^{1/4} = 2.240 meV, a ratio of 3.3×10⁵–8.4×10⁵. A density of one lock per baryon (ASSUMED; n_b = 0.252 m⁻³) gives 184–473 eV m⁻³, against ρ_Λ = 3.28×10⁹ eV m⁻³, which is 6.9×10⁶–1.8×10⁷ too small (DERIVED). |
| C–M | **No** | No calculation depends on RH or Navier–Stokes (REPO a47b791). The analyticity used in §3 is classical complex analysis, not RH. |
| F–K | **Yes (shared equation)** | Babaev–Faddeev–Niemi: a two-condensate charged GL/GP model maps exactly onto a version of the Faddeev O(3) σ-model, giving stable knotted solitons (CITED). Villois et al.: GP Hopf-link reconnections are time-irreversible (CITED). This is real condensed-matter physics. It says nothing about τ_c or the particle spectrum (K failed classically). |
| F–S | **Shared no-go only** | An acoustic metric is kinematic. Weinberg–Witten forbids a composite massless spin-2 particle with a Lorentz-covariant stress tensor (REPO 0eedd10). The shared observable is Lorentz-violation bounds, and both tracks only get constrained by it. |
| F–D | **Yes (qualitative)** | Volovik: in equilibrium "the vacuum energy is exactly zero", and with matter ρ_vac ∼ ρ_matter (CITED). Observed Ω_Λ/Ω_m = 2.17 is order one. That is consistent but not a prediction, since it has no coefficient. |
| F–M | **Yes (conceptual)** | Forced Navier–Stokes blowup (REPO a47b791) motivates a regulator, and the defocusing GP equation is globally well posed (REPO 0eedd10). Not relevant to τ_c. |
| K–S | **No** | Hopfion quantisation gives spin ½ or integer spin bound to isospin. There is no massless spin-2 mode and no shared scale. |
| K–D | **No** | The hopfion energy scale is set by a free Faddeev coupling. No shared scale. |
| K–M | **No** | Neither Lean nor RH/NS is used by the knot calculations. |
| S–D | **Yes (shared unsolved equation)** | The induced-gravity vacuum-energy tadpole: "No automatic solution of the vacuum-energy problem was found" (REPO interacting-covariance-audit.md). Shared problem, no solution. |
| S–M | **No** | ζ(2), ζ(3), ζ(9) are false friends (REPO a47b791). |
| D–M | **No** | No shared calculation. |

**Verdict.** F–K–(D) form a coherent cluster ("superconducting superfluid with knotted solitons and Volovik vacuum"). That is established condensed-matter physics applied by analogy, and it currently predicts no particle-physics number and nothing about τ_c. The core claim stands alone. Its useful partners are outside the repo's tracks, in Secs. 3–5.

## 3. Ranked combination #1: causality (Hilbert) dichotomy + absolute X-ray attenuation

### 3.1 The established ingredients (CITED)

- **Analyticity → Hilbert relation between cross section and delay.** Kheifets, *Resonant photoionization and time delay*, J. Phys. B (2025), arXiv:2410.16696:
  - "If g(E) is regular inside γ, then the Hilbert transform returns the time delay: τ(E) = H{½ σ′(E)/σ(E)}".
  - With g = f′/f, f is the photoionization amplitude: "g(E) = ½ σ′(E)/σ(E) + iτ(E)".
  - Nodes inside the contour add "a Lorentzian component".
- **arXiv:2301.03697** (NJP 2024): "there is a Kramers-Kronig-like relation between the cross section and the time delay"; "the scattering amplitude was shown to be analytical on the upper-half complex k-plane".
- **Absolute attenuation data.**
  - Tran, Chantler, Barnea, PRL 90, 257401 (2003), Si 5–20 keV: "The accuracy of between 0.27% and 0.5% of the XERT data"; "Discrepancies between experimental results and theoretical computations of the order of 5%"; "For silicon below 30 keV, the discrepancy in the (total) mass attenuation coefficients is due mainly to that of the photoelectric cross sections."
  - Islam et al., PRA 81, 022903 (2010), Au 38–50 keV: "accuracies of 0.1%"; "our measurements fall almost exactly midway between the XCOM and FFAST calculated theoretical values, which differ from one another in this energy region by about 4%".
- **He absolute cross sections.**
  - Samson et al., J. Phys. B 27, 887 (1994): "measured from threshold to 120 eV with an accuracy ranging from 1 to 2%"; "estimated uncertainty of +or-10% above 500 eV".
  - arXiv:1008.4165: deviations from the experimental data "of up to about 2.6 %".
- **Binding energies** (X-ray Data Booklet, Table 1-1): Si K 1s **1839** eV; Au L1 **14353** eV, L3 **11919** eV.

### 3.2 The new step (DERIVED)

The proposal (REPO c9c509f, A2) gave a channel of kinetic energy E either the phase delay arctan(ωτ)/ω or the group delay τ/[1+(ωτ)²], with ω = E/ħ. Both are the phase of the single complex factor

  H(E) = 1/(1 + iEτ_c/ħ),

which is the Fourier transform of the release density K(t) = e^{−t/τ}/τ acting on the electron **amplitude**. This factor is causal and minimum-phase. By the Hilbert relation above, its phase and its modulus cannot be separated: **the same kernel that produces the delay multiplies the cross section by |H|² = 1/[1 + (Eτ_c/ħ)²].**

That gives a dichotomy, with no free parameter:

| Reading of "finite release" | Energy-dependent delay (the proposal's S(E))? | Cross-section effect | Status |
|---|---|---|---|
| **Coherent, positive kernel on the amplitude** (minimum-phase) | yes | suppression 1/(1+x²), x = Eτ_c/ħ | **excluded for any τ_c above ~21–113 zs**, independently of the motivating range (below) |
| **Pure delay / clock offset** (H = exp(i E τ_c/ħ), a global time translation; not a distinct “rate-level” mechanism) | **no**: the delay is τ_c at all E, so S(E) = 0 | none | **alive**; visible only to an absolute clock referenced to the field, and only if the offset relative to that zero is nonzero; allowed anywhere under the 10.3 as attoclock ceiling |
| **Coherent all-pass**, causal Blaschke H = (E−iγ)/(E+iγ), φ = −2 arctan(γ/E) | yes, signed group delay **+**2τ_a/(1+x²) (a **delay**) | none, since \|H\| = 1 | **alive**. A unimodular function analytic in the UHP is an inner function; its phase derivative is non-negative, so a causal all-pass cannot be an advance. The form (1−ix)/(1+ix) has the same \|τ_g\| but a UHP pole and is not allowed. The causal impulse response is no longer a positive "release-time density". Physically it needs a universal complex zero of the amplitude (ASSUMED, with no mechanism). A slow-electron delay falling at high E resembles ordinary Wigner delay; the two-line keV scan is the only discriminant versus the clock offset and versus 1/v. See the [2026-12-01 all-pass spec](all-pass-precision-requirements-2026-12-01.md) (revised the same day). |
| **Two-population** (prompt fraction 1−p plus an exponential tail) | small | deficit 1−(1−p)² = 2p−p² ≈ 2p at high E | **alive but contrived** (§3.4) |

### 3.3 Numbers (DERIVED; ω from kinetic energy, assumption A4 of c9c509f)

Coherent minimum-phase prediction for σ_measured/σ_theory:

| Case | E_kin (eV) | τ_c = 0.90 as | τ_c = 0.35 as | Data |
|---|---|---|---|---|
| Si K, hν = 5 keV | 3161 | 0.051 | 0.261 | agrees with theory to ~5 % |
| Si K, hν = 10 keV | 8161 | 0.0080 | 0.050 | ~5 % |
| Si K, hν = 20 keV | 18161 | 0.0016 | 0.011 | ~5 % |
| Au L1, hν = 38 keV | 23647 | 0.0010 | 0.0063 | midway between theories 4 % apart |
| Au L3, hν = 50 keV | 38081 | 0.0004 | 0.0024 | same |
| H₂/He-like, E_kin 785 eV | 785 | 0.46 | 0.85 | He ±10 % above 500 eV |

Using the K-shell kinetic energy is conservative. L-shell electrons are faster and would be suppressed more.

**Bound on the coherent minimum-phase reading** (tolerance fixed from the cited 5 % discrepancy, and a generous 10 %):

| Tolerance | Si 5 keV | Si 20 keV |
|---|---|---|
| 5 % | τ_c < **47.8 zs** | τ_c < 8.3 zs |
| 10 % | τ_c < **69.4 zs** | τ_c < 12.1 zs |

The motivating-range lower edge is 350 zs, but the exclusion does not depend on that range: the coherent minimum-phase reading is **excluded for any τ_c above 48–69 zs (attenuation) or 21–113 zs (ionization)**.

**Beyond the exponential.**
- **Any normalized positive kernel on the amplitude:** to leading order, 1 − |H|² ≈ (ωσ_t)². The release-time *spread* must therefore satisfy σ_t ≲ 47 zs (5 %) or 66 zs (10 %).
- **Gamma-kernel family** (shape k = 0.02–500, scanned), with the Si 5 keV and He 0–95 eV constraints (3 % tolerance): the maximum allowed keV signature is S(5 keV) = tg(10 eV) − tg(5 keV) ≤ **13.5 zs** (5 %) or **56 zs** (10 %). The proposal's motivating-range signature is **307–881 zs**. (The scan optimum is at the k = 0.02 edge, i.e. heavy-tailed kernels.)
- **Prompt + exponential mixture:** S_max = **264 zs** (amplitude weight p = 0.016, τ = 28 as, mean 451 zs) with the He tolerance at 3 %. It is **175 zs** at 2 % and **389 zs** at 5 %. So the two-population loophole can reach the motivating-range lower edge only if He absolute cross sections are allowed to be off by about 5 %, and only by changing the hypothesis to an amplitude fraction p ≈ 0.016 with a 28 as tail (the delayed component carries only p² ≈ 0.03% of the flux at low energy; the rest of the coherent signal is interference with the prompt part).

### 3.4 Novelty, rigidity, caveats

- **Novelty (UNVERIFIED, search-limited).** The Hilbert/Kramers–Kronig relation is established, but published applications are to resonances: Fano, shape, Cooper minima, confinement (Kheifets 2025; arXiv:2301.03697). A search for any use against a hypothesized universal release kernel, or for "finite release time ⇒ cross-section suppression", found nothing.
- **Rigidity.** For the repo's exponential kernel it has zero free parameters. The only assumptions are the ones already in the proposal: A1 universality, A2 amplitude-level kernel, A4 kinetic energy.
- **Caveats.**
  1. Si and Au are solids. Universality (A1) is what makes them legitimate targets. A model in which τ_c is atom-specific would escape this test, and the universal claim with it.
  2. Attenuation counts photons removed. If the missing |H|² flux went into some non-photoelectric absorption channel, attenuation would be unchanged, but the photoelectron and ion yield per absorbed photon would drop by the same 74–99 %. **This loophole is now closed: see §9.**
  3. The theory-vs-experiment 5–10 % spread in Si is itself unresolved. That is why both tolerances are reported.
  4. If ω were set by photon energy instead of kinetic energy, the suppression would be stronger.

## 4. Ranked combination #2: the all-pass branch gives a corrected keV prediction

If the claim is kept as a coherent, energy-dependent delay, causality forces |H| = 1 (all-pass). Matching the low-energy *magnitude* 2τ_a to τ_c (τ_a = τ_c/2) gives a rigid new shape (DERIVED). The form first written here, H = (1−ix)/(1+ix), has a pole in the upper half-plane of E and is not a legal factor of D(E) under the analyticity used in §3. The causality-compatible Blaschke factor H = (E−iγ)/(E+iγ), γ = ħ/τ_a, has the **same |S|** (table below, unchanged at 1.5 and 5 keV) and is a **delay**, largest at low energy (τ_g = +2 τ_a/(1+x²); a unimodular UHP-analytic function is an inner function and cannot produce an advance). The identification of E with kinetic energy is assumed; E_1/2 and the table are conditional on that choice (using hν only strengthens the min-phase exclusion, but shifts all-pass |S|; see the all-pass note). The full precision spec, signature figure, numerical sign check, Wigner and sum-rule checks, and facility match are in [all-pass-precision-requirements-2026-12-01.md](all-pass-precision-requirements-2026-12-01.md) (revised the same day).

| τ_c | τ_a | E_1/2 = 2ħ/τ_c | \|S\|(1.5 keV) | \|S\|(5 keV) | \|S\|(12.8 keV) |
|---|---|---|---|---|---|
| 0.35 as | 175 zs | 3761 eV | 48 zs | 224 zs | 322 zs |
| 0.90 as | 450 zs | 1463 eV | 461 zs | 829 zs | 888 zs |

The **half-saturation energy doubles** compared with the excluded reading (ħ/τ_c → 2ħ/τ_c). The low-energy rise is ∝ E²τ_c³/4 instead of E²τ_c³.
- **Testability:** the same LCLS-class same-pulse scheme as c9c509f. A 3σ detection at the lower edge needs σ(S) = 74.5 zs at 5 keV (×134 vs the demonstrated ~10 as) or 107 zs at 12.8 keV (×93). LCLS-II-HE (5–12.8 keV, users mid-to-late 2027) is the best energy match; EuXFEL already has 9 keV, ~200 as pulses, but no demonstrated delay precision at that energy.
- **Novelty:** follows from #1.
- **Rigidity:** zero parameters beyond τ_c.
- **Weakness:** there is no mechanism for a universal amplitude zero, and the "release density" picture is lost. Wigner's bound τ > −2a/v constrains advances and is inapplicable to a delay. A slow-electron delay falling at high E resembles ordinary Wigner delay. A 1–13 keV scan through E_1/2 distinguishes a Lorentzian from E^{−1/2} (rms 111 zs; σ ≲ 90 zs at 6 points, from Δχ² = 9 so σ = rms √N / 3) and from a free E^{−n} (σ ≲ 62 zs, 2-dof threshold Δχ² = 11.83; the lenient Δχ² = 9 would give 71 zs); a two-point 5 and 12.8 keV pair is nearly degenerate with E^{−n} at 0.90 as. The shape test is also limited by theory uncertainty on the atomic term (few to ~30 as at 10–100 eV, ≲5 as for a high-energy reference; the required subtraction accuracy is 75–107 zs). Optical sum rules are automatically satisfied because |H| = 1.

## 5. Ranked combination #3: quantum speed limit × universality

- **CITED.** Margolus–Levitin (arXiv:quant-ph/9710043): "with a fixed average energy E, it is always true that τ_⊥ ≥ h/4E". Review arXiv:1705.08023, eq. (16): "τ ≥ τ_QSL = (π/2) ħ/⟨H⟩".
- **DERIVED.** τ_ML(E) = πħ/2E:

| ⟨E − E₀⟩ | τ_ML |
|---|---|
| 10 eV | 103 as |
| 100 eV | 10.3 as |
| 800 eV | 1.29 as |
| 1 keV | 1.03 as |
| 5 keV | 0.21 as |

A motivating-range value can be a *complete* bound→free orthogonalisation time only if ⟨E − E₀⟩ = hν ≥ **1149–2954 eV**. For every slow line (10–100 eV), and for the 800 eV H₂ *photon* energy that motivated the range (kinetic 735 eV would give the slightly weaker τ_ML = 1.407 as), τ_c is *shorter* than the speed limit.
- **Consequence.** The "particle-to-wave release" cannot be the quantum transition itself. It can only be an extra lag applied to an outgoing wave that has already formed. This is consistent with the clock-offset and all-pass branches of #1, and it removes the literal "the electron becomes a wave over τ_c" picture.
- **Novelty:** partial. QSLs have been discussed for attosecond response (Zheltikov, Phys. Usp. 2020, "dictating a speed limit"), but not against a universal release time.
- **Testability:** none directly; this is a consistency constraint.
- **Rigidity:** full.
- **Caveat.** In perturbative photoionization only a small fraction of the state is ionized. The ML bound applies to full orthogonality, and partial-fidelity versions are weaker. So this constrains the *interpretation*, not the numbers.

### Ranking (novelty × testability × rigidity, each 1–3)

| # | Combination | N | T | R | Score | Key output |
|---|---|---|---|---|---|---|
| 1 | Causality/Hilbert × release kernel × XERT absolute attenuation | 2 | 3 (already tested) | 3 | **18** | Coherent minimum-phase reading excluded: τ_c < 48–69 zs. Generic positive kernels: S(5 keV) ≤ 14–56 zs (264 zs for a contrived mixture). |
| 2 | All-pass corollary → corrected keV signature | 2 | 1 (needs ×93–134) | 3 | **6** | E_1/2 = 2ħ/τ_c = 1.46–3.76 keV; \|S\|(5 keV) = 224–829 zs (delay; E = kinetic energy assumed); 3σ @ 0.35 as = 74.5 zs (×134) |
| 3 | Margolus–Levitin × universality | 1 | 1 | 3 | **3** | τ_c cannot be a bound→free time below 1.15–2.95 keV |
| — | (not novel) Clock-offset branch × absolute attoclock | 1 | 2 | 3 | 6 | Unchanged PHY-52 magnitude spec: σ ≤ 0.213 as for excl. of τ_c ≥ 0.35 as. This is the **cheapest magnitude test** of every surviving branch; the sign no longer distinguishes them. |

## 6. Candidates checked and rejected (dead ends)

### 6.1 Vortex/knot reconnection asymmetry + hysteresis (Kleckner–Irvine, Villois–Proment–Krstulovic)

- **CITED** (Villois et al., PRL 125, 164501 (2020)): "reconnecting vortices tend to separate faster than they approach"; δ(t) = A^±(Γ|t − t_r|)^{1/2}; the matching theory "cannot determine the exact value of the reconnecting angle and thus, the one of A+/A−."
- **DERIVED.** With Γ = h/m_e and δ = a₀, t = m_e a₀²/h = (atomic unit of time)/2π = **3.85 as**. The motivating range needs δ/(A a₀) = 0.30–0.48. This is dimensional analysis: any electron-mass process at the Bohr scale gives an atomic time.
- **Verdict:** coincidence and tunable (A± is not fixed). Dead end for fixing τ_c. The asymmetry is a nice qualitative analogue of lock/unlock hysteresis, and nothing more.

### 6.2 Anderson–Higgs + analogue gravity (Volovik, acoustic metrics) + Lorentz-violation bounds

- REPO 0eedd10:
  - the vacuum superconducts for W/Z (Meissner lengths 2.5 and 2.2×10⁻¹⁸ m) but not for light;
  - photon-phonon ξ < 2.3×10⁻³² m (LHAASO);
  - τ_c as a vacuum time is excluded by ≥ 10²².
- **Verdict:** dead end for the core. Any vacuum-medium origin is excluded. τ_c, if it exists, belongs to the bound state.

### 6.3 Decoherence and measurement timescales

- Decoherence times depend on the environment and the coupling. There is no universal number to compare with 0.35–0.9 as without inventing an environment model. That makes it **tunable by construction**.
- The useful content is already captured by the *incoherent* branch of #1. Dead end as a separate route.

### 6.4 Wigner/Eisenbud–Smith delays + the attoclock tunnelling-time debate + Larmor clocks

- **CITED.** Sainadh et al., Nature 568, 75 (2019): "We put an upper limit of 1.8 attoseconds on any tunnelling delay". Ramos et al., Nature 583, 529 (2020): a Larmor-clock traversal time of "0.61(7) milliseconds" for ⁸⁷Rb through a 1.3 µm barrier.
- These are standard-QM, barrier-specific times. They are not universal and are already explained by the Schrödinger equation.
- Sainadh's 1.8 as limit is the authors' own and is tighter than the repo's conservative 10.3 as, which includes a 10 % intensity systematic (REPO ee733ec). Both lie above the motivating range, so that range is untested by them.
- The EWS delay *is* the phase derivative used in #1, which is the productive use of this literature.

### 6.5 Lock energy ↔ dark energy (track d) and the Volovik vacuum

- 10⁵ off in energy scale and 10⁷ off in density (§2).
- Volovik's ρ_vac ∼ ρ_matter is qualitative.
- Dead end for the core. Side-track only.

## 7. Inputs fetched on 2026-12-01 (quote → source)

| Value | Quote | Source |
|---|---|---|
| ħ = 6.582119569×10⁻¹⁶ eV s | "6.582 119 569... x 10 -16 eV s (exact)" | physics.nist.gov/cgi-bin/cuu/Value?hbarev |
| ħc = 197.3269804 MeV fm | "197.326 980 4... MeV fm" | NIST Value?hbcmevf |
| c = 299792458 m/s | "299 792 458 m s -1 (exact)" | NIST Value?c |
| G = 6.67430×10⁻¹¹ | "6.674 30 x 10 -11 m 3 kg -1 s -2" | NIST Value?bg |
| m_p c² = 938.27208943 MeV | "938.272 089 43 MeV" | NIST Value?mpc2mev |
| atomic unit of time = 2.4188843265864×10⁻¹⁷ s | "2.418 884 326 5864 x 10 -17 s" | NIST Value?aut |
| a₀ = 5.29177210544×10⁻¹¹ m | "5.291 772 105 44 x 10 -11 m" | NIST Value?bohrrada0 |
| 1 pc = 30856775814913673 m | "exactly 648 000/π au … ≈ 30 856 775 814 913 673 metres" | en.wikipedia.org/wiki/Parsec (IAU 2015 B2) |
| H₀, Ω_m, Ω_b h² | "H_0=(67.4±0.5) km s⁻¹ Mpc⁻¹; matter density parameter Ω_m=0.315±0.007"; "baryon density Ω_b h²=0.0224±0.0001" | Planck 2018 VI, arXiv:1807.06209 abstract |
| Si K = 1839 eV; Au L1 = 14353, L3 = 11919 eV | Table 1-1 rows "14 Si 1839 …", "79 Au 80725 14353 13734 11919 …" | xdb.lbl.gov X-ray Data Booklet Table 1-1 |
| Si XERT accuracy and discrepancy | quoted in §3.1 | Tran, Chantler, Barnea, PRL 90, 257401 (2003) (ph.unimelb.edu.au PDF) |
| Au XERT | quoted in §3.1 | Islam et al., PRA 81, 022903 (2010) |
| He accuracy | quoted in §3.1 | Samson et al. 1994 (doi 10.1088/0953-4075/27/5/008); arXiv:1008.4165 |
| Hilbert relation | quoted in §3.1 | arXiv:2410.16696; arXiv:2301.03697 |
| ML bound | quoted in §5 | arXiv:quant-ph/9710043; arXiv:1705.08023 |
| Reconnection asymmetry | quoted in §6.1 | arXiv:2005.02048 / PRL 125, 164501 |
| Two-condensate → σ-model | "can be mapped onto a version of the nonlinear O(3) σ-model … allows for the formation of stable knotted solitons" | arXiv:cond-mat/0106152 |
| Volovik vacuum | "In the empty Universe, the vacuum energy is exactly zero … the energy density of the vacuum becomes proportional to that of matter" | arXiv:gr-qc/0405012 |
| Attoclock limit | "We put an upper limit of 1.8 attoseconds on any tunnelling delay" | PubMed 30886392 (Nature 568, 75) |
| Larmor clock | "a value of 0.61(7) milliseconds at the lowest energy for which tunnelling is observable" | PubMed 32699398 (Nature 583, 529) |
| Ne K = 870.2 eV; Ar K = 3205.9 eV; Kr L3 = 1678.4 eV; Si L3 = 99.42 eV | Table 1-1 rows "10 Ne 870.2* …", "18 Ar 3205.9* …", "36 Kr … 1678.4* …", "14 Si … 99.42" | xdb.lbl.gov X-ray Data Booklet Table 1-1 |
| XGMD vs radiometer, 4.4–13.8 keV, within 4 % | quoted in §9 | Sorokin et al., J. Synchrotron Rad. 26, 1092 (2019), citing Kato et al., Appl. Phys. Lett. 101, 023503 (2012) |
| Photodiode vs ESR, W(Si) = 3.66±0.03 eV, responsivity <0.3 % | quoted in §9 | Scholze, Rabus, Ulm, J. Appl. Phys. 84, 2926 (1998); Krumrey, J. Synchrotron Rad. 16, 690 (2009); Gerlach et al. as cited there |
| e = 1.602176634×10⁻¹⁹ C | "1.602 176 634 x 10 -19 C (exact)" | NIST Value?e |


## 8. What changes in the repo

- [release-delay-experiment-proposal.md](release-delay-experiment-proposal.md) gets a banner: its Table A is the excluded coherent minimum-phase reading. The all-pass replacement is §4 here, with the sign and precision worked out in [all-pass-precision-requirements-2026-12-01.md](all-pass-precision-requirements-2026-12-01.md).
- [precision-requirements-2026-11-30.md](precision-requirements-2026-11-30.md): the attoclock *magnitude* spec stands for every surviving branch (low-energy |δ| = τ_c). The keV-streaking half is superseded by the 2026-12-01 all-pass note: 3σ at 0.35 as needs 74.5 zs at 5 keV (×134 vs ~10 as) or 107 zs at 12.8 keV (×93). The causal all-pass is a delay; the attoclock sign can no longer distinguish it from the clock-offset branch. The two-line keV scan is the only discriminator.
- **Follow-up (2026-12-01).** The keV photoelectron/photoion-yield literature search is done (§9). The missing-flux loophole is closed. A second follow-up the same day redid the keV precision spec for the all-pass and clock-offset branches; a same-day revision then corrected the all-pass sign (delay, not advance) and restated the 0.35–0.9 as interval as a motivating range.
- **Next real tests**, in order of cost:
  1. the attoclock at the PHY-52 spec (all branches; the keV shape scan, not the attoclock sign, distinguishes all-pass from the clock offset);
  2. Frankfurt event-level H₂ data (PHY-37);
  3. LCLS-II-HE (or EuXFEL 9 keV) two-line streaking for the all-pass shape — next-generation, timing gap ×51–134 plus a keV-imaging gap.

## 9. Follow-up: the missing-flux loophole (2026-12-01)

**Question.** Could total attenuation still match theory, at 5–50 keV, because the 74–99 % of photoelectric flux "missing" from a coherent minimum-phase kernel went into some other, non-photoelectric absorption channel?

**Verdict: no. The loophole is closed.** Attenuation alone cannot close it. Direct ionization yields (photoions, photoelectrons, and electron–hole pairs), compared with cryogenic radiometers that measure absorbed energy as heat, agree with the standard photoelectric picture to 1–4 %. A 74–99 % diversion would have shown up as a collapse of the ionization signal at the same incident power. The coherent minimum-phase reading remains excluded. The bound is **τ_c < 113 zs** in the most conservative gas-phase reading (Ar K at 4.4 keV, 4 %), and **τ_c < 21 zs** from silicon photodiodes at 5 keV (1 %). Both sit well below 350 zs, and the exclusion holds for any τ_c above these bounds, independently of the motivating range. Script §C4, ALL PASS.

### 9.1 Why attenuation and calorimetry, by themselves, are not enough

**XERT isolates "photoelectric" only by subtraction (CITED).**
- Tran, Chantler, Barnea, Phys. Rev. A 67, 042716 (2003): "Subtraction of the x-ray scattering contribution enabled us to derive the corresponding x-ray photoelectric absorption coefficients"; accuracy "between 0.27% and 0.5%" in 5–20 keV; "[μ/ρ]_pe = [μ/ρ]_meas − [μ/ρ]_Compton+TDS".
- In silicon, the subtracted Compton + thermal-diffuse scattering is "0.03% (at 5 keV) to 3% (at 20 keV)" (Compton) and "0.03% … to about 1.5%" (TDS). Photoelectric dominates the remainder.
- The same subtraction is used for silver (Tran et al., J. Phys. B 38, 89 (2005): "[μ/ρ]_pe = [μ/ρ]_meas − ([μ/ρ]_R + [μ/ρ]_C") and is discussed for copper and gold.

**DERIVED limitation.** That remainder is *all non-scattering absorption*, not a count of photoelectrons. A hypothetical new absorption channel of the same size as the suppressed photoelectric effect would still sit in "[μ/ρ]_pe" and could still match photoelectric theory. So the XERT 5 % theory–experiment discrepancy **does not, by itself, close the loophole.** It remains a strong test of *total* absorption, which is how §3 used it.

**Calorimetry alone is in the same boat.** A cryogenic electrical-substitution radiometer measures incident radiant power by the heat deposited in a metal cavity (Gerlach et al., Metrologia 45, 577 (2008): radiant-power uncertainty "less than 0.2 %" from 50 eV to 60 keV; Krumrey 2009: "relative uncertainties below 1%" from 0.05 keV to 60 keV). If a mystery channel still thermalizes the photon energy, the radiometer reading is unchanged. The test that closes the loophole is **ionization per unit incident (or absorbed) energy**.

### 9.2 Silicon photodiodes: ionization versus heat (CITED)

A photodiode current is the cascade of electron–hole pairs started by the photoelectron (and by Auger and reabsorbed fluorescence). After escape and recombination corrections, the spectral responsivity is s = e/W, with W the mean energy per pair. If photoelectric ionization were suppressed by 74–99 % and the energy went to a non-ionizing channel, s would drop by that factor against a radiometer.

- **Scholze, Rabus, Ulm, J. Appl. Phys. 84, 2926 (1998):** "The spectral responsivity was measured with a relative uncertainty of less than 0.3% using monochromatized synchrotron radiation whose radiant power was measured with a cryogenic electrical substitution radiometer." "In contrast to recent theoretical and experimental results, a constant value W = (3.66±0.03) eV was obtained in the photon energy range from 50 to 1500 eV." W is deduced "with a relative uncertainty of about 1%". "The detection principle is that the absorbed photon energy produces ionization."
- **Krumrey, J. Synchrotron Rad. 16, 690 (2009):** "A calibration service with relative uncertainties below 1% is available at PTB in the spectral range from 0.05 keV to 60 keV" against "a cryogenic electrical substitution radiometer (Gerlach et al., 2008)."
- **Bolibruch, Vogt, Igarashi, DIPAC2011 TUPD83:** AXUV100 photodiode versus a CLS electrical-substitution radiometer, 8–30 keV: "Good agreement has been found between the diode calibration obtained from the radiometer and the theoretical calculation of the diode response." Uncertainties in Table 1 are typically 1.3–3.5 % (7 % at 30 keV).
- In silicon, Compton is only 0.03–3 % of attenuation at 5–20 keV (Tran et al. 2003, §9.1), so almost all of the absorbed energy in a photodiode at 5–8 keV is photoelectric.

**DERIVED.** A 1 % ionization/theory agreement at 5 keV (Si K, E_kin = 3161 eV) gives **τ_c < 20.9 zs**. At 8 keV, **τ_c < 10.7 zs**. Even in Scholze's 50–1500 eV window, Si L-shell electrons at 1.5 keV (E_kin = 1401 eV) give **τ_c < 47.2 zs** at 1 %. The window predicts a 74–95 % loss of ionization at 5 keV, which is incompatible with these calibrations.

### 9.3 Gas-phase photoion and photoelectron yields at keV (CITED)

This is the measurement that also removes the solid-state universality caveat of §3.4.

- **Kato et al., Appl. Phys. Lett. 101, 023503 (2012)**, as quoted by **Sorokin et al., J. Synchrotron Rad. 26, 1092 (2019):** "During its preparatory phase, the XGMD was already successfully tested in the photon energy range from 4.4 to 13.8 keV at the SACLA hard X-ray FEL (Kato et al., 2012). The agreement between data obtained by the XGMD and the AIST cryogenic radiometer (within 4%) is well below their combined relative standard uncertainty, validating their capabilities." The XGMD "is based on the photo-ionization of rare gas atoms at low gas pressures and the detection of the photo-ions and photo-electrons created" (Maltezopoulos et al., J. Synchrotron Rad. 31, 2024, abstract; same device family). Radiometers measure heat; the XGMD counts ionization. Agreement within 4 % means the ionized fraction tracks the incident energy to that level.
- **PTB, "Metrology for X-ray Lasers" (PTB-Mitteilungen 124, 2014):** "Both at lower photon energies in the range between 20 eV and 25 eV [Saito et al., Metrologia 47, 21 (2010)] and in the X-ray range between 4 keV and 14 keV [Kato et al., Appl. Phys. Lett. 101, 023503 (2012)], radiometric comparisons took place at the Japanese FEL facilities SCSS and SACLA by means of a cryogenic radiometer of the Japanese metrology institute AIST/NMIJ. In these comparisons, a good agreement was achieved within the scope of the combined measurement uncertainties." GMDs "were calibrated traceably in PTB's laboratory at BESSY II — against calibrated photodiodes — to a cryogenic radiometer as a primary detector standard."
- **Richter et al. (2003 gas-monitor paper):** the detector "is based on the atomic photoionization of a rare gas"; calibration against PTB standards has "overall relative standard uncertainty … 4 %" in the VUV, with the yield "proportional to the total photoionization cross section σ".
- **Suzuki and Saito, J. Electron Spectrosc. 2003 / NIM A 2001:** absolute photoabsorption of Ne and Xe with a multi-electrode ion chamber from 50 to 1300 eV. A later discussion (OSTI 1393123, of their data) quotes a "total relative uncertainty of at most 2%". This is **CITED** via that secondary statement; I did not fetch the 2 % figure from the original Suzuki–Saito abstract this session, so the 1.3 keV row is used only as a supporting, slightly weaker bound (τ_c < 219 zs at 2 %).
- **Saito and Suzuki, J. Synchrotron Rad. 5, 869 (1998):** a double ion chamber gives absolute soft-X-ray fluence from the ion current and the rare-gas γ-value (mean number of electrons per absorbed photon) at 72–800 eV, "uncertainty is about 5–20%". Below keV, and too coarse to improve the bound, but it shows that ion yield and absorption are tied through a measured multiplicity, not assumed away.
- **Azuma et al., Phys. Rev. A 51, 447 (1995);** NIST IR 5893 annotation: helium total attenuation, 3.35–14 keV, "±1% to 2%". "The measured cross sections are close to the combined calculated cross sections for Compton scattering and photoionization; we are able to distinguish the contributions of the two effects." This is transmission, not an ion yield, and Compton already dominates above ~4–6 keV in helium, so it is a weak photoelectric test and is **not** used for the bound.
- **Samson and Stolte (2002); Samson et al. (1994); Schaefer, Gottwald, Richter (2018):** rare-gas photoionization efficiencies of unity, and sub-percent to 1–3 % absolute cross sections, are established in the VUV/EUV (threshold to ~120 eV, or 25–90 nm). They do not reach keV. They do show that, where the measurement exists, absorbed photons in rare gases become ions.

**DERIVED**, using the 4 % XGMD–radiometer agreement at Kato's lower edge, 4.4 keV (the weakest energy in that comparison). Binding energies from the X-ray Data Booklet, Table 1-1 (fetched 2026-12-01):

| Target (ASSUMED candidate XGMD gas / shell) | E_kin at 4.4 keV | Motivating-range |H|² (0.90–0.35 as) | τ_c bound at 4 % |
|---|---|---|---|
| Ne K (870.2 eV) | 3530 eV | 0.041–0.221 | **< 38 zs** |
| Kr L3 (1678.4 eV) | 2722 eV | 0.067–0.323 | **< 49 zs** |
| Ar K (3205.9 eV), conservative | 1194 eV | 0.273–0.713 | **< 113 zs** |

Even the conservative argon K-shell case predicts a **29 %** ionization deficit at the motivating-range lower edge (0.35 as), against a 4 % agreement. The Kato upper edge (13.8 keV, Ar K, E_kin = 10.6 keV) would be |H|² = 0.005–0.031, a 97–99 % deficit. I did not verify the target gas species in Kato's own text this session (**UNVERIFIED** gas), so the headline gas-phase bound is the conservative argon value, **τ_c < 113 zs**.

### 9.4 Energy accounting

The same comparison is an energy-conservation test. A cryogenic radiometer substitutes electrical power for radiant power in a cavity absorber chosen to have absorptance near unity (Gerlach 2008; PTB SYRES I, gold/copper cavity to 60 keV). A photodiode or a gas monitor counts ionization. Agreement at the 1–4 % level means that, to that accuracy, absorbed photon energy appears as ionization with the standard yield (W in silicon; γ or σ in a rare gas), not as a dark, non-ionizing channel.

TES and other microcalorimeters were not fetched in enough detail to add a third independent number. In principle they measure the same deposited energy as heat in a small absorber, with a photopeak at the full photon energy. They would corroborate the radiometer side, not the ionization side, and are not required once the photodiode and XGMD comparisons exist.

### 9.5 What this does, and does not, change

- **Loophole: closed.** The coherent, minimum-phase reading cannot hide in a non-photoelectric absorption channel at 1.5–14 keV.
- **Solid-state caveat of §3.4, point 1: weakened, not wholly removed.** The XGMD comparison is gas-phase (rare-gas atoms). It does not depend on solid-state silicon or gold. Universality (A1) is still used if the bound is applied to every atom and shell, but the target is no longer "only solids."
- **Headline coherent bound.** Keep the attenuation bound of §3 (τ_c < 48–69 zs) as the model-independent statement about *total* absorption. The ionization tests close the loophole and, if one takes the 1 % silicon photodiode agreement at 5 keV at face value, tighten the coherent min-phase bound to **τ_c < 21 zs**. The conservative, gas-only ionization bound is **τ_c < 113 zs**, still a factor of three below 0.35 as, and the exclusion holds for any τ_c above these bounds.
- **Surviving branches are unchanged:** a clock-offset lag (attoclock only), a causal all-pass delay, and the contrived two-population kernel (the last of these has p as an amplitude weight, so the delayed tail carries only ~p² of the flux, and an ionization deficit at the percent level still constrains p).
- **Caveats.** (i) The 4 % figure is an end-to-end pulse-energy agreement, including pressure, volume, and cross-section-table systematics, not a dedicated 4 % measurement of σ_PE/σ_theory; a 29–99 % effect still cannot hide there. (ii) Kato's target gas at each energy was not read from the original paper this session. (iii) The 2 % Suzuki–Saito uncertainty is from a secondary citation. (iv) Photodiode bounds assume the standard loss model (escape, oxide, thickness) used to extract W or s.

