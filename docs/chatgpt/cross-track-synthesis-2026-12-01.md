# Cross-track interrelation map and synthesis (PHY-56, 2026-12-01)

**Date** 2026-12-01 (America/Chicago). **Script** [`physics/cross_track_synthesis.py`](physics/cross_track_synthesis.py): NumPy only, about 1 s, ALL PASS. **Map** [../ROADMAP.md](../ROADMAP.md).

**Goal (Dan).** Find proven or strong established results that have not been applied together in this particular way, where combining them makes progress on the **core claim**: a universal finite release time τ_c, with the window 0.35–0.9 as.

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
   - **It excludes the reading of the core claim that the keV proposal relied on** (coherent, minimum-phase exponential release). In that reading the whole window would suppress keV photoabsorption by 74–99 %. The data agree with theory to about 5 %, which gives **τ_c < 48 zs** (5 % tolerance) or **< 69 zs** (10 %).
   - **Three readings survive:**
     - an **incoherent** universal lag, visible only to absolute clocks (the attoclock);
     - an **all-pass** coherent reading, with a modified keV signature;
     - a contrived **two-population** kernel.
3. **The quantum speed limit (Margolus–Levitin)** shows that a 0.35–0.9 as process cannot be a complete bound→free orthogonalisation unless the mean energy above the ground state is ≥ 1.15–2.95 keV. That includes the 800 eV H₂ data that motivated the window, where τ_ML ≥ 1.29 as. "Release" must therefore be a lag of an already-formed outgoing wave, not the particle→wave transition itself.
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
| C–K | **No rigid link (tunable)** | Untying hits the window only with r₀ ≈ 2–3×10⁻²¹ m chosen by hand (REPO 20bda62). Untie:retie 9.6:1 is a qualitative hysteresis analogue. With electron parameters, the reconnection time is (a.u. of time)/2π = 3.85 as, and the window needs δ/(A·a₀) = 0.30–0.48, an O(1) choice (§5.1). **Coincidence.** |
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
| **Coherent, positive kernel on the amplitude** (minimum-phase) | yes | suppression 1/(1+x²), x = Eτ_c/ħ | **excluded for the window** (below) |
| **Incoherent** (a random time shift of each electron, i.e. a rate-level convolution) | **no**: the delay is τ_c at all E, so S(E) = 0 | none | **alive**; visible only to absolute clocks |
| **Coherent all-pass**, H = (1−ix)/(1+ix) | yes, group delay 2τ_a/(1+x²) | none, since \|H\| = 1 | **alive**. The impulse response is −δ(t) + (2/τ_a)e^{−t/τ_a}, so it is no longer a positive "release-time density". Physically it needs a universal complex zero of the amplitude (ASSUMED, with no mechanism). |
| **Two-population** (prompt fraction 1−p plus an exponential tail) | small | ≈ 2p deficit | **alive but contrived** (§3.4) |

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

The window starts at 350 zs, so the coherent minimum-phase reading is **excluded by a factor of 5–40 in τ_c**.

**Beyond the exponential.**
- **Any normalized positive kernel on the amplitude:** to leading order, 1 − |H|² ≈ (ωσ_t)². The release-time *spread* must therefore satisfy σ_t ≲ 47 zs (5 %) or 66 zs (10 %).
- **Gamma-kernel family** (shape k = 0.02–500, scanned), with the Si 5 keV and He 0–95 eV constraints (3 % tolerance): the maximum allowed keV signature is S(5 keV) = tg(10 eV) − tg(5 keV) ≤ **13.5 zs** (5 %) or **56 zs** (10 %). The proposal's window signature is **307–881 zs**. (The scan optimum is at the k = 0.02 edge, i.e. heavy-tailed kernels.)
- **Prompt + exponential mixture:** S_max = **264 zs** (p = 1.6 %, τ = 28 as, mean 451 zs) with the He tolerance at 3 %. It is **175 zs** at 2 % and **389 zs** at 5 %. So the two-population loophole can reach the window's lower edge only if He absolute cross sections are allowed to be off by about 5 %, and only by changing the hypothesis to "≈ 2 % of electrons lag by ≈ 28 as".

### 3.4 Novelty, rigidity, caveats

- **Novelty (UNVERIFIED, search-limited).** The Hilbert/Kramers–Kronig relation is established, but published applications are to resonances: Fano, shape, Cooper minima, confinement (Kheifets 2025; arXiv:2301.03697). A search for any use against a hypothesized universal release kernel, or for "finite release time ⇒ cross-section suppression", found nothing.
- **Rigidity.** For the repo's exponential kernel it has zero free parameters. The only assumptions are the ones already in the proposal: A1 universality, A2 amplitude-level kernel, A4 kinetic energy.
- **Caveats.**
  1. Si and Au are solids. Universality (A1) is what makes them legitimate targets. A model in which τ_c is atom-specific would escape this test, and the universal claim with it.
  2. Attenuation counts photons removed. If the missing |H|² flux went into some non-photoelectric absorption channel, attenuation would be unchanged, but the photoelectron and ion yield per absorbed photon would drop by the same 74–99 %. Yield data at keV were not fetched (**UNVERIFIED** loophole).
  3. The theory-vs-experiment 5–10 % spread in Si is itself unresolved. That is why both tolerances are reported.
  4. If ω were set by photon energy instead of kinetic energy, the suppression would be stronger.

## 4. Ranked combination #2: the all-pass branch gives a corrected keV prediction

If the claim is kept as a coherent, energy-dependent delay, causality forces |H| = 1 (all-pass). Matching the low-energy delay 2τ_a to τ_c (τ_a = τ_c/2) gives a rigid new shape (DERIVED):

| τ_c | τ_a | E_1/2 = 2ħ/τ_c | S(1.5 keV) | S(5 keV) |
|---|---|---|---|---|
| 0.35 as | 175 zs | 3761 eV | 48 zs | 224 zs |
| 0.90 as | 450 zs | 1463 eV | 461 zs | 829 zs |

The **half-saturation energy doubles** compared with the excluded reading (ħ/τ_c → 2ħ/τ_c). The low-energy rise is ∝ E²τ_c³/4 instead of E²τ_c³.
- **Testability:** the same LCLS-class same-pulse scheme as c9c509f. A 3σ detection at the lower edge needs σ(S) ≈ 75 zs at 5 keV, a gap of about ×130 relative to the demonstrated ~10 as.
- **Novelty:** follows from #1.
- **Rigidity:** zero parameters beyond τ_c.
- **Weakness:** there is no mechanism for a universal amplitude zero, and the "release density" picture is lost.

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

A window value can be a *complete* bound→free orthogonalisation time only if ⟨E − E₀⟩ ≥ **1149–2954 eV**. For every slow line (10–100 eV), and for the 800 eV H₂ experiment that set the window, τ_c is *shorter* than the speed limit.
- **Consequence.** The "particle-to-wave release" cannot be the quantum transition itself. It can only be an extra lag applied to an outgoing wave that has already formed. This is consistent with the incoherent and all-pass branches of #1, and it removes the literal "the electron becomes a wave over τ_c" picture.
- **Novelty:** partial. QSLs have been discussed for attosecond response (Zheltikov, Phys. Usp. 2020, "dictating a speed limit"), but not against a universal release time.
- **Testability:** none directly; this is a consistency constraint.
- **Rigidity:** full.
- **Caveat.** In perturbative photoionization only a small fraction of the state is ionized. The ML bound applies to full orthogonality, and partial-fidelity versions are weaker. So this constrains the *interpretation*, not the numbers.

### Ranking (novelty × testability × rigidity, each 1–3)

| # | Combination | N | T | R | Score | Key output |
|---|---|---|---|---|---|---|
| 1 | Causality/Hilbert × release kernel × XERT absolute attenuation | 2 | 3 (already tested) | 3 | **18** | Coherent minimum-phase reading excluded: τ_c < 48–69 zs. Generic positive kernels: S(5 keV) ≤ 14–56 zs (264 zs for a contrived mixture). |
| 2 | All-pass corollary → corrected keV signature | 2 | 1 (needs ~×130) | 3 | **6** | E_1/2 = 2ħ/τ_c = 1.46–3.76 keV; S(5 keV) = 224–829 zs |
| 3 | Margolus–Levitin × universality | 1 | 1 | 3 | **3** | τ_c cannot be a bound→free time below 1.15–2.95 keV |
| — | (not novel) Incoherent branch × absolute attoclock | 1 | 2 | 3 | 6 | Unchanged PHY-52 spec: σ ≤ 0.213 as. This is the **cheapest real test** of every surviving branch. |

## 6. Candidates checked and rejected (dead ends)

### 6.1 Vortex/knot reconnection asymmetry + hysteresis (Kleckner–Irvine, Villois–Proment–Krstulovic)

- **CITED** (Villois et al., PRL 125, 164501 (2020)): "reconnecting vortices tend to separate faster than they approach"; δ(t) = A^±(Γ|t − t_r|)^{1/2}; the matching theory "cannot determine the exact value of the reconnecting angle and thus, the one of A+/A−."
- **DERIVED.** With Γ = h/m_e and δ = a₀, t = m_e a₀²/h = (atomic unit of time)/2π = **3.85 as**. The window needs δ/(A a₀) = 0.30–0.48. This is dimensional analysis: any electron-mass process at the Bohr scale gives an atomic time.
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
- Sainadh's 1.8 as limit is the authors' own and is tighter than the repo's conservative 10.3 as, which includes a 10 % intensity systematic (REPO ee733ec). Both lie above the window, so the window is untested by them.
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
| e = 1.602176634×10⁻¹⁹ C | "1.602 176 634 x 10 -19 C (exact)" | NIST Value?e |

## 8. What changes in the repo

- [release-delay-experiment-proposal.md](release-delay-experiment-proposal.md) gets a banner: its Table A is the excluded coherent minimum-phase reading. The all-pass replacement is §4 here.
- [precision-requirements-2026-11-30.md](precision-requirements-2026-11-30.md): the attoclock spec stands for every surviving branch, because the low-energy absolute delay is τ_c in all of them. The keV-streaking spec should be redone for the all-pass shape. At the lower edge that needs about 75 zs at 5 keV (3σ).
- **Next real tests**, in order of cost:
  1. the attoclock at the PHY-52 spec (all branches);
  2. keV photoelectron yield per absorbed photon, to close caveat 2 of §3.4 (literature search, cheap);
  3. Frankfurt event-level H₂ data (PHY-37);
  4. LCLS-II-HE keV streaking for the all-pass shape.
