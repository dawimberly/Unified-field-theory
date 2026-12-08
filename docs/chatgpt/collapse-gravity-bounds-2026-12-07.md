# PHY-121: does "wave-function collapse causes gravity" survive the gravity-related-collapse bounds? (2026-12-07, PRELIMINARY)

> **UPDATE (Heating check, below): the verdict in §5 is superseded. Final verdict: FAIL.** §4's claim that a keV cutoff mostly evades XENONnT was an arithmetic error of mine (the bound scales as the cube root of the signal). Details in the 'Heating check' section at the end.

Run under [METHODS.md](METHODS.md). Papers plus arithmetic, no simulation. Every number is from a source fetched this session (URLs below) or is arithmetic on such numbers. Labels: CITED, DERIVED, ASSUMED, UNVERIFIED.

## 1. Dan's claim, as found in the repo
Source: [collapse-sources-gravity-2026-12-04.md](collapse-sources-gravity-2026-12-04.md) (Dec 4–5 write-up) and the related list item there.
- **Claim (ASSUMED, Dan's hypothesis):** gravity is not a permanent property of mass. A spread-out wave does not pull. The pull switches on where and when the thing localizes ("lock" = collapse, a knot forming). Release is the knot opening back into a wave, over a finite time with hysteresis.
- **Related item:** lock/release may be a switch between two vacuum phases, tied to the **release delay τ_c**. The τ_c material in the repo (README core claim) gives a motivated range of τ_c ≈ 0.35–0.9 as and an attoclock ceiling of 10.3 as. Causality excludes the coherent minimum-phase reading above about 21–113 zs (CITED, repo README).
- **Quantitative content: none.** The notes give no collapse rate, length scale, energy release, heating or radiation. The only number that can be attached is τ_c, and only through the Dec 4 pointer that "τ_c would set the time scale over which the source appears or fades" (UNVERIFIED there).

## 2. Pre-registered mapping and criterion (written before the comparison in §4)
**Mapping M1 (the idea as stated).** "Collapse sources gravity" is the Tilloy–Diósi model ([1509.08705](https://arxiv.org/abs/1509.08705)). Its principle of least decoherence ([1706.01856](https://arxiv.org/abs/1706.01856)) fixes the kernel, and "the resulting model is found to coincide with the old proposal of Penrose and [Diósi]", up to one short-distance regularisation scale R0 (CITED abstract). So M1 = the Markovian (white-noise) Diósi–Penrose (DP) master equation with one free length R0. Dan supplies no R0, so the only parameter-free choice is Penrose's: R0 = the nuclear mass-density spread, ≈ 5×10⁻¹² m for Ge (CITED, [2610.35608](https://arxiv.org/abs/2610.35608)).

**Mapping M2 (adds his release delay; one ASSUMED identification).** The release delay is the **correlation time of the collapse noise**. The noise is then coloured, white up to ω_c ≈ 1/τ_c and suppressed above, with Penrose's parameter-free R0. Nothing else is added.

**Criterion:**
- **PASS:** M1 with no free parameter lies outside every excluded region.
- **FAIL:** M1 survives only with R0 chosen above the bounds (a parameter set to escape), and M2 gives no distinct, testable, not-yet-excluded number.
- **NEW AVENUE:** M2 gives a specific prediction that differs from Markovian DP, is not already excluded, and has a named experiment that decides it.

(Honest note: I knew the size of the radiation bounds and had worked out ħ/τ_c before writing this section. The mapping was chosen as the single most direct reading of the Dec 4 pointer, not to hit a result.)

## 3. Bounds and status (CITED)
| Source | What | Bound / statement |
|---|---|---|
| Penrose (via Gran Sasso paper, [2111.13490](https://arxiv.org/abs/2111.13490) Eqs. 1–2) | DP lifetime | τ_DP = ħ/ΔE_DP, with ΔE_DP the gravitational self-energy of the branch difference |
| Donadi et al., Gran Sasso Ge, Nature Phys. 2021, [2111.13490](https://arxiv.org/abs/2111.13490) Eq. 6 | spontaneous radiation, 1–3.8 MeV, white noise | R0 > 0.54×10⁻¹⁰ m (95%). "Rules out the natural parameter-free version" |
| Arnquist et al., Majorana, PRL 2022, [2202.01343](https://arxiv.org/abs/2202.01343) | same, 19–100 keV | R_DP > 2.54×10⁻¹⁰ m as printed. Corrected by a 2023 erratum to ≈8.7×10⁻¹¹ m (CITED via [2610.35608](https://arxiv.org/abs/2610.35608)) |
| XENONnT, PRL 136, 120201 (2026), [2506.05507](https://arxiv.org/abs/2506.05507) | X-rays 1–140 keV, Markovian DP | **R0 > 4.9×10⁻¹⁰ m (90%), 4.5×10⁻¹⁰ m (95%)**, world-leading |
| Review, Quantum Rep. 2026, [2610.35608](https://arxiv.org/abs/2610.35608) (open-access preprint) | scope | These bounds constrain the **Markovian white-noise** DP dynamics. They do not constrain "Penrose's lifetime criterion independently of a dynamics", nor "all colored-noise, dissipative, or otherwise modified" versions |
| Vinante & Ulbricht, [2109.14980](https://arxiv.org/abs/2109.14980) | spontaneous heating | Parameter-free DP is "close to be ruled out" by ultralow-T heat-leak data, "conclusive exclusion likely within reach". The X-ray exclusion "relies on … white up to x-ray frequencies" |
| Di Bartolomeo & Carlesso, NJP 26, 043006 (2024), [open access](https://iopscience.iop.org/article/10.1088/1367-2630/ad3842/pdf) | dissipative DP, levitated optomechanics | excludes collapse temperatures below 10⁻¹³ K (R0 < 10⁻⁶ m) and 6×10⁻¹² K (R0 < 10⁻⁸ m) |
| Bahrami, Smirne, Bassi, [1408.6460](https://arxiv.org/abs/1408.6460) | DP energy problem | With R0 at the nucleon Compton length, DP heats unrealistically. You either pick a large, arbitrary R0 or add dissipation |
| Preprint [2604.21705](https://arxiv.org/abs/2604.21705) | coloured-noise DP | With a coloured spectrum, the XENONnT-based bound weakens to R0 ≳ 10⁻¹⁴ m (UNVERIFIED, preprint, search excerpt only) |
| Tilloy & Diósi [1509.08705](https://arxiv.org/abs/1509.08705), [1706.01856](https://arxiv.org/abs/1706.01856) | collapse → Newtonian gravity | Least-decoherence version = DP, so it inherits every DP bound above. A relativistic version "does not yet exist" (Dec 4 note) |
| Bose et al. [1707.06050](https://arxiv.org/abs/1707.06050); Marletto & Vedral [1707.06036](https://arxiv.org/abs/1707.06036) | entanglement witness | Gravity-mediated entanglement between two masses is "sufficient evidence of quantum effects in gravity". A classical, collapse-sourced field cannot entangle them |

Penrose's own reply to the radiation tests was not fetched. The 2026 review's reading (his lifetime criterion is untouched) is what I cite (UNVERIFIED as his words).

## 4. Comparison (DERIVED; ħ and eV from [NIST](https://physics.nist.gov/cgi-bin/cuu/Value?hbar))
**M1:** Penrose's R0 ≈ 5×10⁻¹² m is below every bound: 10.8× below Gran Sasso, 17× below Majorana (erratum value), **90× below XENONnT**. M1 survives only if R0 is raised to ≥ 4.5×10⁻¹⁰ m, i.e. a free parameter set to escape. **M1 = FAIL.**

**M2:** cutoff energy ħ/τ_c:

| τ_c | ħ/τ_c |
|---|---|
| 21 zs | 31 keV |
| 113 zs | 5.8 keV |
| 0.35 as | 1.9 keV |
| 0.9 as | 0.73 keV |
| 10.3 as (attoclock ceiling) | 64 eV |

Spontaneous radiation at photon energy E needs noise power at ω = E/ħ (that's why the review and Vinante–Ulbricht say the X-ray bounds assume white noise up to X-ray frequencies). So for the repo's motivated τ_c, the noise is cut off at about 0.7–1.9 keV. That removes the entire Ge MeV window (Gran Sasso, Majorana) and all but the lowest edge of XENONnT's 1–140 keV window (ASSUMED sharp cutoff; the details of the cutoff shape are UNVERIFIED). Heating of matter comes from noise at phonon frequencies (about 10¹³ s⁻¹, far below 1/τ_c ≈ 10¹⁸ s⁻¹), so it stays at the full parameter-free DP rate (ASSUMED standard).

**So M2 predicts:** no spontaneous X-rays above about 2 keV, **plus** spontaneous heating at exactly the parameter-free DP level. That differs from Markovian DP (which predicts both), the X-ray experiments don't exclude it, and heating is not yet conclusive (Vinante–Ulbricht: "close to"). For the shorter τ_c survivors (21–113 zs, cutoff 6–31 keV) the cutoff lands inside the XENONnT window, so XENONnT's spectrum shape could test it directly (UNVERIFIED; needs their spectral likelihood).

## 5. Verdict: NEW AVENUE (narrow, PRELIMINARY)
**Plain English.** As written, "collapse causes gravity" is the Tilloy–Diósi / Diósi–Penrose model. Its only parameter-free version is excluded by about 90× by the X-ray searches, so the bare idea fails. It survives only through Dan's release delay. If the release delay is the memory time of the collapse noise, the X-ray tests stop applying, and the idea makes one sharp, parameter-free prediction: ordinary matter heats spontaneously at the Diósi–Penrose rate, while emitting no X-rays above about 2 keV.

**Caveats.** The identification "release delay = noise correlation time" is ASSUMED (one step, not derived). τ_c itself is not established. Post-2021 heating bounds were not checked this session (UNVERIFIED). If any already exclude parameter-free DP heating, this becomes FAIL.

**Deciding experiment.** An ultralow-temperature heat-leak (spontaneous heating) measurement at the parameter-free DP level, the one Vinante & Ulbricht say is "within reach with existing technology". No excess heat means FAIL; heat at the DP level with no keV X-rays would support it. Separately, a Bose–Marletto–Vedral entanglement test kills any collapse-sourced gravity, M1 or M2, if gravity-mediated entanglement is seen.

**What Dan's idea must still supply:** the noise spectrum shape near 1/τ_c, and a reason (not a choice) why τ_c is the correlation time.

---

## Heating check (appended 2026-12-07, ~9:15 PM CT, PRELIMINARY)

Question: do published heating / heat-leak / force-noise bounds after 2021 already exclude the parameter-free DP heating that M2 predicts, and is M2's cutoff consistent? Criterion unchanged from §2. **Result: the heating bounds do not exclude it (it sits at the limit), but re-checking the X-ray side shows M2 is already excluded by XENONnT. Final verdict FAIL.**

### A. Predicted rate (DERIVED)
Penrose's R0 = nuclear zero-point spread, 4.3 pm in copper (Debye–Waller B = 0.146×10⁻²⁰ m², CITED, Vinante & Ulbricht [2109.14980](https://arxiv.org/abs/2109.14980)). DP heating per unit mass is dE/dt/m = Għ/(4√π R0³) (their Eq. 1, CITED; G, ħ from NIST CODATA as in §4). That gives **12.5 pW/kg** at R0 = 4.3 pm (their quoted 12 pW/kg). A noise cutoff far above phonon frequencies (M2) leaves this unchanged (ASSUMED, standard in the non-white-noise literature as summarised by Im, below).

### B. Bound table
| Bound | Band probed | Limit | vs 12.5 pW/kg at R0 = 4.3 pm | Applies under M2 (band < cutoff ≈ 10¹⁸ s⁻¹)? |
|---|---|---|---|---|
| Cryogenic Cu heat leak, nuclear-demagnetisation stage (Gloos et al.; analysis in [2109.14980](https://arxiv.org/abs/2109.14980) and review [2203.04231](https://arxiv.org/abs/2203.04231)) | phonons, ~THz (period ~10⁻¹² s) | unexplained ≈ 10 pW/kg (≈ 15 pW/kg before subtracting muon/radioactivity). R0 ≳ 4.6×10⁻¹² m. Authors: "barely observable", exclusion "will likely require an improvement … by at least one order of magnitude" | predicted/limit = 1.25 (0.83 against 15 pW/kg). **Not excluded**, and not decisive either way | yes |
| Phonon-unit variant, Im 2026 (Zenodo [10.5281/zenodo.23272334](https://doi.org/10.5281/zenodo.23272334), CC-BY, **not peer-reviewed**) | same | predicts ≈ 9.4 pW/kg Cu (8.0 at R0 = 4.3 pm), "just below" the ~10 (15) pW/kg limit. Allowed only if the window cutoff Ω ≲ 0.34–0.43 ω_Debye (Lorentzian) | consistent with the DP rate | yes, but its cutoff is at meV, not keV |
| Neptune heat flow (via 2109.14980 and 2203.04231) | thermal | 20 pW/kg → R0 ≳ 3.7×10⁻¹² m | R0 = 4.3 pm is above it. Neptune's interior is ~5×10³ K, so the thermal spread there is larger anyway | yes |
| Coldest neutron stars (Tilloy–Stacey, via 2109.14980) | thermal | ≈ 100 nW/kg → R0 ≳ 10⁻¹³ m | far weaker | yes |
| LISA Pathfinder force noise (via 2109.14980) | mHz | R0 > 8.2×10⁻¹⁴ m | far weaker | yes |
| Cantilever / levitated optomechanics, non-dissipative DP (review 2203.04231 Fig. 3) | kHz–MHz | no DP bound above ~10⁻¹⁴ m is visible there (UNVERIFIED, read from the figure caption only) | far weaker | yes |
| Dissipative DP, levitated optomechanics, [Di Bartolomeo & Carlesso, NJP 2024](https://iopscience.iop.org/article/10.1088/1367-2630/ad3842/pdf) | kHz | collapse temperature < 10⁻¹³ K (R0 < 10⁻⁶ m) excluded | does not apply: M2 is not the dissipative model | n/a |
| Later thermodynamic papers ([2502.03173](https://arxiv.org/abs/2502.03173), [2606.06259](https://arxiv.org/abs/2606.06259), 2025–26) | theory | titles and listing only. No new heat-leak bound was found | none | n/a |

I found **no** post-2021 measurement that excludes parameter-free DP heating at phonon frequencies. The best number is still the 2021 Cu heat-leak estimate, at about 1× the prediction. Quantitatively, an experiment must reach about 1 pW/kg unexplained heat leak (10× better, per the authors) to exclude it.

### C. M2 is already excluded on the X-ray side (correction of my §4)
- **Why I was wrong.** §4 said a cutoff at ħ/τ_c ≈ 0.7–1.9 keV removes "all but the lowest edge" of XENONnT's window. But the rate scales as R0⁻³, so the bound scales as the **cube root** of the surviving signal. Cutting 90% of the signal only weakens the R0 bound by about 2×.
- **Arithmetic (DERIVED, ASSUMED weighting).** Non-Markovian rate dΓ/dE → (white rate)·f(E/ħ), with f = 1/(1+(E/E_c)²), E_c = ħ/τ_c (the form used by the 2604.21705 preprint, Eq. C5, and by Im). Weighting 1–140 keV equally per ln E and taking XENONnT's white limit R0 > 4.5×10⁻¹⁰ m (95%, [2506.05507](https://arxiv.org/abs/2506.05507)):

| τ_c | E_c | surviving signal | R0 bound | × above Penrose's 4.3 pm |
|---|---|---|---|---|
| 21 zs | 31 keV | 0.69 | ≈ 4.0×10⁻¹⁰ m | ≈ 93 |
| 113 zs | 5.8 keV | 0.36 | ≈ 3.2×10⁻¹⁰ m | ≈ 74 |
| 0.35 as | 1.9 keV | 0.15 | ≈ 2.4×10⁻¹⁰ m | ≈ 56 |
| 0.9 as | 0.73 keV | 0.043 | ≈ 1.6×10⁻¹⁰ m | ≈ 37 |
| 10.3 as (attoclock ceiling) | 64 eV | 4×10⁻⁴ | ≈ 3.4×10⁻¹¹ m | ≈ 8 |

- **Check of the method.** The same scaling with E_c = 6.5×10⁻⁴ eV (their Ω ~ 10¹² Hz) gives R0 ≳ 1.6×10⁻¹⁴ m, matching the "R0 ≳ 10⁻¹⁴ m" that [2604.21705](https://arxiv.org/abs/2604.21705) (App. C) states for a coloured spectrum. I verified that statement in the source. It is a preprint (April 2026), and it applies the CSL formula to DP "similarly", which is an assumption.
- **What cutoff would pass.** Penrose's R0 passes XENONnT only if E_c ≲ 3 eV, i.e. a correlation time **τ ≳ 0.22 fs (220 as)**, about 20× above the attoclock ceiling of 10.3 as and 250–600× above the 0.35–0.9 as motivated range. The cutoff cannot be the release delay τ_c in the repo's range.
- **Screening does not rescue it.** Im's analysis ([Zenodo](https://doi.org/10.5281/zenodo.23272334), reanalysis of public XENONnT data) shows electron–nucleus cancellation weakens the white bound only to ≈ 0.9 nm (from ≈ 4 nm unscreened). The cancellation applies when R0 exceeds the atomic size, and does not apply at 4 pm. Either way the bound is ≫ 4.3 pm. (Not peer-reviewed.)
- **Consistency of the cutoff (UNVERIFIED, my arithmetic by analogy).** Im argues that for a point nucleus a frequency window sets the effective smoothing length by itself (≈ the zero-point displacement at the window frequency). By analogy a window at 1/τ_c gives √(ħτ_c/2m) ≈ 1.3–2×10⁻¹⁴ m for Cu at τ_c = 0.35–0.9 as. The heating would then be about 10⁷ times the 12.5 pW/kg quoted above, which Neptune alone (20 pW/kg) would exclude. This is a warning, not a result: it rests on one unreviewed preprint's framework.
- Coloured and dissipative DP are discussed in the literature (Carlesso–Ferialdi–Bassi 2018 and Toroš–Gasbarri–Bassi, cited in 2604.21705; the 2026 review [2610.35608](https://arxiv.org/abs/2610.35608) says the bounds do not cover them), so a cutoff is not inconsistent in itself. The issue is only its location.

### D. Verdict (final)
**FAIL.** Under the pre-registered criterion, M2 (release delay = noise correlation time, Penrose R0) is excluded by XENONnT by about 40–90×. My earlier NEW AVENUE rested on a wrong estimate. Heating bounds alone would not have flipped it (the Cu heat-leak limit sits at 1.25× the prediction, undecided).

**One or two lines on direction.** This closes the door for a cutoff tied to the repo's τ_c (attosecond scale). A parameter-free DP with a meV (phonon-scale) window, as in Im's unreviewed phonon-unit variant, passes both X-rays and heat leak and makes a testable prediction (W/Al heat-leak ratio ≈ 8.5–17, with the Cu level at the current limit). That is someone else's model, and nothing in Dan's idea selects it.

**Deciding experiment, if anyone wants the surviving corner:** unexplained heat leak at ≲ 1 pW/kg in a deep-underground, ultralow-temperature copper stage (10× better than the current ~10 pW/kg estimate), plus the tungsten vs aluminium heat-leak ratio. For any collapse-sourced gravity, a Bose–Marletto–Vedral entanglement test stays the cleanest discriminator.

Labels: CITED (all limits, formulas, quoted values with links), DERIVED (rates, ratios, the cube-root scaling table), ASSUMED (equal ln E weighting, Lorentzian window, DP/CSL analogy), UNVERIFIED (optomechanics figure reading, Im preprint claims, zero-point-length argument). PRELIMINARY.
