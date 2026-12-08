# PHY-121: does "wave-function collapse causes gravity" survive the gravity-related-collapse bounds? (2026-12-07, PRELIMINARY)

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
