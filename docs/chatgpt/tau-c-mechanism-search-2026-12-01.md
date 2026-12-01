# Mechanism search: does anything known *predict* τ_c ≈ 0.35–0.9 as? (PHY-58, 2026-12-01)

**Date** 2026-12-01 (America/Chicago); **revised the same day** after the working-paper sign-convention correction (commit `af3a1fe` and [release_time_bounds](../paper/release_time_bounds.pdf)). Radiation-reaction “right sign for branch (ii)” is reversed: a causal all-pass is a delay, so Abraham–Lorentz (an acausal *advance*) has the wrong sign. The 2a₀/c target attoclock offset is **+0.0495° (a delay) for both branches**. **Script** [`physics/tau_c_mechanisms.py`](physics/tau_c_mechanisms.py) (NumPy only, under 1 s, ALL PASS). **Map** [../ROADMAP.md](../ROADMAP.md). **Builds on** [cross-track-synthesis-2026-12-01.md](cross-track-synthesis-2026-12-01.md) and [all-pass-precision-requirements-2026-12-01.md](all-pass-precision-requirements-2026-12-01.md).

The interval 0.35–0.9 as is a **motivating range** of H₂ ceilings, not a window and not a lower bound on an isotropic τ_c. The only real ceiling on a universal τ_c is the attoclock (10.3 as at 95 %). Mechanism rows “in the range” are not uniquely selected by data; the incoherent/clock-offset branch is allowed anywhere under the attoclock ceiling.

Labels: **DERIVED** (computed by the script), **CITED** (quoted from a source fetched 2026-12-01, §8), **REPO(commit)** (carried from an earlier committed result), **ASSUMED** (a modelling choice), **FITTED** (none here), **UNVERIFIED** (not established). Nothing is tuned. The coincidence grammar in §4 was fixed before the hits were listed, and the Monte Carlo seed is fixed (58).

## 1. Bottom line

1. **No known mechanism predicts a universal τ_c in the motivating range.** Twenty-one candidate rows were evaluated. Two land in the range, and neither is universal:
   - the time-of-arrival resolution limit ħ/E_k, which only lands there for E_k = 0.73–1.88 keV;
   - the photon light-crossing time of a hydrogen atom, 2a₀/c.
   Every universal electron-scale mechanism (Compton time, Zitterbewegung, r_e/c, radiation reaction, Salecker–Wigner) lands **43–56,000× below** the motivating range. Every collapse-model scale (GRW/CSL, Diósi–Penrose) lands **10¹⁹–10⁴² above** it.
2. **Numerology is worthless here.** Among 275 distinct simple combinations n/m·π^q·α^p·t_au, 13 fall in the motivating range. A random interval of the same width catches at least one combination with probability **p ≈ 1.00** (about 9.6 expected per such interval). With a strict "natural" grammar of 20 values, the only hit is 2α·t_au = 2a₀/c = 353.0 zs, 0.9 % above the lower edge, with **p = 0.86**. That is not evidence.
3. **Best surviving candidate: none.** The nearest thing to a sharp target is the coincidence τ* = 2a₀/c = 0.353 as. Equivalently, it puts the all-pass zero at γ* = αm_ec² = ħc/a₀ = 3728.9 eV, inside the required 1463–3761 eV. It is recorded in §5 as a falsifiable **numerological** target, not a prediction. Its physical reading (photon travel across the atom) fails universality and gives zero mean lag for an atom centred on its nucleus.
4. **Two useful structural results (DERIVED):**
   - **Branch (i) need not be incoherent.** A pure-delay factor exp(iEτ/ħ) has unit modulus, is bounded in the upper half-plane (causal), and gives a group delay of exactly +τ at every energy. Branch (i) is therefore observationally the same as a coherent universal time shift. Only an absolute clock sees it.
   - **Radiation reaction has the *wrong* sign for a causal all-pass, and the wrong everything else.** The Abraham–Lorentz response H = 1/(1+iωτ₀) has a UHP pole (acausal pre-acceleration) and a group *advance* tending to τ₀ = 6.27×10⁻²⁴ s. A causal all-pass is a delay (inner function, d arg/dE ≥ 0), so this is the wrong sign for branch (ii). Also |H| < 1, and it is 5.6×10⁴–1.4×10⁵ too small.
5. **The 0.35–0.9 as interval is a motivating range of ceilings, not a measurement, and not a lower bound on isotropic τ_c** (REPO ee733ec). The only real ceiling on a universal τ_c is the attoclock, 10.3 as at 95 %. A mechanism that predicts a value *below* 0.35 as, such as the Compton time, is **not excluded by data**. It is simply far beyond any planned precision: an attoclock would need σ ≈ 0.4 zs, about 500× beyond the 0.213 as spec. "Below the range" in the table means "not a prediction of the motivating range", not "ruled out".

## 2. Constraints every candidate must meet (REPO, unchanged)

- **Universality:** the same τ_c for every atom, shell, and energy (ASSUMED hypothesis A1).
- **Branch form:**
  - (i) an energy-independent lag, seen only by absolute clocks; or
  - (ii) a causal Blaschke all-pass H = (E − iγ)/(E + iγ) with γ = 2ħ/τ_c = 1462.7–3761.2 eV, giving a slow-electron **delay** (τ_g = +2 τ_a/(1+x²); a causal all-pass cannot be an advance).
- **Absorption limits:** any minimum-phase or absorptive kernel needs τ_c < 113 zs (gas) or < 21 zs (Si) (synthesis §9).
- **No vacuum medium:** vacuum-medium and Lorentz-violating readings are excluded by ≥ 10²² (REPO 0eedd10).
- **Margolus–Levitin:** release must be a lag on an already-formed outgoing wave (synthesis §5).

## 3. Mechanism table

τ is the predicted time. "Factor" is the distance to the nearest motivating-range edge. All rows are printed by the script (§2 of its output).

| # | Mechanism | Predicted τ | vs motivating range | Form | Universal? | Verdict | Label |
|---|---|---|---|---|---|---|---|
| 1 | Compton time ħ/m_ec² | 1.288 zs | ×272 below | scale only | yes | No mechanism turns it into a delay. Below the motivating range, and not excluded. | DERIVED |
| 2 | Compton period h/m_ec² | 8.09 zs | ×43 below | scale only | yes | Same as row 1. | DERIVED |
| 3 | Zitterbewegung period πħ/m_ec² (angular frequency 2m_ec²/ħ) | 4.05 zs | ×86 below | oscillation with zero mean | yes (free e⁻) | Gives no net lag; regarded as a single-particle artifact that "disappears in quantum field theory". | CITED + DERIVED |
| 4 | r_e/c (= α³ t_au) | 9.40×10⁻²⁴ s | ×3.7×10⁴ below | scale only | yes | Dead. | DERIVED |
| 5 | Abraham–Lorentz τ₀ = 2r_e/3c | 6.27×10⁻²⁴ s | ×5.6×10⁴ below | **advance**, \|H\| < 1, acausal pole | yes | **Wrong sign** for a causal all-pass (a delay); also acausal and 10⁵ too small. | CITED + DERIVED |
| 6 | Vacuum polarization (Uehling), 10 eV electron | ≲ 0.32 zs | ×1.1×10³ below | potential phase, E-dependent | no (∝ 1/v, Z) | Non-universal and tiny. | ASSUMED estimate |
| 7 | Same, 1 keV electron | ≲ 0.032 zs | ×1.1×10⁴ below | same | no | Changes ×10 between 10 eV and 1 keV. | ASSUMED estimate |
| 8 | QED self-energy / mass renormalization | none new | — | — | — | Its only time scale is ħ/m_ec² × powers of α. That is covered by the coincidence grammar (§4). | ASSUMED (structural) |
| 9 | Salecker–Wigner, electron as its own clock (δt² ≳ ħT/m_ec², δt = T) | 1.288 zs | ×272 below | resolution, not shift | yes | Gives a spread, not a mean lag. With T in the motivating range: 21–34 zs spread. | DERIVED from CITED relation |
| 10 | Ng–van Dam δt ≳ (T t_P²)^{1/3}, T = 1 as | 1.4×10⁻³⁵ s | ×2.5×10¹⁶ below | resolution | yes | Dead. | CITED + DERIVED |
| 11 | Page–Wootters relational time | no scale | — | framework | — | The scale is set by the clock Hamiltonian, which is a free parameter. It predicts nothing. | CITED |
| 12 | Aharonov et al. time-of-arrival limit ħ/E_k, E_k = 10 eV | 65.8 as | ×73 above | resolution, not shift | no (1/E_k) | τ = ħ/E is already excluded by helium (REPO cdd9855). | CITED + DERIVED |
| 13 | Same, E_k = 1 keV | 0.658 as | **in range** | resolution, not shift | no | In the motivating range only for E_k = 0.73–1.88 keV. Not a lag, and not universal. | CITED + DERIVED |
| 14 | GRW/CSL hit time for one electron (f = 10⁻¹⁶ s⁻¹ ÷ 2000) | 2.0×10¹⁹ s | ×2×10³⁷ above | stochastic localization | yes | P(hit within 0.9 as) = 4.5×10⁻³⁸. Also d = 10⁻⁷ m ≫ atom. Dead. | CITED + DERIVED |
| 15 | Diósi–Penrose ħ/E_G, E_G = G m_e²/R, R = ƛ_C | 7.4×10²³ s | ×8×10⁴¹ above | collapse lifetime | yes | Dead. | CITED + DERIVED |
| 16 | Same, R = Planck length (most favourable) | 31 s | ×3×10¹⁹ above | collapse lifetime | yes | Dead even at the extreme. | CITED + DERIVED |
| 17 | Bohmian (and other) tunnelling times | 10 as to a few hundred as (Sainadh's quoted range) | ≥ ×11 above | barrier transit | no (barrier) | Ruled out as "time under the barrier" by the 1.8 as attoclock bound. Douguet–Bartschat's Bohmian mean ionization time → 0 and is system-specific. | CITED |
| 18 | Photon travel across H₂ (R/c, R = 0.74 Å) | 246.8 zs (the measured value is 247 zs) | ×1.4 below | direction-odd (∝ cos β) | no (geometry) | Real and measured. It is standard physics, already in the H₂ data and theory. | CITED + DERIVED |
| 19 | Photon travel across an H atom, 2a₀/c | 353.0 zs | **in range (edge)** | direction-odd; zero centroid lag | no: ⟨r⟩/c = 265 zs (H 1s), 132 zs (He⁺ 1s), 14.7 zs (Ar¹⁷⁺ 1s, hydrogenic) | Non-universal (×18 across shells). For an atom centred on its nucleus the mean birth-time shift is zero by symmetry, so it gives no universal attoclock lag. | DERIVED |
| 20 | Universal electron form factor with a zero at γ (branch ii) | needs structure at ħc/γ = 52–135 pm | — | Blaschke zero | yes | The electron radius is bounded at < 10⁻¹⁸ m (Penning trap suggests 10⁻²²). Excluded by ≥ 5×10⁷. | DERIVED + CITED |
| 21 | Vacuum-medium / Lorentz-violating lag | — | — | — | yes | Excluded by ≥ 10²² (REPO 0eedd10). | REPO |

**Not run, and why.** Decoherence times have no universal number (synthesis §6.3). Wigner, Eisenbud–Smith, Larmor, and Keldysh times are standard quantum mechanics and barrier- or channel-specific (synthesis §6.4). Hopfion knot untying reaches the motivating range only with a hand-chosen r₀ (REPO 20bda62), so it is tunable.

## 4. Coincidence (look-elsewhere) analysis

**Grammar (fixed first).** τ = (n/m)·π^q·α^p·t_au, with:
- p ∈ {−1, …, 3}, which spans α⁻¹t_au up to α³t_au = r_e/c;
- q ∈ {−2, …, 2};
- n, m ∈ {1, …, 4}, giving 11 distinct ratios.

This yields **275 distinct values**.

**Result (DERIVED, seed 58, 200,000 trials).**
- 13 of the values fall in 0.35–0.9 as: 353.0, 369.7, 415.9, 435.5, 529.5, 554.5, 580.7, 612.7, 706.1, 739.4, 816.9, 831.8, and 871.1 zs.
- An interval of the same log-width (×2.57), placed log-uniformly over the grammar's range, contains at least one value with **P = 1.000**. The mean expected count is 9.6.
- **Strict grammar:** α^p t_au × {1, 2, ½, 2π, 1/2π}, with p ∈ {0, …, 3}, gives 20 values. Exactly one lands in the motivating range, 2α t_au = 2a₀/c = 353.0 zs, and **P(≥1 hit) = 0.86**.

**Verdict.** Landing an α-and-atomic-unit combination in the motivating range is what chance predicts. No combination counts as a hit. Two flags:
- The strict hit sits 0.9 % above an edge that is itself a ceiling, not a measurement.
- That ceiling came from an H₂ angle bound, and H₂ angle effects are naturally of order R/c (row 18). The proximity of 2a₀/c to the edge may therefore be partly circular.

## 5. Best surviving candidate and its testable consequence

**None predicts the motivating range.** If a single sharp number is wanted as a target for the attoclock, the least-arbitrary one is the coincidence **τ* = 2a₀/c = 0.3530 as**. It is labelled **COINCIDENCE / UNVERIFIED** and is not a mechanism. Its two readings:
- **Branch (i):** a universal lag (a clock offset relative to the field). It predicts an attoclock offset of **+0.0495°** (a delay) at 7.135 as/° (REPO 0b41390). A 3σ test needs total σ ≤ 0.118 as, slightly tighter than the existing 0.213 as magnitude spec for τ_c ≥ 0.35 as.
- **Branch (ii):** an all-pass zero at γ* = αm_ec² = ħc/a₀ = 3728.9 eV. The photon energy where the reduced wavelength equals a₀ is also where the dipole approximation for hydrogen starts to fail. That is suggestive, but it is a hydrogen-size scale, not a universal one. It also predicts an attoclock offset of **+0.0495°** (a delay — the same sign as branch (i); the earlier −0.0495° figure used the wrong all-pass convention) and keV half-saturation at E = γ*. That keV shape, not the attoclock sign, is what distinguishes (ii) from (i). It is the lower-τ edge of the all-pass curve already in [all-pass-precision-requirements](all-pass-precision-requirements-2026-12-01.md).

A **+0.0495° delay** at the pre-registered value would be interesting for *both* branches (they are no longer distinguished by sign). An *advance* of that size would be the wrong sign for both. A null at σ ≤ 0.118 as would remove the coincidence as a universal attoclock offset; only a keV shape scan can still test branch (ii).

## 6. What this changes

- The core claim keeps its status: **alive, constrained, and now explicitly without a known mechanism.** The ROADMAP's "theoretical weakness: a universal amplitude zero with no mechanism" is confirmed for both branches after a 21-row search.
- Branch (i) is restated: it is equivalent to a causal pure-delay inner factor. "Incoherent" is not required.
- Any future mechanism proposal must clear three bars: give a number without a free scale; be universal across shells (rows 18–19 fail this); and not be electron-structure-based (row 20 fails this).

## 7. Caveats

1. **The motivating range is not a measurement, and nothing bounds isotropic τ_c from below.** "Predicts the range" is a weak target. Mechanisms giving τ ≪ 0.35 as remain allowed but are practically untestable; the clock-offset branch is allowed anywhere under the 10.3 as attoclock ceiling.
2. **Rows 6–7 are order-of-magnitude upper estimates** (coefficient 2α/3π times the transit time across ƛ_C). They are not a QED calculation. The non-universality conclusion does not depend on the coefficient.
3. **Row 17 uses Sainadh's quoted range** for common tunnelling-time definitions ("ten to few hundreds attoseconds"). Individual Bohmian definitions vary. Douguet–Bartschat find a mean ionization time approaching zero.
4. **Rows 19 and 5 (sign remark, revised the same day) are textbook-level derivations.** The literature check that nobody has proposed 2a₀/c or radiation reaction as a universal photoemission time was a few searches, not exhaustive (UNVERIFIED).
5. **The grammar choice affects the p-value.** A narrower grammar raises it (fewer combos, fewer hits); the strict grammar still gives 0.86. No reasonable grammar makes the hit significant.
6. **No anomaly** attributable to a release delay has been seen in any data.

## 8. Inputs fetched 2026-12-01 (quote → source)

| Input | Quote or value | Source |
|---|---|---|
| α | "7.297 352 5643 x 10 -3" | [NIST Value?alph](https://physics.nist.gov/cgi-bin/cuu/Value?alph) |
| t_au | "2.418 884 326 5864 x 10 -17 s" | [NIST Value?aut](https://physics.nist.gov/cgi-bin/cuu/Value?aut) |
| r_e | "2.817 940 3205 x 10 -15 m" | [NIST Value?re](https://physics.nist.gov/cgi-bin/cuu/Value?re) |
| λ_C | "2.426 310 235 38 x 10 -12 m" | [NIST Value?ecomwl](https://physics.nist.gov/cgi-bin/cuu/Value?ecomwl) |
| ħ | "1.054 571 817... x 10 -34 J s"; "6.582 119 569... x 10 -16 eV s" | [NIST hbar](https://physics.nist.gov/cgi-bin/cuu/Value?hbar), [hbarev](https://physics.nist.gov/cgi-bin/cuu/Value?hbarev) |
| m_ec², m_e | "0.510 998 950 69 MeV"; "9.109 383 7139 x 10 -31 kg" | [NIST mec2mev](https://physics.nist.gov/cgi-bin/cuu/Value?mec2mev), [me](https://physics.nist.gov/cgi-bin/cuu/Value?me) |
| a₀, c | "5.291 772 105 44 x 10 -11 m"; "299 792 458 m s -1" | [NIST bohrrada0](https://physics.nist.gov/cgi-bin/cuu/Value?bohrrada0), [c](https://physics.nist.gov/cgi-bin/cuu/Value?c) |
| G, t_P, l_P | "6.674 30 x 10 -11"; "5.391 247 x 10 -44 s"; "1.616 255 x 10 -35 m" | [NIST bg](https://physics.nist.gov/cgi-bin/cuu/Value?bg), [plkt](https://physics.nist.gov/cgi-bin/cuu/Value?plkt), [plkl](https://physics.nist.gov/cgi-bin/cuu/Value?plkl) |
| Zitterbewegung | "with an angular frequency of 2 mc²/ℏ"; "an oscillation term with an amplitude equal to the reduced Compton wavelength"; "often interpreted as an artifact … and disappears in quantum field theory" | [Wikipedia, Zitterbewegung](https://en.wikipedia.org/wiki/Zitterbewegung) |
| Abraham–Lorentz | "signals from an interval approximately t₀ into the future affect the acceleration in the present. For an electron, this time is approximately 10⁻²⁴ sec"; "pre-acceleration solutions" | [Wikipedia, Abraham–Lorentz force](https://en.wikipedia.org/wiki/Abraham%E2%80%93Lorentz_force) |
| Uehling range | "for r ≫ 1/m_e … e^{−2 m_e r}"; "the Uehling potential differs from zero only for very short atomic distances r ≤ Λ_e" | [Wikipedia, Uehling potential](https://en.wikipedia.org/wiki/Uehling_potential); Frolov & Wardlaw, [arXiv:1110.3433](https://arxiv.org/abs/1110.3433) |
| GRW parameters | "f = 10⁻¹⁶ s⁻¹, d = 10⁻⁵ cm"; "electrons would suffer hittings with a frequency reduced by about 2000 times" | [SEP, Collapse Theories (rev. 30 Sep 2025)](https://plato.stanford.edu/entries/qm-collapse/) |
| Diósi–Penrose | "collapses … with the characteristic time ℏ/E_Δ where E_Δ is the gravitational self-energy excess"; "times an unspecified numeric constant" | Diósi, [arXiv:2111.04604](https://arxiv.org/abs/2111.04604) |
| Page–Wootters | "the observed dynamic evolution of a system can be described entirely in terms of stationary observables as a dependence upon internal clock readings" | Page & Wootters, [PRD 27, 2885 (1983)](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.27.2885) |
| Time of arrival | "for a free particle it cannot be measured more accurately then Δt_A ∼ 1/E_k" | Aharonov et al., [arXiv:quant-ph/9709031](https://arxiv.org/abs/quant-ph/9709031) |
| Ng–van Dam | "δt ≳ (t t_P²)^{1/3}" | Ng & van Dam, [arXiv:gr-qc/9906003](https://arxiv.org/abs/gr-qc/9906003) |
| Salecker–Wigner | "δl² ≳ ħl/(mc)" | same |
| Tunnelling times incl. Bohmian | "maximum possible tunnelling time delay of 1.8 attoseconds … substantially less than … Keldysh time, Büttiker-Landauer time, Eisenbud-Wigner time, Pollack-Miller time, Larmor time, Bohmian time) which are all in the ten to few hundreds attoseconds range" | Sainadh et al., [arXiv:1707.05445](https://arxiv.org/abs/1707.05445) |
| Bohmian ionization | "Bohmian Mechanics also provides a natural definition of mean tunneling time and exit position, taking account of the time dependence of the barrier" | Douguet & Bartschat, [arXiv:1712.07100](https://arxiv.org/abs/1712.07100) |
| H₂ birth time | "the birth time depends on the travel time of the photon across the molecule, which is 247 zeptoseconds … for the average bond length"; the summary gives "0.74 Å" | Grundmann et al., [Science 370, 339 (2020)](https://www.science.org/doi/10.1126/science.abb9318), [author PDF](https://www.atom.uni-frankfurt.de/publications/files/Grundmann_Science_2020.pdf) |
| Electron radius | "the upper limit of the particle's radius to be 10⁻²² m"; "The upper bound of the electron radius of 10⁻¹⁸ m" | [Wikipedia, Electron](https://en.wikipedia.org/wiki/Electron) |

The 0.74 Å bond length comes from a search-result summary of the paper, not a direct quote. The script's check that 0.74 Å/c reproduces the quoted 247 zs to within 1 % confirms it. The motivating range, the attoclock conversion of 7.135 as/°, the 113/21 zs bounds, the helium exclusion of ħ/E, and the 10²² vacuum exclusion are repository results (commits cited).
