# Published-data tests for a finite photoemission release delay

**Date** 2026-11-30 (America/Chicago). **Script** [`physics/published_data_tests.py`](physics/published_data_tests.py) (NumPy only, under 1 s, ALL PASS). **Update (same day, 23:xx CT):** after an open-data search, Fig. 3 of the attoclock paper was **vector-extracted** from the accepted manuscript (exact plotted values, superseding the pixel read), a 10 % intensity-scale systematic from the first author's thesis was added, and a new test T5 compares the H₂ angle slope with the correlated TDSE curve published in Grundmann's thesis. See [Open-data search](#open-data-search-update). **Builds on** [chronon-release-time-link.md](chronon-release-time-link.md) (cdd9855) and [release-delay-experiment-proposal.md](release-delay-experiment-proposal.md) (c9c509f).

**Framing (hypothesis-neutral).** The question is whether *published* data show an angle-dependent or universal finite release delay beyond standard quantum theory. The window τ_c ≈ 425 zs – 0.9 as is the range of the repo's H₂ ceilings (`STAGE52_grundmann_504_audit.md` l.54; `do-si-do-deep-dive.md` l.31), not a measured value. Do-si-do is one candidate source of such a delay, not the premise.

Labels: **DERIVED** follows from stated inputs via the script. **ASSUMED** is a modelling choice. **CITED** is quoted from a source fetched on 2026-11-30 with its location. **VECTOR** is read exactly from the vector paths of a published figure (scripts `physics/extract_*_vector.py`, `physics/extract_grundmann_thesis_fig12.py`; CSVs in `physics/data/`). **FITTED** is a fit to such data. **UNVERIFIED** is not established. Every prediction below was written into the script before the comparison step, with no tuned parameters.

## Verdict

| Test | Observable | Prediction for the window | Published data | Result |
|---|---|---|---|---|
| T1 | Attoclock offset angle, atomic H (absolute, laser-field-referenced) | +0.060 to +0.126° (= +τ_c) | exp − TDSE = **−1.48 ± 0.60° = −10.6 ± 4.3 as** (9 points, VECTOR); **±6.3 as** with a 10 % intensity-scale systematic | **Constrains.** Window allowed (profile Δχ² = 0.26–0.55). New bound τ_c ≲ **10.3 as** (95%, conservative), in both conventions |
| T2 | Stereo Wigner delay, CO (angle-resolved) | \|stereo residual\| ≤ 0.85 as (universal d = H₂ bound) | \|exp − theory\| ≈ 45 as at 5 eV, "within the error margin" | **Allowed, uninformative.** About 53× too coarse |
| T3 | Absolute W(110) timing chain (I4d → He1s theory) | ≤ 16 zs (worst case) | links at ±3 as (95%) | **Cancels.** A universal τ_c drops out of the chain |
| T4 | Lock vs unlock: HHG photorecombination vs photoionization (Ar) | constant asymmetry; ≤ 9 zs energy-dependent part | 180 as Cooper-minimum delay; no uncertainty quoted | **Not testable.** A constant is absorbed into the attochirp baseline |
| T5 | H₂ birth-delay slope vs **correlated TDSE** (Liang et al. 2021, via Grundmann thesis Fig. 12.4C/12.5C) | residual slope d = 0 without an extra angle term | d = **+106 ± 124 zs** (fast electron), **+120 ± 131 zs** (two-electron wave) | **Constrains.** Consistent with TDSE (0.9σ); \|d\| < **350 zs** (95%), tighter than the repo's 425 zs |

**No anomaly attributable to a release delay was found.** The one statistically notable feature (T1: experiment ~2.5σ *below* TDSE using point errors only; 1.7σ with the intensity systematic) has the **wrong sign** for any delay, so it cannot be a release term. In H₂ (T5), the slope that looked like a +171 zs excess over the simple model is mostly reproduced by the correlated TDSE; the remaining +106 zs is inside the published systematic wedge.

**New bound.** Under the ASSUMED transfer (A1–A4 of the proposal), the attoclock is the first **absolute** observable in this series: the reference is the laser field, not another photoemission line, so a universal τ_c does **not** cancel. It excludes a universal τ_c ≳ 10.3 as (10.4 as from the scan grid), with no upper end if the release frequency is set by the birth energy (E ≈ 0). Combined with helium (cdd9855: phase ≥ 9.3 as; group 6.3–251 as excluded), this **closes the group-convention gap above 251 as**, under the E ≈ 0 reading. If ω is instead set by the final drift energy (≤ 17.9 eV), the group-convention exclusion is 11.3–120 as and the gap above 251 as stays open. With T5 the window's lower edge (reading (ii), a bound on the H₂ angle term) moves from 425 zs to **≈ 350 zs**; the upper edge (fork A, 0.9 as) is unchanged. The ≈ 350 zs – 0.9 as window remains **allowed and untested**.

## T1. Attoclock tunnelling delay in atomic hydrogen

**Source (CITED).** Sainadh et al., "Attosecond angular streaking and tunnelling time in atomic hydrogen", arXiv:1707.05445 (published *Nature* 568, 75 (2019)), PDF fetched 2026-11-30:
- p. 3: "770 nm, 6 fs pulses (FWHM) with peak intensities of 1.65 - 3.9 ×10¹⁴ W/cm²"; "in excellent agreement with accurate 3D-TDSE simulations performed using the Coulomb potential"; "This puts an upper limit of 1.8 attoseconds on possible delays due to tunnelling."
- p. 7: "We estimate that the angular offset cannot exceed 0.25° for the Yukawa potential, which corresponds to the maximum possible tunnelling time delay of 1.8 attoseconds."
- Fig. 1 caption: "1° in offset angle is equivalent to a 2.6 fs/360° ≈ 7.13 attoseconds".
- Fig. 2 caption: "The angular difference of 10.87°(±1.42°) between B and C is the measured angular offset."
- Methods: ellipticity "0.84±0.01"; the fit's "95% (2σ) level confidence bounds … from which the standard error, δθ_streak is inferred" (bars are taken as 1σ, ASSUMED).

**Important reading of the 1.8 as figure.** It is the largest deviation from zero of the *Yukawa TDSE* offset. It bounds tunnelling delays *produced by the Schrödinger equation itself*. A new-physics delay absent from the TDSE would show up only as an **experiment-minus-Coulomb-TDSE** residual, and the experimental points carry 1.3–2.2° (10–16 as) errors. So the 1.8 as figure is **not** a bound on τ_c. The script uses the experiment-vs-theory residual instead.

**Data (VECTOR).** The accepted manuscript on the NSF Public Access Repository (https://par.nsf.gov/servlets/purl/10094702, fetched 2026-11-30) embeds Fig. 3 as vector paths. `physics/extract_sainadh_fig3_vector.py` reads marker centres and error-bar end points exactly, calibrated on the drawn tick marks (0° at y = 191.194 pt, 20° at y = 60.325 pt; I = 0.5 at x = 319.559 pt, I = 4.0 at x = 534.063 pt). Output: `physics/data/sainadh2019_fig3_vector.csv`. The values land on 0.01° steps, i.e. the plotted numbers themselves. Check: the I = 1.95 point is 10.87 ± 1.417°, the text says "10.87° ± 1.42°". The figure also gives the theory error bars (0.14–0.25°), which replace the ASSUMED 0.3° of the first version, and the Yukawa offsets (all |θ| ≤ 0.13°, consistent with the paper's "cannot exceed 0.25°").

| I (10¹⁴ W/cm²) | exp (°) | σ | Coulomb TDSE (°) | σ_th | residual (°) |
|---|---|---|---|---|---|
| 1.65 | 13.55 | 1.81 | 13.71 (mean of 13.83, 13.59) | 0.21 | −0.16 |
| 1.85 | 9.05 | 2.17 | 13.14 | 0.21 | −4.09 |
| 1.95 | 10.87 | 1.42 | 12.38 | 0.20 | −1.51 |
| 2.65 | 8.95 | 2.18 | 9.74 | 0.14 | −0.79 |
| 3.00 | 9.88 | 1.94 | 10.24 | 0.21 | −0.36 |
| 3.30 | 8.28 | 1.87 | 8.98 | 0.18 | −0.70 |
| 3.40 | 8.78 | 1.80 | 8.63 | 0.16 | +0.15 |
| 3.60 | 3.88 | 1.68 | 8.65 | 0.18 | −4.77 |
| 3.90 | 6.58 | 1.58 | 7.70 | 0.14 | −1.12 |

The pixel read of the first version agreed with these to ≤ 0.12° per point.

**Intensity systematic (CITED).** Sainadh's PhD thesis (Griffith 2018, https://doi.org/10.25904/1912/3311, Sec. 4.7): peak intensities were determined in situ from the drift momentum, and "the in situ technique typically suffers from 10% error". The script treats this as a common scale I_true = I_nom(1+u) with a Gaussian prior σ_u = 0.10 (ASSUMED fully correlated) applied to a smooth log–log quadratic through all 13 Coulomb-TDSE points, and profiles it out.

**Prediction (stated first, DERIVED).** A universal release delay τ_c delays the continuum appearance after the field peak, which rotates the offset by +τ_c/(7.135 as/°). At the attoclock's birth energy E ≈ 0, both conventions give δ = τ_c. Window: **+0.060° (425 zs) to +0.126° (0.9 as)**. Kernel check: a Gaussian ionization burst (σ_b = 100–300 as, ASSUMED) convolved with the exponential release kernel shifts the peak by τ_c to within 0.5% (and the mean by exactly τ_c).

**Comparison (DERIVED/FITTED).**
- Weighted mean residual: **−1.48 ± 0.60° = −10.6 ± 4.3 as**. χ²(no delay) = 13.4/9; χ²(free offset) = 7.2/8. Without the I = 3.60 outlier: −7.3 ± 4.5 as.
- With the intensity nuisance profiled: **−10.6 ± 6.3 as** (best-fit scale u ≈ 0; the scale does not absorb the offset because the theory curve's slope varies with I).
- The window gives profile Δχ² = +0.26 (425 zs) and +0.55 (0.9 as) relative to zero: **allowed**.
- One-sided 95% bound on a positive delay: the naive and profile bounds are 0 because the mean is negative, which is over-tight. The conservative **sensitivity bound** (mean set to 0) is **1.645 × 6.3 = 10.3 as**.

| Release-frequency reading (ASSUMED) | phase | group |
|---|---|---|
| E = 0 (birth at tunnel exit) | τ_c ≥ 10.4 as excluded (to the 1 fs scan edge) | τ_c ≥ 10.4 as excluded |
| E = 17.9 eV (final drift, DERIVED from 3.9×10¹⁴ W/cm², ε = 0.84) | ≥ 10.6 as excluded | 11.3–120 as excluded |

Compared with the first version (pixel read, no intensity systematic: 7.0 as), the bound is **weaker**, because the intensity systematic is now included.

**Flag (honest).** The data sit 2.5σ below the Coulomb TDSE on point errors alone, 1.7σ with the intensity systematic. That is the wrong sign for any delay. The "systematic offset of ~3°" frame calibration (Extended Data Fig. 2 caption) is a further candidate; its residual uncertainty is folded into the published bars per Methods Eq. (5). The authors report "excellent agreement".

**Sensitivity needed.** A 3σ detection of τ_c = 425 zs needs σ ≤ 0.14 as = 0.020°, about **44×** better than the present 6.3 as.

## T2. Angle-resolved molecular delays: CO stereo Wigner delay

**Source (CITED).** Vos et al., *Science* 360, 1326–1330 (2018), ETH PDF fetched 2026-11-30, p. 3: perpendicular-orientation SWTDs are "within a range of ±35 as"; the parallel SWTD "evolves from a negative delay difference of −165 as at ~5.0 eV to a positive value of +30 as at 14.4 eV". p. 5 (PDF): the theory estimate "at 5 eV of electron energy suggests that the SWTD is around −120 as, which is in agreement, within the error margin, with the experimental −165 as". p. 3: the low-energy theory–experiment difference "may be due in part to computational constraints".

**Prediction (ASSUMED transfer of the H₂ angle term, DERIVED number).** The H₂ angle term is d cos β/[1+(ωτ₀)²] (deep dive l.27). If d is universal with |d| < 425 zs (Stage 52 l.54), the stereo difference (cos β = +1 minus −1) is ≤ 2|d| = **0.85 as** (the factor is 1.0000 at 5 eV). The perpendicular orientation predicts zero by symmetry, consistent with the data.

**Comparison.** The best-documented residual is |−165 − (−120)| = 45 as, "within the error margin". The data are **~53× too coarse**. CO alone bounds |d| ≲ 22 as, weaker than H₂. **Allowed, uninformative.** Other molecules suggested (N₂, CH₄, NO, CF₄) were not pursued to numbers: no tabulated angle-resolved exp–theory residuals at sub-10 as precision were located this session (UNVERIFIED). Their typical quoted resolutions are tens of as, so the same conclusion is expected.

## T3. Absolute solid-state timing chain (W(110))

**Source (CITED).** Ossiander et al., *Nature* 561, 374–377 (2018), TUM mediaTUM PDF fetched 2026-11-30 (PDF pp. 1–3; journal pp. 374–376):
- "relative delay of Δτ_I4d−He1s = (31 ± 3) as"; "τ_He1s = −5.0 as. This yields an absolute I4d delay of τ_I4d … = (26 ± 3) as. All reported uncertainties represent 95% confidence";
- "absolute W4f exit delay τ_W4f = (103 ± 6) as";
- "τ_W4f − WCB = (63 ± 6) as";
- conduction-band exit delay "(40 ± 9) as".
- Photon energy 105 eV. Fig. 2a kinetic-energy axis labels: I4d ≈ 40 eV, W4f ≈ 60 eV, valence 90–110 eV. He1s = 105 − 24.6 = 80.4 eV (IP from Ossiander 2017, quoted in cdd9855).

**Prediction (DERIVED).** Every link is a photoemission line referenced at the end to He1s *theory*. A universal τ_c therefore enters only through δ(E_a) − δ(E_b). With a worst-case bracket E ∈ [35, 105] eV, the differential is ≤ **0.6–5.4 zs (phase)** or **1.7–16 zs (group)** across the window.

**Comparison.** These are 200–5000× below the ±3 as links. **A universal τ_c cancels; no constraint.** For reference, the chain could resolve only τ_c ≈ 7–101 as (group) or ≥ 10 as (phase), already excluded by helium. The same cancellation applies to Cavalieri 2007 (W 4f vs conduction band), whose numbers were not re-fetched and are not used.

## T4. Hysteresis: lock (photorecombination) vs unlock (photoionization)

**Source (CITED).** arXiv:2104.00844 ("Optical Measurement of Photorecombination Time Delays", published *Ultrafast Science*), fetched 2026-11-30, p. 5: "The difference between the measured group delay and the linear group delay expected from systems without a transition moment phase shift is the photorecombination time delay … The maximum delay difference around the Cooper minimum near 54 eV is 180 as, in agreement with other studies".

**Prediction (ASSUMED).** A hysteretic gate with τ₊ ≠ τ₋ makes recombination (locking) and ionization (unlocking) differ by a roughly constant Δ of order τ_c. Its energy-dependent part over 50–90 eV is ≤ 3.1 zs (phase) or 9.2 zs (group) at τ_c = 0.9 as (DERIVED).

**Comparison.** The recombination delay is defined *relative to a linear baseline*, so any constant Δ is absorbed by construction. The text gives no numerical uncertainty (UNVERIFIED). **Not testable with published data.** A real lock/unlock test would need an absolute recombination timing against the driving field. None was located.

## T5. H₂ angle slope against the correlated TDSE

**Source (CITED).** S. Grundmann, PhD thesis, Goethe-Universität Frankfurt (2022), "Nondipolar photoionization of atoms and molecules", https://www.atom.uni-frankfurt.de/publications/files/Grundmann_Diss_2022.pdf (fetched 2026-11-30), Sec. 12.2–12.3, pp. 121–127:
- p. 122: "Apparently, the experimental results suggest a much larger birth time delay than the simple model predicts … Even within the systematic error range, however, the experimental results and the model prediction for the birth time delay do not agree."
- p. 123: "The solid red line in Fig. 12.4 C shows the TDSE results for ε_eF = 0.96 and R = 1.4 au. The agreement with the experimental results is satisfactory." The TDSE is Liang et al., *Phys. Rev. A* **104**, L021101 (2021), which includes the correlated phases of the two electrons.
- Footnote p. 122: "The accuracy to which we could specify the zero point of the electron momentum distribution was approximately ±0.04 au … Within this systematic uncertainty, we determined the maximum and minimum slope … and indicated this range by the blue-shaded area."
- p. 125 (two-electron wave, Fig. 12.5): "Experimental results, TDSE calculations, and the predictions of the time-delay model are all in decent agreement with each other."
- Captions: τ = cos α₀ · R/v_ph with R = 1.4 au and v_ph/c = 0.027 (Fig. 12.4) or 0.028 (Fig. 12.5).

**Data (VECTOR).** Both panels are vector graphics. `physics/extract_grundmann_thesis_fig12.py` reads the 15 experimental points with error bars ("statistical and systematic errors"), the red TDSE polyline, the black model lines and the blue systematic wedge, calibrated on the drawn ticks. Output: `physics/data/grundmann2022_fig12_vector.csv`. Check: the black time-delay-model line has slope 0.02713 in cos α₀, i.e. 248 zs, against R/c = 247 zs.

**Prediction (stated first).** With no extra angle-dependent release term, the residual slope d of experiment minus TDSE is zero. The repo bound was |d| < 425 zs, measured against the paper's simpler model (Stage 52 l.54).

**Comparison (FITTED).**

| Panel | exp slope (zs) | TDSE slope (zs) | systematic wedge (zs) | residual d vs TDSE | 95% |
|---|---|---|---|---|---|
| 12.4C fast electron | 446 ± 72 (χ² 2.3/13) | 344 | 334–563 | +106 ± 72 (bars); **± 124** total | \|d\| < **350 zs** |
| 12.5C two-electron wave | 382 ± 67 (χ² 3.5/13) | 268 | 238–482 | +120 ± 67 (bars); **± 131** total | \|d\| < 377 zs |

The total error is Stage 52's statistical 36 zs and fit-model 32 zs (CITED, repo) in quadrature with half the systematic wedge. The fast-electron slope agrees with Stage 52's 441 ± 36 zs from the Zenodo histogram (cross-check). In both panels the TDSE slope lies **inside** the published systematic wedge. The χ² ≪ 13 shows the bars are dominated by the correlated zero-point systematic, which is why it is added as a slope systematic rather than averaged down.

**Result.** The H₂ angle effect is **consistent with standard (correlated) TDSE at 0.9σ**. Most of the earlier "+171 zs over the model" excess is reproduced by electron correlation in the TDSE. The bound on an extra angle term tightens from 425 to **≈ 350 zs**. This is the H₂ input used for reading (ii) of the window; fork A's 0.76–0.90 as ceiling is not affected.

## Open-data search (update)

Searched 2026-11-30 with web search, Zenodo API and direct downloads. Files saved to `/workspace/hyperfield/open_data/` on the box (not committed; the extracted CSVs and the extraction scripts are).

| Item | Exists openly? | Link | Used |
|---|---|---|---|
| Sainadh 2019 Nature: Source Data / tables | **No.** "The data that support the findings of this study are available from the corresponding authors on reasonable request." | https://www.nature.com/articles/s41586-019-1028-3 | — |
| Sainadh 2019 accepted manuscript with **vector Fig. 3** | **Yes** | https://par.nsf.gov/servlets/purl/10094702 | T1 (exact values) |
| Sainadh PhD thesis (Griffith 2018) | **Yes**, 179 pp. No attoclock data table (Fig. 5.15 is the same plot); gives the **10 %** in situ intensity error (Sec. 4.7) and the 1 % H calibration standard (Wallace et al.) | https://doi.org/10.25904/1912/3311 | T1 systematic |
| arXiv ancillary files for 1707.05445 | None found | https://arxiv.org/abs/1707.05445 | — |
| Grundmann 2020 Science data | **Yes**, Zenodo: Fig2_data.txt, Fig3_data.txt (binned counts). Already used by repo Stages 32/52 | https://doi.org/10.5281/zenodo.3899920 | cross-check |
| Grundmann PhD thesis (Frankfurt 2022) | **Yes**, 211 pp. Vector Fig. 12.4C/12.5C with **TDSE curve**, error bars, systematic wedge. No event-level or R-resolved tables | https://www.atom.uni-frankfurt.de/publications/files/Grundmann_Diss_2022.pdf | T5 |
| Event-level H₂ data | **No** public deposit found | — | — |
| Keller/ETH RABBITT delay data (e.g. Cirelli 2018 Nat. Commun.) | **No**, "available from the corresponding author upon reasonable request"; ETH Research Collection has a 2025 Wörner chiral-photoionization dataset (not a delay benchmark) | https://www.nature.com/articles/s41467-018-03009-1 ; https://www.research-collection.ethz.ch/handle/20.500.11850/741781 | — |
| Han 2026 angle-resolved streaking (He, Ne) raw VMI images | **Yes**, raw images only, relative delays | https://doi.org/10.5281/zenodo.22098834 | no (cancels) |
| Kheifets/Serov 2026 He SAE-TDSE amplitudes | **Yes**, theory | https://doi.org/10.5281/zenodo.23515125 | no |
| Dubois et al. 2026 tunnelling-time TDSE + Arissian 2010 extracted durations | **Yes**, 10.3 GB, theory plus re-extracted 2010 Ar data | https://doi.org/10.5281/zenodo.24313196 | not used (multi-electron Ar; not downloaded) |
| Lund Ne channel-resolved RABBITT (Peschel 2022) | **Yes**: "The data of the main results, shown in Fig. 3, can be accessed via … https://doi.org/10.5878/h5yr-gb56"; channel phases, relative | https://www.nature.com/articles/s41467-022-32780-5 | no (cancels) |
| Vos 2018 CO, Ossiander 2018 W(110), arXiv:2104.00844 | No public tables found | — | T2–T4 unchanged |

**Nothing found changes T2–T4.** Every open delay dataset beyond T1/T5 is a *relative* delay, in which a universal τ_c cancels.

## Most promising follow-up

**An absolute attoclock comparison at higher precision (T1).** It is the only published observable where a universal delay does not cancel, and it needs no keV light.
- Concrete step: ask the Griffith/ANU group (Sainadh, Kheifets, Litvinyuk) for the tabulated Fig. 3 values and their intensity-calibration uncertainty. The plotted values are now exact (vector), so what is still missing is the per-intensity calibration and the CEP-averaging systematics, to test whether the −10.6 ± 6.3 as offset is calibration.
- Reaching the window needs about 0.02° (0.14 as) total, about 44× the current precision (30× without the intensity systematic). That is at the low end of the 30–350× gap of the keV streaking proposal and needs no keV light, so the attoclock route remains the **cheapest path to the window**.
- Second follow-up: Grundmann's event-level H₂ data (not public) with a TDSE run at matched cuts would sharpen T5 beyond the ±114 zs systematic wedge.
- No email has been drafted or sent.

## Limits

- The transfer assumptions A1–A4 (universality, kernel shape, phase/group convention, which energy sets ω) are **ASSUMED**, as in c9c509f. For tunnelling, the identification "release starts at the tunnel exit" is an added assumption.
- T1 and T5 use exact vector-extracted plotted values, not authors' tables. The 1σ reading of the attoclock bars, the full correlation of the 10 % intensity error, and the quadrature combination in T5 are ASSUMED.
- No gravitational, spin-2 or quantum-gravity claim is made.
