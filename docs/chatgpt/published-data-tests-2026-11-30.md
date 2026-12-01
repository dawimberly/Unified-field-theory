# Published-data tests for a finite photoemission release delay

**Date** 2026-11-30 (America/Chicago). **Script** [`physics/published_data_tests.py`](physics/published_data_tests.py) (NumPy only, under 1 s, ALL PASS). **Builds on** [chronon-release-time-link.md](chronon-release-time-link.md) (cdd9855) and [release-delay-experiment-proposal.md](release-delay-experiment-proposal.md) (c9c509f).

**Framing (hypothesis-neutral).** The question is whether *published* data show an angle-dependent or universal finite release delay beyond standard quantum theory. The window τ_c ≈ 425 zs – 0.9 as is the range of the repo's H₂ ceilings (`STAGE52_grundmann_504_audit.md` l.54; `do-si-do-deep-dive.md` l.31), not a measured value. Do-si-do is one candidate source of such a delay, not the premise.

Labels: **DERIVED** follows from stated inputs via the script. **ASSUMED** is a modelling choice. **CITED** is quoted from a source fetched on 2026-11-30 with its location. **DIGITIZED** is read from a published figure by pixel calibration on 2026-11-30. **UNVERIFIED** is not established. Every prediction below was written into the script before the comparison step, with no tuned parameters.

## Verdict

| Test | Observable | Prediction for the window | Published data | Result |
|---|---|---|---|---|
| T1 | Attoclock offset angle, atomic H (absolute, laser-field-referenced) | +0.060 to +0.126° (= +τ_c) | exp − TDSE = **−1.49 ± 0.60° = −10.6 ± 4.2 as** (9 points, DIGITIZED) | **Constrains.** Window allowed (Δχ² = 0.5–1.1). New bound τ_c ≲ **7 as** (95%, conservative), in both conventions |
| T2 | Stereo Wigner delay, CO (angle-resolved) | \|stereo residual\| ≤ 0.85 as (universal d = H₂ bound) | \|exp − theory\| ≈ 45 as at 5 eV, "within the error margin" | **Allowed, uninformative.** About 53× too coarse |
| T3 | Absolute W(110) timing chain (I4d → He1s theory) | ≤ 16 zs (worst case) | links at ±3 as (95%) | **Cancels.** A universal τ_c drops out of the chain |
| T4 | Lock vs unlock: HHG photorecombination vs photoionization (Ar) | constant asymmetry; ≤ 9 zs energy-dependent part | 180 as Cooper-minimum delay; no uncertainty quoted | **Not testable.** A constant is absorbed into the attochirp baseline |

**No anomaly attributable to a release delay was found.** The one statistically notable feature (T1: experiment ~2.5σ *below* TDSE in the digitized points) has the **wrong sign** for any delay, so it cannot be a release term.

**New bound.** Under the ASSUMED transfer (A1–A4 of the proposal), the attoclock is the first **absolute** observable in this series: the reference is the laser field, not another photoemission line, so a universal τ_c does **not** cancel. It excludes a universal τ_c ≳ 7.0 as, with no upper end if the release frequency is set by the birth energy (E ≈ 0). Combined with helium (cdd9855: phase ≥ 9.3 as; group 6.3–251 as excluded), this **closes the group-convention gap above 251 as**, under the E ≈ 0 reading. If ω is instead set by the final drift energy (≤ 17.9 eV), the group-convention exclusion is 7.3–187 as and the gap above 251 as stays open. The 425 zs – 0.9 as window remains **allowed and untested**.

## T1. Attoclock tunnelling delay in atomic hydrogen

**Source (CITED).** Sainadh et al., "Attosecond angular streaking and tunnelling time in atomic hydrogen", arXiv:1707.05445 (published *Nature* 568, 75 (2019)), PDF fetched 2026-11-30:
- p. 3: "770 nm, 6 fs pulses (FWHM) with peak intensities of 1.65 - 3.9 ×10¹⁴ W/cm²"; "in excellent agreement with accurate 3D-TDSE simulations performed using the Coulomb potential"; "This puts an upper limit of 1.8 attoseconds on possible delays due to tunnelling."
- p. 7: "We estimate that the angular offset cannot exceed 0.25° for the Yukawa potential, which corresponds to the maximum possible tunnelling time delay of 1.8 attoseconds."
- Fig. 1 caption: "1° in offset angle is equivalent to a 2.6 fs/360° ≈ 7.13 attoseconds".
- Fig. 2 caption: "The angular difference of 10.87°(±1.42°) between B and C is the measured angular offset."
- Methods: ellipticity "0.84±0.01"; the fit's "95% (2σ) level confidence bounds … from which the standard error, δθ_streak is inferred" (bars are taken as 1σ, ASSUMED).

**Important reading of the 1.8 as figure.** It is the largest deviation from zero of the *Yukawa TDSE* offset. It bounds tunnelling delays *produced by the Schrödinger equation itself*. A new-physics delay absent from the TDSE would show up only as an **experiment-minus-Coulomb-TDSE** residual, and the experimental points carry 1.3–2.2° (10–16 as) errors. So the 1.8 as figure is **not** a bound on τ_c. The script uses the experiment-vs-theory residual instead.

**Digitization (DIGITIZED).** Fig. 3 (PDF p. 16) was rendered at 300 dpi. Axes were calibrated from tick marks (20° at y = 1173 px, 0° at y = 2192.5 px; intensity 0.5 at x = 671 px, 392 px per 10¹⁴ W/cm²). The experimental value is the error-bar midpoint and σ is the half-bar. The theory value is the nearest Coulomb-TDSE marker centroid. Validation: the I = 1.95 point reads 10.79 ± 1.34°, against the quoted 10.87 ± 1.42°. A 0.3° theory/digitization σ is ASSUMED.

| I (10¹⁴ W/cm²) | exp (°) | σ | Coulomb TDSE (°) | residual (°) |
|---|---|---|---|---|
| 1.65 | 13.55 | 1.82 | 13.59 | −0.04 |
| 1.85 | 9.05 | 2.16 | 13.14 | −4.09 |
| 1.95 | 10.79 | 1.34 | 12.37 | −1.58 |
| 2.65 | 8.96 | 2.18 | 9.74 | −0.78 |
| 3.00 | 9.88 | 1.94 | 10.22 | −0.34 |
| 3.30 | 8.28 | 1.87 | 8.97 | −0.69 |
| 3.40 | 8.78 | 1.80 | 8.62 | +0.16 |
| 3.60 | 3.87 | 1.67 | 8.66 | −4.79 |
| 3.90 | 6.58 | 1.57 | 7.70 | −1.12 |

**Prediction (stated first, DERIVED).** A universal release delay τ_c delays the continuum appearance after the field peak, which rotates the offset by +τ_c/(7.135 as/°). At the attoclock's birth energy E ≈ 0, both conventions give δ = τ_c. Window: **+0.060° (425 zs) to +0.126° (0.9 as)**. Kernel check: a Gaussian ionization burst (σ_b = 100–300 as, ASSUMED) convolved with the exponential release kernel shifts the peak by τ_c to within 0.5% (and the mean by exactly τ_c).

**Comparison (DERIVED).**
- Weighted mean residual: **−1.49 ± 0.60° = −10.6 ± 4.2 as**. χ²(no delay) = 13.6/9; χ²(free offset) = 7.3/8. Without the I = 3.60 outlier: −1.03 ± 0.64° = −7.3 ± 4.5 as.
- The window gives Δχ² = +0.51 (425 zs) and +1.11 (0.9 as) relative to zero: **allowed**.
- One-sided 95% bound on a positive delay: the naive bound is 0 because the mean is negative, which is over-tight. The conservative **sensitivity bound** (mean set to 0) is **1.645 × 4.2 = 7.0 as**.

| Release-frequency reading (ASSUMED) | phase | group |
|---|---|---|
| E = 0 (birth at tunnel exit) | τ_c ≥ 7.0 as excluded (to the 1 fs scan edge) | τ_c ≥ 7.0 as excluded |
| E = 17.9 eV (final drift, DERIVED from 3.9×10¹⁴ W/cm², ε = 0.84) | ≥ 7.1 as excluded | 7.3–187 as excluded |

**Flag (honest).** The digitized data sit 2.5σ below the Coulomb TDSE. That is the wrong sign for any delay. Plausible conventional causes are intensity calibration (the theory curve falls steeply with intensity) or the "systematic offset of ~3°" frame calibration (Extended Data Fig. 2E caption). The intensity uncertainty was not located: **UNVERIFIED**. This is digitized data, not the authors' table, and the authors report "excellent agreement".

**Sensitivity needed.** A 3σ detection of τ_c = 425 zs needs σ ≤ 0.14 as = 0.020°, about **30×** better than the combined 4.2 as.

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

## Most promising follow-up

**An absolute attoclock comparison at higher precision (T1).** It is the only published observable where a universal delay does not cancel, and it needs no keV light.
- Concrete step: ask the Griffith/ANU group (Sainadh, Kheifets, Litvinyuk) for the tabulated Fig. 3 values and their intensity-calibration uncertainty. That would turn the DIGITIZED bound into a CITED one and test whether the −10.6 ± 4.2 as offset is calibration.
- Reaching the window needs about 0.02° (0.14 as) total, about 30× the current precision. That is much closer than the 30–350× gap of the keV streaking proposal, so the attoclock route is now the **cheapest path to the window**.
- No email has been drafted or sent.

## Limits

- The transfer assumptions A1–A4 (universality, kernel shape, phase/group convention, which energy sets ω) are **ASSUMED**, as in c9c509f. For tunnelling, the identification "release starts at the tunnel exit" is an added assumption.
- T1 rests on figure digitization, validated against one quoted point to 0.1°. The 0.3° theory σ and the 1σ reading of the bars are ASSUMED.
- No gravitational, spin-2 or quantum-gravity claim is made.
