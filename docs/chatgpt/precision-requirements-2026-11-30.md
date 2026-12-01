# What each measurement would need: precision requirements for the τ_c window

> **Update 2026-12-01, revised the same day.** The keV-streaking half of this note (Table and the ×54–86 factors) assumes the coherent minimum-phase kernel that is now excluded for any τ_c above ~21–113 zs. The live spec for the surviving all-pass *delay* and clock-offset branches, including the signature figure, energy pairs, facility match, Wigner / sum-rule checks, a numerical sign/causality check, and the motivating-range framing, is [all-pass-precision-requirements-2026-12-01.md](all-pass-precision-requirements-2026-12-01.md). The attoclock *magnitude* numbers below (σ ≤ 0.213 as for exclusion of τ_c ≥ 0.35 as, intensity scale ≤ 0.27 %) still stand for both survivors; the attoclock sign no longer distinguishes them.

**Date** 2026-11-30 (America/Chicago). **Script** [`physics/precision_requirements.py`](physics/precision_requirements.py) (NumPy only, under 1 s, ALL PASS). **Builds on** [published-data-tests-2026-11-30.md](published-data-tests-2026-11-30.md) (T1, T5) and [release-delay-experiment-proposal.md](release-delay-experiment-proposal.md) (c9c509f).

Labels: **DERIVED** by the script from the stated inputs. **CITED** from sources fetched on 2026-11-30 (quotes and links in the two documents above). **VECTOR** values read exactly from published vector figures (`physics/data/*.csv`). **ASSUMED** is a stated convention or modelling choice. **UNVERIFIED** is not established.

**Targets are fixed, not tuned.** The window is τ_c = 0.35–0.9 as. The lower edge is the T5 H₂ bound, the upper edge the fork A ceiling. Three standard targets:
- 3σ detection at τ_c = 0.35 as: total σ ≤ 0.117 as;
- 3σ detection at τ_c = 0.9 as: total σ ≤ 0.300 as;
- one-sided 95% exclusion of the whole window (central value 0): total σ ≤ 0.35/1.645 = **0.213 as**.

**Budget convention (ASSUMED).** Independent error terms share the total in equal quadrature parts: thirds for the attoclock, quarters for H₂.

## Summary

| Measurement | What it tests | Now (1σ) | Needed for 95% exclusion | Factor | Hardest single requirement |
|---|---|---|---|---|---|
| **Attoclock, H atom, 770 nm** | universal τ_c directly (absolute, field-referenced) | 6.3 as (incl. 10 % intensity) | **0.213 as = 0.030°** | **×30** | intensity scale to **≤ 0.27 %** (best demonstrated: 1 %) |
| keV streaking, fast vs 10 eV line | universal τ_c via its energy dependence | ≈ 10 as (XFEL systematic) | 0.186 as at 5 keV (group); 0.116 as (phase) | ×54–86 at 5 keV; worse below | keV attosecond pulses and keV imaging plus sub-0.2 as control |
| H₂ angle slope (Frankfurt-type) | **only** an angle-dependent term d, not isotropic τ_c | 124 zs | 213 zs (already met) | ×0.6 | to settle the +106 zs residual at 3σ: 35 zs total (×3.5) |

**Single best target spec (attoclock, atomic H, 770 nm, the same 9 intensities 1.65–3.9×10¹⁴ W/cm²):**
- **Total σ on a common delay ≤ 0.21 as (0.030°).**
- Statistics: about **650×** the published data volume, i.e. each intensity's offset error cut about 25× (1.42° → ≈ 0.056° for the best point). This assumes the published bars are statistical.
- Intensity scale known to **≤ 0.27 %**, common to all points.
- Coulomb-TDSE offsets and the short-range-potential zero each accurate to **≤ 0.017°** per intensity (≈ 0.15 % of the offset).
- For a 3σ *detection* at 0.35 as, every number tightens by a further 1.8× (σ ≤ 0.117 as = 0.016°).

## (1) Attoclock, atomic H

**Inputs.**
- CITED: λ = 770 nm, "1° … ≈ 7.13 attoseconds"; per-point errors (VECTOR) 1.42–2.18°; Coulomb-TDSE offsets 7.7–16.1° with fit errors 0.14–0.25°; the two TDSE codes differ by 0.24° at 1.65×10¹⁴ (13.83 vs 13.59°); short-range (Yukawa) offsets up to |0.13|°.
- CITED, Sainadh thesis Sec. 4.7: the in situ intensity method "typically suffers from 10% error". Thesis PDF p. 67: few-cycle intensities with an H standard "calibrated within an accuracy of 1%"; the 10 % quote is on PDF p. 92.

**Signal (DERIVED).** τ_c = 0.35 as → **0.049°**; 0.9 as → **0.126°**.

**Required total σ (DERIVED).**

| Target | as | deg | Factor vs 6.3 as |
|---|---|---|---|
| 3σ at 0.35 as | 0.117 | 0.0164 | ×54 |
| 3σ at 0.90 as | 0.300 | 0.0420 | ×21 |
| 95% exclusion of window | 0.213 | 0.0298 | ×30 |

**Budget (95% exclusion, thirds: each ≤ 0.123 as = 0.0172°).**

| Term | Now | Required | Factor | Comment |
|---|---|---|---|---|
| Statistics | 0.59° combined (4.2 as); best point 1.42° | 0.0172° | ×34 in σ → **×1190 data** (single-term view) | Beam time only, *if* the bars are statistical; they also contain ellipse-axis calibration (Methods Eq. 5) |
| Intensity scale | 10 % → 0.65° (4.6 as); 1 % → 0.065° (0.46 as) | ≤ 0.27 % | ×38 vs 10 %; **×4 beyond the best demonstrated 1 %** | dθ/d ln I = −6.1 to −6.8° (DERIVED from the smooth Coulomb-TDSE curve) |
| Theory (Coulomb TDSE and Yukawa zero) | fit errors 0.14–0.25°; inter-code gap 0.24°; Yukawa max 0.13° | ≤ 0.017° (0.15 % of the mean 11.7° offset) | ×8–15 | Numerically achievable in principle (H is exact), but the angle-extraction fit procedure must be reproducible to 0.017° |

**Multi-intensity fit (DERIVED, Fisher).** Fitting the delay together with the intensity scale across the 9 intensities:
- With a **free** intensity scale, the delay error grows **×25** (stat-limited), because the scale shift is almost a constant offset (dθ/d ln I varies only between −6.1 and −6.8°).
- The intensity scale therefore has to be *known*, not fitted.
- With theory at 0.017° per point (ASSUMED uncorrelated), the data needed for σ_τ ≤ 0.213 as are:

| dI/I | Data factor |
|---|---|
| 1 % | **not reachable**: floor 0.44 as even with infinite data |
| 0.5 % | not reachable: floor 0.23 as |
| 0.27 % | ×650 |
| 0.2 % | ×525 |
| 0.1 % | ×440 |

**Which term dominates.** The **intensity calibration**: with the best demonstrated 1 %, no amount of data excludes the window. Next is theory (×8–15), then statistics (×650–1200 data, i.e. ×25–35 in σ, beam time only).

**Is anything unphysical?** No requirement violates a physical limit. 0.27 % intensity accuracy is about 4× beyond any demonstrated strong-field calibration (UNVERIFIED that it is achievable). 0.017° angle-extraction reproducibility is about 10× beyond the present fit errors.

**Wavelength (DERIVED).** The signal in degrees is 360°·τ·c/λ, so "1° = more as" at long λ is a **disadvantage**.

| λ | 1° | τ_c = 0.35 as | Keldysh γ at 2.5×10¹⁴ W/cm² |
|---|---|---|---|
| 400 nm | 3.71 as | 0.094° | 1.35 (leaves the tunnelling regime) |
| 770 nm | 7.13 as | 0.049° | 0.70 |
| 1550 nm | 14.4 as | 0.024° | 0.35 |
| 2000 nm | 18.5 as | 0.019° | 0.27 |

A shorter λ doubles the angular signal but pushes γ above 1, where the attoclock's time-to-angle mapping is no longer the tunnelling picture. 770–800 nm is a reasonable compromise. Longer λ helps only if the angular systematics fall faster than 1/λ (UNVERIFIED). γ uses the linear-polarization U_p formula (ASSUMED approximation for ε = 0.84).

## (2) H₂ angle slope (Frankfurt-type)

**Scope.** An *isotropic* τ_c gives no cos β slope, so this experiment cannot test the universal window. It tests only an angle-dependent term d (fork structure, deep dive l.88: τ₀ > |d|/2).

**Inputs.** Statistical 36 zs and fit-model 32 zs (Stage 52, CITED repo); zero-point systematic wedge ±114 zs from "±0.04 au" (thesis footnote p. 122, VECTOR wedge 334–563 zs); TDSE slope 344 zs (VECTOR, Liang et al. via thesis Fig. 12.4C); Zenodo Fig3_data.txt total counts 47,413 (DERIVED from the file). Current total 124 zs; residual vs TDSE +106 zs.

| Target | Total σ needed | Factor |
|---|---|---|
| 95% exclusion of d ≥ 350 zs (central 0) | 213 zs | ×0.6: **already met** |
| 3σ detection of d = 350 zs | 117 zs | ×1.1 |
| **3σ test of the present +106 zs residual** | **35 zs** | **×3.5** |

**Budget for the +106 zs test (quarters: each ≤ 17.7 zs).**

| Term | Now | Required | Factor |
|---|---|---|---|
| Statistics | 36 zs (47,413 counts) | 17.7 zs | **×4.2 events** (≈ 197,000 counts) |
| Per-row fit model | 32 zs | 17.7 zs | ×1.8; needs the authors' fit settings or event-level data |
| Momentum zero point | ±0.04 au → ±114 zs | **±0.0062 au** | ×6.5 (**dominant**) |
| Theory (correlated TDSE slope) | accuracy not quoted (UNVERIFIED) | 17.7 zs = 5.1 % of 344 zs | unknown |

## (3) keV streaking (c9c509f model, window lower edge now 0.35 as)

Required σ on S = δ(10 eV) − δ(E) (DERIVED; phase / group):

| E_fast | S at 0.35–0.9 as (phase) | S (group) | 3σ at 0.35 as (phase / group) | 95% exclusion (phase / group) |
|---|---|---|---|---|
| 735 eV | 16–194 zs | 46–452 zs | 5 / 15 zs | 10 / 28 zs |
| 1.5 keV | 55–410 zs | 136–727 zs | 18 / 45 zs | 33 / 83 zs |
| 3 keV | 128–608 zs | 251–849 zs | 43 / 84 zs | 78 / 153 zs |
| 5 keV | 191–712 zs | 307–881 zs | 64 / 102 zs | 116 / 186 zs |

Against the ≈ 10 as XFEL systematic (Driver 2024, CITED in c9c509f), the best case (5 keV, group) needs **×54** and the phase convention ×86. Below 1.5 keV the factor grows past ×100. This also needs keV attosecond pulses and keV momentum imaging, which do not yet exist together.

## Ranking

1. **H₂ angle: smallest factor (×3.5) but wrong target.** It can settle whether the +106 zs residual is real, which needs about 4× more events and a 6.5× better momentum zero point. It says nothing about an isotropic τ_c.
2. **Attoclock: best route to the window itself (×30).** It uses existing table-top technology. The make-or-break requirement is an intensity calibration of ≤ 0.27 %, which is ×4 beyond the best demonstrated. Theory ×8–15 and data ×650 follow.
3. **keV streaking: ×54 or more,** plus hardware that does not yet exist. Valuable only because its E² signature is the most distinctive.

## What a group would be asked to deliver

- **Attoclock (Griffith/ANU-type):** at 770 nm, ε ≈ 0.84, intensities spanning 1.6–3.9×10¹⁴ W/cm²:
  - offset angles with per-intensity errors ≤ 0.056° (best point), i.e. ≈ 650× the published data;
  - a common intensity-scale uncertainty ≤ 0.27 %;
  - ellipse-axis calibration below 0.017°;
  - matched Coulomb- and short-range-TDSE offsets to ≤ 0.017° each.
  - Deliverable: a common delay with σ ≤ 0.21 as (95% exclusion of τ_c ≥ 0.35 as), or ≤ 0.12 as for a 3σ detection.
- **H₂ (Frankfurt-type), optional:**
  - ≥ 2×10⁵ counts in the |cos α| fringe histogram;
  - momentum zero point to ±0.006 au;
  - per-row fit settings published;
  - a correlated-TDSE slope at matched cuts with a quoted ≤ 5 % uncertainty.
  - Deliverable: d to ±35 zs.
- **keV streaking (LCLS-type), long term:** σ ≤ 0.19 as (group) / 0.12 as (phase) on the fast-vs-slow delay at a 5 keV fast line.

## Limits

- Equal-share budgets are a convention; other splits trade one term against another but leave the total fixed.
- The attoclock statistics scaling assumes the published bars are statistical. Part is ellipse calibration, which does not average down.
- The intensity-scale treatment assumes one common scale error; point-to-point intensity errors would add.
- The Liang et al. TDSE accuracy and the achievability of 0.27 % intensity calibration are UNVERIFIED.
- No gravitational or quantum-gravity claim is made.
