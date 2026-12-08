**NOT CONFINED (literal pre-registered rule), but the clause that fires is bottle-internal scatter, not J-PARC.** p(T_N) = 0.0036 ≤ 0.05 for all non-proton-counting results combined (χ²/dof = 24.5/9, S = 1.65). J-PARC itself agrees with bottle (T_JB = 0.26σ) and adds Δχ² = 0.07 to the fit. The proton-counting beam group differs from the non-proton group by **4.65σ**. If the single largest-pull bottle result (SEREBROV 2018, +3.45σ) is dropped, the same rule returns CONFINED (p = 0.163, T_PN = 4.79σ). PRELIMINARY.

# Neutron lifetime: is the beam-vs-bottle gap confined to proton-counting beams? Results (PHY-132, 2026-12-08, PRELIMINARY)

Pre-registration: [neutron-lifetime-prereg-2026-12-08.md](neutron-lifetime-prereg-2026-12-08.md) (commit b35d36d, pushed before any combination). Code: `physics/neutron_lifetime.py`. Plot: `physics/neutron_lifetime_2026-12-08.png`. Raw: `/workspace/uft-work/runs/phy132/` (`results.json`, `nl_data.csv`, PDG page, papers). Data: PDG 2026 listing S017T (fetched 2026-12-08), arXiv 2412.19519 (J-PARC), 2409.05560 (UCNτ final), 2205.02323, 2501.18831.

![plot](physics/neutron_lifetime_2026-12-08.png)

## Method gate (pre-registered)
Applying the pre-registered averaging to PDG's 8 UCN entries gives **878.32 ± 0.43 s, S = 1.85** (PDG: 878.3 ± 0.4, S = 1.8). Gate PASSED. Second check, adding YUE 2013 as PDG does: mine 878.42 ± 0.53, S = 2.27 vs PDG 878.6 ± 0.6, S = 2.2. S matches; the mean differs by 0.18 s (PDG's asymmetric-error and rounding conventions are not stated on the page). This was a code check, not a gate, and it does not touch any verdict.

## Group means (scaled errors, weighted mean, χ² against own mean)
| Group | members | τ̄ (s) | σ (unscaled) | S | σ scaled | χ²/dof | p |
|---|---|---|---|---|---|---|---|
| B bottle (PDG 8) | 8 | 878.32 | 0.23 | 1.85 | 0.43 | 24.06/7 | 0.0011 |
| B magnetic (UCNτ 2025, EZHOV, PATTIE) | 3 | 877.81 | 0.27 | 1.00 | 0.27 | 0.09/2 | 0.956 |
| B material (SEREBROV ×2, ARZUMANOV, STEYERL, PICHLMAIER) | 5 | 880.03 | 0.49 | 1.43 | 0.70 | 8.19/4 | 0.085 |
| E electron-beam (J-PARC 2024) | 1 | 877.2 | 4.16 (+4.35 on the high side) | – | 4.16 | – | – |
| **N = B + E + S (primary non-proton set)** | 10 | **878.32** | 0.23 | 1.65 | 0.39 | **24.47/9** | **0.0036** |
| N without J-PARC | 9 | 878.32 | 0.23 | 1.75 | 0.41 | 24.40/8 | 0.0020 |
| P proton-counting beam (YUE 2013, BYRNE 1996) | 2 | 887.97 | 2.04 | 1.00 | 2.04 | 0.08/1 | 0.78 |

Space (WILSON 2021: 887 ± 14 + 7/−3, σ = 14.9) has weight < 0.3% and moves nothing (pull +0.58σ). The P group reproduces the J-PARC paper's cited proton-beam average (888.0 ± 2.0).

## Test statistics
| Statistic | value |
|---|---|
| T_N: p for N = B+E+S | **0.0036** (≤ 0.05) → clause 1 of NOT CONFINED fires |
| T_JB: J-PARC vs bottle mean | **0.26σ** (< 2) |
| T_PN: proton group vs non-proton group | **4.65σ** (scaled); 4.70σ unscaled |
| J-PARC vs proton group | 2.24σ (J-PARC paper: 2.3σ against 888.0 ± 2.0) |
| Δχ² for J-PARC alone: χ²(at P) − χ²(at B) | 6.7 − 0.07 = **6.6**; J-PARC alone favours bottle, 1 dof, about 2.6σ-equivalent |
| D4: Δχ² adding J-PARC to the bottle set | 0.07 (p = 0.79) |

Rule order applied: p(T_N) ≤ 0.05 → NOT CONFINED. Had it not fired, T_PN ≥ 3 would have given CONFINED; T_JB < 2.

## What drives the p-value: leave-one-out (N members)
Pulls vs the N mean: SEREBROV 2018 **+3.45σ**, STEYERL +2.04, MUSEDINOVIC −1.73, ARZUMANOV +1.57, PICHLMAIER +1.35, PATTIE −0.81, WILSON +0.58, J-PARC −0.27, SEREBROV 2005 +0.24, EZHOV −0.01.

| Dropped | N mean | S | χ²/dof | p(T_N) | T_PN | Verdict |
|---|---|---|---|---|---|---|
| none (primary) | 878.32 | 1.65 | 24.47/9 | 0.0036 | 4.65 | NOT CONFINED |
| **SEREBROV 2018** | 878.10 | 1.21 | 11.74/8 | **0.163** | 4.79 | **CONFINED** |
| MUSEDINOVIC 2025 | 879.29 | 1.40 | 15.63/8 | 0.048 | 4.11 | NOT CONFINED (borderline) |
| STEYERL 2012 | 878.26 | 1.59 | 20.26/8 | 0.0094 | 4.68 | NOT CONFINED |
| ARZUMANOV 2015 | 878.24 | 1.65 | 21.91/8 | 0.0051 | 4.68 | NOT CONFINED |
| PICHLMAIER 2010 | 878.28 | 1.68 | 22.62/8 | 0.0039 | 4.67 | NOT CONFINED |
| PATTIE 2018 | 878.38 | 1.72 | 23.74/8 | 0.0025 | 4.60 | NOT CONFINED |
| SEREBROV 2005 | 878.30 | 1.75 | 24.41/8 | 0.0020 | 4.64 | NOT CONFINED |
| EZHOV 2018 | 878.32 | 1.75 | 24.47/8 | 0.0019 | 4.64 | NOT CONFINED |
| WILSON 2021 | 878.32 | 1.74 | 24.13/8 | 0.0022 | 4.64 | NOT CONFINED |
| **J-PARC 2024** | 878.32 | 1.75 | 24.40/8 | 0.0020 | 4.64 | NOT CONFINED |
| P: drop YUE (BYRNE only) | 878.32 | 1.65 | 24.47/9 | 0.0036 | 2.24 | NOT CONFINED |
| P: drop BYRNE (YUE only) | 878.32 | 1.65 | 24.47/9 | 0.0036 | 4.12 | NOT CONFINED |

Only one removal flips the p(T_N) clause: SEREBROV 2018. The material-bottle subgroup (880.03 ± 0.70) sits 2.96σ above the magnetic-trap subgroup (877.81 ± 0.27). The magnetic traps are mutually consistent (p = 0.96). J-PARC's removal changes nothing. The P-vs-N tension survives every removal (2.24σ only if BYRNE alone, 4.1–4.8σ otherwise).

## Sensitivity variants (pre-registered D6)
| Variant | p(T_N) | T_PN | Verdict |
|---|---|---|---|
| S1 P = YUE only | 0.0036 | 4.12 | NOT CONFINED |
| S2 P = cited 888.0 ± 2.0 | 0.0036 | 4.75 | NOT CONFINED |
| S3 + fill-and-dump 2022 (877.1 ± 2.7) | 0.0060 | 4.66 | NOT CONFINED |
| S4 + Lunar Prospector 2025 (777.6 ± 11.7, authors: unaccounted systematics) | 1e-16 | 4.47 | NOT CONFINED (artefact of a non-competitive point) |
| S5 J-PARC with larger side error (4.35) | 0.0036 | 4.65 | NOT CONFINED; T_JB still < 2 |
| S6 UCNτ new data only (877.96 ± 0.37) | 0.010 | 4.51 | NOT CONFINED |
| S7 no J-PARC | 0.0020 | 4.64 | NOT CONFINED |

## J-PARC precision (UNDETERMINED branch not triggered; reported for the follow-up question)
J-PARC's present σ is 4.2 s (+4.35/−3.9 per side). It separates "J-PARC belongs with bottle" from "belongs with proton beam" by 2.2–2.6σ, not 3σ. The next J-PARC result decides at 3σ if σ_J ≲ **2.5 s** (|τ_P − τ_B| = 9.6 s, σ_P = 2.04 s), about 1.7 times better than now. A 5σ separation cannot be reached by J-PARC alone because it is limited by the proton-group error of 2.0 s. Caveat: J-PARC's four own conditions combine with χ²/dof = 15.8/3, "underlying cause … undetermined" (cited from 2412.19519, not recomputed). A precision gain is moot until that is understood.

## Notes and limits
- The literal rule is dominated by bottle-vs-bottle scatter that predates J-PARC, as the pre-registration disclosed (PDG's S = 1.8). The strict answer to the question as the rule defines it is NOT CONFINED. The pre-registered diagnostics say J-PARC is not what breaks "CONFINED".
- Class assignment uses the J-PARC paper's own definition for proton-counting (Byrne 1996 + Yue 2013). PDG does not average beam results.
- Asymmetric errors are symmetrised (up+down)/2. PATTIE and MUSEDINOVIC share the UCNτ apparatus (PDG treats them as independent, as I do).
- Two-group statistics treat P as two entries; 2611.29328 is theory, 2506.01682 is a systematics study that finds NIST unlikely to be affected by H₂; the user-supplied 2406.10378 is a search paper, and the UCNτ final is 2409.05560.
- No τ_c edits, no emails.

**Meaning** The 9–10 s gap sits between proton-counting beam and the bottle/electron-beam results (4.65σ), but the bottle class by itself already fails a consistency test (p = 0.001) because of the material-trap 2018 Serebrov point, so the data do not yet say that the proton-vs-everything-else split is the only fault line.
