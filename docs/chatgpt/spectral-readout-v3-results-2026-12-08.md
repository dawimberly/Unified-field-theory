# FAIL: with a ruler that passes the gate, the 3D folded block reads d_s ≈ 4 at every scale, with no small-scale 2 (PHY-128, 2026-12-08, PRELIMINARY)

Pre-registration: [spectral-readout-v3-prereg-2026-12-08.md](spectral-readout-v3-prereg-2026-12-08.md), committed and pushed as `38be999` **before any compute**, never amended. Code: [physics/spectral_readout_v3.py](physics/spectral_readout_v3.py) (readout and gate), [physics/spectral_readout_v3_stage2.py](physics/spectral_readout_v3_stage2.py) (re-measurement of the regenerated PHY-127 blocks and PHY-126 sheets with the same scripts and seeds), [physics/spectral_readout_v3_report.py](physics/spectral_readout_v3_report.py). Plot: [physics/spectral_readout_v3_2026-12-08.png](physics/spectral_readout_v3_2026-12-08.png). Raw data: `/workspace/uft-work/runs/phy128/` (not in repo). Labels: **DERIVED** (all numbers are my computation; nothing tuned; no value taken from memory), **FITTED** none, **ASSUMED** where marked. Compute about 25 minutes wall (gate about 1 minute; the block and sheet regeneration dominates; memory stayed at or below about 10 GB of 16 GB).

## Verdict
**FAIL (stage 2), after the gate PASSED.** The frozen v3 readout (non-lazy walk, even t only, small window t = 6, 8, 10, 12, large window by t_sat) recovers the engineered 2 → 4 flow, so the ruler works on a graph that has such a flow. Re-measured with that ruler, the 3D folded block reads **d_s(small) = 3.92 / 3.99** (needs [1.6, 2.2]) and **d_s(large) = 4.16 at N ≈ 2.4×10⁴** (inside [3.7, 4.3]; at N ≈ 1.1×10⁴ no valid large window). It reads about 4 at every resolved scale, as Z⁴ does. Both nulls fail. The PASS rule is not met on: small window (3.9–4.0 vs ≤ 2.2), no valid large window at N ≈ 1×10⁴, and large-window range 0.41 on one of the three N ≈ 2×10⁴ blocks.

## 1. Stage 1: gate (frozen rule; passed, but near its edges by design)
| item | value | frozen threshold | result |
|---|---|---|---|
| engineered control R = 8 (exact, D = 292, n_c = 73), small, even t = 6…12 | mean **2.16**, range 0.19 | mean ∈ [1.6, 2.2], range ≤ 0.3 | pass (0.04 from the edge) |
| control large, even t ∈ [236, 750] (t_sat capped at 3000) | mean **4.25**, range 0.28 | mean ∈ [3.7, 4.3], range ≤ 0.3 | pass (0.05 and 0.02 from the edges) |
| Z⁴ L = 13 large (N = 28 561, L window 10–26) | 3.95 (range 0.21) | as above | pass |
| Z⁴ L = 16 large (N = 65 536, L window 14–38) | 4.04 (range 0.29) | as above | pass (0.01 from the range limit) |
| Z⁴ L = 10 (reported only) | small 3.89 (0.25); no valid large window (t_hi/3.2 < 8) | – | n/a |
| discrimination: Z⁴ must FAIL the small window | L = 13: 3.82; L = 16: 3.81 | not in [1.6, 2.2] | pass (Z⁴ is read as 4D at t = 6…12) |

Control curve (even t): 2.06 (6), 2.16 (8), 2.18 (10), 2.25 (12), 2.46 (20), 3.12 (50), 3.83 (100), 4.37 (200), 4.38 (300), 4.22 (500), 4.14 (700): a 2 → 4 flow with the crossover near n_c = 73 steps, as built. Exactness check: P(2) = 0.003425 vs 1/deg_A = 0.003472 (the small gap is the B factor's own contribution). **Caveat (disclosed in the prereg):** I knew the control's curve from the PHY-127 post-hoc diagnostic when I froze S and R = 8 (two inequalities fix R), so the gate is a marginal pass. It shows the ruler can recover this engineered flow, **not** that it is unbiased on all graphs; the Z⁴ discrimination check (read 3.8, not 2) is the evidence against a bias toward 2.

## 2. Stage 2: 3D folded blocks (regenerated, same script and seeds, 3 seeds per size)
| set | graph-runs | mean N | mean degree | d_s small (window range) | d_s large (window range) | seed range small / large | passes |
|---|---|---|---|---|---|---|---|
| **folded block, target 1×10⁴** | 3 | 10 724 | 8.5 | **3.92** (0.19) | no valid L (t_sat 74–80, t_hi/3.2 < 8) | 0.20 / – | 0/3 |
| **folded block, target 2×10⁴** | 3 | 24 214 | 8.5 | **3.99** (0.23) | **4.16** (0.24) | 0.15 / 0.17 | 0/3 |
| null A (random stacking order), 1×10⁴ / 2×10⁴ | 3 + 3 | 10 724 / 24 214 | 20.0 / 21.7 | 7.25 / 8.08 (a window exists for only 1 of 3 and 3 of 3 graphs; the other graphs have none) | no valid L | – | 0/6 |
| null B (random cell placement), 1×10⁴ / 2×10⁴ | 3 + 3 | 10 724 / 24 214 | 22.7 / 25.8 | no valid small window (saturates before t = 12) | no valid L | – | 0/6 |
| face adjacency only (ablation) 1×10⁴ / 2×10⁴ | 3 + 3 | 10 724 / 24 214 | 5.7 / 5.8 | 2.54 / 2.72 (0.05 / 0.09) | 2.76 / 2.77 (0.15 / 0.12) | 0.37 / 0.21 (1×10⁴), 0.11 / 0.12 (2×10⁴) | 0/6 |

Per-seed folded block (small mean, range; large mean, range): 1×10⁴: (3.83, 0.09), (3.92, 0.23), (4.02, 0.25), large invalid; 2×10⁴: (3.94, 0.15; 4.05, 0.14), (4.09, 0.27; 4.22, 0.17), (3.96, 0.27; 4.21, **0.41**). d_H (reported only): 3.84 and 3.76 on the two 2×10⁴ graphs where defined. Folded-block curve (seed 0, 2×10⁴), even t: 3.27 (2), 3.46 (4), 3.84 (6), 3.96 (8), 3.97 (10), 3.99 (12), 4.02 (16), 4.04 (20), 4.11 (30), 4.17 (40), 4.33 (60). **No scale in the resolved range reads below 3.2, and the value at t = 2 (3.27) is not 2 either**, so the failure is not caused by where the small window sits.

Nulls: the null graphs have mean degree 20–26 and saturate by t ≈ 12–22 (t_sat), so the large window is invalid for all of them, and their small windows read 7–8 or do not exist. Both nulls fail (0 of 12 passes); the folded block differs from them by having a stable plateau, as in PHY-127.

## 3. 2D sheets (PHY-126 regenerated), what they read now
| set | graph-runs | mean N | d_s small (window range) | d_s large (window range) | seed range small / large | d_H |
|---|---|---|---|---|---|---|
| **folded sheet, 1×10⁴** | 5 | 11 698 | **2.84** (0.14) | **3.17** (0.23) | 0.18 / 0.14 | 2.69–3.04 |
| **folded sheet, 3×10⁴** | 5 | 33 689 | **2.86** (0.13) | **3.20** (0.22) | 0.15 / 0.24 | 3.13–3.40 |
| null A / null B (1×10⁴, 3×10⁴) | 5 + 5 each | 11 698 / 33 689 | 6.7–8.0 | no valid L (t_sat 16–22) | – | – |
| crease pattern only (planar) | 2 + 2 | 12 167 / 37 050 | 1.83 / 1.82 | 1.92 / 1.93 | 0.03–0.07 | – |

Under the v3 ruler the 2D sheet reads about 2.5 at t = 2, 2.85 at t = 6–12, 3.0 at t ≈ 30, 3.2–3.35 at t ≈ 60–100: a **slow rise to about 3, never near 2** (the PHY-126 "3.0 plateau" holds, now without the lazy artefact), and the planar crease graph alone reads 1.8–1.9, as the by-construction argument said (≤ 2). So the pattern is the same as in 3D: folded n-dimensional solid = (n + 1)-dimensional spectral dimension at large scale, and about n + 1 − (0–0.3) at small scale.

## 4. What it means
With a ruler that demonstrably recovers a 2 → 4 flow (and reads Z⁴ as 4D, not 2), the folded 3D block is a 4D-like object at every resolved scale (3.3 at t = 2, 3.9–4.0 at t = 6–12, 4.2 at the large window): **flat folding gives the large-scale 4 but no dynamical reduction to 2 at small scale**, so it does not reproduce the CDT / asymptotic-safety 4 → 2 profile. The fold construction is closed as a candidate for that profile (PHY-126, 127, 128: 3.0, 4.0, no small-scale 2).

## 5. NEW AVENUE (concrete) and caveats
- **Avenue:** the "(n + 1) rule", folding an n-dimensional solid gives d_s ≈ n + 1 at large scale with a smooth rise, is a clean, reproducible property of folded-state graphs (face adjacency alone gives about n, contacts add 1). A genuine small-scale 2 would need a mechanism that removes dimensions at short scale (a graph whose UV cell structure is lower-dimensional than its IR structure, e.g. a hierarchical or multi-scale stacking), not repeated reflections. If Dan wants to continue, the next sharp question is whether any **multi-scale construction with a known 2 → 4 profile, built from folds (folds of different scales or folds with a size-dependent crease density), passes the frozen gate and the same windows**; this is a different system and is not run here.
- **Caveats (PRELIMINARY):** (i) the gate is marginal by construction (control values within 0.02–0.05 of the thresholds; Z⁴ L = 16 range 0.29 vs 0.3); (ii) the blocks are compact (t_sat 74–122), so at N ≈ 1×10⁴ there is no valid large window and at N ≈ 2×10⁴ the large windows are short (t ≈ 8–30); (iii) the readout here is a single non-lazy even-t walk with 64 sources, not the continuous-time heat kernel; (iv) layer contact in 3D uses sampled containment (PHY-127 caveats unchanged); (v) one fold-plane distribution and two particular nulls; (vi) no independent review yet.
