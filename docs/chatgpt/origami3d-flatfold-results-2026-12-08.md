# FAIL (large scale reaches d_s ≈ 4.0 as predicted, but no small-scale 2 and the positive control failed): 3D block folded flat (PHY-127, 2026-12-08, PRELIMINARY)

Pre-registration: [origami3d-flatfold-prereg-2026-12-08.md](origami3d-flatfold-prereg-2026-12-08.md), committed and pushed as `777e853` **before any compute**, never amended. Frozen readout: v2 of [spectral-dimension-prereg-2026-12-07.md](spectral-dimension-prereg-2026-12-07.md), `analyse()` imported unchanged. Code: [physics/origami3d_flatfold.py](physics/origami3d_flatfold.py), [physics/origami3d_poscontrol.py](physics/origami3d_poscontrol.py), [physics/origami3d_report.py](physics/origami3d_report.py). Plot: [physics/origami3d_flatfold_dimension_2026-12-08.png](physics/origami3d_flatfold_dimension_2026-12-08.png). Raw data: `/workspace/uft-work/runs/phy127/` (not in repo). Labels: **DERIVED** (all numbers are my computation; nothing tuned; no free parameter fitted), **CITED** (only the CDT/asymptotic-safety targets, already fetched in PHY-126), **FITTED** none, **ASSUMED** where marked. Compute about 25 minutes wall (over the 10–15 minute target: a 3D block build plus exact convex-containment contacts is slower than the 2D raster; one process-memory restart, see process notes).

## Verdict
**FAIL.** Folded 3D blocks read **d_s(large) = 4.01 (N ≈ 1.1×10⁴) and 4.06 (N ≈ 2.4×10⁴)**, inside [3.7, 4.3], with the two sizes agreeing within 0.05 and seed range 0.28 / 0.27 (≤ 0.3). So the naive prediction "3D footprint + 1D stacking = 4" **holds at large scale**. It fails the PASS rule on four other criteria: (1) **no small-scale 2**: the small window t = 2…7 reads 3.10 / 3.12 with range 1.9 (d_s climbs 1.94 → 3.83 over t = 2…7, not a plateau; same curve as Z⁴); (2) the large window range is 0.36 and 0.31 for two of the six graphs (> 0.3); (3) **d_H is undefined for 4 of 6 graphs** (the graphs are too compact: median eccentricity about 12, so fewer than 3 integer radii in the frozen d_H range), and 3.76–3.84 for the other 2, so the d_H check is not met on 4 of 6; (4) **the positive control did not pass** (see §3), so the readout is not validated for a 2 → 4 profile and a block pass would not have been accepted. Nulls A and B both fail and the test is valid on the large-scale side.

## 1. Results (lazy walk, v2 windows, 3 seeds per size; N ≥ 10⁴ everywhere)
| set | graph-runs | mean N | mean degree | d_s small t=2…7 (window range) | d_s large (window range) | seed range small / large | d_H | passes |
|---|---|---|---|---|---|---|---|---|
| **folded block, target 1×10⁴** | 3 | 10 724 | 8.5 | 3.10 (1.87) | **4.01 (0.22)** | 0.01 / 0.28 | undefined (0/3) | 0/3 |
| **folded block, target 2×10⁴** | 3 | 24 214 | 8.5 | 3.12 (1.92) | **4.06 (0.26)** | 0.06 / 0.27 | 3.80 (2 of 3 defined) | 0/3 |
| null A (same folds, random stacking order), 1×10⁴ | 3 | 10 724 | 20.0 | 4.19 (3.42) | no valid large window | 0.08 / – | n/a | 0/3 |
| null A, 2×10⁴ | 3 | 24 214 | 21.7 | 4.28 (3.55) | no valid large window | 0.12 / – | n/a | 0/3 |
| null B (random cell placement), 1×10⁴ | 3 | 10 724 | 22.7 | 4.36 (3.77) | no valid large window | 0.19 / – | n/a | 0/3 |
| null B, 2×10⁴ | 3 | 24 214 | 25.8 | 4.45 (3.91) | no valid large window | 0.07 / – | n/a | 0/3 |
| face adjacency only (ablation) 1×10⁴ / 2×10⁴ | 3 + 3 | 10 724 / 24 214 | 5.7 / 5.8 | 2.50 / 2.53 (1.17 / 1.22) | 2.74 / 2.78 (0.12 / 0.14) | 0.05 / 0.04 (small), 0.18 / 0.09 (large) | 3.07 / 3.10 | 0/6 |
| **Z⁴ torus L = 10 / 13 / 16** | 3 | 10 000 / 28 561 / 65 536 | 8 | 3.16 (1.99) | **4.31 / 4.24 / 4.17** (0.23 / 0.12 / 0.11) | – | 3.12 / 3.37 / 3.53 | gate (large at L = 13, 16): **passed** |

Per-seed folded block (large mean, window range): 1×10⁴: 3.84 (0.36), 4.07 (0.15), 4.11 (0.15); 2×10⁴: 3.93 (0.31), 4.20 (0.28), 4.06 (0.18). Realised N 10 066–11 926 and 21 617–29 251 (29–32 and 31–36 folds; 0–8 slivers dropped per block). Non-lazy sensitivity (cannot create a pass): small 3.5, large 4.0–4.5, with d_s = 3.2–3.3 already at t = 2, so there is no small-scale 2 under that walk either.

**Notable observation (DERIVED):** the folded-block d_s(t) curve is almost the same curve as Z⁴: 1.94, 2.64, 3.25, 3.35, 3.63, 3.83 (t = 2…7), 4.0–4.3 plateau from t ≈ 8 to the end of the window. Under this readout the folded block looks like a 4D lattice at every scale. Face adjacency alone gives d_s ≈ 2.8, d_H ≈ 3.1 (≤ 3 by construction, as the prereg said), and the contacts add about one dimension: 2.8 → 4.0, the same step as PHY-126 (2.0 → 3.0).

## 2. Validity checks (the 3D analogue of flat-foldability)
For all 6 blocks: **C1 piecewise isometry** max error 1.8×10⁻¹⁵ to 4.7×10⁻¹⁵ (limit 10⁻⁸); **C2 gluing continuity** max spread 1.7×10⁻¹⁴ to 5.0×10⁻¹⁴ (limit 10⁻⁶); **C3 orientation alternation** 0 violations across 28 316–86 202 crease-face pairs per block. All clean. Sensitivity: with Null B's random placement the same C2 test fails (spread 0.39–0.47), so the checker can fail. The stacking order is a total order by construction (disclosed: C1–C3 do not test it).

## 3. Positive control (the new item): FAILED, with a clear diagnosis
Construction and exact computation per the prereg §5.5 (Cartesian product of a 1024² box-kernel torus and a 64² square torus; the return probability is exact via factorisation; frozen v2 readout, windows [235, 750] because t_sat hit the cap). All four frozen candidates fail the small window:

| R (deg of A) | d_s small t=2…7 (range) | d_s large [235, 750] (range) | passes |
|---|---|---|---|
| 3 (48) | 4.42 (2.94) | 4.06 (0.10) | no (small) |
| 5 (120) | 5.05 (4.14) | 4.21 (0.30, at the limit) | no (small) |
| 8 (288) | 5.52 (5.28) | 4.34 (0.40) | no (small, large) |
| 12 (624) | 5.79 (6.01) | 3.92 (1.09) | no (small, large) |

**Why (DERIVED):** the lazy walk's stay-put term 2⁻ᵗ dominates the return probability at t = 2…7 whenever the diffusive return probability is small (high degree), so P(t) falls exponentially and the readout reads d_s of 4–6 there, a **readout artefact, not a property of the graph**. The same artefact is why Z⁴ reads 1.9 → 4 at small t and the folded blocks follow it. Past t ≈ 20 the control does show a 2 → 4 flow in the frozen lazy readout (R = 12: about 2.2–2.4 at t = 20–50 rising to about 4.4 by t = 500; plot, right panel).
**Post-hoc diagnostic (not frozen, cannot create a pass, labelled as such):** the same control with the **non-lazy** walk (even t) reads small 2.88 / 2.46 / 2.28 / 2.20 and large 4.02 / 4.08 / 4.25 / 4.33 for R = 3 / 5 / 8 / 12, with curves such as R = 12: 2.40 (t=2), 1.98 (6), 2.09 (12), 2.57 (50), 3.07 (100), 3.77 (200), 4.16 (300), 4.41 (500). So a readout without the laziness artefact does see the engineered 2 → 4 flow, but even there the ranges (0.3–0.5) exceed the frozen ≤ 0.3. **Gap status: not closed.** The frozen small window cannot return a 2 for any high-degree graph, and the lazy walk is the cause.

## 4. What it means
Flat-folding a 3D block gives a robust large-scale d_s ≈ 4.0 (n + 1 for an n-dimensional solid: 2D paper gave 3.0, 3D block gives 4.0), a reproducible plateau that Z⁴ also shows, and the nulls (random stacking, random placement) have no large plateau at all, so the flat-fold structure is what produces it. **But this is not a 4 → 2 flow:** the small-scale side is the same lattice-like artefact as Z⁴ (1.9 → 4), so under the frozen readout the folded block is indistinguishable from a 4D lattice, and the readout itself cannot show a "2 at small scale" for a control built to have one.

## 5. NEW AVENUE (concrete)
The blocker is now the **readout**, not the folded object. The next sharp question: with a **non-lazy (or continuous-time) walk and a pre-registered window rule that the engineered control passes**, does the folded block's small-scale d_s fall below 3 (the non-lazy sensitivity already says 3.2–3.5 at t = 2…7, so the expected answer is no)? If Dan wants to continue the fold line at all, run that, not another geometry.

## 6. Caveats and process notes (PRELIMINARY)
- Layer contact uses K = 3 interior sample points per cell with exact convex containment (the raster is infeasible in 3D), so contacts between cells that overlap only in unsampled volume are missed; contact edges (17 000–47 000) are a minority of edges next to face-adjacency edges (28 000–86 000). Contact sampling is chunked by points to bound memory; that is exact (each point independent).
- The graphs are compact (median eccentricity about 12; t_sat 138–231), so large windows are short (t ≈ 11–57) and d_H is often undefined; the frozen d_H rule is therefore not informative for these sizes.
- Run history: the first batch of 1×10⁴ blocks (3 jobs) completed; the 2×10⁴ jobs pushed the box to about 15 GB of 16 GB (3 processes, large coverage chunks), so I killed that batch before it finished and re-ran only the 2×10⁴ jobs with smaller point chunks (memory change only; the 1×10⁴ results come from the first batch, the 2×10⁴ from the second). A single debugging run of seed 0 at 1×10⁴ was seen before the batch (large 3.84, as in the table). Nothing frozen changed.
- One fold-plane distribution, 3 seeds per size, two particular null choices. No independent review yet.
