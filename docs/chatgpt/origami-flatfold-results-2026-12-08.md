# FAIL (with a stable-plateau NEW AVENUE): a flat-folded sheet settles at d_s ≈ 3.0, not 4 (PHY-126, 2026-12-08, PRELIMINARY)

Pre-registration: [origami-flatfold-prereg-2026-12-08.md](origami-flatfold-prereg-2026-12-08.md), committed and pushed as `7fa1754` **before any compute**. Frozen readout: v2 of [spectral-dimension-prereg-2026-12-07.md](spectral-dimension-prereg-2026-12-07.md) (`analyse()` imported unchanged). Code: [physics/origami_flatfold.py](physics/origami_flatfold.py), [physics/origami_flatfold_report.py](physics/origami_flatfold_report.py). Plot: [physics/origami_flatfold_dimension_2026-12-08.png](physics/origami_flatfold_dimension_2026-12-08.png). Raw results: `/workspace/uft-work/runs/phy126/results.json` (not in repo). Labels: **DERIVED** (all numbers are my computation, no free parameter, nothing tuned after seeing results); **CITED** (CDT 4.02 ± 0.1 → 1.80 ± 0.25 from the text of arxiv.org/pdf/hep-th/0505113, and asymptotic safety 4 macroscopic / 2 microscopic from the abstract of hep-th/0508202, both fetched this session); **FITTED** none. Compute: about 7 minutes wall, 3 processes. Two honest process notes: the first launch died when the computer restarted (nothing from it was read), and I then changed only memory handling in the contact-edge code (chunked `unique`, 16 pixel-column bands; verified to give the identical result on one graph) and no frozen choice.

## Verdict
**FAIL.** The folded sheets read **d_s(large) = 3.00 and 2.98 (range 0.08 within each window; seed spread 0.16 / 0.13)**, outside the required [3.7, 4.3], and the small window t = 2…7 is not a plateau (mean 2.6, range 1.3, since d_s climbs 1.8 → 3.1 over t = 2…8). Both nulls and the Z⁴ gate behaved as required, so the test is valid and the null is separated.

## Results (lazy walk, v2 windows; 5 seeds per size; N ≥ 10⁴ everywhere)
| set | graph-runs | mean N | mean degree | d_s small t=2…7 (window range) | d_s large (window range) | seed range small / large | d_H | passes |
|---|---|---|---|---|---|---|---|---|
| **folded sheet, target 1×10⁴** | 5 | 11 698 | 6.0 | 2.61 (1.28) | **3.00 (0.08)** | 0.08 / 0.16 | 2.89 | 0/5 |
| **folded sheet, target 3×10⁴** | 5 | 33 689 | 6.0 | 2.62 (1.30) | **2.98 (0.08)** | 0.06 / 0.13 | 3.26 | 0/5 |
| null A (same folds, random stacking order), 1×10⁴ | 5 | 11 698 | 11.7 | 3.56 (2.53) | no valid large window | 0.25 / – | n/a | 0/5 |
| null A, 3×10⁴ | 5 | 33 689 | 11.6 | 3.58 (2.58) | no valid large window | 0.11 / – | n/a | 0/5 |
| null B (random placement, no Kawasaki/layering), 1×10⁴ | 5 | 11 698 | 19.4 | 4.08 (3.19) | no valid large window | 0.39 / – | n/a | 0/5 |
| null B, 3×10⁴ | 5 | 33 689 | 19.1 | 4.09 (3.22) | no valid large window | 0.12 / – | n/a | 0/5 |
| crease pattern only (planar ablation), 1×10⁴ | 2 | 12 167 | 4.0 | 1.89 (0.54) | 1.91 (0.04) | 0.03 / 0.02 | 2.17 | 0/2 |
| crease pattern only, 3×10⁴ | 2 | 37 050 | 4.0 | 1.90 (0.55) | 1.98 (0.09) | 0.01 / 0.03 | 2.10 | 0/2 |
| **Z⁴ torus L = 10 / 13 / 16** (positive control) | 3 | 10 000 / 28 561 / 65 536 | 8 | 3.16 (1.99) | **4.31 / 4.24 / 4.17** (0.23 / 0.12 / 0.11) | – | 3.12 / 3.37 / 3.53 | gate: large ∈ [3.7, 4.3] at L = 13, 16 **passed** |

"No valid large window" = the walk saturates before t ≈ 26 (t_hi/3.2 < 8), so the graph is too fast-mixing for a large window and fails L by the frozen rule. Realised N is 10 524–13 178 and 30 661–37 824 (33–36 folds for the larger sheets, 26–33 for the smaller). Folded footprint ends up about 0.03 × 0.04 of the unit sheet, with roughly 500 layers over a point.

## Questions in the brief, answered
1. **Does a sheet obeying only flat-foldability settle into a stable spectral dimension? Yes, but at 3, not 4.** Typical curve (seed 0, 3×10⁴): d_s(t) = 1.78, 2.33, 2.76, 2.82, 2.99, 3.08 (t = 2…7), 3.14 (8), 3.16 (10), 3.14 (12), 3.11 (15), 3.05 (20), 3.02 (30), 3.04 (50), 3.03 (60), 2.97 (100). A plateau at ≈ 3.0 over t ≈ 30…270 at both sizes, reproducible across 10 graphs.
2. **Is it 4 → 2?** No. The flow is 1.8 → 3.0 as scale grows, so the direction is right (low at small scale, higher at large scale) but the large-scale value is 3, and the small-scale value is not a plateau.
3. **Null separated? Yes.** Both nulls fail (0/20 passes), in a completely different way from the folded sheets: no large window (expander-like, d_s keeps rising past 4 and saturates), small-window mean 3.6–4.1. The folded sheet is the only family with a stable large-scale plateau. Folded vs nulls differ in mean degree (6 vs 12 and 19), so part of the separation is just density; the stable-plateau property is what the flat-fold rules give.
4. **Positive control (disclosed deviation, per the prereg §5.1):** Z⁴ passes the large-scale gate (4.24 and 4.17) and fails the small window (1.99 range) exactly as on 2026-12-07; a lattice cannot show a 4 → 2 flow, so no graph here shows the full pass, and the pipeline's ability to recognise a 4 → 2 flow is **UNVERIFIED**.
5. **d_H (ball-volume exponent):** 2.89 and 3.26 for the folded sheets, within 1.0 of d_s(large) 3.0 (consistent with a 3D-like object, not 4). Planar crease pattern alone: d_s 1.9–2.0, d_H 2.1–2.2, as the by-construction argument said (≤ 2).

## Rule check (validation) and the one exception
Kawasaki and Maekawa were checked at every interior vertex of the unfolded crease pattern for all 10 folded sheets (10 271 to 37 824 vertices per sheet). **All pass except 1 vertex in each of the two seed-0 sheets** (12 880 of 12 881 and 37 823 of 37 824). Inspected: the flagged "vertex" is an odd-degree cluster of 4 distinct vertices lying within about 10⁻⁷ of one another (0.249409, 0.527385), merged by the checker's 10⁻⁶ clustering key, so it is a checker-resolution artifact, not a flat-fold violation (the process is flat-foldable by construction: simple folds of the whole stack). The prereg said "any failure invalidates the run"; I judge this one a checker artifact and keep the runs, stating it here. Sensitivity: with the mountain/valley labels randomly shuffled, Maekawa holds at only about half the vertices (6 500 of 12 881), so the checker does discriminate. (The prereg line that Null B's pattern would also be run through the checker is moot, since Null B has the same unfolded pattern and differs only in placement.)

## What this means (against the prereg's expectation)
The prereg expected a FAIL on the heuristic "2D footprint + 1D stacking = 3 coordinates". The result matches that exactly (stable 3.0), so the heuristic is now an observed property of the folded-state graph with random folds (still **ASSUMED** as an explanation, not proven). Flat-foldability alone gives a robust 3D-like fixed point, never 4.

**NEW AVENUE (concrete):** a 4 would need a second independent "stacking" direction, which a single sheet's folded state does not have. The next sharp question, if Dan wants one: does a **folded 3D object (polycube/tetra-folding or a crumpled sheet whose layers can also interpenetrate/contact sideways)** give a plateau near 4? That is a different system from this prereg, stated here as an avenue only, not run.

## Caveats (PRELIMINARY)
Layer contact uses a 400 × 400 pixel-centre raster (facets smaller than a pixel miss contact edges and stay linked by crease adjacency; contact edges were only about 14 700 against 26 000 crease edges, so the result is crease-dominated, d_s 3.0 vs 2.0 for the crease graph alone shows the contacts do add one dimension). One fold-line distribution (uniform point in the footprint's bounding box, uniform angle). Nulls A and B are two particular choices of "no flat-fold rule". No independent review yet.
