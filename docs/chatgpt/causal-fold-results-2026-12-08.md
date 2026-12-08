# FAIL: the forward (causal) contact rule barely changes the folded block; it still reads d_s ≈ 4 at every scale, no small-scale 2 (PHY-129, 2026-12-08, PRELIMINARY)

Pre-registration: [causal-fold-prereg-2026-12-08.md](causal-fold-prereg-2026-12-08.md), committed and pushed as `c381637` **before any compute**, never amended. Code: [physics/causal_fold.py](physics/causal_fold.py) (generations, causal filter, nulls; reuses the PHY-126/127 fold scripts unchanged), [physics/causal_fold_report.py](physics/causal_fold_report.py); ruler: [physics/spectral_readout_v3.py](physics/spectral_readout_v3.py) (frozen v3, unchanged). Plot: [physics/causal_fold_2026-12-08.png](physics/causal_fold_2026-12-08.png). Raw data: `/workspace/uft-work/runs/phy129/` (not in repo). Labels: **DERIVED** (all numbers are my computation, no tuning, nothing from memory), **ASSUMED** (the CDT analogy, the expectation in the prereg), **FITTED** none. Compute about 15 minutes wall; memory peak about 10 GB of 16 GB.

## Verdict
**FAIL.** Gate re-run passed identically to PHY-128. The causal 3D block reads **small 3.78 / 3.93** (needs [1.6, 2.2]) and **large 3.95 (only 1 of 3 graphs has a valid large window at N ≈ 1×10⁴) / 4.13 (N ≈ 2.4×10⁴)**. Both nulls also fail. **The arrow changed almost nothing:** the causal rule keeps 87–90 % of the contacts, because folding already makes contacts almost only between cells of the same or adjacent fold generations, and the d_s curve moves down by 0.03–0.14 relative to the acausal baseline, within the seed spread.

## 1. Gate (code-path sanity check, frozen v3)
Engineered control R = 8: small 2.16 (range 0.19), large 4.25 (range 0.28): **pass**. Z⁴ L = 13 / 16 large: 3.95 (0.21) / 4.04 (0.29): **pass**. Z⁴ small: 3.82 / 3.81, not 2: **pass**. All identical to PHY-128.

## 2. 3D block (primary; seeds 0–2, targets 1×10⁴ and 2×10⁴; same blocks as PHY-128)
| graph | mean N | mean degree | contacts kept | d_s small (window range) | d_s large (window range) | seed range small / large | passes |
|---|---|---|---|---|---|---|---|
| **causal (|Δg| ≤ 1), 1×10⁴** | 10 724 | 8.13 | 0.87 | **3.78** (0.19) | 3.95 (0.16), **2 of 3 no valid L** | 0.13 / – | 0/3 |
| **causal, 2×10⁴** | 24 214 | 8.23 | 0.90 | **3.93** (0.26) | **4.13** (0.25) | 0.21 / 0.21 | 0/3 |
| null 1 acausal (= PHY-128 baseline), 1×10⁴ | 10 724 | 8.54 | 1.00 | 3.92 (0.19) | no valid L (3 of 3) | 0.20 / – | 0/3 |
| null 1 acausal, 2×10⁴ | 24 214 | 8.51 | 1.00 | 3.99 (0.23) | 4.16 (0.24) | 0.15 / 0.17 | 0/3 |
| null 2 random generation labels, 1×10⁴ | 10 724 | 7.16 | 0.52 | 3.74 (0.29) | 3.93 (0.32) | 0.29 / 0.25 | 0/3 |
| null 2 random generation labels, 2×10⁴ | 24 214 | 7.41 | 0.59 | 3.90 (0.35) | 4.17 (0.29) | 0.14 / 0.07 | 0/3 |
| face adjacency only (ablation), 1×10⁴ / 2×10⁴ | 10 724 / 24 214 | 5.7 / 5.8 | 0 | 2.54 / 2.72 | 2.76 / 2.77 | – | 0/6 |

Null 1 reproduces the PHY-128 block numbers exactly (same seeds and code), which checks the regeneration. Per-seed causal (small; large): 1×10⁴: 3.71; invalid L | 3.81; invalid L | 3.84; 3.95. 2×10⁴: 3.83; 4.02 | 4.04 (range 0.34); 4.23 | 3.91; 4.15 (range 0.37). Curve, causal, seed 0, 2×10⁴ (even t): 3.19 (2), 3.36 (4), 3.72 (6), 3.85 (8), 3.86 (10), 3.90 (12), 4.00 (20), 4.10 (30), 4.16 (40), 4.28 (60); acausal baseline at the same t: 3.27, 3.46, 3.84, 3.96, 3.97, 3.99, 4.04, 4.11, 4.17, 4.33. **No t reads below 3.0 in any 3D variant with contacts.**
Generations: 29–36 folds per block; the latest generation holds 5–70 % of the cells and the last three generations 64–86 % (median generation = last or second-to-last). So most cells are young, and stacked neighbours are mostly from the same or the previous fold: the |Δg| ≤ 1 filter removes only 10–13 % of contacts. Null 2 (random labels, same histogram) removes 41–48 %, yet it too stays at 3.7–3.9 small, 3.9–4.2 large.

## 3. 2D sheet (secondary; seeds 0–2, targets 1×10⁴ and 3×10⁴)
| graph | mean N | contacts kept | d_s small (range) | d_s large (range) |
|---|---|---|---|---|
| **causal, 1×10⁴ / 3×10⁴** | 11 840 / 34 920 | 0.95 / 0.98 | 2.86 / 2.80 (0.16 / 0.11) | 3.15 / 3.21 (0.21 / 0.24) |
| null 1 acausal | same | 1.00 | 2.88 / 2.82 | 3.18 / 3.23 |
| null 2 random labels | same | 0.51 / 0.65 | 2.86 / 2.83 | 3.16 / 3.21 |
| crease only | same | 0 | 1.85 / 1.83 | 1.91 / 1.91 |

Same picture as 3D: causal = acausal within 0.03, about 2.8 → 3.2, never near 2.

## 4. Did the arrow do anything? No (DERIVED)
- The causal and acausal graphs differ by 0.03–0.14 in d_s, which is inside the seed spread (0.13–0.21), and **all three contact variants (causal, acausal, random-label) read the same 3.7–4.0 small, 3.9–4.2 large**, far from 2 at small scale. Only removing contacts altogether (face adjacency alone) lowers d_s, to about 2.7 (3D) and 1.85 (2D), with no 4 at large scale.
- Reason: repeated reflections make stacking contacts generational by themselves (the newest cut pieces are folded onto each other), so a "same or previous generation" rule is close to a no-op for folds. The arrow defined this way does not act on the geometry the way CDT's causal gluing does.

## 5. What it means, and the concrete next avenue
Enforcing a forward order on contacts does not turn folding into a 4 → 2 system: the folded block is about 4-dimensional at every resolved scale with or without the arrow. The fold line (PHY-126 to 129) now has a consistent answer: folding an n-dimensional solid gives d_s ≈ n + 1 at large scale and no small-scale 2, and adding the arrow on contacts does not change that.
**NEW AVENUE (concrete, not run):** the arrow here only filtered contacts. CDT's arrow constrains how the **pieces themselves** are glued (each simplex spans exactly two adjacent slices), so the analogue would apply the causal rule to the **crease adjacency as well** (a cell may glue only to cells one generation apart), which changes the solid's own connectivity. That is a different construction with a real chance of a different answer; it needs its own prereg and the same gate.
**Caveats (PRELIMINARY):** the blocks are compact (t_sat 82–130), so at N ≈ 1×10⁴ 2 of 3 causal graphs have no valid large window; 3 seeds per size; sampled contacts (PHY-127 caveats); one generation definition (last cut); no independent review yet.
