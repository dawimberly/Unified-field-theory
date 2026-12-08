# Pre-registration: does a flat-foldable sheet, creased over and over, settle into a stable spectral dimension 4 → 2? (PHY-126, 2026-12-08, written and committed before any compute; PRELIMINARY)

Run under [METHODS.md](METHODS.md). Labels: DERIVED, ASSUMED, CITED, FITTED (none), UNVERIFIED. Readout is the frozen one of [spectral-dimension-prereg-2026-12-07.md](spectral-dimension-prereg-2026-12-07.md) (v2), which I read for this document; its pipeline code ([physics/spectral_dim_pipeline.py](physics/spectral_dim_pipeline.py)) is imported unchanged.

**Sharp question.** Does a sheet that obeys only the flat-foldability rules, creased over and over, give a graph whose spectral dimension d_s settles at about 4 at large scale and about 2 at small scale (a stable 4 → 2 profile)?

**Target (CITED, fetched this session from arxiv.org/pdf/hep-th/0505113):** CDT, Ambjørn–Jurkiewicz–Loll, d_s(σ=∞) = 4.02 ± 0.1 and d_s(σ=0) = 1.80 ± 0.25. **Asymptotic safety (CITED, abstract of [hep-th/0508202](https://arxiv.org/abs/hep-th/0508202) fetched this session):** spectral dimension 2 microscopically and 4 macroscopically. No other literature number is used.

## 1. The rules (what "flat-foldable" means here)
- **Maekawa:** at every interior vertex of the crease pattern, |M − V| = 2.
- **Kawasaki:** at every interior vertex, the alternating angles sum to 180°.
- **Layer rule (the third, implicit one):** the folded state needs a consistent stacking order of facets, with no facet passing through another. Maekawa and Kawasaki are necessary, not sufficient; the stacking order is what makes a crease pattern truly flat-foldable. Enforced by construction (§3).

## 2. Honesty check, written before compute: which graph, and why not the crease pattern
- The **crease pattern on the unfolded sheet is a planar graph**: facets are the faces of a planar line arrangement in a square, and facet adjacency across creases is its planar dual. A planar graph embedded with bounded geometry has d_s ≤ 2 by construction, so measuring it would fail trivially. I report it only as an ablation ("crease-only graph", cannot pass), to show that the contact edges are what the test is about.
- **The meaningful object is the FOLDED STATE.** Graph G_fold: **nodes = facets** (faces of the crease pattern, convex polygons); **edges = (a) crease adjacency** (two facets share a positive-length segment of the unfolded pattern) **plus (b) layer contact** (two facets lie directly on top of one another, adjacent in the stacking order, at a point of the folded footprint).
- **Can I argue before compute that even G_fold cannot reach d_s ≈ 4 by construction? Partly, not rigorously.** Heuristic argument (ASSUMED, not a proof): the folded state lives in a 2D footprint with a 1D stacking order, so the facets sit in an effectively 2 + 1 = 3 coordinate space; a graph that looks geometric at some scale in 3 coordinates gives d_s ≤ 3 there, and a graph that does not look geometric (facets as large as the footprint, so each facet touches many facets in the next layer) is a high-degree small-world graph that saturates in a few steps and has no large window at all. Neither route reaches a stable 4. The weakness: contact graphs with unbounded degree can in principle give any value, and I have no theorem excluding 4. So this is **recorded as the expectation (FAIL), not as the result**, and the coarse compute below decides.

## 3. Folding process (frozen)
- **Sheet:** unit square, one-sided colour (front/back tracked), facets start as one polygon.
- **One fold step (full-sheet flat fold of the whole current stack):** draw a line through a point uniform in the axis-aligned bounding box of the current folded footprint, direction uniform in [0, π); redraw until it strictly cuts at least one facet. Every facet crossed by the line is split in two along it (new crease). The facets on the positive side of the line are **reflected** across it (orientation flips) and placed as a block on **top or bottom of the stack with probability ½ each** (that choice is the random mountain/valley choice), in reversed layer order, as in a real simple fold of the whole stack. The facets on the other side stay.
- **Why the result is flat-foldable:** a simple fold of a flat-folded stack along one line is always a valid flat-folded state, and the stack is kept as a total order of facets (each fold keeps the old order on one side and puts the reversed old order of the other side above or below it). So the layer rule holds by construction; Maekawa and Kawasaki are then **checked, not assumed** (§5).
- **M/V of each crease** is recorded at creation: mountain if the facet that ends on top at that crease has its front side up, valley otherwise.
- **Stopping:** fold until the number of facets first reaches the target size; sizes **N ≈ 1×10⁴ and 3×10⁴ (N ≥ 10⁴ always; doubling per fold means the realised N lies between target and about 2× target and is reported)**. **5 seeds per size** (seeds 0–4). No parameter is tuned.
- **Footprint raster for layer contact (DERIVED approximation, ASSUMED adequate):** the folded footprint's bounding square is sampled on a **400 × 400 grid of pixel centres**; at each pixel the facets covering it are sorted by stack rank and consecutive facets get a contact edge. Facets smaller than a pixel can miss contact edges (they stay connected by crease adjacency). Graph: unweighted, no self-loops, largest connected component.
- **Crease adjacency** is computed exactly from the unfolded polygons (edge pieces carry crease id and parameter interval; two facets are adjacent if their intervals on the same crease overlap).

## 4. Graph measured and readout (frozen, identical to v2)
Lazy random walk W = (I + D⁻¹A)/2, return probability averaged over 64 random sources minus the stationary part, d_s(t) from the v2 estimator, t_sat = first t with P(t) ≤ 2/N (cap 3000). **Small window t = 2…7; large window [t_hi/3.2, t_hi], t_hi = 0.25 t_sat, valid only if t_hi/3.2 ≥ 8** (otherwise the graph fails the large window, as "too small or too fast-mixing"). Also reported: the non-lazy walk (sensitivity, cannot create a PASS) and **d_H**, the ball-volume growth exponent (16 sources, r ∈ [r_max/3, r_max], r_max = 0.3 × median eccentricity). All code is the v2 `analyse()`.

## 5. Controls and checks
1. **Positive control Z⁴ (disclosed deviation from the brief).** The brief says Z⁴ must pass. I know from the 2026-12-07 result ([results](spectral-dimension-results-2026-12-07.md)) that the Z⁴ torus passes the large window (4.17–4.24 at L = 13, 16) but **fails the small window** (d_s rises 1.9 → 4.2 over t = 2…12, range 1.98), because a lattice has no 2D short-distance regime. A lattice cannot pass a 4 → 2 profile by definition, and I will not change the window to make it. So the positive control is defined as the **large-scale gate**: Z⁴ (L = 10, 13, 16) must read d_s(L) ∈ [3.7, 4.3] at L = 13 and 16, recomputed this session. If it does not, the pipeline is invalid and the verdict is FAIL of the test design. This control proves the pipeline recognises a 4D space; it does not prove it recognises a 4 → 2 flow (no graph with a known 4 → 2 profile is available here, UNVERIFIED either way).
2. **Null A, same folds, no layer rule:** the folded footprint and crease adjacency of the actual fold, but **the stacking ranks randomly permuted** (the layering is no longer a realisable flat-fold). Must FAIL.
3. **Null B, same crease count, no Kawasaki or layering:** the same unfolded facets and crease adjacency, but each facet is placed at an independent uniform random position and rotation inside the same footprint square with a random rank (creases no longer fold consistently). Must FAIL.
4. **If either null passes, the flat-fold rules are not doing the work: the verdict is FAIL.**
5. **Rule check on folded sheets (validation, not tuning):** on every graph, for every interior vertex of the crease pattern (vertices not on the sheet boundary, clustered by unfolded coordinates), check Kawasaki (alternating angle sums within 1e-6 rad of π) and Maekawa; report the fraction of vertices that satisfy each. Any failure means the process is not flat-foldable, the run is invalid and I report that instead of a verdict. The same checker is run on Null B's unfolded pattern to show it can fail (reported as an information line only).

## 6. PASS rule (frozen)
**PASS (PRELIMINARY)** requires all of:
- G_fold large-scale mean d_s ∈ [3.7, 4.3] and range ≤ 0.3 over the large window;
- small-scale mean d_s ∈ [1.6, 2.2] and range ≤ 0.3 over t = 2…7;
- |d_H − d_s(large)| ≤ 1.0;
- **seed range ≤ 0.3** (max − min of the large and of the small window mean across the 5 seeds at each size);
- N ≥ 10⁴ at every size, and the means at the two sizes agree within 0.2 (a plateau, not drift);
- Z⁴ large-scale gate passed; Nulls A and B both fail; rule check (§5.5) clean.

**FAIL** otherwise. A FAIL with a robust flow to some other stable value, with the nulls separated, is reported as a **NEW AVENUE** with the value; otherwise a plain FAIL with the reason (which criterion, which number). There is no "inconclusive" outcome.

## 7. Budget and look-elsewhere
One coarse pass, about 10–15 minutes of compute, no refinement, no tuning after seeing results. Free choices fixed above: fold-line distribution, top/bottom probability ½, raster 400 × 400, sizes 1×10⁴ / 3×10⁴, 5 seeds, v2 windows. Look-elsewhere: 1 family × 2 sizes × 5 seeds × 1 headline walk = 10 readouts, window choice factor 1. Implementation debugging on tiny sheets (N < 500) is allowed; no spectral output from debugging runs is used and no frozen choice is changed in response.
