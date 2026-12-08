# Pre-registration: do flat folds that respect a forward (causal) order give d_s ≈ 4 at large scale and ≈ 2 at small scale? (PHY-129, 2026-12-08, written and committed before any compute; PRELIMINARY)

Run under [METHODS.md](METHODS.md). Labels: DERIVED, ASSUMED, CITED, FITTED (none), UNVERIFIED. Follows [PHY-128](spectral-readout-v3-results-2026-12-08.md): with the gated v3 ruler the (acausal) folded 3D block reads about 4 at every resolved scale. Motivation (ASSUMED, qualitative): CDT obtains its 4 → 2 profile only with an enforced arrow of time on how simplices join slice to slice; Dan's terms: "ought is the inherent direction of a defined", "forward is what's in question". No literature number is used as an input.

**Sharp question.** If contacts between facets may only join a facet to the same or the immediately previous fold generation, does the folded 3D block read d_s ≈ 2 at small scale and ≈ 4 at large scale?

## 1. Causal fold rule (frozen)
- **Folding:** exactly the PHY-127/128 process and code ([physics/origami3d_flatfold.py](physics/origami3d_flatfold.py)): unit cube, full-state reflections across random planes, random top/bottom stacking, same seeds (0, 1, 2) and targets (1×10⁴, 2×10⁴ cells).
- **Time slices (generations):** fold step k = 1, 2, … is time slice k. A cell's **generation g** is the index of the fold that created it (the last fold that cut it); the original uncut cube is generation 0. Cells not cut by a fold keep their generation.
- **Causal contact rule:** a layer contact (two cells consecutive in the stack at a sampled point, as in PHY-127) is kept **only if |g_i − g_j| ≤ 1**: same generation, or the immediately previous one. Contacts to later or skipped generations are removed. This is the analogue of CDT's slice-to-slice joining (each slice links only to itself and its neighbour slice).
- **Measured graph G_causal:** cells as nodes; edges = **all crease-face adjacencies** (the solid itself, unchanged) **plus the causally allowed contacts**. Largest connected component.
- **Secondary (2D sheet):** the same rule on the PHY-126 sheet ([physics/origami_flatfold.py](physics/origami_flatfold.py)), facet generation = fold that created it, raster contacts filtered by |Δg| ≤ 1, crease adjacency kept; targets 1×10⁴ and 3×10⁴, **seeds 0–2** (coarse; PHY-126 used 0–4).

## 2. By-construction check (written before compute)
- **Does the rule force a quasi-1D chain or another fixed outcome? No, not that I can show.** The crease-face adjacency is kept in full, so G_causal always contains the face-adjacency graph, which PHY-127/128 measured at d_s ≈ 2.5–2.8 (an embedded 3D cell complex, ≤ 3 by construction). The causal filter only removes a subset of the contact edges, so G_causal lies between "face adjacency only" (about 2.7) and the acausal block (about 4) in edge content. That bounds where it can land if it behaves monotonically (ASSUMED), but it does not force any value, so compute decides.
- **Expectation (ASSUMED):** the causal filter keeps contacts mostly among recently created cells, so I expect an intermediate, roughly flat d_s between about 2.7 and 4 rather than a 4 → 2 flow; a flow would need the kept contacts to matter only at large scale. I hold this loosely.

## 3. Readout and gate (frozen = PHY-128 v3, unchanged)
Non-lazy walk, even t only, exactly as in [spectral-readout-v3-prereg-2026-12-08.md](spectral-readout-v3-prereg-2026-12-08.md) and [physics/spectral_readout_v3.py](physics/spectral_readout_v3.py): **small window even t ∈ {6, 8, 10, 12}; large window even t ∈ [t_hi/3.2, t_hi], t_hi = 0.25 t_sat, valid only if t_hi/3.2 ≥ 8; small mean ∈ [1.6, 2.2], large mean ∈ [3.7, 4.3], window range ≤ 0.3, seed range ≤ 0.3, N ≥ 10⁴, sizes agree within 0.2.** 64 sources.
**Gate re-run first (code-path sanity check):** the engineered R = 8 control must pass both windows, Z⁴ L = 13 and 16 must pass the large window, and Z⁴ must fail the small window, as in PHY-128. **If the gate fails, STOP** and report "FAIL at gate"; nothing is adjusted.

## 4. Controls
- **Null 1, acausal:** same blocks and generations, contacts allowed between any generations. This graph is identical to the PHY-128 folded block (the baseline), regenerated here with the same seeds. Must FAIL (PHY-128: small 3.9–4.0).
- **Null 2, random-order causal labelling:** the generation labels are randomly permuted among the cells (same label histogram, fixed seed 555 + seed), then the same |Δg| ≤ 1 filter is applied. This keeps the number of allowed contacts roughly comparable but destroys the forward order. Must FAIL; if it passes as well, the arrow is not doing the work and the verdict is FAIL.
- **Ablation (reported only):** face adjacency only.

## 5. PASS rule (frozen)
**PASS (PRELIMINARY)** requires the causal 3D block at both sizes: small window mean ∈ [1.6, 2.2] and range ≤ 0.3; large window valid with mean ∈ [3.7, 4.3] and range ≤ 0.3; seed ranges ≤ 0.3; N ≥ 10⁴; sizes agree within 0.2; gate passed; **Null 1 and Null 2 both fail**. Otherwise **FAIL** with the failing criterion and numbers; a FAIL with a stable flow to another value is reported as a NEW AVENUE with the value. The 2D sheet is secondary and reported only. I also report, per size, the fraction of contacts kept by the causal rule and the generation histogram summary.

## 6. Budget
One coarse pass, about 15 minutes of compute, memory kept under about 12 GB (4 parallel 3D jobs, chunked contact sampling; no null-B placement pass is needed this time). No tuning after seeing results.
