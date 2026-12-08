# Spectral dimension 4 → 2: null ensemble and family results (2026-12-07, PRELIMINARY)

Run under [METHODS.md](METHODS.md) with the frozen rules of [spectral-dimension-prereg-2026-12-07.md](spectral-dimension-prereg-2026-12-07.md) (v2, committed as `a5980df` **before** any compute). Script: [physics/spectral_dim_pipeline.py](physics/spectral_dim_pipeline.py). Plot: [physics/spectral_dim_curves_2026-12-07.png](physics/spectral_dim_curves_2026-12-07.png). Labels: DERIVED (all numbers are my computation), CITED (CDT 4.02 ± 0.1 → 1.80 ± 0.25, [hep-th/0505113](https://arxiv.org/abs/hep-th/0505113); asymptotic safety 4 → 2, [hep-th/0508202](https://arxiv.org/abs/hep-th/0508202)), FITTED none. Total compute about 8 minutes wall (4 processes, `nice`).

**Verdict: FAIL, and the test is valid (not void). All 42 null graph-runs fail, and none of F1–F3 passes (14 graph-runs).** Simple local growth rules with no dimension built in do not give 4 → 2 under this readout. Caveat: the readout was never shown to pass anything (no positive control, see §5).

## 1. Validation against Claude's Z⁴ numbers
Z⁴ torus L = 40 (2.56×10⁶ vertices), lazy walk, one source (vertex-transitive), my estimators:

| t | 1 | 2 | 3 | 8 | 12 | 120 |
|---|---|---|---|---|---|---|
| Claude | 1.66 | 2.15 | 2.75 | 4.11 | 4.31 | 4.02 |
| forward difference (t, t+1) | 1.66 | 2.43 | 2.98 | 4.16 | 4.32 | 4.02 |
| central (t−1, t+1) | n/a | 1.94 | 2.66 | 4.11 | 4.31 | 4.02 |

t = 1, 8, 12, 120 are reproduced exactly; t = 2, 3 fall between the forward and central estimates (Claude's exact estimator there is unknown to me). Non-lazy even-step walk: forward (t, t+2) gives **3.22 at t = 2**, 3.66, 3.78, 3.83, 3.87 at t = 4, 6, 8, 12. It starts near 3.2 and never enters [1.5, 2.5], as Claude said. **Gate (prereg §6): Z⁴ lazy reads 4.24 (L = 13) and 4.17 (L = 16) at large scale, inside [3.7, 4.3]. Gate passed** (L = 10 gives 4.31, just above the window, as expected for the smallest size).

## 2. Null ensemble (frozen pipeline; every null must fail)
Largest size shown; means over the 3 seeds where random; "small" = mean d_s over t = 2…7 (range in brackets), "large" = mean over [t_hi/3.2, t_hi] with t_hi = 0.25 t_sat; "–" = no valid large window (the walk saturates before t ≈ 26, so the t_hi/3.2 ≥ 8 rule fails L). Pass needs small ∈ [1.6, 2.2] with range ≤ 0.3, large ∈ [3.7, 4.3] with range ≤ 0.3, and |d_H − d_s(large)| ≤ 1.0.

| Null | graph-runs | **passes** (lazy / non-lazy) | d_s small (range) | d_s large (range) | d_H | non-lazy small / large | reason it fails |
|---|---|---|---|---|---|---|---|
| Z⁴ torus, N = 65 536 | 3 | **0 / 0** | 3.16 (1.98) | 4.17 (0.11) | 3.53 | 3.44 / 4.24 | reads 4 correctly at large scale, but d_s rises 1.9 → 4.2 over t = 2…12, no small plateau |
| Erdős–Rényi (⟨k⟩ = 8), N ≈ 6×10⁴ | 9 | **0 / 0** | 3.41 (2.66) | – | – | 5.36 / – | expander, saturates in ≈ 38 steps |
| Random 8-regular, N = 6×10⁴ | 9 | **0 / 0** | 3.41 (2.66) | – | – | 5.35 / – | expander |
| Barabási–Albert (m = 4), N = 6×10⁴ | 9 | **0 / 0** | 3.55 (2.83) | – | – | 5.63 / – | expander |
| Watts–Strogatz (k = 8, p = 0.1), N = 6×10⁴ | 9 | **0 / 0** | **2.20** (0.49) | 3.49 (2.24) | – | 2.17 / 5.54 | small mean is in the window, but range 0.49 > 0.3 (not a plateau); large not a plateau |
| 2D comb (B = T = 245), N = 60 025 | 3 | **0 / 0** | 0.92 (0.11) | 1.02 (0.02) | 2.89 | 0.86 / 1.04 | d_s ≈ 1 |

**Null result: 0 of 42 lazy graph-runs and 0 of 42 non-lazy sensitivity runs pass.** The 95% upper bound on the per-graph false-positive rate (rule of three) is 3/42 ≈ 7%. All 6 null classes fail at every size. The test is therefore not void.

Two things the nulls show about the readout: (i) Z⁴ is correctly read as 4D at large scale (4.17–4.24) but fails on the small window, which is exactly Claude's point that its pass at small t depended on the estimator: with the plateau-range rule, its 1.94 → 4.2 rise is rejected. (ii) Watts–Strogatz alone has a small-t value in range, so the small window can be hit by a generic graph in value, but not as a plateau and not together with a large plateau.

## 3. Families (frozen rules; only run because every null failed)
| Family | graph-runs (N) | **passes** (lazy / non-lazy) | d_s small (range) | d_s large (range) | d_H | dimension built in? | why it fails |
|---|---|---|---|---|---|---|---|
| F1 pseudofractal (edge → add vertex on both ends) | 3 (9.8×10³, 3.0×10⁴, 8.9×10⁴) | **0 / 0** | 2.33 (1.02) | 3.35 (0.83) | – (V grows exponentially) | none | small-world graph: d_s drifts 2.3 → 3.3 with no plateau; large window not stable across sizes (2.95, 2.87, 3.35) |
| F2 substitution (motif of 5 edges, length ×3) | 2 (1.2×10⁴, 5.9×10⁴) | **0 / 0** | 1.01 (0.10) | 1.34 (0.19) | 1.44 | implicitly: d_f = ln5/ln3 = 1.46 | fractal with d_s ≈ 1.0 → 1.3, the substitution's own dimension; d_H = 1.44 agrees with it. As expected, not near 4 |
| F3 local crawling growth | 9 (10⁴, 2.5×10⁴, 6×10⁴ × 3 seeds) | **0 / 0** | 1.94 (0.62) | 1.08 (0.15) | 0.96 | none | the rule attaches every new vertex to the previous one, so the graph is a path with decorations: d_H ≈ 1, d_s → 1.1 at large scale (the d_s ≈ 1.9 at small t is the local decoration, and it falls with scale: the opposite direction to CDT) |

**No family passes. NEW AVENUE rule not met:** F3 is robust across seeds and sizes (small 1.89–1.95, large 1.05–1.14), but it is a trivially 1D chain flowing the wrong way (high at small scale, 1 at large), not a new dimension.

## 4. Look-elsewhere (full count)
84 readouts for the nulls (42 graphs × 2 walks) plus 28 for families (14 graphs × 2 walks). There were **zero free parameters and one frozen window rule**, so the window-choice factor was 1 (the 27-fold space of alternative window and fraction choices that I considered was not explored). With 0 hits there is no look-elsewhere correction to make. A PASS would have needed all nulls to fail, then all sizes and seeds of the family to pass.

## 5. Caveats
- **No positive control.** The pipeline has never been shown to PASS a graph. A graph known to flow 4 → 2 (a CDT ensemble, or a deliberately constructed one) was not available in the budget, so "all nulls fail" shows the readout is selective, not that it is sensitive. The strict plateau-range rule (≤ 0.3) is deliberately severe at t = 2…7, where lattice discreteness dominates; a true CDT-type curve may fail it. Treat this as a **screen for generic graphs**, not a detector.
- d_H is crude at accessible radii (lattice d_H overshoots or, on a torus, undershoots: Z⁴ gives 3.1–3.5). It was used as a loose AND-condition.
- 64 random sources per non-transitive graph, one source for Z⁴; seeds 0–2 only; sizes ≥ 10⁴.
- Non-lazy estimator: forward difference at t = 2 (t₋ would be 0), central (t ± 2) above; the sensitivity walk never decided anything.
- F2 generation 5 (N = 2.3×10³) was not run (below the minimum N). F1 and F2 therefore have only 2–3 sizes.

## 6. What it means
Under a frozen readout, with Z⁴, random, small-world, scale-free and comb graphs all failing, **simple local rules (F1 pseudofractal growth, F2 fractal substitution, F3 local crawling) with no dimension built in do not produce 4 at large scale, let alone 4 → 2**. They produce small-world (F1), a fractal 1.0–1.5 (F2) or a chain (F3). This agrees with the earlier PHY-80 finding that 4 → 2 needed a hand-set τ = m, and now adds that 4 at large scale is itself the hard half: only a graph with 4D structure put in (the Z⁴ null) reads 4. The 4 → 2 flow in CDT and asymptotic safety still seems to need their specific dynamics.
