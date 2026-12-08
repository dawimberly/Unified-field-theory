# Pre-registration: does a simple untuned discrete growth rule give spectral dimension 4 → 2? (2026-12-07, no compute)

Run under [METHODS.md](METHODS.md). Pre-registration only. Labels: CITED, ASSUMED, DERIVED; nothing FITTED.

**Sharp question.** Does a simple, local, untuned discrete growth or iteration rule, in the spirit of Dan's fractal and dimensionality instincts ("every dimension has dimensions", "play with the iteration rules"), produce a space whose spectral dimension d_s is about 4 at large scales and flows toward about 2 at small scales?

**Targets from the literature (CITED, fetched this session):**
- Ambjørn, Jurkiewicz, Loll, *The spectral dimension of the universe is scale dependent*, PRL 95, 171301 (2005), [hep-th/0505113](https://arxiv.org/abs/hep-th/0505113): CDT gives D_S(σ = ∞) = 4.02 ± 0.1 and D_S(σ = 0) = 1.80 ± 0.25, fitted as 4.02 − 119/(54 + σ).
- Lauscher, Reuter, *Fractal spacetime structure in asymptotically safe gravity*, JHEP 10, 050 (2005), [hep-th/0508202](https://arxiv.org/abs/hep-th/0508202): in asymptotically safe quantum Einstein gravity the spectral dimension "equals 2 microscopically, while it is equal to 4 on macroscopic scales".

**Prior repo result to beat ([iterated-dimension-playground-2026-12-05.md](iterated-dimension-playground-2026-12-05.md), PHY-80).** Stacking spaces only adds dimensions. 4 → 2 needed a "thinning" rule with two knobs m and τ set so that τ = m. That model also started from an assumed large-scale D = 4. So the open question is whether a rule with **no built-in 4 and no fitted knob** can do it.

## 1. Candidate rule families (fixed now; three, all deterministic or with a fixed seed, no continuous parameter)
- **F1, local attachment growth.** Start from a single edge. At each step, for every existing edge, add one new vertex joined to both endpoints (a triangle). This is the Apollonian-type construction generalized to graphs. It has no dimension input.
- **F2, substitution / fractal iteration.** Start from a single edge. Replace every edge by a fixed motif: a path of 2 edges with a triangle hung on the middle edge. The motif is fixed now, and no variants are tried afterwards.
- **F3, layered causal growth.** Layers n = 1, 2, … of a fixed width pattern, in which each vertex in layer n+1 joins the two nearest vertices of layer n, plus one "skip" link to layer n−1 chosen by a fixed local rule (join the parent of its left parent). This puts in a direction of growth (time) but no spatial dimension.

For each family, the only allowed discrete variants are the ones listed here. Any further variant counts as tuning.

## 2. Measurement method (fixed)
- Graph Laplacian L = D − A (combinatorial), unweighted. Heat-kernel return probability P(s) = (1/N) Σ_i exp(−sλ_i), with λ_i the eigenvalues of L, computed exactly (dense or sparse spectrum) where N allows. Otherwise use the stochastic trace estimator with ≥ 100 probes and report the standard error.
- d_s(s) = −2 d ln P(s) / d ln s, by central differences on a log grid of 16 points per decade.
- **Windows.** Small-scale window: s from 2 to 20 (in units of one graph step). This skips s ≲ 1, where lattice discreteness makes d_s irregular (as AJL note). Large-scale window: the largest decade of s before the finite-size downturn, defined as where P(s) falls to within 10× of its floor 1/N.
- **Plateau test.** A window counts as a plateau if d_s varies by ≤ 0.3 across it.

## 3. Numeric thresholds (fixed)
- **Large-scale pass:** the large-scale plateau has d_s ∈ [3.5, 4.5] (target 4; AJL 4.02 ± 0.1).
- **Small-scale pass:** the small-scale plateau has d_s ∈ [1.5, 2.5] (target 2; AJL 1.80 ± 0.25).
- **Flow:** d_s(large) − d_s(small) ≥ 1.0, and the curve decreases from large to small s (no rise in between of more than 0.3).
- **System sizes:** three sizes per family, N ≈ 10³, 10⁴, 10⁵ vertices (or the nearest generation). The plateau values at the two largest sizes must agree within 0.2, or the result is "not converged".

## 4. What counts as tuning (disallowed)
- Changing the motif, the attachment rule, edge weights, or the Laplacian (e.g. normalized vs combinatorial) after seeing d_s.
- Choosing the windows after seeing the curve, beyond the rule in §2.
- Starting from, or embedding in, a 4-dimensional lattice or simplex, which puts 4 in by hand.
- Adding a continuous parameter and picking its value to hit 2 or 4 (the PHY-80 τ = m situation).
- Reporting only the best of many families. All three are reported, and the look-elsewhere count N = 3 is stated.

## 5. Outcomes and meaning
- **PASS:** at least one of F1–F3 meets all of §3, with no tuning. Meaning: a simple discrete rule reproduces the quantum-gravity-type 4 → 2 flow without built-in dimension or fitted knobs. That is a genuine new avenue for Dan's fractal-dimension picture, to be checked independently (e.g. by Claude).
- **FAIL (explicit failure condition):** none of the three passes, or any pass relies on something in §4. Meaning: simple local growth rules do not generate dimensional reduction. The 4 → 2 flow seen in CDT and asymptotic safety needs their specific dynamics (a gravitational path integral or a renormalization-group fixed point). Combined with PHY-80, Dan's "iteration rules" would then not, by themselves, pick out 4 → 2.
- **NEW AVENUE:** a family shows a clear scale-dependent flow to some other small-scale value (e.g. 4 → 3, or a plateau at a fractal d_s) that is robust across sizes. Report the value and the rule. That would be a specific, testable alternative to 4 → 2, not a pass.

Budget: lean coarse run first (N ≈ 10³ per family), about 10–15 minutes. Fine sizes only if a coarse result looks promising.
