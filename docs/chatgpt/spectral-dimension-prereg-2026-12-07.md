# Pre-registration v2: does a simple untuned discrete growth rule give spectral dimension 4 → 2? (2026-12-07, revised before any compute; PRELIMINARY)

Run under [METHODS.md](METHODS.md). Labels: CITED, DERIVED, ASSUMED, FITTED (none). **v1** (commit `10a4cfe`) was reviewed by Claude, whose key finding is that the plain Z⁴ lattice with a lazy walk reads d_s = 1.66 (t=1), 2.15 (t=2), 2.75 (t=3), 4.11 (t=8), 4.31 (t=12), 4.02 (t=120), so it could pass v1's value windows. v2 fixes the readout (windows by t, not by value), adds a null ensemble that must all fail, and removes the redundant drop criterion. **Nothing below was run before this revision was committed**, except that I had read Claude's Z⁴ numbers (disclosed: the small window and the null list were chosen with that knowledge, and the Z⁴ check in §6 is a validation of the pipeline, not a tuning step).

**Sharp question.** Does a simple local rule with no dimension built in produce a graph whose spectral dimension d_s is about 4 at large scales and about 2 at small scales? The hard half is the 4 at large scale with no dimension in the rule.

**Targets (CITED, fetched this session):** CDT, Ambjørn–Jurkiewicz–Loll, [hep-th/0505113](https://arxiv.org/abs/hep-th/0505113): d_s(∞) = 4.02 ± 0.1, d_s(0) = 1.80 ± 0.25. Asymptotic safety, Lauscher–Reuter, [hep-th/0508202](https://arxiv.org/abs/hep-th/0508202): 4 macroscopically, 2 microscopically.

## 1. Walk, return probability, estimator (frozen)
- **Primary walk: lazy simple random walk**, W = (I + D⁻¹A)/2, integer steps t. *Why:* it has no even/odd (bipartite) parity artefact, so one rule serves bipartite and non-bipartite graphs, and it is the form Claude used.
- **Sensitivity walk (reported only; cannot create a PASS):** non-lazy D⁻¹A, even t only.
- **Return probability:** P(t) = mean over source vertices of [W^t]_ii. Exact over all vertices for vertex-transitive graphs (one source); otherwise **64 random source vertices** (fixed seed). We subtract the stationary part: P̃(t) = mean_i([W^t]_ii − π_i), π_i = deg_i/Σdeg (exact zero-mode removal; for the non-lazy walk on a bipartite graph the subtracted part is 2π_i).
- **Estimator (no other smoothing):** d_s(t) = −2 [ln P̃(t₊) − ln P̃(t₋)] / [ln t₊ − ln t₋], with t₋ = min(t−1, ⌊t·10^(−0.1)⌋) and t₊ = max(t+1, ⌈t·10^(0.1)⌉), integer t, P̃ evaluated at every integer t (even t only for the non-lazy walk, with ±2).
- Graph: largest connected component; unweighted; no self-loops.

## 2. Windows, defined by t-range (frozen)
- **Saturation time** t_sat = first t with P(t) ≤ 2/N (the zero mode is then half of P), capped at T_cap = 3000 (if not reached, t_sat := 3000).
- **Small-scale window S:** integer t = 2…7 (ratio 3.5, over half a decade). t = 1 is excluded as the pure-discreteness step.
- **Large-scale window L:** t ∈ [t_hi/3.2, t_hi] with **t_hi = 0.25 t_sat** (3.2 = half a decade). Valid only if t_hi/3.2 ≥ 8; otherwise the graph is "too small or too fast-mixing for a large window" and **fails L**.
- Per window we report the mean of d_s(t) over the window and its range (max − min).

## 3. Pass thresholds (frozen), tightened toward CDT's errors
- **Large pass:** mean d_s(L) ∈ [3.7, 4.3] (±0.3 = three times CDT's ±0.1) and range ≤ 0.3.
- **Small pass:** mean d_s(S) ∈ [1.6, 2.2] (contains CDT's 1.80 ± 0.25 and the asymptotic-safety value 2) and range ≤ 0.3.
- **Dropped:** the "drop ≥ 1.0" criterion of v1 is deleted. It was implied (3.7 − 2.2 = 1.5 already).
- **d_H check (large scale):** from 16 source vertices, V(r) = mean number of vertices within graph distance r. d_H = slope of ln V against ln r over r ∈ [r_max/3, r_max], r_max = 0.3 × (median BFS eccentricity of the sources), r ≥ 2. Must satisfy |d_H − mean d_s(L)| ≤ 1.0. This is deliberately loose, because at accessible radii lattice d_H overshoots (Z⁴ ℓ¹-balls give ≈ 4.6–5.4 at r = 3–6). It excludes expanders (V grows exponentially) and fractal-like graphs.
- **Sizes and seeds:** random families N ≈ 1.0×10⁴, 2.5×10⁴, 6×10⁴ (**minimum N = 10⁴**), 3 seeds each. Deterministic families use all generations with N ∈ [10⁴, 10⁵] (at least two sizes needed). Z⁴ tori L = 10, 13, 16. A graph "passes" at one size if it meets large, small and d_H together. A family/null **passes** only if it passes at **every** size and seed and its large and small means at the two largest sizes agree within 0.2.
- **Compute cap:** about 30 minutes total, one coarse pass, no refinement.

## 4. Null ensemble (must all FAIL)
Run through the identical pipeline, same sizes: Z⁴ torus (lazy, and non-lazy as sensitivity), Erdős–Rényi (mean degree 8), random 8-regular, Barabási–Albert (m = 4), Watts–Strogatz (ring k = 8, rewiring p = 0.1), and a 2D comb (backbone B, teeth T, B = T ≈ √N). **If any null passes, the test is void**: stop, report FAIL of the test design (it cannot discriminate), and run no families. The null false-positive rate is also reported (rule of three: 0 passes in n null graphs bounds it by 3/n at 95%).

## 5. Rule families (precisely specified now; none has a free parameter)
- **F1, pseudofractal growth (deterministic).** Start from one edge. At each generation, for every existing edge add one new vertex joined to both ends. N_n = (3ⁿ + 3)/2; generations 9, 10, 11 give N = 9.8×10³, 3.0×10⁴, 8.9×10⁴. *Dimension built in:* none (no dimension, lattice or embedding in the rule). Probably small-world; no expectation either way.
- **F2, substitution (deterministic).** Start from one edge (a,b). Replace every edge (a,b) by a, m₁, m₂, b with edges a–m₁, m₁–m₂, m₂–b plus an apex c joined to m₁ and m₂ (5 edges, 3 new vertices). N_n = 2 + 3(5ⁿ − 1)/4; n = 6, 7 give N = 1.2×10⁴, 5.9×10⁴. *Dimension built in:* **implicitly yes**: edges ×5 against graph length ×3 fixes d_f = ln5/ln3 = 1.46, so large-scale 4 is not expected. F2 is included as a fractal-substitution control family; a PASS there would be a surprise.
- **F3, local crawling growth (random).** Replaces v1's F3, whose "layered width pattern with a skip link" was underspecified (a fixed width would itself build in a dimension); this replacement was made before any compute. Start from a triangle. Each new vertex v_t joins v_{t−1} and one vertex chosen uniformly among those at graph distance exactly 2 from v_{t−1} (or a neighbour if none). N = 10⁴, 2.5×10⁴, 6×10⁴, 3 seeds. *Dimension built in:* none (locality is in graph distance only; no embedding).
- **Look-elsewhere space (full count).** 3 families × 2 walks × (2–3) sizes × 1–3 seeds ≈ 40 readouts, with **no free parameters and one frozen window rule**, so the window-choice factor is 1 here. Had I allowed the window choices I considered (t_hi fraction ∈ {0.1, 0.25, 0.5} × small-window start ∈ {1, 2, 3} × 3 walks/estimators), the space would be 27× larger, which is why those are frozen and a PASS must also survive the whole null ensemble. Only the primary walk can produce a PASS (3 headline verdicts).

## 6. Pipeline validation gate (not tuning)
The Z⁴ lazy torus must read d_s(L) within [3.7, 4.3] at L = 13 and 16 (a known 4D space), and the t = 1…12 Z⁴ values should be near Claude's (1.66, 2.15, 2.75, 4.11, 4.31); I report the comparison. If Z⁴ does not read 4 at large scale, the pipeline cannot recognise a 4D space at these sizes and the test is invalid (reported as FAIL of the test design). No window parameter is changed in response.

## 7. Outcomes and what they mean
- **Any null passes → test void** (the readout is generic). Stop. FAIL of the test design.
- **All nulls fail, no family passes → FAIL:** simple local rules with no built-in dimension do not give 4 → 2 under a discriminating readout. Combined with PHY-80, the 4 → 2 flow needs the specific dynamics of CDT or asymptotic safety.
- **All nulls fail, a family passes → PASS (PRELIMINARY):** state the rule, then require independent review plus the full CDT shape comparison before any claim. A one-parameter tweak giving anything from 2 to 6 equally easily would show 4 is not special; none of F1–F3 has such a parameter.
- **A family fails only the large window but shows a robust flow to another value → NEW AVENUE** (report value and rule).
