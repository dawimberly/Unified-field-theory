# Correlated graph amplitudes and connectivity-favouring terms for the cycle backbone

**DERIVED — Continuation, November 30, 2026.** This follows [adaptive-scalar-cycle-backbone-2026-11-30.md](adaptive-scalar-cycle-backbone-2026-11-30.md) (9264cc9) and [entangled-scalar-cycle-backbone-2026-11-30.md](entangled-scalar-cycle-backbone-2026-11-30.md) (650d361). It uses the same Candidate A, the same normalized flips t_N = 1/sqrt(N−1) and U=mu=K=tau=1. W=1 applies only where finite-N triangles enter. The states are:
- **B:** cycle backbone.
- **F′:** K_{6,6} fragments with the same N−7 dressable pairs per vertex.
- **F:** the repo fragment trial.

## 1. Result

**DERIVED — Neither lever makes the backbone win without tuning.**
- **(A) Correlated amplitudes.** No correlated family tested makes B beat F′ when F′ gets the same freedom. The best family, degree-weighted Gibbs amplitudes, lowers both states by about 5×10⁻³ per site. It takes the backbone **below the original product benchmark** (1.089834 vs 1.094304), but F′ with the same freedom reaches 1.089029, so B still loses by **8.05×10⁻⁴**. This is a shared improvement, not a connectivity advantage.
- **(B) Connectivity terms.** The term the cited literature actually contains, the Konopka–Markopoulou–Severini closed-path reward, *favours the fragments* for every positive coupling, because K_{6,6} has more short cycles than the backbone. A component-count penalty g·(number of components), which is ASSUMED and in no cited source, flips the sign at **g_c ≈ 0.039** against F′ and **0.032** against the product benchmark. That is a moderate coupling, but the term is nonlocal and directly encodes the outcome being tested, so this is tuning-by-construction, not an emergent win. A Fiedler-value reward is not extensive and cannot act at any finite coupling.

**UNVERIFIED — Scope.** These are trial-family statements, not a full-model no-go. Not covered: correlated families beyond those listed, combining correlated amplitudes with the entangled scalar beyond leading order, other parameter points, and the unrestricted ground state. No spin-two sector, gravitational constraint algebra, emergent dimension or Einstein limit is established.

## 2. (A) Correlated amplitudes

**DERIVED — Flip matrix elements for non-product amplitudes.** The flip term involves amplitudes of both G and G⊕e, so the product formula cannot be assumed. Take ψ(G) = √P(G) with P = P₀e^{−X}/Z, where P₀ is Bernoulli(p) on the dressed pairs, and use a common scalar. Then

$$\langle\sigma^x_e\rangle=\sum_G\psi(G)\psi(G\oplus e)=2\sqrt{p/(1-p)}\;\mathbb E_P\big[\mathbf 1\{e\notin G\}\,e^{-\Delta_eX/2}\big].$$

With the entangled scalar, each term also carries the overlap ⟨χ_G|χ_{G⊕e}⟩ from 650d361. Exact enumeration on 6 vertices (2¹⁵ graphs, with degree and triangle tilts) confirms the formula to 1e-12.

**(i) DERIVED — Strict degree constraints fail.** In a uniform superposition over fixed added-degree graphs, every single σˣ_e changes two degrees and leaves the support. Hence ⟨σˣ_e⟩ = 0 exactly; this was checked on the 15 perfect matchings of 6 vertices. The energy is at least the vacuum plus U r², which is minimized at r=0. That gives 1.295222 for bare B and 1.294294 for bare F′, both about 0.20 above the product benchmark, with B still higher by 9.3e-4.

**(i′) DERIVED — Soft degree correlations: the best lever, but shared.** The family is P ∝ Π Bern(p)·Π_i φ(a_i), for an arbitrary weight φ on the added degree a_i.
- In the sparse large-N limit, the degrees become i.i.d. with π(a) ∝ λ^a φ(a)/a! and λ² = ā·pD. This is a saddle-point result (DERIVED), checked by MCMC below.
- Δ_eX = −ln[φ(a_i+1)φ(a_j+1)/φ(a_i)φ(a_j)]. Substituting gives an exact reduction to one bosonic mode, with ψ_a = √π_a:

$$e=\langle n^2\rangle+\mathrm{scal}_X(\langle n\rangle)-\frac{\langle b\rangle^2}{\sqrt{\langle n\rangle}},\qquad \langle b\rangle=\sum_a\sqrt{(a+1)\pi_a\pi_{a+1}}.$$

- The Poisson case (a coherent state, ⟨b⟩² = ⟨n⟩) reproduces the product functional exactly. Non-Poisson π trades flip amplitude for lower degree variance.
- The optimum over **all** φ lies in the ground-state family of n² + μn − β(b + b†). It was found by a 2-parameter Nelder–Mead and checked against 300 random perturbations.

| State (large F, common scalar) | Product amplitudes (9264cc9) | Best degree-weighted | Mean added degree | Var(a) |
|---|---:|---:|---:|---:|
| B | 1.094980733 | **1.089833817** | 0.14687 | 0.13693 |
| F′ | 1.094165883 | **1.089029144** | 0.14674 | 0.13682 |
| Original product benchmark | 1.094303781 | – | 0.13295 | – |

- **DERIVED — Gap and bound.** The B−F′ gap is +8.047e-4. Within the saddle functional, E_B(ψ) − E_F′(ψ) = scal_B(m) − scal_F′(m) ≥ (125/384)(13+m)^{−7/2} for every ψ, by the Hermite/fourth-moment bound of 9264cc9. For m ≥ 1, ⟨b⟩² ≤ ⟨n⟩ gives a large excess. Hence **min E_B − min E_F′ ≥ 25/790272** for every degree weighting φ.
- **DERIVED — MCMC check.** Birth–death Metropolis at the optimal φ, 400000 steps, seeds 116 and 132:
  - At F=32, the mean degree is 0.1467 ± 0.0014 (saddle 0.1469) and E[a²] is 0.1584 ± 0.0017 (saddle 0.1585).
  - The flip is 0.3761 against the saddle's 0.3791, approaching it as O(1/F) from F=16 to F=32.
  - B and F′ agree within error, as expected for a backbone-blind weighting.
- **DERIVED — Note for earlier checkpoints.** The original product benchmark e_product is not the best explicit trial. Degree-correlated amplitudes beat it by about 5.3e-3 at unit parameters. Earlier inequalities stated relative to e_product remain true as written, but e_product is no longer the lowest known trial energy.
- **UNVERIFIED.** The entangled scalar of 650d361 was not re-sampled on top of this family. At leading order in α its gain comes from isolated added edges and favours the fragments (per-edge gain g_F = 0.01677 vs g_B = 0.01617).

**(ii) DERIVED — Triangle avoidance (e^{−θT}).**
- Added-only triangles cost O(1/N) per site, so at large N the tilt has no leading effect.
- The base-triangle part factorizes over edges, weighted by the base two-path count c_uw. Its θ→∞ limit (forbidding pairs that close a base triangle) was evaluated exactly at finite N.
- It *widens* the gap: B−F′ goes from +8.3e-4 to +4.06e-3 at F=8 (+1.49e-2 at F=2). The backbone spreads its two-paths over 6.667 partners per vertex against 5 for F′, so avoidance costs B more flip phase space. This is an O(1/F) effect.
- F′ with avoidance is exactly the repo trial F, which explains the earlier B−F finite-size gap.

**(iii) DERIVED — Stiffness-correlated (backbone-aware) weights.**
- Product weights p_ij = t²/(ℓ_i + ℓ_j + c_ij)², with ℓ_i = 1 + 2α_i and spring cost c_ij = (C_ii + C_jj − 2C_ij)/4, are the stationary point of the energy. Evaluated at F=64 with the frozen scalar.
- They gain only 6.9e-8 for B and 7.5e-8 for F′. Pairs at finite distance are O(1) per vertex, so concentrating weight on them destroys the extensive flip energy, and the backbone's site-to-site stiffness spread is tiny (3.5e-5 in α_i).
- This lever is negligible for both states.

**DERIVED — Why base-blind correlations cannot help B.** Any weighting that depends only on the added graph gives B and F′ the same degree and flip statistics up to O(1/N); MCMC confirms this. It also gives uniform edge marginals, so the common-scalar mean stiffness, and with it the Hermite gap, is unchanged.

## 3. (B) Connectivity-favouring Hamiltonian terms

**CITED — Konopka, Markopoulou and Severini, Phys. Rev. D 77 (2008) 104029, arXiv:0801.0861, read this session.**
- Sec. II.C.2 "Closed Paths", Eqs. (21)–(24), pp. 9–10: "H_Ba = −g_B Σ_b δ_ab e^{rN_ab}" and "(21) and (23) both have an overall negative sign. This indicates that a graph has lower energy the more cycles it has." The per-vertex energy is −Σ_L g_B (r^L/L!) P(a,L), where P(a,L) counts non-overlapping closed paths.
- Sec. II.C.1 "Valence term", Eq. (17), p. 8: the valence term depends only on vertex degrees.

**DERIVED — The closed-path term favours the fragments.** Exact counts give a mean P(a,4) of 133.33 for B against 150 for K_{6,6}, and a mean P(a,6) of 2000 against 2400. B is locally K_{6,6} minus one edge per block, and its ring cycles have length at least 4F, so P_B ≤ P_F′ at every length below the ring size. The term therefore adds +g_B Σ_L (r^L/L!)(P_F′ − P_B) per site to the backbone. That is positive for every g_B > 0 and every r, because both graphs are bipartite and only even L appear. **No positive g_c exists.** Flipping the sign (a cycle penalty) would contradict KMS's stated motivation; it would be tuning. The valence term gives zero difference between B and F′.

**ASSUMED — Component-count penalty H_C = +g·(number of connected components).** No cited source contains this term.
- B always has one component, so it contributes g/N → 0 per site.
- F′'s components are those of its block graph G(F, q), with q = 1 − (1−p)^{144} and mean block degree 12α.
- **CITED:** Erdős and Rényi, Publ. Math. Inst. Hung. Acad. Sci. 5 (1960) 17–61, §6, Theorem 6, p. 45, read this session: for N(n) ~ cn with c > ½, "lim M(Γ_{n,N(n)})/n = (1/(2c))(x(c) − x(c)²/2), where x = x(c) is the only solution satisfying 0 < x < 1 of the equation xe^{−x} = 2ce^{−2c}". Here 2c is the mean degree. This was checked by sampling block graphs at F=2000, seed 5, 10 samples: 0.4046 ± 0.0071 against 0.4037, and 0.2284 ± 0.0038 against 0.2330.
- At α = 0.1332, the term costs F′ g × 0.02132 per site.
- **DERIVED:** g_c = 0.03864 to beat F′ with the common scalar, where F′ re-optimizes α to 0.1348. g_c = 0.03192 to beat the original product benchmark.
- **Tuning assessment.** g_c ≈ 0.04 U is neither tiny nor huge. But the term is nonlocal, counts exactly the property in question, has no source in the cited model, and its value is fixed only by requiring the sign to flip. That is tuning-by-construction. It also does not make connectivity emergent: any state with a giant component and few small components evades it. g_c was computed for product dressing only and is UNVERIFIED for the degree-weighted family.

**DERIVED — Fiedler reward −g·λ₂(L_G) is non-extensive.** λ₂ is one eigenvalue, so the per-site effect is O(1/N). The backbone's own λ₂ falls like 1/F²: 3.44e-2, 8.84e-3, 2.23e-3 and 5.58e-4 at F = 8, 16, 32 and 64. The coupling needed grows faster than N, so no finite g_c exists.

## 4. Reproduction and limits

**DERIVED — Reproduction.** Run `python3 docs/chatgpt/physics/check_correlated_and_connectivity.py`. It uses NumPy and the standard library and runs in about 15 s on a local CPU, with no broad scans. Seeds: 3 (perturbation check), 116 and 132 (MCMC, 400000 steps each), 5 (block-graph sampling, 10 × F=2000). Its assertions cover the reference energies, the non-product flip formula, the zero flip for fixed degree, the Poisson reduction, local optimality, the saddle-level gap bound and the K_{6,6} cycle count.

**Limits.**
- The degree-weighted results rest on a large-N saddle, verified by MCMC to about 1% at F=32 but not proved.
- Stiffness weighting used the frozen scalar.
- Triangle avoidance was evaluated only in its θ→∞ base-pair limit.
- The component-count g_c uses product dressing.
- Only unit parameters were evaluated.
- Connectivity of B is built into the backbone, not derived.
