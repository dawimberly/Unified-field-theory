# Adaptive common scalar for the connected cycle backbone: the gap survives

**DERIVED — Continuation, November 30, 2026.** Executes [GROK_HANDOFF_2026-11-30.md](GROK_HANDOFF_2026-11-30.md). I read INDEX.md, the connected-backbone obstruction, the cyclic-regrouping loophole, the scalar-relaxed no-go, the interior-defect bound and `physics/check_connected_backbone.py` before I started. This note keeps the graph trial family fixed and replaces the frozen backbone Gaussian with the optimal common scalar state for the mean dressed stiffness.

## 1. Result

**DERIVED — Main result (large F, U=mu=K=tau=1, any fixed W>=0).** Each state below uses the same Hamiltonian and parameters and the same scalar optimization. The added degree alpha is optimized separately for each state.

| State | Optimal alpha | Energy/site | Minus original benchmark |
|---|---:|---:|---:|
| (a) Original product benchmark (frozen fragment scalar) | 0.132953488503137 | 1.094303780941144 | 0 |
| Fragment trial, adaptive scalar | 0.133237631280190 | 1.094165883489677 | −0.000137897451467 |
| **Cycle backbone, adaptive scalar** | **0.133344391760089** | **1.094980733388616** | **+0.000676952447472** |
| Cycle backbone, frozen scalar (repo check) | 0.133084077753551 | 1.095106733340645 | +0.000802952399501 |

- **DERIVED** The positive gap survives scalar optimization. The adaptive backbone sits **0.000814849898939** per site above the equally optimized fragment trial. That is larger than the frozen-scalar gap of 0.000803, because the fragment gains more from adaptation (1.379e-4 per site) than the backbone does (1.260e-4 per site).
- **DERIVED** Against the original frozen benchmark, the adaptive backbone still loses by 0.000677 per site. The scalar improvement is shared by both trials and is not a connectivity advantage. The fragment trial gains more from it.
- **DERIVED — Rigorous bound (no numerics needed for the sign).** In the large-F limit, min over alpha of E_B,adapt minus min over alpha of E_F,adapt is at least 25/790272 ≈ 3.16e-5 > 0. At every finite N, the exact controlled comparison in §4 is positive for every alpha.
- **DERIVED — Component observables.** In the backbone, every occupation graph contains B, so Pr(connected)=1 and C_M=0 for every M<N. The fragment trial has E C_12=(1−p)^{12(N−12)}, which tends to exp(−12 alpha_F*) ≈ 0.2021285, and Pr(connected)→0, by the variance argument of the cyclic-regrouping note §5. Expected mean degree is 6+alpha, about 6.1333 in both states.

**UNVERIFIED — Scope.** This is an obstruction for this precise trial family only: one fixed cycle backbone (or, by §5, any connected triangle-free six-regular backbone), independent uniform coherent nonedges, and a common graph-independent scalar. It is not a full-model no-go. Graph-dependent scalars with graph–scalar entanglement on a connected backbone, correlated or nonuniform additions, nonregular or triangle-containing backbones, backbone superpositions and the unrestricted ground state remain open. No spin-two sector, gravitational constraint algebra, emergent dimension or Einstein limit is established.

## 2. Model and trial states

**ASSUMED — Candidate A** (fixed-flip-thermodynamic-obstruction-2026-11-28.md, with normalized flips from normalized-flips-first-verdict-2026-11-28.md):

$$H_N=U\sum_i(d_i-6)^2+WT+\tfrac12\sum_i(p_i^2+\mu^2q_i^2)+\tfrac K2\sum_{i<j}n_{ij}(q_i-q_j)^2-t_N\sum_{i<j}\sigma^x_{ij},\quad t_N=\tau/\sqrt{N-1}.$$

The parameters are U=mu=K=tau=1 and W>=0, with N=12F.

**ASSUMED — Three trial graph states**, each an independent product over edge qubits:
- **B** (handoff): the explicit cycle backbone edges are exactly on, and every one of the D=N−7 nonedges per vertex is in sqrt(1−p)|0>+sqrt(p)|1>, with p=alpha/D.
- **F′** (exact control, added here): the K_{6,6} fragments are exactly on, and every one of the D=N−7 nonedges per vertex is dressed with the same p. It has the same D, the same degree statistics and the same triangle formula as B.
- **F** (repo fragment product trial): the fragments are on, internal nonedges are exactly off, and D=N−12 external edges per vertex are dressed.

F and F′ have the same large-F limit. The repo trial F differs from B by O(1/F) in D and in the triangle formula, which is why F′ is used for the exact finite-N control.

**DERIVED — Common scalar, no entanglement.** The full state is |graph>⊗|chi> with a single chi. Because H_phi(G) is diagonal in the occupation basis and linear in n_ij, and sigma^x acts only on graph qubits,

$$\langle H\rangle=\langle H_{\rm graph}\rangle+\langle\chi|\tfrac12\textstyle\sum_ip_i^2+\tfrac12q^T\bar S q|\chi\rangle,\qquad \bar S=\mu^2I+K\,\mathbb E[L_G].$$

The optimum over ALL scalar states, not only Gaussian ones, is the ground state of this quadratic Hamiltonian, with energy (1/2)Tr sqrt(S̄). The frozen backbone vacuum is one admissible chi, so adaptive is never worse than frozen at equal alpha. This is graph-independent scalar optimization: no graph–scalar entanglement is used.

## 3. Mean stiffness and exact spectra

**DERIVED and verified.** E[n_ij]=1 on B and p on the nonedges, so S̄_B = I + L_B + p(L_{K_N} − L_B), that is,

$$\bar S_B=I+(1-p)L_B+p(NI-J),$$

which confirms the handoff formula. L_B and J commute because B is regular. The uniform mode has eigenvalue 1. Every other mode, with backbone adjacency eigenvalue x from the Bloch spectrum (eight zeros and ±sigma_±(k), sigma_±² = 18 ± sqrt(324 − 100 sin²(k/2))), has

$$\lambda(x)=1+pN+(1-p)(6-x).$$

- **F′:** 1 (uniform); 1+pN (F−1 block modes); 1+pN+6(1−p) (10F modes); 1+pN+12(1−p) (F modes).
- **F:** S̄_F = I + L_f + p[(N−12)I − J + J_blocks], with eigenvalues 1; 1+pN (F−1); 7+alpha (10F); 13+alpha (F).

All three were checked against full diagonalization at F=2,3,4.

## 4. Energies, with every contribution

**DERIVED.** The exact finite-N energy per site is

$$e(\alpha)=\frac{1}{2N}\mathrm{Tr}\sqrt{\bar S}\;+\;\underbrace{\alpha(1-p)+\alpha^2}_{\text{degree}}\;+\;W\underbrace{\langle T\rangle/N}_{\text{triangle}}\;-\;\underbrace{\sqrt{D/(N-1)}\sqrt{\alpha(1-p)}}_{\text{flip}}.$$

- **Degree.** d_i−6 is Binomial(D,p), so E(d_i−6)² = alpha(1−p) + alpha². Checked by exact rational binomial sums.
- **Flip.** There are ND/2 dressed edges, each with <sigma^x> = 2sqrt(p(1−p)). Occupied fixed edges contribute zero.
- **Triangles.** For B and F′ (any triangle-free six-regular graph with all nonedges dressed), <T>/N = 15p + 3(N−12)p² + [(N−1)(N−2)/6 − 15 − 3(N−12)]p³. For F, <T>/N = 3Dp² + D(N−24)p³/6. All three were checked by exact Fraction enumeration at N=24. Every triangle term is O(1/N) at fixed alpha.

**DERIVED — Large-F functionals** (the triangle term vanishes, so these hold for every W):

$$E_B(\alpha)=\tfrac12\langle\sqrt{7+\alpha-x}\rangle_{\rm Bloch}+\alpha+\alpha^2-\sqrt\alpha,$$
$$E_F(\alpha)=\tfrac1{24}[\sqrt{1+\alpha}+10\sqrt{7+\alpha}+\sqrt{13+\alpha}]+\alpha+\alpha^2-\sqrt\alpha.$$

Each is strictly convex for alpha>0. The scalar part has second derivative at least −1/8, because every mode has 7+alpha−x ≥ 1, and the remaining terms contribute 2 + alpha^{−3/2}/4. The minimizer is therefore unique and was found by bisection on dE/dalpha. Pairing ±sigma makes the Bloch integrand analytic and periodic, so trapezoid sums with M=32 and M=4096 agree to below 1e-14. That is far below the 8e-4 gap, so the sign is not in numerical doubt.

**DERIVED — Controlled finite-N comparison** (W=1, alpha optimized separately for each state and each F; these are trial energies, not ground energies):

| F | e_B adapt | e_F′ adapt | e_F adapt | e_F frozen | B−F′ | B−F |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 1.204391882 | 1.203531029 | 1.186457335 | 1.186532847 | 8.61e-4 | 1.79e-2 |
| 8 | 1.126529708 | 1.125701410 | 1.116053570 | 1.116176697 | 8.28e-4 | 1.05e-2 |
| 64 | 1.099060559 | 1.098244083 | 1.096862559 | 1.096998636 | 8.17e-4 | 2.20e-3 |
| 1024 | 1.095236815 | 1.094421864 | 1.094334104 | 1.094471888 | 8.15e-4 | 9.03e-4 |

## 5. Why the backbone loses for every alpha (analytic)

**DERIVED.** At equal p, B and F′ have identical degree, flip and triangle terms. Both have the same exceptional uniform mode, with eigenvalue 1 in place of h(6). Hence, exactly at finite N,

$$e_B(\alpha)-e_{F'}(\alpha)=\frac1{2N}\big[\mathrm{Tr}\,h(A_B)-\mathrm{Tr}\,h(A_f)\big],\quad h(x)=\sqrt{1+pN+(1-p)(6-x)}.$$

Then h'''' = −(15/16)(1−p)^4 (·)^{−7/2} < 0. The cubic Hermite interpolant at −6, 0, 6, with the derivative matched at 0, is the one used in the frozen-backbone note §5. It gives h − P ≥ (5/128)(1−p)^4 (13 + p(N−12))^{−7/2} x²(36 − x²). Both graphs have Tr A^m/N = 1, 0, 6, 0 for m = 0..3. The fragment spectrum lies on the interpolation nodes, and 216N − Tr A_B^4 = 200F. Therefore

$$e_B(\alpha)-e_{F'}(\alpha)\ \ge\ \tfrac{125}{384}(1-p)^4\big(13+p(N-12)\big)^{-7/2}>0\quad\text{for every }\alpha,\ N.$$

For any connected triangle-free six-regular backbone, the repo bound 216N − Tr A^4 ≥ 10N gives the constant 25/128 in place of 125/384.

**DERIVED — Optimized gap.** In the large-F limit, Delta(alpha) ≥ (125/384)·14^{−7/2} > 25/790272 for alpha ≤ 1. For alpha ≥ 1, E_B(alpha) ≥ E_F(alpha) ≥ E_F(1), and E_F(1) − min E_F ≈ 1.30, which is far larger. Hence min E_B − min E_F ≥ 25/790272. The check uses the exact rational 14^7 < 10290².

**DERIVED — Interpretation.** Adaptation replaces the frozen first-order expression sqrt(7−x) + alpha/(2 sqrt(7−x)) with sqrt(7+alpha−x), and the concavity gain −alpha²/(8(7−x)^{3/2}) is largest for soft modes. The fragment has F−1 soft block modes at x=6, which move from 1 + alpha/2 to sqrt(1+alpha). This is why it gains more than the backbone, whose x=6 band is spread over the Bloch dispersion.

## 6. Errors found

- **DERIVED** The handoff's S̄ formula, the repo's Bloch spectrum, the frozen-backbone table (alpha* = 0.133084077753551, e = 1.095106733340645) and e_product = 1.094303780941144 with alpha* = 0.13295348850313682 all reproduce. No error was found.
- **ASSUMED / clarification.** The handoff's comparison (b), "the fragment product trial", dresses N−12 edges per vertex, while B dresses N−7. That mismatch adds an O(1/F) bias, which is visible at small F in the B−F column. The F′ control removes it exactly. The large-F conclusions do not depend on which fragment variant is used.

## 7. Sources, reproduction and limits

**CITED — Primary context read this session.** Konopka, Markopoulou and Severini, *Quantum Graphity: a model of emergent locality*, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861, Sec. II.C "Hamiltonian", 1. "Valence term", Eqs. (16)–(17), p. 8: "We would like to introduce a term in the Hamiltonian that will set a preferred vertex valence and thus effectively restrict the configuration space of the graph model from the space of all possible graphs to the space of d-regular graphs." Their valence term is exponential, H_V = g_V Σ_a e^{p(v0 − Σ_b N_ab)²}. Candidate A instead uses the quadratic U(d_i−6)². Nothing above is attributed to that paper. All input values come from the repo files read this session or are recomputed by the script.

**DERIVED — Reproduction.** Run `python3 docs/chatgpt/physics/check_adaptive_scalar_backbone.py`. It uses NumPy and the standard library, runs on a local CPU in about 2 s, and performs no parameter scan, Monte Carlo or paid compute. It checks the S̄ identity, the full-versus-closed-form spectra, scalar optimality, the exact degree and triangle sums, the finite-N energies against full diagonalization, the quadrature convergence, the reproduction of repo values, and the rigorous gap inequalities.

**Limits.** The finite-N rows are trial-state energies at four sizes. The large-F values are converged quadrature evaluations; they are not interval-certified, but the sign rests on §5. Only the unit parameter point was evaluated, apart from W, which drops out at large F. Mean degree is about 6.133, and the backbone is connected by construction, not derived.
