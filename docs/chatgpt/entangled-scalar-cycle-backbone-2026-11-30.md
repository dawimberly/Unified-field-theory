# Graph-dependent (entangled) scalar on the connected cycle backbone: the gap survives

**DERIVED — Continuation, November 30, 2026.** This follows [adaptive-scalar-cycle-backbone-2026-11-30.md](adaptive-scalar-cycle-backbone-2026-11-30.md) (commit 9264cc9). There, one common scalar state could not reward connectivity. Here each graph configuration gets its own scalar state. The conventions, Hamiltonian and trial families are unchanged from the handoff and that note.

## 1. Result

**DERIVED (numerical, exact sampling; statistical errors stated).** The entangled scalar does not flip the sign. It lowers every trial by about 4–5×10⁻⁴ per site, and the fragments gain slightly more. As a result, the backbone–fragment gap widens slightly instead of closing.

W=1, U=mu=K=tau=1. Alpha was optimized for each state, using a 5-point grid and a fit of the form c0+c1α+c2α²+c3√α; the fit reproduces the exact common-scalar minima to within 1e-8. The entangled values are optimized over the interpolation λ described in §2.

| F (N) | State | Common scalar | Entangled scalar (optimal λ) | α* (entangled) | Lower bound, ANY χ_G | Pr(connected) | C_12 |
|---|---|---:|---:|---:|---:|---:|---:|
| 2 (24) | B | 1.204392 | 1.204219 | 0.0428 | 1.204083 | 1 | 0 |
| | F′ | 1.203531 | 1.203354 | 0.0428 | 1.203208 | 0.305 | 0.695 |
| | F | 1.186457 | 1.186044 | 0.0781 | 1.185829 | 0.610 | 0.390 |
| 4 (48) | B | 1.155412 | 1.155038 | 0.0814 | 1.154798 | 1 | 0 |
| | F′ | 1.154570 | 1.154188 | 0.0814 | 1.153935 | 0.132 | 0.426 |
| | F | 1.138692 | 1.138135 | 0.1080 | 1.137833 | 0.298 | 0.275 |
| 8 (96) | B | 1.126530 | 1.126016 | 0.1062 | 1.125715 | 1 | 0 |
| | F′ | 1.125701 | 1.125178 | 0.1062 | 1.124863 | 0.060 | 0.300 |
| | F | 1.116054 | 1.115429 | 0.1215 | 1.115087 | 0.106 | 0.234 |

The original frozen-scalar product benchmark at the same sizes is 1.186533 (F=2), 1.138800 (F=4) and 1.116177 (F=8), and 1.094303781 at large F. The F=4 value is computed from the same closed form as in 9264cc9. Pr(connected) and C_12 (the fraction of sites in components of size ≤12) were sampled at the grid point nearest α*.

| F | B−F′, common scalar | B−F′, entangled | B lower bound − F′ entangled | B−F, entangled |
|---|---:|---:|---:|---:|
| 2 | +8.61e-4 | +8.65e-4 ± 4e-6 | +7.29e-4 | +1.82e-2 |
| 4 | +8.42e-4 | +8.50e-4 ± 6e-6 | +6.10e-4 | +1.69e-2 |
| 8 | +8.28e-4 | +8.38e-4 ± 8e-6 | +5.37e-4 | +1.06e-2 |

- **DERIVED — No sign flip.** The backbone remains above the edge-matched control F′ by 8.4e-4 per site, which is 100σ or more, and further above the repo fragment trial F. The repo trial's larger gap is mostly the O(1/F) bias from dressing N−12 rather than N−7 edges.
- **DERIVED — Stronger statement.** The penalty-free lower bound covers every graph-dependent scalar state with these product amplitudes, including the unrestricted conditional optimum with overlaps set to 1. Even this bound for B lies above the actual entangled F′ trial by 5.4e-4 at F=8, and at every sampled α, by 60σ or more.
- **DERIVED — Does concavity favour the fragments?** Yes, slightly. At F=8 and α≈0.106:
  - Jensen gain J: 8.10e-4 for B and 8.34e-4 for F′.
  - Overlap penalty at λ=1: 4.71e-4 for B and 4.97e-4 for F′.
  - Net gain at optimal λ: 5.1e-4 for B and 5.2e-4 for F′.
  - The overlap penalty eats roughly 58–60% of the λ=1 gain. Partial adaptation (λ*≈0.63) recovers part of it.
- **UNVERIFIED — Large-F estimate, leading order in α.** Exact single-edge coefficients on the bare graphs at F=32 (400 random pairs, seed 7) give, per added edge, a conditional gain g and an overlap deficit d:
  - Backbone: g=0.016165±3e-5, d=0.001605±5e-6.
  - Fragment: g=0.016773, d=0.001710, both exact by block symmetry.
  - At α=0.1333, the net gains J²/(J+P) are 6.98e-4 for B and 7.17e-4 for F, and the penalty-free gains are 1.077e-3 and 1.118e-3.
  - This predicts a large-F gap of about 8.2e-4 to 8.4e-4. The estimate is not controlled beyond O(α), so the large-F claim stays UNVERIFIED. The finite-F trend (8.65 → 8.50 → 8.38 e-4) is consistent with it.

**UNVERIFIED — Scope.** This is a trial-family result, not a full-model no-go. It covers independent product edge amplitudes on a fixed cycle backbone with arbitrary graph-dependent scalar states (bound), or the λ-interpolated conditional Gaussians (actual trial). It does not cover nonproduct or correlated edge amplitudes, amplitudes that depend on the scalar, nonregular backbones, backbone superpositions or the unrestricted ground state. Rigorous large-F bounds were not obtained, and only unit parameters were evaluated. No spin-two sector, gravitational constraint algebra, emergent dimension or Einstein limit is established.

## 2. Trial state and exact energy

**ASSUMED — Trial.** The trial state is |Ψ⟩ = Σ_G √P_p(G) |G⟩⊗|χ_G⟩. Here P_p is an independent Bernoulli(p) distribution over the dressed edges, the fixed edges are exactly on, and p=α/D. The scalar state χ_G is the Gaussian ground state of

$$S_\lambda(G)=\bar S+\lambda\,(S(G)-\bar S),\qquad S(G)=I+L_G,\quad \bar S=\mathbb E_p[S(G)].$$

λ=0 reproduces the common-scalar trial of 9264cc9 exactly. λ=1 is the conditional optimum, where χ_G is the vacuum of each configuration. The three graph families are the same as before:
- **B:** cycle backbone, all D=N−7 nonedges dressed.
- **F′:** K_{6,6} fragments, all D=N−7 nonedges dressed.
- **F:** repo fragment trial, with the D=N−12 external edges dressed.

**DERIVED — Energy, every term.**
- Degree, α(1−p)+α², and triangles, W⟨T⟩/N: these terms are diagonal in the graph basis, so they are unchanged (closed forms verified in 9264cc9).
- Scalar: E_G[(Tr Ω_λ + Tr S(G) Ω_λ⁻¹)/4]/N, where Ω_λ = √S_λ(G). This uses the Gaussian expectations ⟨q qᵀ⟩ = Ω_λ⁻¹/2 and ⟨p pᵀ⟩ = Ω_λ/2. At λ=1 it is exactly ½Tr√S(G) for each G.
- Flip: σˣ_e maps |G⟩ to |G⊕e⟩, so

$$\langle\sigma^x_e\rangle=2\sqrt{p(1-p)}\;\mathbb E_{G\setminus e}\,\langle\chi_{G\setminus e}|\chi_{G\cup e}\rangle .$$

  The flip energy per site is therefore −√(D/(N−1))·√(α(1−p))·Ō, with Ō the overlap averaged uniformly over dressed edges and over the rest of the graph.

**DERIVED — Gaussian overlap.** For normalized vacua ψ_A ∝ det(Ω_A)^{1/4} e^{−qᵀΩ_A q/2},

$$\langle\chi_A|\chi_B\rangle=\frac{\det(\Omega_A\Omega_B)^{1/4}}{\det\!\big((\Omega_A+\Omega_B)/2\big)^{1/2}}\in(0,1].$$

This was checked against direct two-mode grid integration to 1e-10. For one edge change, S_λ(G∪e) − S_λ(G∖e) = λ b bᵀ with b = e_i − e_j. Linearizing Ωδ + δΩ = λ b bᵀ in the eigenbasis of Ω (frequencies ω_m, components b_m) gives

$$1-\langle\chi_{G\setminus e}|\chi_{G\cup e}\rangle=\frac{\lambda^2}{16}\sum_{m,n}\frac{b_m^2b_n^2}{\omega_m\omega_n(\omega_m+\omega_n)^2}+O(\lambda^3),$$

which was checked numerically. The deficit does not vanish with N: a single added spring between distant sites changes both endpoints' local zero-point structure by O(1). The flip penalty is therefore O(√α) per site, while the conditional (Jensen) gain is O(α).

**DERIVED — Choice of λ.** The scalar gain is approximately J[1−(1−λ)²] and the penalty approximately λ²P. This gives λ* = J/(J+P) and a net gain of about J²/(J+P), where J and P are measured at λ=1. The energy is then sampled exactly at λ*, so every reported entangled energy is a genuine trial energy (up to sampling error), not a model value.

**DERIVED — Lower bound for any graph-dependent scalar.** For any states χ_G with the same amplitudes, ⟨χ_G|H_φ(G)|χ_G⟩ ≥ ½Tr√S(G) and |⟨χ_G|χ_{G′}⟩| ≤ 1. Hence

E ≥ degree + triangles − √(D/(N−1))·√(α(1−p)) + E_G[½Tr√S(G)]/N.

This is the "lower bound" column. Jensen's inequality, E_G Tr√S(G) ≤ Tr√S̄, follows here from the variational principle applied to each G, so the conditional optimum is never worse than the common scalar.

## 3. Method and checks

- **Sampling.** Exact sampling of the dressed-edge configurations, with M = 20000, 10000 and 4000 samples per (state, α) point at F = 2, 4 and 8, and seed 1000+F. The same seed gives common random numbers across α and λ.
- **Variance reduction.** The control variate ¼Tr(Ω̄⁻¹(S(G)−S̄))/N has exact mean 0, and its coefficient is 1 for every λ (derived). The overlap is estimated with one uniformly chosen dressed edge per sample, using both its on and off neighbours.
- **Connectivity.** Pr(connected) and C_12 come from union-find on every sampled graph.
- **Assertions.** The script asserts the overlap formula, the λ² expansion and the pointwise lower-bound positivity (more than 5σ at each α).

**DERIVED — Reproduction.** Run `python3 docs/chatgpt/physics/check_entangled_scalar_backbone.py`. It uses NumPy only and runs on a local CPU in about 12 min. Only targeted grids are used (5 α points × 2 λ values per state and size, plus one F=32 single-edge check); there is no broad scan and no paid compute.

**CITED — Primary context read this session.** Konopka, Markopoulou and Severini, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861:
- Sec. II.C.3 "Interaction Terms", Eq. (28), p. 11: "The addition and subtraction move of Fig. 1(b) can be written as H(add) = g(add) Σ′ N_ab N_ac (a_bc + a†_bc) … add or subtract an edge at bc if and only if there are already edges connecting ab and ac."
- Candidate A's flip −t_N Σ σˣ_ij is unconditional and nonlocal, and differs from that move. The paper also says it "mainly stud[ies] static or equilibrium configurations of links and therefore ignore[s] the interactions" (p. 11).
- Nothing above is attributed to that paper. The overlap formula and bounds are derived here and verified numerically.

**Limits.**
- Three finite sizes, unit parameters only.
- Statistical errors are 1σ standard errors. The B−F′ entangled SE uses the largest per-point SE at each size.
- The α* values come from a fitted smooth model; the fit error at the common-scalar minima is below 1e-8.
- The large-F statement rests on the leading-order-in-α single-edge estimate and the finite-F trend, not on a proof.
- Connectivity of B is imposed by the backbone, not derived.
