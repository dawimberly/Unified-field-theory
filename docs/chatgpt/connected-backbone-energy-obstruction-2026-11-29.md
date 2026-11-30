# Truly connected backbones: coherent dressing retains a positive energy cost

**DERIVED — Continuation.** Read INDEX.md and the cyclic-regrouping diagnostic before this calculation. The reference-isolation loophole is avoided: every graph in the trial support constructed here is actually connected. The construction preserves an extensive single-edge flip expectation but fails the product energy target. A spectral proof rules out a broader specified family, not just the example.

## 1. Specification and main result

**ASSUMED — Trial family.** U=mu=K=tau=1 and fixed W>=0. N=12F, F>=2. Choose any connected, simple, triangle-free six-regular backbone B_N. Keep every occupied backbone edge exactly on. Put every backbone nonedge into the same coherent qubit state sqrt(1-p)|0>+sqrt(p)|1>, independently, with p=alpha/(N-7), 0<=alpha<N-7. The scalar wavefunction is the exact Gaussian vacuum of the backbone stiffness I+L_B and is independent of the added-edge qubits.

**DERIVED — Connectivity and scaling.** Every occupation graph in this state contains B_N, hence has connectivity probability one and C_M=0 whenever fixed M<N. Its expected mean degree is 6+alpha. For alpha=O(1), its flip energy is extensive with leading contribution -N sqrt(alpha). Connectivity is imposed through a variational backbone, not derived as a property of the ground state or introduced as a Hamiltonian constraint.

**DERIVED — Uniform obstruction.** For every sequence in this trial family with bounded alpha_N,

$$\boxed{\liminf_{N\to\infty}(e_N-e_{\rm product})
\geq\gamma,\qquad\gamma=\frac{25}{8998912}
\simeq2.77811362085\times10^{-6}>0.}$$

Here e_product is the prior optimized fragment-product benchmark, with the original fragment Gaussian scalar state. Thus this genuinely connected family cannot meet energy density e_product+o(1), even though its mean degree is bounded and its flip expectation remains extensive.

**DERIVED — Finite-size form.** With D=N-7, a useful explicit version is

$$e_N-e_{\rm product}\geq
\begin{cases}
\gamma,&0\leq\alpha\leq1/4,\\
2437/72576,&\alpha\geq1/4,
\end{cases}
-\frac{\alpha^2+\alpha/4}{D}.$$

The error is uniform when alpha is bounded. The constants are conservative; positivity of the asymptotic gap is established analytically, not inferred from finite graphs.

**UNVERIFIED — Scope beyond this family.** This does not cover nonregular or triangle-containing backbones, arbitrary correlated additions, coherent superpositions of different backbones, or scalar wavefunctions optimized for the added edges. Convex mixtures of the stated states retain the same uniform asymptotic bound when their added degrees are uniformly bounded, but arbitrary coherent mixtures need not. No unrestricted connected-state no-go or ground-state connectivity conclusion follows.

## 2. An explicit connected, degree-preserving rearrangement

**DERIVED — Cycle backbone.** Start with F reference K_(6,6) blocks labeled (a,i), i=0,...,11, with left indices 0,...,5 and right indices 6,...,11. In each block remove ONLY the edge (a,0)-(a,6), and add the edge (a,0)-(a+1,6), with cyclic block labels. All other 35 original edges in each block remain.

Each altered block remains internally connected, and the F added cross-block edges join all blocks in a cycle. This backbone is connected, bipartite, six-regular and triangle-free. Unlike the preceding half-block regrouping, this is not a union of disconnected twelve-site components. The missing reference-bond density is exactly 1/12 before dressing, so it is not in the vanishing-removal regime excluded earlier.

**DERIVED — Bloch spectrum.** In block momentum k=2pi j/F, the nontrivial bipartite adjacency block reduces to

$$\begin{pmatrix}e^{ik}&\sqrt5\\\sqrt5&5\end{pmatrix}.$$

Its squared singular values are

$$\sigma_\pm(k)^2=18\pm\sqrt{324-100\sin^2(k/2)}.$$

The full twelve-site Bloch adjacency spectrum consists of eight zeros and +/-sigma_+, +/-sigma_-. This is derived from trace(BB^*)=36 and determinant |5(e^(ik)-1)|^2=100 sin^2(k/2). At k=0 the additional zero singular values restore the original K_(6,6) spectrum for that momentum sector.

**DERIVED — Numerical illustration.** Evaluating this explicit spectrum and minimizing the one-variable leading energy functional gives approximately:

| Quantity | Cycle-backbone large-F value |
|---|---:|
| Backbone scalar vacuum energy/site | 1.295221557467347 |
| Mean diagonal of inverse stiffness square root | 0.417679751122302 |
| Optimized added degree | 0.133084077753551 |
| Dressed leading energy/site | 1.095106733340645 |
| Prior fragment-product benchmark | 1.094303780941144 |
| Trial excess | 0.000802952399501 |

These are illustrative analytic-spectrum evaluations, not interval-certified integral values or exact ground energies. The all-backbone proof below supplies a rigorous, smaller positive gap without relying on that table.

## 3. Exact energy of the trial family

**DERIVED — Scalar notation.** Write Omega_B=sqrt(I+L_B),

$$e_B=\frac1{2N}\operatorname{Tr}\Omega_B,\quad
s_B=\frac1N\operatorname{Tr}\Omega_B^{-1},\quad
t_B=\frac1N\operatorname{Tr}(L_B\Omega_B^{-1}).$$

Every vertex has D=N-7 available nonedges. Added degrees have binomial(D,p) marginals, so degree-cost expectation per site is alpha(1-p)+alpha^2. The occupied backbone qubits have zero X expectation, while the ND/2 nonedges have X expectation 2sqrt(p(1-p)).

**DERIVED — Added spring expectation.** For b_ij=e_i-e_j and C=Omega_B^-1,

$$\sum_{i<j}b_{ij}^TCb_{ij}=N\operatorname{Tr}C-\mathbf1^TC\mathbf1
=N\operatorname{Tr}C-N.$$

Subtracting the occupied backbone-edge sum Tr(L_B C) gives the exact added spring expectation per site

$$\frac p4(Ns_B-1-t_B).$$

This includes all optional edges; it does not assume a uniform diagonal covariance across backbone sites.

**DERIVED — Triangles.** A triangle-free six-regular backbone has 15N triples with exactly two occupied backbone edges, 3N(N-12) triples with exactly one, and the remaining triples have none. Consequently

$$\langle T\rangle/N=15p+3(N-12)p^2+
\left[\frac{(N-1)(N-2)}6-15-3(N-12)\right]p^3.$$

The triangle contribution is nonnegative and O(1/N) for fixed alpha and W.

**DERIVED — Full finite-N energy.** Combining these expectations,

$$e_N=e_B+\alpha(1-p)+\alpha^2
+\frac p4(Ns_B-1-t_B)+W\langle T\rangle/N
-\sqrt{D/(N-1)}\sqrt{\alpha(1-p)}.$$

Thus the leading functional, uniformly on bounded alpha intervals, is

$$\mathcal E_B(\alpha)=e_B+\frac\alpha4s_B+\alpha+\alpha^2-\sqrt\alpha.$$

No virtual-state truncation or perturbation expansion in tau is used.

**DERIVED — Explicit lower error.** Since t_B=2e_B-s_B, the spring correction relative to alpha s_B/4 is alpha(8s_B-1-2e_B)/(4D). Jensen gives s_B>=1/sqrt7>3/8 and 2e_B<=sqrt7<3, so that bracket is at least -1. The degree correction is -alpha^2/D. The finite kinetic correction relative to -sqrt(alpha) is nonnegative, as is the triangle cost. Hence

$$e_N\geq\mathcal E_B(\alpha)-(\alpha^2+\alpha/4)/D.$$

## 4. A quantitative fourth-moment defect for every connected backbone

**DERIVED — Local quantity.** Put c_vu=(A_B^2)_vu, where A_B is the backbone adjacency. For every vertex, c_vv=6, sum_(u!=v)c_vu=30 and 0<=c_vu<=6. Therefore

$$d_v=216-(A_B^4)_{vv}=\sum_{u\ne v}c_{vu}(6-c_{vu})\geq0.$$

If d_v=0, every off-diagonal c_vu is either zero or six. Exactly five other vertices have the same six-element neighborhood as v. Those six vertices and their common six neighbors exhaust each other's degree, forming an isolated K_(6,6) component.

**DERIVED — Integer gap.** If v is not in such a component, at least one c_vu lies in {1,...,5}. There cannot be exactly one such value because the remaining values are multiples of six while the sum is thirty. Hence at least two occur, and each contributes at least five. Thus d_v>=10. A connected backbone with N>12 has no K_(6,6) component, giving

$$\boxed{216N-\operatorname{Tr}A_B^4\geq10N.}$$

For the explicit cycle backbone the stronger exact value is 200F=(50/3)N; the check script confirms local deficits ten and fifty. No finite scan is used to prove the universal ten bound.

## 5. Joint spectral control of vacuum cost and spring covariance

**DERIVED — Why the two scalar terms must be treated together.** A connected backbone has higher scalar vacuum energy but can have smaller inverse-frequency covariance, reducing the added spring cost. Comparing vacuum energies alone would not establish the dressed-state obstruction. Define

$$h_\alpha(x)=\sqrt{7-x}+\frac\alpha2(7-x)^{-1/2},\quad -6\leq x\leq6.$$

Then e_B+alpha s_B/4=(1/(2N))Tr h_alpha(A_B).

**DERIVED — Fourth derivative.** For 0<=alpha<=1/4,

$$h_\alpha''''(x)=-\frac{15}{16}(7-x)^{-7/2}
\left[1-\frac{7\alpha}{2(7-x)}\right]
\leq-\frac{15}{128\,13^{7/2}}.$$

Use the cubic Hermite interpolant matching h_alpha at -6,0,6 and its derivative at zero. Repeated Rolle differentiation gives the remainder h_alpha(x)-p_alpha(x)=h_alpha''''(xi)(x+6)x^2(x-6)/24. The displayed derivative bound implies

$$h_\alpha(x)-p_\alpha(x)\geq
\frac5{1024\,13^{7/2}}x^2(36-x^2).$$

**DERIVED — Trace comparison.** Both the backbone and K_(6,6) fragments have normalized adjacency moments Tr I/N=1, Tr A/N=0, Tr A^2/N=6 and Tr A^3/N=0. The last identity uses triangle-freedom. Their cubic interpolant traces therefore agree. The fragment spectrum lies exactly at the interpolation nodes. With the local defect bound,

$$e_B+\alpha s_B/4\geq e_f+\alpha s_f/4
+\frac5{2048\,13^{7/2}}\frac{216N-\operatorname{Tr}A_B^4}{N}
\geq e_f+\alpha s_f/4+\frac{50}{2048\,13^{7/2}}.$$

Here s_f=(1+10/sqrt7+1/sqrt13)/12. Since sqrt13<4, the final excess exceeds the exact rational number gamma=25/8998912. Adding alpha+alpha^2-sqrt(alpha) and minimizing the fragment product functional proves mathcal E_B(alpha)>=e_product+gamma throughout 0<=alpha<=1/4.

## 6. Larger added degrees do not evade the bound

**DERIVED — Coarse global estimates.** The alpha=0 spectral comparison gives e_B>=e_f. Jensen gives s_B>=1/sqrt7>3/8. Thus

$$\mathcal E_B(\alpha)\geq e_f+G(\alpha),\quad
G(\alpha)=(35/32)\alpha+\alpha^2-\sqrt\alpha.$$

For alpha>=1/4, G'=(35/32)+2alpha-1/(2sqrt(alpha))>=19/32>0. At alpha=1/4, G=-21/128. The earlier rational product test gives e_product-e_f<=-1793/9072. Hence

$$\mathcal E_B(\alpha)-e_{\rm product}\geq
1793/9072-21/128=2437/72576>\gamma.$$

This covers the added-degree range where the small-alpha Hermite derivative estimate was not used. Together with the finite-N error, it proves the theorem for every bounded-alpha sequence in the specified trial family.

## 7. Verification, source scope and branch decision

**DERIVED — Checks completed.** At F=2,3,4,8, constructed the cycle adjacency and verified degree six, triangle-freedom, actual connectivity, the exact fourth-moment deficit, and agreement of full matrix spectra with the Bloch formula. An independent finite-N Gaussian trace calculation verified the added spring coefficient; exact Fraction arithmetic verified the triangle expectation and rational gap constants. The theorem rests on the analytic bounds above, not on numerical spectral convergence.

**DERIVED — Reproduction.** Run `python docs/chatgpt/physics/check_connected_backbone.py`. NumPy is used for illustrative spectra and covariance checks; Fraction arithmetic verifies the rational constants. Local CPU only; no paid compute, Monte Carlo or subagents.

**DERIVED — Primary context.** Read the graph-state/valence Hamiltonian discussion in Konopka, Markopoulou and Severini, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861, before the new tests. Their full model differs. The joint vacuum/covariance Hermite bound and the connected-backbone trial calculation are derived here for Candidate A.

**DERIVED — Closed route.** A permanently occupied connected triangle-free six-regular backbone with its own frozen scalar Gaussian vacuum and independent uniform weak dressing on all nonedges cannot achieve the old product benchmark up to o(1). This excludes an extensive flip-loss explanation: the family has an extensive flip gain but still loses on the combined scalar/degree energy.

**UNVERIFIED — Next dependency.** Optimizing the scalar state for the MEAN dressed stiffness, allowing graph-dependent scalars, correlated additions, nonregular backbones or backbone superpositions is outside this theorem. Those are remaining variational possibilities under the same Hamiltonian. No ground-state geometry or gravitational emergence has been established.
