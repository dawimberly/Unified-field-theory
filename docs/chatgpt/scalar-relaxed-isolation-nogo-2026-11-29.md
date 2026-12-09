> **SEE ERRATA (review 4):** [errata-claude-review-4-2026-12-08.md](errata-claude-review-4-2026-12-08.md) (Claude review 4, PHY-142, 2026-12-08). **SOUND WITH CORRECTIONS, conditional:** unit parameters and fixed K₆,₆ interiors; the bound 2/14175 + (79/400)p − √(p(1−p))/√12 > 0 holds only for p_F < 2.4×10⁻⁷ or p_F > 0.68. The finite-matrix positivity was rebuilt independently (λ_min = +0.0199); the analytic reductions are not machine-checked.

# Isolation no-go with arbitrary scalars and fixed fragment interiors

**DERIVED — Continuation, November 29, 2026.** This extends the earlier unit-parameter fixed-scalar certificate. It removes the assumption that the scalar state is the original fragment Gaussian vacuum. The new finite matrix has been verified by exact BigInt integer and reduced-rational row calculations.

## 1. Statement and exact limits

**ASSUMED — Model sector.** N=12F, F>=2. A fixed partition has exact K_(6,6) internal occupations; all external edge qubits and all scalar coordinates may be in any joint pure or mixed state. Graph-dependent scalar relaxation and arbitrary graph–scalar entanglement are permitted. Parameters U=mu=K=tau=1, W>=0, and t_N=1/sqrt(N-1). Isolation p_F is the average probability that a fragment has zero external degree. Energy density means E/N per original site.

**DERIVED — Bound.** Relative to the same limiting optimized independent-product benchmark e_product used in the preceding checkpoints, every state in this larger sector satisfies

$$\boxed{\frac{E_F}{N}-e_{\rm product}\geq
\frac{2}{14175}+\frac{79}{400}p_F
-\frac{\sqrt{p_F(1-p_F)}}{\sqrt{12}}.}$$

Consequently p_F tending to zero implies

$$\boxed{\liminf_{F\to\infty}(E_F/N-e_{\rm product})
\geq 2/14175 \simeq 0.000141093474427.}$$

In particular the excess eventually exceeds 1/10000. No mean-degree assumption is needed for this bound, so it includes the requested alpha=O(1) class. If p_F=O(F^(-gamma)), the displayed lower bound differs from its positive limit by O(F^(-gamma/2)).

**DERIVED — Branch decision.** At unit parameters, scalar relaxation and graph–scalar entanglement ALONE cannot restore alternative (A) while the fragment interiors remain fixed. Alternative (B) now holds in that larger sector.

**UNVERIFIED — Remaining scope.** States changing fragment interiors, coherent superpositions of different interior patterns/partitions, other parameter values, and the unrestricted Candidate A ground-state geometry are not covered. No full-model no-go, spin-two sector, gravitational constraint algebra, emergent dimension or Einstein limit is obtained.

## 2. Why simply discarding the external spring cost fails

**DERIVED — Diagnostic.** Positivity of external springs would give H_phi(G)>=N e_f, with e_f=(1+10sqrt(7)+sqrt(13))/24. The resulting auxiliary hard-star operator is

$$Q_0\sum_{i=1}^{12}[n_i^2-(a_i+a_i^\dagger)/2]Q_0,$$

where Q_0 excludes the joint occupation vacuum. This lower comparison is too weak to prove the desired energy separation.

**DERIVED — Explicit auxiliary trial.** Let each of twelve auxiliary modes have unnormalized amplitudes (1,a,b,c) in occupation levels zero through three, with a=51944/100000, b=9318/100000 and c=894/100000. Project their tensor product off the joint vacuum and normalize. Put

$$S=1+a^2+b^2+c^2,\quad d=a^2+4b^2+9c^2,\quad z=a+\sqrt2 ab+\sqrt3 bc.$$

Its auxiliary energy per original-site factor twelve is

$$e_{\rm aux}=\frac{(d-z)S^{11}+a}{S^{12}-1}.$$

Using the EXACT lower radical bounds sqrt(2)>1414213562373/10^12 and sqrt(3)>1732050807568/10^12 gives an exact-rational upper bound e_aux<-0.20573712.

**DERIVED — Comparison.** For the physical product functional F(alpha)=(1+eta)alpha+alpha^2-sqrt(alpha), eta>=5/48. Writing y=sqrt(alpha) and using (y^2-1/8)^2>=0 yields F(alpha)>=-833/4160 approximately -0.20024038. Thus even the exact minimum of the spring-discarded auxiliary star is below the product benchmark. This closes that particular lower-bound route, not the physical model: the auxiliary trial omits a positive physical spring cost and is not a full-model counterexample.

## 3. Retain a graph-dependent scalar lower bound

**DERIVED — Clipping comparison.** For a classical external-edge configuration G, let k_i be its external site degrees and m its external edge count. Repeatedly delete an external edge incident to a vertex with current external degree above six. Call the retained graph H. Each deletion reduces the total external excess by at least one, so the number deleted is at most sum_i(k_i-6)_+. Thus

$$m_H\geq m-\sum_i(k_i-6)_+.$$

This is a proof comparison, not a constraint or interaction added to the physical model. The internal K_(6,6) edges are never deleted.

**DERIVED — Spectral estimate.** H has external maximum degree six. Its base stiffness is S_0=I+L_internal, with S_0<=13I, and its retained external Laplacian satisfies L_ext,H<=12I. Along S_u=S_0+u L_ext,H for 0<=u<=1, one has S_u<=25I and

$$\frac{d}{du}\frac12\operatorname{Tr}\sqrt{S_u}
=\frac14\operatorname{Tr}(S_u^{-1/2}L_{\rm ext,H})
\geq \frac1{20}\operatorname{Tr}L_{\rm ext,H}
=\frac{m_H}{10}.$$

Trace differentiation does not require S_0 and L_ext to commute. Monotonicity of the Laplacian eigenvalues under deletion and integration imply

$$e_\phi(G)\geq Ne_f+\frac{m_H}{10}
\geq Ne_f+\frac1{20}\sum_i k_i-\frac1{10}\sum_i(k_i-6)_+.$$

Even when the last expression is weak or negative relative to N e_f, it remains a valid lower bound.

**DERIVED — Arbitrary scalar states.** The graph-diagonal scalar operator obeys H_phi(G)>=e_phi(G)I in each graph block. Hence the preceding inequality is an operator lower bound on the complete graph–scalar Hilbert space with interiors fixed. Adding the unchanged graph flip operator preserves it. Taking the reduced external graph state does not assume a Born–Oppenheimer approximation, a Gaussian state, or factorization between graph and scalar variables.

## 4. New incident-edge operator

**DERIVED — Effective lower functional.** After including the original degree cost and discarding only the nonnegative triangle term,

$$H\geq Ne_f+\sum_i g(k_i)-t_N\sum_{e\ {\rm external}}X_e,$$
$$g(n)=n^2+\frac n{20}-\frac{(n-6)_+}{10}.$$

For each fragment define h_a=sum_(i in a)g(k_i)-(t_N/2)sum_(e incident to a)X_e. Summing these overlapping operators counts each external flip exactly once.

**DERIVED — Occupation comparison.** The same absolute-amplitude/Perron argument as in the preceding certificate gives a lower comparison of the nonisolated h_a by twelve auxiliary occupation modes with diagonal g(n), off-diagonal -(a+a^dagger)/2, and joint vacuum removed. The physical edge-raising coefficients have magnitude sqrt((n+1)(D-n))/(2sqrt(N-1))<=sqrt(n+1)/2, D=N-12. No symmetry assumption is made on the physical state.

## 5. Infinite-tail control and new exact matrix

**DERIVED — Tail estimate.** Cut at n_i<=3. Completion of a square gives -(a+a^dagger)/2>=-n-1/4. The integer function g(n)-n is nonnegative for all n>=0, and for n>=4 its minimum is 61/5, attained at n=4. Thus the twelve-mode outside block is bounded below by

$$\ell=61/5-3=46/5.$$

The tail remains controlled despite the negative excess-degree correction in g(n).

**DERIVED — Schur target.** Choose L=-237/100. The boundary coupling squared is still sum_i 1_(n_i=3), and

$$1/(\ell-L)=100/1157.$$

It suffices to prove the corrected finite matrix C is positive semidefinite. Its symmetric occupation-histogram basis has 454 states m=(m_0,m_1,m_2,m_3), sum m=12, excluding (12,0,0,0). Entries are

$$C_{mm}=\sum_{n=0}^{3}m_n(n^2+n/20)-\frac{100}{1157}m_3+\frac{237}{100},$$
$$C_{m,m-e_n+e_{n+1}}=-\frac12\sqrt{(n+1)m_n(m_{n+1}+1)}.$$

There are 1091 undirected off-diagonal edges. Connectivity and nonpositive off-diagonal entries place the lowest eigenvector in the permutation-symmetric sector, so this matrix controls the full finite occupation operator, not merely its symmetric trial states.

**DERIVED — Rational certificate.** The supplied positive integer witness v verifies Cv>0 by replacing each square root with an upper bound [isqrt(k*10^24)+1]/10^12. The same weighted square identity from the original proof then gives C>0. Entrywise root bounds are used only to bound Cv; no entrywise-to-Loewner inference is made. The Schur argument supplies the infinite-dimensional tail, so the resulting hard-star lower bound is Q_a h_a Q_a>=L Q_a.

**DERIVED — Exact outcome.** All 454 rows passed both denominator-cleared BigInt integer checks and a separate reduced-rational-pair row assembly. The exact minimum transformed row margin was

$$3999999998514810764853/344011282004000000000000>0.$$

A floating-point conjugate-gradient solve proposed v; none of its spectral or positivity conclusions were trusted. Only exact integer tests accepted the witness. This is one runtime using two arithmetic paths, not an independently implemented second CAS.

## 6. Restore small isolation and compare with the benchmark

**DERIVED — Vacuum coupling.** The norm linking a star's joint vacuum to its complement is at most sqrt(3), unchanged by g(n). For p_a equal to that fragment's isolation probability,

$$\langle h_a\rangle\geq L(1-p_a)-2\sqrt3\sqrt{p_a(1-p_a)}.$$

Averaging and using concavity gives

$$E_F/N\geq e_f-\frac{79}{400}(1-p_F)
-\sqrt{p_F(1-p_F)}/\sqrt{12}.$$

**DERIVED — Product upper bound.** The original fixed-scalar product state is still admissible in the larger scalar Hilbert space and retains the same benchmark. From eta<37/336 and the test sqrt(alpha)=1/3,

$$e_{\rm product}-e_f\leq-1793/9072.$$

Since 1793/9072-79/400=2/14175, the theorem follows. The small positive constant is conservative and does not assert optimality.

## 7. Reproduction, sources and next dependency

**DERIVED — Files.** The adjacent files physics/verify_scalar_relaxed.mjs and physics/scalar-relaxed-isolation-witness.json contain the matrix generator, fixed integer witness and exact verifier. Run with a JavaScript runtime supporting BigInt, for example:

~~~bash
node docs/chatgpt/physics/verify_scalar_relaxed.mjs
~~~

No numerical package is needed for verification. The exact core was executed in the available JavaScript tool runtime. A shell/Node invocation was not run because the selected execution environment was unavailable; this limitation does not affect the executed BigInt row checks.

**DERIVED — Source scope.** Reopened Konopka, Markopoulou and Severini, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861, before this continuation. Its full model differs. The extension here is derived from explicit positive-spring comparisons, trace differentiation, the existing star comparison and the new exact finite certificate. No paid compute, GPU service or subagents were used.

**DERIVED — Next dependency.** The fixed-scalar loophole is closed at the stated parameters. The remaining graph-sector loophole is interior relaxation. A useful next step is to quantify how allowing a nonzero density of internal edge defects changes the scalar baseline and incident-edge degree costs. It is not justified to reuse the present fixed-interior decomposition unchanged.

**UNVERIFIED — Broader physics.** No conclusion about unrestricted graph connectivity, emergent dimension, spin two, gravitational constraints or an Einstein limit follows.
