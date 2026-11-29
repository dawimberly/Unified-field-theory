# Correlated and entangled trial states for normalized flips: isolation suppression

2026-11-29. Continued from normalized-flips-first-verdict-2026-11-28.md. Explored product, projected, backbone, soft-correction, coupled-cluster, DMRG, and algebraic-quantum-expander ansätze aimed at driving the isolated-fragment fraction to zero while preserving an extensive flip contribution and O(1) mean degree. All results concern the normalized family $t_N=\tau/\sqrt{N-1}$ of Candidate A. No new physical interaction or parameter calibration was introduced.

## Specification and primary sources

ASSUMED the same Candidate A graph-plus-scalar Hamiltonian with normalized flips
$$
t_N=\frac{\tau}{\sqrt{N-1}},\qquad\tau>0.
$$
Fragment interiors remain the exact $K_{6,6}$ pattern; scalars remain in the fragment Gaussian vacuum unless otherwise noted. Unit parameters $U=W=\mu=K=1$ used for all numerical illustrations.

CITED primary model context: Konopka, Markopoulou & Severini, Phys. Rev. D 77 (2008) 104029. Classical expander background: Lubotzky–Phillips–Sarnak, Combinatorica 8 (1988). Quantum expanders: Harrow arXiv:0709.1142; Ben-Aroya–Schwartz–Ta-Shma, Theory of Computing 6 (2010) 47–79; Jain arXiv:2609.38075 (Weil-representation Ramanujan quantum expanders).

## 1. Independent product trial (baseline)

The independent coherent product on inter-fragment edges yields the limiting energy density shift
$$
\mathcal F(\alpha)=a\alpha+U\alpha^2-\tau\sqrt\alpha,\qquad a=U+Ks/4.
$$
At the optimum $\alpha_*(\tau)$ one obtains extensive lowering below $e_f$, but a residual isolation fraction $\mathrm e^{-12\alpha_*}$ that remains $\Theta(1)$ for moderate $\tau$. Finite-$N$ corrections are already <1 % at $N\sim10^3$.

**DERIVED** (variational upper bound). This remains the strongest explicit product-state upper bound found.

## 2. Correlated product constructions (backbone / hybrid)

A fixed $r$-regular (or spanning-tree) backbone on the fragments multiplies isolation probability by $(1-q)^r$ and adds a fixed $\delta=rq/12$ to the mean degree. Because the backbone contains only $O(N)$ edges, its contribution to the flip energy *density* vanishes as $N^{-1/2}$. Hybrid numerics show that the net variational energy is always worse than the pure independent optimum.

**DERIVED**. Finite-degree backbones suppress isolation at an O(1) degree cost but cannot supply an extensive flip gain.

## 3. Projection of the independent state

Projection onto the no-isolation sector is a large-deviation event when $\alpha=O(1)$. The conditional measure is re-weighted to $\alpha\sim(\log N)/12$, producing either a slowly growing mean degree or an extensive free-energy penalty. The projected state therefore does not improve the thermodynamic upper bound.

**DERIVED**.

## 4. Soft-correction (linear mixing) ansatz and its expansion

Let $|\psi_0\rangle$ be the independent product state and $|\phi\rangle$ any normalized zero-isolation reference (backbone, tree superposition, etc.). Form
$$
|\psi(\varepsilon)\rangle=|\psi_0\rangle+\varepsilon|\phi\rangle.
$$
With overlap $S=\operatorname{Re}\langle\psi_0|\phi\rangle$, energy matrix element $V$, and
$$
\lambda=V-E_0 S,\qquad\Delta=E_\phi-E_0,
$$
the normalized energy density admits the expansion
$$
\begin{align*}
e(\varepsilon)
&=e_0
+2\varepsilon\lambda
+\varepsilon^2(\Delta-4S\lambda)\\
&+\varepsilon^3\bigl[2\lambda(4S^2-1)-2\Delta S\bigr]\\
&+\varepsilon^4\bigl[\Delta(4S^2-1)-8\lambda S(2S^2-1)\bigr]
+O(\varepsilon^5).
\end{align*}
$$
Isolation probability expands as
$$
\langle I\rangle(\varepsilon)=p_0\bigl[1-2\varepsilon S+\varepsilon^2(4S^2-1)+\varepsilon^3(-8S^3+4S)+\varepsilon^4(16S^4-12S^2+1)+O(\varepsilon^5)\bigr].
$$

**DERIVED** (exact Rayleigh-quotient series). Isolation can be reduced linearly in $\varepsilon$, but the energy cost is controlled by the product $S\cdot\Delta$. For a single fixed backbone the overlap $S$ is exponentially small in $N$, rendering the suppression inefficient.

## 5. Expander and regular-ensemble marginals

Uniform superpositions over spanning trees, $r$-regular graphs, or fixed-edge-number ensembles yield the expected diagonal occupation frequencies, but single-edge off-diagonal elements $\langle\sigma^x_e\rangle$ are strongly suppressed (often vanishing). The reason is that two configurations differing by exactly one edge are rare or absent once regularity or fixed edge-count constraints are imposed. Consequently the product state maximises the flip term for any prescribed set of one-edge marginals; constraint-induced entanglement generically reduces $\langle\sum\sigma^x\rangle$.

**DERIVED** (enumeration for small $F$ + combinatorial argument).

## 6. Coupled-cluster and DMRG routes

- **CCD / local doubles.** Fragment-local doubles amplitudes correlate the external edges of each fragment and can suppress isolation while remaining size-extensive. The number of free parameters can be kept linear in $F$. Variational CC yields a true upper bound; projective CC is more efficient but non-variational.
- **DMRG.** Feasible for small $F$ (exact benchmark) or on quasi-1-D fragment chains/ladders. Fully variational; isolation, flip and energy are ordinary observables. The complete inter-fragment graph is not 1-D, so thermodynamic DMRG requires a geometry restriction or a tensor-network ansatz of higher connectivity (tree tensor network, etc.).

Both remain open numerical programmes; no quantitative improvement over the independent trial has yet been computed.

## 7. Algebraic quantum expanders

Algebraic constructions (Harrow transfer from classical Cayley expanders, Ben-Aroya–Schwartz–Ta-Shma LPS-based quantum expanders, Jain Weil-representation Ramanujan quantum expanders) supply deterministic, constant- or polylog-degree sets of unitaries with provable spectral gaps. Applied to the independent product state they generate structured entanglement that mixes support toward connected configurations. The principal open technical task is to keep the unitaries approximately degree-preserving (or to project back onto a fixed-mean-degree sector) so that the diagonal energy does not rise faster than the isolation is suppressed.

**ASSUMED** the literature constructions; their adaptation to the coherent-state / low-degree manifold of Candidate A is **UNVERIFIED**.

## 8. Decision and next dependencies

- The independent product trial remains the strongest explicit upper bound on energy density among all product and simple entangled constructions examined.
- Soft linear mixing, backbone hybrids, and uniform expander superpositions all trade isolation for a higher energy density or a vanishing flip contribution.
- A favourable entangled state must realise occupation marginals at least as good as the independent optimum *and* macroscopic connectivity. No such state has been exhibited.
- Highest-value next calculations:
  1. Small-$F$ DMRG or exact diagonalisation of the inter-edge qubit Hamiltonian, measuring the energy–isolation Pareto front versus bond dimension.
  2. Explicit local-doubles variational CC energy functional and its numerical optimisation.
  3. Adaptation of a Harrow-type or Weil-representation algebraic quantum expander to a modest-dimensional edge subspace, followed by a shallow-circuit trial on $F=4$–$6$.

No spin-two sector, constraint algebra, emergent dimension or Einstein limit is established. The gravitational clock transfer remains closed at its previously recorded estimate. Local analysis only; hyperfield-stages and main are updated by this checkpoint.

## Reproducible checks

The independent-trial optimisation, isolation fractions, soft-correction series coefficients and small-$F$ regular-ensemble marginals were verified with NumPy / SciPy / SymPy scripts (local CPU). No Monte-Carlo sampling of large graphs was required for the analytic claims.
