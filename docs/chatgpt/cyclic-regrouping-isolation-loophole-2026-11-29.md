# Cyclic regrouping: literal isolation success without connected space

**DERIVED — Continuation.** Read INDEX.md and interior-defect-density-bound-2026-11-29.md before testing finite-density rearrangement. This produces an explicit construction meeting the literal reference-block version of alternative (A), and proves that it does not remove physical fragmentation.

## 1. Specification and result

**ASSUMED — Model.** Candidate A with all-edge flips t_N=tau/sqrt(N-1), fixed positive U,mu,K,tau and fixed W>=0. N=12F, F>=2. For numerical values use U=W=mu=K=tau=1. There are no new interactions or degree constraints. Reference blocks are V_a=L_a union R_a, with six left and six right sites each and cyclic a modulo F.

**DERIVED — Explicit scaling.** For fixed alpha and all F with N-12>alpha (including every F>=2 in the unit example), the construction below has

- reference-block isolation probability exactly zero;
- expected mean total degree 6+alpha and mean reference-external degree tending to 6+alpha, both O(1);
- energy density e_F=e_product+O(1/F) when alpha is the product optimizer;
- expected missing reference-bond density 3(1-p) tending to 3;
- a partition-independent fraction C_12 of vertices in components of size at most twelve tending to exp(-12alpha)>0, both in expectation and in probability.

These are statements about the specified trial-state family, not the exact ground state.

**DERIVED — Decision-point implication.** If the current alternative (A) tests only vanishing isolation of the ORIGINAL reference blocks, this family satisfies it. Consequently a universal alternative (B) quantified over all states with that reference-block isolation property is false once arbitrary interior rearrangement is permitted. The previous fixed-interior no-go and small-removal-density bounds are not contradicted: this state has an extensive density of missing reference bonds.

**DERIVED — Physical limitation.** The family is an exact relabeling of the old independent-product trial, with exactly the same distribution of physical component sizes. It does NOT establish a connected thermodynamic phase or any advance toward a gravitational limit. The useful result is a counterexample to the adequacy of the reference-block isolation diagnostic after interior relaxation.

## 2. Cyclic half-block rearrangement

**DERIVED — New base graph.** Replace the original occupied K_(6,6) edge sets L_a cross R_a by

$$L_a\ \mathrm{cross}\ R_{a+1},\qquad a=0,\ldots,F-1.$$

Equivalently, leave every L_a label fixed and cyclically permute the right halves R_a to R_(a+1). The new connected components are

$$W_a=L_a\cup R_{a+1},$$

each a complete bipartite K_(6,6). All sites still have degree six, but none of the 36F original reference bonds is present in this undressed base graph.

**DERIVED — Reference isolation is zero.** Each old block V_a has 36 occupied edges from L_a to R_(a+1), and 36 more from R_a to L_(a-1), for 72 occupied boundary edges. Thus every V_a has external links even though the actual graph consists of F disconnected W_a components.

**DERIVED — Diagnostic failure.** Contracting each old V_a to a single vertex can create a connected quotient, although V_a itself contains halves of different connected components. Such contraction is not a valid connectivity test when the interiors of the contracted sets are allowed to become disconnected.

## 3. Dress the new components without altering the Hamiltonian

**DERIVED — Full trial state.** Put every new base edge exactly on and every other edge internal to a W_a exactly off. On each possible edge joining two different W_a use sqrt(1-p)|0>+sqrt(p)|1>, independently, with

$$D=N-12,\qquad p=\alpha/D.$$

Use the tensor product of exact scalar Gaussian vacua on the W_a components, permuting the scalar coordinates along with the graph labels. This is an admissible state of the same original full Hilbert space. It is not a new physical term, an adiabatic approximation, or a fitted Hamiltonian.

**DERIVED — Exact symmetry comparison.** The Hamiltonian terms sum uniformly over all vertices, triangles and possible edges. Simultaneous permutation of graph labels and scalar coordinates therefore leaves it invariant. The new state is the corresponding permutation of the old independent-product state. Their energies are exactly equal at each finite N, not merely close asymptotically. Every partition-independent graph observable has exactly the same distribution in the two states.

**DERIVED — Degree and interior defects.** Each site has mean total degree 6+Dp=6+alpha. Relative to the ORIGINAL V_a blocks, six old reference neighbors are optional inter-W_a edges and have occupation probability p. Hence

$$\alpha_{\rm ref}(N)=6+(N-18)p\longrightarrow6+\alpha.$$

The old reference bonds are absent independently with probability 1-p, so

$$\rho_-=\langle M_-\rangle/N=3(1-p)\to3,\qquad
q_F=1-p^{36}\to1.$$

The required alpha=O(1) condition is met whether it means bounded total degree or bounded external degree relative to the original blocks. The trial's added degree alpha relative to the NEW component partition differs from its old-reference external degree alpha_ref; they must not be conflated.

## 4. Exact energy and O(1/F) excess

**DERIVED — Definitions.** Set

$$e_f=[\mu+10\sqrt{\mu^2+6K}+\sqrt{\mu^2+12K}]/24,$$
$$s=[\mu^{-1}+10(\mu^2+6K)^{-1/2}+(\mu^2+12K)^{-1/2}]/12,\qquad\eta=Ks/4.$$

The expected triangle count per original vertex is

$$\langle T\rangle/N=3Dp^2+D(N-24)p^3/6.$$

There are two triangle types: an occupied base edge and a vertex outside its W_a, or three vertices from three different W_a components. The degree cost, fixed Gaussian spring expectation and all single-edge coherences are included in

$$e_N=e_f+U[\alpha(1-p)+\alpha^2]+\eta\alpha
+W[3Dp^2+D(N-24)p^3/6]
-\tau\sqrt{D/(N-1)}\sqrt{\alpha(1-p)}.$$

**DERIVED — Limit and exact correction.** Define

$$\mathcal F(\alpha)=(U+\eta)\alpha+U\alpha^2-\tau\sqrt\alpha.$$

For fixed alpha and N>12+alpha,

$$e_N-[e_f+\mathcal F(\alpha)]
=\frac{(3W-U)\alpha^2}{N-12}
+\frac{W(N-24)\alpha^3}{6(N-12)^2}
+\tau\sqrt\alpha\left[1-\sqrt{1-\frac{11+\alpha}{N-1}}\right].$$

Every term is O(1/N). The last bound follows directly from 1-sqrt(1-x)=x/[1+sqrt(1-x)]<=x for 0<=x<=1. Let alpha=alpha_* be the unique product minimizer; y=sqrt(alpha_*) solves 4Uy^3+2(U+eta)y-tau=0. Then e_N=e_product+O(1/F), as required by the literal energy criterion. No floating-point optimizer is needed to establish this scaling.

**DERIVED — Illustrative unit values.** alpha_*=0.13295348850313682 approximately and e_product=1.0943037809411442 approximately. Direct formula evaluations give e_N-e_product approximately 0.10566085 at F=2, 0.01780556 at F=10, 0.001726854 at F=100 and 0.00001721254 at F=10000. These are trial energies from analytic formulas, not simulations or ground-state estimates.

## 5. Actual component-size diagnostic

**DERIVED — Partition-independent observable.** For a measured graph G define

$$C_{12}(G)=\frac1N\sum_{v=1}^N\mathbf1\{|\mathrm{component}_G(v)|\leq12\}.$$

Each W_a is a fixed connected twelve-site subgraph. Any additional external edge merges at least two W_a into a component of size at least twenty-four. Thus C_12 is exactly the fraction of W_a components with NO inter-W_a edge, independent of how the original reference labels were chosen.

**DERIVED — Residual fragmentation.** There are 12D possible edges leaving a W_a, so

$$\mathbb E C_{12}=z_N=(1-p)^{12D}\longrightarrow e^{-12\alpha}>0.$$

At the unit optimum the limiting value is approximately 0.20281889073190743, despite the old-reference isolation probability being exactly zero.

**DERIVED — Concentration and lack of connectivity.** If I_a is the isolation indicator of W_a, then for distinct a,b,

$$\mathbb E[I_aI_b]=(1-p)^{24D-144}=z_N^2(1-p)^{-144}.$$

Consequently

$$\operatorname{Var}(C_{12})
=\frac{z_N(1-z_N)}F+\frac{F-1}{F}z_N^2[(1-p)^{-144}-1]
=O(1/F).$$

Thus C_12 tends in probability to its positive limit. Moreover graph connectivity implies C_12=0 for F>=2. Chebyshev gives Pr(G connected)<=Var(C_12)/z_N^2=O(1/F), which tends to zero. No random-graph theorem is imported for this calculation; it follows from the explicit independent-edge occupation probabilities.

## 6. Checks, source scope and next target

**DERIVED — Exact finite checks.** For F=2,3,4,5, the check script constructs the old and shifted edge sets and verifies their exact permutation relation, degree six, zero common reference bonds, 72 boundary edges per old block and exactly F connected components of size twelve. An independent rational calculation of triangle expectations and old-reference mean external degree at F=3 agrees with the formulas above. Large-F scaling is established analytically, not by these finite checks.

**DERIVED — Reproduction.** Run `python -S docs/chatgpt/physics/check_partition_shift.py`; only the Python standard library is used. The script evaluates finite-N energy formulas without generating large graphs or paid compute.

**DERIVED — Source context.** Reopened Konopka, Markopoulou and Severini, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861, graph-state and permutation-invariant Hamiltonian discussion, before this new construction. Their full model differs. The explicit cyclic construction and diagnostic counterexample are derived here for Candidate A.

**DERIVED — Closed inference.** Reference-block isolation alone cannot serve as a faithful connected-space criterion after internal restructuring is allowed. It is possible to satisfy the literal (A) while preserving the old fragmented component-size distribution. This does not invalidate the earlier sector-restricted no-go theorems.

**UNVERIFIED — Meaningful revised target.** A construction that actually suppresses bounded connected components remains open. A partition-independent necessary test is E C_M tending to zero for each fixed M; a stronger target is Pr(G connected) tending to one, together with bounded degree and competitive energy. These conditions are different: absence of bounded components alone does not imply full connectivity. No assertion here selects a dimension or derives gravity.
