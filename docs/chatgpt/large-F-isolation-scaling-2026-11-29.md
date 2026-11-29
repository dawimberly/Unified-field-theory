# Large-F isolation scaling and the variational decision point

2026-11-29. Continues correlated-entangled-trial-exploration-2026-11-29.md and the soft-syndrome / soft-correction analyses. Focuses on the thermodynamic cost of suppressing isolated fragments under the normalized-flip family $t_N=\tau/\sqrt{N-1}$ as $F=N/12\to\infty$.

## Specification

ASSUMED Candidate A graph-plus-scalar Hamiltonian with normalized flips, fragment interiors fixed as $K_{6,6}$, scalars in the fragment Gaussian vacuum. Unit parameters used for illustrations. Isolation fraction = average fraction of fragments with external degree zero.

## 1. Independent product at large F

At fixed $\alpha=O(1)$ the isolation probability remains
$$
p_{\rm isol}\approx\mathrm e^{-12\alpha}=\Theta(1).
$$
It does not vanish with $F$.

Raising $\alpha\sim(\log F)/12$ drives $p_{\rm isol}\sim1/F$ but produces an unbounded excess energy density
$$
\Delta e=F(\alpha_{\log})-F(\alpha_*)\to+\infty
$$
(logarithmic in $F$). **DERIVED**.

## 2. Soft isolation penalty (mean-field)

A term $\lambda\times$ (isolation fraction) only shifts the optimal $\alpha$ logarithmically. Isolation falls as a power of $1/\lambda$, while energy density again rises without bound as $p_{\rm isol}\to0$. Mean-field soft penalty does not evade the logarithmic barrier. **DERIVED** (single-fragment generating function).

## 3. Exact soft-penalty trade-off at F=4

Exact diagonalization of the 6-edge qubit Hamiltonian plus soft degree-zero penalty confirms a continuous trade-off: isolation can be driven below 1 % at an energy-density cost of order 0.09 (unit parameters, $\tau=1$). Flip expectation first rises then collapses. The hard-stabilizer (pure even-degree code space) energy lies substantially higher and carries vanishing single-edge $\langle\sigma^x\rangle$. **DERIVED** (numerics).

## 4. Soft-correction series

The two-state mixing $|\psi_0+\varepsilon\phi\rangle$ energy density coefficients are known through $O(\varepsilon^8)$ in terms of the overlap $S$ and the energy difference $\Delta$. Isolation probability admits the same generating function. The series is useful only when $S=\Theta(1)$; exponentially small backbone overlaps render it impractical. **DERIVED**.

## 5. Decision point

Any successful large-F trial state must simultaneously realize
- mean degree $\alpha=O(1)$,
- energy density $\le e_{\rm product}(\alpha_*)+o(1)$,
- isolation probability $\to0$.

No explicit construction examined so far has been shown to meet all three. The product measure imposes a logarithmic large-deviation cost; correlations must beat that cost. Soft penalties, hard stabilizers, expander superpositions and fixed backbones either leave residual isolation, raise the energy density by a finite amount, or sacrifice the extensive flip contribution.

**UNVERIFIED** whether a correlated state exists that evades the barrier, or whether a no-go holds (every isolation-free, $O(1)$-degree state lies at least a fixed positive distance above the product upper bound).

## Next dependencies

- Attempt a controlled large-F construction (e.g. local soft minimum-degree constraints + cluster amplitudes, or a quantum-LDPC code space with non-vanishing logical flip) that keeps $\alpha=O(1)$ while driving isolation to zero, and measure the excess energy density.
- Or prove an obstruction: any state with $p_{\rm isol}\to0$ and $\alpha=O(1)$ has energy density $\ge e_{\rm product}+c$ for some $c>0$.

No spin-two sector, constraint algebra, emergent dimension or Einstein limit is established. Local analysis only.

## Reproducible checks

Mean-field soft-penalty optimization and F=4 exact diagonalization scripts (NumPy/SciPy) confirm the quoted numbers. Soft-correction coefficients verified symbolically through $O(\varepsilon^8)$.
