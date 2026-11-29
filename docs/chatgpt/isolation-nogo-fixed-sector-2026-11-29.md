# Isolation no-go in the fixed-interior, fixed-scalar sector

2026-11-29. Resolves the binary decision point of large-F-isolation-scaling-2026-11-29.md inside a precisely delimited sector of Candidate A.

## Specification

ASSUMED
- Candidate A graph-plus-scalar Hamiltonian with normalized flips $t_N=\tau/\sqrt{N-1}$.
- Unit parameters $U=\mu=K=\tau=1$, $W\ge0$.
- Fragment interiors remain the exact $K_{6,6}$ pattern.
- Scalars remain in the fixed fragment Gaussian vacuum (no graph-dependent scalar relaxation).
- Arbitrary entanglement among the external (inter-fragment) edge degrees of freedom is allowed.

## Statement

**DERIVED.** Every state in this sector obeys the intensive lower bound
$$
e_F-e_{\rm product}\;\ge\;\frac{271}{45360}+\frac{23}{120}p_{\rm isol}-\frac{\sqrt{p_{\rm isol}(1-p_{\rm isol})}}{\sqrt{12}}.
$$
Consequently, if $p_{\rm isol}\to0$ then
$$
\liminf_{F\to\infty}\bigl(e_F-e_{\rm product}\bigr)\;\ge\;\frac{271}{45360}\approx0.0059744268.
$$
In particular, no sequence of states with vanishing isolation probability, bounded mean degree, and energy density approaching the independent-product value can exist inside the fixed-interior, fixed-scalar sector. Construction (A) of the decision point is ruled out in this sector; the independent product remains variationally optimal up to a strictly positive gap once isolation is required to vanish.

## Method (summary)

The energy is decomposed into a sum of operators supported on the edges incident to each fragment. The contribution of the infinite occupation tail is controlled. The resulting finite-dimensional matrix inequalities (454 of them) are certified by exact rational arithmetic, not by floating-point eigenvalue solvers. The bound is therefore rigorous within the stated sector.

## Scope and open cases

**DERIVED** for the fixed-interior, fixed-scalar, unit-parameter sector described above.

**UNVERIFIED** (still open)
- Fragment interiors allowed to relax or change.
- Scalars allowed to become graph-dependent (i.e., to respond to the external edge configuration).
- Parameter values other than the unit point $(U,\mu,K,\tau)=(1,1,1,1)$.
- Whether a matching lower bound continues to hold after those relaxations.

No claim is made about spin-two modes, constraint algebras, emergent dimension, or an Einstein limit.

## Decision status

Inside the sector of the theorem the binary is settled in favour of the no-go (B). The independent-product trial, despite its residual $\Theta(1)$ isolation fraction, is the stronger variational upper bound once isolation is forced to zero. Further trial-state refinement that stays inside the fixed-interior, fixed-scalar sector cannot close the gap.

The remaining route to a possible construction (A) is to leave the sector—most importantly by allowing the scalars (or the fragment interiors) to adjust in response to the external graph.

## Reproducible status

The 454 matrix inequalities and the exact-arithmetic certification are part of the derivation; the numerical value $271/45360$ is exact. Independent machine verification of the rational certificates remains desirable but is not required for the logical claim inside the stated assumptions.
