# Exact second-order fragmentation bound for Candidate A

2026-11-28. Resumed graph-flip-selection-2026-11-28.md (libfile_8bd4f01ade288191b3ccc8df53c47941), read in full. This follows its explicitly open minimization problem. The gravitational transfer verdict remains unchanged: no justified oscillator comparison for the actual constrained area-dressed clock, and no nonperturbative quantum spectral-tail estimate. That closed transfer route is not reopened.

## Scope and sources

Existing graph-only candidate: H0=U sum_i(d_i-6)^2+W N_triangles, V=-t sum_edges sigma_x, U,W>0. No matter sector, connectedness constraint, new term or fitted parameter is added. Its Hilbert space includes disconnected graphs. The preceding batch read the peer-reviewed primary source Konopka, Markopoulou, Severini, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861. This batch is a direct analytic completion of the already derived effective functional, not a new model or literature-based conjecture. Their full Quantum Graphity Hamiltonian is different and is not excluded here.

At fixed finite N let P contain all triangle-free six-regular graphs. The preceding derivation gives a diagonal second-order operator with

E2(G)=-t² F(G),
F(G)=3N/(2U)+sum_{i<j, Aij=0} 1/(2U+W cij), cij=(A²)ij.

No distinct P graphs mix at this order. One flip leaves P; two distinct flips cannot restore all degrees. Fourth and higher orders remain uncomputed.

## Exact global bound

Write a=2U and M=N(N-1)/2-3N. For every missing edge, 0<=cij<=6. Triangle freedom ensures that every unordered pair of neighbors of each vertex is a missing edge, so

sum_missing cij=15N.

The function f(c)=1/(a+Wc) is strictly convex for W>0. Its secant bound on [0,6] is

f(c)<= (1-c/6)/a+(c/6)/(a+6W),

with equality only at c=0 or c=6. Summing yields

F(G)<=3N/a+(M-5N/2)/a+(5N/2)/(a+6W)=Fmax.

This is an exact all-graph bound within P, for every positive U,W. Maximizing F minimizes E2 because of the negative sign.

## Saturation and classification

If N is divisible by 12, the disjoint union of N/12 copies of K_(6,6) saturates this bound. Within each part there are 2*choose(6,2)=30 missing pairs of common-neighbor count six. All pairs between components have count zero. There are 5N/2 count-six pairs, as required.

Conversely any saturating graph has only common-neighbor counts zero or six on missing pairs. Choose vertex v and its six neighbors S. Triangle freedom makes S independent. Every pair of vertices in S shares v, hence must have exactly six common neighbors and identical six-element neighborhoods T. The sets S and T are disjoint; every vertex in S is adjacent to every vertex in T. Degree six leaves neither set any external edges. This component is K_(6,6). Repeating proves that every saturating graph is a disjoint union of K_(6,6), up to labels.

Thus for N divisible by 12 these are precisely the minimizers of the second-order effective operator. For other N the bound still holds but saturation is impossible; minimizers are not classified here. No finite-t ground-state theorem or uniform thermodynamic perturbation radius is claimed.

## Exact arithmetic check at the previously used N=216

At U=W=1, Fmax=22815/2=11407.5. Previous cube F=11178 and ring F=11306.057142857142. Therefore relative to the fragment configuration:

E2(cube)-E2(fragment)=(459/2)t²,
E2(ring)-E2(fragment)=(7101/70)t².

Both are positive. The rational differences were computed locally with Python fractions. This is an implementation control of the bound, not evidence for the theorem independent of its proof. No graph sampling, oscillator scan or paid compute was used.

Reproduce with:

```python
from fractions import Fraction as F
N=216
M=N*(N-1)//2-3*N
bound=F(3*N,2)+F(M-F(5*N,2),2)+F(F(5*N,2),8)
ring=F(3*N,2)+F(21492,2)+sum(F(216,2+c) for c in range(1,6))
assert bound==F(22815,2)
assert bound-F(11178)==F(459,2)
assert bound-ring==F(7101,70)
for c in range(7):
    assert F(1,2+c)<=F(6-c,12)+F(c,48)
```

## Branch decision and limitations

Close Candidate A's graph-only weak-flip route to connected three-dimensional spatial selection: the complete second-order minimizer classification instead selects fragmented twelve-vertex components for this sequence of N. Computing fourth-order mixing to claim emergent three-dimensional space is not justified by this result. Higher-order terms at finite t could produce a different phase; this has not been tested or excluded. Optional matter may change geometry selection and would require treating its specified Hamiltonian, not silently importing a connectedness penalty. Labels and permutation superpositions do not turn each basis component into a spatially connected graph.

No massless spin-two sector, gravitational constraint algebra or Einstein limit is derived. Established GR is retained as a required consistency target. The full emergence program is not closed by failure of this simplified candidate.

## Precise next calculation

For continuation, do not repeat the cube/ring comparison or the now solved graph-only second-order minimization. Resolve the prior interacting-clock-and-local-mediator checkpoint to determine whether a fully specified remaining relational candidate is open or already obstructed. Alternatively, if advancing Candidate A with its already specified optional scalar matter sector, first calculate its graph-dependent zero-point energy and compare connected candidates against K_(6,6) fragments at fixed positive mu,K. This is a different specified sector, not a repair term; generic edge-flip energy denominators then involve matter excitations and the graph-only perturbation formula cannot simply be reused. No choice between new theories or tuned parameters was made here. No repository changes; hyperfield-stages and main remain untouched.
