# Graph-flip perturbation: geometry selection remains unsuccessful

Resumes gravitational-transfer-verdict-2026-11-28.md, libfile_540dd11bd36c8191ba7c747502d7244a, read in full. The direct oscillator/gravity transfer remains closed; its exact area-dressed spectral-tail criterion and missing nonperturbative estimate are unchanged. No repeated oscillator calculations.

## Candidate resolved

Read microscopic-candidates-first-screen-2026-11-27.md, relational-clock-candidate-2026-11-27.md and candidate0-phase-radiation-checkpoint-2026-11-27.md. Candidate A supplies an existing explicit Hamiltonian with a genuinely open quantum geometry-selection question:

H0=U sum_i(d_i-6)^2+W N_triangles; V=-t sum_edges sigma_x, U,W>0.

This batch treats its graph-only sector; the optional scalar matter Hamiltonian is not included. No new interaction or fitted parameter is introduced. The retired tensor constraint candidate is not reopened.

Primary source read before this new check: Konopka, Markopoulou, Severini, Quantum Graphity, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861 (v2). Read introductory scope, edge state definition and graph-path definitions. Their full Hamiltonian differs from this archived simplified candidate; no result here is attributed to their full theory. HTML access failed, PDF succeeded.

## Exact second-order effective diagonal

Let P project onto all triangle-free six-regular labeled graphs at fixed N. They have H0=0. One edge flip changes two degrees, so PVP=0. Removing an occupied edge costs 2U. Adding a missing edge ij costs 2U+W c_ij, where c_ij=(A²)_ij is the number of common neighbors. There are 3N occupied edges.

At fixed finite N, degenerate perturbation theory gives

(H_eff^(2))_GG=-t²[3N/(2U)+sum_missing_edges 1/(2U+W c_ij)].

There are no off-diagonal second-order elements between distinct P graphs: two different edge flips cannot restore every vertex degree; a nontrivial difference between regular simple graphs needs at least an alternating four-edge cycle. Thus this is the full order-two effective operator in the graph basis, not an unjustified nondegenerate calculation. Higher-order mixing is unresolved. The global small-t regime is not shown uniform in N.

## Reproducible finite comparison

Built the same N=216 graphs as the previous checkpoint: cubic periodic lattice with side L=6, and ring with offsets +/-1,+/-3,+/-5. Both are bipartite, six-regular and triangle-free. Counted common neighbors exactly by integer matrix multiplication, then summed the analytic denominators. At U=W=1 (an illustrative ratio, not a fit):

| Graph | Number of missing edges by common-neighbor count | coefficient -E2/t² |
|---|---|---:|
| Cube | c=0:20628; c=1:648; c=2:1296 | 11178 |
| Ring | c=0:21492; c=1,2,3,4,5:216 each | 11306.057142857142 |

Hence ring minus cube at order t² is -128.057142857142 t². The ring receives the more negative correction. This is a comparison of two diagonal entries, not a minimization over all six-regular triangle-free graphs and not a ground-state dimension measurement.

The counts obey the independent invariant sum_missing c_ij=N*choose(6,2)=3240, since every two-step path between distinct neighbors has nonadjacent endpoints in a triangle-free graph. The number of missing edges is N(N-1)/2-3N=22572 for both. These controls explain why equal mean common-neighbor count does not force equal reciprocal-denominator sums.

## Verdict and next dependency

Quantum flipping does lift the exhibited classical degeneracy already at second order, but in this comparison favors the one-dimensional competitor, not the cubic graph. Close the claim that these two graphs remain perturbatively degenerate. Also reject the inference that adding the existing flip term automatically selects three dimensions. Do not close all graph emergence or assert the ring is the global ground state.

Next exact calculation: classify or bound minimizers of this reciprocal common-neighbor functional over triangle-free six-regular graphs, then derive fourth-order alternating-cycle mixing if a surviving three-dimensional low-energy sector exists. First establish whether that sector is even energetically competitive; a full graviton or relational-clock calculation is premature. At finite t higher-order mixing could change the result; no finite-t phase or gravitational constraints are derived here. Existing GR remains a consistency target.

## Reproduction

Python/NumPy, local CPU. No eigenspectrum truncation or Monte Carlo is used. Recreate adjacency matrices for the specified cube and ring; calculate C=A@A with integer arrays; for each i<j with A[i,j]=0 histogram C[i,j]. Evaluate 3*N/(2*U)+sum(hist[c]/(2*U+W*c)). This completely specifies the performed finite check. No repository files were changed, preserving hyperfield-stages and main. No paid compute or subagents.
