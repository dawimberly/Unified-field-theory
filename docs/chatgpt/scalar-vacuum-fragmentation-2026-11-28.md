# Scalar vacuum does not rescue bipartite geometry selection

2026-11-28. Read and resumed graph-fragmentation-bound-2026-11-28.md (libfile_73f24d4b71ac81918dfb1c0ef319645c). Its graph-only second-order classification is retained without repetition. The gravitational clock transfer remains closed pending the exact area-dressed quantum spectral estimate identified in gravitational-transfer-verdict; no gravitational theorem is inferred from these graph tests.

## Existing sector and calculation

Use the already specified optional scalar Hamiltonian of Candidate A:

H_phi=1/2 sum_i(p_i²+mu² phi_i²)+K/2 sum_edges(phi_i-phi_j)², mu,K>0, hbar=1.

At t=0 and fixed graph G, diagonalizing the positive stiffness mu² I+K L_G gives the exact scalar ground energy

E_vac(G)=1/2 Tr sqrt(mu² I+K L_G).

This is an exact finite harmonic-network calculation, not a stochastic vacuum replacement. Quantum mechanics and its zero-point energy are inputs. No subtraction varying with graph is introduced. The matter Hamiltonian was specified in microscopic-candidates-first-screen-2026-11-27.md, read in the prior batch. Primary graph source already read before this dependency chain: Konopka, Markopoulou, Severini, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861. Their full model differs. The result below is derived directly by spectral calculus; no new external theorem or literature claim is used.

## Exact bound in the bipartite regular sector

Restrict explicitly to six-regular bipartite graphs, which contain the cube, ring and K_(6,6) fragments already compared. Set a=mu²+6K and r=K/a<1/6. With adjacency A, L=6I-A and

E_vac=(sqrt(a)/2) Tr sqrt(I-rA).

The binomial series converges in operator norm because r||A||<1. Write sqrt(1-x)=1-x/2-sum_{n>=2} b_n x^n, where every b_n>0. Bipartiteness makes all odd traces vanish. For eigenvalues lambda of A, |lambda|<=6 and Tr A²=6N. Therefore for m>=1,

Tr A^(2m)<=6^(2m-2) Tr A²=N*6^(2m-1).

K_(6,6) fragments attain every one of these upper bounds: each component has adjacency spectrum {6,-6,0 (ten times)}. Since all even series terms carry negative coefficients, maximizing these traces minimizes the vacuum energy. For N divisible by 12,

E_vac(G)>=N/24 [mu+10 sqrt(mu²+6K)+sqrt(mu²+12K)].

Equality requires saturation already at fourth moment, forcing every adjacency eigenvalue to have absolute value zero or six. A connected six-regular bipartite component has simple extremal eigenvalues +/-6; all other eigenvalues must vanish. Its adjacency rank is two, so its bipartite incidence block has rank one and, being connected and regular with binary entries, is the all-ones 6-by-6 block. Thus the equality graphs are precisely unions of K_(6,6).

This is an exact minimization within the stated bipartite regular sector, for all positive mu,K. It is not a minimization over nonbipartite triangle-free graphs or graphs of other degree. Odd closed walks prevent transferring the proof unchanged to nonbipartite graphs. Matter could also make non-six-regular graphs competitive when the full graph cost is included.

## Numerical control, no fitted parameters

At N=216 use L=6 cubic torus, ring offsets +/-1,+/-3,+/-5, and eighteen K_(6,6) components. Exact graph Laplacian spectra or their analytic Fourier formulas give:

| mu | K | fragments E_vac | ring E_vac | cube E_vac |
|---:|---:|---:|---:|---:|
|1|1|279.567579475|280.295616016|280.804155424|
|0.1|1|252.727614310|256.423862868|258.004654231|
|1|0.1|136.191153043|136.197495320|136.202508728|

These examples check the implementation of the analytic comparison. The proof, not parameter sampling, establishes its range.

```python
import numpy as np
L=6;N=L**3;k=2*np.pi*np.arange(L)/L
cube=np.array([6-2*(np.cos(x)+np.cos(y)+np.cos(z)) for x in k for y in k for z in k])
p=2*np.pi*np.arange(N)/N
ring=6-2*sum(np.cos(r*p) for r in [1,3,5])
frag=np.tile([0]+[6]*10+[12],N//12)
for mu,K in [(1.,1.),(.1,1.),(1.,.1)]:
    print(mu,K,{name:float(np.sqrt(mu*mu+K*l).sum()/2)
      for name,l in [('fragment',frag),('ring',ring),('cube',cube)]})
```

## Decision and limits

Close the proposed rescue in which the already specified free scalar vacuum selects the connected cubic geometry from the six-regular bipartite sector at zero flip strength: its exact vacuum preference instead selects fragments. This agrees in direction with the graph-only weak-flip result, but the two calculations cannot simply be added into a claimed effective Hamiltonian at nonzero t. Edge flips change the scalar oscillator eigenfunctions; transition amplitudes and excitation denominators must then include the full scalar sector.

No global finite-t phase, massless spin-two mode, gravitational constraints or Einstein limit is established. No paid compute, subagents or repository modifications. Preserve hyperfield-stages; main is untouched. Established GR remains a consistency target rather than a derived result.

## Next calculation

Do not repeat graph vacuum scans. Next resolve interacting-clocks-and-local-mediator-2026-11-27.md (known Library ID libfile_64d5f38fb1d08191af187a443ffd63e2) and scalar-obstruction-and-tensor-constraint-2026-11-27.md to determine which relational candidate, if any, remains open. If returning to graph-plus-matter finite-t dynamics, first derive the exact second-order expression as a sum over scalar excited states with graph-dependent Gaussian overlaps; the graph-only reciprocal denominator is invalid there. No new connectedness penalty, matter coupling or parameter tuning has been adopted.
