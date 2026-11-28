# Correct edge-flip resolvent with scalar matter

2026-11-28. Latest checkpoint read: scalar-vacuum-fragmentation-2026-11-28.md (libfile_381c35e425c08191926ecbe1a2a76278). Also read interacting-clocks-and-local-mediator-2026-11-27.md and scalar-obstruction-and-tensor-constraint-2026-11-27.md. Their scalar mediator is already closed as a full Einstein interaction; the relational time construction remains a benchmark, not microscopic gravitational constraints. Do not revive those closed claims. The gravitational clock operator transfer remains unresolved at its precise area-dressed spectral-tail bound and its direct oscillator route remains closed.

## Existing candidate, no added dynamics

Continue Candidate A with its already specified scalar sector. At t=0 the graph basis decomposes the Hamiltonian into blocks

H_G=D_G+H_phi(G), D_G=U sum(d_i-6)^2+W N_triangles,
H_phi(G)=1/2 p^T p+1/2 q^T K_G q,
K_G=mu² I+K L_G, Omega_G=sqrt(K_G), mu,K>0.

Its scalar ground energy is e_G=Tr Omega_G/2; full block bottom is E_G=D_G+e_G. Graph flipping is -t sigma_x tensored with the identity on the original site-coordinate scalar space. It is not the identity between graph-dependent oscillator occupation bases.

This batch completes the next resolvent calculation already requested by the previous checkpoint. No new microscopic test class or imported theorem is introduced. Relevant peer-reviewed sources already read in this chain are Konopka et al., Phys. Rev. D 77 (2008) 104029, and Smith–Ahmadi, Quantum 3 (2019) 160; their models are not being identified with this candidate. The following formulas follow directly from ordinary perturbation theory and finite Gaussian integrals. No claim of a new physical law.

## Exact second-order diagonal, conditional on isolation

Choose a t=0 low-energy eigenspace P and use reduced resolvents outside P. For an initial graph vacuum |G,0_G> at energy E_G, if all one-flip neighboring blocks H=G xor edge have strictly positive gaps Delta_H=E_H-E_G, the second-order diagonal is

E_G^(2)=-t² sum_{H one flip from G} R_GH,
R_GH=<0_G|(D_H+H_phi(H)-E_G)^(-1)|0_G>
=sum_n |<n_H|0_G>|²/[Delta_H+sum_j n_j omega_Hj].

This is exact as the second-order coefficient at finite N under the stated spectral gap condition. It does not assert that any chosen six-regular graph is a global t=0 ground graph once matter is included. If a neighboring block is lower, the positive-gap bounds below do not apply. If a denominator vanishes, enlarge P and do degenerate perturbation theory. A comparison among six-regular graphs is insufficient to establish global isolation from other degrees.

## Exact Gaussian overlap and rigorous bounds

The normalized vacuum wavefunction is det(Omega_G)^(1/4) pi^(-N/4) exp(-q^T Omega_G q/2). Integrating its product with the H vacuum gives

p0_GH=|<0_H|0_G>|²
=2^N sqrt(det Omega_G det Omega_H)/det(Omega_G+Omega_H).

No simultaneous diagonalization assumption is required for this determinant identity. The ground-state-only term p0/Delta is a lower bound, not the complete answer.

In the G vacuum, <qq^T>=Omega_G^(-1)/2 and <pp^T>=Omega_G/2. Hence the mean denominator is

M_GH=D_H-E_G+1/4 Tr[Omega_G+K_H Omega_G^(-1)].

Positivity and scalar Jensen applied to the spectral probability distribution yield

max(p0_GH/Delta_H,1/M_GH)<=R_GH<=1/Delta_H.

The upper bound follows from the minimum spectral denominator. These estimates include all virtual scalar excitations without truncating their Fock space. They may be too broad to rank two geometries; such failure would be inconclusive, not evidence of equality.

An equivalent exact expression is

R_GH=int_0^infinity ds exp[-s(D_H-E_G)] <0_G|exp[-s H_phi(H)]|0_G>.

The integration parameter s is a resolvent/imaginary-time parameter, not an emergent clock. This route permits Gaussian-kernel computation at finite N and avoids summing excited states explicitly. At large s the product must be evaluated with the combined positive gap to avoid artificial numerical overflow.

## Independent finite check

Used the existing scalar rule on two vertices for an empty graph G and a single-edge graph H, mu=K=1 and D_H-D_G=2. This is an implementation check of the overlap/resolvent formulas, not a six-regular geometry-selection test. The common mode stays at frequency 1; the relative mode changes from w=1 to v=sqrt(3). Then

Delta=2+(1+sqrt(3))/2-1,
r=(v-w)/(v+w), p0=2 sqrt(vw)/(v+w),
p_(2m)=p0 choose(2m,m) r^(2m)/4^m,
R=sum_m p_(2m)/(Delta+2mv).

The independently integrated generating-function form is

R=int_0^infinity ds exp(-Delta*s) p0/sqrt(1-r² exp(-2vs)).

Results: R=0.41333651991077264 from 60 terms; quadrature gives 0.4133365199107725. Bounds: 1/M=0.4, 1/Delta=0.42264973081037427. The vacuum-only term is 0.4071947167013853, so dropping excited intermediate matter gives a distinct result even in this small check. No exact error claim is attached to the 60-term truncation; here the geometric suppression and agreement with improper integration provide its numerical control.

```python
import numpy as np
from scipy.integrate import quad
from math import comb
w=1.;v=np.sqrt(3.);Delta=2+(1+v)/2-1
r=(v-w)/(v+w);p0=2*np.sqrt(v*w)/(v+w)
R=sum(p0*comb(2*m,m)/4**m*r**(2*m)/(Delta+2*m*v) for m in range(60))
I=quad(lambda s:np.exp(-Delta*s)*p0/np.sqrt(1-r*r*np.exp(-2*v*s)),0,np.inf)[0]
print(p0,R,I,1/2.5,1/Delta,p0/Delta)
```

## Decision and precise next calculation

Close reuse of the graph-only reciprocal single-flip denominator for the matter-coupled theory. The correct coefficient includes scalar overlap probabilities and all excitation energies. This batch supplies the formula and positive-gap bounds, not a finite-t geometry verdict. Previous fragmentation theorems remain valid in their separate specified sectors.

Next, first bound E_H-E_G for every inequivalent one-flip neighbor of a proposed fragment vacuum at specified positive U,W,mu,K. If positive, evaluate the finite-N Gaussian heat-kernel resolvent or its rigorous bounds, grouped by graph symmetry. If gaps fail, identify and include the competing graph sectors before expanding. Do not scan t or claim a phase from diagonal corrections without checking isolation and off-diagonal mixing. A global gravitational emergence mechanism remains absent; GR is preserved as a consistency target.

Local CPU only; no paid compute, no subagents, no repository changes. Branch hyperfield-stages and main remain untouched.
