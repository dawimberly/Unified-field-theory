# Fragment vacuum: one-flip gaps with matter

2026-11-28. Resumed graph-matter-flip-resolvent-2026-11-28.md (libfile_f08a83d8a16c8191991c4ea07f95381d), read in full. Continue the existing Candidate A Hamiltonian, including its specified positive-mass scalar matter. No model terms or tuned parameters are added. The direct gravitational-clock oscillator transfer remains closed; its exact area-dressed spectral estimate remains missing. No conclusion here concerns the nonlinear shear or area operators.

## Analytic gap prerequisite

For G a union of K_(6,6) components, use S_G=mu² I+K L_G, Omega_G=sqrt(S_G), e_G=Tr Omega_G/2. Adding an edge with b=e_i-e_j changes S by +K bb^T; removing it changes S by -K bb^T. The edge interpolation stays a nonnegative weighted graph Laplacian, so S(s)>=mu² I throughout.

Trace differentiation gives

d/ds [Tr sqrt(S(s))/2]=(+/-) K b^T S(s)^(-1/2)b/4.

Since ||b||²=2, its absolute value is at most K/(2mu). Integrating along the unit edge interpolation proves

0<= e_added-e_G<=K/(2mu),
-K/(2mu)<= e_removed-e_G<=0.

The trace derivative is valid for finite positive matrices without commutativity of the perturbation; it follows by differentiating a spectral trace. This is a sufficient bound, not an exact removal gap.

There are exactly three one-flip classes:

1. Remove an occupied edge: diagonal graph cost 2U, no triangles created. Gap >=2U-K/(2mu).
2. Add an edge within one part of a component: cost 2U+6W. Gap >=2U+6W.
3. Add an edge between components: cost 2U. Gap >=2U.

Thus 2U>K/(2mu) is a sufficient all-class positive-gap condition, uniform in component count. The removal bound becomes uninformative as mu tends to zero; no massless extrapolation is claimed. Existing fixed positive mu is retained.

For internal addition b is an eigenvector of L_G with eigenvalue six. The update changes only this frequency, giving the exact difference

e_added-e_G=[sqrt(mu²+8K)-sqrt(mu²+6K)]/2.

## Matter-inclusive resolvent bounds

Use the previous checkpoint's exact expressions, not graph-only denominators:

Delta=D_H+e_H-e_G,
p0=2^N sqrt(det Omega_G det Omega_H)/det(Omega_G+Omega_H),
M=D_H-e_G+Tr[Omega_G+S_H Omega_G^(-1)]/4,
max(p0/Delta,1/M)<=R_GH<=1/Delta.

These follow from the exact spectral weights of the G vacuum in H's oscillator basis. The intervals enclose the full contribution including arbitrarily high virtual scalar excitations. R is the positive factor in the negative second-order shift -t² R.

## Numerical finite calculation

At U=W=mu=K=1, formed two components (24 vertices) and evaluated positive stiffness eigendecompositions and log determinants. Unchanged spectator components cancel exactly in e_H-e_G, p0 and M, so each class result applies to any number of identical components admitting that class. These are numerical values, not interval-arithmetic certificates:

| Class | Graph cost | Scalar vacuum difference | Full gap | Vacuum overlap squared | R lower | R upper |
|---|---:|---:|---:|---:|---:|---:|
| Remove |2|-0.194324565324|1.805675434676|0.997089630792|0.552197594121|0.553809383899|
| Internal add |8|0.177124344468|8.177124344468|0.998029524163|0.122115297252|0.122292380289|
| Bridge add |2|0.193935055560|2.193935055560|0.996583511922|0.454244764172|0.455802006293|

The internal scalar difference agrees with its exact one-frequency formula. Positivity is independently guaranteed analytically because 2U=2>K/(2mu)=1/2, rather than inferred solely from floating-point eigenvalues.

For N divisible by 12, counts are 3N removals, 5N/2 internal additions and N(N-1)/2-11N/2 bridge additions. Multiply each interval by its count and sum to bound the diagonal coefficient for that fragment vacuum. This count formula excludes N=12 bridges automatically. It is not a full effective Hamiltonian or a ground-state phase calculation.

## Decision, source scope, and next calculation

The previously requested one-flip positive-gap prerequisite is now established in a stated analytic parameter region and checked for all symmetry classes at one illustrative point. Close the blocker that the matter-inclusive resolvent lacks a positive denominator in these neighboring sectors. Do not infer a global spectral gap: states reached after several flips, graphs of other degrees, nonbipartite graphs and resonant scalar excited states still need analysis. A local minimum under one edge change is not a global ground state.

This is a dependency continuation of the already specified harmonic graph model and resolvent derivation. Relevant primary literature read in preceding batches: Konopka et al., Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861, and the interacting-clock sources recorded in their checkpoint. No new physical model or externally asserted theorem is tested here; formulas are derived explicitly. No paid compute, oscillator counterexample scans, subagents or repository changes. Preserve hyperfield-stages and main. Established GR remains a target, not a derived limit.

Next decisive task: determine whether the fragment vacuum eigenspace is isolated from all multi-flip graph-plus-matter states at t=0, with the full degree and triangle costs included. If only a restricted subspace is analyzed, state it and do not claim global isolation. A useful route is a global lower bound on scalar energy versus the degree-cost penalty, or an explicit competing graph with lower total energy. Only after isolation or a correctly enlarged degenerate space is supplied should finite-t perturbative phase claims be attempted. No additional microscopic interaction is authorized or needed for this bounded task.

## Reproduction
import numpy as np
from scipy.linalg import block_diag
B=np.zeros((12,12));B[:6,6:]=1;B[6:,:6]=1
A=block_diag(B,B);N=len(A);mu=K=U=W=1.
def data(A):
 L=np.diag(A.sum(1))-A;S=mu**2*np.eye(N)+K*L
 d,V=np.linalg.eigh(S);O=(V*np.sqrt(d))@V.T
 return O,S,np.sqrt(d).sum()/2
O,S,e=data(A)
for label,i,j in [('remove',0,6),('internal_add',0,1),('bridge_add',0,12)]:
 H=A.copy();H[i,j]=H[j,i]=1-H[i,j]
 P,T,f=data(H);deg=H.sum(1);D=U*np.sum((deg-6)**2)+W*np.trace(H@H@H)/6
 gap=D+f-e
 logp=N*np.log(2)+.5*(np.linalg.slogdet(O)[1]+np.linalg.slogdet(P)[1])-np.linalg.slogdet(O+P)[1]
 p=np.exp(logp);mean=D-e+np.trace(O+T@np.linalg.inv(O))/4
 print(label,'D',D,'vacdiff',f-e,'gap',gap,'p0',p,'R bounds',max(p/gap,1/mean),1/gap)
