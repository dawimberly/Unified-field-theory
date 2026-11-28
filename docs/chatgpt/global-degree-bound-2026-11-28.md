# Global degree-sensitive fragmentation bound

2026-11-28. Continued trianglefree-scalar-bound-2026-11-28.md, read in full this session, together with the earlier graph-fragmentation and scalar-vacuum checkpoints. All results below concern Candidate A, not the gravitational clock operator. No new interaction, connectedness condition, parameter fit, repository write, paid compute or subagent was used.

## Model and primary source

ASSUMED existing model at zero flip strength, on all simple graphs on N labeled vertices:

$$E_0(G)=U\sum_i(d_i-6)^2+W T(G)+\frac12\operatorname{Tr}\sqrt{\mu^2I+KL_G},\qquad U,W,\mu,K>0.$$

Here T counts unordered triangles. For N divisible by 12, a fragment graph is a union of complete bipartite K_(6,6) components. Its energy is N e_f, where

$$e_f=\frac{\mu+10\sqrt{\mu^2+6K}+\sqrt{\mu^2+12K}}{24}.$$

CITED model context: Konopka, Markopoulou and Severini, Quantum Graphity: a model of emergent locality, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861. Reopened and read the graph-state and valence-Hamiltonian sections before the checks below. Their model includes different terms; this result does not exclude their full model. The bounds here are independently DERIVED, not attributed to that paper.

## 1. Reuse the cubic envelope, with its proof

Set a=mu^2+6K and f(x)=sqrt(a-Kx). Let p(x)=c0+c1 x+c2 x^2+c3 x^3 interpolate f at -6,0,6 and f' at zero:

$$c_0=\sqrt a,\quad c_1=-\frac{K}{2\sqrt a},$$
$$c_2=\frac{\mu+\sqrt{\mu^2+12K}-2\sqrt a}{72},\quad
c_3=\frac{\mu-\sqrt{\mu^2+12K}-12c_1}{432}.$$

The Hermite remainder is f''''(xi)(x+6)x^2(x-6)/24. Since f''''(x)=-15 K^4/[16(a-Kx)^(7/2)]<0, p(x)<=f(x) on [-6,6], strictly off the three interpolation nodes. Concavity gives c2<0; the symmetric third divided difference, or f'''<0 with Hermite interpolation, gives c3<0.

## 2. All graphs of maximum degree at most six

For such a graph define h_i=6-d_i and B=6I-L=A+diag(h). The Laplacian quadratic form gives 0<=L<=12I, because

$$\sum_{\{i,j\}\in E}(v_i-v_j)^2\leq2\sum_i d_i v_i^2\leq12\|v\|^2.$$

Thus spectrum(B) lies in [-6,6], so the same cubic applies despite irregular degrees. Direct traces are

$$\operatorname{Tr}B=\sum_i h_i,$$
$$\operatorname{Tr}B^2=\sum_i(h_i^2+d_i),$$
$$\operatorname{Tr}B^3=\sum_i(h_i^3+3h_i d_i)+6T.$$

Consequently

$$E_{\rm vac}(G)\geq N e_f+\frac12\sum_i\{c_1h_i+c_2(h_i^2-h_i)+c_3(h_i^3-3h_i^2+18h_i)\}+3c_3T.$$

Define the explicit nonnegative cost

$$C=\max\left(0,\max_{h=1,\ldots,6}-\frac{c_1+c_2(h-1)+c_3(h^2-3h+18)}2\right).$$

Since c2,c3<0 and h^2-3h+18 is nondecreasing on the integers 1 through 6, the maximum occurs at h=6. Using p(6)=mu gives the simpler exact identity

$$C=-\frac{c_1+5c_2+36c_3}{2}=\frac{e_f-\mu/2}{6}>0.$$

Hence E_vac(G)>=N e_f-C sum_i h_i+3c3 T.

## 3. Remove the maximum-degree restriction

Starting with arbitrary G, repeatedly delete an edge incident to a vertex whose current degree exceeds six. Call the resulting graph H and the number of deleted edges m. Let

$$P=\sum_i(d_i(G)-6)_+,\quad Q=\sum_i(6-d_i(G))_+.$$

Each deletion reduces the current total excess by at least one, hence m<=P. All final degrees are at most six, and

$$\sum_i(6-d_i(H))=Q-P+2m\leq Q+P=\sum_i|d_i(G)-6|.$$

Edge deletion subtracts positive semidefinite rank-one contributions from L. The min-max characterization of eigenvalues therefore gives E_vac(G)>=E_vac(H). Also T(H)<=T(G); because c3<0, 3c3 T(H)>=3c3 T(G). Substitution proves the all-graph inequality

$$\boxed{E_{\rm vac}(G)\geq N e_f-C\sum_i|d_i(G)-6|+3c_3T(G).}$$

Neither clipping nor the polynomial introduces a physical term; they are proof comparisons only. No graph sampling establishes this theorem.

## 4. Global minimizers and isolation

Since degrees are integers, |d-6|<=(d-6)^2. Adding the existing graph penalties gives

$$\boxed{E_0(G)-N e_f\geq(U-C)\sum_i(d_i-6)^2+(W+3c_3)T(G).}$$

For U>C and W>-3c3, every irregular graph or graph with a triangle lies strictly above the fragment reference. The remaining triangle-free six-regular sector is covered by the preceding exact cubic theorem: its only minimizers are K_(6,6) unions. Thus these are the global graph-vacuum minimizers over ALL simple graphs, for every N divisible by 12 under these sufficient conditions.

Write

$$b=\frac{5K^4}{256(\mu^2+12K)^{7/2}}.$$

For every nonfragment triangle-free six-regular graph the previous bound is b[216N-Tr A^4]>=b. Scalar excitations cost at least mu. Therefore, on the full graph plus scalar Hilbert space, the labeled fragment vacuum manifold is isolated by the N-independent lower bound

$$\Delta\geq\min\{\mu,U-C,W+3c_3,b\}>0.$$

This gap is conservative. It is an isolation bound above a degenerate manifold, not a claim of a unique labeled vacuum.

## 5. Existing unit-parameter example

At U=W=mu=K=1:

| Quantity | Value |
|---|---:|
| e_f | 1.2942943494212455 |
| C | 0.13238239157020762 |
| -3 c3 | 0.0023455863708932373 |
| Conservative full gap | 0.0000024656322729913533 |

Both sufficient penalty conditions hold by a wide margin. This completes global zero-flip isolation at the previously used unit parameters, without changing them.

## 6. Positive couplings alone do not suffice

Two explicit competitors prevent overstating the parameter range.

An empty graph has energy per vertex 36U+mu/2. It beats fragments whenever

$$U<\frac{e_f-\mu/2}{36}=C/6.$$

At mu=K=1 this threshold is 0.02206373192836793, independently of W.

A K7 union is six-regular and has five triangles per vertex. Its vacuum energy per vertex is e_7=[mu+6 sqrt(mu^2+7K)]/14, so it beats fragments whenever

$$W<(e_f-e_7)/5.$$

At mu=K=1 the threshold is 0.002136544906004234, independently of U. Compare at N divisible by 84 so both graph families exist at the same N. These are counterexamples to an all-positive-parameter fragmentation claim; they do not classify the intervening regions or establish that these competitors are ground states.

## 7. Finite-N flip consequence and its limit

Restore the specified bounded perturbation V=-t sum_e sigma_x on M=N(N-1)/2 possible edges. Its exact norm is v=|t|M, since the different edge flips commute. At fixed N, bounded perturbation estimates separate the low-energy cluster from its complement when 2v<Delta, with separation at least Delta-2v.

Let P project on the labeled fragment scalar vacua. A single flip changes degrees, hence PVP=0. A fragment trial state has energy E_f=N e_f, so any ground energy E obeys E<=E_f. If v<Delta, the Q=I-P block equation gives

$$\|Q\psi\|\leq\frac{v}{\Delta-v}\|P\psi\|.$$

Thus the finite-N ground sector approaches fragment vacua as t tends to zero. This allows connected basis graphs with small amplitude; it is not a statement that finite-t states have disconnected support only. The sufficient interval |t|<Delta/[N(N-1)] shrinks as N grows. The operator norm argument cannot establish or rule out a thermodynamic finite-t phase. No fourth-order mixing has been calculated.

## 8. Reproducible checks

The accompanying local verification performed exhaustive algebra checks on all 1,099 simple graphs with one through five vertices, then complete graphs and star graphs at N=8,12,24 to exercise the clipping step, and a K_(6,6) equality example. Every trace identity, clipping inequality and energy bound passed at mu=K=U=W=1. Small graphs need not admit fragments: they test the lower-bound algebra against N e_f, not attainability. These checks are implementation controls; the proof establishes all-N scope.

The following self-contained Python reproduces the coefficients, thresholds, clipping and trace checks. Requires NumPy; local CPU only.

```python
import numpy as np
from itertools import combinations
mu=K=1.
a=mu*mu+6*K
c0=np.sqrt(a); c1=-K/(2*np.sqrt(a))
c2=(mu+np.sqrt(mu*mu+12*K)-2*c0)/72
c3=(mu-np.sqrt(mu*mu+12*K)-12*c1)/432
eref=(mu+10*np.sqrt(a)+np.sqrt(mu*mu+12*K))/24
C=max([0.]+[-(c1+c2*(h-1)+c3*(h*h-3*h+18))/2 for h in range(1,7)])
assert abs(C-(eref-mu/2)/6)<1e-14

def check(A):
    n=len(A);d=A.sum(1); T=np.trace(A@A@A)/6
    E=np.sqrt(mu*mu+K*np.linalg.eigvalsh(np.diag(d)-A)).sum()/2
    H=A.copy(); deleted=0
    while max(H.sum(1))>6:
        dh=H.sum(1); i=np.where(dh>6)[0][0];j=np.flatnonzero(H[i])[0]
        H[i,j]=H[j,i]=0;deleted+=1
    dh=H.sum(1);h=6-dh; B=6*np.eye(n)-np.diag(dh)+H
    assert deleted<=np.maximum(d-6,0).sum()
    assert h.sum()<=abs(d-6).sum()
    assert np.allclose(np.trace(B@B),np.sum(h*h+dh))
    assert np.allclose(np.trace(B@B@B),np.sum(h**3+3*h*dh)+np.trace(H@H@H))
    lower=n*eref-C*abs(d-6).sum()+3*c3*T
    assert E>=lower-1e-10
    assert E+((d-6)**2).sum()+T>=n*eref-1e-10
    return E-n*eref,lower-n*eref

# Exhaustive small-graph algebra control, not evidence of all-N classification.
count=0
for n in range(1,6):
    edges=list(combinations(range(n),2))
    for bits in range(1<<len(edges)):
        A=np.zeros((n,n),dtype=int)
        for k,(i,j) in enumerate(edges):
            if bits>>k&1:A[i,j]=A[j,i]=1
        check(A);count+=1
# Fixed dense/sparse examples exercise clipping above degree six and triangle costs.
for n in (8,12,24):
    check(np.ones((n,n),dtype=int)-np.eye(n,dtype=int))
    A=np.zeros((n,n),dtype=int)
    A[0,1:]=A[1:,0]=1
    check(A)
F=np.zeros((12,12),dtype=int);F[:6,6:]=F[6:,:6]=1
assert abs(check(F)[0])<1e-12
clique=(mu+6*np.sqrt(mu*mu+7*K))/14
print('exhaustive small graphs:',count,'plus 7 structural checks; all passed')
print('fragment energy/vertex',eref)
print('sufficient U >',C,'W >',-3*c3)
print('empty beats fragments for U <',(eref-mu/2)/36)
print('K7 union beats fragments for W <',(eref-clique)/5)
print('unit-parameter gap lower bound',min(mu,1-C,1+3*c3,5*K**4/(256*(mu*mu+12*K)**3.5)))
```

## Branch decision and next dependency

Close the global zero-flip isolation loophole for the sufficient parameter region above, including the existing unit example. This strengthens the obstruction to connected spatial selection by this candidate's scalar vacuum. It is not a derivation of gravity and does not exclude other Hamiltonians or finite-t phases.

A remaining dynamical question is whether a fixed nonzero flip strength can evade fragmentation as N grows. A shrinking norm bound alone cannot answer it. Before a phase claim, derive an excitation-sensitive or relative-bound estimate for the specified flip operator; do not identify a small finite-N perturbation radius with a phase transition. The earlier graph-matter Gaussian resolvent checkpoint can now be used with a justified globally isolated starting subspace. No new model choice is needed merely to formulate that estimate.

No gravitational spectral result, spin-two sector, constraint algebra, Einstein limit, or experimentally calibrated scale is obtained. The earlier area-dressed clock transfer remains closed at its recorded missing estimate. hyperfield-stages and main are untouched.
