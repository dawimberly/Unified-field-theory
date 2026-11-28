# Scalar fragmentation theorem without bipartiteness

2026-11-28. Resumed multiflip-bipartite-gap-2026-11-28.md (libfile_8be5106218908191b7b5a5bcc66de1a6), read in full. This resolves its exact next question, without changing Candidate A. The gravitational-clock transfer remains closed pending its previously identified area-dressed spectral estimate; graph spectra do not prove anything about those gravitational operators.

## Specified scope

Existing scalar Hamiltonian at graph flip strength t=0: H_phi=p²/2+q^T(mu² I+K L)q/2, mu,K>0, hbar=1. Restrict to all triangle-free six-regular simple graphs, now without assuming bipartiteness. For N divisible by 12 compare with unions of K_(6,6). Graph degree and triangle costs vanish in this sector. No parameter calibration, new interaction or connectedness condition.

This is an analytic completion of the existing spectral proof, not a new microscopic test class. Relevant peer-reviewed primary model source already read in preceding batches: Konopka et al., Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861. Their full Hamiltonian differs. The interpolation argument below is derived explicitly rather than attributed to that paper.

## Exact cubic lower envelope

Let a=mu²+6K, f(x)=sqrt(a-Kx), x in [-6,6]. Define the unique cubic p(x)=c0+c1*x+c2*x²+c3*x³ matching f at -6,0,6 and its derivative at zero. Explicitly,

c0=sqrt(a), c1=-K/(2sqrt(a)),
c2=[f(6)+f(-6)-2f(0)]/72,
c3=[f(6)-f(-6)-12c1]/432.

The Hermite interpolation remainder is

f(x)-p(x)=f''''(xi_x)(x+6)x²(x-6)/24,
f''''(z)=-15 K^4/[16(a-Kz)^(7/2)].

For completeness the remainder follows by subtracting a multiple of (z+6)z²(z-6) chosen to make the error vanish also at x. The resulting function has zeros at -6,0 (double),6,x; repeated Rolle differentiation produces its fourth-derivative zero, yielding the formula. At interpolation nodes use continuity. Positive mu keeps all derivatives finite.

Because the fourth derivative and (x²-36)x² are both nonpositive, f(x)>=p(x), with strict inequality except at -6,0,6. Moreover

f(x)-p(x)>= [5 K^4/(128(a+6K)^(7/2))] x²(36-x²).

This pointwise bound does not require spectral symmetry or vanishing higher odd moments.

## Trace theorem and exact equality class

For every triangle-free six-regular adjacency matrix A,

Tr I=N, Tr A=0, Tr A²=6N, Tr A³=0, spectrum(A) subset [-6,6].

Therefore Tr p(A)=N(c0+6c2). Its half is exactly the fragment reference energy:

e(A)=Tr f(A)/2 >= N/24 [mu+10sqrt(mu²+6K)+sqrt(mu²+12K)].

The bound is attained by K_(6,6) unions. Equality forces all eigenvalues to lie in {-6,0,6}. Each connected component is regular and has simple Perron eigenvalue six; trace zero then requires an eigenvalue minus six. All remaining eigenvalues vanish, giving a rank-two adjacency matrix and a connected complete bipartite component. Degree six forces K_(6,6). Thus these fragments are the unique minimizers up to labeling and component permutation when N is divisible by 12.

The quantitative bound is

e(A)-e(fragment)>= [5 K^4/(256(mu²+12K)^(7/2))] [216N-Tr A^4].

The bracket is a nonnegative integer, strictly positive for every nonfragment graph in this sector. This extends the previous sector gap to nonbipartite triangle-free graphs. The coefficient is conservative and weaker than the earlier bipartite coefficient; no claim that it is sharp.

## Numerical check sensitive to the removed restriction

Used the blow-up of C5 replacing each cycle vertex by three independent vertices and each cycle edge by a complete bipartite block. This 15-vertex graph is triangle-free, six-regular and nonbipartite. At mu=K=1, Tr A³=0 and Tr A^5=2430. Thus an odd-walk contribution is genuinely present. Its vacuum energy per vertex is 1.2960128263395538, above fragment reference 1.2942943494212455. Total reference difference is 0.025777153774626527; the new bound gives 0.0019971621411229963. The pointwise cubic envelope agrees at its nodes to floating-point rounding (minimum numerical residual about -3.3e-16). This finite test checks the algebra; the theorem is the interpolation proof.

For a same-N comparison, take four disjoint copies of this graph (N=60) versus five fragments. Both sides scale by four relative to the reported 15-vertex reference. No claim that a 15-vertex fragment graph exists is made.

Reproduction:

```python
import numpy as np
A=np.zeros((15,15))
for i in range(5):
    j=(i+1)%5
    A[3*i:3*i+3,3*j:3*j+3]=1
    A[3*j:3*j+3,3*i:3*i+3]=1
l=np.linalg.eigvalsh(A)
e=np.sqrt(7-l).sum()/2
ref=15/24*(1+10*np.sqrt(7)+np.sqrt(13))
D=216*15-np.trace(np.linalg.matrix_power(A,4))
print(e/15,ref/15,e-ref,5*D/(256*13**3.5))
print(np.trace(A@A@A),np.trace(np.linalg.matrix_power(A,5)))
```

## Branch decision and next dependency

Close the nonbipartite triangle-free six-regular loophole: within this entire sector, the existing scalar vacuum favors fragmentation for every positive mu,K. No finite scan or fitted coefficient is needed. The route to connected spatial selection at zero flip strength in this sector is closed.

Full global isolation still requires controlling graphs with different degrees and graphs with triangles using U and W. The cubic trace formula may help with triangle-containing regular graphs, since Tr A³=6 N_triangles contributes 3c3 N_triangles to the scalar energy lower bound; a graph triangle penalty W would compensate this term if W+3c3>=0. This observation is algebraic, not yet a classification of irregular graphs. Next derive a global degree-sensitive bound before claiming isolation, or give a lower-energy irregular competitor at specified parameters. Do not insert a connectedness term, scan fourth-order mixing prematurely, or interpret a graph gap as gravitational constraints.

No finite-t phase, emergent spin-two sector or Einstein limit is claimed. Established GR is retained as a consistency target. Local CPU only; no paid compute, subagents or repository modifications. hyperfield-stages and main remain untouched.
