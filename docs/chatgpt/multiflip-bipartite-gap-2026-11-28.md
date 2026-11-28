# Multi-flip isolation: exact gap within the bipartite regular sector

2026-11-28. Resumed fragment-matter-gap-checkpoint-2026-11-28.md (libfile_91429a6bffd88191972dd0a48c94b1c4), read in full. This batch follows its multi-flip isolation dependency, without inventing a new Hamiltonian. The gravitational shear/area transfer remains closed at its previously recorded missing nonperturbative area-dressed spectral estimate. No graph result is transferred to gravity.

## Precise restriction

Candidate A at t=0 with its existing scalar Hamiltonian is retained. Restrict this calculation to six-regular bipartite graphs on N vertices, N divisible by 12. Their degree and triangle graph costs vanish. The scalar ground energy is e(A)=Tr sqrt(a I-K A)/2, a=mu²+6K, r=K/a<1/6. The previous scalar-vacuum checkpoint proved that fragments K_(6,6) minimize this energy in this sector. This batch extracts a quantitative gap for every nonfragment graph in that sector, including graphs reached through arbitrarily many flips that return to the sector.

This is an analytic continuation of the existing spectral calculation, not a genuinely new model test. The primary model literature already read before this chain is Konopka et al., Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861; its full Hamiltonian differs. No external theorem is invoked without derivation below.

## Exact quantitative bound

For sqrt(1-x)=1-x/2-sum_{n>=2} b_n x^n, b_n>0 and b4=5/128. Bipartite odd traces vanish and every even trace satisfies Tr A^(2m)<=N*6^(2m-1). The fragment attains equality for every m. Consequently every term in the convergent energy difference series is nonnegative. Keeping only its fourth-order term gives the exact inequality

e(A)-e(fragment)>= [5 sqrt(a) r^4/256] [216N-Tr A^4].

If the bracket is zero, all adjacency eigenvalues have absolute value zero or six, since sum lambda²(36-lambda²)=216N-Tr A^4. The previously proved connected-component classification then gives precisely K_(6,6) fragments. Every nonfragment graph in the restricted sector has strictly positive integer bracket, hence

e(A)-e(fragment)>=5 sqrt(a) r^4/256 >0.

This is a conservative, N-independent lower bound at fixed positive mu,K for the graph-vacuum differences in this restricted sector. It tends to zero as K tends to zero; it is not a gravity energy scale. Scalar excited states add at least mu above their own graph vacuum, so restricted-sector isolation from excitations also holds with the smaller of mu and the displayed bound. Degenerate labeled fragment vacua remain in the low-energy subspace; uniqueness is not claimed.

## Degree-preserving four-flip check

On two fragments, remove edges (0,6) and (12,18), then add (0,18) and (12,6). This joins the components while preserving degree six, bipartiteness and absence of triangles. At U=W=mu=K=1:

| Quantity | Fragments | Switched graph |
|---|---:|---:|
| Scalar vacuum energy |31.063064386109897|31.085058220555123|
| Tr A^4 |5184|4784|
| Degree at each vertex |6|6|
| Triangle count |0|0|

The actual computed difference is about 0.021993834445226. The exact fourth-moment lower bound for its deficit 400 is about 0.008608884680422. These floating-point values check the analytic mechanism; the proof is independent of numerical positivity. This is the first degree-preserving multi-flip comparison in this dependency chain, not a repeat of one-edge gaps or cube/ring scans.

```python
import numpy as np
from scipy.linalg import block_diag
B=np.zeros((12,12),dtype=int);B[:6,6:]=1;B[6:,:6]=1
A=block_diag(B,B);H=A.copy()
for i,j in [(0,6),(12,18),(0,18),(12,6)]:
    H[i,j]=H[j,i]=1-H[i,j]
for label,X in [('fragment',A),('switched',H)]:
    l=np.linalg.eigvalsh(6*np.eye(24)-X)
    print(label,np.sqrt(1+l).sum()/2,
          int(np.trace(np.linalg.matrix_power(X,4))),
          np.unique(X.sum(1)),np.trace(X@X@X)//6)
D=24*216-int(np.trace(np.linalg.matrix_power(H,4)))
print('gap lower bound',5*np.sqrt(7)/256*(1/7)**4*D)
```

## What remains unresolved globally

This closes the multi-flip gap question only within the explicitly stated bipartite regular sector. It does not close the full isolation dependency. Nonbipartite triangle-free six-regular graphs have odd closed walks: their odd traces enter the square-root series with negative coefficients and cannot simply be discarded. Graphs with other degrees and triangle-containing graphs also require their full graph penalties. The positive one-flip gap alone does not control these sectors. An N-independent restricted-sector gap does not by itself imply a uniform finite-t perturbation range, since the all-edge flip operator norm grows with N².

No finite-t phase, Einstein constraint algebra, emergent spin two or physical spacetime prediction is claimed. GR remains an established consistency target. No paid compute, subagents or repository writes; hyperfield-stages and main are untouched.

## Precise next calculation and stop condition

The next unresolved mathematical question is whether e(A)>=e(K_(6,6) fragments) holds for all triangle-free six-regular graphs, without assuming bipartiteness. Prove a suitable spectral bound that incorporates odd closed walks, or produce an explicit smaller-energy competitor. A finite scan alone cannot establish this inequality. If it fails, record the competitor and enlarge the candidate low-energy sector; if it holds, separately control degree and triangle penalties before claiming global isolation. Do not extend fourth-order flip dynamics before resolving this gap, and do not add a connectedness rule or tune the Hamiltonian to make fragments disappear.
