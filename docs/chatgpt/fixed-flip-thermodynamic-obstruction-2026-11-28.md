# Fixed all-edge flips: thermodynamic obstruction and exact leading scaling

2026-11-28. Resumed and read global-degree-bound-2026-11-28.md (libfile_8ff398c53db08191bee5d8256c6f5885) and graph-matter-flip-resolvent-2026-11-28.md (libfile_f08a83d8a16c8191991c4ea07f95381d) in full. This resolves the next large-N dependency by nonperturbative inequalities, rather than a finite-t scan. No new physical interaction or normalization has been adopted.

## Existing Hamiltonian and primary-paper check

ASSUMED Candidate A on the full labeled simple-graph edge Hilbert space and site scalar coordinates:

$$H_N=U\sum_i(d_i-6)^2+WT+\frac12\sum_i(p_i^2+\mu^2q_i^2)
+\frac K2\sum_{i<j}n_{ij}(q_i-q_j)^2-t\sum_{i<j}\sigma^x_{ij}.$$

All U,W,mu,K are fixed positive constants. Set t>0 without loss of generality: a simultaneous phase change on every occupied edge changes the sign of the flip term and leaves diagonal terms invariant. There are M=N(N-1)/2 possible edges. No hard degree restriction is imposed.

CITED primary context read before checks: Konopka, Markopoulou and Severini, Quantum Graphity: a model of emergent locality, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861, graph/valence Hamiltonian and thermodynamic-stability sections. Their exponential valence and loop/move structure differs from this quadratic-degree, independent all-edge-flip candidate. The following result applies only to the displayed Hamiltonian and is DERIVED here, not attributed to that paper.

## 1. An exact coherent trial state

For every edge take sqrt(1-p)|0>+sqrt(p)|1>, independently, with 0<p<1. On every scalar site take the same frequency-omega Gaussian vacuum, independent of the graph state. This is a normalized admissible state of the original Hamiltonian, not an effective graph-vacuum approximation.

Let d=(N-1)p denote its expected vertex degree. The exact expectations are

$$\langle(d_i-6)^2\rangle=(d-6)^2+d(1-p),$$
$$\langle T\rangle=\binom N3p^3,\qquad
\left\langle\sum_e\sigma^x_e\right\rangle=N(N-1)\sqrt{p(1-p)}.$$

For the scalar product vacuum, <q_i^2>=1/(2omega), <p_i^2>=omega/2, and <(q_i-q_j)^2>=1/omega. Thus matter energy per vertex is [omega+(mu^2+Kd)/omega]/4. Choosing omega=sqrt(mu^2+Kd) minimizes this expectation, giving the exact variational upper bound

$$\frac{E_{\rm gs}(N)}N\leq U[(d-6)^2+d(1-p)]
+\frac W6(N-1)(N-2)p^3+\frac12\sqrt{\mu^2+Kd}
-t(N-1)\sqrt{p(1-p)}.\tag{1}$$

This includes matter and all graph penalties. No virtual-state truncation or positive-gap assumption is needed.

## 2. A simple proof that fixed flip strength is not extensive

Choose d=6 and p=6/(N-1), for N>7. Equation (1) becomes

$$\frac{E_{\rm gs}(N)}N\leq 6U\left(1-\frac6{N-1}\right)
+36W\frac{N-2}{(N-1)^2}+\frac12\sqrt{\mu^2+6K}
-t\sqrt{6(N-7)}.$$

For every fixed t>0 this tends to minus infinity. This already rules out a uniform lower bound proportional to N, even using a trial state of fixed mean degree. It does not mean any finite-N Hamiltonian is unbounded below: its finite graph space and positive scalar Hamiltonian give a finite ground energy at each N.

## 3. Nonperturbative lower bound for every quantum state

For an arbitrary state, allowing graph-scalar entanglement, write q_e=<n_e>, L=sum_e q_e, and

$$\bar d=\frac{2L}{N}=\frac1N\sum_i\langle d_i\rangle.$$

The positivity of each edge's reduced density matrix implies

$$|\langle\sigma^x_e\rangle|\leq2\sqrt{q_e(1-q_e)}\leq2\sqrt{q_e}.$$

Cauchy-Schwarz gives sum_e sqrt(q_e)<=sqrt(M L). The degree penalty obeys sum_i <(d_i-6)^2>>=N(bar d-6)^2 by variance positivity and Jensen across vertices. Triangle and spring terms are positive; the uncoupled scalar Hamiltonian is bounded below by N mu/2. Hence

$$\boxed{\frac{\langle H_N\rangle}{N}\geq
U(\bar d-6)^2+\frac\mu2-t\sqrt{(N-1)\bar d}.}\tag{2}$$

This applies to the exact ground state; it does not assume product structure, graph regularity or small t.

## 4. Matching leading asymptotics

Set c=(t/(4U))^(2/3) and choose the trial d=c N^(1/3), so p=c N^(1/3)/(N-1) is eventually between zero and one. In (1):

- the leading degree cost is U c^2 N^(5/3);
- the leading flip energy is -t sqrt(c) N^(5/3);
- degree linear/variance corrections are O(N^(4/3));
- triangle energy is O(N);
- scalar energy is O(N^(7/6)).

Therefore the leading trial coefficient is U c^2-t sqrt(c)=-3U c^2.

For the lower bound, put x=bar d/N^(1/3). Equation (2), divided by N^(2/3), is

$$\frac{\langle H_N\rangle}{N^{5/3}}\geq
U(x-6N^{-1/3})^2-t\sqrt{(1-1/N)x}+\frac\mu2N^{-2/3}.$$

The limiting function U x^2-t sqrt(x), x>=0, is coercive and has its unique minimum at x=c, with value -3U c^2. The minimizing x for the finite-N lower envelopes remains bounded because their quadratic growth dominates their square-root term uniformly for large N. On bounded x intervals the envelopes converge uniformly; their minima therefore converge to the stated minimum. Sandwiching with (1) proves

$$\boxed{\lim_{N\to\infty}\frac{E_{\rm gs}(N)}{N^{5/3}}
=-\frac{3}{4^{4/3}}\frac{t^{4/3}}{U^{1/3}}.}$$

All fixed positive W,mu,K drop out of this leading coefficient because their trial contributions are subleading and their operators are nonnegative in the lower bound.

Moreover every sequence of exact ground states has

$$\boxed{\frac{\bar d_{\rm gs}(N)}{N^{1/3}}\longrightarrow
\left(\frac{t}{4U}\right)^{2/3}.}$$

To see this, the ground-state upper bound confines their rescaled mean degrees to a bounded interval by coercivity. A subsequence separated from c would have lower-envelope energy strictly above its unique limiting minimum, contradicting the matching energy upper bound. This is a theorem about the ground-state expected mean degree, not a claim that every measured graph is regular or that its geometry is classified.

An N-dependent additive energy subtraction could remove the leading energy value, but it cannot remove this divergence of the mean degree. The obstruction is therefore stronger than a choice of energy zero.

## 5. Exact stability scale if flip strength depends on N

This is a conditional analysis, not an adopted model change. Let tau_N=|t_N|sqrt(N-1).

If tau_N is bounded, (2) gives

$$\langle H_N\rangle/N\geq U(\bar d-6)^2+\mu/2-\tau_N\sqrt{\bar d}.$$

The right-hand side has a uniform finite minimum over bar d>=0. Thus the family has a uniform lower bound -C N. It also has an O(N) upper bound from an empty graph, or the earlier fragment trial where available. The ground energy is therefore extensive in the sense of two-sided O(N) bounds; existence of a limiting energy density is not proved.

Conversely, if tau_N is unbounded along a sequence with N tending to infinity, the d=6 trial in section 2 makes E_gs/N unbounded below along a subsequence, since its flip term is -sqrt(6) tau_N sqrt(1-6/(N-1)) and all other terms remain bounded. Consequently the necessary and sufficient scale for a uniform lower bound per vertex in this unchanged family, with U,W,mu,K fixed, is

$$\boxed{\sup_{N\ \mathrm{large}}|t_N|\sqrt{N-1}<\infty.}$$

In ordinary asymptotic notation, t_N=O(N^(-1/2)). This does not prove that such a normalized family selects connected, local or three-dimensional graphs. It only removes the demonstrated energetic scaling obstruction. A stronger decay also satisfies stability, but might suppress the dynamics of interest.

## 6. Independent numerical verification

Before using the analytic asymptotics, explicitly constructed all edge-basis amplitudes for N=3,4,5 and p=0.13,0.37,0.8. Directly summed the diagonal degree, triangle and scalar expectation, and applied each edge flip by bit permutation. All nine results matched equation (1) within 1e-10. This independently checks the factors of two and triangle normalization; no phase inference comes from these small graphs.

At U=W=mu=K=t=1, the predicted limiting energy coefficient is -0.47247039371057753. Numerical minimization of the one-variable analytic bounds gives:

| N | Lower bound divided by N^(5/3) | Trial upper bound divided by N^(5/3) |
|---:|---:|---:|
| 1,000 | -0.8543752623 | -0.7555569111 |
| 1,000,000 | -0.5188813976 | -0.5142218480 |
| 1,000,000,000 | -0.4772201368 | -0.4768097876 |
| 1,000,000,000,000 | -0.4729464891 | -0.4729064542 |

These are evaluations of exact bound formulas, not simulations of huge graphs and not paid or remote compute. Numerical minimizers are illustrative; the proof does not depend on their precision.

Reproduction (Python, NumPy and SciPy; local CPU):

```python
import numpy as np
from itertools import combinations
from scipy.optimize import minimize_scalar
U=W=mu=K=t=1.

def upper(N,d,t=1.):
    p=d/(N-1)
    return N*(U*((d-6)**2+d*(1-p))+W*(N-1)*(N-2)*p**3/6
        +np.sqrt(mu*mu+K*d)/2-t*(N-1)*np.sqrt(p*(1-p)))

def lower(N,d,t=1.):
    return N*(U*(d-6)**2+mu/2-t*np.sqrt((N-1)*d))

# Independent explicit edge-Hilbert-space expectation of the trial state.
for N in (3,4,5):
    edges=list(combinations(range(N),2)); M=len(edges)
    for p in (.13,.37,.8):
        d=(N-1)*p;omega=np.sqrt(mu*mu+K*d)
        psi=np.empty(1<<M); diag=np.empty(1<<M)
        for bits in range(1<<M):
            A=np.zeros((N,N),dtype=int);m=bits.bit_count()
            psi[bits]=p**(m/2)*(1-p)**((M-m)/2)
            for e,(i,j) in enumerate(edges):
                if bits>>e&1:A[i,j]=A[j,i]=1
            deg=A.sum(1);T=np.trace(A@A@A)/6
            matter=N*(omega+mu*mu/omega)/4+K*m/(2*omega)
            diag[bits]=U*((deg-6)**2).sum()+W*T+matter
        exact=np.dot(psi*psi,diag)
        for e in range(M):
            exact-=t*np.dot(psi,psi[np.arange(1<<M)^(1<<e)])
        assert abs(np.dot(psi,psi)-1)<1e-12
        assert abs(exact-upper(N,d))<1e-10
print('9 independent full-edge-space expectations passed')
c=(t/(4*U))**(2/3); leading=-3*U*c*c
print('leading E/N^(5/3):',leading)
for N in (10**3,10**6,10**9,10**12):
    scale=N**(1/3)
    # Rescale d before minimization to avoid an enormous search interval.
    lo=minimize_scalar(lambda x:lower(N,x*scale)/N**(5/3),bounds=(0,10),method='bounded')
    up=minimize_scalar(lambda x:upper(N,x*scale)/N**(5/3),bounds=(0,10),method='bounded')
    assert lo.fun<=up.fun+1e-9
    print(N,'lower',lo.fun,'upper',up.fun,'trial degree/N^(1/3)',up.x)
print('critical normalization t_N=1/sqrt(N-1), fixed d=6:')
for N in (100,10000,1000000):
    print(N,upper(N,6,1/np.sqrt(N-1))/N)
```

## Branch decision and consequential choice

Close the route that treats fixed nonzero independent all-edge flip strength, fixed quadratic valence cost and unrestricted graph size as a finite-coordination extensive emergent-space model. Its exact leading asymptotics instead have growing coordination. This does not exclude a deliberately nonextensive interpretation, finite-size applications, the original Quantum Graphity model, or other graph dynamics.

No fourth-order expansion or additional parameter scan is needed to establish this obstruction. The previous finite-N fragment isolation theorem remains valid; fixed N followed by t tending to zero and fixed t followed by N tending to infinity are different limits.

Further useful work now requires an explicit model decision: analyze the family t_N=tau/sqrt(N-1), choose a different specified move rule, or retire this minimal graph candidate. Recommended least-change continuation is the normalized family, labeled as a new large-N specification. It passes the stability test but must still pass spatial-selection and gravitational-constraint tests. No normalization has been silently introduced into the existing model.

GR remains a consistency target. No Einstein limit, spin-two mode, gravitational constraint algebra or experimental prediction is claimed. The gravitational clock transfer remains closed at its earlier missing area-dressed spectral estimate. No paid compute, subagents, repository modifications or push; hyperfield-stages and main are untouched.
