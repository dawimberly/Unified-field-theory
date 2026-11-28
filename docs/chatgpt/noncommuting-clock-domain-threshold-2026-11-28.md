# Noncommuting exponential clocks: exact common-domain thresholds

November 28, 2026. Continuation of exponential-clock-domain-progress-2026-11-27.md.

**Result:** I established a dense common form domain for a continuously rotated exponential-quadrature clock below an exact threshold. At and above threshold, its limiting form domain is {0}. A separate uncertainty-principle argument gives an exact threshold for a pair of conjugate clocks. These are specified oscillator benchmarks, not the nonlinear gravitational operators.

## 1. Primary source and conventions

**CITED:** M. Cowling, L. Escauriaza, C. E. Kenig, G. Ponce and L. Vega, *The Hardy uncertainty principle revisited*, *Indiana University Mathematics Journal* **59** (2010), 2007–2026, arXiv:1005.1543, https://arxiv.org/pdf/1005.1543. Before testing I read the introductory statements, Theorem 1 and its Fourier/Schrodinger normalization and proof outline. The weighted L2 theorem includes the critical endpoint, where the only admissible function is zero. The pointwise version has a different endpoint and must not be substituted.

Use the unitary Fourier transform with kernel exp(-ipx)/sqrt(2pi), Q=x, P=-i d/dx and [Q,P]=i. All oscillator parameters below are dimensionless. I use the theorem for weighted L2 norms, not merely for position and momentum variances.

## 2. Two individually dense exponential clocks can have no common form vectors

Define positive self-adjoint operators

\[
T_Q=e^{aQ^2},\qquad T_P=e^{bP^2},\qquad a,b>0.
\]

Each has a dense form domain by its own spectral calculus. The sum of their positive forms is finite exactly when

\[
e^{a x^2/2}\psi(x)\in L^2,\qquad e^{b p^2/2}\widehat\psi(p)\in L^2.
\]

Applying the cited weighted L2 uncertainty theorem with Gaussian exponents a/2 and b/2 gives

\[
ab\geq1\quad\Longrightarrow\quad
\operatorname{dom}(T_Q^{1/2})\cap\operatorname{dom}(T_P^{1/2})=\{0\}.
\]

For complex wavefunctions the same conclusion follows by applying the real result to real and imaginary parts; Gaussian-weighted Fourier integrability is preserved under reflection and conjugation.

This is stronger than an infinite vacuum mean. It rules out *every* nonzero finite-form vector for the pair at that threshold. No assertion that individual self-adjointness supplies a common dense domain is valid in general.

## 3. Constructive success below threshold

If ab<1, choose r satisfying a<r<1/b. Every polynomial times exp(-r x^2/2) lies in both form domains: its coordinate probability decays as exp(-r x^2), and its Fourier probability as exp(-p^2/r), with polynomial prefactors. The scaled Hermite functions of that width span a dense subspace of L2. Therefore the common form domain is dense.

For the normalized Gaussian psi_r=(r/pi)^(1/4) exp(-r x^2/2),

\[
\langle T_Q\rangle_{\psi_r}=(1-a/r)^{-1/2},\qquad
\langle T_P\rangle_{\psi_r}=(1-br)^{-1/2}.
\]

The balanced choice r=sqrt(a/b) works precisely when ab<1. This constructs a dense subset of the common form domain; it does not assert graph-norm core properties for the pair without a further argument.

Restoring [Q,P]=i hbar_eff changes the threshold to ab hbar_eff^2=1 with consistently dimensioned a,b. This is a reformulation of the known uncertainty theorem, not a new Planck-scale law.

### Different phase separation

Let Q_theta=Q cos(theta)+P sin(theta). For sin(theta) nonzero, a metaplectic shear converts the pair Q,Q_theta into Q,sin(theta)P. Consequently

\[
\operatorname{dom}(e^{aQ^2/2})\cap\operatorname{dom}(e^{bQ_\theta^2/2})
\text{ is dense iff }ab\sin^2\theta<1,
\]

and is {0} if ab sin^2(theta)>=1. At sin(theta)=0 the two generators are functions of Q and have a dense common domain at every finite a,b.

This shows explicitly how noncommutativity and relative phase matter. It is not enough to inspect the tail distribution of one operator in isolation.

## 4. A continuum of clocks: exact rotation-average construction

Let N_op be oscillator number and U_theta=exp(i theta N_op). Up to an immaterial sign of theta, Q_theta=U_theta Q U_theta^*. For a>0 and finite spectral cap C, define

\[
T_{a,C}=\frac1{2\pi}\int_0^{2\pi}
U_\theta e^{a\min(Q^2,C)}U_\theta^*d\theta.
\]

Each T_(a,C) is bounded and positive, and its forms increase as C grows. The phase average removes all off-diagonal number-state matrix elements, so

\[
T_{a,C}=\sum_{n=0}^\infty t_{n,C}(a)|n\rangle\langle n|,
\quad t_{n,C}(a)=\int_{\mathbb R}e^{a\min(x^2,C)}|\phi_n(x)|^2dx.
\]

This exact averaging identity is essential: a bad pair at two isolated angles would not by itself prove that a Lebesgue integral over all angles diverges.

### Below threshold: explicit dense common form domain

For 0<a<1,

\[
t_n(a)=\lim_{C\to\infty}t_{n,C}(a)
=\frac1{\sqrt\pi\,2^n n!}\int H_n(x)^2e^{-(1-a)x^2}dx<\infty.
\]

The limiting form and operator are diagonal:

\[
Q_a[\psi]=\sum_n t_n(a)|\psi_n|^2,\qquad
\operatorname{dom}Q_a=\{\psi:\sum_n t_n(a)|\psi_n|^2<\infty\}.
\]

Finite Hermite sums belong to this domain, hence it is dense. Number cutoffs also prove that they are a form core and an operator core for this diagonal operator. This is an explicit successful construction for a whole noncommuting continuum, not just a proof that the vacuum is admitted.

### At and above threshold: actual domain collapse

If a>=1, the integral for every t_n(a) diverges. At a=1 it is an integral of H_n(x)^2 without decay; at a>1 it grows exponentially. For any nonzero psi, at least one number coefficient is nonzero. Monotone convergence of the positive diagonal sums therefore gives

\[
\lim_{C\to\infty}\langle\psi,T_{a,C}\psi\rangle=\infty.
\]

Thus the limiting form has domain {0}, not merely a nondense proper subspace. Its resolvents tend strongly to zero. One direct proof is to note that every diagonal factor L/(L+t_(n,C)) tends to zero and is bounded by one, then apply dominated convergence to the squared norm sum.

For each *individual* theta the uncapped exponential still has a dense form domain. The domain loss occurs when the clocks are required together.

## 5. Independent formula for the finite eigenvalues

Integrating Mehler's generating function gives

\[
\sum_{n=0}^\infty t_n(a)z^n
=\frac1{\sqrt{(1-z)[(1-a)-(1+a)z]}}.
\]

With c_a=(1+a)/(1-a), its coefficients are

\[
t_n(a)=\frac1{\sqrt{1-a}}\sum_{k=0}^n
\frac{\binom{2k}{k}\binom{2(n-k)}{n-k}}{4^n}c_a^k.
\]

For fixed 0<a<1, the nearest generating-function singularity gives

\[
t_n(a)\sim\frac{c_a^{n+1/2}}{\sqrt{2\pi a n}}.
\]

This shows that even a dense clock domain can impose a substantial high-occupation tail requirement. It should not be described as containing every finite-energy vector. At a=0 the operator is the identity and the displayed a>0 asymptotic is inapplicable.

### Numerical threshold check

Hermite integration and the independent generating-function coefficients agreed for n=0,...,6 at a=0.1,0.5,0.9. Near threshold:

| a | Vacuum eigenvalue t_0 | t_4 |
| ---: | ---: | ---: |
| 0.5 | 1.414213562 | 40.12830983 |
| 0.9 | 3.162277660 | 116246.5126 |
| 0.99 | 10 | 4.300523504e9 |
| 0.999 | 31.62277660 | 1.381126428e14 |

At the critical point, coordinate-cut integrals grow without limit. Those finite-window checks support the polynomial divergence mechanism; the analytic integrals establish divergence, not a finite matrix calculation.

## 6. What is now closed, and what remains open

| Question | Bounded answer |
| --- | --- |
| Does a dense domain for each exponential guarantee a common dense domain? | No: the conjugate pair and rotation family are explicit counterexamples. |
| Can the noncommuting continuum have a dense domain? | Yes: the Hermite construction above for 0<a<1. |
| Does the endpoint merely exclude a Gaussian vacuum? | No in this rotation model: it excludes every nonzero vector. |
| Can a finite-dimensional truncation decide this issue? | No: all finite matrices are bounded and conceal the domain distinction. |
| Does this settle the nonlinear gravitational clock? | No: no mapping of its exact operators to these threshold models has been established. |

The earlier fixed-resolution result was not sufficient by itself to solve the common-domain problem. This batch supplies both a rigorous success case and a rigorous failure case with an exact boundary between them. The next transfer question is whether the gravitational shear/area algebra admits a controlled canonical reduction to a compatible family. That requires its actual operator coefficients and reduced commutators, not a chosen phase-space analogy.

In particular, one must not infer domain loss for exp of the full shear simply because one model component has a bad exponential. Operator exponentials are not generally monotone under noncommuting form inequalities. Nor does finite clock resolution automatically place the full construction below an oscillator threshold.

No microscopic emergence mechanism, new uncertainty principle, or disproof of the source paper is claimed.

## 7. Reproducibility

Local CPU only. The script passed 39 targeted assertions: independent coordinate/Fourier Gaussian integrals, 21 Hermite-integral/coefficient comparisons, a capped phase-average identity critical-window growth controls and three high-occupation asymptotic comparisons. These calculations test the implementation; the cited weighted L2 theorem and explicit diagonal-form derivation establish the exact common-domain claims.

```python
"""Exact oscillator clock-domain benchmarks. Not a discretization of gravity."""
import json, math
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_hermite, roots_hermite
from scipy.linalg import eigh
checks=0
# Pair of conjugate clocks: explicit squeezed-Gaussian construction below threshold.
pairs=[]
for a,b in [(.2,.3),(.8,.8),(2.,.2),(.5,1.9)]:
    r=np.sqrt(a/b)  # balances a/r and b*r below one
    A=quad(lambda x:np.sqrt(r/np.pi)*np.exp(-(r-a)*x*x),-np.inf,np.inf)[0]
    B=quad(lambda p:1/np.sqrt(np.pi*r)*np.exp(-(1/r-b)*p*p),-np.inf,np.inf)[0]
    assert abs(A-(1-a/r)**(-.5))<1e-10;checks+=1
    assert abs(B-(1-b*r)**(-.5))<1e-10;checks+=1
    pairs.append(dict(a=a,b=b,r=r,Q_clock=A,P_clock=B))
# Rotation average: independent Hermite integral and generating-function coefficient.
def coefficient(n,a):
    c=(1+a)/(1-a)
    return sum(math.comb(2*k,k)*math.comb(2*(n-k),n-k)*c**k/4.**n for k in range(n+1))/np.sqrt(1-a)
rows=[]
for a in [.1,.5,.9]:
    for n in range(7):
        norm=np.sqrt(np.pi)*2.**n*math.factorial(n)
        val=quad(lambda x:eval_hermite(n,x)**2*np.exp(-(1-a)*x*x)/norm,-np.inf,np.inf,epsabs=1e-9)[0]
        target=coefficient(n,a)
        assert abs(val-target)<1e-8*target;checks+=1
        rows.append(dict(a=a,n=n,value=val))
# Independent phase-twirl check: integrate finite capped multiplication matrices, then rotate.
D=5; nodes,weights=roots_hermite(160)
H=np.array([eval_hermite(n,nodes)/np.sqrt(2.**n*math.factorial(n)) for n in range(D)])
a=.5;cap=8.
M=(H*(weights*np.exp(a*np.minimum(nodes*nodes,cap))))@H.T/np.sqrt(np.pi)
phase=np.exp(2j*np.pi*np.arange(D)/D)
ave=np.zeros((D,D),complex)
for t in 2*np.pi*np.arange(2*D+1)/(2*D+1):
    u=np.exp(1j*t*np.arange(D));ave+=u[:,None]*M*u.conj()[None,:]/(2*D+1)
assert np.max(np.abs(ave-np.diag(np.diag(M))))<1e-10;checks+=1
# At a=1 the truncated coordinate integral diverges; no finite matrix claims a limit.
critical=[]
for n in [0,1,2]:
    vals=[]
    for R in [2.,4.,8.]:
        val=quad(lambda x:eval_hermite(n,x)**2/(np.sqrt(np.pi)*2.**n*math.factorial(n)),-R,R)[0]
        vals.append(val)
    assert vals[0]<vals[1]<vals[2];checks+=1
    assert abs(vals[-1]/vals[-2]-2**(2*n+1))<.3*2**(2*n+1);checks+=1
    critical.append(dict(n=n,cut_integrals=vals))
# Near-threshold growth of the vacuum form and a high excited state.
threshold=[]
for a in [.5,.9,.99,.999]:
    threshold.append(dict(a=a,vacuum=coefficient(0,a),n4=coefficient(4,a)))
for a in [.1,.5,.9]:
    n=80;c=(1+a)/(1-a)
    asym=c**(n+.5)/np.sqrt(2*np.pi*a*n)
    assert abs(coefficient(n,a)/asym-1)<.03;checks+=1
print(json.dumps(dict(pairs=pairs,rotation_eigenvalues=rows,critical=critical,threshold=threshold,assertions=checks),indent=2))

```
