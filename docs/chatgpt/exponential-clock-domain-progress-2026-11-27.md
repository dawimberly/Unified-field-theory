# Exponential-clock domain: a successful fixed-resolution construction

November 27, 2026. Continuation of the weighted-shear and edge audit.

**Result:** for a specified Gaussian-smeared chiral conformal-field benchmark, I constructed finite-clock approximants and proved recovery of the vacuum after removing an exponential cap. Under an explicit coupling-to-width condition, the vacuum also has a uniformly bounded form for a finite interval of translated, noncommuting clock generators. This proves a nonzero limiting form domain in that benchmark, not a dense domain for the full gravitational clock.

## 1. Primary input read before testing

**CITED:** Fewster–Ford–Roman, *Phys. Rev. D* **81** (2010), 121901, arXiv:1004.0179v2, https://arxiv.org/pdf/1004.0179, equations (14)–(24). Their conformal Ward-identity derivation gives the vacuum distribution of a Gaussian-smeared chiral stress tensor as a shifted Gamma law.

**CITED:** Fewster–Hollands, *Letters in Mathematical Physics* **109** (2019), 747–780, arXiv:1805.04281v2, https://arxiv.org/pdf/1805.04281, introduction equations (1.3)–(1.6) and the stated operator setting. This independently confirms the normalization and relation of the support edge to the sharp quantum lower bound.

Only the distribution and its normalization are imported below; the clock construction, domain consequences, asymptotic calculations and tests are derived conditionally from that input. No quantum-gravity identification is assumed.

## 2. Define the benchmark precisely

Let

\[
f_\tau(u)=\frac{e^{-(u/\tau)^2}}{\tau\sqrt\pi},\quad A_\tau=T(f_\tau),\quad
\alpha=\frac{c_{\rm CFT}}{24},\quad\beta=\pi\tau^2,\quad\sigma=\frac\alpha\beta.
\]

In the vacuum, the positive shifted generator Z_tau=A_tau+sigma I has Gamma distribution of shape alpha and rate beta:

\[
d\mu_Z(z)=\frac{\beta^\alpha}{\Gamma(\alpha)}z^{\alpha-1}e^{-\beta z}dz,\qquad z>0.
\]

Take c_CFT>0 and g>0. Define a dimensionless clock

\[
\mathcal T=\exp(gZ_\tau),\qquad q=\frac g\beta.
\]

Here g has units of length squared, so the exponent and q are dimensionless. A physical clock prefactor could be attached separately; none is inferred. The positive shift changes the generator and is part of this benchmark definition.

Gaussian smearing has tails outside any finite cone. It is not the paper's sharp partial-cone weight and is not a solution to the earlier sharp-edge obstruction.

## 3. Exact moment and domain thresholds

The elementary Gamma integral gives

\[
\langle\mathcal T^p\rangle_\Omega=(1-pq)^{-\alpha},\qquad pq<1,
\]

and diverges for pq>=1. Therefore:

| Property of the vacuum | Exact condition |
| --- | --- |
| Finite clock mean; vacuum in dom(T^(1/2)) | q<1 |
| Vacuum in dom(T); finite clock second moment | q<1/2 |
| Finite p-th clock moment | pq<1 |

A finite lower bound for A_tau does not imply any of these positive-exponential moment conditions. At q=1/2 the mean is finite but the second moment is already infinite.

The finite-mean condition is equivalently tau>sqrt(g/pi). This is a condition inside the assumed model, not a measured minimum time or a derived Planck scale. Its numerical value cannot be specified without a physical identification of g.

## 4. Explicit approximants even when the mean is infinite

Let x=beta Z_tau and let

\[
\eta_K=1_{[0,K]}(x)\Omega.
\]

These are unnormalized spectral truncations. Their exact norm error and clock-form bound are

\[
\|\Omega-\eta_K\|^2=\frac{\Gamma(\alpha,K)}{\Gamma(\alpha)},\qquad
\langle\eta_K,\mathcal T\eta_K\rangle\leq e^{qK}.
\]

For every fixed K, the second bound is finite independently of an additional exponential cap. The error tends to zero as K increases. This is the approximation condition sought in the first clock-domain audit, for this single specified operator. Normalizing eta_K also gives norm recovery, because its norm tends to one.

If T_C=exp(g min(Z_tau,C)) and R_C(L)=L(L+T_C)^(-1), monotone convergence and the spectral theorem yield

\[
R_C(L)\longrightarrow L(L+\mathcal T)^{-1},\qquad
L(L+\mathcal T)^{-1}\Omega\longrightarrow\Omega.
\]

There is no lost-support projection for this single exponential of an established self-adjoint operator. Its form domain is dense on the whole Hilbert space by spectral truncation. The Gamma input makes the recovery quantitative for the particular reference vacuum.

**Important distinction:** q>=1 makes the vacuum clock mean infinite, but does not stop the vacuum from lying in the closure of the clock form domain. This is a successful example of the distinction anticipated in the earlier audit, not a contradiction of the bare positive-shear obstruction. The operator prescription has changed.

## 5. Quantitative resolvent recovery

Define the bounded defect

\[
D_L=1-\langle\Omega,L(L+\mathcal T)^{-1}\Omega\rangle
=\frac1{\Gamma(\alpha)}\int_0^\infty x^{\alpha-1}e^{-x}
\frac{e^{qx}}{L+e^{qx}}dx.
\]

The variational argument also gives the constructive inequality

\[
D_L\leq\frac{\Gamma(\alpha,K)}{\Gamma(\alpha)}+\frac{e^{qK}}L.
\]

Choosing K=theta log(L)/q with 0<theta<1 makes both terms vanish. This proof works even for q>=1 and never uses a finite clock mean.

For sharper asymptotics, set r=1/q. The clock tail is

\[
\Pr(\mathcal T>y)=\frac{\Gamma(\alpha,r\log y)}{\Gamma(\alpha)}
\sim\frac{r^{\alpha-1}}{\Gamma(\alpha)}y^{-r}(\log y)^{\alpha-1}.
\]

The resulting three regimes are

\[
D_L\sim
\begin{cases}
(1-q)^{-\alpha}/L,&q<1,\\
(\log L)^\alpha/[\Gamma(\alpha+1)L],&q=1,\\
\displaystyle\frac{\pi r^\alpha}{\Gamma(\alpha)\sin(\pi r)}
L^{-r}(\log L)^{\alpha-1},&q>1.
\end{cases}
\]

For q<1 this follows by dominated convergence applied to L D_L. At q=1, the leading integral up to x≈log L is (log L)^alpha/[Gamma(alpha+1)L]. For q>1, substitute qx=log L+u; the leading remaining integral is integral exp(-ru) sigmoid(u) du=pi/sin(pi r), with 0<r<1. The integrable boundary at x=0 gives a smaller O(1/L) contribution in that last regime.

The squared norm error of the resolvent approximant is at most D_L. These rates are therefore useful convergence bounds, not merely statements that a limit exists.

### Numerical values, c_CFT=1

| q | Clock mean | D at L=10^4 | D at L=10^8 |
| ---: | --- | ---: | ---: |
| 0.5 | 1.029302237 | 1.02918685e-4 | 1.02930222e-8 |
| 1 | infinite | 1.12099586e-4 | 1.15470861e-8 |
| 2 | infinite | 2.74886251e-4 | 8.33700727e-7 |

The q=2 asymptotic is approached slowly: at L=10^8 the exact integral is about 1.0456 times its leading asymptotic. I do not treat an asymptotic expression as an exact finite-L answer.

Two independent quadratures agreed: integration against the Gamma density and integration against the clock survival function. This checks the bounded quantity directly without trying to numerically integrate a divergent clock mean.

## 6. A nonzero domain for a continuum of translated smearings

This step addresses more than one clock operator. Fix tau and define A_(tau,v) by translating the same Gaussian smearing through v in a finite interval I. Put Z_v=A_(tau,v)+sigma I, and consider the increasing capped forms

\[
Q_C[\psi]=\int_I\|e^{g\min(Z_v,C)/2}\psi\|^2dv.
\]

Translation invariance of the vacuum gives the same Gamma law for every v. If q<1, positivity and Tonelli's theorem give the uniform estimate

\[
Q_C[\Omega]\leq |I|(1-q)^{-\alpha}<\infty.
\]

Thus the vacuum belongs to the domain of the limiting integrated form, not merely its closure. The result does not require the translated generators to commute. With the form operator on its closed support and L in the units of the integrated clock, the exact variational inequality proves

\[
\|\Omega-L(L+\mathcal T_I)^{-1}\Omega\|^2
\leq \frac{|I|(1-q)^{-\alpha}}L.
\]

The capped forms are closed bounded forms at finite C; their increasing limit is closed, possibly with a proper support. The bound above proves that support is nonzero and contains the vacuum. It does **not** establish density on the full Hilbert space. It also does not justify transferring the q>=1 single-operator result to this noncommuting integral; that remains open.

This is the main positive construction in this batch: a reference state with a finite common clock form for a continuum of smearings, under a clearly stated condition.

## 7. Removing the resolution is still a separate obstruction

For any fixed R>1,

\[
\Pr_\Omega(\mathcal T\leq R)
=\frac{\gamma(\alpha,\beta\log R/g)}{\Gamma(\alpha)}.
\]

At fixed g>0, sending tau to zero sends beta to zero and this probability tends to zero. More precisely it is asymptotic to

\[
\frac{(\pi\tau^2\log R/g)^\alpha}{\Gamma(\alpha+1)}.
\]

The convergence can be slow when c_CFT=1 because 2alpha=1/12. This is why a moderate numerical range need not reveal the limiting loss of finite-clock probability.

For a fixed finite L, D_L tends to one as tau→0, whereas D_L tends to zero as L→infinity at every fixed tau>0. These two limits of vacuum expectations do not commute. This statement uses the exact distributions; it does not assert strong operator convergence of the family with changing tau.

Scaling g proportionally to tau^2 would hold q fixed. That would change the coupling prescription and is an additional model assumption, not a result or an adopted repair.

## 8. Nonlinear stress test: a positive product changes the tail requirement

A simple extension tests whether the successful mean bound is stable under adding an interaction. Let Z_1,Z_2 be independent positive Gamma-distributed smeared generators at the same beta. If the exponent is only g(Z_1+Z_2), their moments factorize and the threshold remains g<beta, with shape alpha_1+alpha_2. This independent-sector addition does not repair or worsen the threshold.

Now add a specified positive product term, with lambda>0 chosen with the units needed to make lambda Z_1 Z_2 dimensionless:

\[
\Xi=g(Z_1+Z_2)+\lambda Z_1Z_2,\qquad \mathcal T_{\rm nl}=e^\Xi.
\]

This is a stress-test operator on two commuting tensor factors, not the nonlinear gravitational generator. Because the joint density has only exponential tails in Z_1+Z_2, its positive product exponential has infinite vacuum expectation for every lambda>0. Restrict the expectation integral to the box Z_1,Z_2 in [R,R+1]. Its lower bound has logarithm

\[
\lambda R^2-2\beta R+O(\log R),
\]

which tends to positive infinity. A finite expectation could not exceed these arbitrarily large box contributions. Adding the nonnegative linear term only increases them.

Therefore the mean bound from the translated free model cannot simply be extended by assuming a small positive nonlinear coupling is harmless. A perturbation expansion of the product exponential also exposes the problem: the coefficient of lambda^n contains (alpha_1)_n(alpha_2)_n/(n! beta^(2n)), whose ratio grows linearly in n, so the positive series has zero radius of convergence. Here the integral proof, not a formal divergent series alone, establishes the infinite expectation.

The product is nevertheless a finite positive self-adjoint spectral function of two commuting self-adjoint generators. Its exponential has a dense form domain; joint spectral truncations still approximate the vacuum. Thus this stress test defeats the **finite-mean argument**, not the single-operator dense-domain construction. Its relevance is to the additional difficulty of integrating a family of nonlinear, generally noncommuting operators.

## 9. Decision and limits

| Question | Outcome |
| --- | --- |
| Can the shifted Gaussian clock have a finite vacuum form? | Yes: g<pi tau^2. |
| Can its vacuum be approximated even with infinite clock mean? | Yes for the single clock: explicit spectral truncations and resolvent rates. |
| Is the translated-family limiting form nonzero? | Yes under g<pi tau^2; the vacuum is in its domain. |
| Is that integrated form densely defined on the full space? | Not established. |
| Does the fixed-resolution construction survive tau→0 at fixed g? | Not with finite vacuum clock probabilities. |
| Does adding a positive product interaction preserve the free finite-mean bound? | No in the specified independent-sector stress test. |
| Is the paper's nonlinear clock domain now proved? | No. |

Remaining differences include compact cone support, the two nonlinear gravitational polarizations, constrained canonical coordinates, angular continuum, noncommuting area weights and boundary/contact identities. Gaussian tails also prevent treating this example as a finite-cone preparation. The fixed-resolution construction is a useful benchmark and a successful narrow branch, not a proposed completed unification.

## 10. Reproducibility

Only local CPU and SciPy/NumPy were used. The script passed 78 assertions: independent exponential-moment quadrature, bounded resolvent recovery, clipping inequalities, cap removal, and a second survival-function quadrature. Counts measure implementation checks; the displayed analytic arguments establish the limiting statements.

```python
"""Gaussian-smeared chiral CFT clock; independent quadratures and domain tests."""
import json
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma,gammaincc,gammaln,expit
alpha=1/24
checks=0
def integrate_gamma(func,a=alpha):
    low=quad(lambda x:np.exp(-x)*func(x),0,1,weight='alg',wvar=(a-1,0),epsabs=1e-12,epsrel=1e-10)[0]
    high=quad(lambda x:np.exp((a-1)*np.log(x)-x)*func(x),1,np.inf,epsabs=1e-12,epsrel=1e-10,limit=400)[0]
    return (low+high)/gamma(a)
def defect(q,L):return integrate_gamma(lambda x:expit(q*x-np.log(L)))
def asymptotic(q,L,a=alpha):
    r=1/q
    if r>1:return (1-q)**(-a)/L
    if abs(r-1)<1e-12:return np.log(L)**a/(gamma(a+1)*L)
    return r**(a-1)/gamma(a)*(np.pi*r/np.sin(np.pi*r))*L**(-r)*np.log(L)**(a-1)
# Reproduce exponential moments by a different quadrature with the decay combined analytically.
moments=[]
for q in [.1,.25,.5,.9]:
    decay=1-q
    low=quad(lambda x:np.exp(-decay*x),0,1,weight='alg',wvar=(alpha-1,0),epsabs=1e-12)[0]
    high=quad(lambda x:np.exp((alpha-1)*np.log(x)-decay*x),1,np.inf,epsabs=1e-12)[0]
    numeric=(low+high)/gamma(alpha)
    exact=(1-q)**(-alpha)
    assert abs(numeric-exact)<1e-9;checks+=1
    moments.append(dict(q=q,numeric=numeric,exact=exact))
# Resolvent defect, analytic threshold controls, and asymptotic comparisons.
rows=[]
for q in [.5,1.,2.]:
    previous=1.
    for L in [10.,1e2,1e4,1e6,1e8]:
        d=defect(q,L)
        assert 0<d<previous;checks+=1;previous=d
        if q<1:
            assert d<=(1-q)**(-alpha)/L+1e-12;checks+=1
        rows.append(dict(q=q,L=L,defect=d,asymptotic=asymptotic(q,L),ratio=d/asymptotic(q,L)))
# Spectral clipping error and a valid constructive variational bound.
clipping=[]
for q in [.5,1.,2.]:
    for K in [1.,4.,16.,64.]:
        # K denotes cutoff on x=beta Z. eta is unnormalized spectral truncation of vacuum.
        error2=gammaincc(alpha,K)
        # A simple spectral bound suffices and avoids a singular endpoint quadrature.
        for L in [100.,1e4]:
            bound=error2+np.exp(q*K)/L
            assert defect(q,L)<=bound+1e-11;checks+=1
        clipping.append(dict(q=q,K=K,error2=error2))
# Monotone exponential cap reproduces uncapped bounded resolvent, including infinite-mean regimes.
for q in [.5,1.,2.]:
    L=100.;last=0.
    for cap in [1.,4.,16.,64.]:
        d=integrate_gamma(lambda x:expit(q*min(x,cap)-np.log(L)))
        assert d>=last-1e-12 and d<=defect(q,L)+1e-11;checks+=1;last=d
    assert abs(last-defect(q,L))<1e-9;checks+=1
# Sharpening a Gaussian at fixed g=1: projection onto a finite clock reading loses its vacuum weight.
from scipy.special import gammainc
sharp=[]
for tau in [1.,.5,.25,.125,.0625,.03125]:
    beta=np.pi*tau*tau
    sharp.append(dict(tau=tau,finite_clock_probability=gammainc(alpha,beta*np.log(10))))
result=dict(alpha=alpha,moments=moments,resolvents=rows,clipping=clipping,sharp=sharp)

# Independent bounded-resolvent quadrature from the survival function, rather than density.
for q in [.5,1.,2.]:
    for L in [10.,1e2,1e4,1e6,1e8]:
        logL=np.log(L)
        def integrand(u):
            h=expit(u)
            return h*(1-h)*gammaincc(alpha,max(0.,logL+u)/q)
        alt=1/(L+1)+quad(integrand,-logL,max(80.,logL),epsabs=1e-13,epsrel=1e-10,limit=400)[0]
        assert abs(alt-defect(q,L))<max(1e-12,1e-7*defect(q,L));checks+=1
result['assertions']=checks
print(json.dumps(result,indent=2))

```
