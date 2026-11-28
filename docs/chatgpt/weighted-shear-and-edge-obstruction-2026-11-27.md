# Weighted shear, partial-cone clocks, and the sharp-edge obstruction

November 27, 2026. Continuation of the clock-domain and positive-shear audits.

**Bounded verdict:** the free-current vacuum obstruction extends beyond the full-period example to smooth nonconstant weights and to a smoothed partial-cone clock. A quantum energy inequality (QEI) bounds a vacuum-subtracted generator below, but the compensating shift diverges when a partial-cone edge is made sharp. This closes a specific free-field repair strategy. It does not establish an obstruction to the complete nonlinear gravitational construction.

## 1. Primary literature read before testing

**CITED:** Fewster–Hollands, *Reviews in Mathematical Physics* **17** (2005), 577–612, arXiv:math-ph/0412028v2, https://arxiv.org/pdf/math-ph/0412028. I read Theorem 4.1, its operator interpretation, the regularization argument in §4.1, and the sharp-edge discussion in §4.2.4. For the specified positive-energy chiral CFTs, smooth nonnegative weights have a sharp state-independent lower bound; sharp averages need not.

**CITED:** Fewster–Roman, *Phys. Rev. D* **67** (2003), 044003, https://arxiv.org/pdf/gr-qc/0209036, introduction and theorem setting in §II.A. Its four-dimensional scalar-field counterexample prevents assuming that a two-dimensional null-line QEI transfers unchanged to four dimensions. This is a warning about transfer of assumptions, not a result about quantized gravitational shear.

**Target:** Chandrasekaran, arXiv:2611.34924v1, (4.22)–(4.27), https://arxiv.org/pdf/2611.34924. The tests below replace its nonlinear constrained fields and area operators by a stated free-current model.

## 2. Smooth nonconstant weights: exact finite-mode construction

Retain the previous dimensionless periodic field,

\[
z_N(\theta)=\sum_{k=1}^N\frac{Q_k\cos k\theta+P_k\sin k\theta}{\sqrt{s k}},\qquad [Q_k,P_l]=i\delta_{kl}.
\]

For a nonnegative weight f, define

\[
X_{f,N}=\frac{\gamma}{\pi}\int_0^{2\pi}f(\theta)(\partial_\theta z_N)^2d\theta.
\]

This retains both conjugate quadratures. It is not a commuting random-field replacement.

If f>=f_min>0, positivity of the integrand immediately implies the form inequality

\[
X_{f,N}\geq f_{\min}X_{1,N}\geq f_{\min}\frac{\gamma N(N+1)}{2s}I.
\]

This is rigorous for the finite-mode quadratic forms and is uniform in the state. Therefore the unrenormalized exponential clock again loses every finite reading as N increases. No inference of operator monotonicity of exp is used: the final lower bound is scalar and the spectral theorem applies to each operator separately.

For f=1+a cos(m theta), |a|<1, its vacuum expectation is

\[
C_N=\langle0|X_{f,N}|0\rangle=\frac{\gamma N(N+1)}{2s},
\]

independent of a and m. Numerical trapezoidal integration is exact for these finite trigonometric polynomials, up to floating point error.

## 3. Exact renormalized floor from the conformal algebra

Normalize the continuum free-boson stress modes so that

\[
X_f^{\rm ren}=\frac{2\gamma}{s}E_f,\qquad E_f=L_0+\frac a2(L_m+L_{-m}).
\]

Here the central charge is c_CFT=1; it is distinct from a focusing cutoff. The following derivation also applies to positive-energy vacuum representations with central charge c_CFT.

The Virasoro commutator gives

\[
[L_m,L_{-m}]=2mL_0+\frac{c_{\rm CFT}}{12}m(m^2-1).
\]

Set d=c_CFT(m^2-1)/24 and

\[
K_0=(L_0+d)/m,\quad K_+=L_{-m}/m,\quad K_-=L_m/m.
\]

They satisfy [K_0,K_+]=K_+, [K_0,K_-]=-K_-, and [K_-,K_+]=2K_0. A unitary hyperbolic rotation of this positive-energy representation diagonalizes K_0+a(K_++K_-)/2. With r=sqrt(1-a^2),

\[
E_f\simeq rL_0+d(r-1),\qquad
\inf\operatorname{spec} E_f=-\frac{c_{\rm CFT}(m^2-1)}{24}(1-r).
\]

The vacuum transformed by this rotation attains the infimum in this strictly positive smooth-weight setting. In the benchmark normalization,

\[
\inf\operatorname{spec}X_f^{\rm ren}
=-\frac{\gamma c_{\rm CFT}(m^2-1)}{12s}(1-\sqrt{1-a^2}).
\]

**DERIVED:** positivity survives the special m=1 weights, but a generic higher harmonic produces a finite negative floor. Loss of positivity is therefore not necessarily loss of semiboundedness.

### Independent finite-mode verification

Write X=r_vec^T G r_vec for r_vec=(Q_1,...,Q_N,P_1,...,P_N). For G>0, the ground energy is the sum of its positive symplectic eigenvalues. I computed those eigenvalues using the Hermitian matrix i sqrt(G) J sqrt(G), then subtracted C_N. This is independent of the Virasoro derivation.

For s=100, gamma=1, c_CFT=1:

| a | m | N | Finite-mode renormalized floor | Exact continuum floor |
| ---: | ---: | ---: | ---: | ---: |
| 0.8 | 1 | 64 | approximately 0 | 0 |
| 0.8 | 2 | 8 | -0.000998961771 | -0.001 |
| 0.8 | 2 | 64 | -0.001000000000 | -0.001 |
| 0.8 | 3 | 64 | -0.002666666667 | -0.002666666667 |
| 0.5 | 5 | 64 | -0.002679491924 | -0.002679491924 |

The m=1 case is a useful independent control, rather than assuming every nonconstant smearing creates a negative floor. The calculation is known conformal-field mathematics applied as a consistency test, not a claim of new fundamental physics.

## 4. The quantum lower bound and an admissible shift

In the line normalization of Fewster–Hollands, let A_G=int G(u) T(u) du for a smooth, nonnegative compactly supported weight. Their bound is

\[
A_G\geq-B_G I,\qquad B_G=\frac{c_{\rm CFT}}{12\pi}\int |\partial_u\sqrt G|^2du.
\]

Thus A_G+B_G I is nonnegative. For one fixed smearing, self-adjointness makes exp[(A_G+B_G)/2] densely defined by spectral calculus. This fact does **not** prove a common dense exponential domain for a continuum of noncommuting smearings. The shift also changes the operator and must not be inserted silently into the gravitational clock.

## 5. Smooth approximations to the partial focusing integral

The classical partial integral has a weight proportional to u on [epsilon,v]. Both finite endpoints have a nonzero jump when epsilon>0. Choose delta<(v-epsilon)/2 and a fixed smooth ramp R(t) which is zero at t<=0, one at t>=1, and flat at both ends. Define r_delta(u) to rise by R over [epsilon,epsilon+delta], equal one on the plateau, and fall by the reflected ramp over [v-delta,v]. Put

\[
G_{v,\delta}(u)=u\,r_\delta(u)^2.
\]

This is a nonnegative C-infinity compactly supported weight; its square root is smooth because the support stays away from u=0 and the ramp is flat.

Direct differentiation gives

\[
|\partial_u\sqrt G|^2=u(r_\delta')^2+r_\delta r_\delta'+\frac{r_\delta^2}{4u}.
\]

The middle term integrates to zero. The two reflected edge terms cancel their first moments, leaving the exact identity

\[
\int|\partial_u\sqrt G|^2du
=\frac{(\epsilon+v)C_R}{\delta}+\frac14\int_\epsilon^v\frac{r_\delta(u)^2}{u}du,
\quad C_R=\int_0^1 R'(t)^2dt\geq1.
\]

Therefore

\[
B_{v,\delta}
=\frac{c_{\rm CFT}(\epsilon+v)C_R}{12\pi\delta}
+\frac{c_{\rm CFT}}{48\pi}\log(v/\epsilon)+o(1)
\]

as delta→0 at fixed epsilon,v. The logarithmic expression is the limit of the second term, not an exact finite-delta replacement.

**DERIVED:** the compensating QEI shift diverges as 1/delta. This cannot be removed by picking a smoother ramp of the same width: Cauchy–Schwarz gives C_R>=1. Because the source QEI is sharp for each of these smooth line weights, this is an actual descent of their spectral infima, not merely an increasingly loose bound. It closes the strategy of preserving positivity with a bounded scalar compensation while recovering the sharp edge in this free chiral model.

### Numerical smooth-edge check

I used R(t)=eta(t)/(eta(t)+eta(1-t)), eta(t)=exp(-1/t) for t>0 and zero otherwise. Numerical integration gives C_R=1.6382705813948928. For epsilon=0.2, v=1, c_CFT=1:

| delta | Required QEI shift B | delta times B |
| ---: | ---: | ---: |
| 0.1 | 0.530027382 | 0.053002738 |
| 0.05 | 1.052512420 | 0.052625621 |
| 0.025 | 2.096010124 | 0.052400253 |
| 0.0125 | 4.182203605 | 0.052277545 |
| 0.00625 | 8.354169822 | 0.052213561 |

A sine ramp supplies a separate piecewise-smooth integration control with C_R=pi^2/8. The main result and the table above use the C-infinity ramp, which meets the theorem's smoothness assumptions directly.

## 6. Extension to a smoothed partial-cone exponential clock

This step strengthens the previous whole-period obstruction, still within a specified free model.

Let j_Lambda be a real free chiral current with covariance

\[
\langle0|j_\Lambda(u)j_\Lambda(u')|0\rangle
=\frac1{4\pi}\int_0^\Lambda\omega e^{-i\omega(u-u')}d\omega.
\]

Then its coincident vacuum square is Lambda^2/(8pi). In this normalization T=:j^2: has c_CFT=1. For a positive constant g, define

\[
\Xi_\Lambda[G]=g\int G(u)j_\Lambda(u)^2du.
\]

The normal-ordered cutoff quadratic form is the compression of the full smeared stress form to the low-frequency Fock sector with high-frequency vacuum. Initially use smooth finite-particle vectors where these forms are defined; their form closures inherit the lower bound. The QEI therefore gives

\[
\Xi_\Lambda[G]\geq g\left[\frac{\Lambda^2}{8\pi}\int Gdu-B_G\right]I.
\]

This keeps the noncommuting current. It is not a Wigner-probability argument.

For v in [v_0,v_1], v_0>epsilon+2delta, the ramp weights above obey

\[
\int G_{v,\delta}du\geq I_{\min}
=\frac{(v_0-\delta)^2-(\epsilon+\delta)^2}{2}>0,
\]

\[
B_{v,\delta}\leq B_{\max}
=\frac1{12\pi}\left[\frac{(\epsilon+v_1)C_R}{\delta}
+\frac14\log(v_1/\epsilon)\right].
\]

Define the positive extended clock form by integrating exponential forms over this endpoint interval. Each scalar lower bound may be exponentiated spectrally, giving

\[
\mathcal T_\Lambda=\int_{v_0}^{v_1}e^{\Xi_\Lambda[G_{v,\delta}]}dv
\geq (v_1-v_0)\exp\left[g\left(\frac{\Lambda^2 I_{\min}}{8\pi}-B_{\max}\right)\right]I.
\]

The integral is understood on its form domain; if that domain is not dense, the inequality still holds for its finite-form vectors. The inequality does not assume common domain density to prove it. It excludes normalized trial vectors with uniformly bounded clock forms as Lambda increases, whether or not finite-cutoff density is separately established. A resolvent statement requires choosing the operator part on the closed support of the form, as in the earlier audit.

For g=1, epsilon=0.2, v_0=0.6, v_1=0.9, delta=0.025, I_min=0.14 and B_max=1.9220592047946288:

| Lambda | Lower bound for each Xi | Lower bound for the integrated clock |
| ---: | ---: | ---: |
| 16 | -0.496030915 | 0.182682845 |
| 32 | 3.782053956 | 13.1718391 |
| 64 | 20.8943934 | 3.55992646e8 |
| 128 | 89.3437514 | 1.89941325e38 |

The bare Xi is also nonnegative, so the first row's negative Xi lower bound is merely weaker than positivity. The table uses the stated QEI bound consistently. These parameters are dimensionless benchmark choices and carry no measured gravitational interpretation.

## 7. Decisions, limits, and the remaining bridge

| Route | Decision |
| --- | --- |
| Bare positive free shear, strictly positive smooth weights | Closed: state-independent growing floor. |
| Bare free-current clock with smoothed partial weights | Closed: the uniform lower bound above grows without limit. |
| Vacuum subtraction at one smooth weight | Semibounded and capable of a dense single-operator exponential domain. |
| Restoring positivity by a bounded QEI shift while making the partial edge sharp | Closed in this chiral model: the sharp lower floor tends to minus infinity. |
| Full gravitational ordered clock | Open: no proof or counterexample produced here. |

The smooth-weight construction still lacks the nonlinear second polarization, constrained canonical embedding, angular continuum, noncommuting area weights, and exact gravitational symmetry/contact terms. The free result must not be promoted to a theorem about those missing structures. A common domain for the full family remains an additional requirement even after choosing finite resolution.

A finite operational edge width is a possible *candidate assumption*, not a derived Planck cutoff and not adopted here as a new fundamental parameter. Another possible route is a genuinely different geometric composite-operator construction. Either would need to recover the required gravitational identities before being accepted into the emergence model.

No fundamental discovery is claimed: the known QEI and conformal algebra provide stronger diagnostics for our clock construction. The outstanding microscopic-emergence problem remains unchanged.

## 8. Reproducibility

Local CPU only. The script passed 71 assertions: 16 finite-mode symplectic ground calculations, exact vacuum and positivity checks, agreement with four continuum targets, two independent edge-ramp integrations, and seven uniform-family checks. The seven endpoint samples check the implementation; the displayed analytic inequalities, not the samples, establish uniformity in v. No nonlinear gravitational simulation was run.

```python
"""Free chiral-boson weighted-shear benchmark, not the nonlinear gravity clock."""
import json
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
checks=0
s=100.; gamma=1.
def ground(N,a,m):
    theta=2*np.pi*np.arange(8*N+4*m+1)/(8*N+4*m+1)
    k=np.arange(1,N+1,dtype=float)
    b=np.vstack((-np.sqrt(k)[:,None]*np.sin(k[:,None]*theta),np.sqrt(k)[:,None]*np.cos(k[:,None]*theta)))
    f=1+a*np.cos(m*theta)
    G=(2*gamma/s/len(theta))*(b*f)@b.T
    d,V=eigh(G)
    assert d.min()>0
    S=(V*np.sqrt(d))@V.T
    J=np.block([[np.zeros((N,N)),np.eye(N)],[-np.eye(N),np.zeros((N,N))]])
    eig=eigh(1j*S@J@S,eigvals_only=True)
    floor=float(np.sum(eig[N:])); vac=float(np.trace(G)/2)
    return floor,vac
rows=[]
for a,m in [(.8,1),(.8,2),(.8,3),(.5,5)]:
    target=-gamma*(m*m-1)*(1-np.sqrt(1-a*a))/(12*s)
    for N in [8,16,32,64]:
        bare,vac=ground(N,a,m); ren=bare-vac
        assert abs(vac-gamma*N*(N+1)/(2*s))<1e-10; checks+=1
        assert bare>=(1-abs(a))*gamma*N*(N+1)/(2*s)-1e-9; checks+=1
        assert ren>=target-1e-9; checks+=1
        rows.append(dict(a=a,m=m,N=N,bare_min=bare,ren_min=ren,continuum_target=target))
    assert abs(rows[-1]['ren_min']-target)<1e-7; checks+=1
# Exact smooth-edge cost: G=u*r_delta^2 on [eps,v]. The ramps are sine, plateau one.
eps=.2; v=1.
ramps=[]
for delta in [.1,.05,.025,.0125,.00625]:
    def r(u):
        if u<eps+delta: return np.sin(np.pi*(u-eps)/(2*delta))
        if u>v-delta: return np.sin(np.pi*(v-u)/(2*delta))
        return 1.
    def rp(u):
        if u<eps+delta: return np.pi/(2*delta)*np.cos(np.pi*(u-eps)/(2*delta))
        if u>v-delta: return -np.pi/(2*delta)*np.cos(np.pi*(v-u)/(2*delta))
        return 0.
    pieces=[(eps,eps+delta),(eps+delta,v-delta),(v-delta,v)]
    direct=sum(quad(lambda u:(r(u)/(2*np.sqrt(u))+np.sqrt(u)*rp(u))**2,l,h,epsabs=1e-10)[0] for l,h in pieces)
    rest=sum(quad(lambda u:r(u)**2/(4*u),l,h,epsabs=1e-10)[0] for l,h in pieces)
    leading=np.pi**2*(eps+v)/(8*delta)
    assert abs(direct-leading-rest)<1e-9; checks+=1
    qei=direct/(12*np.pi)
    ramps.append(dict(delta=delta,root_weight_gradient=direct,QEI_shift_c1=qei,delta_times_shift=delta*qei))
# Strict smooth ramps can be used instead; the sine ramps are W^{1,2} benchmarks.
print(json.dumps(dict(weighted=rows,edges=ramps,assertions=checks),indent=2))
from scipy.special import expit
def smooth_r(t):
    if t<=0: return 0.
    if t>=1: return 1.
    return float(expit(-1/t+1/(1-t)))
def smooth_rp(t):
    if t<=0 or t>=1: return 0.
    r=smooth_r(t)
    return r*(1-r)*(1/t**2+1/(1-t)**2)
C=quad(lambda t:smooth_rp(t)**2,0,1,epsabs=1e-11)[0]
assert C>=1.; checks+=1
smooth=[]
for delta in [.1,.05,.025,.0125,.00625]:
    def rr(u):
        if u<eps+delta:return smooth_r((u-eps)/delta)
        if u>v-delta:return smooth_r((v-u)/delta)
        return 1.
    def rrp(u):
        if u<eps+delta:return smooth_rp((u-eps)/delta)/delta
        if u>v-delta:return -smooth_rp((v-u)/delta)/delta
        return 0.
    pieces=[(eps,eps+delta),(eps+delta,v-delta),(v-delta,v)]
    direct=sum(quad(lambda u:(rr(u)/(2*np.sqrt(u))+np.sqrt(u)*rrp(u))**2,l,h,epsabs=1e-10)[0] for l,h in pieces)
    rest=sum(quad(lambda u:rr(u)**2/(4*u),l,h,epsabs=1e-10)[0] for l,h in pieces)
    assert abs(direct-(eps+v)*C/delta-rest)<1e-8; checks+=1
    smooth.append(dict(delta=delta,QEI_shift_c1=direct/(12*np.pi),delta_times_shift=delta*direct/(12*np.pi)))
print('SMOOTH',json.dumps(dict(C=C,edges=smooth,assertions=checks),indent=2))
# Rigorous uniform QEI-based scalar floor for a smoothed partial-cone free-current clock.
eps=.2; vlo=.6; vhi=.9; delta=.025
Imin=((vlo-delta)**2-(eps+delta)**2)/2
Bmax=((eps+vhi)*C/delta+.25*np.log(vhi/eps))/(12*np.pi)
assert Imin>0;checks+=1
for endpoint in np.linspace(vlo,vhi,7):
    def rw(u):
        if u<eps+delta:return smooth_r((u-eps)/delta)
        if u>endpoint-delta:return smooth_r((endpoint-u)/delta)
        return 1.
    parts=[(eps,eps+delta),(eps+delta,endpoint-delta),(endpoint-delta,endpoint)]
    Iw=sum(quad(lambda u:u*rw(u)**2,l,h)[0] for l,h in parts)
    rest=sum(quad(lambda u:rw(u)**2/(4*u),l,h)[0] for l,h in parts)
    Bw=((eps+endpoint)*C/delta+rest)/(12*np.pi)
    assert Iw>=Imin-1e-12 and Bw<=Bmax+1e-12;checks+=1
print('PARTIAL-CLOCK',json.dumps(dict(Imin=Imin,Bmax=Bmax,table=[dict(Lambda=cutoff,Xi_lower=cutoff**2*Imin/(8*np.pi)-Bmax,clock_lower=(vhi-vlo)*np.exp(cutoff**2*Imin/(8*np.pi)-Bmax)) for cutoff in [16,32,64,128]],assertions=checks),indent=2))

```
