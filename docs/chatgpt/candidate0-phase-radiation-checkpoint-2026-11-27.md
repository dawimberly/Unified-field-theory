# Candidate 0: phase waves around a retained texture

2026-11-27. Continuation of `candidate0-derived-release-channel-2026-11-27.md`. DERIVED statements are conditional on the stated action, background and approximation. No observed particle, gravitational signal or complete soliton lifetime is calculated.

## Result

The phase sector of the archived Candidate 0 action supplies a controlled wave-propagation calculation without destroying topology. Around any prescribed smooth positive static amplitude profile, its linear fluctuation operator factorizes into a nonnegative quadratic form. Around short-range spherical profiles, the zero-energy s-wave scattering length is exactly zero; the leading scattering cross section is proportional to frequency to the fourth power. Independent radial integrations verify both the monopole and dipole coefficients.

This establishes phase-sector stability for a frozen coefficient and finite-wavelength scattering. It does not establish that the prescribed profile is a stationary solution, that the full knot is stable, or that an excited knot emits these waves at a particular rate.

## Inputs and primary literature

The relevant source is the existing term $-\rho^2(\partial\theta)^2/2$ in [candidate-action.md](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/chatgpt/candidate-action.md), with the independent unit-vector field and the same action otherwise retained. The [smooth-Hopf checkpoint](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/chatgpt/smooth-hopf-followup.md) remains nonstationary in omitted orientation directions. The repository status document confirms that this study is separate from its CEV/composite-metric gravity work. No prior pole or field-stability scans were repeated.

Read before the new scattering checks:

- Ian Low, *Adler's Zero and Effective Lagrangians for Nonlinearly Realized Symmetry*, Physical Review D 91, 105017 (2015), [full manuscript](https://arxiv.org/pdf/1412.2145), [DOI](https://doi.org/10.1103/PhysRevD.91.105017). Section I explains derivative couplings associated with a shift symmetry. Bibliographic DOI is the publication associated with arXiv:1412.2145; the arXiv text inspected was v3.
- Kampf, Novotny, Shifman and Trnka, *New Soft Theorems for Goldstone Boson Amplitudes*, Physical Review Letters 124, 111601 (2020), [full manuscript](https://arxiv.org/pdf/1910.04766), [DOI](https://doi.org/10.1103/PhysRevLett.124.111601). The authors explicitly discuss assumptions behind soft-zero statements and exceptions. We therefore derive the fixed-background scattering result from its PDE instead of applying a generic vacuum soft theorem without checking its assumptions.

These sources supply context, not a claim that our phase-shift coefficients or illustrative profile are experimental results.

## 1. ASSUMED scope of the background

Take a smooth static rho(x)>0 tending to v>0, bounded away from zero, and background theta constant. Allow arbitrary background orientation n(x). Expand only theta. There are no mixed quadratic terms with rho or n at constant theta. A static profile that is not stationary must be treated as externally held for this diagnostic; freezing it does not turn it into a solution of the full equations.

The canonical perturbation at infinity is proportional to v*delta_theta. Since overall v drops out of the linear wave equation, numerical examples use v=1. Topology is not changed or numerically evaluated by this calculation.

## 2. DERIVED exact phase equation and field transformation

The phase equation is

$$
\partial_\mu(\rho^2\partial^\mu\vartheta)=0,
\quad \ddot\vartheta=\rho^{-2}\nabla\cdot(\rho^2\nabla\vartheta).
$$

Set $\psi=\rho\vartheta$ for static rho. Then

$$
\ddot\psi+H\psi=0,\qquad
H=-\nabla^2+U,\quad U=\frac{\nabla^2\rho}{\rho}.
$$

This is an exact linear transformation, not a slowly varying approximation. It exposes a scattering potential even though the local characteristic wave speed remains c.

## 3. DERIVED positivity and the zero solution

For smooth compactly supported fluctuations, or suitable vanishing surface terms,

$$
H=A^\dagger A,\quad A=\nabla-\nabla\ln\rho,
$$

$$
\int d^3x\,[|\nabla\psi|^2+U|\psi|^2]
=\int d^3x\,|\nabla\psi-\psi\nabla\ln\rho|^2\ge0.
$$

Thus there are no negative eigenvalues producing exponentially growing linear phase modes in this frozen sector. The exact zero-energy solution is psi=rho, equivalent to constant theta. It is not square-integrable when rho tends to nonzero v, so it is not a normalizable localized zero-frequency particle. Positivity does not exclude temporary resonant scattering or establish stability of orientation/amplitude modes.

## 4. DERIVED zero s-wave scattering length

For spherical rho(r), the regular zero-energy radial solution is $u_0(r)=r\rho(r)/v$. If rho/v approaches 1 faster than 1/r, its asymptotic form has no constant intercept: $u_0\sim r$, hence the s-wave scattering length is zero.

The falloff assumption matters. A genuine 1/r tail changes the intercept. A singular zero of rho invalidates the transformation and this proof's uniform-positivity assumptions. The result is not extrapolated to such backgrounds.

## 5. DERIVED first nonzero phase shifts

Define $a(r)=[\rho(r)/v]^2$. Expanding the regular s-wave theta=1+k^2*eta+... gives

$$
(r^2a\eta')'=-r^2a.
$$

For a rapidly localized profile define the convergent moment

$$
C_0=\int_0^\infty dr\,r^2[a(r)-1].
$$

Outside the profile eta=-r^2/6+C0/r+constant. Matching to a free outgoing/incoming partial wave yields

$$
\delta_0(k)=C_0k^3+O(k^5).
$$

For the dipole, solve the independent static equation

$$
(r^2a\vartheta_1')'-2a\vartheta_1=0,
\quad\vartheta_1\sim A_1r+B_1/r^2\text{ at infinity}.
$$

Then $C_1=B_1/(3A_1)$ and $\delta_1=C_1k^3+O(k^5)$. With regular short-range coefficients, higher partial waves enter at higher powers. The elastic cross section is

$$
\sigma(k)=\frac{4\pi}{k^2}\sum_l(2l+1)\sin^2\delta_l
=4\pi k^4(C_0^2+3C_1^2)+O(k^6).
$$

This includes both leading channels. Keeping only the s-wave would miss a dipole contribution of the same low-frequency order. Differential scattering is proportional to $k^4|C_0+3C_1\cos\Theta|^2$ at leading order; Theta is the scattering angle, not an assumed particle-unlocking angle.

## 6. ASSUMED illustrative profile and numerical results

Use $\rho/v=\exp[-b\exp(-r^2/R^2)]$, from the same broad smooth positive Gaussian class used in the archive. No fit to a Hopf solution or observation is implied. Its finite-radius moment calculations test the preceding PDE statements, not full knot dynamics.

In units R=1,

$$
U=(6b-4br^2)e^{-r^2}+4b^2r^2e^{-2r^2}.
$$

| b | C0/R^3 | C1/R^3 | Predicted sigma/[R^2(kR)^4] as kR -> 0 | Numerical low-frequency exponent |
|---:|---:|---:|---:|---:|
| 0.1 | -0.08559952 | 0.02918858 | 0.12419593 | 3.99724 |
| 0.3 | -0.24046324 | 0.08539110 | 1.00150821 | 3.99695 |
| 0.6 | -0.43942403 | 0.16408870 | 3.44153659 | 3.99659 |

The exponent comes from kR=0.02 and 0.04, not an extrapolation fit with adjustable power. At kR=0.02 the directly integrated delta0/k^3 and delta1/k^3 agree with independent zero-energy predictions within 0.1%. Corrections at larger k are expected. At b=0.3, changing tolerance from 2e-11 to 2e-12 and moving the match radius from 8R to 10R changed delta0(kR=0.04) by only 2.24e-15. Independent quadratic-form integrals agreed within numerical precision.

No physical value of R, photon identification, experimental frequency or measured cross section has been assigned.

## 7. DERIVED what is and is not emitted

The exact full classical theta equation is homogeneous even when rho(t,x) changes. Exactly constant theta with zero initial phase velocity remains a solution: amplitude or orientation motion does not create a nonzero classical phase mean field from those initial conditions while the evolution stays regular. An initial phase disturbance can propagate and scatter.

This does not contradict the previous quantum sigma -> two phase-wave decay. That process creates fluctuations with a zero one-point phase expectation; a vanishing classical mean is not an absence of quantum pair production.

A fully stationary classical knot emits no radiation without perturbation. Excited amplitude/orientation configurations may radiate while preserving Hopf charge. Determining their rates still needs a stationary solution, the correct kinetic operator and its coupling to outgoing channels. This scattering diagnostic does not supply those missing mode profiles.

## 8. Implications for the unification goal

The action gives derivative-coupled wave behavior and short-wavelength scattering from amplitude gradients, not an automatic universal gravitational metric. Its phase-wave principal operator retains the conformal-flat characteristics already recorded in the candidate audit. The long-wavelength cross section also vanishes rather than supplying a new universal static force.

Closed within this calculation: a negative-energy linear phase mode as the source of spontaneous phase growth on a smooth positive frozen profile; a nonzero s-wave scattering length for the specified short-range spherical class; and classical phase radiation generated solely by changing rho from exactly constant-phase initial data.

Open: nonlinear orientation radiation, soliton resonances, quantum radiation, nonconstant-phase backgrounds and the separate composite-metric gravity branches. None was replaced by a new model. The next prerequisite for a soliton linewidth remains actual stationarity, not a frequency scan or a positive finite-parameter Hessian.

## Reproduction

Python, NumPy, SymPy and SciPy. The block below reproduces the phase shifts, zero-energy coefficients and low-frequency exponent. The factorization and mean-field statements are analytical; their numerical controls are reported above. No paid compute or external messages; no repository mutation.

```python
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.special import spherical_jn as j,spherical_yn as y

def radial(b,k,l,rtol=2e-11,stop=8.):
    r0=1e-5
    c=-(k*k+4*l*b)/(2*l+3)
    # theta_l=r^l*f(r), regular at the origin
    def rhs(r,z):
        gp=2*b*r*np.exp(-r*r)
        return [z[1],-(2*(l+1)/r+2*gp)*z[1]-(k*k+2*l*gp/r)*z[0]]
    sol=solve_ivp(rhs,(r0,stop),[1+c*r0*r0/2,c*r0],
                  method='DOP853',rtol=rtol,atol=rtol*1e-3)
    assert sol.success
    f,fp=sol.y[:,-1];r=stop
    theta=r**l*f
    dtheta=(l*r**(l-1)*f if l else 0)+r**l*fp
    if k==0:
        A=(dtheta+2*theta/r)/3
        B=r*r*(theta-A*r)
        return B/(3*A)
    u=r*theta;up=theta+r*dtheta;x=k*r
    F=r*j(l,x);G=r*y(l,x)
    Fp=j(l,x)+x*j(l,x,True);Gp=y(l,x)+x*y(l,x,True)
    return np.arctan((u*Fp-up*F)/(u*Gp-up*G))

for b in [.1,.3,.6]:
    C0=quad(lambda r:r*r*np.expm1(-2*b*np.exp(-r*r)),0,10,epsabs=1e-13)[0]
    C1=radial(b,0.,1)
    predicted=4*np.pi*(C0*C0+3*C1*C1)
    cross=[]
    for k in [.02,.04,.08,.16]:
        delta=np.array([radial(b,k,l) for l in range(4)])
        value=4*np.pi/k**2*np.sum((2*np.arange(4)+1)*np.sin(delta)**2)
        cross.append(value)
        print(b,k,delta[0]/k**3,delta[1]/k**3,value/k**4)
    assert abs(radial(b,.02,0)/.02**3/C0-1)<.001
    assert abs(radial(b,.02,1)/.02**3/C1-1)<.001
    exponent=np.log(cross[1]/cross[0])/np.log(2)
    assert abs(exponent-4)<.01
    print('zero-energy coefficients and limiting cross section',b,C0,C1,predicted,exponent)
values=[radial(.3,.04,0,t,L) for t,L in [(2e-11,8.),(2e-12,8.),(2e-12,10.)]]
assert max(values)-min(values)<1e-11
```
