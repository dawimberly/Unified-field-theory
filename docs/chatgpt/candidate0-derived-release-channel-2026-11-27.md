# Candidate 0: a release channel derived from the field action

2026-11-27. Continuation of the X17/current-and-release checkpoint. This calculation uses the explicitly specified **archived Candidate 0 action**, not an assertion that it is the only or latest candidate in the wider program. Natural units hbar=c=1 unless restored.

## Result

**DERIVED:** Candidate 0 has a calculable finite-lifetime amplitude excitation. At leading weak-coupling order it decays into pairs of the model's three massless modes, with

$$
\Gamma_{\sigma\to GG}=\frac{3m_\sigma^3}{32\pi v^2},\qquad
m_\sigma^2=2\lambda v^2,\qquad
\frac{\Gamma}{m_\sigma}=\frac{3\lambda}{16\pi}.
$$

This derives a release timescale from an existing action. It is ordinary quantum decay, not a new collapse law, a measured particle identification or a gravity result. The amplitude mode is a scalar; identifying it directly with the protophobic-vector X17 is not justified. Smooth disappearance of a nonzero-Hopf configuration into only perturbative waves is separately obstructed by the model's independent unit-vector field.

## Source action and prerequisites

Read on branch `hyperfield-stages`:

- [candidate-action.md](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/chatgpt/candidate-action.md)
- [smooth-hopf-followup.md](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/chatgpt/smooth-hopf-followup.md)
- [amplitude-static-obstruction.md](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/chatgpt/amplitude-static-obstruction.md)

The smooth Hopf endpoint is not a full stationary solution: the recorded omitted-mode gradients remain nonzero. Consequently no soliton normal-mode lifetime or full-texture decay rate is inferred from its finite variational Hessian. The old static and vacuum scans were not rerun.

**CITED primary papers read before the new decay checks:**

1. Podolsky, Auerbach and Arovas, *Visibility of the amplitude (Higgs) mode in condensed matter*, Physical Review B 84, 174522 (2011), [author-hosted full text](https://phsites.technion.ac.il/assa/wp-content/uploads/sites/5/2013/07/Phys_Rev_B84_174522.pdf), [DOI](https://doi.org/10.1103/PhysRevB.84.174522). Sections I–III and the radial/directional parametrization describe amplitude decay into Goldstone pairs and observable-dependent infrared suppression. Its O(N) model is a precedent; its numerical normalization and full target-space geometry are not silently substituted for Candidate 0.
2. Faddeev and Niemi, *Stable knot-like structures in classical field theory*, Nature 387, 58–61 (1997), [accessible manuscript](https://arxiv.org/pdf/hep-th/9610193), [DOI](https://doi.org/10.1038/387058a0). The manuscript's equations (1)–(3) specify Hopf sectors and the two/four-derivative balance. No numerical soliton solution is replicated here.
3. Feng, Tait and Verhaaren, Physical Review D 102, 036016 (2020), [full text](https://arxiv.org/pdf/2006.01151), [DOI](https://doi.org/10.1103/PhysRevD.102.036016). Section III, equations (14)–(19): angular momentum and parity constrain possible X bosons in Be transitions.

## 1. ASSUMED action, no added interaction

Use the repository's flat-background action, with signature (-,+,+,+):

$$
\mathcal L=-\tfrac12(\partial\rho)^2
-\tfrac{\rho^2}{2}[(\partial\theta)^2+(\partial\mathbf n)^2]
-\tfrac\lambda4(\rho^2-v^2)^2-\tfrac\kappa4F_{\mu\nu}F^{\mu\nu},
\quad F_{\mu\nu}=\mathbf n\cdot(\partial_\mu\mathbf n\times\partial_\nu\mathbf n),
\quad \mathbf n^2=1.
$$

Quantization is imported in this effective field theory, as in the source action. Work near its homogeneous uncharged vacuum rho=v, constant theta and constant n. This is not expansion about an observed particle or the nonstationary numerical Hopf trial configuration. All stated rates require a controlled EFT cutoff and weak enough interactions.

## 2. DERIVED canonical modes and cubic vertex

Write rho=v+sigma, theta=theta0+chi/v and

$$
\mathbf n=(\pi_1/v,\pi_2/v,\sqrt{1-(\pi_1^2+\pi_2^2)/v^2}).
$$

The quadratic fields are one massive sigma and three canonically normalized massless fields G=(chi,pi1,pi2). The relevant potential expansion is

$$
U=\lambda v^2\sigma^2+\lambda v\sigma^3+\tfrac\lambda4\sigma^4.
$$

The cubic interaction with the outgoing waves is already present:

$$
\mathcal L_{\sigma GG}=-\frac\sigma v\sum_{a=1}^{3}
\partial_\mu G_a\partial^\mu G_a.
$$

The kappa term starts at four orientation fluctuations and does not add a tree-level sigma-G-G vertex about this vacuum. It can affect higher-order processes. Candidate 0's S1-times-S2 angular target is not globally the O(4) linear sigma model, even though this particular cubic vertex treats three outgoing species equally.

## 3. DERIVED on-shell amplitude and width

For one specified species, the identical-field combinatoric factor gives an amplitude of magnitude

$$
|\mathcal M(\sigma\to G_aG_a)|=\frac{2|p_1\cdot p_2|}{v}
=\frac{m_\sigma^2}{v}.
$$

The integrated massless two-body phase space is 1/(8*pi). Include the flux 1/(2*m) and identical-particle factor 1/2:

$$
\Gamma_a=\frac{m_\sigma^3}{32\pi v^2},\qquad
\Gamma_{\chi\chi}:\Gamma_{\pi_1\pi_1}:\Gamma_{\pi_2\pi_2}=1:1:1.
$$

The species ratio is a leading-order prediction conditional on this action and vacuum. It is not a ratio among observed photons, neutrinos or other Standard Model particles. Such identifications and detector couplings have not been derived. Higher-order interactions need not preserve the equality.

The rest-frame survival probability is approximately exp(-Gamma*t) in the pole-dominated intermediate-time regime. Its time is tau=1/Gamma, or hbar/Gamma in SI units. The probability amplitude decays at Gamma/2. Exact initial and asymptotic behavior need not be exponential. In a moving frame the lifetime is dilated by E/m. The rest-frame scalar decay is isotropic at this order; the molecular signed-angle coefficient is not automatically produced.

## 4. DERIVED absorptive spectral function

For a timelike virtual radial fluctuation with invariant mass squared s>0, the same two-wave cut gives the positive absorptive magnitude

$$
B(s)\equiv-\operatorname{Im}\Sigma_R(s)
=\frac{3s^2}{32\pi v^2}\Theta(s).
$$

Thus B(m^2)=m*Gamma. The sign uses the retarded denominator s-m^2-Sigma_R. The continuum extends to zero because the daughter modes are massless; an interacting amplitude mode does not have the free massive field's single-particle spectral gap.

Far below the pole, the imaginary radial response at zero spatial momentum scales as omega^4, since B(omega^2) is proportional to omega^4 and the leading real denominator is finite. This is a specified field correlator, not a universal detector noise spectrum. A detector coupling to another operator can see different infrared behavior. The real self-energy needs regulator-dependent counterterms and is not evaluated here; no complete renormalized line shape is claimed.

## 5. DERIVED perturbative limits, including the archived lambda=64

The dimensionless ratio Gamma/m=3*lambda/(16*pi) diagnoses whether a narrow-resonance lifetime estimate is self-consistent. It equals one at lambda=16*pi/3=16.7552. This crossover is not a rigorous boundary of EFT validity; it marks failure of a narrow-width interpretation.

| lambda input | Gamma/m | Interpretation of leading width |
|---:|---:|---|
| 0.001 | 0.00005968 | Narrow-width approximation potentially controlled, subject to other EFT couplings. |
| 0.01 | 0.0005968 | Same caveat. |
| 0.1 | 0.005968 | Same caveat. |
| 1 | 0.05968 | Finite leading width; higher-order errors still need assessing. |
| 64 | 3.8197 | Narrow-particle approximation fails; do not interpret this as a trustworthy lifetime. |

The lambda=64 entry is the parameter used in the archived classical smooth-Hopf study. Its classical variational calculations are not invalidated by this quantum diagnostic. The failure is using a weak-coupling, narrow quantum amplitude mode to assign a lifetime at that parameter. Kappa and derivative interactions impose additional EFT restrictions; a small Gamma/m alone is not proof of full control.

## 6. ASSUMED 17 MeV illustration, not a mass prediction

For illustration only, set m_sigma=17 MeV by choosing v=17/sqrt(2*lambda) MeV. Using hbar=6.582119569e-22 MeV s gives:

| lambda | Chosen v (MeV) | Leading Gamma (MeV) | tau (zeptoseconds) |
|---:|---:|---:|---:|
| 0.001 | 380.132 | 0.00101461 | 648.732 |
| 0.01 | 120.208 | 0.0101461 | 64.8732 |
| 0.1 | 38.0132 | 0.101461 | 6.48732 |
| 1 | 12.0208 | 1.01461 | 0.648732 |

These values expose the remaining parameter dependence. They are not independent predictions of 17 MeV or measurements of a release time. A molecular timing bound cannot be imposed on this separate excitation without a transfer law. The action has no electron field or X-to-electron-pair vertex.

## 7. DERIVED X17 obstruction for direct radial identification

Sigma is a spin-zero parity-even amplitude fluctuation in the stated vacuum. In a parity-conserving Be(1+) -> Be(0+) + sigma(0+) two-body process, angular momentum requires relative L=1. Final parity is then (+)*(+)*(-1)^1=-1, inconsistent with the initial +1. Hence this direct scalar production assignment fails even if its mass is chosen to be 17 MeV.

This independently reproduces the known scalar selection-rule obstruction in source 3. New parity-violating interactions or different excitations are separate hypotheses. No global exclusion of all spin-zero interpretations or all possible phases of Candidate 0 is claimed.

## 8. DERIVED topology obstruction to complete release of a knot

In the written model, n is an independent unit vector even at rho=0. With fixed asymptotic n, smooth finite-energy histories define a homotopy S3 -> S2, preserving the integer Hopf charge. Small-amplitude waves confined to a neighborhood of the vacuum n lie in a contractible target patch and carry zero Hopf charge.

Therefore a nonzero-Hopf configuration cannot smoothly end as only these perturbative outgoing waves and a global vacuum. Lowering rho to zero does not remove the constraint because n remains defined and the kappa term remains. A knot can radiate excess energy while retaining a topological object, transfer its charge to a nonlinear outgoing object or leave a bounded observation region. Those outcomes do not erase its global charge. Singular evolution or changed boundary conditions is outside this smooth closure.

**Closed sub-branch:** complete smooth knot-to-perturbative-waves release within this exact independent-n action and fixed asymptotic topology. The earlier decay calculation applies to the vacuum-sector amplitude excitation, not to destruction of the knot.

## 9. What has advanced

The coupling to outgoing waves is now derived for an actual supplied action rather than posited as a separate noise kernel. It predicts a leading width and daughter-channel ratio in its stated regime. The field ontology also cleanly separates two ideas that were previously grouped under “release”: decay of an excitation and destruction of a topological particle candidate. This is a conditional calculation in known field theory, not a new fundamental principle.

The next full-texture calculation would require a stationary constrained configuration and its kinetic fluctuation operator before using a continuum self-energy for one of its modes. The archived endpoint fails that stationarity prerequisite. No repeated grid scan or fabricated soliton lifetime was performed. Changing n to be undefined when rho vanishes would be a consequential change of field space; it was not silently made. Other useful branches of the broader program remain open.

## Reproducible checks completed

Read candidate action and two stability checkpoints; read amplitude-mode and Hopf primary papers; expand potential and kinetic term; normalize daughter fields; derive vertex; integrate two-body phase space independently with three delta regularizations; test amplitude Lorentz invariance at 100 directions/boosts; compute and verify four absorptive cuts; assess narrow-width regime; evaluate conditional mass-scale examples; apply nuclear parity selection; apply global smooth-topology conservation. The topology argument is analytical, not a newly computed Hopf-number history.

All executable checks below passed with NumPy, SymPy and SciPy. They check algebra and leading phase-space normalization, not the validity of a microscopic particle identification. No paid compute, fitted data scan, repository mutation or external message was used.

```python
import math
import numpy as np
import sympy as s
from scipy.integrate import quad
sigma,v,lam,X=s.symbols('sigma v lam X',positive=True)
U=lam*((v+sigma)**2-v**2)**2/4
assert s.expand(U)==lam*v*v*sigma*sigma+lam*v*sigma**3+lam*sigma**4/4
assert s.diff(U,sigma,2).subs(sigma,0)==2*lam*v*v
assert s.expand(-((v+sigma)**2)/(2*v*v)*X).coeff(sigma,1)==-X/v
for eta in [.02,.01,.005]:
    delta=lambda x:math.exp(-(x/eta)**2)/(eta*math.sqrt(math.pi))
    phi=quad(lambda p:delta(1-2*p),0,2,points=[.5],epsabs=1e-12)[0]/(4*math.pi)
    assert abs(phi-1/(8*math.pi))<1e-10
    assert abs(phi/4-1/(32*math.pi))<1e-10
rng=np.random.default_rng(20261127)
m,v=1.7,2.1
dot=lambda a,b:a[0]*b[0]-a[1:]@b[1:]
for _ in range(100):
    axis=rng.normal(size=3); axis/=np.linalg.norm(axis)
    p=np.r_[m/2,m/2*axis]; q=np.r_[m/2,-m/2*axis]
    beta=rng.uniform(-.8,.8); gamma=1/math.sqrt(1-beta*beta)
    def boost(x):
        y=x.copy();y[0]=gamma*(x[0]-beta*x[3]);y[3]=gamma*(x[3]-beta*x[0]);return y
    assert abs(2*dot(boost(p),boost(q))/v-m*m/v)<1e-13
for energy in [.3,.7,1.4,2.]:
    v=2.;eta=energy*.01
    delta=lambda x:math.exp(-(x/eta)**2)/(eta*math.sqrt(math.pi))
    phi=quad(lambda p:delta(energy-2*p),0,2*energy,points=[energy/2],epsabs=1e-12)[0]/(4*math.pi)
    B=3/4*(energy**2/v)**2*phi
    assert abs(B/(3*energy**4/(32*math.pi*v*v))-1)<1e-10
hbar=6.582119569e-22
for lam in [.001,.01,.1,1.,64.]:
    m=17.;v=m/math.sqrt(2*lam)
    width=3*m**3/(32*math.pi*v*v)
    assert abs(width/m-3*lam/(16*math.pi))<1e-12
    print(lam,v,width,width/m,hbar/width/1e-21)
```
