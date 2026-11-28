# X17 versus finite release and a fifth dimension

2026-11-27. A targeted model audit, with primary-source checks and reproducible calculations. X17 is unconfirmed. Nothing below derives its existence or unifies gravity.

## Outcome

X17 is a useful nuclear-scale benchmark. The current do-si-do model does not predict its mass, current, spin, pair-production amplitude or nuclear rates. Three simple identifications fail: an exponential relaxation pole is not a massive-particle pole; a 17 MeV mediator cannot directly carry a static interaction across 10 cm; and an extra copy of an electric-charge interaction does not have a protophobic coupling pattern. A fifth dimension remains a possible framework, but naming one supplies none of the missing predictions.

## Starting record and sources

The current branch `hyperfield-stages` was reviewed in the accompanying prior-work audit, including `docs/chatgpt/do-si-do-deep-dive.md` and the hyperfield ledger. Here the relevant starting inputs are exponential survival, an assumed phase mapping, independently adjustable optional force noise, and no supplied nearby-mass transfer law. No repository changes or external messages were made.

Primary sources inspected:

1. Feng et al., Physical Review Letters 117, 071803 (2016), [manuscript](https://arxiv.org/pdf/1604.07411), DOI 10.1103/PhysRevLett.117.071803. Equations (3)–(10): vector currents, historical Be benchmark and electron width.
2. Feng, Tait and Verhaaren, Physical Review D 102, 036016 (2020), [manuscript](https://arxiv.org/pdf/2006.01151), DOI 10.1103/PhysRevD.102.036016. Table I, Fig. 2, selection rules and nuclear EFT. The paper treats nuclear matrix elements and isospin corrections explicitly.
3. ATOMKI, Physical Review C 106, L061601 (2022), [manuscript](https://arxiv.org/pdf/2209.10795), DOI 10.1103/PhysRevC.106.L061601. Carbon anomaly report.
4. MEG II, European Physical Journal C 85, 763 (2025), [paper](https://doi.org/10.1140/epjc/s10052-025-14345-0).
5. PADME, Journal of High Energy Physics 11 (2025) 007, [paper](https://doi.org/10.1007/JHEP11(2025)007).
6. FASER, [arXiv:2611.03904](https://arxiv.org/pdf/2611.03904), submitted November 2, 2026. Preprint; peer review not established here.
7. [Physical Review C 111, 034002 (2025)](https://doi.org/10.1103/PhysRevC.111.034002), theoretical mirror-nucleus tests. Publisher abstract inspected; full numerical analysis not reproduced.

Klein's 1926 [publisher record](https://doi.org/10.1007/BF01397481) was also checked, but its full text was not accessible through that route. The circle calculation below is an explicit assumed toy geometry, not an attribution of uninspected equations to that paper.

## Experimental status: do not combine unlike significances

| Source | Reported result | Limitation |
|---|---|---|
| ATOMKI carbon (2022) | Claimed mass 17.03 ± 0.11 statistical ± 0.20 systematic MeV; reported branching ratio 3.6(3) × 10^-6 | Same collaboration's additional nuclear channel; not a discovery established by independent experiments. |
| MEG II (2025) | No significant signal; 90% limits R_17.6 < 1.8 × 10^-6 and R_18.1 < 1.2 × 10^-5 over 16.5–17.1 MeV | These are channel- and analysis-dependent limits, not exclusion of every X17 hypothesis. |
| PADME (2025) | Largest excess near 16.90 MeV, approximately 2 sigma global | Not confirmation; do not replace the global significance with a larger local one. |
| FASER (November 2026 preprint) | Null; excludes the previously open low-electron-coupling window in its protophobic-vector benchmark | Authors retain a high-coupling window 6 × 10^-4 < epsilon_e < 1.5 × 10^-3. This is not a universal allowed interval for all X17 spins or branching fractions. |

No combined likelihood or new experimental bound is constructed here. A claimed branching ratio relative to photon emission is not interchangeable with one normalized to all nuclear decays.

## DERIVED: distance, frequency and lifetime are different quantities

Use an illustrative mass energy E_X = 17 MeV, hbar*c = 197.3269804 MeV fm and hbar = 6.582119569 × 10^-22 MeV s.

| Computed quantity | Value | Meaning |
|---|---:|---|
| Reduced Compton length hbar*c/E_X | 11.6075 fm | Range of an unscreened static single-mediator Yukawa exchange. |
| hbar/E_X | 3.87184 × 10^-23 s = 0.0387184 zs | Inverse angular-frequency scale; not a decay lifetime. |
| E_X/h | 4.11058 × 10^21 Hz | Rest-energy frequency; not an observed oscillation or the cantilever resonance. |

The massive static Green function is proportional to exp(-r/lambda)/r. At r=0.10 m, r/lambda=8.61514 × 10^12. A direct interaction across that gap is exponentially negligible. Source geometry must use the nearest source–probe separation; a 10 cm center distance alone is insufficient for an extended source.

**Closed sub-branch:** direct, single-X17 Yukawa exchange across a 10 cm vacuum gap as the explanation for a sizeable tungsten-induced release shift. This does not exclude ordinary gravity, a separate light field, or material-internal effects; those require their own calculations.

For the pure vector electron interaction e*epsilon_e X_mu ebar*gamma^mu*e, the partial width is

$$
\Gamma_{ee}=\frac{\alpha\epsilon_e^2 E_X}{3}
\left(1+\frac{2m_e^2c^4}{E_X^2}\right)
\sqrt{1-\frac{4m_e^2c^4}{E_X^2}}.
$$

Assuming no other appreciable decay channels, tau=hbar/Gamma_ee:

| epsilon_e (benchmark input) | Width (eV) | Rest lifetime (s) | c*tau |
|---:|---:|---:|---:|
| 0.0006 | 0.01489 | 4.422 × 10^-14 | 13.26 micrometers |
| 0.0010 | 0.04135 | 1.592 × 10^-14 | 4.772 micrometers |
| 0.0015 | 0.09304 | 7.074 × 10^-15 | 2.121 micrometers |

Endpoints illustrate the FASER window, not inclusive allowed boundary points. Boosts change laboratory decay lengths. Other channels shorten the total lifetime. The inverse-mass time, width-controlled lifetime and repository release parameter tau0 cannot be identified without a dynamical relation.

## DERIVED: an exponential unlocking filter has the wrong pole

The assumed probability kernel K(t)=Theta(t)*exp(-t/tau)/tau has transform, using exp(i*omega*t),

$$
\widetilde K(\omega)=\frac{1}{1-i\omega\tau}.
$$

Its pole is at omega=-i/tau. A weakly damped massive excitation at zero spatial momentum instead has positive-frequency behavior near omega=E_X/hbar-i*Gamma/(2*hbar), with a corresponding negative-frequency structure for a real field. A relaxation rate is not that particle's rest energy. The probability kernel is also not automatically a quantum propagator.

**Closed sub-branch:** identifying X17 solely with the existing single exponential survival kernel. Adding an oscillatory amplitude and an electron-pair interaction could introduce a massive pole, but it would be new dynamics to derive, not a consequence of the existing kernel.

## DERIVED: the simplest currents do not supply the required pattern

For a vector benchmark, let the dimensionless quark charges satisfy

$$
\epsilon_p=2\epsilon_u+\epsilon_d,\qquad
\epsilon_n=\epsilon_u+2\epsilon_d.
$$

Exact proton suppression with epsilon_n=n gives epsilon_u=-n/3, epsilon_d=2n/3. A mass-proportional nucleon interaction instead gives nearly equal proton and neutron couplings; a pure electric current gives zero neutron charge. Neither has this pattern.

Two explicit elementary current tests, with B the baryon charge, L lepton charge and Q electric charge:

| Assumed current | Proton | Neutron | Electron | Exact-protophobic consequence |
|---|---:|---:|---:|---|
| a B + b Q | a+b | a | -b | b=-a forces epsilon_e=epsilon_n. |
| a(B-L) + b Q | a+b | a | -a-b | epsilon_e=-epsilon_p; setting proton charge to zero also removes direct electron production/decay. |

These are low-energy charge identities, not complete anomaly-free gauge theories. Approximate proton suppression, additional currents, mixing or axial interactions change the conclusions and must be assessed separately.

For scale only, reproduce the historical simplified Be relation from source 1:

$$
R_{\rm Be}\simeq(\epsilon_p+\epsilon_n)^2
\left[1-(E_X/Q_{\rm Be})^2\right]^{3/2}.
$$

Putting Q_Be=18.15 MeV and the historical fitted R_Be=5.8 × 10^-6 gives |epsilon_p+epsilon_n|=0.011616. Under exact proton suppression, the a B+b Q current would therefore require |epsilon_e|=0.011616, about 7.7–19.4 times the electron-coupling benchmark window above. This rejects that particular exact-protophobic, simplified matching construction. The number is fitted to the anomaly, not predicted; modern isospin mixing and nuclear uncertainties are not included. It is not a global exclusion of general vector X17 models.

## DERIVED: cross-nucleus angle checks are possible, rates need more physics

In the nuclear rest frame, neglecting recoil, total pair energy Q and symmetric energies E_+=E_-=Q/2 give

$$
\cos\theta=\frac{Q^2/4+m_e^2c^4-E_X^2/2}{Q^2/4-m_e^2c^4}.
$$

| Assumed transition energy Q (MeV) | Symmetric pair angle for E_X=17 MeV |
|---:|---:|
| 18.15 (Be) | 138.92 degrees |
| 17.64 (Be) | 148.98 degrees |
| 17.23 (C) | 161.22 degrees |

These are kinematic benchmarks consistent with the structure in source 2, not full detector peak predictions. Energy sharing, recoil, spin, polarization, backgrounds and acceptance affect distributions. The p^3 suppression in the Be M1 benchmark must not be applied as a universal carbon E1 rate law. The carbon state is broad, so a single Q also does not represent its whole experimental yield.

One common invariant mass across channels is a test of a particle interpretation. Predicting relative counts further requires a fixed current, nuclear transition operators and matrix elements. The present release equation provides none. The published mirror-process proposal in source 7 is relevant because proton/neutron interchange tests the current's isospin structure, rather than just seeking another feature near the fitted mass.

## ASSUMED toy 5D circle: what it does and does not explain

For a free massless field periodic on y~y+2*pi*R, modes exp(i*n*y/R) obey m_n*c^2=|n|*hbar*c/R. Identifying the first massive mode with 17 MeV sets R=11.6075 fm, and gives harmonics 34, 51,... MeV in that particular free tower. This is an inverse fit to the mass; R has not been predicted.

The calculation does not establish which field has that tower, that its first excitation is an isolated vector, or that its coupling is protophobic. Metric components must be organized into physical degrees of freedom; they cannot be counted as independent massive vectors by inspection. Boundary conditions, localization and interactions can modify or remove the simple tower. A weak hidden bulk field is a different model from letting the ordinary photon propagate in that circle. The archived ledger's photon-bulk toy constraints cannot be transferred to the hidden field without its couplings.

**Closed minimal identification:** an additional vector coupled only to the same electric current as electromagnetism does not acquire neutron-dominant charges from its mass alone. More general 5D constructions remain open, but require the matter charges, mode profiles, mass-generation mechanism and gravitational sector to be specified together. X17 by itself is not a long-range gravitational mediator.

## Next checkpoint

Treat X17 as a constraint on a candidate microscopic action, not as its inferred origin. The required outputs are a pole mass, spin/parity, proton/neutron/electron/neutrino currents, nuclear transition amplitudes and an explicit relationship to the release observable. An independent result must remain after parameters are fixed in another channel. Choosing a 17 MeV mass, protophobic charges and a separate release time by hand would reproduce an existing phenomenology rather than explain it.

No consequential model was selected here: the useful work was eliminating these simple identifications. A broad parameter scan would not repair their obstructions.

## Reproducible checks

Python with NumPy/SciPy/SymPy; no paid compute. Numerical scale, width, angle and historical-rate calculations ran successfully. Exact symbolic current identities passed. Four oscillatory quadratures verified the Yukawa radial-transform identity to absolute error below 10^-8. This checks algebra and conventions, not nuclear data or X17's existence.

```python
import math
from scipy.integrate import quad
import sympy as s
hbar, hc, me, alpha, m = 6.582119569e-22, 197.3269804, .51099895, 1/137.035999084, 17.
print(hc/m, hbar/m, m/(2*math.pi*hbar))
for eps in [6e-4, 1e-3, 1.5e-3]:
    width=alpha*eps**2*m/3*(1+2*(me/m)**2)*math.sqrt(1-4*(me/m)**2)
    print(eps, width*1e6, hbar/width, 299792458*hbar/width)
for Q in [17.64, 18.15, 17.23]:
    cosine=(Q*Q/4+me*me-m*m/2)/(Q*Q/4-me*me)
    print(Q, math.degrees(math.acos(cosine)))
print(math.sqrt(5.8e-6/(1-(m/18.15)**2)**1.5))
u,d,a,b=s.symbols('u d a b')
assert s.solve([2*u+d,u+2*d-1],[u,d])=={u:s.Rational(-1,3),d:s.Rational(2,3)}
assert s.simplify((-b).subs(b,-a))==a
assert s.simplify((-a-b)+(a+b))==0
for r in [.2,1.,2.,4.]:
    value,error=quad(lambda k:k/(k*k+1),0,float('inf'),weight='sin',wvar=r)
    assert abs(value-math.pi/2*math.exp(-r))<1e-8
```
