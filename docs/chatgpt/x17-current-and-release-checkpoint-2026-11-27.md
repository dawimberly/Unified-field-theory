# X17 continuation: consistent currents and a microscopic release baseline

Date: 2026-11-27. Continues [the preceding audit](x17-release-and-5d-audit-2026-11-27.md). Labels: CITED = named literature; ASSUMED = model restriction; DERIVED = conditional algebra or calculation. No X17 detection or unification is established.

## Outcome

**DERIVED:** In a specified minimal, generation-independent, anomaly-free extra-U(1) model, allowing electric-current and Z-current mixing does not make the relevant low-energy couplings independent:

$$
V_p+V_e=0,\qquad V_n+\nu_L=A_e,
\qquad A_u=-A_e,\quad A_d=A_e.
$$

All coefficients use the common interaction convention defined below. Suppressing both the active-neutrino interaction and the axial electron interaction forces the vector neutron interaction to vanish. This closes that restricted tree-level construction as a route to a neutron-coupled X17 with both suppressions. It is not a theorem against all extra dimensions or all X17 models.

**DERIVED:** A Hamiltonian coupling a prepared locked state to outgoing channels supplies an exact memory equation. It is a consistent standard-quantum baseline for the gradual-release picture and derives the survival law from channel dynamics rather than assuming a probability kernel is a particle propagator. It does not predict 17 MeV or a gravity coupling.

## Primary literature checked

| Source | Inspected part and use |
|---|---|
| Ekstedt et al., JHEP 11 (2016) 071, [arXiv:1605.04855](https://arxiv.org/pdf/1605.04855), [DOI](https://doi.org/10.1007/JHEP11(2016)071) | Section II.B and charge table: anomaly constraints and a generation-independent SM extension with right-handed neutrinos. Its heavy-boson collider bounds are not applied to 17 MeV. |
| Denton and Gehrlein, PRD 108, 015009 (2023), [arXiv:2304.09877](https://arxiv.org/pdf/2304.09877), [DOI](https://doi.org/10.1103/PhysRevD.108.015009) | Sections III–IV: neutron/neutrino tension, nuclear isospin dependence and mixing-based escape routes. These are historical model-specific constraints, not a fresh 2026 global fit. |
| Ferreira, Gonçalves and Joaquim, JHEP 04 (2024) 003, [arXiv:2311.18004](https://arxiv.org/pdf/2311.18004), [DOI](https://doi.org/10.1007/JHEP04(2024)003) | Sections II–III: vectorlike-lepton attempts to suppress neutrino couplings face additional Higgs, mixing and magnetic-moment constraints. No scan rerun here. |
| Fieg et al., PRD 113, 115045 (2026), [accessible manuscript](https://lss.fnal.gov/archive/2026/pub/fermilab-pub-26-0102-ppd.pdf), [DOI](https://doi.org/10.1103/nnvg-5w2c) | Sections III–V and appendix B: mixed vector/axial nuclear fits, electron-coupling normalization, carbon dependence and parity-violation tension. |
| Gysbers et al., PRC 110, 015503 (2024), [DOI](https://doi.org/10.1103/PhysRevC.110.015503) | Publisher abstract: continuum nuclear reaction states matter. Full numerical calculation was inaccessible and was not reproduced. |
| Feynman and Vernon, Ann. Phys. 24, 118–173 (1963), DOI 10.1016/0003-4916(63)90068-X; [Caltech reprint record](https://authors.library.caltech.edu/records/x858p-sg795) | Accessible abstract describes eliminating a linear environment and linking response to fluctuations. Full paper text could not be extracted through attempted routes. |
| Callen and Welton, Phys. Rev. 83, 34–40 (1951), [DOI](https://doi.org/10.1103/PhysRev.83.34) | Publisher abstract on the fluctuation–dissipation relationship; full text unavailable through attempted routes. The spectral identity below is explicitly derived, not attributed to an uninspected equation. |

The unrelated arXiv:2306.00599 was returned by an erroneous exploratory URL and is excluded from the evidence. No claims use it.

## 1. ASSUMED minimal field content and conventions

Use the SM fermions plus one right-handed neutrino per generation, generation-independent U(1) charges, one electroweak Higgs doublet, invariant ordinary Yukawa interactions, and no extra chiral electroweak fermions, no compensating anomaly terms and no exotic-fermion mixing. SM-singlet scalars may give the vector a mass. Work at tree level; loop-generated and higher-dimension corrections are outside this closure.

Define the physical interaction for charged Dirac fermions as

$$
\mathcal L_{\rm int}=eX_\mu\bar f\gamma^\mu(V_f+A_f\gamma^5)f,
\quad V_f=(L_f+R_f)/2,\quad A_f=(R_f-L_f)/2.
$$

For the active neutrino use $e\nu_L X_\mu\bar\nu_L\gamma^\mu\nu_L$; here the symbol $\nu_L$ in a coupling equation denotes its coefficient, not its field. A right-handed neutrino may exist, but is not mixed into the active state in this calculation. Other papers may use a vector coefficient half of a left-chiral coefficient; translate the complete interaction before comparing numbers.

Absorb the U(1) gauge coupling divided by e into charges q,l,h for the left quark doublet, left lepton doublet and Higgs. Yukawa invariance gives

$$
u_R=q+h,\ d_R=q-h,\ e_R=l-h,\ n_R=l+h.
$$

The mixed SU(2)^2-U(1) anomaly gives $3q+l=0$. The remaining five anomaly sums vanish with these assignments and a right-handed neutrino. This was checked symbolically, including the cubic and mixed-gravity sums. This classification is established theory, independently reproduced here; it is not a new model.

## 2. DERIVED coupling identities survive neutral-current mixing

Allow arbitrary electric admixture kQ and neutral weak admixture $z(T_3-s_W^2Q)$ to each chiral coupling. Using l=-3q gives

$$
V_p=3q+\frac h2+k+z(\tfrac14-s_W^2),\quad
V_n=3q-\frac h2-\frac z4,
$$

$$
V_e=-V_p,\quad A_e=-\frac h2+\frac z4,\quad
\nu_L=-3q+\frac z2.
$$

Thus $V_n+\nu_L=A_e$, $A_u=-A_e$ and $A_d=A_e$. These are necessary identities even before imposing the mass-diagonalization relation among h,z,k; treating them as arbitrary therefore does not artificially strengthen the closure.

Consequences:

- Exact proton suppression also suppresses the vector electron coupling. Approximate proton suppression is not excluded by this equality alone.
- If the electron coupling is purely vector, $A_e=0$, then $\nu_L=-V_n$.
- Setting $\nu_L=A_e=0$ forces $V_n=0$ and removes the up/down axial couplings too.
- The more flexible phenomenological choice of independent quark axial currents with both neutrino and electron-axial currents zero is not obtained from this minimal charge assignment. It can require different field content, flavor charges or effective operators.

**CITED:** The 2023 paper already identifies the B-L neutron/neutrino difficulty. The 2026 paper studies broader chiral couplings and reports substantial tension when the carbon channel and external constraints are kept together. Its analysis does not supply a universal exclusion or a combined global likelihood. We do not discard carbon to manufacture consistency.

## 3. DERIVED numerical scale of the historical neutrino obstruction

Use the 2023 paper's illustrative mixed-and-broken-isospin fit $|V_n|\simeq0.0041$ and its sign-dependent historical CEvNS ceiling. In its stated vector B-L normalization, $\epsilon_\nu=-\epsilon_n$ is already explicit. For the negative-product branch, $\sqrt{|\epsilon_n\epsilon_\nu|}<8.0\times10^{-5}$. The simple B-L assignment gives 0.0041 rather than 0.000080: a factor 51.25 in the square-root product, or 2626.6 in the product. At the same neutron benchmark the ceiling corresponds to $|\epsilon_\nu|<1.56\times10^{-6}$.

This is a reproduction of a published historical comparison, not a confidence statement for the enlarged chiral model and not a current best bound. In the common chiral convention of section 1, the exact identity—not a cross-paper numerical normalization—shows that suppressing the active-neutrino interaction while retaining neutron interaction requires an electron-axial interaction of comparable size. Its parity effects then need calculation. No parity-violation confidence limit was numerically reinterpreted here.

## 4. DERIVED microscopic release equation

In units hbar=1, take a normalized prepared state |L> and orthogonal outgoing channels |E>:

$$
H=E_L|L\rangle\langle L|+\int dE\,E|E\rangle\langle E|
+\int dE\,[g(E)|L\rangle\langle E|+\mathrm{h.c.}].
$$

Starting with empty outgoing amplitudes, eliminate them exactly. In the rotating frame $a(t)=e^{iE_Lt}c_L(t)$,

$$
\dot a(t)=-\int_0^t K(t-s)a(s)\,ds,
\quad K(u)=\int dE\,J(E)e^{-i(E-E_L)u},\quad J(E)=|g(E)|^2.
$$

The continuum density of states is included in J if the channels are not energy-normalized. Survival is $|a(t)|^2$ and full probability is conserved. This treats outgoing waves explicitly instead of identifying a waiting-time density with a coherent amplitude.

When J is smooth over the resonance width and bath memory is short, the weak-coupling approximation gives

$$
\Gamma=2\pi J(E_L),\qquad
\delta E=\mathcal P\int dE\frac{J(E)}{E_L-E},\qquad
a(t)\simeq e^{-\Gamma t/2-i\delta Et}.
$$

A regulator/renormalization prescription is required if the integral diverges. The release time $1/\Gamma$ and coherent phase shift now come from the same spectral coupling. Neither is a free independent addition once J is specified. Outside this approximation, finite memory, initial quadratic survival and possible recurrences remain. This is ordinary quantum dynamics; its value here is as the explicit baseline our proposal must improve on.

## 5. DERIVED what an X17 channel would require

For an on-shell nucleus-to-ground-state-plus-X channel, the energy release must exceed the X rest mass, with recoil treated correctly. A nominal 800 eV H2 input cannot make a real 17 MeV X in that channel. A nuclear release of 18.15 MeV can pass the energy threshold, but its rate still needs the current and transition matrix element. Virtual X exchange can affect atomic energies even when real production is closed; no claim of zero virtual effect is made.

An assumed free, stable massive-field vacuum has no single-field on-shell spectral support below its mass. The interacting unstable X is more complicated: electron-pair and radiative continua require their own thresholds and spectral weights. It is incorrect to claim an exact 17 MeV gap for every interacting X correlator. Neither a mass nor a decay lifetime, by itself, predicts kHz noise.

## 6. DERIVED response/noise relationship for an equilibrium bath

For a Hermitian bath operator B define $S^>(\omega)=\int dt\,e^{i\omega t}\langle B(t)B(0)\rangle$. A thermal spectral decomposition gives

$$
S^>(-\omega)=e^{-\beta\hbar\omega}S^>(\omega).
$$

With $\chi_R(t)=(i/\hbar)\Theta(t)\langle[B(t),B(0)]\rangle$ and the same Fourier convention,

$$
S_{\rm sym}(\omega)=\hbar\coth(\beta\hbar\omega/2)\operatorname{Im}\chi_R(\omega),
\quad S_{\rm sym}=\tfrac12[S^>(\omega)+S^>(-\omega)].
$$

This supplies a legitimate route to linking response and fluctuations when the bath, operator and coupling are fixed. A classical symmetric added-noise spectrum is not automatically an equilibrium quantum bath: unequal absorption/emission must be treated. Driven baths can violate the thermal relation but then require a drive and energy budget. No specific X bath or non-equilibrium origin has been derived here.

## 7. 5D and the remaining bridge

A uniform zero-mode profile multiplying all fermion currents by one common overlap rescales the identities and does not evade them. Species-dependent profiles, additional fields or more complicated boundary interactions can change effective charges, but constitute additional model inputs. Choosing their overlaps to reproduce independent couplings is fitting until the localization mechanism predicts them.

The microscopic continuum construction links survival and phase through J; the equilibrium bath construction links fluctuations and response through its spectral function. These two constructions are not automatically the same spectral object. A joint action must specify their relationship. No shared J, no 17 MeV mass, no Newton coupling and no massless spin-2 dynamics have been derived. This is the precise remaining bridge.

## Closed sub-branches and next task

Closed: minimal universal extra-U(1) charges with no exotic fermion mixing, sizeable neutron vector interaction and exactly vanishing neutrino and electron-axial interactions. Also closed: changing only one universal 5D overlap to evade that identity. These closures are conditional on the explicitly listed assumptions.

Open but not selected as our theory: nonuniversal charges, extra fermion mixing, a larger Higgs sector, higher-dimension operators or nontrivial localization. Published examples exist and have their own constraints. There is no reason yet to choose one just to rescue X17.

Next useful calculation is to derive an outgoing-channel spectral density and the current it couples to from an already specified field action. Merely adding independent X17 charges to the release phenomenology cannot provide an independent unification result. No broad scan, fitted rescue or paid compute was used.

## Reproducibility

The 12 operations completed were: read latest checkpoint; inspect updated chiral-X17 study; inspect anomaly classification; derive Yukawa charges; verify six anomaly sums; verify four physical-current identities with mixing; solve exact suppression conditions; reproduce historical neutrino-product tension; derive continuum projection kernel; check actual kernel integral against full unitary dynamics; verify thermal spectral identities; check damped-pole and production-threshold limits. Experimental fits were not rerun.

All checks below passed. Finite-mode projected-kernel residual was at most 1.51e-16 in dimensionless units; full ODE versus matrix exponential error was 6.56e-12. A finite discretization illustrates the exact elimination identity, not irreversible continuum decay or experimental agreement.

```python
import math
import numpy as np
import sympy as s
from scipy.linalg import expm
from scipy.integrate import quad, solve_ivp
q,h,z,k,sw=s.symbols('q h z k sw',real=True)
l=-3*q
def VA(left,right,T,Q):
    left=left+k*Q+z*(T-sw*Q)
    right=right+k*Q-z*sw*Q
    return s.simplify((left+right)/2),s.simplify((right-left)/2)
uV,uA=VA(q,q+h,s.Rational(1,2),s.Rational(2,3))
dV,dA=VA(q,q-h,-s.Rational(1,2),-s.Rational(1,3))
eV,eA=VA(l,l-h,-s.Rational(1,2),-1)
pV=s.simplify(2*uV+dV); nV=s.simplify(uV+2*dV)
nu=l+z/2
assert all(s.simplify(v)==0 for v in [pV+eV,nV+nu-eA,uA+eA,dA-eA])
u,d,e,nr=q+h,q-h,l-h,l+h
anomalies=[2*q-u-d,3*q+l,q/6-4*u/3-d/3+l/2-e,
 q*q-2*u*u+d*d-l*l+e*e,
 6*q**3-3*u**3-3*d**3+2*l**3-e**3-nr**3,
 6*q-3*u-3*d+2*l-e-nr]
assert all(s.simplify(v)==0 for v in anomalies)
for solution in s.solve([nu,eA],[q,z],dict=True):
    assert s.simplify(nV.subs(solution))==0
print((.0041/8e-5)**2, (8e-5)**2/.0041)

E0=.8; E=np.array([.1,.5,.9,1.3]); g=np.array([.07,.1,.08,.05])
H=np.diag(np.r_[E0,E]).astype(complex); H[0,1:]=g; H[1:,0]=g
v0=np.array([1,0,0,0,0],complex)
def a(t): return np.exp(1j*E0*t)*(expm(-1j*H*t)@v0)[0]
for t in [.2,.7,1.5,3.,5.,8.]:
    v=expm(-1j*H*t)@v0
    derivative=1j*E0*a(t)+np.exp(1j*E0*t)*(-1j*H@v)[0]
    def integrand(x):
        return np.sum(g*g*np.exp(-1j*(E-E0)*(t-x)))*a(x)
    integral=quad(lambda x:integrand(x).real,0,t,epsabs=1e-12)[0]
    integral+=1j*quad(lambda x:integrand(x).imag,0,t,epsabs=1e-12)[0]
    assert abs(derivative+integral)<1e-12
sol=solve_ivp(lambda t,v:-1j*H@v,(0,8),v0,rtol=1e-11,atol=1e-13,dense_output=True)
for t in np.linspace(0,8,41):
    assert np.max(abs(sol.sol(t)-expm(-1j*H*t)@v0))<1e-9
    assert abs(np.vdot(sol.sol(t),sol.sol(t))-1)<1e-9
beta,D=.7,1.3
p0=1/(1+math.exp(-beta*D)); p1=1-p0
assert abs(p1/p0-math.exp(-beta*D))<1e-14
assert abs((p0+p1)/2-(p0-p1)/2/math.tanh(beta*D/2))<1e-14
J=lambda energy: math.sqrt(energy**2-17**2) if energy>17 else 0.
assert J(.0008)==0 and J(18.15)>0
roots=np.roots([1,.4,9])
assert np.allclose(abs(roots.imag),math.sqrt(9-.2**2))
```
