# Bounded emergence test: finite penalty and matter preservation

2026-11-27 US Central. Continues scalar-obstruction-and-tensor-constraint-2026-11-27.md. Requested test: determine whether the stated tensor candidate can generate the missing scalar constraint and preserve it with matter, without inserting Einstein's structure. This report closes a specified construction, not the entire emergence program.

## Verdict

**FAIL for this candidate and these proposed repairs.** A finite local quadratic penalty on the missing constraint leaves an extra gapless scalar oscillator. Suppressing its constraint observable is not removing its physical mode. Minimal coupling of only the spatial tensor to general dynamical matter also fails the stated spatial gauge identity. The local energy-bracket check supplies a further consistency requirement, not an emergent mechanism.

Retire this route to Einstein emergence: positive Gaussian tensor kinetics plus curvature-square potential, vector Gauss constraints, a finite $C^2$ penalty and a spatial-stress-only matter coupling. Do not keep increasing the penalty, restricting the simulation volume or fitting scalar forces to claim success. Exact local constraints, extra fields or different phases are different candidate definitions.

## Sources read before the calculations

CITED: Deser, Self-Interaction and Gauge Invariance, Gen. Rel. Grav. 1 (1970) 9, author reprint https://arxiv.org/pdf/gr-qc/0411023. Read the massless spin-two consistency discussion and the matter-coupling section. The argument assumes a suitable spin-two starting system; it does not supply a microscopic origin for our missing constraint.

CITED: Xu, Gapless bosonic excitation without symmetry breaking: An algebraic spin liquid with soft gravitons, Phys. Rev. B 74 (2006) 224433, https://doi.org/10.1103/PhysRevB.74.224433, manuscript https://arxiv.org/pdf/cond-mat/0609595. Read the low-energy constraint construction, the three-dimensional curvature Hamiltonian and treatment of charged defects. This is motivation for distinguishing a genuinely gapped constraint-violation sector from a continuous soft Gaussian mode. We do not claim to have excluded all compact lattice implementations or the paper's phases.

A search located Hojman–Kuchar–Teitelboim's Geometrodynamics Regained, but no theorem from its uninspected full text is used. The matter bracket below is derived explicitly from functional derivatives, without a uniqueness claim about all theories of gravity.

## 1. Exact candidate and scope

ASSUMED canonical symmetric tensors $h_{ij},E_{ij}$ in three spatial dimensions with vector Gauss constraint $\partial_iE_{ij}=0$ and spatial gauge symmetry $\delta h_{ij}=\partial_i\xi_j+\partial_j\xi_i$. At nonzero momentum this leaves two transverse-traceless modes and one transverse trace oscillator.

The candidate Hamiltonian is

$$H_M=\frac U2\int E:E+\frac\kappa2\int B:B+\frac M2\int C^2,$$

$$B_{ij}=\epsilon_{iab}\epsilon_{jcd}\partial_a\partial_c h_{bd},\qquad
C=\partial_i\partial_jh_{ij}-\nabla^2\operatorname{tr}h,$$

with finite $U,\kappa>0$ and $M\geq0$. An overall Fourier sign of $C$ is immaterial to the penalty. No new scalar Lagrange multiplier, negative kinetic sector, trace projection, discrete charge quantization or nonlocal interaction is added. The comparison remains in the Gaussian phase, not an uncomputed strongly interacting phase transition.

## 2. Why the finite penalty does not generate the constraint

DERIVED: use a unit-normalized transverse trace polarization $h=tP/\sqrt2$, $P=I-kk^T/k^2$. Then $|C|=\sqrt2 k^2|t|$. Its canonical scalar Hamiltonian is

$$H_{\rm tr}=\tfrac U2p_t^2+\tfrac12(\kappa+2M)k^4t^2,$$

so

$$\omega_{\rm tr}(k)=\sqrt{U(\kappa+2M)}\,k^2.$$

At every finite $M$, this mode remains gapless as $k\to0$. Its canonical pair and pole are still present. The two tensor modes retain $\omega^2=U\kappa k^4$. The penalty neither supplies a first-class constraint nor changes tensor dispersion to linear.

For the normalized oscillator ground state, $\hbar=1$,

$$\langle t^2\rangle=\frac U{2\omega_{\rm tr}},\qquad
\langle C^2\rangle=\frac{U k^2}{\sqrt{U(\kappa+2M)}}.$$

Small measured $\langle C^2\rangle$ is therefore not proof that the scalar is absent. It becomes small at long wavelength precisely where $\langle t^2\rangle$ grows and the scalar mode remains soft. Counting only the constraint observable can conceal the retained degree of freedom.

PASS: five penalty coefficients and twenty momenta reproduce the exact quadratic dispersion and variance relation. At $U=\kappa=1$, $k=10^{-3}$ and $M=10^4$, the frequency is $1.41425\times10^{-4}$, with $\langle t^2\rangle\simeq3535.45$ but $\langle C^2\rangle\simeq7.071\times10^{-9}$.

## 3. Finite volume and order of limits

DERIVED continuum periodic-box estimate: $k_{\min}=2\pi/L$. To place even the lowest scalar frequency above a fixed cutoff $\Omega$, one needs

$$M>\tfrac12\left[\frac{\Omega^2}{U k_{\min}^4}-\kappa\right].$$

The required stiffness grows as $L^4$. For $U=\kappa=\Omega=1$ and box lengths $20,40,80,160$, the threshold values are approximately $50.83,820.78,13139.96,210246.82$. A finite box may hide the scalar; increasing volume restores arbitrarily low-frequency scalar excitations for every fixed finite penalty. This is a continuum-box diagnostic, not a full lattice finite-size study.

The infinite-penalty projection at fixed nonzero momentum is a singular limit, not a demonstrated stable finite-coupling emergent phase. This calculation does not forbid all low-energy emergent constraints: discrete microscopic constraint violations can have a nonzero defect gap. That mechanism is not present in this continuous Gaussian $C(h)^2$ oscillator.

## 4. The surface C=0 is not dynamically preserved

DERIVED: with the positive $E:E$ kinetic term, $\dot h=UE$. At a state with $h=0$ and transverse trace momentum $E=P$, the vector Gauss constraint and $C=0$ hold, but

$$\dot C=U(kk:E-k^2\operatorname{tr}E)=-2Uk^2\neq0.$$

The $C^2$ term changes $\dot E$, not this initial $\dot h$. No finite penalty makes $C=0$ an invariant first-class constraint surface. It produces restoring motion after leaving it.

The previous checkpoint showed that adding an exact scalar constraint together with kinetic coefficient $E:E-\frac12(\operatorname{tr}E)^2$ preserves the linear constraints and leaves two physical modes. Using that result here would insert the missing structure rather than show how $H_M$ produces it. We did not repeat those mode-count tests.

## 5. Two apparent repairs that do not settle emergence

DERIVED: a local mass term for the ordinary trace, $(\operatorname{tr}h)^2$, is not invariant under the spatial gauge symmetry, because $\delta\operatorname{tr}h=2\partial_i\xi_i$.

The gauge-invariant transverse trace is $t\propto C/k^2$. A direct mass term for it is proportional to $C(k)C(-k)/k^4$, containing an inverse fourth spatial derivative. It is outside the local penalty ansatz. Introducing auxiliaries or a nonlocal microscopic law would define another candidate and would require its own degrees-of-freedom and locality analysis.

Likewise, a term linear in an independent multiplier $nC$, with integration over $n$ enforcing a delta constraint, imposes the exact constraint. Unless that multiplier sector and its lack of competing terms are derived from the microscopic model, it does not demonstrate the requested emergence. Merely naming a field “lapse” is not the mechanism.

## 6. Dynamic matter exposes the incomplete gauge structure

ASSUMED attempted matter interaction $S_{\rm int}=g\int h_{ij}T^{ij}$, with prescribed external stress at this diagnostic stage. Its variation under spatial tensor gauge transformations is

$$\delta S_{\rm int}=-2g\int\xi_j\partial_iT^{ij}$$

up to boundary terms. Dynamical matter conserves the full stress tensor,

$$\partial_tT^{0j}+\partial_iT^{ij}=0,$$

which does not imply $\partial_iT^{ij}=0$ on its own. The source must be enlarged or transformed consistently; the spatial coupling alone is insufficient for generic matter.

DERIVED explicit counterexample: for a free real Klein–Gordon wave $\phi=\cos(px-\omega t)$, $\omega^2=p^2+m^2$,

$$T^{0x}=-\dot\phi\,\partial_x\phi,\quad
T^{xx}=\tfrac12[\dot\phi^2+(\partial_x\phi)^2-m^2\phi^2].$$

Symbolic differentiation gives $\partial_tT^{0x}+\partial_xT^{xx}=0$ exactly, while each term is generally nonzero. Three numerical evaluations confirm nonzero spatial divergences. A gauge parameter with support where the divergence is nonzero produces a nonzero variation. Including time/shift components and consistent matter transformations can repair this in a larger model; they are additional structure, not already derived by the penalty.

This is a leading source/gauge test, not a computed nonlinear anomaly. It closes the particular spatial-stress-only interaction. It does not assert that all matter couplings to a tensor gauge theory are impossible.

## 7. Local energy algebra is stronger than global energy conservation

DERIVED independently on a fixed flat spatial background: take one canonical scalar with

$$H_m[N]=\tfrac12\int N[\pi^2+c_m^2(\nabla\phi)^2+m^2\phi^2],\qquad
D_m[v]=\int v^i\pi\partial_i\phi.$$

Functional differentiation, with boundary terms controlled, yields

$$\{H_m[N],H_m[M]\}=c_m^2D_m[N\nabla M-M\nabla N].$$

The mass terms cancel. The symbolic one-dimensional periodic example verifies the identity exactly; the same product-rule calculation holds componentwise in higher dimensions.

For independent species, the bracket contains $\sum_a c_a^2D_a[v]$. In this fixed canonical normalization, fitting one common local deformation coefficient $c_g^2\sum_aD_a[v]$ for independently variable species momentum densities requires $c_a^2=c_g^2$. This is a consistency requirement for that common-algebra interpretation, not a claim that arbitrary species speeds cannot occur in any theory.

Global conservation checks use constant smearings and do not test this local algebra. Nor does the flat matter identity establish the full gravitational constraint algebra: the metric-dependent structure functions, gravitational contributions, cross brackets, quantum regularization and nonlinear preservation still need a defined microscopic model. Imposing the full spacetime deformation algebra would be another target assumption rather than an emergence result.

## Branch decision and useful next direction

**Close this finite-penalty Gaussian route.** It has failed a concrete necessary condition before an expensive nonlinear simulation is justified. Keep the calculation as a counterexample: a small constraint variance and a clean finite-box spectrum can give a false impression of successful emergence.

Do not claim that emergence itself is ruled out. A distinct candidate would need a demonstrable low-energy constraint sector—for example, a microscopic charge/defect mechanism with an actual finite gap—and a derivation of its matter transformations. It must then pass the two-mode, linear-dispersion and local-preservation gates already identified. The source, state space and regulator must be specified before moving on to a claimed gravitational propagator.

No claim of novel mathematics is made. The result is a bounded rejection of our explicit candidate using known consistency tools and reproducible calculations. No user input is necessary to close this branch. A different microscopic candidate must be labeled as such instead of silently repairing this Hamiltonian with Einstein's constraints.

## Reproduction

### check.py

```python
import numpy as np
import sympy as s
# Reduced three-mode Gaussian candidate: two TT modes and one transverse trace.
U=1.;kap=1.
for penalty in [0.,1.,10.,100.,1e4]:
 coeff=np.sqrt(U*(kap+2*penalty))
 ks=np.array([.001,.002,.004,.008])
 ws=coeff*ks**2
 assert abs(np.polyfit(np.log(ks),np.log(ws),1)[0]-2)<1e-12
 assert ws[0]>0 and ws[0]<.02
 # For normalized transverse trace t: C=-sqrt(2) k² t.
 for k,w in zip(ks,ws):
  vart=U/(2*w);varC=2*k**4*vart
  assert np.isclose(varC,U*k*k/coeff)
 print('penalty, trace frequency at k=.001, <t²>, <C²>:',penalty,ws[0],U/(2*ws[0]),U*.001**2/coeff)
# Finite volume can hide scalar, but required penalty grows as L^4.
cut=1.;required=[]
for L in [20.,40.,80.,160.]:
 kmin=2*np.pi/L;M=(cut**2/(U*kmin**4)-kap)/2
 required.append(M)
 assert np.isclose(U*(kap+2*M)*kmin**4,cut**2)
print('Finite-volume required M:',required)
assert np.isclose((required[3]+.5)/(required[2]+.5),16.)
# Hamiltonian flow at C=0 need not preserve C for positive E:E kinetics.
k=np.array([0.,0.,.3]);P=np.eye(3)-np.outer(k,k)/(k@k)
h=np.zeros((3,3));E=P
C=lambda a:k@a@k-(k@k)*np.trace(a)
assert C(h)==0 and abs(C(E)+2*(k@k))<1e-14
for M in [1.,100.,1e6]:
 # Penalty affects Edot, but not hdot at this initial condition.
 hdot=E
 assert abs(C(hdot))>.1
print('PASS: finite penalty leaves scalar oscillator and does not preserve C=0 as a constraint surface.')
# Dynamic matter Ward identity, free Klein-Gordon traveling wave.
x,t,m,p=s.symbols('x t m p',real=True,positive=True);w=s.sqrt(p*p+m*m)
phi=s.cos(p*x-w*t);pi=s.diff(phi,t);dx=s.diff(phi,x)
momentum=-pi*dx;stress=(pi*pi+dx*dx-m*m*phi*phi)/2
spatial=s.simplify(s.diff(stress,x));temporal=s.simplify(s.diff(momentum,t))
assert s.simplify(spatial+temporal)==0
for mass,kv,xx,tt in [(1.,1.,.2,.1),(.3,2.,.1,.2),(2.,.7,.4,.1)]:
 v=float(spatial.subs({m:mass,p:kv,x:xx,t:tt}))
 assert abs(v)>1e-3
 print('Matter spatial stress divergence:',v)
print('PASS: exact matter stress conservation requires momentum flow; spatial h_ij coupling alone is not gauge invariant for this matter.')
```

### local_algebra.py

```python
import sympy as s
x=s.symbols('x',real=True);cs,mass=s.symbols('c m',positive=True,real=True)
# Periodic explicit smooth field, momentum and smearing functions.
phi=s.sin(x)+s.cos(2*x)/3;pi=s.cos(x)+s.sin(3*x)/5
N=1+s.sin(x)/4;M=s.cos(2*x)+s.sin(3*x)/7
# Continuum functional derivatives, evaluated on explicit configurations.
dphiN=-cs**2*s.diff(N*s.diff(phi,x),x)+N*mass**2*phi
dphiM=-cs**2*s.diff(M*s.diff(phi,x),x)+M*mass**2*phi
bracket=s.expand(dphiN*M*pi-N*pi*dphiM)
target=cs**2*pi*(N*s.diff(M,x)-M*s.diff(N,x))*s.diff(phi,x)
assert s.simplify(s.expand(bracket-target))==0
assert s.simplify(s.diff(bracket,mass))==0
# Independent matter species must fit the same shift generator coefficient.
D1,D2,c1,c2,cg=s.symbols('D1 D2 c1 c2 cg',real=True)
res=(c1*c1-cg*cg)*D1+(c2*c2-cg*cg)*D2
assert s.diff(res,D1)==c1*c1-cg*cg
assert s.diff(res,D2)==c2*c2-cg*cg
print('PASS exact smeared energy bracket: {H[N],H[M]}=c² D[N Mprime-M Nprime]; mass cancels.')
print('Common local deformation coefficient requires equal c² for independently variable matter momentum densities.')
# Local gauge-invariant scalar mass obstruction: C(k)= -sqrt(2) k² t.
k,mu,Mp=s.symbols('k mu M',positive=True)
assert s.simplify((Mp*(s.sqrt(2)*k*k)**2)/(2*k**4)-Mp)==0
print('A trace mass written using C requires inverse fourth spatial derivative, outside the local penalty ansatz.')
```
