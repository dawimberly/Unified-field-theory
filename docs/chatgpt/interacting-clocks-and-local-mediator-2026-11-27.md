# Interacting clocks, a local mediator, and particle-release timing

2026-11-27. Continues relational-clock-candidate-2026-11-27.md. The user has authorized explicit provisional microscopic candidates. This batch supplies interaction rules and distinguishes consequences of those rules from an emergence derivation. No paid compute or repository mutation.

## Outcome

DERIVED/REPRODUCED: a specified energy coupling changes relational clock rates. It does not determine its own sign, strength, distance dependence or universality.

DERIVED: a stable finite scalar mediator with bounded probe energies generates an attractive energy–energy interaction by exact elimination in fixed energy sectors. Its static Green function tends to $1/(4\pi r)$ on an assumed three-dimensional cubic lattice. This derives the spatial profile within a specified scalar toy; it does not derive Einstein gravity, the spatial dimension or the coupling to total energy.

DERIVED: a common time rescaling changes decay rates and reference frequencies together. It leaves $\Gamma/\omega$ unchanged. Thus a nearby-mass change in particle release is not an additional effect if it is only the same clock rescaling seen by every local process.

## Primary sources inspected

CITED: Smith and Ahmadi, Quantizing time: Interacting clocks and systems, Quantum 3 (2019) 160, https://arxiv.org/pdf/1712.00081, https://doi.org/10.22331/q-2019-07-08-160. Read the constrained-system setup and section 4.2 in full. Their gravitational example *assumes* a Newtonian energy–energy interaction; the resulting modified relational Hamiltonian does not derive Newton's law. Their general interactions need not reduce to the commuting toy below.

CITED: Michta and Slade, Asymptotic behaviour of the lattice Green function, author manuscript https://arxiv.org/pdf/2101.04717 (v4, June 2022; arXiv record reports acceptance in ALEA). Read the lattice resolvent definition, its normalization and long-distance framework before the Green-function tests. Their normalized lattice Laplacian differs by a factor $2d$ from our unnormalized graph Laplacian; our formulas use the latter. This source supports the mathematical benchmark, not any claim of emergent gravity.

The finite relational-clock checkpoint was read locally. Its finite-spectrum caveats remain in force. No completed regulator pole scans or prior tensor-spectrum tests were repeated.

## 1. Energy-dependent conditional clock dynamics

ASSUMED constraint

$$\mathcal C=H_C+H_S+g H_C H_S,$$

with commuting clock/system operators, real coupling $g$ of inverse-energy dimension and $1+gH_S$ invertible in the selected sector. For an ideal clock representation $H_C=-i\partial_t$,

$$i(1+gH_S)\partial_t\psi=H_S\psi,$$
$$H_{\rm rel}=H_S(1+gH_S)^{-1}.$$

For self-adjoint $H_S$ on the finite spectral sector, $H_{\rm rel}$ is self-adjoint as long as its denominators are nonzero. We restrict to positive denominators when calling the effect a rate rescaling. The ideal continuous clock is a conditional analytic benchmark; it is not an exact globally canonical finite clock.

Finite energy-sector support can instead be constructed algebraically with clock energies $p_j=-E_j/(1+gE_j)$. A history has amplitudes $c_j e^{ip_jt}$ and satisfies the constraint exactly. These generally irregular clock energies do not automatically provide the orthogonal equally spaced ticks of the previous toy. An appropriate clock observable or approximate regime is additional input.

DERIVED exact transition gap:

$$\Delta E_{\rm rel}=\frac{E_2-E_1}{(1+gE_2)(1+gE_1)}.$$

This is nonlinear in the system energy, rather than one energy-independent rescaling of every transition. Expanding gives $H_{\rm rel}=H_S-gH_S^2+O(g^2)$. A singular denominator marks a failure of this clock parametrization/selected sector; it is not evidence of a physical singularity in spacetime.

Changing the energy origin while keeping the other terms of the constraint fixed changes this model. A mere conventional energy shift requires consistently transforming the total constraint and clock terms; one cannot infer a physical dependence on arbitrary labeling from an inconsistent shift.

PASS: 12 conditional evolutions at three couplings, with exact finite-sector constraint residuals, norm conservation and transition-gap identities.

## 2. Nearby energy and quantum branching

ASSUMED a separate probe $A$, environment $B$ and reference clock $C$:

$$\mathcal C=H_C+H_A+H_B+g H_C H_B.$$

When $[H_A,H_B]=0$,

$$H_{AB|C}=(H_A+H_B)(1+gH_B)^{-1}.$$

For an energy eigenstate $E_B$, every transition of $A$ is rescaled by $a_B=(1+gE_B)^{-1}$ relative to $C$. Neither a position nor a distance law occurs in this definition. Choosing $g(r)\propto1/r$ would insert that law. Choosing a Newtonian value imports gravity rather than deriving it; the rate's interpretation also depends on which clock is used as reference.

DERIVED: if $B$ is in a superposition or mixture of conserved energies with probabilities $p_b$, the probe coherence at gap $\Delta E_A$ contains

$$\chi(t)=\sum_b p_b e^{i\Delta E_A t/(1+gE_b)}.$$

A pure coherent joint initial state can become entangled. A diagonal classical mixture can produce the same reduced coherence without that initial purity. Therefore the reduced contrast alone does not distinguish quantum entanglement from classical uncertainty in this example.

For two equally weighted environmental energies, the coherence magnitude is a cosine envelope and has revivals. It is not an irreversible exponential decay. For an initial equal probe superposition, its purity is $(1+|\chi|^2)/2$. PASS: 12 full matrix-exponential evolutions agree with these expressions.

## 3. Deriving an interaction through a local scalar mediator

ASSUMED: a finite graph with unnormalized Laplacian $L$, scalar coordinates $\chi_i$ and conjugate momenta $\Pi_i$, positive $K=\mu^2I+L$ with $\mu>0$, and commuting **bounded** probe energies $E_i$. Let

$$H=\sum_iE_i+\tfrac12\Pi^T\Pi+\tfrac12\chi^TK\chi+J^T\chi,
\qquad J_i=g_iE_i.$$

The $g_i$ and the decision to couple to energy are inputs. The graph and its dimension are also inputs. This is a local scalar interaction on the chosen graph, not a generally covariant gravity theory. Canonical scalar quantum mechanics and ordinary time are assumed; a compatible global relational clock is not silently added to this full interacting graph model.

DERIVED exact fixed-source completion:

$$\tfrac12\chi^TK\chi+J^T\chi
=\tfrac12(\chi+K^{-1}J)^TK(\chi+K^{-1}J)
-\tfrac12J^TK^{-1}J.$$

For conserved probe-energy sectors, oscillator frequencies and their zero-point contribution are unchanged by the displacement. Sector ground energies contain

$$H_{\rm static}=\sum_iE_i-\tfrac12\sum_{ij}g_iE_i\,G_{ij}\,g_jE_j,
\quad G=K^{-1}.$$

The cross contribution for distinct probes is $-g_i g_jG_{ij}E_iE_j$. Same-sign couplings yield an attractive static profile when source positions can be compared in the chosen geometry. Probe-position motion and a dynamical force calculation would require adding position variables; here the sites are fixed.

Since $K$ is a positive massive graph Laplacian, its inverse has nonnegative entries on a connected finite graph. At fixed finite graph, bounded probe energies keep the negative displacement shift bounded, so this toy has a lower-bounded Hamiltonian. Extending the same coupling to arbitrary unbounded matter energy is not covered: the negative quadratic energy term can create an instability and requires a separate completion.

For a two-level probe $i$ with gap $\epsilon_i$ and another fixed source $j$, the neighbor contribution to its transition gap is

$$\delta\epsilon_i^{(j)}=-g_i g_j G_{ij}E_j\epsilon_i.$$

There is also a local self term $-g_i^2G_{ii}\epsilon_i^2/2$ for levels zero and $\epsilon_i$. It must be retained or included in an explicitly calibrated local transition; it is not absent. The neighbor shift follows from the same conservative energy interaction as the static cross term.

PASS: four source sectors and twelve additional random-coordinate square-completion identities. A 12-site example gives neighbor-induced gap shift $-0.00304505654$ in the stated dimensionless units. This is a toy result, not a prediction for tungsten or an atom.

## 4. Distance law from the specified lattice

DERIVED for the infinite cubic lattice in unit lattice spacing:

$$G_\mu(\mathbf r)=\int_0^\infty dt\,e^{-\mu^2t}
\prod_{a=1}^3[e^{-2t}I_{|r_a|}(2t)].$$

This is the heat-kernel representation of $(\mu^2+L)^{-1}$; the integration variable is a mathematical heat-kernel parameter, not physical clock time. For $1\ll r$ near the massless regime,

$$G_\mu(r)\simeq\frac{e^{-\mu r}}{4\pi r}.$$

PASS ten independent improper integrals: at axis distances $4,8,16,32$, the ratios $4\pi rG_0(r)$ are $1.01982970,1.00410804,1.00098785,1.00024483$. Three non-axis checks approach the same isotropic form. Three $\mu=0.1$ checks agree with the continuum Yukawa approximation to within $2.83\%$.

A finite periodic massless graph has a zero mode; it cannot be inverted for a net source without a boundary, neutrality or another prescription. The infinite three-dimensional massless static Green function exists, but this is not proof that all infinite-volume quantum displaced vacua remain in one Fock representation. We use finite $\mu>0$ for the explicit positive quantum toy and the massless integral as a mathematical distance-law benchmark. Orders of limits and infrared sectors remain separate.

The $1/r$ law comes from an assumed three-dimensional Laplacian. It does not solve the previous graph dimension-selection problem. The mediator is one scalar degree of freedom, not helicity two. Coupling only to site energy in a preferred canonical frame does not establish Lorentz covariance or coupling to the full relativistic stress tensor.

A scalar mass term is allowed by this definition. A constant shift of $\chi$ changes the source coupling by a constant times $\sum_i g_iE_i$, so an unbroken shift symmetry cannot simply be invoked to protect masslessness with arbitrary nonzero total energy source. No radiative mass calculation or protected long-range limit is claimed.

## 5. Consequence for the do-si-do release hypothesis

ASSUMED for this diagnostic only: all local dynamics, including the bath/readout used for the decay experiment, share the same positive clock-rate factor $a$. A full Hamiltonian time reparametrization is $H'=aH$, hence $U'(t)=U(at)$. Any physical decay law described using the original proper clock is read at the shifted argument.

DERIVED: if an exponential regime has rate $\Gamma$ and a reference clock has frequency $\omega$, then

$$\Gamma'=a\Gamma,\quad\omega'=a\omega,\quad
\frac{\Gamma'}{\omega'}=\frac{\Gamma}{\omega}.$$

The same follows in a Markov amplitude-damping description by rescaling the entire generator: $H'=aH$ and jump operator $L'=\sqrt aL$, giving $\mathcal L'=a\mathcal L$. This is a coordinate/time-change identity, not an independent derivation of a microscopic decay channel or a proof of the Markov approximation.

PASS twelve open-system histories and four exact generator-rescaling identities. Rescaling just a particle Hamiltonian while holding its physical bath fixed is a different interaction model and need not preserve the ratio.

Thus a nearby-source release effect measured against a co-located clock must change a dimensionless observable, such as $\Gamma/\omega$, to go beyond common time rescaling. This calculation neither predicts nor excludes such an intrinsic change. It identifies what the extra coupling must actually do. The earlier topology/stationarity limitations of Candidate 0 still apply; no metastable knot width is assigned here.

## 6. Branch decisions and next work

Close: treating an assumed energy–energy clock coupling as a derivation of Newton's law; interpreting finite-environment dephasing as irreversible particle release; treating common time rescaling as an additional locally measurable decay effect; identifying a scalar $1/r$ interaction with Einstein gravity.

Keep open as explicit benchmarks: finite interacting clock sectors, a positive scalar mediator with bounded probe energies, and a dimensionless release/clock comparison. These let a future microscopic proposal be tested without moving the missing physics into an undefined coupling.

Next discriminating target: derive a symmetry-protected tensor response or demonstrate an obstruction in a fully stated candidate. A different bounded target is graph phase selection beyond valence. Additional scalar-potential fits cannot meet the spin-two requirement. User input is not required for ordinary provisional calculations; the standing authorization covers comparing and rejecting these assumptions.

## Reproduction scripts

### check.py

```python
import numpy as np
from scipy.linalg import expm
# Analytic commuting clock constraint, finite energy sectors.
E=np.array([0.,.7,1.8]);rng=np.random.default_rng(271127)
for g in [-.2,0.,.3]:
 assert np.min(1+g*E)>0
 p=-E/(1+g*E)
 assert np.max(abs(p+E+g*p*E))<1e-14
 for t in [0.,.3,1.,4.]:
  c=rng.normal(size=3)+1j*rng.normal(size=3);c/=np.linalg.norm(c)
  psi=c*np.exp(1j*p*t);der=1j*p*psi
  assert np.max(abs(1j*(1+g*E)*der-E*psi))<1e-13
  assert abs(np.vdot(psi,psi)-1)<1e-13
  gap=E[2]/(1+g*E[2])-E[1]/(1+g*E[1])
  assert abs(gap-(E[2]-E[1])/((1+g*E[2])*(1+g*E[1])))<1e-14
print('PASS 12 commuting conditional evolutions and exact nonlinear gaps.')
# Clock C interacts with B, probe A is read relative to C.
EA=np.array([0.,1.]);EB=np.array([0.,2.]);initial=np.ones(4)/2
for g in [.05,.2,-.2]:
 rates=1/(1+g*EB)
 H=np.diag(((EA[:,None]+EB[None,:])*rates[None,:]).reshape(-1))
 for t in [.2,1.,3.,7.]:
  v=(expm(-1j*H*t)@initial).reshape(2,2)
  rho=v@v.conj().T
  chi=np.mean(np.exp(1j*t*rates))
  assert abs(rho[0,1]-chi/2)<1e-13
  assert abs(np.trace(rho@rho).real-(1+abs(chi)**2)/2)<1e-13
print('PASS 12 quantum-environment clock coherence and purity comparisons.')
# Positive scalar mediator, exact completion of square for bounded-energy sectors.
N=12;K=np.eye(N)*2.2
for i in range(N):K[i,(i+1)%N]=K[(i+1)%N,i]=-1
G=np.linalg.inv(K);ga=.1;gb=.2
for ea in [0.,1.]:
 for eb in [0.,.7]:
  J=np.zeros(N);J[0]=ga*ea;J[4]=gb*eb
  shift=-G@J;exact=.5*shift@K@shift+J@shift
  assert abs(exact+.5*J@G@J)<1e-14
  for q in [rng.normal(size=N) for _ in range(3)]:
   assert abs((.5*q@K@q+J@q)-(.5*(q+G@J)@K@(q+G@J)-.5*J@G@J))<1e-12
clock_shift=-ga*gb*G[0,4]*.7
print('Mediator example neighbor-induced probe gap shift:',clock_shift)
print('PASS 16 source-sector completion and stationary-energy checks.')
```

### green_check.py

```python
import numpy as np
from scipy.special import ive
from scipy.integrate import quad
# Infinite cubic-lattice resolvent K=mu²+L, heat-kernel representation.
def green(vec,mu=0.):
 def f(t):return np.exp(-mu*mu*t)*np.prod([ive(abs(v),2*t) for v in vec])
 return quad(f,0,np.inf,epsabs=1e-12,epsrel=2e-9,limit=400)[0]
errs=[]
for r in [4,8,16,32]:
 g=green((r,0,0));ratio=4*np.pi*r*g;errs.append(abs(ratio-1))
 print('Massless axis r,G, ratio to 1/(4pi r):',r,g,ratio)
assert all(errs[i+1]<errs[i] for i in range(3)) and errs[-1]<.001
for vec in [(3,4,0),(4,4,4),(8,8,8)]:
 r=np.linalg.norm(vec);ratio=4*np.pi*r*green(vec)
 assert abs(ratio-1)<.03
 print('Nonaxis vector, continuum ratio:',vec,ratio)
for r in [4,8,16]:
 mu=.1;g=green((r,0,0),mu);cont=np.exp(-mu*r)/(4*np.pi*r)
 print('Massive axis, ratio to continuum Yukawa:',r,g/cont)
 assert abs(g/cont-1)<.04
print('PASS: 10 independent infinite-lattice Green integrals; correct scalar 1/r and screened regimes.')
```

### release_check.py

```python
import numpy as np
from scipy.linalg import expm
# A pure common time reparametrization rescales the full generator.
w=1.7;Gamma=.3
H=np.diag([0.,w]);jump=np.array([[0.,np.sqrt(Gamma)],[0.,0.]])
def liouv(H,L):
 I=np.eye(2);D=L.conj().T@L
 return -1j*(np.kron(I,H)-np.kron(H.T,I))+np.kron(L.conj(),L)-.5*(np.kron(I,D)+np.kron(D.T,I))
A=liouv(H,jump);rho=np.array([[.5,.5],[.5,.5]],complex).reshape(-1,order='F')
for a in [.7,.95,1.05,1.3]:
 Aa=liouv(a*H,np.sqrt(a)*jump)
 assert np.max(abs(Aa-a*A))<1e-14
 for t in [.2,1.,4.]:
  assert np.max(abs(expm(Aa*t)@rho-expm(A*(a*t))@rho))<1e-13
 assert abs((a*Gamma)/(a*w)-Gamma/w)<1e-14
print('PASS: 12 open-system histories; common clock rescaling preserves Gamma/omega.')
```
