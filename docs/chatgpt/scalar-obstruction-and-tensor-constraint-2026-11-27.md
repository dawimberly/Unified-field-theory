# Scalar obstruction and the missing tensor constraint

2026-11-27. Continues interacting-clocks-and-local-mediator-2026-11-27.md. Goal: test the scalar candidate against relativistic stress sources, then inspect a specific tensor-gauge alternative. These are conditional necessary-condition calculations. No new microscopic derivation of Einstein gravity is claimed.

## Results

DERIVED: the previous healthy scalar mediator cannot reproduce the Einstein massless exchange numerator for arbitrary conserved energy, pressure and momentum-flow sources. This is a tensor-structure obstruction, not a bad choice of distance law. Matching resting masses cannot fix it.

REPRODUCED: a spatial symmetric tensor with vector Gauss constraints and a positive curvature-squared Hamiltonian has three physical modes and quadratic dispersion. It supplies two tensor polarizations plus a scalar, not the two linearly dispersing Einstein graviton modes.

DERIVED within a specified parity-even rotational quadratic ansatz: the local two-spatial-derivative gauge-invariant potential has opposite signs on the transverse trace and the two traceless modes. Appending it to the positive three-mode model cannot give all three healthy linearly dispersing modes at arbitrarily small momentum.

REPRODUCED/DERIVED target: a local scalar Hamiltonian constraint, together with the corresponding trace-subtracted kinetic term, removes that scalar and preserves two healthy linear modes. The needed coefficient follows from constraint preservation. This identifies what the microscopic model would need to generate; imposing it is not generating it.

## Primary literature and scope

CITED: Deser, Self-Interaction and Gauge Invariance, Gen. Rel. Grav. 1 (1970) 9, author reprint https://arxiv.org/pdf/gr-qc/0411023. Read the linear spin-two equations and first-order self-coupling argument. Its conclusion starts with a massless spin-two gauge field and appropriate locality/consistency assumptions; it does not derive that field from a scalar fabric.

CITED: Weinberg, Photons and gravitons in S-matrix theory: derivation of charge conservation and equality of gravitational and inertial mass, Phys. Rev. 135 (1964) B1049, DOI https://doi.org/10.1103/PhysRev.135.B1049. The publisher fulltext route failed. The original article's text was accessible as an OCR reproduction at https://paperzz.com/doc/8233039/photons-and-gravitons-in-s-matrix-theory; read the premises and gauge/soft-pole discussion. OCR is imperfect, so no numerical normalization is taken from its corrupted equations. The gauge-consistency calculation below states its own convention explicitly. The theorem presumes an appropriate Lorentz-invariant factorizing S matrix and a massless helicity-two state; it does not establish that the state exists.

CITED: Xu, Gapless bosonic excitation without symmetry breaking: An algebraic spin liquid with soft gravitons, Phys. Rev. B 74 (2006) 224433, https://doi.org/10.1103/PhysRevB.74.224433, author manuscript https://arxiv.org/pdf/cond-mat/0609595. Read the three-dimensional constraints, curvature/double-curl Hamiltonian and mode discussion. This publication contains three branches and quadratic dispersion. Our isotropic Gaussian tensor Hamiltonian is a simplified diagnostic of that structure, not a calculation of the entire compact lattice phase diagram.

Also consulted the opening leading-soft formula in Cachazo and Strominger, https://arxiv.org/pdf/1404.4091, as a supplementary convention check. No subleading soft result is used. Will's 2014 review https://arxiv.org/pdf/1403.7377 was opened for context but is not the primary evidence for the tests.

All tests follow inspection of the relevant primary source. Earlier scalar Green-function integrations and pole inventories are not repeated.

## 1. Conserved-source exchange gate

ASSUMED target: four-dimensional linear massless Einstein exchange between conserved symmetric sources, mostly-minus metric. Strip the common propagator, coupling and overall phase. Its source numerator is

$$\mathcal B_2(T,S)=T^{\mu\nu}S_{\mu\nu}-\tfrac12 T^\mu{}_{\mu}S^\nu{}_{\nu}.$$

Take spacelike static transfer along $z$, so conservation requires $T^{z\nu}=S^{z\nu}=0$. Define energy source $E=\operatorname{diag}(1,0,0,0)$ and transverse pressure source $P=\operatorname{diag}(0,1,1,0)$. On their span,

$$[\mathcal B_2]_{E,P}=\begin{pmatrix}1/2&1\\1&0\end{pmatrix},\qquad \det=-1.$$

A single real scalar linearly coupled to one real source functional $J=a\rho+bp$ has factorized numerator $J(T)J(S)$, rank at most one. No adjustment of $a,b$ reproduces this rank-two indefinite block.

More generally, independent healthy scalar mediators with positive static inverse kinetic matrix give a positive-semidefinite Gram form in the source couplings, apart from the shared overall attractive-energy sign. They cannot reproduce this indefinite Einstein numerator for all sources. This argument concerns ordinary propagating scalars with real linear couplings and positive static kernels. It does not exclude additional gauge constraints, vectors, tensor modes, nonlocal singular source maps or a different physical definition. Negative-norm scalar exchanges would change the premise rather than repair the healthy model.

The indefinite conserved *off-shell* Einstein source numerator is not itself a graviton ghost. Gauge fields include constrained/nonradiative components; physical on-shell polarizations and their norm are a different test.

PASS: the full six-dimensional static conserved-source block has eigenvalues $(-1,-1,-1/2,1,1,1)$ in the stated Frobenius-orthonormal basis. No sign of a physical Hilbert-space norm is inferred from these virtual-source eigenvalues.

## 2. Light beams expose the mismatch without pressure fitting

Take null beam stress $T=\rho\ell\ell$, $\ell=(1,\mathbf n)$, $|\mathbf n|=1$. Choose both beam directions in the transverse $xy$ plane, so conservation at the stated transfer is maintained. For another direction $\mathbf m$,

$$\mathcal B_2(T,S)=\rho\rho'(1-\mathbf n\cdot\mathbf m)^2.$$

It vanishes for parallel null beams and is $4\rho\rho'$ for opposite beams. These are leading conserved-source exchange numerators, not a full finite beam trajectory simulation.

The previous preferred-frame energy scalar has a numerator proportional to $T^{00}S^{00}$ and gives the same result at every angle. Calibrating it to resting masses yields $\mathcal B_E=\tfrac12T^{00}S^{00}$ in our normalization. A resting mass coupled to a beam has Einstein numerator $1$ for unit densities, while this scalar gives $1/2$.

A derivative-free Lorentz-scalar coupling linear in $T$, with no extra background tensors, is proportional to its trace. Classical null radiation is traceless; that scalar has zero leading beam coupling. This statement does not erase quantum trace anomalies or direct higher-derivative photon couplings; those introduce separate operators and do not fix this arbitrary-source leading pole by themselves. Conserved-source contractions $q_\mu q_\nu T^{\mu\nu}$ vanish.

PASS five beam angles and four active boosts orthogonal to the transfer. The Einstein dust self-contraction stays $1/2$ under these boosts. The fixed-frame energy-only scalar changes by $\gamma^4$. A physical preferred frame can be encoded covariantly using an additional vector, but then boost-independent infrared gravity has not been recovered.

**Close the earlier scalar candidate as the full Einstein interaction.** Keep it only as a scalar-force/clock benchmark. A $1/r$ profile and an energy-dependent clock shift are insufficient.

## 3. Conditional universality test

ASSUMED soft helicity-two emission with factorizing external-leg poles has leading factor

$$S_{\rm soft}=\sum_a\eta_a\kappa_a
\frac{p_a^\mu p_a^\nu\epsilon_{\mu\nu}}{p_a\cdot q},$$

where $\eta_a$ is positive for outgoing and negative for incoming legs. Under $\delta\epsilon_{\mu\nu}=q_\mu\xi_\nu+q_\nu\xi_\mu$,

$$\delta S_{\rm soft}=2\xi_\nu\sum_a\eta_a\kappa_a p_a^\nu.$$

Common $\kappa_a$ cancels by energy-momentum conservation. Species-dependent couplings generally fail. PASS twelve elastic two-species scattering controls: equal couplings cancel to numerical precision; a 2% species mismatch leaves a nonzero weighted momentum sum. This is a simple illustration, not a new proof of the full theorem or evidence for a graviton in the graph model. The coupling must also include the gravitational field's own energy in a consistent nonlinear completion, as Deser's analysis motivates under its premises.

## 4. Tensor candidate with only spatial gauge constraints

ASSUMED continuum long-wavelength Gaussian benchmark in three spatial dimensions: symmetric canonical tensors $h_{ij},E_{ij}$, vector constraints $G_j=\partial_iE_{ij}=0$, gauge variation $\delta h_{ij}=\partial_i\xi_j+\partial_j\xi_i$, and positive Hamiltonian

$$H_0=\frac U2\int E:E+\frac\kappa2\int B:B,\qquad
B_{ij}=\epsilon_{iab}\epsilon_{jcd}\partial_a\partial_c h_{bd},\quad U,\kappa>0.$$

These fields, constraints, ordinary quantum mechanics and underlying space are inputs in this diagnostic. We do not claim to have derived a new lattice model producing them.

At nonzero momentum, six canonical pairs minus three first-class constraints leave three physical canonical pairs. In a transverse representative, the remaining $2\times2$ symmetric tensor has two traceless polarizations and one trace mode. The double curl has squared magnitude $k^4$ on all three. Therefore

$$\omega^2=U\kappa k^4.$$

There are tensor-shaped waves, but their low-momentum speed tends to zero and an extra scalar remains. Counting two familiar tensor patterns is not a complete spectrum test.

PASS ten generic momentum directions and thirty gauge variations: gauge variations are annihilated, the reduced Gauss-law space has dimension three, and the curvature-square operator has three eigenvalues $k^4$.

## 5. Can a simple two-derivative term restore relativistic waves?

DERIVED within an explicit ansatz: write the most general parity-even, rotationally invariant, local homogeneous two-derivative symmetric operator as

$$\mathcal O h=a k^2h+b[k(k^Th)+(hk)k^T]+c\,kk^T\operatorname{tr}h
+dI(k^Thk)+eIk^2\operatorname{tr}h.$$

Self-adjointness gives $c=d$. Requiring $\mathcal O(k\xi^T+\xi k^T)=0$ gives

$$b=-a,\quad c=d=a,\quad e=-a.$$

Thus the operator is unique up to scale in this ansatz. On transverse tensors it is

$$\mathcal O h=a k^2[h-P\operatorname{tr}h],\quad P=I-kk^T/k^2.$$

Its two traceless eigenvalues are $+ak^2$ and its trace eigenvalue is $-ak^2$. Adding this potential to $H_0$, while retaining positive $E:E$ kinetics and no further constraint, gives schematically

$$\omega_{TT}^2=U(\kappa k^4+a k^2),\qquad
\omega_{\rm trace}^2=U(\kappa k^4-a k^2).$$

For positive $a$ the trace is unstable at sufficiently small nonzero $k$; negative $a$ destabilizes the two tensor modes instead. Higher-gradient $k^4$ terms cannot cure the arbitrarily low-$k$ sign. At $a=0$ the model retains quadratic dispersion. This closes the simple parity-even two-derivative deformation of this three-mode Gaussian model, not every tensor phase or emergent-gravity theory. Finite volumes can hide long-wavelength instabilities if they exclude the affected momenta; that is not an infinite-volume cure.

PASS symbolic coefficient solution and numerical reduced eigenvalues in ten generic directions. The result is an ansatz-level algebraic obstruction, not a claim that this derivation or the conformal sign is new to the literature.

## 6. The missing scalar constraint and kinetic coefficient

ASSUMED an additional local scalar constraint

$$C=\partial_i\partial_jh_{ij}-\nabla^2\operatorname{tr}h=0.$$

In Fourier conventions an overall sign may be reversed; use $C=kk:h-k^2\operatorname{tr}h$. It sets the transverse trace to zero. To remain a first-class constraint under evolution, consider kinetic Hamiltonian

$$H_K=\tfrac12\int[E:E-\lambda(\operatorname{tr}E)^2].$$

DERIVED:

$$\dot C=k_i k_jE_{ij}+(2\lambda-1)k^2\operatorname{tr}E.$$

On the vector constraint surface $k_iE_{ij}=0$, preserving $C$ without imposing an additional second-class trace condition requires $\lambda=1/2$ within this kinetic ansatz. For that value $\dot C=k_jG_j$. The linear brackets $\{C,G_j\}$ vanish, while gauge invariance of the potential preserves $G_j$.

Four independent first-class constraints on six canonical pairs leave two physical canonical pairs. On a transverse-traceless gauge slice the trace-subtracted kinetic form is positive, and the two-derivative potential gives two positive eigenvalues $k^2$ with suitable overall sign: ordinary linear wave dispersion. An apparently negative trace term before constraint reduction is not itself a physical ghost here; the constraint and its gauge direction remove that sector.

PASS ten momenta: linear first-class brackets, constraint preservation at $\lambda=1/2$, two-dimensional physical slice and its positive kinetic/potential forms. Positive $E:E$ kinetics alone fails preservation of the added scalar constraint, explicitly checked on a transverse trace momentum.

This is the familiar linearized gravitational constraint structure, used as a target. Adding $C$ and its multiplier by hand does not establish that a microscopic graph, scalar or stochastic process generates it. Our relational-clock construction also does not automatically supply a local scalar constraint for a spatial tensor field. Nonlinear closure, a common matter metric, a protected massless pole and a physical regulator/measure remain unproved.

## 7. Research decision

The strongest new constraint on the project is structural: this tensor alternative needs the local scalar/time constraint as well as spatial gauge redundancy. Merely changing scalar forces into tensor-shaped oscillations fails the mode count or dispersion/stability checks.

Retire further attempts to tune the already specified scalar mediator into Einstein gravity. Keep scalar exchange as a bounded test channel. For the tensor route, a meaningful next microscopic candidate must explain the extra scalar constraint and its compatible kinetic term, or provide another controlled mechanism eliminating the scalar while retaining healthy linear tensor waves. Postulating the full Einstein action would reproduce the target but would not meet the user's emergence goal.

No creative input is needed for the next bounded derivation: test a proposed local energy constraint against matter coupling and nonlinear preservation, keeping explicit which parts are assumed and which follow. No paid compute, empirical prediction, automated background run or repository push is claimed.

## Reproduction scripts

### check.py

```python
import numpy as np
eta=np.diag([1.,-1.,-1.,-1.])
def trace(T):return np.sum(eta*T)
def GR(T,S):return np.einsum('ab,ac,bd,cd',T,eta,eta,S)-.5*trace(T)*trace(S)
def energy(T,S):return .5*T[0,0]*S[0,0] # Dust-calibrated normalization.
def scalartrace(T,S):return .5*trace(T)*trace(S)
E=np.diag([1.,0.,0.,0.]);P=np.diag([0.,1.,1.,0.])
B=np.array([[GR(X,Y) for Y in [E,P]] for X in [E,P]])
assert np.allclose(B,[[.5,1.],[1.,0.]]) and np.linalg.det(B)<0
print('Conserved energy/transverse-pressure block:',B.tolist(),'det=',np.linalg.det(B))
basis=[]
for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]:
 T=np.zeros((4,4));T[i,j]=T[j,i]=1 if i==j else 1/np.sqrt(2);basis.append(T)
Q=np.array([[GR(X,Y) for Y in basis] for X in basis]);ev=np.linalg.eigvalsh(Q)
assert np.allclose(ev,[-1.,-1.,-.5,1.,1.,1.])
print('Full static conserved-source block eigenvalues:',ev.tolist())
# Null beams transverse to a static z-directed momentum transfer.
L=np.array([1.,1.,0.,0.]);T=np.outer(L,L)
for angle in [0.,np.pi/6,np.pi/3,np.pi/2,np.pi]:
 n=np.array([1.,np.cos(angle),np.sin(angle),0.]);S=np.outer(n,n)
 assert abs(GR(T,S)-(1-np.cos(angle))**2)<1e-13
 assert abs(scalartrace(T,S))<1e-13
 print('Beam angle, GR numerator, energy scalar:',angle,GR(T,S),energy(T,S))
assert abs(GR(E,T)-1)<1e-14 and energy(E,T)==.5 and scalartrace(E,T)==0
# Lorentz boost orthogonal to qz retains conservation and q0=0.
for beta in [.1,.3,.6,.8]:
 gamma=1/np.sqrt(1-beta*beta);boost=np.eye(4)
 boost[0,0]=boost[1,1]=gamma;boost[0,1]=boost[1,0]=gamma*beta
 assert np.max(abs(boost.T@eta@boost-eta))<1e-14
 boosted=boost@E@boost.T
 assert abs(GR(boosted,boosted)-.5)<1e-12
 assert abs(energy(boosted,boosted)/.5-gamma**4)<1e-12
print('PASS stress-source matrix, 5 beam-angle checks, light/dust comparisons and 4 active boosts.')
# Conditional soft graviton gauge consistency, elastic two-species scattering.
for theta in np.linspace(.1,2.8,12):
 E0=np.sqrt(2.)
 momenta=np.array([[E0,1.,0.,0.],[E0,-1.,0.,0.],[E0,np.cos(theta),np.sin(theta),0.],[E0,-np.cos(theta),-np.sin(theta),0.]])
 signs=np.array([-1.,-1.,1.,1.])
 universal=np.sum(signs[:,None]*momenta,axis=0)
 unequal=np.sum((signs*np.array([1.,1.02,1.,1.02]))[:,None]*momenta,axis=0)
 assert np.linalg.norm(universal)<1e-14 and np.linalg.norm(unequal)>1e-4
print('PASS 12 soft gauge-consistency controls: universal coupling cancels; unequal species couplings do not.')
```

### tensor_check.py

```python
import numpy as np
import sympy as s
from scipy.linalg import null_space
# General parity-even, rotational, local, self-adjoint 2-derivative operator.
a,b,c,d,e=s.symbols('a b c d e');k=s.Matrix([1,2,3]);I=s.eye(3)
def operator(h):
 return a*(k.dot(k))*h+b*(k*(h*k).T+(h*k)*k.T)+c*(k*k.T)*s.trace(h)+d*I*(k.dot(h*k))+e*I*(k.dot(k))*s.trace(h)
eq=[]
for j in range(3):
 xi=s.eye(3)[:,j];h=k*xi.T+xi*k.T
 eq.extend(list(operator(h)))
eq.append(c-d)
sol=s.solve(eq,[b,c,d,e],dict=True)
assert sol==[{b:-a,c:a,d:a,e:-a}]
print('Unique operator coefficients:',sol)
# Six-component orthonormal tensor basis.
basis=[]
for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]:
 h=np.zeros((3,3));h[i,j]=h[j,i]=1 if i==j else 1/np.sqrt(2);basis.append(h)
pack=lambda h:np.array([np.sum(h*x) for x in basis])
rng=np.random.default_rng(271127)
for n in range(10):
 kv=rng.normal(size=3);kv/=np.linalg.norm(kv);kv*=rng.uniform(.2,2.);k2=kv@kv
 C=np.array([[0,-kv[2],kv[1]],[kv[2],0,-kv[0]],[-kv[1],kv[0],0]])
 M=np.column_stack([pack(C@h@C.T) for h in basis])
 Gauss=np.column_stack([h@kv for h in basis]);Q=null_space(Gauss)
 assert Q.shape==(6,3)
 assert np.max(abs(Q.T@M.T@M@Q-k2*k2*np.eye(3)))<1e-12
 def O(h):
  v=h@kv;return k2*h-np.outer(kv,v)-np.outer(v,kv)+np.outer(kv,kv)*np.trace(h)+np.eye(3)*(kv@h@kv-k2*np.trace(h))
 Omat=np.column_stack([pack(O(h)) for h in basis])
 ev=np.linalg.eigvalsh(Q.T@Omat@Q)
 assert np.allclose(ev,[-k2,k2,k2])
 for j in range(3):
  xi=np.eye(3)[j];hg=np.outer(kv,xi)+np.outer(xi,kv)
  assert np.linalg.norm(M@pack(hg))<1e-12 and np.linalg.norm(O(hg))<1e-12
 print('k², reduced curvature-square eigenvalues, two-derivative eigenvalues:',k2,np.linalg.eigvalsh(Q.T@M.T@M@Q).tolist(),ev.tolist())
for c2 in [-.1,.1]:
 k=.01
 vals=np.array([-1,1,1])*c2*k*k+k**4
 assert vals.min()<0
print('PASS: 10 directions, 30 gauge variations, 3 physical modes, z=2 curvature-square spectrum, and unavoidable low-k instability of this z=1 deformation.')
```

### constraint_check.py

```python
import numpy as np
from scipy.linalg import null_space
basis=[]
for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]:
 h=np.zeros((3,3));h[i,j]=h[j,i]=1 if i==j else 1/np.sqrt(2);basis.append(h)
pack=lambda h:np.array([np.sum(h*x) for x in basis]);tr=pack(np.eye(3))
rng=np.random.default_rng(271127)
for j in range(10):
 k=rng.normal(size=3);k2=k@k
 G=np.column_stack([h@k for h in basis]);C=pack(np.outer(k,k)-k2*np.eye(3))
 # First-class C,G brackets vanish.
 assert np.max(abs(C@G.T))<1e-13
 M=np.eye(6)-.5*np.outer(tr,tr)
 # {C,Hkin}=k dot G, without extra secondary trace constraint.
 assert np.max(abs(C@M-k@G))<1e-13
 QT=null_space(np.vstack([G,tr]))
 assert QT.shape==(6,2)
 assert np.max(abs(QT.T@M@QT-np.eye(2)))<1e-13
 def O(h):
  v=h@k;return k2*h-np.outer(k,v)-np.outer(v,k)+np.outer(k,k)*np.trace(h)+np.eye(3)*(k@h@k-k2*np.trace(h))
 Op=np.column_stack([pack(O(h)) for h in basis])
 assert np.max(abs(G@Op))<1e-12
 assert np.max(abs(QT.T@Op@QT-k2*np.eye(2)))<1e-12
 # Positive E:E kinetic without the trace subtraction fails scalar-constraint preservation.
 E=np.eye(3)-np.outer(k,k)/k2
 assert np.linalg.norm(E@k)<1e-13
 assert abs(C@pack(E)+2*k2)<1e-12
print('PASS: 10 momenta, first-class linear constraint brackets, unique lambda=1/2 preservation, and 2 positive linear-wave modes.')
```
