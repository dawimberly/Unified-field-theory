# Explicit microscopic candidates: first discriminating screen

2026-11-27. User authorized constructing and comparing microscopic candidates with new assumptions stated explicitly. These are research toys and necessary-condition checks, not a new theory of gravity. No paid compute or repository mutation.

## What changed

The previous metric-source work stopped at a missing microscopic definition. This batch supplies explicit toy definitions rather than extending the same metric expansion. It compares graph geometry, real-time stochastic relaxation, a Nelson-style Gaussian field reconstruction, and a momentum extension of the stochastic model.

| Candidate | Microscopic rule supplied here | Result of this screen |
|---|---|---|
| A: quantum edge graph | Finite edge-qubit Hilbert space, Hermitian graph Hamiltonian, scalar oscillators on active edges | Positive finite quantum definition available; simple graph energy does not select three-dimensional space |
| B: reversible real-time diffusion | Positive Gaussian Markov process with fixed drift and noise | Matching an equal-time vacuum distribution fails to match real-time quantum correlations |
| C: Gaussian stochastic reconstruction | Forward/backward drift plus explicitly assumed Nelson dynamics and quantum phase rules | Free scalar benchmark can be reconstructed; relativistic vacuum requires spatially nonlocal drift in the stated constant-noise class |
| D: stochastic field with momenta | Local damped wave drift and momentum noise | Oscillatory poles appear; uniform local bath gives thermal covariance rather than quantum vacuum |

The failures are restricted to the explicit definitions. None excludes all graph theories, stochastic mechanics or emergent spacetime. C reproduces known free-field structure under extra assumptions; it is not an independent derivation of quantum mechanics or gravity.

## Literature read before new checks

CITED: Konopka, Markopoulou and Severini, Quantum graphity: a model of emergent locality, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861, DOI https://doi.org/10.1103/PhysRevD.77.104029. Read the graph state space and Hamiltonian sections, valence and closed-path terms. The authors explore emergent locality and a low-dimensional ordered phase; generating three-dimensional space was left open in that work. Our Hamiltonian below is a distinct simplified diagnostic, not their full model.

CITED: Erlich, Stochastic emergent quantum gravity, Class. Quantum Grav. 35 (2018) 245005, https://arxiv.org/pdf/1807.07083, DOI https://doi.org/10.1088/1361-6382/aaeb55. Read sections III–IV: forward/backward diffusion, symmetric stochastic acceleration, phase assumptions, free scalar modes and limitations. The paper uses more structure than an ordinary forward diffusion and discusses hidden nonlocality and measurement concerns. Our Gaussian square-root calculation reproduces a feature of that framework; it is not a novel discovery or a test of every assertion in the paper.

## 1. Candidate A: explicit graph quantum mechanics

ASSUMED: $N$ labeled vertices with edge bits $A_{ij}\in\{0,1\}$, no background embedding, and Hilbert space $(\mathbb C^2)^{\otimes N(N-1)/2}$. Let $d_i=\sum_j A_{ij}$ and $N_3$ count triangles. Define

$$H_G=U\sum_i(d_i-6)^2+W N_3-t\sum_{i<j}\sigma^x_{ij},\qquad U,W>0.$$

This is a finite Hermitian, permutation-invariant operator. The computational basis measure and unitary evolution $e^{-iH_G\tau/\hbar}$ are specified. A quantum time parameter and quantum mechanics are inputs. Space, dimension and metric are not inputs. The integer six is a modeling hypothesis, not a derivation of three dimensions.

Optional real scalar coordinates and momenta at vertices have Hamiltonian

$$H_\phi=\frac12\sum_i[p_i^2+\mu^2\phi_i^2]+\frac K2\sum_{i<j}A_{ij}(\phi_i-\phi_j)^2,\quad \mu>0,K>0.$$

Together with $H_G$ this is bounded below at fixed finite $N$, with the scalar Schrödinger representation on $L^2(\mathbb R^N)$. The graph flip term is bounded; the oscillator sector is confining. This supplies a finite quantum toy, not a diffeomorphism-invariant gravitational measure.

DERIVED exact failure of the proposed classical geometry selection, at $t=0$: two inequivalent graph families both have zero diagonal graph energy.

1. Three-dimensional periodic cubic graph with even side $L\geq6$, $N=L^3$.
2. A ring of $N$ vertices with links at offsets $\pm1,\pm3,\pm5$.

Both are connected, have degree six and are bipartite, hence triangle-free. The ring has a one-dimensional large-scale limit with finite-range links. The cubic graph has a three-dimensional limit. Thus degree selection plus triangle suppression cannot distinguish the dimensions even at their exact diagonal minima. We do not claim that the full $t\neq0$ quantum Hamiltonian leaves their energies equal; quantum mixing could lift the degeneracy and must be computed if used.

Their unweighted Laplacian gaps are

$$\lambda_{\rm ring}(k)=4\sum_{r=1,3,5}\sin^2(\pi r k/N),\quad k=1,\ldots,N-1,$$
$$\lambda_{\rm cube,gap}=4\sin^2(\pi/L).$$

At large $N$, the ring gap is $140\pi^2/N^2+O(N^{-4})$, whereas the cube gap is $4\pi^2 N^{-2/3}+O(N^{-4/3})$. For the ring the minimum is the small-momentum pair for sufficiently large $N$, verified in the tested sizes. The scaling follows directly from their known geometries; finite gap fitting alone is not a general dimension estimator for arbitrary graphs.

PASS sizes $N=216,512,1000,1728,4096,8000$: fitted gap powers are $-1.9996751$ and $-0.6445467$, tending to $-2$ and $-2/3$ respectively. The analytic counterexample, not the fit, closes this simple geometry-selection argument.

On a chosen cubic graph scalar excitations obey $\omega^2=\mu^2+K\lambda(k)$. Long-wavelength scalar waves therefore exist, but the chosen graph already carries the spatial structure. This is neither an emergent spin-two mode nor a demonstration of an Einstein action. No graph ground-state phase, graviton spectrum or universality is established.

## 2. Candidate B: the vacuum-distribution trap

ASSUMED real physical-time stochastic rule

$$dq=-\omega q\,d\tau+\sqrt{2\nu}\,dW,\quad\nu=\hbar/(2m).$$

Its unique stationary density is the same Gaussian as the oscillator ground-state position distribution:

$$\rho_0(q)\propto e^{-m\omega q^2/\hbar},\quad \langle q^2\rangle=\hbar/(2m\omega).$$

DERIVED: equality of this distribution does not match unequal-time observables if the stochastic path variable is read out without additional measurement dynamics:

$$C_{\rm Markov}(\tau)=\frac{\hbar}{2m\omega}e^{-\omega|\tau|},$$
$$C_{\rm quantum}^{>}(\tau)=\frac{\hbar}{2m\omega}e^{-i\omega\tau}.$$

Even the real symmetrized quantum correlation is proportional to $\cos\omega\tau$, and becomes negative while the Markov correlation stays positive. At $m=\hbar=\omega=1$ and $\tau=\pi$, the values are $0.02160696$ and $-0.5$.

For a finite detailed-balance Markov generator $Q$ with stationary weights $\pi$, the Dirichlet identity is

$$\langle f,Qf\rangle_\pi=-\tfrac12\sum_{ij}\pi_i Q_{ij}(f_j-f_i)^2\leq0.$$

Its spectrum is real nonpositive in the weighted space. It generates relaxation, not autonomous unitary phases. This is not a statement about all nonreversible Markov dynamics, which can have complex eigenvalues, or about stochastic mechanics with additional observable rules.

Close B as a direct real-time quantum model using only fixed reversible diffusion and passive path readouts. Reinterpreting its correlations as Euclidean-time data is a different reconstruction step; it does not derive the physical time variable by itself.

## 3. Candidate C: stronger stochastic reconstruction and its cost

ASSUMED: add the forward/backward stochastic dynamics, symmetric Nelson acceleration, phase reconstruction and appropriate global phase conditions. Those are additional dynamical assumptions, not consequences of a stationary density. Measurement rules are still required before identifying path correlations with quantum observations.

For the one-mode vacuum, $b=-\omega q$, $b_*=+\omega q$. The symmetric mean acceleration is $-\omega^2q$, consistent with the oscillator force. This means the B correlation mismatch does not by itself refute the stronger Nelson construction. The difference lies in what defines dynamics, states and measured observables.

DERIVED finite-lattice Gaussian field benchmark: for canonical field coordinates, $\hbar=1$, $\nu=1/2$ and positive local stiffness matrix $K$, the desired free scalar Hamiltonian is

$$H=\tfrac12p^Tp+\tfrac12q^TKq.$$

Its vacuum has

$$\Psi_0(q)\propto e^{-q^T\sqrt K q/2},\quad
\langle qq^T\rangle_0=\frac1{2\sqrt K}.$$

A reversible Ornstein–Uhlenbeck field $dq=-Bq\,d\tau+\sqrt{2\nu}\,dW$ has covariance $C=\nu B^{-1}$ for positive symmetric $B$. Matching this vacuum therefore fixes $B=\sqrt K$. In the general canonical normalization it reconstructs oscillator frequencies $B$ and stiffness $B^2$.

For nearest-neighbor relativistic stiffness $K=\mu^2+L$, $\sqrt K$ is spatially nonlocal. A nearest-neighbor drift $B=K$ instead reconstructs stiffness $K^2$ and gapless frequency proportional to $k^2$, not $|k|$. The dynamical exponent is two rather than one. This is restricted to the stated linear reversible Gaussian process with independent constant site noise; nonlinear, colored, auxiliary-variable or non-Markov models are not excluded.

PASS $256$-site periodic chain, $\mu=0.1$: square-root drift coefficients at distances zero through four are $1.28100773,-0.41981988,-0.08133364,-0.03344323,-0.01770271$. Nonzero distance-two and farther coefficients make the nonlocality explicit. Squaring the matrix returns the local stencil $(2+\mu^2,-1,0,\ldots,-1)$ to numerical precision. The small-momentum exponents are $1.999999976$ for local Laplacian drift and $0.999999988$ for the square-root drift.

Keep C as a known free-field benchmark and a diagnostic for proposed stochastic origins. It currently reconstructs a target vacuum using extra rules. It has not derived those rules from clock critical events, a metric response or an independent microscopic mechanism. Hidden-variable nonlocality does not automatically imply observable faster-than-light signaling; that requires an operational analysis.

## 4. Candidate D: adding momenta restores waves, not automatically quantum noise

To test an escape from purely relaxational dynamics, ASSUME

$$dq=p\,d\tau,\qquad dp=(-Kq-\gamma p)\,d\tau+\sqrt Q\,dW.$$

For one mode with $K=\omega^2$, the deterministic poles are $-\gamma/2\pm i\sqrt{\omega^2-\gamma^2/4}$. This can produce waves, so the reversible first-order obstruction cannot be transferred wholesale to phase-space dynamics.

DERIVED: a uniform local thermal bath $Q=2\gamma T I$ has stationary covariances $C_{qq}=TK^{-1}$, $C_{pp}=TI$. The quantum vacuum instead needs $C_{qq}=\hbar K^{-1/2}/2$ and $C_{pp}=\hbar K^{1/2}/2$. The stationary covariance equation fixes

$$Q_{\rm vacuum}=\gamma\hbar\sqrt K.$$

Thus matching the quantum covariance in this momentum-noise-only model requires spatially correlated noise. The oscillatory response alone does not produce the quantum vacuum. A finite damping rate also changes the exact real-time response. At zero damping the bath no longer selects a unique stationary state. Matching Gaussian symmetric moments does not supply quantum commutators, measurement rules or interacting quantum dynamics.

PASS five stiffnesses $0.04,0.25,1,4,9$ at $\gamma=0.2$: direct Lyapunov solves verify both thermal and target covariances and the required noise matrices. This extension narrows the obstruction rather than asserting that stochastic waves are impossible.

## 5. Consequences for the user's wave, knot and emergent-spacetime ideas

The microscopic candidates must explain three different things: why a three-dimensional local spatial structure forms; why the excitations have quantum wave dynamics with the right vacuum correlations; and why a universal massless spin-two interaction emerges. None follows merely from calling the network a fabric or its excitations transverse waves.

A graph without a chosen embedding does not come with ordinary three-dimensional knot classes. Such topology would need to arise in the low-energy spatial phase and be carried by specified field configurations. Time in A is an external evolution parameter; time in B–D is likewise an input parameter until a relational clock construction and observable prescription replace it. No origin of time is claimed.

New-assumption ledger: edge bits and a graph Hamiltonian in A; a chosen target degree and triangle cost; canonical scalar matter; a physical-time Markov law in B; extra Nelson/phase assumptions in C; momentum variables, damping and a bath in D. These are explicitly provisional. No fit to X17, a gravitational anomaly or a desired numerical fraction was used.

The next useful step is an operational, relational-clock comparison for a finite quantum network, with clear separation between (i) deriving time from correlations and (ii) having already assumed the subsystem Hamiltonian. This can proceed within the user's authorization without choosing a physical UV completion or claiming that the graph toy is our universe. Graph phase selection and an emergent spin-two spectrum remain separate larger tasks.

## Reproduction scripts

### check.py

```python
import numpy as np
from scipy.integrate import quad
# Candidate A: degree-six triangle-free graph selection.
rows=[]
for L in [6,8,10,12,16,20]:
 N=L**3; k=np.arange(1,N)
 # Ring links at offsets +/-1,+/-3,+/-5: connected, bipartite, degree six.
 vals=sum(4*np.sin(np.pi*r*k/N)**2 for r in [1,3,5])
 gap1=float(vals.min());gap3=4*np.sin(np.pi/L)**2
 rows.append((N,gap1,gap3))
 # Triangles cannot occur because every edge flips vertex parity.
 assert N%2==0 and len({1,3,5,N-1,N-3,N-5})==6
N=np.array([r[0] for r in rows]);a=np.array([r[1] for r in rows]);b=np.array([r[2] for r in rows])
slope1=np.polyfit(np.log(N),np.log(a),1)[0];slope3=np.polyfit(np.log(N),np.log(b),1)[0]
assert abs(slope1+2)<.01 and abs(slope3+2/3)<.04
print('Graph gap rows (N, ring gap, cubic-torus gap):',rows)
print('Gap exponents:',slope1,slope3)
# Candidate B: reversible diffusion vs real-time quantum oscillator.
# Units m=hbar=omega=1, nu=1/2, stationary variance=1/2.
var=quad(lambda q:q*q*np.exp(-q*q)/np.sqrt(np.pi),-np.inf,np.inf)[0]
assert abs(var-.5)<1e-12
for t in [0,np.pi/2,np.pi,2*np.pi]:
 stochastic=.5*np.exp(-t);quantum=.5*np.exp(-1j*t)
 print('Oscillator (t, Markov correlation, quantum Wightman):',t,stochastic,quantum)
assert .5*np.exp(-np.pi)>0 and .5*np.cos(np.pi)<0
# Nelson symmetric acceleration for same OU trajectories and V=q²/2.
# b=-q,b*=+q. D_-b=-q, D_+b*=-q; mean acceleration=-q.
q=np.array([-.7,0.,.3,1.]);bforward=-q;bback=q
acc=.5*(-bback+bforward)
assert np.allclose(acc,-q)
# Dirichlet identity for reversible finite Markov example (ring random walk).
n=8;Q=np.zeros((n,n))
for i in range(n):Q[i,(i-1)%n]=Q[i,(i+1)%n]=1;Q[i,i]=-2
f=np.arange(n,dtype=float)**2
lhs=f@Q@f/n
rhs=-sum(Q[i,j]*(f[j]-f[i])**2 for i in range(n) for j in range(n) if i!=j)/(2*n)
assert np.isclose(lhs,rhs) and max(np.linalg.eigvalsh(Q))<1e-12
print('PASS graph counterexamples, oscillator variance, Nelson acceleration and Markov Dirichlet identity.')
```

### gaussian_field_check.py

```python
import numpy as np
N=256;mu=.1;nu=.5
k=2*np.pi*np.arange(N)/N
K=mu*mu+4*np.sin(k/2)**2
B=np.sqrt(K);coeff=np.fft.ifft(B).real
assert abs(coeff[2])>.01
# Lyapunov covariance: B C + C B = 2 nu I.
C=nu/B
assert np.max(abs(2*B*C-2*nu))<1e-14
# Reconstructed oscillator stiffness from stationary wavefunction.
assert np.max(abs(B*B-K))<1e-14
# In contrast nearest-neighbor drift B=K reconstructs stiffness K².
assert np.max(abs(K*K-K))>1
mom=np.array([.0001,.0002,.0004,.0008])
lap=4*np.sin(mom/2)**2
zlocal=np.polyfit(np.log(mom),np.log(lap),1)[0]
zsqrt=np.polyfit(np.log(mom),np.log(np.sqrt(lap)),1)[0]
assert abs(zlocal-2)<1e-6 and abs(zsqrt-1)<1e-6
# Squaring nonlocal sqrt kernel returns local nearest-neighbor stencil.
recon=np.fft.ifft(B*B).real
assert abs(recon[0]-(2+mu*mu))<1e-13
assert abs(recon[1]+1)<1e-13
assert np.max(abs(recon[2:N-1]))<1e-13
print('Square-root drift coefficients distances 0..8:',coeff[:9].tolist())
print('Small-momentum dynamical exponents, local drift and sqrt drift:',zlocal,zsqrt)
print('PASS: covariance, reconstructed local quantum stiffness, nonlocal hidden drift.')
```

### memory_check.py

```python
import numpy as np
from scipy.linalg import solve_continuous_lyapunov
# Add momenta: oscillatory response is possible, but local thermal noise is not quantum vacuum noise.
gamma=.2;hbar=1.;T=.5
for stiffness in [.04,.25,1.,4.,9.]:
 omega=np.sqrt(stiffness);A=np.array([[0.,1.],[-stiffness,-gamma]])
 Qlocal=np.diag([0.,2*gamma*T])
 Clocal=solve_continuous_lyapunov(A,-Qlocal)
 assert np.allclose(Clocal,np.diag([T/stiffness,T]))
 Ctarget=np.diag([hbar/(2*omega),hbar*omega/2])
 Qtarget=np.diag([0.,gamma*hbar*omega])
 assert np.max(abs(A@Ctarget+Ctarget@A.T+Qtarget))<1e-14
 assert np.allclose(solve_continuous_lyapunov(A,-Qtarget),Ctarget)
 print('K, poles, local Cqq, target Cqq:',stiffness,np.linalg.eigvals(A).tolist(),Clocal[0,0],Ctarget[0,0])
print('PASS: 5 phase-space covariance comparisons. Added momentum restores oscillatory poles, not quantum vacuum with a universal local bath.')
```
