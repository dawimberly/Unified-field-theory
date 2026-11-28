# Finite relational clock candidate

2026-11-27. Follows microscopic-candidates-first-screen-2026-11-27.md. User authorized new explicit candidate assumptions. This is a known relational-time construction reproduced in a finite toy, not a derivation of gravity or a new theory of time.

## Result

DERIVED/REPRODUCED: a stationary, constrained clock-plus-system state can give exactly unitary conditional histories at discrete clock readings. Thus an external evolving wave is not necessary for an operational time label in this toy. The system Hamiltonian, tensor-product split, quantum probabilities, energy pairing and clock observable are assumed.

DERIVED: finite resolution multiplies energy coherences by a calculable clock factor. It is an observation map, not automatically a physical decoherence law. A finite clock is periodic and cannot satisfy a global exact canonical commutator. These bounds matter before interpreting a phase as a universal time field.

## Primary source read before checks

CITED: Favalli and Smerzi, Time Observables in a Timeless Universe, Quantum 4 (2020) 354, DOI https://doi.org/10.22331/q-2020-10-29-354, corrected author manuscript https://arxiv.org/pdf/2003.09042 (v3). Read the finite clock/time states, energy constraint and clock periodicity in sections 1–2. The journal page identifies a post-publication equation correction; none of our checks uses the corrected equation 35. The original Page–Wootters 1983 full paper and a separate Nature Communications paper could not be retrieved through the available route, so no claim is based on their unread contents. The accessible peer-reviewed primary clock paper was used instead.

## Explicit candidate assumptions

ASSUMED: clock Hilbert space dimension $D\in\{8,16,32\}$ with basis $|n\rangle_C$, clock Hamiltonian $H_C=-\Delta\sum_{n=0}^{D-1}n|n\rangle\langle n|$, and a three-level system Hamiltonian with energies $E_j=\Delta n_j$, $n_j=(0,1,3)$. The negative clock energies are bounded at each finite $D$; the total constraint below selects a subspace. This is not a prescription for a physical negative-energy clock sector in a UV theory.

Use normalized complex coefficients $\sum_j|c_j|^2=1$ and the joint state

$$|\Psi\rangle=\sum_j c_j|n_j\rangle_C|j\rangle_S,\qquad (H_C+H_S)|\Psi\rangle=0.$$

No clock–system interaction is included. Ordinary quantum mechanics and Born probabilities are input. For $\hbar=1$, clock readings are $t_k=2\pi k/(D\Delta)$ and

$$|t_k\rangle_C=\frac1{\sqrt D}\sum_{n=0}^{D-1}e^{+in\Delta t_k}|n\rangle_C.$$

The plus sign here is fixed by our negative clock-energy convention. These states are orthonormal at the stated discrete readings.

## Conditional dynamics

DERIVED:

$$\sqrt D\,{}_C\langle t_k|\Psi\rangle=\sum_jc_j e^{-iE_jt_k}|j\rangle_S=e^{-iH_St_k}|\psi_0\rangle.$$

Each clock reading has probability $1/D$. The joint state is stationary under the total Hamiltonian; the system has a changing conditional state. Clock reading changes are correlations inside the state, not evolution of an additional external time variable.

The construction uses an already specified $H_S$. It does not explain why that Hamiltonian is local, relativistic or gravitational. Any choice of its matched energy levels can be encoded, so the successful conditional Schrödinger equation alone cannot choose Einstein dynamics.

For an incoherent joint mixture $\sum_j|c_j|^2|n_j,j\rangle\langle n_j,j|$, conditioning on the same clock gives the time-independent mixture $\sum_j|c_j|^2|j\rangle\langle j|$. Classical energy correlations alone do not give the coherent pure histories in this example.

## Finite clock resolution

ASSUMED observation channel: with probability $1-2\epsilon$ the reading is correct, and with probability $\epsilon$ each it is one tick earlier or later, $0\leq\epsilon\leq1/2$. The conditioned state is

$$\rho_{\rm read}(t_k)=\sum_{r=-1,0,1}w_r\rho(t_k+r\delta t),\quad \delta t=2\pi/(D\Delta).$$

DERIVED in the system energy basis:

$$[\rho_{\rm read}]_{jl}=[\rho(t_k)]_{jl}\left[1-2\epsilon+2\epsilon\cos((E_j-E_l)\delta t)\right].$$

This completely positive averaging map leaves populations unchanged and reduces or changes the sign of some coherence factors, depending on gaps and resolution. Finer ticks at fixed one-step error probabilities make the factor approach one for fixed system energy gaps. This is a consequence of the chosen error channel, not a universal quantum-gravity correction.

The analogous continuous Gaussian timing error of variance $\sigma_t^2$ gives factor $\exp[-(E_j-E_l)^2\sigma_t^2/2]$ by its characteristic function. It does not justify a time-growing decoherence rate unless a dynamics for the timing error is separately supplied.

## Periodicity, energy matching and limits

DERIVED: the clock repeats after $T=2\pi/\Delta$ and has $D$ orthogonal readings per period. It does not define a globally monotonic time variable. Adding a cycle counter would add a degree of freedom and a dynamical rule rather than resolve this automatically.

For finite matrices $T_C,H_C$, $\operatorname{tr}[T_C,H_C]=0$ while $\operatorname{tr}(iI)=iD$, so $[T_C,H_C]=iI$ is impossible globally. Approximate canonical behavior on restricted states or finite cyclic shift relations is a different claim.

Exact constraint support also requires energy pairing. If the same clock is retained but system energies change by $\delta E_j$, the written state has residual norm squared $\sum_j|c_j|^2(\delta E_j)^2$. Generic graph spectra need not be commensurate with one equally spaced finite clock. Choosing a matched clock spectrum, a POVM, an approximate constraint or a larger clock may help, but each needs its own defined accuracy and construction. Nothing in this toy establishes that the full interacting graph Hamiltonian has this ideal clock factorization.

A clock phase supplies an operational ordering in the allowed window. It does not itself produce the spatial metric, causal cones, a graviton or a transverse direction in which spacetime oscillates.

## Verification

PASS: 56 conditional histories across $D=8,16,32$, all with exact energy constraint support; 168 clock-blur density matrices agree with the closed coherence factor. Orthonormality residuals are below $10^{-13}$ and conditional-state residuals below $10^{-13}$. Finite-dimensional commutator trace checks pass. No numerical result is presented as an experiment.

## Checkpoint for continuation

Microscopic assumptions are now concrete enough to reject specific shortcuts:

- Local degree constraints do not establish dimension.
- A real-time equilibrium distribution does not establish quantum dynamics.
- Linear Gaussian stochastic reconstruction with constant independent site noise requires nonlocal drift for the relativistic scalar vacuum.
- Momentum extensions can restore waves but do not automatically restore quantum vacuum noise.
- Relational clocks can encode conditional time but do not determine the subsystem laws or generate gravity.

The next discriminating calculation is clock interaction and backreaction in a finite explicitly defined candidate, preserving a positive Hilbert space and distinguishing a postulated coupling from a derived gravitational coupling. A second target is genuine graph phase selection beyond valence. The user's authorization covers constructing and comparing these as provisional candidates; no further permission is required for ordinary reversible toy calculations. No candidate has yet passed the universal massless spin-two test.

## Reproduction

```python
import numpy as np
rng=np.random.default_rng(20261127)
for D in [8,16,32]:
 levels=np.array([0,1,3]);c=rng.normal(size=3)+1j*rng.normal(size=3);c/=np.linalg.norm(c)
 psi=np.zeros((D,3),complex)
 for j,n in enumerate(levels):psi[n,j]=c[j]
 residual=(-np.arange(D)[:,None]+levels[None,:])*psi
 assert np.linalg.norm(residual)==0
 times=2*np.pi*np.arange(D)/D
 clocks=np.exp(1j*np.outer(times,np.arange(D)))/np.sqrt(D)
 assert np.max(abs(clocks@clocks.conj().T-np.eye(D)))<1e-13
 for t,clock in zip(times,clocks):
  conditional=clock.conj()@psi
  assert abs(np.vdot(conditional,conditional).real-1/D)<1e-14
  state=conditional*np.sqrt(D)
  target=c*np.exp(-1j*levels*t)
  assert np.max(abs(state-target))<1e-13
  for eps in [.05,.2,.4]:
   rho=np.zeros((3,3),complex)
   for shift,w in [(-1,eps),(0,1-2*eps),(1,eps)]:
    v=c*np.exp(-1j*levels*(t+shift*2*np.pi/D));rho+=w*np.outer(v,v.conj())
   pure=np.outer(target,target.conj())
   gap=levels[:,None]-levels[None,:]
   factor=1-2*eps+2*eps*np.cos(gap*2*np.pi/D)
   assert np.max(abs(rho-pure*factor))<1e-13
 # No finite-dimensional exact canonical commutator.
 H=np.diag(-np.arange(D));T=clocks.conj().T@np.diag(times)@clocks
 comm=T@H-H@T
 assert abs(np.trace(comm))<1e-12
 assert np.linalg.norm(comm-1j*np.eye(D))>=np.sqrt(D)-1e-12
 print('D, conditional clock checks:',D,D,'blur cases:',3*D)
print('PASS: 56 conditional histories and 168 clock-blur density matrices; exact constraint and periodicity.')
```
