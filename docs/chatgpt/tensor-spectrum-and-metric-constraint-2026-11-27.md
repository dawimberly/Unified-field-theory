# Tensor spectrum and the existing metric-constraint route

2026-11-27. Continues the clock/tensor/knot toys. Goal: distinguish a tensor-shaped response from a propagating massless spin-two particle, and connect the result to the repository's already defined constrained-metric branch. No new physical measure, action or field sector is adopted.

## Result

**DERIVED, leading perturbative Candidate 0 vacuum:** the stress tensor creates pairs of scalar waves with a spin-two angular pattern. Their spectral weight is a continuum, not an isolated graviton. For a normalized tensor polarization, the explicitly defined identical-pair cut weight is

$$
W_2(s;m)=\frac{s^2}{480\pi}
\left(1-\frac{4m^2}{s}\right)^{5/2}\Theta(s-4m^2).
$$

The three massless modes contribute $s^2/(160\pi)$ at this order. This is not the tensor propagator of a new particle and is not the inverse auxiliary-metric kernel from the separate gravity calculation.

**CITED conditional obstruction:** Weinberg–Witten prevents an exact energy-carrying massless spin-two particle if the theory retains the theorem's Lorentz symmetry, physical-state/S-matrix assumptions and a suitable conserved Lorentz-covariant physical stress tensor. Candidate 0's ordinary flat-background interpretation has not identified an evasion. The theorem does not exclude all emergent spacetime models.

**DERIVED on the existing constrained branch:** for covariant metric components and the stated four-dimensional algebraic constraint, the local change-of-constraint determinant is $|V(\phi)|^{10}$. A normalized delta-constraint representation cannot silently drop this field-dependent factor. This makes one part of the already recorded measure-matching requirement explicit; it does not fix the physical measure or transfer any graviton pole between representations.

## Inputs and primary papers

Read:

- Weinberg and Witten, *Limits on massless particles*, Physics Letters B 96, 59–62 (1980), [full paper](https://hep.physics.uoc.gr/Erasmus-IP-2013/files/lectures/chiral-symmetry/Weinberg-Witten.pdf), [DOI](https://doi.org/10.1016/0370-2693(80)90212-9). Theorem 2 and discussion of GR's evasion.
- Carone, Erlich and Vaman, *Emergent gravity from vanishing energy-momentum tensor*, JHEP 03 (2017) 134, [full paper](https://arxiv.org/pdf/1610.08521), [DOI](https://doi.org/10.1007/JHEP03(2017)134). Sections II–III: constrained metric, clock fields, large-N loop resummation and the regulator-dependent choice producing a massless pole.
- Repository [RESEARCH_STATUS.md](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/RESEARCH_STATUS.md) and [matched-constraint-identity.md](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/chatgpt/matched-constraint-identity.md). These already distinguish constrained and unrestricted auxiliary integrals and leave measure, contour and physical matching open. Completed pole scans were not repeated.

## 1. ASSUMED vacuum and observable

Use Candidate 0's homogeneous uncharged flat vacuum. Its leading canonical excitations are one massive radial scalar and three massless scalars. Interactions and the Skyrme term do not alter the leading quadratic stress operator used in this two-particle cut. Higher-order spectral corrections have not been computed.

Take a timelike total momentum, with positive invariant mass squared s (use mostly-minus convention in this section). In its center-of-mass frame choose a spatial traceless symmetric tensor e with e:e=1. Define O=e_ij T_ij. The two example polarizations are diag(1,-1,0)/sqrt(2) and the symmetric xy tensor divided by sqrt(2).

Timelike two-particle states can have five spin-two angular components. Choosing two familiar transverse-plane patterns does not turn that continuum into the two physical helicities of a massless particle.

## 2. DERIVED two-scalar cut

For one real scalar species with pair momenta p and -p,

$$
\langle p,-p|O|0\rangle=-2e_{ij}p_i p_j,
\quad |\mathbf p|=\frac{\sqrt{s}}2\beta,
\quad\beta=\sqrt{1-4m^2/s}.
$$

An irrelevant overall sign depends on state conventions. Isotropy gives

$$
\left\langle(e_{ij}n_i n_j)^2\right\rangle=\frac{2}{15}.
$$

**Definition fixing the normalization:** with standard invariant two-body phase space, define

$$
W_2=\frac1{2!}\int d\Phi_2\,|\langle p_1,p_2|O|0\rangle|^2.
$$

Since integrated phase space is beta/(8*pi), this gives the displayed s^2*beta^5/(480*pi). Converting W2 to a spectral-density convention may introduce factors of 2*pi or the discontinuity; W2 is the quantity actually evaluated here. Local stress improvements proportional to total momentum or the spatial trace vanish under this contraction. The beta^5 threshold is the expected orbital spin-two suppression.

The amplitude scalar adds this weight above 4*m_sigma^2. Below that threshold, only the three massless species enter the leading cut.

## 3. DERIVED continuum is not a graviton pole

An isolated massless state would require an atomic spectral measure Z*delta(s) with nonzero residue in a suitable physical observable, and the appropriate gauge/constraint structure. The calculated weight is smooth, proportional to s^2 at zero. Its integrated weight in an invariant-mass-squared window of size epsilon shrinks as epsilon^3. Halving the window divides it by eight, rather than retaining a finite isolated-state weight.

The corresponding nonlocal loop dependence has the schematic form s^2*log(-s), with tensor projectors and local subtraction terms. A finite real local subtraction changes contact polynomials, not this continuum into a delta function. A resummed interacting denominator can have a different spectrum, but must be derived from specified dynamics. Merely inverting this correlator or normalizing away its momentum factors is not a physical emergence derivation.

This calculation excludes a graviton in the leading free-pair stress response only. It is not a completed nonperturbative spectrum calculation.

## 4. CITED theorem, applied with explicit scope

Weinberg–Witten's second theorem uses a conserved Lorentz-covariant stress tensor whose spatial integral generates physical energy-momentum, with well-defined physical-state matrix elements. Under its assumptions an energy-carrying exactly massless helicity-two state is obstructed. Gauge theories of gravity evade the relevant stress-tensor premise; a convenient tensor-shaped composite does not automatically do so.

Candidate 0 has a fixed Minkowski background, spacetime Lorentz symmetry in this vacuum and an ordinary nontrivial Hilbert stress tensor. Its internal orientation symmetry breaking is not spacetime Lorentz breaking. The fact that it is an EFT rather than perturbatively renormalizable does not by itself establish an evasion. Applying the exact theorem presumes a quantum definition satisfying its assumptions; the missing UV definition is not proof either of an evasion or of a healthy completion.

**Close this construction:** ordinary fixed-background Candidate 0 as an exact Einstein-graviton composite theory while retaining these premises. Finite-density Lorentz-breaking phases, constrained generally covariant theories, nonlocal microscopic structures or approximate spin-two modes require separate analyses. No such change is selected here.

## 5. Existing constrained metric route is structurally different

The Carone–Erlich–Vaman construction uses scalar clocks/rulers and a metric subject to T_munu=0. Its authors discuss how the stress-tensor premise differs and derive a large-N resummed massless pole after a specific regulator-dependent parameter choice. This is not the free stress cut just computed, nor is its full consistency or equivalence to the repository's auxiliary determinant established by citing it.

The repository already has this route and its unresolved source/measure matching. We preserve those caveats. No old regulator spectrum, scalar-pole inventory or Ward identity scan is repeated.

## 6. DERIVED explicit four-dimensional constraint Jacobian

Work pointwise at a finite regulator with independent covariant symmetric variables g_munu and constraint components

$$
T_{\mu\nu}=H_{\mu\nu}-g_{\mu\nu}
\left[\tfrac12\operatorname{tr}(g^{-1}H)-V\right],
$$

where H and V are held fixed when differentiating with respect to g. In D=4 the nonsingular solution is H=V*g, V nonzero. On that branch,

$$
\delta T=-V\delta g+\frac V2g\operatorname{tr}(g^{-1}\delta g).
$$

For nine trace-free symmetric variations the eigenvalue is -V. For the one pure-trace variation it is +V. Therefore

$$
\det(\partial T/\partial g)=-V^{10},\qquad
|\det(\partial T/\partial g)|=|V|^{10}.
$$

This determinant is for these particular component variables and constraint normalization. Raising indices, redefining constraints, densities or measures changes the component Jacobian together with the associated measure. It is not asserted invariant under arbitrary such changes.

Consequently, on a single real simple-root branch,

$$
\delta^{10}[g-G(H,V)]
=|V|^{10}\delta^{10}[T(g,H,V)].
$$

Across finite-regulator sites the factors multiply. If V depends on matter, the factor is field dependent. V=0 is a singular branch outside this identity. Gauge fixing, complex Lorentzian contours, multiple roots and the regulated reduced measure remain additional definitions, as already stated in the repository. This is an explicit specialization of its matching identity, not a new quantum-gravity theorem.

## 7. A geometry check linking back to the clock toys

Four integrable reference coordinates alone pull back a flat metric. An additional scalar can give curvature at quadratic order: the graph f(x,y)=a*x*y has induced two-dimensional Gaussian curvature

$$
K=-\frac{a^2}{[1+a^2(x^2+y^2)]^2}.
$$

This avoids the square-coordinate flatness obstruction but supplies only a kinematic curved geometry. It does not generate an Einstein action, a graviton pole or a common matter metric. An embedding coordinate and an internal field component cannot be interchanged without specifying their physical meaning and topology.

## Next checkpoint

The clock/geometry intuition survives as a research direction, but the fixed-background scalar-pair mechanism has a concrete obstruction. The existing constrained-metric route must be evaluated using the same defined physical source observable and regulated measure before comparing spectra. The newly explicit |V|^10 factor is one piece of that target; it neither chooses the measure nor cures an unwanted pole by declaration.

## Reproducible numerical checks

All checks passed. Tensor angular quadrature returned 2/15 for both sample polarizations and a cross term below 5.1e-18. Nine massless/massive cuts matched the closed formula within relative 1e-12. Threshold exponent was five. Three non-diagonal Lorentzian metrics gave the nine-plus-one constraint eigenvalues and determinant; central differences agreed with the analytic Jacobian to maximum absolute 6.73e-10.

```python
import numpy as np
from scipy.special import roots_legendre
mu,w=roots_legendre(24); phi=2*np.pi*np.arange(64)/64
nx=np.sqrt(1-mu[:,None]**2)*np.cos(phi)[None,:]
ny=np.sqrt(1-mu[:,None]**2)*np.sin(phi)[None,:]
plus=(nx*nx-ny*ny)/np.sqrt(2); cross=np.sqrt(2)*nx*ny
avg=lambda a:np.sum(w[:,None]*a)/(2*64)
assert abs(avg(plus*plus)-2/15)<1e-14
assert abs(avg(cross*cross)-2/15)<1e-14
assert abs(avg(plus*cross))<1e-14
for mass in [0.,.3,1.]:
    for s in [4*mass*mass+.01,4*mass*mass+.3,4*mass*mass+2.]:
        beta=np.sqrt(1-4*mass*mass/s); p=np.sqrt(s)*beta/2
        weight=.5*beta/(8*np.pi)*4*p**4*avg(plus*plus)
        assert abs(weight/(s*s*beta**5/(480*np.pi))-1)<1e-12
betas=np.array([.01,.02,.04])
scaled=betas**5/(480*np.pi)
assert abs(np.log(scaled[1]/scaled[0])/np.log(2)-5)<1e-12
rng=np.random.default_rng(20261127)
indices=[(i,j) for i in range(4) for j in range(i,4)]
basis=[]
for i,j in indices:
    M=np.zeros((4,4)); M[i,j]=1; M[j,i]=1; basis.append(M)
for V in [.3,1.,2.]:
    R=np.eye(4)+.07*rng.normal(size=(4,4))
    g=R.T@np.diag([-1.,1.,1.,1.])@R; H=V*g; gi=np.linalg.inv(g)
    def T(metric):return H-metric*(.5*np.trace(np.linalg.solve(metric,H))-V)
    A=np.column_stack([np.array([(-V*d+.5*V*g*np.trace(gi@d))[i,j]
                               for i,j in indices]) for d in basis])
    assert np.allclose(np.sort(np.linalg.eigvals(A).real),np.r_[np.full(9,-V),V])
    assert abs(np.linalg.det(A)/(-V**10)-1)<1e-11
    for col,d in enumerate(basis):
        numeric=(T(g+1e-6*d)-T(g-1e-6*d))/(2e-6)
        assert max(abs(numeric[i,j]-A[row,col])
                   for row,(i,j) in enumerate(indices))<1e-8
print('PASS tensor cut and exact-branch metric Jacobian checks.')
```

No paid compute, empirical fit, new UV model, source-message or repository mutation was used.
