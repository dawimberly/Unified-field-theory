# Playing with emergent clocks, transverse geometry and knots

2026-11-27. Exploratory calculations prompted by Dan's suggestion that spacetime could emerge from wave dynamics. These are toy constructions and restricted obstructions, not an adopted new theory. Existing field actions were not changed.

## The version worth separating out

**PROPOSED:** Fields live on an effectively three-dimensional spatial domain. Their internal phases provide clock readings. Collective tensor degrees of freedom determine physical distances and causal propagation for matter. Gravitational radiation is a transverse tensor disturbance of that effective geometry. An internal phase is not automatically another spatial coordinate through which a knot can move.

This arrangement is logically compatible with retaining a 3D Hopf texture, but none of its emergence, universal matter coupling, Einstein dynamics or physical scale has been derived. In particular, a clock field defined as a function of an already supplied t does not explain the origin of time.

## Literature checked before the toy calculations

- Jacobson, Physical Review Letters 75, 1260–1263 (1995), [full manuscript](https://arxiv.org/pdf/gr-qc/9504004), [DOI](https://doi.org/10.1103/PhysRevLett.75.1260): derives Einstein dynamics from specified local-horizon thermodynamic assumptions. It already uses spacetime and causal horizons; it does not construct time from an oscillation.
- Endlich, Nicolis and Wang, JCAP 10 (2013) 011, [full manuscript](https://arxiv.org/pdf/1210.0569), [DOI](https://doi.org/10.1088/1475-7516/2013/10/011): a three-scalar relativistic solid with phonons and cosmological perturbations. The gravitational metric sector is included; solid phonons are not thereby shown to generate Einstein gravity.
- Kraus and Tomboulis, Physical Review D 66, 045015 (2002), [full manuscript](https://arxiv.org/pdf/hep-th/0203221), [DOI](https://doi.org/10.1103/PhysRevD.66.045015): examines photon/graviton Goldstone scenarios, with tensor structure and Lorentz-symmetry questions. This is a precedent, not a completed universal mechanism for our fields.
- Regge and Teitelboim, *General Relativity a la string: a progress report*, [original report reissued as arXiv:1612.05256](https://arxiv.org/abs/1612.05256): abstract inspected for the higher-dimensional embedding framework. No numerical or dynamical result from that paper is asserted here.

An exploratory request for arXiv:gr-qc/9904075 returned an unrelated degenerate-boundary paper; it is excluded from the evidence for the present constructions.

## 1. Internal oscillation as a clock

**ASSUMED:** An internal phase theta with a nonzero mean rate can give a local clock reading T=unwrapped(theta)/Omega. A compact phase supplies cycles, not a globally unique time label; cycle count and a suitable monotonic patch are additional requirements. A local clock foliation also needs a nonvanishing timelike gradient relative to a causal structure.

**DERIVED:** This does not introduce a fourth spatial coordinate. The Hopf texture still has a three-dimensional spatial domain. More internal field components do not, by themselves, give a knot another geometric direction for untying. Conversely, if the proposed extra coordinate is genuinely spatial and physically accessible, it must be treated as such in the topology calculation; calling it internal is not a substitute for confinement.

The underlying temporal ordering is still assumed in this toy. Time might ultimately be relational, but this construction only supplies clocks.

## 2. A trap: four clock/ruler fields can merely rename flat spacetime

**ASSUMED:** Define a metric from four independent scalar reference fields as

$$
g_{\mu\nu}=-\partial_\mu T\partial_\nu T+
\sum_{I=1}^{3}\partial_\mu X^I\partial_\nu X^I.
$$

**DERIVED:** Where their Jacobian is nonsingular, this is the pullback of Minkowski space by a coordinate transformation. It is locally flat. Nonlinear reference fields alone do not produce gravitational curvature in this square, integrable construction. Degeneracies, singularities, global identifications, additional embedding fields or nonintegrable coframes change the problem and are not covered by that statement.

A direct 1+1-dimensional check makes the pitfall concrete. Put T=N(x)t, X=x and N=1+epsilon*x^2. The complete transformed metric is

$$
ds^2=-N^2dt^2-2NtN'\,dt\,dx+(1-t^2N'^2)dx^2.
$$

Its scalar curvature is exactly zero. If the cross term and spatial correction are discarded, the different metric ds^2=-N^2dt^2+dx^2 has R=-2N''/N, here -4*epsilon/(1+epsilon*x^2). A clock-rate gradient can support a curved metric if physically specified, but one must not manufacture it by incompletely transforming a flat one.

## 3. Clock-rate gravity alone misses part of the response

**ASSUMED:** Consider the weak static metric

$$
ds^2=-(1+2\Phi/c^2)c^2dt^2+(1-2\gamma\Phi/c^2)d\mathbf x^2.
$$

A lapse-only clock deformation has gamma=0. GR's leading exterior weak-field metric has gamma=1. These are comparisons of specified metrics, not field equations derived from the toy.

**DERIVED:** For Phi=-GM/r, first-order ray bending at impact parameter b is

$$
\alpha=\frac{2(1+\gamma)GM}{bc^2}.
$$

The lapse-only metric yields half the GR value. Thus producing gravitational clock shifts is insufficient: the spatial geometry and matter's propagation must be obtained consistently too. This does not rule out emergent gravity; it rejects the sufficiency of this clock-only ansatz.

## 4. A sideways displacement is not yet a gravitational wave

**ASSUMED:** Let u_i be a medium displacement and h_ij=partial_i u_j+partial_j u_i its linear symmetric strain. For a wave vector k, define the transverse projector P_ij=delta_ij-khat_i*khat_j and

$$
h^{TT}_{ij}=(P_i{}^aP_j{}^b-\tfrac12P_{ij}P^{ab})h_{ab}.
$$

**DERIVED:** In Fourier space h_ij=i(k_i u_j+k_j u_i), so its transverse-traceless projection vanishes. This holds even if u is transverse and has two components. Ordinary transverse displacement polarizations are helicity-one patterns; metric gravitational-wave polarizations are helicity-two patterns. Equal mode counts are insufficient.

For propagation in z, a gravitational wave instead has transverse-plane tensors

$$
e_+=\operatorname{diag}(1,-1,0),\qquad
e_\times=\begin{pmatrix}0&1&0\\1&0&0\\0&0&0\end{pmatrix}.
$$

Under a rotation psi about z, e_plus transforms into cos(2psi)*e_plus+sin(2psi)*e_cross. A transverse vector rotates by psi. A microscopic medium could conceivably generate a composite spin-two excitation, but then a propagating tensor pole and its couplings must be derived. This calculation only excludes identifying pure linear displacement strain with that tensor wave.

## 5. Bending a sheet in one extra dimension

**ASSUMED:** Embed a flat 3+1-dimensional sheet in flat 4+1 dimensions by Y=(x^mu,pi(x)). Its induced metric is

$$
g_{\mu\nu}=\eta_{\mu\nu}+\partial_\mu\pi\partial_\nu\pi.
$$

**DERIVED:** Around the flat pi=0 background, the change in g begins at quadratic order in the bending amplitude. This single bending mode therefore does not automatically supply a linear gravitational-wave perturbation. Curved backgrounds, additional embedding fields or additional metric dynamics are different constructions. No general exclusion of embedding gravity is claimed.

## 6. A conditional synthesis

An internal clock phase plus an independent collective tensor response is the cleanest of these toys. It avoids treating an extra internal oscillation as an accessible fourth spatial direction. It can preserve the assumptions protecting our existing Hopf textures. It also has enough tensor structure to pose the gravitational-wave question correctly.

But declaring a tensor field or using a transverse-traceless projector does not derive a healthy gravitational theory. A local constraint/gauge structure must remove unwanted modes; matter must share its effective geometry; static clock shifts and spatial bending must match; and the dynamics must recover the appropriate long-distance Einstein response. These are missing derivations, not completed checks.

The next focused target would be an existing microscopic field model's stress/strain correlator: does it have an independent low-energy spin-two pole, rather than merely a two-scalar continuum or a coordinate deformation? That targets the missing mechanism without assuming that a transverse vector wave has already solved it. No particular new action has been selected.

## Reproducible checks

Symbolic curvature of the complete clock-coordinate metric was zero. The lapse-only curvature matched -2N''/N. One hundred random wave-vector/displacement tests gave a maximum TT residual 7.91e-16. The tensor's twice-angle transformation passed. Independent ray-deflection integration gave coefficients 2 and 4 in GM=b=c=1 units. The flat-sheet induced-metric derivative at zero bending amplitude vanished. These are toy-model checks, not observations.

```python
import sympy as s
import numpy as np
from scipy.integrate import quad
t,x,eps=s.symbols('t x eps',real=True)
N=1+eps*x*x
J=s.Matrix([[N,t*s.diff(N,x)],[0,1]])
g=s.simplify(J.T*s.diag(-1,1)*J)
def scalar_curvature(metric):
    coords=[t,x]; inv=s.simplify(metric.inv()); n=2
    C=[[[s.simplify(sum(inv[a,d]*(s.diff(metric[d,c],coords[b])+
         s.diff(metric[d,b],coords[c])-s.diff(metric[b,c],coords[d]))
         for d in range(n))/2) for c in range(n)] for b in range(n)] for a in range(n)]
    Ric=s.zeros(n)
    for a in range(n):
        for b in range(n):
            Ric[a,b]=s.simplify(sum(s.diff(C[c][a][b],coords[c])-
                s.diff(C[c][a][c],coords[b])+sum(C[c][c][d]*C[d][a][b]-
                C[c][b][d]*C[d][a][c] for d in range(n)) for c in range(n)))
    return s.simplify(sum(inv[a,b]*Ric[a,b] for a in range(n) for b in range(n)))
assert scalar_curvature(g)==0
assert s.simplify(scalar_curvature(s.diag(-N*N,1))+2*s.diff(N,x,2)/N)==0
rng=np.random.default_rng(20261127)
for _ in range(100):
    k=rng.normal(size=3); k/=np.linalg.norm(k); u=rng.normal(size=3)
    P=np.eye(3)-np.outer(k,k); h=np.outer(k,u)+np.outer(u,k)
    TT=P@h@P-.5*P*np.trace(P@h)
    assert np.max(abs(TT))<1e-14
psi=.37; c=np.cos(psi); z=np.sin(psi)
R=np.array([[c,-z,0],[z,c,0],[0,0,1]])
plus=np.diag([1.,-1.,0]); cross=np.array([[0.,1.,0.],[1.,0.,0.],[0.,0.,0.]])
assert np.allclose(R@plus@R.T,np.cos(2*psi)*plus+np.sin(2*psi)*cross)
I=quad(lambda z:1/(1+z*z)**1.5,-np.inf,np.inf,epsabs=1e-12)[0]
assert abs(I-2)<1e-12
a,p0,p1=s.symbols('a p0 p1')
dg=a*a*s.Matrix([[p0*p0,p0*p1],[p0*p1,p1*p1]])
assert dg.diff(a).subs(a,0)==s.zeros(2)
print('PASS clock curvature, vector/tensor polarization, lensing and flat-sheet checks.')
```

No paid compute, parameter fit, repository mutation or external message was used. These possibilities remain explicitly speculative.
