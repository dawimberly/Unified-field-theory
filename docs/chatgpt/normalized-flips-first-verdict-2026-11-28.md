# Normalized flips: bounded coordination, extensive dressing, and a connectivity limit

2026-11-28. User approved investigating the normalized family after the fixed-flip thermodynamic obstruction. Read fixed-flip-thermodynamic-obstruction-2026-11-28.md in full; also read the existing one-flip gap checkpoint to reuse its already computed resolvent bounds instead of repeating those calculations.

## Specification and primary sources

ASSUMED the same Candidate A graph-plus-scalar Hamiltonian, but now explicitly

$$t_N=\frac{\tau}{\sqrt{N-1}},\qquad \tau>0.$$

Keep U,W,mu,K positive and fixed. No other interaction, connectedness condition, degree constraint or parameter calibration is added. Results involving fragment vacua use N divisible by 12 and the previously proved sufficient zero-flip region U>C, W>-3c3, which includes the unit example.

CITED primary model context read before new checks: Konopka, Markopoulou and Severini, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861, valence/thermodynamic stability discussion. Its full Hamiltonian is different. CITED random-graph source read for the trial geometry: Erdos and Renyi, On the evolution of random graphs, Publications of the Mathematical Institute of the Hungarian Academy of Sciences 5 (1960), 17-61, https://www.cse.cuhk.edu.hk/~cslui/CMSC5734/erdos-1960-10.pdf, independent-edge definition and giant-component results. The variational and operator bounds below are DERIVED for the specified candidate; they are not claims from either source.

## 1. Stability is accompanied by bounded mean degree

For any state, with mean degree dbar=(1/N) sum_i <d_i>, the preceding nonperturbative bound becomes

$$\langle H_N\rangle/N\geq U(\bar d-6)^2+\mu/2-\tau\sqrt{\bar d}.\tag{1}$$

A fragment vacuum is a trial state with energy N e_f, where

$$e_f=[\mu+10\sqrt{\mu^2+6K}+\sqrt{\mu^2+12K}]/24.$$

Therefore every exact ground state satisfies

$$U(\bar d-6)^2+\mu/2-\tau\sqrt{\bar d}\leq e_f.$$

The left side grows quadratically, giving a finite N-independent upper bound on ground-state mean degree. At U=W=mu=K=tau=1, the allowed interval from this conservative inequality is approximately [4.3060692475,7.8986158025]. Thus normalization removes the proven growing-mean-degree failure. This is a bound on expected mean degree, not a uniform bound on every vertex or maximum degree, nor proof of a limiting energy density.

## 2. A trial state that preserves the fragment interiors

Start with F=N/12 fixed K_(6,6) components. Keep their occupied internal edges exactly on and their absent internal edges exactly off. On each possible edge between different components use the independent coherent state sqrt(1-p)|0>+sqrt(p)|1>. Keep the scalar state equal to the exact original fragment Gaussian vacuum, independent of those new edge variables.

Every vertex has D=N-12 potential external neighbors. Write alpha=Dp, its mean added degree. Fragment symmetry gives

$$s=(\Omega_f^{-1})_{ii}=\frac{\mu^{-1}+10(\mu^2+6K)^{-1/2}+(\mu^2+12K)^{-1/2}}{12}.$$

Two sites in different components have zero scalar covariance. The new spring energy per added edge is K s/2, so its per-vertex expectation is K s alpha/4. Added degree is binomial(D,p), hence degree-cost expectation per vertex is U[alpha(1-p)+alpha^2].

Triangles have exactly two types: one original edge and a vertex outside its component, or three vertices from three different components. Thus

$$\langle T\rangle/N=3D p^2+\frac{D(N-24)}6p^3.$$

The total trial energy per vertex is EXACTLY

$$e_{\rm trial}(N)=e_f+U[\alpha(1-p)+\alpha^2]+\frac{Ks\alpha}{4}
+W\left[3Dp^2+\frac{D(N-24)}6p^3\right]
-\tau\sqrt{\frac D{N-1}}\sqrt{\alpha(1-p)},\quad p=\alpha/D.\tag{2}$$

This is an admissible full quantum state. Keeping the matter vacuum fixed is a variational restriction, not an assertion that it stays the vacuum of each linked graph. All spring costs are included in (2).

## 3. Every fixed positive tau lowers the energy density below bare fragments

For fixed alpha as N tends to infinity, triangle cost per vertex tends to zero and

$$e_{\rm trial}\longrightarrow e_f+\mathcal F(\alpha),\qquad
\mathcal F(\alpha)=a\alpha+U\alpha^2-\tau\sqrt\alpha,\quad a=U+Ks/4.$$

For any tau>0, sufficiently small positive alpha gives F(alpha)<0. The unique minimizer has y=sqrt(alpha)>0 satisfying

$$4Uy^3+2ay-\tau=0.$$

At small tau,

$$\alpha_*=\frac{\tau^2}{4a^2}+O(\tau^4),\qquad
\mathcal F(\alpha_*)=-\frac{\tau^2}{4a}+O(\tau^4).$$

This proves an extensive improvement over the bare fragment vacua for every fixed tau>0 and sufficiently large N. It does not prove that this trial family is the exact ground-state family or that fragments cease to be useful local building blocks.

At U=W=mu=K=1:

| tau | Optimized added degree alpha | Trial limiting energy/vertex | Reduction from e_f |
|---:|---:|---:|---:|
| 0.1 | 0.002031191232 | 1.292036786735 | 0.002257562686 |
| 1 | 0.132953488503 | 1.094303780941 | 0.199990568480 |

Here e_f=1.2942943494212455 and s=0.42141623568374054. These are variational upper bounds, not measured or exact ground energies. Optimizing a trial parameter is not fitting a Hamiltonian coupling.

## 4. Exact ground states lose overlap with the bare fragment manifold

Let P project onto all labeled zero-flip fragment scalar vacua and Q=I-P. In the established parameter region these are the zero-flip ground states and PH_0P=N e_f P. One flip leaves their degree-six sector, so PVP=0.

Distinct degree-six graphs cannot differ by exactly two edge flips: removing and adding different edges cannot restore every vertex degree. Consequently the one-flip graph supports of distinct P basis states are disjoint, and different single-edge flips of the same graph also give orthogonal graph labels. The unchanged scalar-coordinate action of an edge flip preserves the norm. Therefore

$$PVQVP=t_N^2 M P,\qquad \|QVP\|=|t_N|\sqrt M=\tau\sqrt{N/2}.$$

For a normalized exact ground state psi with energy E, the P block equation is

$$(Ne_f-E)P\psi=-PVQ Q\psi.$$

If delta=-F(alpha_*)>0, (2) gives Ne_f-E>=(delta/2)N for all sufficiently large N. Hence

$$\|P\psi\|\leq\frac{\sqrt2\tau}{\delta\sqrt N}\|Q\psi\|,\qquad
\|P\psi\|^2\leq\frac{2\tau^2}{\delta^2N}.$$

Thus the exact ground-state weight in the undressed fragment-vacuum manifold tends to zero. This is stronger than a trial-state energy comparison, but it is still NOT a proof of connected ground-state geometry. A state with a finite density of local dressing can also have vanishing overlap with its undressed vacuum.

## 5. What geometry does this particular trial state produce?

Measure the edge occupations in (2). All fragment interiors remain fixed; interfragment edges are independent Bernoulli(p). Between any two fragments there are 144 possible site edges, so the contracted graph on F fragments has independent edge probability

$$r_N=1-(1-p)^{144},\qquad (F-1)r_N\longrightarrow12\alpha.$$

It is exactly an independent-edge random graph at the fragment level. The primary Erdos-Renyi giant-component result therefore places its giant threshold at 12alpha=1 (away from the critical boundary). At the optimized unit parameters this corresponds to tau approximately 0.734401508333. This is a threshold WITHIN THE TRIAL FAMILY, not a phase boundary of H_N.

More decisively, for any fixed finite alpha the exact probability a given whole fragment has no external edge is

$$z_N=(1-p)^{12D}\longrightarrow e^{-12\alpha}>0.$$

If I_a is the isolation indicator for fragment a, for distinct a,b,

$$\Pr(I_a=I_b=1)=(1-p)^{24D-144},$$

so their covariance is O(1/N). Thus the variance of the isolated-fragment fraction is O(1/F), and that fraction converges in probability to exp(-12alpha). Full connectivity therefore fails with probability tending to one throughout this fixed-alpha trial family, even above its giant threshold.

At tau=1 and the optimized alpha, about 20.28% of fragments remain isolated in that trial ensemble. At tau=0.1 the figure is about 97.59%. These are analytically calculated trial-state occupation probabilities, not ground-state predictions.

This closes the simple inference that energy-lowering random links between fragments already produce a fully connected spatial state. A giant component alone also does not establish three-dimensional locality. No dimension or gravitational mode is claimed.

## 6. Reuse of the earlier matter-resolvent calculation

The earlier one-flip checkpoint already computed the removal, internal-addition and bridge-addition resolvent bounds. No repeat of that numerical scan is needed. For each fixed N, the diagonal second-order coefficient in tau, divided by N, is

$$-\frac{3R_{\rm remove}+(5/2)R_{\rm internal}+[(N-12)/2]R_{\rm bridge}}{N-1}.$$

No distinct fragment graphs mix at second order because they cannot differ by two flips. The coefficient tends to -R_bridge/2 as N grows. The earlier unit-parameter bounds give R_bridge approximately in [0.454244764172,0.455802006293], so the limiting coefficient is in approximately [-0.227901003147,-0.227122382086]. These are reused numerical bounds, not interval-arithmetic certificates.

Jensen gives the analytic lower bound R_bridge>=1/(2U+Ks/2)=1/(2a). The trial coefficient -1/(4a), approximately -0.2261718750, is therefore consistent with the full virtual-matter calculation being at least as favorable.

Crucially this is a limit of finite-N perturbative coefficients. The radius of convergence has NOT been proved uniform in N, so it cannot be used as a thermodynamic energy expansion or to identify a ground-state phase. The nonperturbative variational and overlap results above do not require that exchange of limits.

## 7. Independent checks and reproduction

Constructed the exact 24-site fragment stiffness inverse square root to check its diagonal s and the added spring expectation. Independently counted expected triangles through Tr Q^3/6, where Q is the matrix of independent edge-occupation probabilities with fixed fragment interiors. Both agree with (2) to floating-point precision. Evaluated finite-N formula convergence at N=24,1200,120000 without simulating graphs of those sizes. No Monte Carlo, paid compute or repeated graph scan.

```python
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import block_diag
mu=K=U=W=1.
s=(1/mu+10/np.sqrt(mu*mu+6*K)+1/np.sqrt(mu*mu+12*K))/12
ef=(mu+10*np.sqrt(mu*mu+6*K)+np.sqrt(mu*mu+12*K))/24
a=U+K*s/4

def quantities(N,alpha,tau):
 D=N-12;p=alpha/D
 tri_per_vertex=3*D*p*p+D*(N-24)*p**3/6
 shift=U*(alpha*(1-p)+alpha*alpha)+K*s*alpha/4+W*tri_per_vertex-tau*np.sqrt(D/(N-1))*np.sqrt(alpha*(1-p))
 return shift,tri_per_vertex

# Independent matrix covariance and explicit triangle combinatorics, no sampling.
N=24; B=np.zeros((12,12));B[:6,6:]=B[6:,:6]=1
A=block_diag(B,B);d,V=np.linalg.eigh(np.eye(N)+6*np.eye(N)-A)
Oinv=(V*(1/np.sqrt(d)))@V.T
assert np.allclose(np.diag(Oinv),s)
alpha=.13;p=alpha/(N-12)
Q=A.copy();Q[:12,12:]=p;Q[12:,:12]=p
tri=np.trace(Q@Q@Q)/6
_,tri_formula=quantities(N,alpha,1)
assert abs(tri/N-tri_formula)<1e-12
# Trace(Q^3) counts products of independent distinct edge occupations for triangles.
bridge_matter=0.
for i in range(12):
 for j in range(12,24):
  b=np.eye(N)[i]-np.eye(N)[j]
  bridge_matter+=K*p*(b@Oinv@b)/4
assert abs(bridge_matter/N-K*s*alpha/4)<1e-12
print('24-site covariance and independent triangle/matter formulas passed')
for tau in (.1,1.):
 y=brentq(lambda y:4*U*y**3+2*a*y-tau,0,tau/(2*a))
 alpha=y*y;shift=a*alpha+U*alpha**2-tau*y
 print('tau',tau,'alpha',alpha,'limiting energy/vertex',ef+shift,'shift',shift,'isolated-fragment fraction',np.exp(-12*alpha))
 for N in (24,1200,120000):
  value,_=quantities(N,alpha,tau)
  iso=np.exp(12*(N-12)*np.log1p(-alpha/(N-12)))
  print('  N',N,'shift',value,'isolated fraction',iso)
print('trial giant threshold tau',(2*a+U/3)/np.sqrt(12))
f=lambda d:(d-6)**2+.5-np.sqrt(d)-ef
print('unit-tau ground mean-degree allowed interval:',brentq(f,0,6),brentq(f,6,20))
```

## Decision and next dependency

The authorized normalization survives the first stability test: energy is bounded per vertex and ground-state expected mean degree stays bounded. Bare fragment vacua are not the thermodynamic ground sector at any fixed positive tau: an extensive lowering and vanishing bare-vacuum weight are proved.

Close the independent sparse-link trial route as a proof of fully connected space: it leaves a positive fraction of isolated fragments at every fixed finite alpha. Do NOT close the normalized Hamiltonian itself; its correlated ground-state connectivity remains open. A correlated state can suppress isolated pieces without increasing mean degree, so trial-family failure is not a no-go theorem for this Hamiltonian.

The next useful calculation is a correlated-link variational construction with an explicitly controlled probability of isolated fragments and an exactly computed flip expectation, compared against (2). Conditioning a trial state on connectivity changes its amplitudes and flip matrix elements; those must be computed rather than reusing the independent-edge value. No new physical term is needed for that calculation and no further model choice is presently required.

No spin-two sector, constraint algebra, emergent dimension or Einstein limit is established. The gravitational clock transfer remains closed at its previously recorded area-dressed spectral estimate. Local CPU only, no subagents or repository modifications; hyperfield-stages and main are untouched.
