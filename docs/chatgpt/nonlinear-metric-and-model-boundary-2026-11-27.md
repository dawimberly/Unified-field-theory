# Nonlinear metric matching and the model-definition boundary

2026-11-27. Continues metric-source-matching-2026-11-27.md. Scope: the existing nonsingular algebraic metric branch, fixed matter configurations, and symbolic reduced quantum measure. No new physical regulator, measure, contour, stochastic law or matter interaction is adopted.

## Result and stopping condition

DERIVED: explicit cubic and quartic stationary metric-source terms, verified against full symmetric-matrix stationary equations. These are local source-conversion terms, not graviton self-interaction amplitudes. An exact isotropic solution supplies an independent all-orders special case.

DERIVED: a normalized source-deformed constraint can be matched to the original composite source by a specified field-dependent insertion, to all orders as a formal local identity on a single regular branch. That construction cannot select the reduced quantum measure or establish equivalence to an unrestricted metric integral.

CITED/INFERENCE: primary order-reduction papers support a declared approximation with a controlled domain. They do not prove that deleting poles or imposing a future boundary condition preserves an exact microscopic theory. The pending literature comparison is now accessible and completed at this level.

STOP for a consequential model choice before deriving a new physical propagator. The current sources do not fix a common physical short-distance regulator, reduced measure and Lorentzian/state prescription. Continuing the same stationary expansion to fifth order would not fill that gap. Other research remains possible, but selecting the next microscopic theory changes the physical question rather than completing a routine algebraic step.

## Primary inputs inspected before new tests

- Carone, Erlich and Vaman, Emergent gravity from vanishing energy-momentum tensor, JHEP 03 (2017) 134, https://arxiv.org/pdf/1610.08521; section II, action, constrained integral, metric elimination and clock gauge.
- Criado and Perez-Victoria, Field redefinitions in effective theories at higher orders, JHEP 03 (2019) 038, https://arxiv.org/pdf/1811.09413; section II on sources and Jacobians. Full generating-functional equality requires transforming both; on-shell equivalence has additional premises.
- Parker and Simon, Einstein equation with quantum corrections reduced to second order, Phys. Rev. D 47 (1993) 1339, https://arxiv.org/pdf/gr-qc/9211002, DOI https://doi.org/10.1103/PhysRevD.47.1339. Read introductory domain/truncation justification and the start of the semiclassical formulation.
- Flanagan and Wald, Does backreaction enforce the averaged null energy condition in semiclassical gravity?, Phys. Rev. D 54 (1996) 6233, https://arxiv.org/pdf/gr-qc/9602052, DOI https://doi.org/10.1103/PhysRevD.54.6233; section IV, particularly oscillatory examples and reduction of order. Their long-wavelength interpretation is not an assertion of the exact equations at all scales; different Green-function prescriptions can agree perturbatively while differing nonperturbatively.
- Carone, Composite gravitons from metric-independent quantum field theories, https://arxiv.org/pdf/1911.13166; section III B footnote 4 expressly distinguishes constrained integration from ordinary auxiliary integration; section V describes physical UV completion as unresolved. This review is supplementary to the peer-reviewed primary derivations above.

Repository RESEARCH_STATUS.md and experiments/research_decision_2026_10_30/DECISION_MEMO.md were read. Completed pole inventories and Ward scans were not repeated.

## 1. Metric expansion

ASSUMED algebraic bookkeeping patch: positive-definite matrices, fixed $H=VI$, nonzero $V$, zero-source stationary metric $g=I$, and independent symmetric source $J$. This patch computes coefficients; it is not a convergent Euclidean quantum-gravity prescription. Define

$$\ell(g)=\sqrt{\det g}\,[\tfrac12\operatorname{tr}(g^{-1})-1],\quad P=J/V.$$

Let $F(J)$ be the local stationary value of $V\ell(g)-\operatorname{tr}(Jg)$ on the branch connected to $I$. Write $p_n=\operatorname{tr}(P^n)$. Then

$$\frac{F}{V}=1-p_1+f_2+f_3+f_4+O(P^5),$$

$$f_2=-p_2+\tfrac12p_1^2,$$

$$f_3=-\tfrac13p_1^3+2p_1p_2-\tfrac83p_3,$$

$$f_4=\tfrac38p_1^4-\tfrac72p_1^2p_2+\tfrac52p_2^2+8p_1p_3-10p_4.$$

DERIVED: these are coefficients of the stationary action with a minus-sign source. The corresponding exponential is $e^{-F}$. They must not be assigned the opposite sign when comparing generating functions. In this convention the composite-only exponent corresponds to $F_c=V-\operatorname{tr}J$ at the fixed configuration; all $f_n$, $n\geq2$, are additional stationary source dependence.

## 2. Derivation of the nonlinear coefficients

For $g=I+h$, write $t_n=\operatorname{tr}(h^n)$. The homogeneous action terms are

$$\ell_2=\tfrac14t_2-\tfrac18t_1^2,$$
$$\ell_3=-\tfrac13t_3+\tfrac14t_1t_2-\tfrac1{24}t_1^3,$$
$$\ell_4=\tfrac38t_4-\tfrac14t_1t_3-\tfrac3{32}t_2^2+\tfrac3{32}t_1^2t_2-\tfrac1{128}t_1^4.$$

The linear metric shift is $u=2(P-I p_1/2)$. Let the Hessian inverse in these dimensionless variables be $A^{-1}X=2(X-I\operatorname{tr}X/2)$ and let

$$v=B[u,u]=-2u^2+\tfrac12I\operatorname{tr}(u^2)+(\operatorname{tr}u)u-\tfrac14I(\operatorname{tr}u)^2.$$

Then $f_3=\ell_3(u)$ and $f_4=\ell_4(u)-\operatorname{tr}(vA^{-1}v)/8$. Substitution gives the invariant formulas above. The quartic exchange-of-stationary-shift term is necessary; evaluating only the bare quartic action at $u$ would be incorrect.

At a general positive-definite stationary metric $G$, put $g=G^{1/2}(I+h)G^{1/2}$ and $w=V\sqrt{\det G}$. Replace $P$ above by $G^{1/2}JG^{1/2}/w$, so the stationary density is $w[1-p_1+f_2+f_3+f_4+\cdots]$. This also displays the field dependence that must remain inside the matter integral. Algebraic continuation of coefficients to a regular Lorentzian patch does not specify an integration cycle.

If $w=O(N)$ with fixed source components, source order $n$ scales as $N^{1-n}$. This statement applies to the fixed-configuration stationary conversion. It is not a completed large-N counting of matter cumulants or a proof of measure equivalence.

## 3. Exact special cases and verification

DERIVED: for $J=jI$, set $k=j/V$. The stationary metric and value are exactly

$$g=(1-2k)I,\qquad F/V=1-4k+4k^2.$$

The positive-definite branch requires $1-2k>0$. Both displayed cubic and quartic invariants vanish identically in this direction. At $k=1/2$ the metric is singular, outside the regular-branch analysis.

For a traceless source with eigenvalues $(p,-p,0,0)$, $f_3=0$ but $f_4=-10p^4$. Therefore isotropic cancellation cannot justify dropping nonlinear terms for general sources.

PASS: 20 exact full ten-component symmetric-matrix stationary solves, using five randomly rotated source matrices and strengths $0.08,0.04,0.02,0.01$. Gradient residuals are below $10^{-10}$; all returned matrices remain positive definite. Remainders after quartic truncation fall approximately by $2^5$ when source amplitude is halved; measured initial ratios range from 29.25 to 37.47 and approach 32. Exact symbolic isotropic checks pass. No global branch uniqueness or Lorentzian numerical integration is claimed.

## 4. All-orders constraint-source identity

DERIVED: let $S_g(G)=0$, $S_r=S(G)$ and let $g_J$ be the unique local simple root of $E_J(g)=S_g(g)-J=0$ in the chosen real finite-dimensional branch. With $F_J=S(g_J)-J\cdot g_J$,

$$\int dg\,\delta[E_J(g)]|\det \partial_gE_J|\,e^{-S(g)+J\cdot g}=e^{-F_J}.$$

To reproduce a source for the already defined composite $G$, the integrand must additionally contain

$$\exp[F_J-S_r+J\cdot G].$$

The product is exactly $\exp[-S_r+J\cdot G]$. This is a normalized-delta identity, not an unrestricted auxiliary-field integral. Keeping the original root fixed instead of deforming it reproduces the composite directly and needs no such compensator. Gauge quotient, complex cycles and singular roots require separate treatment.

In the metric expansion the compensator exponent begins with $V(f_2+f_3+f_4)$ in the normalized $G=I$ patch. Its coefficients depend on the matter configuration through $V,G$. They cannot generally be replaced by ensemble averages without changing higher connected responses.

The hierarchy is therefore structurally solved at the level of conditional stationary constraints. No amount of extending this identity alone supplies the missing physical reduced measure.

## 5. Order reduction: bounded conclusion

CITED: Parker–Simon use perturbative consistency of the semiclassical expansion. Flanagan–Wald distinguish selecting exact solutions from modifying equations to a stated low-energy accuracy and show limitations of requiring exact perturbative analyticity. Neither paper licenses treating an arbitrary leading-N nonlocal determinant as an exact healthy theory after removing its unwanted solutions.

DERIVED control example, not a rerun of repository kernels: let

$$D(q)=\frac1{q(1+a q)},\qquad D_n(q)=\frac1q\sum_{r=0}^n(-a q)^r.$$

For $|a q|<1$, the relative truncation error is exactly $|a q|^{n+1}$. The additional root of the denominator is at $q=-1/a$, where that expansion parameter has magnitude one. Its absence from any finite series is no proof that the exact theory lacks it. Conversely, an EFT with a justified low-energy domain need not interpret that exact resummed root as its own prediction.

For the oscillatory equation $\epsilon^2g''+g=\rho$, the formal reduced series is $g\sim\sum_{n\geq0}(-1)^n\epsilon^{2n}\rho^{(2n)}$. With $\rho(t)=e^{-t^2/(2T^2)}$, its terms at zero have magnitudes $(2n)!/(2^n n!)\,(\epsilon/T)^{2n}$. Successive ratios are $(2n+1)(\epsilon/T)^2$, so the infinite series diverges for every nonzero ratio. A finite asymptotic approximation may remain useful. Infinite convergence and a unique exact boundary prescription do not follow.

PASS: 36 finite-series remainder comparisons and elementary divergence-ratio checks. These controls add no pole inventories. A syntax typo introduced while appending the independent isotropic assertions was corrected before the final successful run; it changed no result.

## 6. Input contract and branch closures

| Requirement for a physical response | Current status |
|---|---|
| Algebraic action and regular stationary branch | Specified locally; source expansion derived |
| Same composite observable and source prescription | Explicit conditional matching construction available |
| Physical short-distance regulator of the reduced nonpolynomial theory | Not selected or supplied by this calculation |
| Reduced measure and gauge treatment with controlled N scaling | Symbolic; not established equivalent to unrestricted auxiliary integration |
| Lorentzian cycle, state and physical response prescription | Not derived |
| Healthy spectrum and universal nonlinear gravity | Not established |

Close: automatic constrained/auxiliary equivalence inferred from a common zero-source action; replacing field-dependent source contacts with a constant at all orders; using order reduction as an exact-spectrum cure without an EFT domain; identifying the local trace-subtracted tensor with a propagating graviton.

Keep open: a genuinely defined constrained microscopic theory; a controlled low-energy EFT as a benchmark; different microscopic models supporting emergent geometry. These are distinct choices. The existing clock/wave intuition does not determine the missing microscopic quantum rules.

Recommended next decision for the user: authorize constructing an explicitly labeled microscopic candidate with additional assumptions, rather than silently treating the existing formal regulator as physical. Within that authorization, regulator and measure candidates can be compared and rejected without repeatedly asking about technical implementation. The alternative is a deliberately limited low-energy EFT study, which cannot by itself meet the microscopic unification goal.

No paid computation, repository write, new physical model or empirical discovery is claimed.

## Reproduction: metric calculation

```python
import sympy as s
import numpy as np
from scipy.optimize import root
# Trace invariants of h and dimensionless source P=J/V at g=I.
p=s.symbols('p0:4',real=True)
P=s.diag(*p); U=2*(P-s.eye(4)*s.trace(P)/2)
tr=lambda x:s.trace(x)
L3=lambda x:-tr(x**3)/3+tr(x)*tr(x*x)/4-tr(x)**3/24
L4=lambda x:3*tr(x**4)/8-tr(x)*tr(x**3)/4-3*tr(x*x)**2/32+3*tr(x)**2*tr(x*x)/32-tr(x)**4/128
# derivative of cubic homogeneous polynomial is B[u,u]/2.
v=-2*U*U+s.eye(4)*tr(U*U)/2+tr(U)*U-s.eye(4)*tr(U)**2/4
Ai=lambda x:2*(x-s.eye(4)*tr(x)/2)
f3=s.expand(L3(U)); f4=s.expand(L4(U)-tr(v*Ai(v))/8)
e=[tr(P),tr(P*P),tr(P**3),tr(P**4)]
cs=s.symbols('c0:4'); ds=s.symbols('d0:5')
cubic=cs[0]*e[0]**3+cs[1]*e[0]*e[1]+cs[2]*e[2]
quart=ds[0]*e[0]**4+ds[1]*e[0]**2*e[1]+ds[2]*e[1]**2+ds[3]*e[0]*e[2]+ds[4]*e[3]
sol3=s.solve(s.Poly(f3-cubic,*p).coeffs(),cs[:3]);sol4=s.solve(s.Poly(f4-quart,*p).coeffs(),ds)
f3=s.factor(cubic.subs(sol3));f4=s.factor(quart.subs(sol4))
print('F3=',f3);print('F4=',f4)
f2=-tr(P*P)+tr(P)**2/2
# Solve exact stationary equation for ten independent components; rotated sources.
rng=np.random.default_rng(271127)
basis=[]
for i in range(4):
 for k in range(i,4):
  b=np.zeros((4,4)); b[i,k]=b[k,i]=1/(np.sqrt(2) if i!=k else 1);basis.append(b)
B=np.array(basis)
errs=[]; rat=[]
for trial in range(5):
 Q,_=np.linalg.qr(rng.normal(size=(4,4))); eig=rng.normal(size=4);eig/=np.linalg.norm(eig)
 J0=Q@np.diag(eig)@Q.T
 fn=s.lambdify(p,1-sum(p)+f2+f3+f4,'numpy')
 this=[]
 for eps in [.08,.04,.02,.01]:
  J=eps*J0
  def grad(z):
   g=np.eye(4)+np.einsum('i,ijk->jk',z,B);gi=np.linalg.inv(g);sq=np.sqrt(np.linalg.det(g))
   K=sq*(-.5*gi@gi+.5*gi*(.5*np.trace(gi)-1))-J
   return np.einsum('ij,kij->k',K,B)
  z0=np.einsum('ij,kij->k',2*(J-.5*np.eye(4)*np.trace(J)),B)
  sol=root(grad,z0,tol=1e-11);assert np.linalg.norm(grad(sol.x))<1e-10
  g=np.eye(4)+np.einsum('i,ijk->jk',sol.x,B)
  assert np.min(np.linalg.eigvalsh(g))>0
  exact=np.sqrt(np.linalg.det(g))*(.5*np.trace(np.linalg.inv(g))-1)-np.trace(J@g)
  approx=fn(*(eps*eig))
  er=abs(exact-approx);this.append(er)
 errs.append(this);rat.append([this[i]/this[i+1] for i in range(2)])
print('Remainder errors:',errs)
print('Halving-source ratios (expected 32 generically):',rat)
assert all(20<r<45 for row in rat for r in row)
print('PASS: 20 full symmetric-matrix stationary solves; fifth-order remainders.')
# Isotropic source admits an exact solution on its positive-definite branch.
k=s.symbols('k',real=True)
assert s.simplify(f3.subs(dict(zip(p,[k]*4))))==0
assert s.simplify(f4.subs(dict(zip(p,[k]*4))))==0
x=1-2*k
assert s.expand(2*x-x*x-4*k*x-(1-4*k+4*k*k))==0
print('PASS: exact isotropic solution g=(1-2*j/V)I; higher source orders vanish.')
```

## Reproduction: order-reduction controls

```python
import numpy as np
# For D(q)=1/[q(1+a*q)], the n-th perturbative inverse has
# relative error |a*q|^(n+1). A zero of the bracket has |a*q|=1.
for a in [.1,1.,10.]:
 for q in [.01/a,.05/a,.2/a]:
  x=a*q
  exact=1/(q*(1+x))
  for n in [0,1,2,3]:
   approx=sum((-x)**k for k in range(n+1))/q
   assert np.isclose(abs((exact-approx)/exact),x**(n+1),rtol=1e-7,atol=1e-14)
 assert abs(a*(-1/a))==1
# Gaussian drive in epsilon² g''+g=rho: at t=0 formal term is
# (2n)!/(2^n n!) * (epsilon/T)^(2n), ratio (2n+1)(epsilon/T)^2.
for r in [.1,.2,.4]:
 ratios=[(2*n+1)*r*r for n in range(100)]
 assert any(x>1 for x in ratios)
print('PASS: 36 finite-series remainder checks; pole expansion fails at |a*q|=1.')
print('Gaussian derivative series eventually diverges for every nonzero epsilon/T.')
```
