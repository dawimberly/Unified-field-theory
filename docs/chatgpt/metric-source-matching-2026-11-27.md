# Metric sources: matching beyond the two-point response

2026-11-27. Continues tensor-spectrum-and-metric-constraint-2026-11-27.md. No new physical measure, contour or gravity model is selected. All calculations are finite-dimensional or finite-regulator algebra; the reduced matter measure remains symbolic.

## Findings

DERIVED: sourcing the existing composite metric and eliminating a source-deformed auxiliary metric are different operations. Their difference begins with a local quadratic source term, but a field-dependent coefficient also changes higher connected correlations. A single numerical two-point subtraction does not generally match them.

DERIVED: an exact normalized Gaussian example exhibits this mismatch through fourth order, and supplies an exact source insertion that removes it at every order. This is a counterexample to automatic equivalence, not a construction of the physical gravitational measure.

DERIVED: the existing algebraic metric action has an indefinite stationary Hessian. Its local inverse has a familiar trace-subtracted tensor structure but no momentum pole. This tensor structure alone cannot establish propagating gravity.

## Primary literature read before these checks

CITED: J. C. Criado and M. Perez-Victoria, Field redefinitions in effective theories at higher orders, JHEP 03 (2019) 038, https://arxiv.org/pdf/1811.09413, DOI https://doi.org/10.1007/JHEP03(2019)038. Section 2, especially equations 2.1–2.6, distinguishes full generating-functional matching, including sources and Jacobians, from on-shell equivalence under suitable local perturbative redefinitions. Section 3 explains the limits of substituting classical equations of motion beyond linear order. This paper does not prove equivalence for the constrained gravity construction studied here.

CITED background: C. D. Carone, Composite Gravitons from Metric-Independent Quantum Field Theories, https://arxiv.org/pdf/1911.13166. Its opening formulation and large-N discussion distinguish the metric-independent model and a specially tuned resummed graviton pole. This batch does not re-evaluate that pole or certify its quantum completion.

Local inputs: previous report's constraint and the repository's matched-constraint identity. Ordinary auxiliary integration and a normalized delta constraint must remain distinct.

## 1. Two source prescriptions

ASSUMED: a nonsingular algebraic branch, a regulated reduced measure $d\mu(\phi)$ and a stationary auxiliary solution $g=G(\phi)$. For an explicitly defined metric component observable, the composite generating function is

$$Z_c[J]=\int d\mu(\phi)\exp[-S_r(\phi)+J\cdot G(\phi)].$$

A normalized delta insertion reproduces this exactly:

$$Z_c[J]=\int d\mu(\phi)\,dg\,\delta[g-G(\phi)]
\exp[-S_r(\phi)+J\cdot g].$$

On the previous report's real simple-root branch, replacing this delta by $|\det T_g|\delta[T]$ is an identity with the same source and reduced measure. It is not unrestricted integration over $g$. Diffeomorphism fixing, regulator and Lorentzian cycle definitions remain outside this pointwise identity.

Instead adding $-J\cdot g$ to an auxiliary action and then solving its stationary equation moves the stationary point. There is no reason for that operation to generate only $J\cdot G$.

## 2. General stationary elimination through quartic order

DERIVED: use Euclidean-style signs for algebraic bookkeeping, not a proposed convergent gravitational integral. Write the action near its zero-source stationary point as

$$S(G+x)=S_r+\tfrac12 A[x,x]+\tfrac16 B[x,x,x]+\tfrac1{24}C[x,x,x,x]+\cdots,$$

with invertible $A$. Put $u=A^{-1}J$ and define $v_a=B_{abc}u_bu_c$. The stationary value of $S(g)-J\cdot g$ is

$$F(J)=S_r-J\cdot G-\tfrac12J\cdot A^{-1}J
+\tfrac16 B[u,u,u]+\tfrac1{24}C[u,u,u,u]
-\tfrac18 v\cdot A^{-1}v+O(J^5).$$

Thus even tree-level stationary elimination has quadratic, cubic and quartic source terms. It is not the full auxiliary path integral: fluctuation determinants, measure dependence and contours can add further contributions. In a scalar coordinate this becomes

$$F=S_r-JG-\frac{J^2}{2a}+\frac{bJ^3}{6a^3}
+\left(\frac{d}{24a^4}-\frac{b^2}{8a^5}\right)J^4+O(J^5).$$

## 3. Exactly solvable counterexample

ASSUMED illustrative positive Gaussian conditional distribution, unrelated to a choice of gravitational contour:

$$S(\phi,g)=S_r(\phi)+\frac{[g-G(\phi)]^2}{2A(\phi)},\qquad A(\phi)>0.$$

Normalize its auxiliary measure by $dg/\sqrt{2\pi A(\phi)}$. This makes the zero-source reduced measure identical by construction. Exact integration gives

$$Z_a[J]=\int d\mu\,e^{-S_r+JG+J^2A/2},\qquad
Z_c[J]=\int d\mu\,e^{-S_r+JG}.$$

They agree at $J=0$ and in the mean, yet not generally in connected responses. If $\kappa$ denotes connected cumulants in the normalized zero-source reduced ensemble,

$$\Delta\kappa_2=\langle A\rangle,$$
$$\Delta\kappa_3=3\operatorname{Cov}(G,A),$$
$$\Delta\kappa_4=6\kappa(G,G,A)+3\operatorname{Var}(A).$$

A field-independent $A$ changes only the quadratic source term. Field dependence is the obstruction to correcting every order with its mean value alone.

For an explicit verified example take $\phi$ standard normal, $G=\phi^2$, and $A=1+c\phi^2$, $c\geq0$. In the domain where the integrals converge,

$$W_c(J)=\log Z_c(J)=-\tfrac12\log(1-2J),$$
$$W_a(J)=\tfrac12J^2-\tfrac12\log(1-2J-cJ^2).$$

| Connected order | Composite | Auxiliary minus composite |
|---|---:|---:|
| 1 | $1$ | $0$ |
| 2 | $2$ | $1+c$ |
| 3 | $8$ | $6c$ |
| 4 | $48$ | $48c+6c^2$ |

Multiplying the auxiliary source insertion by $\exp[-J^2A(\phi)/2]$ **inside** the matter integral restores exact equality for all admissible $J$. This construction is known explicitly because the conditional distribution is Gaussian; it is not evidence that the actual gravitational conditional distribution is Gaussian or even defined.

## 4. What locality does and does not imply

DERIVED: in a regulated field version with independent conditional auxiliary fluctuations at each site, the additional quadratic insertion is $\frac12\int dx\,J(x)^2 A(x,\phi)$. Its two-point difference is a contact term $\delta(x-y)\langle A(x)\rangle$. At three points there are terms of the form

$$\delta(x-y)\langle A(x)G(z)\rangle_c+\text{two permutations}.$$

They vanish when all insertion points are distinct, but have a nontrivial remaining separation on coincident-pair support. Calling them local contacts does not license deleting their field dependence in higher matching. This illustration does not establish any change of physical on-shell amplitudes; no LSZ or gravitational asymptotic-state construction has been supplied.

## 5. Existing metric action: stationary Hessian

DERIVED: take the algebraic density

$$L(g)=\sqrt{\det g}\,[\tfrac12\operatorname{tr}(g^{-1}H)-V]$$

in a positive-definite coordinate patch purely to compute its stationary algebra. Hold $H,V$ fixed and use the four-dimensional solution $H=Vg$, $V\neq0$. Then

$$\delta^2L[h,h]=\frac{\sqrt{g}V}{2}
\left\{\operatorname{tr}(g^{-1}hg^{-1}h)-\frac12[\operatorname{tr}(g^{-1}h)]^2\right\}.$$

At $g=I$ in an orthonormal basis of symmetric matrices,

$$Ah=\frac V2(h-\tfrac12I\operatorname{tr}h),\qquad
A^{-1}J=\frac2V(J-\tfrac12I\operatorname{tr}J).$$

Nine trace-free eigenvalues are $V/2$ and the trace eigenvalue is $-V/2$. Thus the real positive-definite metric integral is not a convergent positive Gaussian at this stationary point for either sign of $V$. This does not close every contour prescription; it closes an unjustified direct application of the positive Gaussian example to all ten metric components.

The quadratic stationary source correction has contraction

$$J\cdot A^{-1}J=\frac2V\left[\operatorname{tr}J^2-\tfrac12(\operatorname{tr}J)^2\right].$$

This is algebraic, with no $1/q^2$ propagator. Its tensor numerator does not supply a graviton. The action Hessian also differs from the previous constraint Jacobian $T_g$: one must include the density and index maps relating the constraint to the action derivative. Substituting the latter's inverse for $A^{-1}$ would give incorrect source coefficients.

## 6. Verification and limits

PASS: symbolic cumulants through fourth order; symbolic scalar stationary expansion through fourth order; a nontrivial diagonal metric variation verifies the stationary Hessian; 24 independent numerical quadratures for $c=0,0.2,1$ and $J=-0.2,-0.05,0.05,0.2$ match closed forms with maximum relative error $8.89\times10^{-16}$.

This is preparatory source matching, not a physical three-graviton calculation, a unitary metric measure or a derived gravitational force. No old pole scans were repeated. No paid compute or repository mutation was used.

Next bounded target: compute the cubic and quartic *metric* stationary source tensors on the same nonsingular branch, retaining their field dependence and measure separately. A physical observable comparison still needs the specified reduced quantum measure and Lorentzian contour; algebra alone cannot choose them.

## Reproduction script

```python
import sympy as s
import numpy as np
from scipy.integrate import quad
j,c=s.symbols('j c',real=True)
wc=-s.log(1-2*j)/2
wa=j*j/2-s.log(1-2*j-c*j*j)/2
expected=[0,1+c,6*c,48*c+6*c*c]
for n,e in enumerate(expected,1):
 assert s.simplify(s.diff(wa-wc,j,n).subs(j,0)-e)==0
print('Cumulant differences orders 1..4:',expected)
err=0
for cv in [0,.2,1.]:
 for J in [-.2,-.05,.05,.2]:
  def integrand(x,matched):
   A=1+cv*x*x
   return np.exp(-x*x/2+J*x*x+(0 if matched else J*J*A/2))/np.sqrt(2*np.pi)
  for matched in [False,True]:
   val=quad(lambda x:integrand(x,matched),-np.inf,np.inf,epsabs=1e-11)[0]
   exact=np.exp(J*J/2)/np.sqrt(1-2*J-cv*J*J) if not matched else 1/np.sqrt(1-2*J)
   err=max(err,abs(val/exact-1)); assert abs(val/exact-1)<1e-10
print('24 exact-integral comparisons maximum relative error:',err)
# Hessian along generic symmetric direction at g=I, H=V I.
t,V=s.symbols('t V',real=True)
D=s.diag(1,2,-1,3)
g=s.eye(4)+t*D
L=s.sqrt(g.det())*(V*s.trace(g.inv())/2-V)
hess=s.diff(L,t,2).subs(t,0)
expectedH=V/2*(s.trace(D*D)-s.trace(D)**2/2)
assert s.simplify(hess-expectedH)==0
# Generic cubic/quartic saddle expansion, S=a*x²/2+b*x³/6+d*x⁴/24.
a,b,d=s.symbols('a b d',nonzero=True)
x=j/a-b*j*j/(2*a**3)+(b*b/(2*a**5)-d/(6*a**4))*j**3
F=a*x*x/2+b*x**3/6+d*x**4/24-j*x
E=-j*j/(2*a)+b*j**3/(6*a**3)+(d/(24*a**4)-b*b/(8*a**5))*j**4
assert s.series(F-E,j,0,5).removeO().expand()==0
print('PASS metric Hessian and saddle expansion through quartic source.')
```
