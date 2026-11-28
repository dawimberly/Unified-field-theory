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
