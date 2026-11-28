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
