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
