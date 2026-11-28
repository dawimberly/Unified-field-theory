import numpy as np
from scipy.special import ive
from scipy.integrate import quad
# Infinite cubic-lattice resolvent K=mu²+L, heat-kernel representation.
def green(vec,mu=0.):
 def f(t):return np.exp(-mu*mu*t)*np.prod([ive(abs(v),2*t) for v in vec])
 return quad(f,0,np.inf,epsabs=1e-12,epsrel=2e-9,limit=400)[0]
errs=[]
for r in [4,8,16,32]:
 g=green((r,0,0));ratio=4*np.pi*r*g;errs.append(abs(ratio-1))
 print('Massless axis r,G, ratio to 1/(4pi r):',r,g,ratio)
assert all(errs[i+1]<errs[i] for i in range(3)) and errs[-1]<.001
for vec in [(3,4,0),(4,4,4),(8,8,8)]:
 r=np.linalg.norm(vec);ratio=4*np.pi*r*green(vec)
 assert abs(ratio-1)<.03
 print('Nonaxis vector, continuum ratio:',vec,ratio)
for r in [4,8,16]:
 mu=.1;g=green((r,0,0),mu);cont=np.exp(-mu*r)/(4*np.pi*r)
 print('Massive axis, ratio to continuum Yukawa:',r,g/cont)
 assert abs(g/cont-1)<.04
print('PASS: 10 independent infinite-lattice Green integrals; correct scalar 1/r and screened regimes.')
