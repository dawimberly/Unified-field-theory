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
