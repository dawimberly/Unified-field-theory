import numpy as np
import mpmath as mp
mp.mp.dps=60
# x=1/s=4 G_N hbar/A. Paper's fixed-polarization/radial-sector overlap.
def exact(x):return x*x*mp.polylog(2,mp.exp(-2j*x))/2
# Explicit finite sums with rigorous nonoscillatory tail bound.
maxfrac=0
for xf in [.05,.2,.7,1.4,3.141592653589793]:
 x=mp.mpf(xf)
 for N in [100,1000,10000]:
  k=np.arange(1,N+1,dtype=float)
  val=float(x*x)/2*np.sum(np.exp(-2j*float(x)*k)/(k*k))
  error=abs(complex(exact(x))-val);bound=float(x*x)/(2*N)
  assert error<=bound+1e-14
  maxfrac=max(maxfrac,error/bound)
 assert abs(exact(x))<=mp.pi**2*x*x/12+mp.mpf('1e-50')
print('PASS 15 explicit sums with certified tails; max error/tail bound:',maxfrac)
# Exact small-x expansion through x^5; remainder is O(x^7) on this branch.
def approx(x):
 return mp.pi**2*x*x/12-mp.pi*x**3/2+1j*x**3*(mp.log(2*x)-1)+x**4/2-1j*x**5/18
errs=[]
for x in map(mp.mpf,['.08','.04','.02','.01']):
 er=abs(exact(x)-approx(x));errs.append(er)
 print('x, remainder:',mp.nstr(x),mp.nstr(er,12))
assert all(120<float(errs[i]/errs[i+1])<136 for i in range(3))
# The logarithmic cubic contribution can be isolated without differentiating.
for x in map(mp.mpf,['.01','.001','.0001']):
 reduced=mp.im(exact(x))/x**3-mp.log(x)
 assert abs(reduced-(mp.log(2)-1))<x*x/17
print('PASS nonanalytic x^3 log(x) and 7th-order remainder scaling.')
# Connected insertion: sum(q_k²-<q_k²>) |Omega>, pair coefficients x/(sqrt2*k).
for N in [10,100,1000,10000]:
 k=np.arange(1,N+1,dtype=float);zeta2=np.pi*np.pi/6
 norm=np.sum(1/k**2);Rmean=2*np.sum(1/k)/norm
 R2mean=4*N/norm
 print('Pair-state cutoff, norm sum, <R>, <R²>:',N,norm,Rmean,R2mean)
 # Centered variance converges, uncentered expectation grows harmonically.
 assert norm<zeta2 and R2mean>Rmean*Rmean
# Filtered observables are different observables, used as a sensitivity control.
for delta in [.25,.5,1.]:
 target=-mp.zeta(1+2*delta)
 previous=None
 for x in map(mp.mpf,['.001','.0001','.00001']):
  val=x*x*mp.polylog(2+2*delta,mp.exp(-2j*x))/2
  error=abs(mp.im(val)/x**3-target)
  if previous is not None:assert error<previous
  previous=error
 print('Filter delta, limiting cubic imaginary coefficient:',delta,mp.nstr(target,12))
print('PASS filtered-source cubic sensitivity; no claim of unchanged physical observable.')
# Cauchy-Schwarz bound conditional on already-existing Hilbert states/unitaries.
rng=np.random.default_rng(261134924)
for n in [8,20,40]:
 def unitary():
  q,r=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))
  return q@np.diag(np.diag(r)/abs(np.diag(r)))
 U1,U2=unitary(),unitary();a=rng.normal(size=n)+1j*rng.normal(size=n);a/=np.linalg.norm(a)
 b=rng.normal(size=n)+1j*rng.normal(size=n);b/=np.linalg.norm(b)
 factors=(a.conj()@U2)*(U1@b)
 assert np.sum(abs(factors))<=1+1e-13
 assert abs(np.sum(factors)-a.conj()@U2@U1@b)<1e-13
print('PASS 3 conditional composition bounds; not a construction of continuum gravitational unitarity.')
