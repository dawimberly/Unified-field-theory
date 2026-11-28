import numpy as np
from scipy.integrate import quad
from scipy.special import gammaln
# Periodic one-polarization free null field; dimensionless theta, [Q_k,P_l]=i delta_kl.
# z(theta)=sum (Q_k cos ktheta + P_k sin ktheta)/sqrt(s*k).
# X=gamma/pi int (dz/dtheta)^2 dtheta =gamma/s sum k(Q_k^2+P_k^2).
s=100.; gamma=1.; assertions=0
rng=np.random.default_rng(20261127)
for N in [1,2,3,8,16]:
 for _ in range(3):
  Q=rng.normal(size=N); P=rng.normal(size=N); k=np.arange(1,N+1)
  def dz(t): return np.sum(np.sqrt(k/s)*(-Q*np.sin(k*t)+P*np.cos(k*t)))
  numeric=gamma/np.pi*quad(lambda t:dz(t)**2,0,2*np.pi,epsabs=1e-10,limit=300)[0]
  analytic=gamma/s*np.sum(k*(Q**2+P**2))
  assert abs(numeric-analytic)<1e-9; assertions+=1
# Independent oscillator matrix check with buffer levels before projecting squares.
D=8; a=np.diag(np.sqrt(np.arange(1,D)),1); Q=(a+a.T)/np.sqrt(2); P=(a-a.T)/(1j*np.sqrt(2))
assert np.max(np.abs((Q@Q+P@P)[:D-1,:D-1]-np.diag(2*np.arange(D-1)+1)))<1e-12; assertions+=1
print('N, bare minimum X_N, bare vacuum clock exp(X_N), uniform R_N(10) upper bound')
for N in [1,4,8,16,32,64,128]:
 c=gamma*N*(N+1)/(2*s)
 print(N,c,np.exp(c),10/(10+np.exp(c)))
# Squeezing cannot reduce oscillator uncertainty energy: <Q²+P²>=cosh(2r)>=1.
for r in np.linspace(-4,4,17):
 assert .5*np.exp(2*r)+.5*np.exp(-2*r)>=1-1e-14; assertions+=1
# Wick-subtracted total periodic generator: Xren=2gamma/s sum k n_k.
# A fixed finite-occupation vector has cutoff-independent exponential-clock energy.
occupations={1:2,3:1,7:1}
for N in [7,16,64,128]:
 e=2*gamma/s*sum(k*n for k,n in occupations.items() if k<=N)
 assert abs(e-.24)<1e-14; assertions+=1
# Commuting coordinate-only benchmark: Gaussian damping requires a non-small UV squeeze.
# eta_N ∝ exp[-beta sum k²q_k²] Omega_N; log overlap computed exactly.
beta=.5
for N in [8,32,128,512,2048]:
 k=np.arange(1,N+1)
 log_overlap=np.sum(.25*np.log1p(2*beta*k/s)-.5*np.log1p(beta*k/s))
 print('damped-state overlap',N,np.exp(log_overlap))
# Normal ordering of a local positive square loses positivity already for one oscillator.
local_ren=(Q@Q-.5*np.eye(D))[:D-1,:D-1]
assert np.linalg.eigvalsh(local_ren)[0]<0; assertions+=1
print('local Wick-square smallest finite projected eigenvalue',np.linalg.eigvalsh(local_ren)[0])
print('PASS',assertions,'assertions; all computations are benchmarks, not the full nonlinear clock.')
