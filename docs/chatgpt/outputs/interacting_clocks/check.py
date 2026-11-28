import numpy as np
from scipy.linalg import expm
# Analytic commuting clock constraint, finite energy sectors.
E=np.array([0.,.7,1.8]);rng=np.random.default_rng(271127)
for g in [-.2,0.,.3]:
 assert np.min(1+g*E)>0
 p=-E/(1+g*E)
 assert np.max(abs(p+E+g*p*E))<1e-14
 for t in [0.,.3,1.,4.]:
  c=rng.normal(size=3)+1j*rng.normal(size=3);c/=np.linalg.norm(c)
  psi=c*np.exp(1j*p*t);der=1j*p*psi
  assert np.max(abs(1j*(1+g*E)*der-E*psi))<1e-13
  assert abs(np.vdot(psi,psi)-1)<1e-13
  gap=E[2]/(1+g*E[2])-E[1]/(1+g*E[1])
  assert abs(gap-(E[2]-E[1])/((1+g*E[2])*(1+g*E[1])))<1e-14
print('PASS 12 commuting conditional evolutions and exact nonlinear gaps.')
# Clock C interacts with B, probe A is read relative to C.
EA=np.array([0.,1.]);EB=np.array([0.,2.]);initial=np.ones(4)/2
for g in [.05,.2,-.2]:
 rates=1/(1+g*EB)
 H=np.diag(((EA[:,None]+EB[None,:])*rates[None,:]).reshape(-1))
 for t in [.2,1.,3.,7.]:
  v=(expm(-1j*H*t)@initial).reshape(2,2)
  rho=v@v.conj().T
  chi=np.mean(np.exp(1j*t*rates))
  assert abs(rho[0,1]-chi/2)<1e-13
  assert abs(np.trace(rho@rho).real-(1+abs(chi)**2)/2)<1e-13
print('PASS 12 quantum-environment clock coherence and purity comparisons.')
# Positive scalar mediator, exact completion of square for bounded-energy sectors.
N=12;K=np.eye(N)*2.2
for i in range(N):K[i,(i+1)%N]=K[(i+1)%N,i]=-1
G=np.linalg.inv(K);ga=.1;gb=.2
for ea in [0.,1.]:
 for eb in [0.,.7]:
  J=np.zeros(N);J[0]=ga*ea;J[4]=gb*eb
  shift=-G@J;exact=.5*shift@K@shift+J@shift
  assert abs(exact+.5*J@G@J)<1e-14
  for q in [rng.normal(size=N) for _ in range(3)]:
   assert abs((.5*q@K@q+J@q)-(.5*(q+G@J)@K@(q+G@J)-.5*J@G@J))<1e-12
clock_shift=-ga*gb*G[0,4]*.7
print('Mediator example neighbor-induced probe gap shift:',clock_shift)
print('PASS 16 source-sector completion and stationary-energy checks.')
