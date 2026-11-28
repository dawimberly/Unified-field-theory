import numpy as np
rng=np.random.default_rng(20261127)
for D in [8,16,32]:
 levels=np.array([0,1,3]);c=rng.normal(size=3)+1j*rng.normal(size=3);c/=np.linalg.norm(c)
 psi=np.zeros((D,3),complex)
 for j,n in enumerate(levels):psi[n,j]=c[j]
 residual=(-np.arange(D)[:,None]+levels[None,:])*psi
 assert np.linalg.norm(residual)==0
 times=2*np.pi*np.arange(D)/D
 clocks=np.exp(1j*np.outer(times,np.arange(D)))/np.sqrt(D)
 assert np.max(abs(clocks@clocks.conj().T-np.eye(D)))<1e-13
 for t,clock in zip(times,clocks):
  conditional=clock.conj()@psi
  assert abs(np.vdot(conditional,conditional).real-1/D)<1e-14
  state=conditional*np.sqrt(D)
  target=c*np.exp(-1j*levels*t)
  assert np.max(abs(state-target))<1e-13
  for eps in [.05,.2,.4]:
   rho=np.zeros((3,3),complex)
   for shift,w in [(-1,eps),(0,1-2*eps),(1,eps)]:
    v=c*np.exp(-1j*levels*(t+shift*2*np.pi/D));rho+=w*np.outer(v,v.conj())
   pure=np.outer(target,target.conj())
   gap=levels[:,None]-levels[None,:]
   factor=1-2*eps+2*eps*np.cos(gap*2*np.pi/D)
   assert np.max(abs(rho-pure*factor))<1e-13
 # No finite-dimensional exact canonical commutator.
 H=np.diag(-np.arange(D));T=clocks.conj().T@np.diag(times)@clocks
 comm=T@H-H@T
 assert abs(np.trace(comm))<1e-12
 assert np.linalg.norm(comm-1j*np.eye(D))>=np.sqrt(D)-1e-12
 print('D, conditional clock checks:',D,D,'blur cases:',3*D)
print('PASS: 56 conditional histories and 168 clock-blur density matrices; exact constraint and periodicity.')
