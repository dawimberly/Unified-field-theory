import numpy as np
from scipy.linalg import expm
D=8;a=np.zeros((D,D),complex)
for n in range(1,D):a[n-1,n]=np.sqrt(n)
number=a.conj().T@a;vac=np.eye(D)[:,0]
for variance in [.03,.2,1.]:
 q=np.sqrt(variance)*(a+a.conj().T);Q=q@q-variance*np.eye(D)
 pair=Q@vac
 assert abs(np.vdot(pair,pair)-2*variance**2)<1e-14
 for theta in [0.,.1,.7,2.]:
  U=expm(-1j*theta*number)
  val=np.vdot(pair,U@pair)
  assert abs(val-2*variance**2*np.exp(-2j*theta))<1e-14
print('PASS: 12 independent oscillator-matrix checks of centered Wick factor 2 and pair phase.')
