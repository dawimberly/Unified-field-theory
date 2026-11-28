import numpy as np
from scipy.linalg import solve_continuous_lyapunov
# Add momenta: oscillatory response is possible, but local thermal noise is not quantum vacuum noise.
gamma=.2;hbar=1.;T=.5
for stiffness in [.04,.25,1.,4.,9.]:
 omega=np.sqrt(stiffness);A=np.array([[0.,1.],[-stiffness,-gamma]])
 Qlocal=np.diag([0.,2*gamma*T])
 Clocal=solve_continuous_lyapunov(A,-Qlocal)
 assert np.allclose(Clocal,np.diag([T/stiffness,T]))
 Ctarget=np.diag([hbar/(2*omega),hbar*omega/2])
 Qtarget=np.diag([0.,gamma*hbar*omega])
 assert np.max(abs(A@Ctarget+Ctarget@A.T+Qtarget))<1e-14
 assert np.allclose(solve_continuous_lyapunov(A,-Qtarget),Ctarget)
 print('K, poles, local Cqq, target Cqq:',stiffness,np.linalg.eigvals(A).tolist(),Clocal[0,0],Ctarget[0,0])
print('PASS: 5 phase-space covariance comparisons. Added momentum restores oscillatory poles, not quantum vacuum with a universal local bath.')
