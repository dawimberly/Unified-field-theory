import numpy as np
from scipy.linalg import expm
# A pure common time reparametrization rescales the full generator.
w=1.7;Gamma=.3
H=np.diag([0.,w]);jump=np.array([[0.,np.sqrt(Gamma)],[0.,0.]])
def liouv(H,L):
 I=np.eye(2);D=L.conj().T@L
 return -1j*(np.kron(I,H)-np.kron(H.T,I))+np.kron(L.conj(),L)-.5*(np.kron(I,D)+np.kron(D.T,I))
A=liouv(H,jump);rho=np.array([[.5,.5],[.5,.5]],complex).reshape(-1,order='F')
for a in [.7,.95,1.05,1.3]:
 Aa=liouv(a*H,np.sqrt(a)*jump)
 assert np.max(abs(Aa-a*A))<1e-14
 for t in [.2,1.,4.]:
  assert np.max(abs(expm(Aa*t)@rho-expm(A*(a*t))@rho))<1e-13
 assert abs((a*Gamma)/(a*w)-Gamma/w)<1e-14
print('PASS: 12 open-system histories; common clock rescaling preserves Gamma/omega.')
