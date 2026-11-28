import numpy as np
eta=np.diag([1.,-1.,-1.,-1.])
def trace(T):return np.sum(eta*T)
def GR(T,S):return np.einsum('ab,ac,bd,cd',T,eta,eta,S)-.5*trace(T)*trace(S)
def energy(T,S):return .5*T[0,0]*S[0,0] # Dust-calibrated normalization.
def scalartrace(T,S):return .5*trace(T)*trace(S)
E=np.diag([1.,0.,0.,0.]);P=np.diag([0.,1.,1.,0.])
B=np.array([[GR(X,Y) for Y in [E,P]] for X in [E,P]])
assert np.allclose(B,[[.5,1.],[1.,0.]]) and np.linalg.det(B)<0
print('Conserved energy/transverse-pressure block:',B.tolist(),'det=',np.linalg.det(B))
basis=[]
for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]:
 T=np.zeros((4,4));T[i,j]=T[j,i]=1 if i==j else 1/np.sqrt(2);basis.append(T)
Q=np.array([[GR(X,Y) for Y in basis] for X in basis]);ev=np.linalg.eigvalsh(Q)
assert np.allclose(ev,[-1.,-1.,-.5,1.,1.,1.])
print('Full static conserved-source block eigenvalues:',ev.tolist())
# Null beams transverse to a static z-directed momentum transfer.
L=np.array([1.,1.,0.,0.]);T=np.outer(L,L)
for angle in [0.,np.pi/6,np.pi/3,np.pi/2,np.pi]:
 n=np.array([1.,np.cos(angle),np.sin(angle),0.]);S=np.outer(n,n)
 assert abs(GR(T,S)-(1-np.cos(angle))**2)<1e-13
 assert abs(scalartrace(T,S))<1e-13
 print('Beam angle, GR numerator, energy scalar:',angle,GR(T,S),energy(T,S))
assert abs(GR(E,T)-1)<1e-14 and energy(E,T)==.5 and scalartrace(E,T)==0
# Lorentz boost orthogonal to qz retains conservation and q0=0.
for beta in [.1,.3,.6,.8]:
 gamma=1/np.sqrt(1-beta*beta);boost=np.eye(4)
 boost[0,0]=boost[1,1]=gamma;boost[0,1]=boost[1,0]=gamma*beta
 assert np.max(abs(boost.T@eta@boost-eta))<1e-14
 boosted=boost@E@boost.T
 assert abs(GR(boosted,boosted)-.5)<1e-12
 assert abs(energy(boosted,boosted)/.5-gamma**4)<1e-12
print('PASS stress-source matrix, 5 beam-angle checks, light/dust comparisons and 4 active boosts.')
# Conditional soft graviton gauge consistency, elastic two-species scattering.
for theta in np.linspace(.1,2.8,12):
 E0=np.sqrt(2.)
 momenta=np.array([[E0,1.,0.,0.],[E0,-1.,0.,0.],[E0,np.cos(theta),np.sin(theta),0.],[E0,-np.cos(theta),-np.sin(theta),0.]])
 signs=np.array([-1.,-1.,1.,1.])
 universal=np.sum(signs[:,None]*momenta,axis=0)
 unequal=np.sum((signs*np.array([1.,1.02,1.,1.02]))[:,None]*momenta,axis=0)
 assert np.linalg.norm(universal)<1e-14 and np.linalg.norm(unequal)>1e-4
print('PASS 12 soft gauge-consistency controls: universal coupling cancels; unequal species couplings do not.')
