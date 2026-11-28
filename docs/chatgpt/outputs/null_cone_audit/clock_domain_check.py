"""Analytic identities are in the accompanying report; these are numerical checks."""
import numpy as np
from numpy.linalg import solve, norm, eigh
I=np.eye(2); P=np.diag([1.,0.]); psi=np.array([1.,1.])/np.sqrt(2)
def R(T,L): return L*solve(L*I+T,I)
def loss(T,L,v): return float(v@(I-R(T,L))@v)
checks=0
# Monotone positive clocks, uniformly bounded at each finite cutoff.
for n in [1.,10.,100.,1e4,1e8]:
 T=I+(n-1)*P
 for L in [2.,10.,1000.]:
  exact=.5*n/(L+n)+.5/(L+1)
  assert abs(loss(T,L,psi)-exact)<1e-12; checks+=1
# Diagonal cutoff n=sqrt(L) hides the escaped half of the state.
for L in [1e2,1e4,1e6,1e8]:
 print('diagonal',L,loss(I+(np.sqrt(L)-1)*P,L,psi),'removed-cutoff lower bound',.5)
# A congruence supplies genuinely noncommuting clocks.
B=np.array([[1.,.3],[.3,1.]]); T0=B@B
v=B@np.array([1.,0.]); w=np.array([-v[1],v[0]]); w/=norm(w)
PM=np.outer(w,w); QonM=float(w@T0@w)
assert norm(T0@(T0+B@P@B)-(T0+B@P@B)@T0)>1e-3; checks+=1
for L in [2.,20.,200.]:
 T=T0+(1e9-1)*B@P@B
 expected=L/(L+QonM)*PM
 assert norm(R(T,L)-expected)<2e-6; checks+=1
 print('noncommuting',L,'limit-state norm',norm(expected@psi),'loss',float(psi@(I-expected)@psi))
# Variational identity and recovery inequality, for arbitrary trial vectors.
rng=np.random.default_rng(20261127)
for _ in range(100):
 A=rng.normal(size=(2,2)); T=A.T@A; L=float(rng.uniform(.1,30))
 v=rng.normal(size=2); v/=norm(v); eta=rng.normal(size=2)
 z=R(T,L)@v
 objective=norm(v-z)**2+z@T@z/L
 assert abs(objective-loss(T,L,v))<2e-12
 assert loss(T,L,v)<=norm(v-eta)**2+eta@T@eta/L+1e-12; checks+=2
# Dense-domain commuting control: geometric state, finite mean <= 4/3.
k=np.arange(1,501,dtype=float); weights=3*4.**(-k)
for n in [1,10,100,1000]:
 for L in [1.,10.,100.,1000.]:
  t=np.minimum(k,n)
  val=np.sum(weights*t/(L+t))
  assert val<=4/(3*L)+1e-14; checks+=1
# Nonperturbative missing weight: every power-series coefficient at h=0 is zero.
for h in [.5,.35,.25]:
 p=np.exp(-1/h**2)
 print('beyond-all-orders h',h,'missing norm squared',p)
print('PASS',checks,'numerical assertions; counterexamples are abstract, not gravitational.')
