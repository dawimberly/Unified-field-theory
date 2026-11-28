import numpy as np
from itertools import combinations
mu=K=1.
a=mu*mu+6*K
c0=np.sqrt(a); c1=-K/(2*np.sqrt(a))
c2=(mu+np.sqrt(mu*mu+12*K)-2*c0)/72
c3=(mu-np.sqrt(mu*mu+12*K)-12*c1)/432
eref=(mu+10*np.sqrt(a)+np.sqrt(mu*mu+12*K))/24
C=max([0.]+[-(c1+c2*(h-1)+c3*(h*h-3*h+18))/2 for h in range(1,7)])
assert abs(C-(eref-mu/2)/6)<1e-14

def check(A):
    n=len(A);d=A.sum(1); T=np.trace(A@A@A)/6
    E=np.sqrt(mu*mu+K*np.linalg.eigvalsh(np.diag(d)-A)).sum()/2
    H=A.copy(); deleted=0
    while max(H.sum(1))>6:
        dh=H.sum(1); i=np.where(dh>6)[0][0];j=np.flatnonzero(H[i])[0]
        H[i,j]=H[j,i]=0;deleted+=1
    dh=H.sum(1);h=6-dh; B=6*np.eye(n)-np.diag(dh)+H
    assert deleted<=np.maximum(d-6,0).sum()
    assert h.sum()<=abs(d-6).sum()
    assert np.allclose(np.trace(B@B),np.sum(h*h+dh))
    assert np.allclose(np.trace(B@B@B),np.sum(h**3+3*h*dh)+np.trace(H@H@H))
    lower=n*eref-C*abs(d-6).sum()+3*c3*T
    assert E>=lower-1e-10
    assert E+((d-6)**2).sum()+T>=n*eref-1e-10
    return E-n*eref,lower-n*eref

# Exhaustive small-graph algebra control, not evidence of all-N classification.
count=0
for n in range(1,6):
    edges=list(combinations(range(n),2))
    for bits in range(1<<len(edges)):
        A=np.zeros((n,n),dtype=int)
        for k,(i,j) in enumerate(edges):
            if bits>>k&1:A[i,j]=A[j,i]=1
        check(A);count+=1
# Fixed dense/sparse examples exercise clipping above degree six and triangle costs.
for n in (8,12,24):
    check(np.ones((n,n),dtype=int)-np.eye(n,dtype=int))
    A=np.zeros((n,n),dtype=int)
    A[0,1:]=A[1:,0]=1
    check(A)
F=np.zeros((12,12),dtype=int);F[:6,6:]=F[6:,:6]=1
assert abs(check(F)[0])<1e-12
clique=(mu+6*np.sqrt(mu*mu+7*K))/14
print('exhaustive small graphs:',count,'plus 7 structural checks; all passed')
print('fragment energy/vertex',eref)
print('sufficient U >',C,'W >',-3*c3)
print('empty beats fragments for U <',(eref-mu/2)/36)
print('K7 union beats fragments for W <',(eref-clique)/5)
print('unit-parameter gap lower bound',min(mu,1-C,1+3*c3,5*K**4/(256*(mu*mu+12*K)**3.5)))
