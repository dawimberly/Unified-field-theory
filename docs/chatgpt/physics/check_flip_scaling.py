import numpy as np
from itertools import combinations
from scipy.optimize import minimize_scalar
U=W=mu=K=t=1.

def upper(N,d,t=1.):
    p=d/(N-1)
    return N*(U*((d-6)**2+d*(1-p))+W*(N-1)*(N-2)*p**3/6
        +np.sqrt(mu*mu+K*d)/2-t*(N-1)*np.sqrt(p*(1-p)))

def lower(N,d,t=1.):
    return N*(U*(d-6)**2+mu/2-t*np.sqrt((N-1)*d))

# Independent explicit edge-Hilbert-space expectation of the trial state.
for N in (3,4,5):
    edges=list(combinations(range(N),2)); M=len(edges)
    for p in (.13,.37,.8):
        d=(N-1)*p;omega=np.sqrt(mu*mu+K*d)
        psi=np.empty(1<<M); diag=np.empty(1<<M)
        for bits in range(1<<M):
            A=np.zeros((N,N),dtype=int);m=bits.bit_count()
            psi[bits]=p**(m/2)*(1-p)**((M-m)/2)
            for e,(i,j) in enumerate(edges):
                if bits>>e&1:A[i,j]=A[j,i]=1
            deg=A.sum(1);T=np.trace(A@A@A)/6
            matter=N*(omega+mu*mu/omega)/4+K*m/(2*omega)
            diag[bits]=U*((deg-6)**2).sum()+W*T+matter
        exact=np.dot(psi*psi,diag)
        for e in range(M):
            exact-=t*np.dot(psi,psi[np.arange(1<<M)^(1<<e)])
        assert abs(np.dot(psi,psi)-1)<1e-12
        assert abs(exact-upper(N,d))<1e-10
print('9 independent full-edge-space expectations passed')
c=(t/(4*U))**(2/3); leading=-3*U*c*c
print('leading E/N^(5/3):',leading)
for N in (10**3,10**6,10**9,10**12):
    scale=N**(1/3)
    # Rescale d before minimization to avoid an enormous search interval.
    lo=minimize_scalar(lambda x:lower(N,x*scale)/N**(5/3),bounds=(0,10),method='bounded')
    up=minimize_scalar(lambda x:upper(N,x*scale)/N**(5/3),bounds=(0,10),method='bounded')
    assert lo.fun<=up.fun+1e-9
    print(N,'lower',lo.fun,'upper',up.fun,'trial degree/N^(1/3)',up.x)
print('critical normalization t_N=1/sqrt(N-1), fixed d=6:')
for N in (100,10000,1000000):
    print(N,upper(N,6,1/np.sqrt(N-1))/N)
