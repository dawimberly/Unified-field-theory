"""Exact oscillator clock-domain benchmarks. Not a discretization of gravity."""
import json, math
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_hermite, roots_hermite
from scipy.linalg import eigh
checks=0
# Pair of conjugate clocks: explicit squeezed-Gaussian construction below threshold.
pairs=[]
for a,b in [(.2,.3),(.8,.8),(2.,.2),(.5,1.9)]:
    r=np.sqrt(a/b)  # balances a/r and b*r below one
    A=quad(lambda x:np.sqrt(r/np.pi)*np.exp(-(r-a)*x*x),-np.inf,np.inf)[0]
    B=quad(lambda p:1/np.sqrt(np.pi*r)*np.exp(-(1/r-b)*p*p),-np.inf,np.inf)[0]
    assert abs(A-(1-a/r)**(-.5))<1e-10;checks+=1
    assert abs(B-(1-b*r)**(-.5))<1e-10;checks+=1
    pairs.append(dict(a=a,b=b,r=r,Q_clock=A,P_clock=B))
# Rotation average: independent Hermite integral and generating-function coefficient.
def coefficient(n,a):
    c=(1+a)/(1-a)
    return sum(math.comb(2*k,k)*math.comb(2*(n-k),n-k)*c**k/4.**n for k in range(n+1))/np.sqrt(1-a)
rows=[]
for a in [.1,.5,.9]:
    for n in range(7):
        norm=np.sqrt(np.pi)*2.**n*math.factorial(n)
        val=quad(lambda x:eval_hermite(n,x)**2*np.exp(-(1-a)*x*x)/norm,-np.inf,np.inf,epsabs=1e-9)[0]
        target=coefficient(n,a)
        assert abs(val-target)<1e-8*target;checks+=1
        rows.append(dict(a=a,n=n,value=val))
# Independent phase-twirl check: integrate finite capped multiplication matrices, then rotate.
D=5; nodes,weights=roots_hermite(160)
H=np.array([eval_hermite(n,nodes)/np.sqrt(2.**n*math.factorial(n)) for n in range(D)])
a=.5;cap=8.
M=(H*(weights*np.exp(a*np.minimum(nodes*nodes,cap))))@H.T/np.sqrt(np.pi)
phase=np.exp(2j*np.pi*np.arange(D)/D)
ave=np.zeros((D,D),complex)
for t in 2*np.pi*np.arange(2*D+1)/(2*D+1):
    u=np.exp(1j*t*np.arange(D));ave+=u[:,None]*M*u.conj()[None,:]/(2*D+1)
assert np.max(np.abs(ave-np.diag(np.diag(M))))<1e-10;checks+=1
# At a=1 the truncated coordinate integral diverges; no finite matrix claims a limit.
critical=[]
for n in [0,1,2]:
    vals=[]
    for R in [2.,4.,8.]:
        val=quad(lambda x:eval_hermite(n,x)**2/(np.sqrt(np.pi)*2.**n*math.factorial(n)),-R,R)[0]
        vals.append(val)
    assert vals[0]<vals[1]<vals[2];checks+=1
    assert abs(vals[-1]/vals[-2]-2**(2*n+1))<.3*2**(2*n+1);checks+=1
    critical.append(dict(n=n,cut_integrals=vals))
# Near-threshold growth of the vacuum form and a high excited state.
threshold=[]
for a in [.5,.9,.99,.999]:
    threshold.append(dict(a=a,vacuum=coefficient(0,a),n4=coefficient(4,a)))
for a in [.1,.5,.9]:
    n=80;c=(1+a)/(1-a)
    asym=c**(n+.5)/np.sqrt(2*np.pi*a*n)
    assert abs(coefficient(n,a)/asym-1)<.03;checks+=1
print(json.dumps(dict(pairs=pairs,rotation_eigenvalues=rows,critical=critical,threshold=threshold,assertions=checks),indent=2))
