"""Gaussian-smeared chiral CFT clock; independent quadratures and domain tests."""
import json
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma,gammaincc,gammaln,expit
alpha=1/24
checks=0
def integrate_gamma(func,a=alpha):
    low=quad(lambda x:np.exp(-x)*func(x),0,1,weight='alg',wvar=(a-1,0),epsabs=1e-12,epsrel=1e-10)[0]
    high=quad(lambda x:np.exp((a-1)*np.log(x)-x)*func(x),1,np.inf,epsabs=1e-12,epsrel=1e-10,limit=400)[0]
    return (low+high)/gamma(a)
def defect(q,L):return integrate_gamma(lambda x:expit(q*x-np.log(L)))
def asymptotic(q,L,a=alpha):
    r=1/q
    if r>1:return (1-q)**(-a)/L
    if abs(r-1)<1e-12:return np.log(L)**a/(gamma(a+1)*L)
    return r**(a-1)/gamma(a)*(np.pi*r/np.sin(np.pi*r))*L**(-r)*np.log(L)**(a-1)
# Reproduce exponential moments by a different quadrature with the decay combined analytically.
moments=[]
for q in [.1,.25,.5,.9]:
    decay=1-q
    low=quad(lambda x:np.exp(-decay*x),0,1,weight='alg',wvar=(alpha-1,0),epsabs=1e-12)[0]
    high=quad(lambda x:np.exp((alpha-1)*np.log(x)-decay*x),1,np.inf,epsabs=1e-12)[0]
    numeric=(low+high)/gamma(alpha)
    exact=(1-q)**(-alpha)
    assert abs(numeric-exact)<1e-9;checks+=1
    moments.append(dict(q=q,numeric=numeric,exact=exact))
# Resolvent defect, analytic threshold controls, and asymptotic comparisons.
rows=[]
for q in [.5,1.,2.]:
    previous=1.
    for L in [10.,1e2,1e4,1e6,1e8]:
        d=defect(q,L)
        assert 0<d<previous;checks+=1;previous=d
        if q<1:
            assert d<=(1-q)**(-alpha)/L+1e-12;checks+=1
        rows.append(dict(q=q,L=L,defect=d,asymptotic=asymptotic(q,L),ratio=d/asymptotic(q,L)))
# Spectral clipping error and a valid constructive variational bound.
clipping=[]
for q in [.5,1.,2.]:
    for K in [1.,4.,16.,64.]:
        # K denotes cutoff on x=beta Z. eta is unnormalized spectral truncation of vacuum.
        error2=gammaincc(alpha,K)
        # A simple spectral bound suffices and avoids a singular endpoint quadrature.
        for L in [100.,1e4]:
            bound=error2+np.exp(q*K)/L
            assert defect(q,L)<=bound+1e-11;checks+=1
        clipping.append(dict(q=q,K=K,error2=error2))
# Monotone exponential cap reproduces uncapped bounded resolvent, including infinite-mean regimes.
for q in [.5,1.,2.]:
    L=100.;last=0.
    for cap in [1.,4.,16.,64.]:
        d=integrate_gamma(lambda x:expit(q*min(x,cap)-np.log(L)))
        assert d>=last-1e-12 and d<=defect(q,L)+1e-11;checks+=1;last=d
    assert abs(last-defect(q,L))<1e-9;checks+=1
# Sharpening a Gaussian at fixed g=1: projection onto a finite clock reading loses its vacuum weight.
from scipy.special import gammainc
sharp=[]
for tau in [1.,.5,.25,.125,.0625,.03125]:
    beta=np.pi*tau*tau
    sharp.append(dict(tau=tau,finite_clock_probability=gammainc(alpha,beta*np.log(10))))
result=dict(alpha=alpha,moments=moments,resolvents=rows,clipping=clipping,sharp=sharp)

# Independent bounded-resolvent quadrature from the survival function, rather than density.
for q in [.5,1.,2.]:
    for L in [10.,1e2,1e4,1e6,1e8]:
        logL=np.log(L)
        def integrand(u):
            h=expit(u)
            return h*(1-h)*gammaincc(alpha,max(0.,logL+u)/q)
        alt=1/(L+1)+quad(integrand,-logL,max(80.,logL),epsabs=1e-13,epsrel=1e-10,limit=400)[0]
        assert abs(alt-defect(q,L))<max(1e-12,1e-7*defect(q,L));checks+=1
result['assertions']=checks
print(json.dumps(result,indent=2))
