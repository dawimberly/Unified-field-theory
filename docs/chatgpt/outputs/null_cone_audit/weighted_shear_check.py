"""Free chiral-boson weighted-shear benchmark, not the nonlinear gravity clock."""
import json
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
checks=0
s=100.; gamma=1.
def ground(N,a,m):
    theta=2*np.pi*np.arange(8*N+4*m+1)/(8*N+4*m+1)
    k=np.arange(1,N+1,dtype=float)
    b=np.vstack((-np.sqrt(k)[:,None]*np.sin(k[:,None]*theta),np.sqrt(k)[:,None]*np.cos(k[:,None]*theta)))
    f=1+a*np.cos(m*theta)
    G=(2*gamma/s/len(theta))*(b*f)@b.T
    d,V=eigh(G)
    assert d.min()>0
    S=(V*np.sqrt(d))@V.T
    J=np.block([[np.zeros((N,N)),np.eye(N)],[-np.eye(N),np.zeros((N,N))]])
    eig=eigh(1j*S@J@S,eigvals_only=True)
    floor=float(np.sum(eig[N:])); vac=float(np.trace(G)/2)
    return floor,vac
rows=[]
for a,m in [(.8,1),(.8,2),(.8,3),(.5,5)]:
    target=-gamma*(m*m-1)*(1-np.sqrt(1-a*a))/(12*s)
    for N in [8,16,32,64]:
        bare,vac=ground(N,a,m); ren=bare-vac
        assert abs(vac-gamma*N*(N+1)/(2*s))<1e-10; checks+=1
        assert bare>=(1-abs(a))*gamma*N*(N+1)/(2*s)-1e-9; checks+=1
        assert ren>=target-1e-9; checks+=1
        rows.append(dict(a=a,m=m,N=N,bare_min=bare,ren_min=ren,continuum_target=target))
    assert abs(rows[-1]['ren_min']-target)<1e-7; checks+=1
# Exact smooth-edge cost: G=u*r_delta^2 on [eps,v]. The ramps are sine, plateau one.
eps=.2; v=1.
ramps=[]
for delta in [.1,.05,.025,.0125,.00625]:
    def r(u):
        if u<eps+delta: return np.sin(np.pi*(u-eps)/(2*delta))
        if u>v-delta: return np.sin(np.pi*(v-u)/(2*delta))
        return 1.
    def rp(u):
        if u<eps+delta: return np.pi/(2*delta)*np.cos(np.pi*(u-eps)/(2*delta))
        if u>v-delta: return -np.pi/(2*delta)*np.cos(np.pi*(v-u)/(2*delta))
        return 0.
    pieces=[(eps,eps+delta),(eps+delta,v-delta),(v-delta,v)]
    direct=sum(quad(lambda u:(r(u)/(2*np.sqrt(u))+np.sqrt(u)*rp(u))**2,l,h,epsabs=1e-10)[0] for l,h in pieces)
    rest=sum(quad(lambda u:r(u)**2/(4*u),l,h,epsabs=1e-10)[0] for l,h in pieces)
    leading=np.pi**2*(eps+v)/(8*delta)
    assert abs(direct-leading-rest)<1e-9; checks+=1
    qei=direct/(12*np.pi)
    ramps.append(dict(delta=delta,root_weight_gradient=direct,QEI_shift_c1=qei,delta_times_shift=delta*qei))
# Strict smooth ramps can be used instead; the sine ramps are W^{1,2} benchmarks.
print(json.dumps(dict(weighted=rows,edges=ramps,assertions=checks),indent=2))
from scipy.special import expit
def smooth_r(t):
    if t<=0: return 0.
    if t>=1: return 1.
    return float(expit(-1/t+1/(1-t)))
def smooth_rp(t):
    if t<=0 or t>=1: return 0.
    r=smooth_r(t)
    return r*(1-r)*(1/t**2+1/(1-t)**2)
C=quad(lambda t:smooth_rp(t)**2,0,1,epsabs=1e-11)[0]
assert C>=1.; checks+=1
smooth=[]
for delta in [.1,.05,.025,.0125,.00625]:
    def rr(u):
        if u<eps+delta:return smooth_r((u-eps)/delta)
        if u>v-delta:return smooth_r((v-u)/delta)
        return 1.
    def rrp(u):
        if u<eps+delta:return smooth_rp((u-eps)/delta)/delta
        if u>v-delta:return -smooth_rp((v-u)/delta)/delta
        return 0.
    pieces=[(eps,eps+delta),(eps+delta,v-delta),(v-delta,v)]
    direct=sum(quad(lambda u:(rr(u)/(2*np.sqrt(u))+np.sqrt(u)*rrp(u))**2,l,h,epsabs=1e-10)[0] for l,h in pieces)
    rest=sum(quad(lambda u:rr(u)**2/(4*u),l,h,epsabs=1e-10)[0] for l,h in pieces)
    assert abs(direct-(eps+v)*C/delta-rest)<1e-8; checks+=1
    smooth.append(dict(delta=delta,QEI_shift_c1=direct/(12*np.pi),delta_times_shift=delta*direct/(12*np.pi)))
print('SMOOTH',json.dumps(dict(C=C,edges=smooth,assertions=checks),indent=2))
# Rigorous uniform QEI-based scalar floor for a smoothed partial-cone free-current clock.
eps=.2; vlo=.6; vhi=.9; delta=.025
Imin=((vlo-delta)**2-(eps+delta)**2)/2
Bmax=((eps+vhi)*C/delta+.25*np.log(vhi/eps))/(12*np.pi)
assert Imin>0;checks+=1
for endpoint in np.linspace(vlo,vhi,7):
    def rw(u):
        if u<eps+delta:return smooth_r((u-eps)/delta)
        if u>endpoint-delta:return smooth_r((endpoint-u)/delta)
        return 1.
    parts=[(eps,eps+delta),(eps+delta,endpoint-delta),(endpoint-delta,endpoint)]
    Iw=sum(quad(lambda u:u*rw(u)**2,l,h)[0] for l,h in parts)
    rest=sum(quad(lambda u:rw(u)**2/(4*u),l,h)[0] for l,h in parts)
    Bw=((eps+endpoint)*C/delta+rest)/(12*np.pi)
    assert Iw>=Imin-1e-12 and Bw<=Bmax+1e-12;checks+=1
print('PARTIAL-CLOCK',json.dumps(dict(Imin=Imin,Bmax=Bmax,table=[dict(Lambda=cutoff,Xi_lower=cutoff**2*Imin/(8*np.pi)-Bmax,clock_lower=(vhi-vlo)*np.exp(cutoff**2*Imin/(8*np.pi)-Bmax)) for cutoff in [16,32,64,128]],assertions=checks),indent=2))
