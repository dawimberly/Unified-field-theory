# PHY-161: Eot-Wash 2020 torque refit (Lee dissertation, UW hdl 1773/45542) with a Gaussian-smeared Green's function. PRELIMINARY.
# Prereg: docs/chatgpt/eotwash-torque-refit-prereg/prereg-2026-12-09.md (commit 9fa524f). Run with numpy+scipy (venv in runs/phy161).
import numpy as np, json, re, sys, time
from scipy.special import jv, erfcx, erfc
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
RUN='/workspace/uft-work/runs/phy161'
t0=time.time()
G=6.67430e-11                                   # NIST (CITED)
um=1e-6; mm=1e-3
# ---- geometry, Lee Tables 4.3, 4.5 (foil means; CITED / ASSUMED mean), 11.3 (CITED)
R=lambda v: float(np.mean(v))
IR120=R([13.0049,13.0032,13.0043,13.0046,13.0045,13.0032])*mm; OR120=R([22.9983,22.9971,22.9973,22.9980,22.9990,22.9981])*mm
IR18=R([23.5057,23.5052,23.5054,23.5062,23.5049,23.5047])*mm;  OR18=R([25.9996,25.9983,25.9978,25.9997,26.0002,25.9996])*mm
B18=R([9.9842,9.9809,9.9796,9.9837,9.9876,9.9854])/2*np.pi/180; B120=R([1.4879,1.4915,1.4895,1.4895,1.4914,1.4904])/2*np.pi/180  # half-angles
mA120,mA18,mP120,mP18=1.19856e-3,0.40955e-3,0.65749e-3,0.22402e-3   # kg (Table 11.3 prints "mg"; read as g, DERIVED)
tA120,tA18,tP120,tP18=98.58*um,98.62*um,54.33*um,54.13*um
rho_g=1162.0                                   # kg/m3 (1.162 g/cm3)
def drho(m,t,N,ri,ro,beta): A=N*2*beta*(ro**2-ri**2)/2; return m/(t*A)-rho_g
# ---- data, Appendix A.1
rows=[l.split() for l in open(RUN+'/a1_rows.txt')]
D=np.array([[float(r[1]),float(r[3]),float(r[4]),float(r[6]),float(r[7]),float(r[9]),float(r[10]),float(r[12])] for r in rows])
s_tab=D[:,0]*um; ds=D[:,1]*um; Nobs=D[:,[2,4,6]]; dN=D[:,[3,5,7]]   # fNm, order 120,18,54
assert len(D)==95
# ---- k grid and annulus Hankel moments H_m(k)=int r J_m(kr) dr
smin=s_tab.min()-5*um
kmax=45/smin; dk=25.0; k=np.arange(dk/2,kmax,dk)
def Hm(m,ri,ro,npts):
    x,w=np.polynomial.legendre.leggauss(npts); r=0.5*(ro-ri)*x+0.5*(ro+ri); w=0.5*(ro-ri)*w
    out=np.empty_like(k)
    for i in range(0,len(k),400):
        kk=k[i:i+400,None]; out[i:i+400]=(jv(m,kk*r[None,:])*r[None,:]*w[None,:]).sum(1)
    return out
def dHm(m,ri,ro): return ro*jv(m,k*ro)+ri*jv(m,k*ri)       # d/d(eps) with ri->ri-eps, ro->ro+eps
harm={'120':dict(m=120,N=120,n=1,ri=IR120,ro=OR120,beta=B120,mA=mA120,mP=mP120,tA=tA120,tP=tP120,np=7000),
      '18': dict(m=18, N=18, n=1,ri=IR18, ro=OR18, beta=B18, mA=mA18, mP=mP18, tA=tA18, tP=tP18, np=2000),
      '54': dict(m=54, N=18, n=3,ri=IR18, ro=OR18, beta=B18, mA=mA18, mP=mP18, tA=tA18, tP=tP18, np=2000)}
for h in harm.values():
    h['H']=Hm(h['m'],h['ri'],h['ro'],h['np']); h['dH']=dHm(h['m'],h['ri'],h['ro'])
print('H done %.0fs'%(time.time()-t0),flush=True)
# ---- z factors
xg,wg=np.polynomial.legendre.leggauss(96)
def trap_w(Dz,ta,tp,s):   # convolution of two boxes: density of Dz=z_p - z_a
    lo=s; a=min(ta,tp); b=max(ta,tp)
    u=Dz-lo
    return np.where(u<a,u,np.where(u<b,a,np.maximum(a+b-u,0)))
def Z_newton(kk,s,ta,tp,kap=None):
    kap=kk if kap is None else kap
    return 4*np.pi**2*np.exp(-kap*s)*(1-np.exp(-kap*ta))*(1-np.exp(-kap*tp))/kap**3
def g_gauss(kk,Dz,l):
    x=l*kk+Dz/(2*l); y=l*kk-Dz/(2*l)
    base=np.exp(-(l*kk)**2-(Dz/(2*l))**2)
    t1=erfcx(x)*base
    t2=np.where(y>=0,erfcx(np.abs(y))*base,np.exp(-kk*Dz)*erfc(y))
    return 2*np.pi**2/kk*(t1+t2)
def Z_num(kk,s,ta,tp,gfun):
    lo,hi=s,s+ta+tp; Dz=0.5*(hi-lo)*xg+0.5*(hi+lo); w=0.5*(hi-lo)*wg*trap_w(Dz,ta,tp,s)
    out=np.empty_like(kk)
    for i in range(0,len(kk),2000):
        out[i:i+2000]=(gfun(kk[i:i+2000,None],Dz[None,:])*w[None,:]).sum(1)
    return out
# check quadrature vs Newton analytic, and Gaussian -> Newton for tiny l
chk={}
kk=k[k<45/60e-6]
zN=Z_newton(kk,60e-6,tA120,tP120); zq=Z_num(kk,60e-6,tA120,tP120,lambda a,b: 4*np.pi**2*np.exp(-a*b)/a)
chk['newton_quad_maxrel']=float(np.max(np.abs(zq/zN-1)[zN>1e-6*zN.max()]))
zg=Z_num(kk,60e-6,tA120,tP120,lambda a,b: g_gauss(a,b,0.05e-6)); chk['gauss_l0_vs_newton_maxrel']=float(np.max(np.abs(zg/zN-1)[zN>1e-6*zN.max()]))
# FT check of g_gauss at one point by brute k_z integral
kz=np.linspace(-4e6,4e6,4000001); kt=2e4; Dt=80e-6; lt=30e-6
gbr=np.trapezoid(np.cos(kz*Dt)*4*np.pi*np.exp(-lt**2*(kt**2+kz**2))/(kt**2+kz**2),kz)
chk['gauss_FT_rel']=float(gbr/g_gauss(np.array([kt]),Dt,lt)[0]-1)
print(chk,flush=True)
# ---- torque amplitude tables
def torque(h,s,eps,model,par=None):
    ri,ro=h['ri']-eps,h['ro']+eps; beta=h['beta']+2*np.arctan(2*eps/(ri+ro))
    dA=drho(h['mA'],h['tA'],h['N'],ri,ro,beta); dP=drho(h['mP'],h['tP'],h['N'],ri,ro,beta)
    c=np.sin(h['m']*beta)/(h['n']*np.pi)
    H=h['H']+eps*h['dH']
    kc=min(kmax, 45/s if model!='gauss' else min(45/s, (s+h['tA']+h['tP'])/(2*par**2)+12/par))
    msk=k<kc
    if model=='newton': Z=Z_newton(k[msk],s,h['tA'],h['tP'])
    elif model=='yuk': kap=np.sqrt(k[msk]**2+1/par**2); Z=Z_newton(k[msk],s,h['tA'],h['tP'],kap)
    else: Z=Z_num(k[msk],s,h['tA'],h['tP'],lambda a,b: g_gauss(a,b,par))
    I=np.sum(k[msk]*H[msk]**2*Z)*dk
    return 2*G*h['m']*c*c*dA*dP*I*1e15      # fNm amplitude
sgrid=np.exp(np.linspace(np.log(40e-6),np.log(3300e-6),44))
EPS=[0.0,1.0e-6]
def table(model,par=None):
    T={}
    for key,h in harm.items():
        T[key]=[CubicSpline(np.log(sgrid),[torque(h,s,e,model,par) for s in sgrid]) for e in EPS]
    return T
def ev(T,key,s,eps):
    a=T[key][0](np.log(s)); b=T[key][1](np.log(s)); return a+(b-a)*(eps-EPS[0])/(EPS[1]-EPS[0])
def evd(T,key,s,eps):
    a=T[key][0](np.log(s),1); b=T[key][1](np.log(s),1); return (a+(b-a)*(eps-EPS[0])/(EPS[1]-EPS[0]))/s
TN=table('newton'); print('Newton table %.0fs'%(time.time()-t0),flush=True)
keys=['120','18','54']
def chi2(p,Tlist,alphas,s0c=0.0):
    gam,ds0,eps=p[0],p[1]*um,p[2]*um
    s=s_tab+ds0; c=0.0
    for j,key in enumerate(keys):
        mod=sum(a*ev(T,key,s,eps) for T,a in zip(Tlist,alphas))*gam
        der=sum(a*evd(T,key,s,eps) for T,a in zip(Tlist,alphas))*gam
        c+=np.sum((Nobs[:,j]-mod)**2/(dN[:,j]**2+(ds*der)**2))
    c+=((gam-1.012)/0.005)**2+((p[1]-s0c)/1.4)**2+((p[2]-0.2)/0.4)**2
    return c
def fit(Tlist,alphas,s0c=0.0,x0=(1.012,0.0,0.2)):
    r=minimize(chi2,x0,args=(Tlist,alphas,s0c),method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-6,maxiter=4000))
    return float(r.fun),[float(v) for v in r.x]
out={'checks':chk,'n_runs':95,'k_max':kmax,'dk':dk}
cN,pN=fit([TN],[1.0]); out['newton']=dict(chi2=cN,params=pN,nu=285)
cNb,pNb=fit([TN],[1.0],s0c=-1.0); out['newton_variant_s0c-1']=dict(chi2=cNb,params=pNb)
# raw torque scale check
out['predicted_vs_obs_at_~55um']={key:[float(ev(TN,key,np.array([55e-6]),0.2e-6)[0])] for key in keys}
gate1=bool(247.5<=cN<=302.5); out['gate_i']=dict(chi2=cN,target=274.99,PASS=gate1)
print(json.dumps(out,indent=1),flush=True)
# ---- Yukawa gate (ii)
lams=[5,7.1,10,20,40,63,100,200,1000]
yk={}
for L in lams:
    TY=table('yuk',L*um)
    f=lambda a: fit([TN,TY],[1.0,a],x0=pN)[0]
    # profile alpha: coarse golden search on asinh scale
    from scipy.optimize import minimize_scalar
    sc={5:1e6,7.1:1e5,10:3e3,20:20,40:1,63:0.2,100:0.08,200:0.03,1000:0.03}[L]
    r=minimize_scalar(lambda u: f(sc*u),bounds=(-5,5),method='bounded',options=dict(xatol=1e-3))
    yk[L]=dict(alpha_best=float(sc*r.x),chi2_min=float(r.fun),T=TY,sc=sc)
    print('yuk',L,yk[L]['alpha_best'],yk[L]['chi2_min'],'%.0fs'%(time.time()-t0),flush=True)
gmin=min(min(v['chi2_min'] for v in yk.values()),cN)
L=63; TY=yk[L]['T']; sc=yk[L]['sc']; ab=yk[L]['alpha_best']
lo,hi=ab,ab-5*sc
fl=lambda a: fit([TN,TY],[1.0,a],x0=pN)[0]-gmin-6.17
while fl(hi)<0: hi-=5*sc
for _ in range(40):
    m=0.5*(lo+hi)
    if fl(m)<0: lo=m
    else: hi=m
am=0.5*(lo+hi)
gate2=bool(-0.0754<=am<=-0.0617)
out['yukawa']={str(k_):dict(alpha_best=v['alpha_best'],chi2_min=v['chi2_min']) for k_,v in yk.items()}
out['gate_ii']=dict(lambda_um=63,minus_alpha95=am,target=-0.0685,global_min=gmin,PASS=gate2)
print(json.dumps({k_:out[k_] for k_ in ['yukawa','gate_ii']},indent=1),flush=True)
if not (gate1 and gate2):
    out['verdict']='GATE FAIL'; json.dump(out,open(RUN+'/results.json','w'),indent=1); sys.exit(0)
# ---- TEST
gs={}
for l in [10,20,30,40,50,60,70,80,90,100,111,130,160,200,300]:
    TG=table('gauss',l*um); c,p=fit([TG],[1.0],x0=pN); gs[l]=dict(chi2=c,dchi2=c-cN,params=p)
    print('gauss',l,c-cN,'%.0fs'%(time.time()-t0),flush=True)
out['gauss']={str(a):b for a,b in gs.items()}
ls=sorted(gs); dc=[gs[l]['dchi2'] for l in ls]
ceil=None
for a,b,da,db in zip(ls,ls[1:],dc,dc[1:]):
    if da<3.84<=db: ceil=float(np.exp(np.interp(3.84,[da,db],[np.log(a),np.log(b)])))
    if ceil: break
out['ceiling_um_3p84']=ceil
out['dchi2_111']=gs[111]['dchi2']
out['verdict']=('YES: l=111 um excluded (dchi2=%.1f > 3.84)'%gs[111]['dchi2']) if gs[111]['dchi2']>3.84 else ('NO: dchi2=%.2f'%gs[111]['dchi2'])
json.dump(out,open(RUN+'/results.json','w'),indent=1)
print(out['verdict'],ceil)
