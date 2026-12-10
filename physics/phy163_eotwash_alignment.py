# PHY-163: Eot-Wash eight-run lateral-alignment diagnostic (Lee dissertation, UW hdl 1773/45542). PRELIMINARY.
# Prereg: docs/chatgpt/eotwash-alignment-diagnostic-prereg/prereg-2026-12-09.md (commit 5b18961). PHY-161 model + PHY-162 fixes.
import numpy as np, json, time
from multiprocessing import Pool
from scipy.special import jv, erfcx, erfc
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
RUN='/workspace/uft-work/runs/phy163'
t0=time.time()
G=6.67430e-11; um=1e-6; mm=1e-3                       # G: NIST (CITED)
# Foil geometry, Lee Tables 4.3 / 4.5 (CITED). Foil #4 = attractor, #2 = pendulum (Table 4.2 vs 11.3; PHY-162 fix)
F={4:dict(IR120=13.0046,OR120=22.9980,IR18=23.5062,OR18=25.9997,b18=9.9837,b120=1.4895),
   2:dict(IR120=13.0032,OR120=22.9971,IR18=23.5052,OR18=25.9983,b18=9.9809,b120=1.4915)}
mass={'A120':1.19856e-3,'A18':0.40955e-3,'P120':0.65749e-3,'P18':0.22402e-3}   # kg (Table 4.2 grams, CITED)
thk={'A120':98.58*um,'A18':98.62*um,'P120':54.33*um,'P18':54.13*um}            # Table 11.3 (CITED)
rho_g=1162.0
def drho(m,t,N,ri,ro,beta): A=N*2*beta*(ro**2-ri**2)/2; return m/(t*A)-rho_g
rows=[l.split() for l in open(RUN+'/a1_rows.txt')]
names=[r[0] for r in rows]
D=np.array([[float(r[1]),float(r[3]),float(r[4]),float(r[6]),float(r[7]),float(r[9]),float(r[10]),float(r[12])] for r in rows])
s_tab=D[:,0]*um; ds=D[:,1]*um; Nobs=D[:,[2,4,6]]; dN=D[:,[3,5,7]]
assert len(D)==95
# Appendix A.2 x,y (mm, CITED) for the 8 A.1 science runs
A2={'run6276':(-0.193,-2.113),'run6802':(-0.129,-2.138),'run6804':(-0.129,-2.138),'run6807':(-0.129,-2.138),
    'run6810':(-0.134,-2.138),'run6813':(-0.125,-2.138),'run6816':(-0.129,-2.148),'run6819':(-0.129,-2.128)}
idx8=[names.index(n) for n in A2]; assert len(idx8)==8
x0,y0=-0.130,-2.138; rA=7.5e-3                       # mm, Table 11.3 measured (CITED)
rp=np.zeros(95)
for n,(x,y) in A2.items(): rp[names.index(n)]=np.hypot(x-x0,y-y0)
C={'18':(0.961,3.579,0.979,-4.715),'54':(0.722,2.717,0.324,-2.862),'120':(0.376,5.046,0.824,-1.216)}  # Table 2.1 (CITED)
def Rm(key,s_m):  # Lee App. B.2 two-offset form; r,s in mm (ASSUMED units)
    c0,c1,c2,c3=C[key]; s=s_m/mm; f=c1+c2*np.exp(c3*s)
    rg=np.maximum(rp,rA); rl=np.minimum(rp,rA)
    R=c0+(1-c0)*np.cos(f*rg)*(1-(f*rl)**2/4)
    out=np.ones(95); out[idx8]=R[idx8]; return out
# k grid (as PHY-161)
smin=s_tab.min()-5*um; kmax=45/smin; dk=25.0; k=np.arange(dk/2,kmax,dk)
xg7,wg7=np.polynomial.legendre.leggauss(7000); xg2,wg2=np.polynomial.legendre.leggauss(2000)
def Hchunk(a):
    m,ri,ro,npts,i0,i1=a
    x,w=(xg7,wg7) if npts==7000 else (xg2,wg2)
    r=0.5*(ro-ri)*x+0.5*(ro+ri); w=0.5*(ro-ri)*w
    kk=k[i0:i1,None]; return (jv(m,kk*r[None,:])*r[None,:]*w[None,:]).sum(1)
harm={}
for key,(m,N,n,pat) in {'120':(120,120,1,'120'),'18':(18,18,1,'18'),'54':(54,18,3,'18')}.items():
    for body,foil in (('A',4),('P',2)):
        g=F[foil]; harm[(key,body)]=dict(m=m,N=N,n=n,ri=g['IR'+pat]*mm,ro=g['OR'+pat]*mm,beta=g['b'+pat]/2*np.pi/180,
            mass=mass[body+pat],t=thk[body+pat],np=7000 if pat=='120' else 2000)
if __name__=='__main__':
    tasks=[]; CH=400
    for kk_,h in harm.items():
        for i in range(0,len(k),CH): tasks.append((kk_,(h['m'],h['ri'],h['ro'],h['np'],i,min(i+CH,len(k)))))
    with Pool(7) as pool: res=pool.map(Hchunk,[t[1] for t in tasks],chunksize=4)
    for kk_,h in harm.items(): h['H']=np.concatenate([r for t,r in zip(tasks,res) if t[0]==kk_])
    for h in harm.values(): h['dH']=h['ro']*jv(h['m'],k*h['ro'])+h['ri']*jv(h['m'],k*h['ri'])
    print('H done %.0fs'%(time.time()-t0),flush=True)
    def Z_newton(kk,s,ta,tp):
        return 4*np.pi**2*np.exp(-kk*s)*(1-np.exp(-kk*ta))*(1-np.exp(-kk*tp))/kk**3
    def torque(key,s,eps):
        a=harm[(key,'A')]; p=harm[(key,'P')]; tot=2*G*a['m']
        for h in (a,p):
            ri,ro=h['ri']-eps,h['ro']+eps; beta=h['beta']+np.arctan(2*eps/(ri+ro))   # PHY-162: halved increment on half-angle
            tot*=np.sin(h['m']*beta)/(h['n']*np.pi)*drho(h['mass'],h['t'],h['N'],ri,ro,beta)
        msk=k<min(kmax,45/s)
        I=np.sum(k[msk]*(a['H'][msk]+eps*a['dH'][msk])*(p['H'][msk]+eps*p['dH'][msk])*Z_newton(k[msk],s,a['t'],p['t']))*dk
        return tot*I*1e15
    sgrid=np.exp(np.linspace(np.log(40e-6),np.log(3300e-6),44)); EPS=[0.0,1.0e-6]; keys=['120','18','54']
    T={key:[CubicSpline(np.log(sgrid),[torque(key,s,e) for s in sgrid]) for e in EPS] for key in keys}
    def ev(key,s,eps,d=0):
        a=T[key][0](np.log(s),d); b=T[key][1](np.log(s),d); v=a+(b-a)*eps/EPS[1]; return v/s if d else v
    print('table %.0fs'%(time.time()-t0),flush=True)
    def parts(p,useR):
        gam,ds0,eps=p[0],p[1]*um,p[2]*um; s=s_tab+ds0; terms={}; preds={}
        for j,key in enumerate(keys):
            R=Rm(key,s) if useR else np.ones(95)
            mod=gam*R*ev(key,s,eps); der=gam*R*ev(key,s,eps,1)
            terms[key]=(Nobs[:,j]-mod)**2/(dN[:,j]**2+(ds*der)**2); preds[key]=mod
        pen=((gam-1.012)/0.005)**2+(p[1]/1.4)**2+((p[2]-0.2)/0.4)**2
        return terms,pen,preds
    def chi2(p,useR): t,pen,_=parts(p,useR); return sum(v.sum() for v in t.values())+pen
    def fit(useR):
        best=None
        for x0_ in [(1.012,0.0,0.2),(1.005,4.0,1.0)]:
            r=minimize(chi2,x0_,args=(useR,),method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-7,maxiter=6000))
            if best is None or r.fun<best.fun: best=r
        p=[float(v) for v in best.x]; t,pen,pr=parts(p,useR)
        return dict(chi2=float(best.fun),chi2_resid=float(sum(v.sum() for v in t.values())),penalty=float(pen),
                    chi2_8_120=float(t['120'][idx8].sum()),gamma=p[0],ds0_um=p[1],eps_um=p[2],
                    ds0_pull=p[1]/1.4,gamma_pull=(p[0]-1.012)/0.005,eps_pull=(p[2]-0.2)/0.4,
                    pred120_8=[float(pr['120'][i]) for i in idx8],res120_8=[float(Nobs[i,0]-pr['120'][i]) for i in idx8],
                    pull120_8=[float((Nobs[i,0]-pr['120'][i])/np.sqrt(t['120'][i]) if t['120'][i]>0 else 0)*0+float(np.sign(Nobs[i,0]-pr['120'][i])*np.sqrt(t['120'][i])) for i in idx8])
    base=fit(False); print('baseline',json.dumps({k_:v for k_,v in base.items() if not isinstance(v,list)}),flush=True)
    diag=fit(True);  print('diagnostic',json.dumps({k_:v for k_,v in diag.items() if not isinstance(v,list)}),flush=True)
    # predicted direction at baseline nuisances, R alone
    pb=[base['gamma'],base['ds0_um'],base['eps_um']]; sb=s_tab+pb[1]*um; R120=Rm('120',sb)
    per=[]
    for q,i in enumerate(idx8):
        dNp=(R120[i]-1)*base['pred120_8'][q]; res=base['res120_8'][q]
        toward=bool(abs(res-dNp)<abs(res))
        per.append(dict(run=names[i],s_um=float(s_tab[i]/um),rp_um=float(rp[i]*1e3),R120=float(R120[i]),dN120_fNm=float(dNp),
                        base_resid_fNm=float(res),sigma_fNm=float(dN[i,0]),toward=toward,
                        diag_resid_fNm=float(diag['res120_8'][q])))
    n_tow=sum(p['toward'] for p in per)
    c1=diag['chi2_8_120']<=0.7*base['chi2_8_120']; c2=n_tow>=6
    c3=(abs(diag['ds0_pull'])<=abs(base['ds0_pull'])) and abs(diag['gamma']-1.012)<=0.005
    out=dict(baseline=base,diagnostic=diag,per_run=per,n_toward=n_tow,
             criteria=dict(i_chi2_8_drop_frac=1-diag['chi2_8_120']/base['chi2_8_120'],i=c1,ii=c2,iii=c3,
                           iii_ds0=abs(diag['ds0_pull'])<=abs(base['ds0_pull']),iii_gamma=abs(diag['gamma']-1.012)<=0.005),
             verdict='PASS' if (c1 and c2 and c3) else 'FAIL',k_max=kmax,dk=dk,claude_crosscheck_316p67=316.67)
    json.dump(out,open(RUN+'/results.json','w'),indent=1)
    for p in per: print(p,flush=True)
    print(json.dumps(out['criteria']),out['verdict'],'%.0fs'%(time.time()-t0),flush=True)

# Gate-ii bisection with empty-slice check (PHY-162 fix; not used in PHY-163)
def alpha95_signed(fl,ab,step):
    """fl(a)=chi2(a)-gmin-6.17. Returns None if the confidence slice at this lambda is empty (fl(ab)>0)."""
    if fl(ab)>0: return None
    lo,hi=ab,ab+step
    while fl(hi)<0: hi+=step
    for _ in range(40):
        m=0.5*(lo+hi)
        if fl(m)<0: lo=m
        else: hi=m
    return 0.5*(lo+hi)
