# PHY-147: Gaussian-smeared CQ ell window (PRELIMINARY). Prereg gaussian-ell-squeeze-prereg-2026-12-08.md
import numpy as np, json
G=6.67430e-11; mp=1.67262192595e-27; u=1.66053906892e-27
S=(1.74e-15)**2; M=1.928; b=0.046; R=b*(3/(4*np.pi))**(1/3)
def F(x):
    x=np.asarray(x,float); out=np.empty_like(x); s=x<1e-3
    out[s]=1-x[s]**2/10; xs=x[~s]; out[~s]=3*(np.sin(xs)-xs*np.cos(xs))/xs**3; return out
def sinc(x):
    x=np.asarray(x,float); out=np.empty_like(x); s=x<1e-4; out[s]=1-x[s]**2/6; out[~s]=np.sin(x[~s])/x[~s]; return out
def logk(lo,hi,n=200000): 
    k=np.logspace(lo,hi,n); return k
def I_LPF(l):
    k=logk(-6, np.log10(60/min(R,l)) if l>0 else 6)
    f=F(k*R)**2*np.exp(-(k*l)**2)
    return 8*M**2*np.trapezoid(f*k,np.log(k))
def lam_int(l,N,A,RA,dx,rN=1e-15):
    Rn=1.2e-15*A**(1/3)
    kmax=60/min(l,rN) if l<rN else 12/l
    k=logk(np.log10(1e-3/max(dx,RA,l)), np.log10(kmax))
    m2=mp**2*F(k*rN)**2*(N*A + N*A**2*F(k*Rn)**2 + (N**2*A**2*F(k*RA)**2 if RA else 0))
    f=k**2/(2*np.pi**2)*m2*np.exp(-(k*l)**2)*2*(1-sinc(k*dx))
    return np.trapezoid(f*k,np.log(k))
exps={'Panda_Cs':dict(lam=0.058,N=1,A=133,RA=0,dx=1.9e-6),
      'Pedalino_Na172k':dict(lam=81.0,N=172000/23,A=23,RA=4e-9,dx=133e-9)}
ls=np.logspace(-16,-3,13*40+1)
rows={}
for name,e in exps.items():
    D0max=np.array([e['lam']/lam_int(l,e['N'],e['A'],e['RA'],e['dx']) for l in ls])
    for c in [0.0,0.2]:
        D2max=np.array([3*S*M**2/(8*G**2*I_LPF(l)*(1-c)) for l in ls])
        for kn,kap in [('1/8',1/8),('1/4',1/4)]:
            mg=np.log10(D0max*D2max/kap)
            def edge(th):
                idx=np.where(mg>=th)[0]
                return float(ls[idx[0]]) if len(idx) else None
            # check monotonic crossing
            rows[f'{name}|c={c}|k={kn}']={'l_min':edge(0),'l_min_minus_tol':edge(-2.30),'l_min_plus_tol':edge(2.30),
              'margin_at_1e-15':float(np.interp(-15,np.log10(ls),mg)),'margin_at_1e-9':float(np.interp(-9,np.log10(ls),mg)),
              'margin_at_35um':float(np.interp(np.log10(35e-6),np.log10(ls),mg)),'n_sign_changes':int(np.sum(np.diff(np.sign(mg))!=0))}
            if c==0.0 and kn=='1/8':
                np.savetxt(f'/workspace/uft-work/runs/phy147/margin_{name}.txt',np.c_[ls,mg,D0max,D2max],header='l margin D0max D2max')
# local slopes (scaling) for Panda c=0 k=1/8
out={'R':R,'I_LPF_l0':I_LPF(0.0),'I_LPF_1mm':I_LPF(1e-3),'rows':rows}
for name in exps:
    d=np.loadtxt(f'/workspace/uft-work/runs/phy147/margin_{name}.txt')
    sl={}
    for a,b2 in [(-16,-15.5),(-14,-13.5),(-12,-11.5),(-10,-9.5),(-8,-7.5),(-5,-4.5)]:
        ia=np.argmin(abs(np.log10(d[:,0])-a)); ib=np.argmin(abs(np.log10(d[:,0])-b2))
        sl[f'{a}..{b2}']=round(float((d[ib,1]-d[ia,1])/(b2-a)),2)
    out['slope_dmargin_dlogl_'+name]=sl
print(json.dumps(out,indent=1))
json.dump(out,open('/workspace/uft-work/runs/phy147/results.json','w'),indent=1)
