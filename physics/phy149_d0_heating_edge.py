# PHY-149: D0-localisation heating lower edge, Gaussian-smeared CQ (PRELIMINARY). Prereg d0-heating-edge-prereg-2026-12-09.md
import numpy as np, json, itertools
trap=getattr(np,'trapezoid',None) or np.trapz
hbar=1.054571817e-34; u=1.66053906892e-27; G=6.67430e-11          # NIST (CITED)
mAu=196.966569*u; mPt=195.084*u; AAu=196.966569; APt=195.084      # NIST (CITED); nuclear mass = A u (ASSUMED)
S=(1.74e-15)**2; M=1.928; b=0.046; rho=19881.0; a_cited=4.0e-10    # PRL120 061101 abstract; arXiv 1606.03637 (CITED)
R=b*(3/(4*np.pi))**(1/3)                                           # equal-volume sphere (ASSUMED)
rN=1.0e-15                                                         # ASSUMED, not edge-relevant
Rn=lambda A: 1.2e-15*A**(1/3)                                      # ASSUMED, not edge-relevant
def F(x):
    x=np.asarray(x,float); out=np.empty_like(x); s=x<1e-3
    out[s]=1-x[s]**2/10; xs=x[~s]; out[~s]=3*(np.sin(xs)-xs*np.cos(xs))/xs**3; return out
NK=100000
def J(l,A):
    # (1/2pi^2) int k^4 e^{-k^2 l^2} G(k) dk, G=F(k rN)^2 [F(k Rn)^2 + 1/A]
    k=np.logspace(np.log10(1e-3/l),np.log10(12/l),NK)
    g=F(k*rN)**2*(F(k*Rn(A))**2+1.0/A)*np.exp(-(k*l)**2)*k**4
    return trap(g*k,np.log(k))/(2*np.pi**2)
def Jbody(l):
    k=np.logspace(np.log10(1e-3/max(l,R)),np.log10(12/l),NK)
    g=F(k*R)**2*np.exp(-(k*l)**2)*k**4
    return M**2*trap(g*k,np.log(k))/(2*np.pi**2)
def Jlaue(l):  # (1/2pi^2) int k^4 e^{-k^2 l^2} F_n^2 dk ~ coherent nuclei
    k=np.logspace(np.log10(1e-3/l),np.log10(12/l),NK)
    g=F(k*Rn(196.))**2*np.exp(-(k*l)**2)*k**4
    return trap(g*k,np.log(k))/(2*np.pi**2)
def comp(reading):
    c=0.73
    if reading=='mass':
        NAu=0.73*M/mAu; NPt=0.27*M/mPt; Nt=NAu+NPt; c=NAu/Nt
    else:
        mean=c*mAu+(1-c)*mPt; Nt=M/mean; NAu=c*Nt; NPt=(1-c)*Nt
    mean=(NAu*mAu+NPt*mPt)/Nt; va=mean/rho; a=(4*va)**(1/3)
    return dict(NAu=NAu,NPt=NPt,Nt=Nt,c=c,mean=mean,va=va,a=a)
def lat_sum(l,cp):
    a=cp['a']; hmax=int(min(40,max(4,np.ceil(7*a/(2*np.pi*l))+1)))
    r=np.arange(-hmax,hmax+1); h,k,m=np.meshgrid(r,r,r,indexing='ij')
    par=(h%2)==(k%2); par&=((k%2)==(m%2))
    msk=par&((h!=0)|(k!=0)|(m!=0))
    Gm=(2*np.pi/a)*np.sqrt((h[msk]**2+k[msk]**2+m[msk]**2).astype(float))
    Abar=(cp['NAu']*AAu+cp['NPt']*APt)/cp['Nt']
    w=F(Gm*rN)**2*(F(Gm*Rn(Abar))**2+1/Abar)
    return cp['mean']**2*(cp['Nt']/cp['va'])*np.sum(Gm**2*np.exp(-(Gm*l)**2)*w)
ls=np.logspace(-16,-3,13*40+1)
Jau=np.array([J(l,AAu) for l in ls]); Jpt=np.array([J(l,APt) for l in ls])
Jb=np.array([Jbody(l) for l in ls]); Jl=np.array([Jlaue(l) for l in ls])
out={'R':R}
Hs={}
for rd in ['mass','atom']:
    cp=comp(rd)
    Hinc=cp['NAu']*mAu**2*Jau+cp['NPt']*mPt**2*Jpt
    Hlat=np.array([lat_sum(l,cp) for l in ls])+cp['Nt']*cp['c']*(1-cp['c'])*(mAu-mPt)**2*Jl+Jb
    lsw=0.15*cp['a']
    H=np.where(ls<lsw,Hinc,Hlat)
    Hs[rd]=H
    cont={f'{f}a':float(np.interp(np.log10(f*cp['a']),np.log10(ls),np.log10(Hlat/Hinc))) for f in [0.05,0.1,0.15,0.2,0.3,0.5,1.0]}
    asym=cp['Nt']*cp['mean']**2*3*np.sqrt(np.pi)/(16*np.pi**2*(20e-12)**5)
    out['comp_'+rd]=dict(cp=cp,a_implied_A=cp['a']*1e10,a_cited_A=4.0,l_switch_m=lsw,log10_Hlat_over_Hinc=cont,
        H_inc_at_20pm=float(np.interp(np.log10(20e-12),np.log10(ls),Hinc)),H_asym_20pm=float(asym),H_used_20pm=float(np.interp(np.log10(20e-12),np.log10(ls),H)))
    np.savetxt(f'/workspace/uft-work/runs/phy149/H_{rd}.txt',np.c_[ls,Hinc,Hlat,H],header='l Hinc Hlat Hused')
def edges(mg,th):
    neg=np.where(mg<th)[0]
    if len(neg)==0: return 'none (never below)'
    i=neg[-1]
    if i==len(mg)-1: return 'none (below at all l)'
    x0,x1=np.log10(ls[i]),np.log10(ls[i+1]); y0,y1=mg[i],mg[i+1]
    return float(10**(x0+(th-y0)*(x1-x0)/(y1-y0)))
res={}
for rd in ['mass','atom']:
    H=Hs[rd]
    for c in [0.0,0.2]:
        I=24*np.pi*M**2/(5*R); D2max=3*S*M**2/(8*G**2*I*(1-c)); a_co=(4/3)*G**2*I*(1-c); B=S*M**2/2
        for kn,kap in [('1/8',1/8),('1/4',1/4)]:
            D0=kap/D2max
            for c0 in [0.5,1.0,2.0]:
                Sh=(4/3)*hbar**2*c0*D0*H
                mA=np.log10(B/Sh)
                hh=(4/3)*hbar**2*c0*H
                mB=np.log10(B/(2*np.sqrt(a_co*hh*kap)))
                for nm,mg in [('A',mA),('B',mB)]:
                    key=f'{rd}|c={c}|k={kn}|c0={c0}|{nm}'
                    res[key]=dict(l_min=edges(mg,0.0),l_at_minus2p3=edges(mg,-2.30),l_at_plus2p3=edges(mg,2.30),
                        sign_changes=int(np.sum(np.diff(np.sign(mg))!=0)),margin_1fm=float(np.interp(-15,np.log10(ls),mg)),
                        margin_20pm=float(np.interp(np.log10(20e-12),np.log10(ls),mg)),margin_1nm=float(np.interp(-9,np.log10(ls),mg)),margin_35um=float(np.interp(np.log10(35e-6),np.log10(ls),mg)))
                    if rd=='mass' and c==0.0 and kn=='1/8' and c0==1.0 and nm=='A':
                        np.savetxt('/workspace/uft-work/runs/phy149/margin_primary.txt',np.c_[ls,mg],header='l margin_A'); prim=mg
        out[f'D2max_c{c}']=D2max; out[f'D0min_k1/8_c{c}']=(1/8)/D2max
out['res']=res
sl={}
for a_,b_ in [(-16,-15.5),(-15,-14.5),(-14,-13.5),(-13,-12.5),(-12,-11.5),(-11,-10.5),(-10,-9.5),(-9,-8.5),(-8,-7.5),(-6,-5.5),(-4,-3.5)]:
    ia=np.argmin(abs(np.log10(ls)-a_)); ib=np.argmin(abs(np.log10(ls)-b_))
    sl[f'{a_}..{b_}']=round(float((prim[ib]-prim[ia])/(b_-a_)),2)
out['slopes_primary']=sl
out['grid_primary_margin']={f'1e{e}':round(float(np.interp(e,np.log10(ls),prim)),2) for e in range(-16,-2)}
print(json.dumps(out,indent=1,default=float))
json.dump(out,open('/workspace/uft-work/runs/phy149/results.json','w'),indent=1,default=float)
