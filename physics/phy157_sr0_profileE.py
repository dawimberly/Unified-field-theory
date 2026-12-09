# PHY-157: approximate XENONnT SR0 fit of covariant CQ profile E, gated on a DP benchmark (PRELIMINARY).
# Prereg: docs/chatgpt/sr0-profileE-prereg/prereg-2026-12-09.md (commit 0334d8d). numpy only.
import numpy as np, json, math, sys
RUN='/workspace/uft-work/runs/phy157'
# ---- constants (NIST CODATA pages fetched 2026-12-09; CITED)
G=6.67430e-11; eps0=8.8541878188e-12; hbar=1.054571817e-34; e=1.602176634e-19; c=299792458.0; NA=6.02214076e23
ArXe=131.293                       # CIAAW (CITED)
yr=3.15576e7                       # Julian year (ASSUMED)
expo=1.16                          # t y, arXiv 2207.11330 (CITED)
bsig=1.3/15.8                      # bkg norm constraint, arXiv 2207.11330 (CITED)
Np=Ne=54
Nat_t=1e6/ArXe*NA                  # atoms per tonne (DERIVED)
# ---- xenon orbitals, Table S1 of arXiv 2506.05507 (CITED); alpha=1.25, beta=1.04 (CITED)
occ=np.array([2,2,6,2,6,10,2,6,10,2,6.]); rho=np.array([0.015,0.064,0.055,0.170,0.165,0.149,0.395,0.412,0.461,1.024,1.231])*1e-10
alpha=1.25; beta=1.04
assert occ.sum()==54
def sinc(x): return np.where(np.abs(x)<1e-12,1.0,np.sin(x)/np.where(np.abs(x)<1e-12,1,x))
def pref(R0,E_J): return G*e**2/(12*np.pi**2.5*eps0*c**3*R0**3*E_J)     # Eq.(7)/(10) prefactor, Diosi convention
def dp_eq10(E_keV,R0):   # per atom, 1/(s J); arXiv 2301.09920 Eq.(10)
    EJ=E_keV*1e3*e; x=EJ/(hbar*c); br=0.0
    s=(Np**2+Ne)*np.ones_like(EJ)
    for o in range(11):
        for p in range(o+1,11):
            d=abs(rho[o]-rho[p]); s=s+2*occ[o]*occ[p]*sinc(beta*d*x)*np.exp(-beta**2*d**2/(4*R0**2))
        s=s+occ[o]*(occ[o]-1)*np.exp(-(alpha*rho[o])**2/(4*R0**2))*sinc(alpha*rho[o]*x)
        s=s-2*Np*occ[o]*sinc(rho[o]*x)*np.exp(-rho[o]**2/(4*R0**2))
    return pref(R0,EJ)*s
def dp_eq7(E_keV,R0): EJ=E_keV*1e3*e; return pref(R0,EJ)*(Np**2+Ne)
# ---- data (Zenodo 7992017; CITED)
Z=RUN+'/zenodo/'
ev=np.loadtxt(Z+'data_unbinned_1to30kev.txt'); bk=np.loadtxt(Z+'bkg_model.txt'); ef=np.loadtxt(Z+'efficiency.txt')
Elo,Ehi=1.7,30.0
ev=ev[(ev>=Elo)&(ev<=Ehi)]
Eg=np.linspace(Elo,Ehi,5001); trap=getattr(np,'trapezoid',None) or np.trapz
def bkg(E): return expo*np.interp(E,bk[:,0],bk[:,1])          # events/keV
def eff(E): return np.interp(E,ef[:,0],ef[:,1])
B_tot=trap(bkg(Eg),Eg); B_ev=bkg(ev)
def smear(fE, sig_frac):     # Gaussian sigma = sig_frac*E (sensitivity variant only)
    if sig_frac<=0: return fE
    Et=np.linspace(0.3,60,6000); ft=fE(Et)
    def g(E):
        E=np.atleast_1d(E); s=sig_frac*Et
        K=np.exp(-0.5*((E[:,None]-Et[None,:])/s[None,:])**2)/(np.sqrt(2*np.pi)*s[None,:])
        return trap(K*ft[None,:],Et,axis=1)
    return g
def make_signal(rate_per_atom_J, sig_frac=0.0):   # -> (S_tot, s(ev)) for mu=1
    f=lambda E: expo*Nat_t*yr*1e3*e*rate_per_atom_J(E)       # events/keV before efficiency
    fs=smear(f,sig_frac); sE=lambda E: fs(E)*eff(E)
    return trap(sE(Eg),Eg), sE(ev)
def nll(mu,b,S,sv): return 2*(mu*S+b*B_tot)-2*np.sum(np.log(mu*sv+b*B_ev))+((b-1)/bsig)**2
def gold(f,a,bb,n=60):
    gr=(np.sqrt(5)-1)/2; x1=bb-gr*(bb-a); x2=a+gr*(bb-a); f1=f(x1); f2=f(x2)
    for _ in range(n):
        if f1<f2: bb,x2,f2=x2,x1,f1; x1=bb-gr*(bb-a); f1=f(x1)
        else: a,x1,f1=x1,x2,f2; x2=a+gr*(bb-a); f2=f(x2)
    return (a+bb)/2
def prof(mu,S,sv):
    b=gold(lambda b: nll(mu,b,S,sv),0.3,2.0); return nll(mu,b,S,sv),b
def fit(S,sv):
    mumax=50*np.sqrt(B_tot)/S
    muh=gold(lambda m: prof(m,S,sv)[0],0.0,mumax)
    if prof(0.0,S,sv)[0]<=prof(muh,S,sv)[0]: muh=0.0
    return muh,prof(muh,S,sv)
def q(mu,S,sv,best): return max(prof(mu,S,sv)[0]-best,0.0) if mu>=best_mu[0] else 0.0
best_mu=[0.0]
def upper(S,sv):
    muh,(nb,bh)=fit(S,sv); best_mu[0]=muh
    lo=muh; hi=max(muh,1e-30)+10*np.sqrt(B_tot)/S
    while prof(hi,S,sv)[0]-nb<2.71: hi*=2
    for _ in range(70):
        m=0.5*(lo+hi)
        if prof(m,S,sv)[0]-nb<2.71: lo=m
        else: hi=m
    return 0.5*(lo+hi),muh,bh
out={'n_events_window':int(ev.size),'B_pred_total':float(B_tot),'atoms_per_t':Nat_t}
b0=gold(lambda b: nll(0,b,1.0,np.ones_like(ev)),0.3,2.0); out['bkg_only_bhat']=float(b0)
# ---- GATE
def gate(sig_frac):
    R=np.logspace(np.log10(1e-10),np.log10(3e-9),121); qs=[]
    for R0 in R:
        S,sv=make_signal(lambda E,R0=R0: dp_eq10(E,R0),sig_frac)
        muh,(nb,bh)=fit(S,sv); best_mu[0]=muh
        qs.append(prof(1.0,S,sv)[0]-nb if 1.0>muh else 0.0)
    qs=np.array(qs); ok=np.where(qs<2.71)[0]
    i=ok[0]; 
    # log-interpolate crossing
    R0lim=R[i] if i==0 else float(np.exp(np.interp(2.71,[qs[i],qs[i-1]],[np.log(R[i]),np.log(R[i-1])])))
    S,sv=make_signal(lambda E: dp_eq10(E,R0lim),sig_frac); muh,(nb,bh)=fit(S,sv)
    return dict(R0_95=R0lim, ratio_to_4p5e10=R0lim/4.5e-10, mu_hat_at_limit=muh, b_hat=bh, S_events_at_limit=S,
                PASS=bool(2.25e-10<=R0lim<=9.0e-10))
out['GATE_baseline']=gate(0.0)
out['GATE_sens_sigma10pct']=gate(0.10)
# cross-check: same with simple Eq.(7) (not used for the gate)
S7,sv7=make_signal(lambda E: dp_eq7(E,1.0)); u7=upper(S7,sv7)[0]; out['eq7_R0_95']=float(u7**(-1/3))
print(json.dumps(out,indent=1),flush=True)
if not out['GATE_baseline']['PASS']:
    out['verdict']='GATE FAIL: covariant CQ not testable with public SR0 data'; json.dump(out,open(RUN+'/results.json','w'),indent=1); sys.exit(0)
# ---- TEST: profile E, PHY-155 mapping unchanged
src=open('/workspace/uft-work/repo/physics/phy155_covariant_formfactor.py').read(); ns={}; exec(src[:src.index("out={")],ns)
gE=[v for k,v in ns['fam'].items() if k.startswith('E_')][0]; sE_=[v for k,v in ns['s_unit'].items() if k.startswith('E_')][0]
D0min=ns['D0min']
def Icov_E(l,E_keV):   # analytic for |f|^2=exp(-2 s^2 z), s=sE_*l : 2 pi int_0^inf (z+k^2)^1.5 e^{-a z} dz
    a=2*(sE_*l)**2; k=E_keV*1e3*e/(hbar*c); x=a*k**2
    x=np.asarray(x,float)
    big=x>600
    ex=np.where(big,0.0,np.exp(np.minimum(x,600))*np.array([math.erfc(math.sqrt(v)) if v<=600 else 0.0 for v in np.atleast_1d(x)]))
    asym=(1-1/(2*x)+3/(4*x**2)-15/(8*x**3))/np.sqrt(np.pi*x)
    exerfc=np.where(x>25,asym,ex)
    G52=0.75*np.sqrt(np.pi)*exerfc+np.sqrt(x)*(x+1.5)     # e^x Gamma(5/2,x)
    return 2*np.pi*a**-2.5*G52
# verify analytic vs the PHY-155 numerical Icov at three points
chk=[]
for l in [1e-9,6.17e-9,1e-6]:
    for EK in [1.7,10,30]:
        kg=EK*1e3*e/(hbar*c); chk.append(float(Icov_E(l,np.array([EK]))[0]/ns['Icov'](gE,sE_*l,kg,l)-1))
out['Icov_analytic_vs_phy155_maxrelerr']=max(abs(v) for v in chk)
Cn1=16*np.pi**3.5*G/(hbar*1.0*((8*np.pi)**(1/3))**3)       # C_n at R_b=(8pi)^(1/3) x (R_D=1 m), c0=1
ls=np.logspace(-10,-2,65); rows=[]
for l in ls:
    S,sv=make_signal(lambda E,l=l: dp_eq7(E,1.0)*Icov_E(l,E)/Cn1)    # rate per unit D0
    D0max,muh,bh=upper(S,sv)
    rows.append(dict(l=float(l),D0max=float(D0max),D0max_over_D0min=float(D0max/D0min),excluded=bool(D0min>D0max)))
out['D0min']=D0min; out['profileE']=rows
exc=[r['excluded'] for r in rows]
if all(exc): v='YES: profile E excluded at every l in 1e-10..1e-2 m (1.7-30 keV only)'
elif not any(exc): v='NO: profile E survives at every scanned l'
else:
    al=[r['l'] for r in rows if not r['excluded']]; ex_=[r['l'] for r in rows if r['excluded']]
    v=f'NO/PARTIAL: excluded l in [{min(ex_):.3g},{max(ex_):.3g}] m; survives l in [{min(al):.3g},{max(al):.3g}] m (scan to 1e-2 m)'
out['verdict']=v
# sensitivity: smearing variant for profile E at the crossing region (not used for verdict)
json.dump(out,open(RUN+'/results.json','w'),indent=1)
print(json.dumps({k:out[k] for k in ['Icov_analytic_vs_phy155_maxrelerr','D0min','verdict']},indent=1))
for r in rows[::4]: print(r)
