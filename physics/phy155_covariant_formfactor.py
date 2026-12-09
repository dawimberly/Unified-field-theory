# PHY-156 fix: D timelike branch stores the AMPLITUDE (1+s^2|z|)^-4 so that g**2 = power (1+s^2|z|)^-8 (PHY-155 stored the power, squared twice).
# PHY-155: covariant form factor f(p^2) on the matter vertex vs the X-ray observable (PRELIMINARY). Prereg covariant-formfactor-prereg-2026-12-09.md
import numpy as np, json
hbar=1.054571817e-34; G=6.67430e-11; c_l=299792458.0; eV=1.602176634e-19   # NIST (CITED)
S=(1.74e-15)**2; M=1.928; b=0.046; R=b*(3/(4*np.pi))**(1/3)               # PHY-149/151 inputs (CITED there)
D2max=3*S*M**2/(8*G**2*(24*np.pi*M**2/(5*R)))
D0min=(1/8)/D2max                                                          # kappa=1/8, c=0
Rb=4.5e-10*(8*np.pi)**(1/3)                                               # XENONnT 95% (Diosi) -> Penrose (PHY-151)
Cn=16*np.pi**3.5*G/(hbar*1.0*Rb**3)                                       # D0max = Cn / I_cov  (c0=1)
trap=getattr(np,'trapezoid',None) or np.trapz
def Ifix(l): return 3*np.pi**1.5/(2*l**5)
# families: g(z,s) = f(p^2=z); families are scale-free in s/l, so matching is done once in units s=1
fam={
 'B_exp(-s^4 z^2) (entire, even, bounded both signs)':lambda z,s: np.exp(-np.clip(s**4*z**2,0,600)),
 'C_(1+s^4 z^2)^-3 (Lee-Wick-like, complex poles)':lambda z,s: (1+s**4*z**2)**-3.0,
 'D_(1+s sqrt z)^-8 (cut on timelike axis)':lambda z,s: np.where(z>=0,(1+s*np.sqrt(np.abs(z)))**-8.0,(1+s**2*np.abs(z))**-4.0),
 'E_theta(z) exp(-s^2 z) (zero on timelike)':lambda z,s: np.where(z>=0,np.exp(-np.clip(s**2*z,0,600)),0.0),
}
def Istat(g,s):
    k=np.logspace(-4,3,40001)/s; return 4*np.pi*trap(g(k**2,s)**2*k**4*k,np.log(k))
def match(g):   # s (with l=1) such that static moment = frame-fixed Gaussian moment at l=1
    target=Ifix(1.0); lo,hi=1e-3,1e3
    for _ in range(80):
        mid=np.sqrt(lo*hi)
        if Istat(g,mid)>target: lo=mid
        else: hi=mid
    return np.sqrt(lo*hi)
s_unit={n:match(g) for n,g in fam.items()}
def Icov(g,s,k,l,spacelike_only=False,Zmax=1e5):
    z0=0.0 if spacelike_only else -k**2
    umin=-np.arcsinh(k**2*l**2) if not spacelike_only else 0.0
    umax=np.arcsinh(Zmax*k**2*l**2); u=np.linspace(umin,umax,60001)
    z=np.sinh(u)/l**2; w=np.cosh(u)/l**2
    return 2*np.pi*trap(np.maximum(z+k**2,0)**1.5*g(z,s)**2*w,u)
out={'D0min':D0min,'Rb_Penrose':Rb,'s_over_l_matched':s_unit}
kg1=1e3*eV/(hbar*c_l)
l=6.17e-9
out['analytic']=dict(k_gamma_1keV=kg1,k_gamma_l=kg1*l,
   claude_gauss_ratio_exp_k2l2_log10=(kg1*l)**2/np.log(10),
   shell_lower_bound_ratio_gauss_static=0.752*(kg1*l)**3,
   note='A: f=exp(-l^2 p^2/2): I_cov/I_fixed = exp(k_gamma^2 l^2) exactly (timelike growth); lower bound from spacelike near-null shell: (4/(3 sqrt(pi)))(k l)^3 for |f|^2=exp(-l^2 z)')
res={}
for E in [1.0,10.0,100.0]:
    kg=E*1e3*eV/(hbar*c_l)
    for n,g in fam.items():
        s=s_unit[n]*l
        I=Icov(g,s,kg,l); Is=Icov(g,s,kg,l,True)
        z=-np.logspace(-3,np.log10(kg**2*l**2),400)/l**2
        res[f'{E}keV|{n}']=dict(ratio_cov_over_fixed=I/Ifix(l),ratio_spacelike_shell_only=Is/Ifix(l),k_gamma_l=kg*l,
                                max_abs_f_timelike=float(np.max(np.abs(g(z,s)))))
out['ratios_at_l_6p17nm']=res
# edges: lowest l with D0max_cov(l,E) >= D0min ; D0max_cov = Cn/I_cov
ls=np.logspace(-10,-2,65); ed={}   # PHY-156: ceiling raised 1 mm -> 10 mm
for E in [1.0,10.0,100.0]:
    kg=E*1e3*eV/(hbar*c_l)
    # A (Claude): D0max_cov = D0max_fixed * exp(-k^2 l^2), analytic
    okA=[((32*np.pi**2/3)*(G/hbar)*x**5/Rb**3*np.exp(-min((kg*x)**2,700)))>=D0min for x in ls]
    idx=[i for i,v in enumerate(okA) if v]
    ed[f'{E}keV|A_gauss_in_p2 exp(-l^2 z) [Claude] (analytic)']=dict(window_exists=bool(idx),lowest_l=float(ls[idx[0]]) if idx else None,
        best_ratio=float(max(((32*np.pi**2/3)*(G/hbar)*x**5/Rb**3*np.exp(-min((kg*x)**2,700)))/D0min for x in ls)))
    for n,g in fam.items():
        ok=[]; rat=[]
        for x in ls:
            I=Icov(g,s_unit[n]*x,kg,x); ok.append(Cn/I>=D0min); rat.append(Cn/I/D0min)
        idx=[i for i,v in enumerate(ok) if v]
        ed[f'{E}keV|{n}']=dict(window_exists=bool(idx),lowest_l=float(ls[idx[0]]) if idx else None,highest_l=float(ls[idx[-1]]) if idx else None,best_ratio=float(max(rat)))
out['edges_D0max_ge_D0min']=ed
out['frame_fixed_control']=dict(edge_l=(3*(1/8)/D2max*hbar/(32*np.pi**2/3*0+32*np.pi**2*G)*Rb**3)**0.2 if False else float((3*hbar*D0min*Rb**3/(32*np.pi**2*G))**0.2))
print(json.dumps(out,indent=1,default=float))
json.dump(out,open('/workspace/uft-work/runs/phy156/results_fixed.json','w'),indent=1,default=float)
