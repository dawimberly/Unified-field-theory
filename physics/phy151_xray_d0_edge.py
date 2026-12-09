# PHY-151: X-ray emission ceiling on Gaussian-smeared CQ D0 (PRELIMINARY). Prereg xray-d0-edge-prereg-2026-12-09.md
import numpy as np, json, os
trap=getattr(np,'trapezoid',None) or np.trapz
def quad(f,a,b):
    k=np.linspace(a,b,2000001)[1:]
    return (trap(f(k),k),0)
hbar=1.054571817e-34; u=1.66053906892e-27; G=6.67430e-11; c_l=299792458.0; eV=1.602176634e-19  # NIST (CITED)
mAu=196.966569*u; mPt=195.084*u                                      # NIST (CITED)
S_tot=(1.74e-15)**2; M=1.928; b=0.046; rho=19881.0; a_c=4.0e-10      # PRL120 061101; arXiv 1606.03637 (CITED)
R=b*(3/(4*np.pi))**(1/3)
out={}
# ---- V1: DP emission prefactor (Penrose) vs Donadi Eq 4 and Piscicchia Eq 7 x 8pi
derived=4*np.sqrt(np.pi)/(6*np.pi**2)          # [Z^2 e^2/(6 pi^2 eps0 hbar c^3 w)] * 4 sqrt(pi) hbar G /R0^3 -> coefficient of G e^2 Z^2/(eps0 c^3 R0^3 w)
donadi=2/(3*np.pi**1.5); pisc=8*np.pi/(12*np.pi**2.5)
out['V1']=dict(derived=derived,donadi_eq4=donadi,piscicchia_eq7_x8pi=pisc,rel_err_donadi=abs(derived/donadi-1),rel_err_pisc=abs(derived/pisc-1),PASS=bool(abs(derived/donadi-1)<1e-9 and abs(derived/pisc-1)<1e-9))
# ---- V2: numerical k-integrals for the diffusion prefactors
R0=1.0; l=1.0
I_dp=quad(lambda k: (1/(2*np.pi)**3)*4*np.pi*k**2*(k**2)*(16*np.pi**2/k**2)*np.exp(-k**2*R0**2),0,50)[0]*2   # 2 hbar G (units) 
dp_num=I_dp; dp_an=4*np.sqrt(np.pi)
I_w=quad(lambda k: (1/(2*np.pi)**3)*4*np.pi*k**2*(k**2)*np.exp(-k**2*l**2),0,50)[0]*2
w_num=I_w; w_an=3/(8*np.pi**1.5)
out['V2']=dict(dp_numeric=dp_num,dp_analytic=dp_an,white_numeric=w_num,white_analytic=w_an,
  PASS=bool(abs(dp_num/dp_an-1)<1e-6 and abs(w_num/w_an-1)<1e-6),
  donadi_heating_check='4 sqrt(pi) hbar G m^2/R0^3 per atom (= Donadi 4 sqrt(pi) m0 G hbar/(3 kB R0^3) per nucleon after dT=d<p^2>/(3 m kB))')
ratio=(32*np.pi**2/3)   # D0max = ratio * (G/hbar) l^5/(c0 R_b^3)
# ---- V3: Helou printed formula
def sig_helou(Sa): return a_c*(2*hbar*G*rho/(3*np.sqrt(np.pi)*M*Sa))**(1/3)
s1=sig_helou((5.2e-15)**2); s2=sig_helou(0.075e-30)
out['V3']=dict(sigma_5p2=s1,target1=40.1e-15,rel1=s1/40.1e-15-1,sigma_0p075=s2,target2=285.5e-15,rel2=s2/285.5e-15-1,PASS=bool(abs(s1/40.1e-15-1)<0.01 and abs(s2/285.5e-15-1)<0.01),
  formula='sigma=a(2 hbar G rho/(3 sqrt(pi) M S_a))^(1/3), S_a=4 D_DP/M^2, D_DP=(G hbar/(6 sqrt pi))(a/sigma)^3 M rho (arXiv 2411.17588 Eq 8-12; reconstructed from garbled text, reproduces both numbers)')
# ---- composition (PHY-149 'mass' reading) and DP sums
NAu=0.73*M/mAu; NPt=0.27*M/mPt
SumNm2=NAu*mAu**2+NPt*mPt**2
I_self=24*np.pi*M**2/(5*R)
def D2max(c): return 3*S_tot*M**2/(8*G**2*I_self*(1-c))
out['D2max']={f'c{c}':D2max(c) for c in [0.0,0.2]}
# direct DP (Penrose) LPF bound on sigma: S_F per TM per axis (8 sqrt(pi)/3) hbar G SumNm2/sigma^3 <= S M^2/2
def sig_P(S): return ((16*np.sqrt(np.pi)/3)*hbar*G*SumNm2/(S*M**2))**(1/3)
sP_tot=sig_P(S_tot); sP_0075=sig_P(0.075e-30); sP_52=sig_P((5.2e-15)**2)
out['sigmaP']=dict(total_1p74=sP_tot,dS0p075=sP_0075,Sa5p2=sP_52,ratio_to_helou_40p1=sP_52/40.1e-15,ratio_to_helou_285p5=sP_0075/285.5e-15,
  rate_ratio_mine_over_helou=(sP_52/40.1e-15)**3, two_pi=2*np.pi)
# ---- CSL cross-check (Claude PHY-152): lambda = c0 D0 m0^2/(4 pi^{3/2} l^3), r_C = l; XENONnT lambda/r_C^2 < 3.7e-3 (95%), 3.0e-3 (90%)
m0=1.66053906660e-27  # nucleon/atomic mass unit (NIST, CITED); convention as Claude's CSL relation
def l_csl(lim,c0=1.0,kap=1/8,c=0.0):
    D0min=kap/D2max(c)
    return (c0*D0min*m0**2/(4*np.pi**1.5*lim))**(1/5)
out['CSL_crosscheck_Claude']=dict(limit_95=l_csl(3.7e-3),limit_90=l_csl(3.0e-3),D0min=(1/8)/D2max(0.0),note='lambda=c0 D0 m0^2/(4 pi^1.5 l^3), r_C=l (Claude); XENONnT arXiv 2506.05507 summary')
# ---- X-ray edges
k_g=1e3*eV/(hbar*c_l)   # photon wavenumber at 1 keV
def lX(Rb,kap,c0,c,D2=None):
    D2=D2max(c) if D2 is None else D2
    return (3*hbar*c0*kap*Rb**3/(32*np.pi**2*G*D2))**0.2
f8p=(8*np.pi)**(1/3)
bounds={'XENONnT_95_Dios':4.5e-10*f8p,'XENONnT_90_Dios':4.9e-10*f8p,'Majorana_corrected_Pen':2.54e-10,'Majorana_original_Pen(erroneous)':4.94e-10,'Donadi_Pen':0.54e-10,'LITERAL_Claude_4.94e-10_as_sigma':4.94e-10}
out['bounds_R_P']=bounds
res={}
for bn,Rb in bounds.items():
    for c in [0.0,0.2]:
        for kn,kap in [('1/8',1/8),('1/4',1/4)]:
            for c0 in [0.5,1.0,2.0]:
                L=lX(Rb,kap,c0,c); res[f'{bn}|c={c}|k={kn}|c0={c0}']=dict(l_X=L,l_X_k_gamma_1keV=L*k_g)
out['res']=res
pri=res['XENONnT_95_Dios|c=0.0|k=1/8|c0=1.0']['l_X']
allx=[v['l_X'] for k,v in res.items() if k.startswith('XENONnT_95')]
out['primary']=dict(l_X=pri,range_XENONnT95=[min(allx),max(allx)],
   range_XENONnT_all=[min(v['l_X'] for k,v in res.items() if k.startswith('XENONnT')),max(v['l_X'] for k,v in res.items() if k.startswith('XENONnT'))],
   vs_PHY149_31p1pm=pri/31.1e-12, claude9nm_ratio=pri/9e-9, confirm_rule_3_27nm=bool(3e-9<=pri<=27e-9))
# ---- scaling of the edge: l_X ~ R_b^(3/5) (c0 kappa)^(1/5) D2max^(-1/5)
# ---- secondary variant U: D2max with Helou-update budget
Uf=S_tot/0.075e-30
D2U=D2max(0.0)*0.075e-30/S_tot
out['variantU']=dict(factor_budget=Uf,l_X_primary=lX(bounds['XENONnT_95_Dios'],1/8,1.0,0.0,D2U),D2max=D2U,note='D2_max and heating budget both from DeltaS_Brown=0.075 fm^2 s^-4/Hz (not the verdict)')
# ---- tension chain
D0min=(1/8)/D2max(0.0)
lit=lambda sig:(D0min*hbar*sig**3/G)**0.2
ch={}
ch['claude_literal_sigma285.5fm']=lit(285.5e-15)
ch['claude_literal_xray_4.94e-10']=lit(4.94e-10)
conv=(3*1.0/(32*np.pi**2))**0.2
ch['conversion_factor_on_l']=conv
ch['step1_after_conversion']=ch['claude_literal_sigma285.5fm']*conv
ch['sigma_replace_factor_on_l']=(sP_0075/285.5e-15)**0.6
ch['step2_after_Helou_normalisation']=ch['step1_after_conversion']*ch['sigma_replace_factor_on_l']
ch['budget_factor_on_l']=(sP_tot/sP_0075)**0.6
ch['step3_after_total_noise_budget']=ch['step2_after_Helou_normalisation']*ch['budget_factor_on_l']
ch['direct_point_nucleus_formula_l']=(3*hbar*1.0*(1/8)*sP_tot**3/(32*np.pi**2*G*D2max(0.0)))**0.2
# PHY-149 approach-A edge (mass reading, c=0, kappa=1/8, c0=1): constant printed by physics/phy149_d0_heating_edge.py (CITED from repo PHY-149 results note)
PHY149_EMBEDDED=2.707078512021374e-11
_p149=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','runs','phy149','results.json')
try:
    phy149=json.load(open(_p149))['res']['mass|c=0.0|k=1/8|c0=1.0|A']['l_min']; _src='runs/phy149/results.json (relative)'
except Exception:
    phy149=PHY149_EMBEDDED; _src='embedded constant'
ch['PHY149_source']=_src
ch['PHY149_l_min_A_c0_k1/8']=phy149
ch['chain_over_PHY149']=ch['step3_after_total_noise_budget']/phy149
ch['RESOLVED_within_1p3']=bool(abs(np.log(ch['chain_over_PHY149']))<np.log(1.3))
ch['claude_quoted_0.15nm_over_literal']=0.15e-9/ch['claude_literal_sigma285.5fm']
ch['xray_chain']=dict(literal=ch['claude_literal_xray_4.94e-10'],conversion=ch['claude_literal_xray_4.94e-10']*conv,
   plus_convention_8pi_and_XENONnT95=lX(bounds['XENONnT_95_Dios'],1/8,1.0,0.0))
out['tension']=ch
print(json.dumps(out,indent=1,default=float))
json.dump(out,open('/workspace/uft-work/runs/phy151/results.json','w'),indent=1,default=float)
