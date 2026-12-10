# PHY-164: DP absolute-normalisation check for the XENONnT benchmark (PRELIMINARY)
import numpy as np, json, math
from PIL import Image
RUN='/workspace/uft-work/runs/phy164'
# constants: NIST CODATA pages fetched 2026-12-09 (CITED)
G=6.67430e-11; eps0=8.8541878188e-12; hbar=1.054571817e-34; e=1.602176634e-19; c=299792458.0; NA=6.02214076e23
ArXe=131.293; yr=3.15576e7; Np=Ne=54
Nat_t=1e6/ArXe*NA
occ=np.array([2,2,6,2,6,10,2,6,10,2,6.]); rho=np.array([0.015,0.064,0.055,0.170,0.165,0.149,0.395,0.412,0.461,1.024,1.231])*1e-10  # Table S1 (CITED)
alpha=1.25; beta=1.04
def sinc(x): return np.where(np.abs(x)<1e-12,1.0,np.sin(x)/np.where(np.abs(x)<1e-12,1,x))
def pref(R0,EJ): return G*e**2/(12*np.pi**2.5*eps0*c**3*R0**3*EJ)
def brace(E_keV,R0):
    EJ=np.asarray(E_keV,float)*1e3*e; x=EJ/(hbar*c); s=(Np**2+Ne)*np.ones_like(EJ)
    for o in range(11):
        for p in range(o+1,11):
            d=abs(rho[o]-rho[p]); s=s+2*occ[o]*occ[p]*sinc(beta*d*x)*np.exp(-beta**2*d**2/(4*R0**2))
        s=s+occ[o]*(occ[o]-1)*np.exp(-(alpha*rho[o])**2/(4*R0**2))*sinc(alpha*rho[o]*x)
        s=s-2*Np*occ[o]*sinc(rho[o]*x)*np.exp(-rho[o]**2/(4*R0**2))
    return s
def per_ty_keV(E_keV,R0,full=True):   # Eq.(10) (full) or simple Eq.(7); per tonne per year per keV, no efficiency
    EJ=np.asarray(E_keV,float)*1e3*e
    b=brace(E_keV,R0) if full else (Np**2+Ne)
    return pref(R0,EJ)*b*Nat_t*yr*1e3*e
out={'atoms_per_t':Nat_t}
for E in (1.7,5,10,20,30,50,100,140):
    out.setdefault('eq10_R0_4.5A',{})[str(E)]=float(per_ty_keV(E,4.5e-10))
    out.setdefault('simple_eq7_R0_4.5A',{})[str(E)]=float(per_ty_keV(E,4.5e-10,False))
    out.setdefault('eq10_R0_9.1A',{})[str(E)]=float(per_ty_keV(E,9.1e-10))
out['brace_10keV_4.5A']=float(brace(10.0,4.5e-10)); out['Np2_Ne']=Np**2+Ne
# ---- digitise XENONnT supplemental Fig. S1 (log_wfc_csl_dp_spectra.png), DP 95% CL red and DP best-fit light blue
im=np.array(Image.open(RUN+'/s25/figures/log_wfc_csl_dp_spectra.png').convert('RGB')).astype(int)
# axis calibration from tick marks (px)
x0,x0E=158.5,0.0; x20=282.5; px_per_keV=(x20-x0)/20
y10,y1,y01=355.5,536.5,716.5
def x2E(x): return (x-x0)/px_per_keV
def y2v(y): return 10**((y1-y)/(y1-y10))
out['axis']=dict(px_per_keV=px_per_keV,px_per_decade=(y01-y1),px_per_decade2=(y1-y10))
red=(im[:,:,0]>140)&(im[:,:,1]<70)&(im[:,:,2]<100)
lb=(im[:,:,2]>150)&(im[:,:,0]<130)&(im[:,:,1]>120)
def track(mask,xs,ylo=269,yhi=715):
    res={}
    for x in xs:
        col=mask[ylo:yhi,x]; ys=np.where(col)[0]+ylo
        if len(ys)>=1: res[float(x2E(x))]=(float(y2v(np.mean([ys.min(),ys.max()]))),int(ys.max()-ys.min()+1))
    return res
# legend red sample (top-left of legend) x ~ 695-760 at y ~ 198-201 -> outside plot
xs=list(range(170,690,5))+list(range(770,1068,10))
dig_red=track(red,xs); dig_lb=track(lb,xs)
def at(d,E):
    ks=sorted(d); return float(np.exp(np.interp(np.log(E),np.log(ks),[np.log(d[k][0]) for k in ks])))
out['dig_red_95CL_at']={str(E):at(dig_red,E) for E in (5,10,20,30,50,100,140)}
out['dig_lb_bestfit_at']={str(E):at(dig_lb,E) for E in (5,10,20,30,50,100,140)}
out['ratio_eq10_4.5A_over_red']={E:out['eq10_R0_4.5A'][E]/out['dig_red_95CL_at'][E] for E in out['dig_red_95CL_at']}
out['ratio_eq10_9.1A_over_lb']={E:out['eq10_R0_9.1A'][E]/out['dig_lb_bestfit_at'][E] for E in out['dig_lb_bestfit_at']}
out['ratio_eq7_over_eq10_10keV']=out['simple_eq7_R0_4.5A']['10']/out['eq10_R0_4.5A']['10']
out['8pi']=8*np.pi
json.dump(dict(out,dig_red=dig_red,dig_lb=dig_lb),open(RUN+'/results_dp.json','w'),indent=1)
print(json.dumps(out,indent=1))
