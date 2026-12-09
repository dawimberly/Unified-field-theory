# PHY-143: power-law D0 vs unsmeared Newton drift (PRELIMINARY). Inputs: OSSW 2203.01982 Eq 30/42/E16, App D/F.
import numpy as np, json
out={}
# Sphere form factor (homogeneous constituent of radius r): F(x)=3(sin x - x cos x)/x^3, x=k r  (ASSUMED shape)
F=lambda x: np.where(x<1e-4,1-x**2/10,3*(np.sin(x)-x*np.cos(x))/np.maximum(x,1e-30)**3)
# --- 1. finiteness of the family D0~k^-2n, D2~k^2n (unsmeared drift), per branch ---
# sigma_F^2 ~ int k^2 dk |m_B|^2 k^(2n)/k^2 ; lambda ~ int k^2 dk k^(-2n)|dm_A|^2
# IR: |m_B|^2->M^2 ; |dm_A|^2 ~ M^2 k^2 dx^2.  UV: branch M |m|^2 ~ N m^2 F^2 ~ k^-4 ; branch P ~ N m^2 const
def conv(p_ir,p_uv):  # integrand ~k^p_ir at 0 and k^p_uv at inf
    return (p_ir>-1) and (p_uv<-1)
fam={}
for n in [-0.5,0,0.5,1,1.5,2]:
    r={}
    for br,uvpow in [('M',-4),('P',0)]:
        sig=conv(2*n, 2*n+uvpow)       # k^2 * k^2n / k^2 * |m|^2
        lam=conv(4-2*n, 2-2*n+uvpow)   # k^2 * k^-2n * |dm|^2
        r[br]={'sigma_finite':bool(sig),'lambda_finite':bool(lam),'both':bool(sig and lam)}
    fam[str(n)]=r
out['family']=fam
# Gaussian D0 with unsmeared drift: D2 ~ exp(+k^2 l^2): sigma integrand k^-4 exp(k^2 l^2) diverges in both branches
out['gaussian_unsmeared_drift']={'M':'sigma diverges (exp growth beats k^-4)','P':'sigma diverges'}
# --- 2. kernel-independent bound: per mode D2~ >= 1/(8 D0~) (OSSW D10 with D1=1/2 delta)
# Cauchy-Schwarz: lambda * S >= (1/8)(int d3k/(2pi)^3 sqrt(wA wB))^2, wA=|dm_A|^2, wB=(2G^2/T)(4pi)^2 |m_B|^2/k^2, S=sigma_F^2
# UV-dominated incoherent part: sqrt(wA wB) ~ sqrt(NA NB) mN^2 F(kr)^2 * 4pi G sqrt(2/T)/k
xx=np.linspace(0,4000,4000001); I=float(np.trapezoid(xx*F(xx)**2,xx)) if hasattr(np,'trapezoid') else float(np.trapz(xx*F(xx)**2,xx))
out['I_int_x_F2']=I
# source numbers (OSSW Sec V / App F; order of magnitude): CITED
G=6.674e-11  # m^3 kg^-1 s^-2  (CITED: NIST CODATA page fetched this session)
sig_a=1e-7; T=1e2; NB=1e26; rN=1e-15; MB=1.0; Ma=1e-24; lam_max=10.0
mN=MB/NB            # DERIVED from source's rough N~1e26 per kg
NA=Ma/mN
J=np.sqrt(NA*NB)*mN**2*I/(2*np.pi**2*rN**2)   # int d3k/(2pi)^3 |dm_A||m_B| F^2/k  (incoherent, |dm_A|~sqrt(2NA) mN F -> include sqrt2)
J*=np.sqrt(2)
prod_min=(1/8)*(4*np.pi*G*np.sqrt(2/T)*J)**2   # min over ALL kernels of lambda*sigma_F^2
prod_exp=lam_max*(MB*sig_a)**2
out['bound']={'mN':mN,'NA':NA,'lambda_sigmaF2_min_any_kernel':prod_min,'lambda_sigmaF2_allowed_by_expts':prod_exp,'margin_orders':float(np.log10(prod_exp/prod_min))}
# branch P: J diverges (int k dk with no form factor)
out['bound_branchP']='diverges: int d3k/k * const ~ Lambda_UV^2 -> no kernel at all'
# --- 3. recompute OSSW F16/F18 squeeze for the Diosi-Penrose pair (n=1) ---
upper=T*sig_a**2*NB*rN**3/G**2     # = lP^2 D2 upper (source quotes ~1e-9)
lower=Ma**2/(1e-9*lam_max)          # = lP^2 D2 lower (source quotes ~1e-40)
out['DP_squeeze']={'upper_recomputed':upper,'upper_quoted':1e-9,'lower_recomputed':lower,'lower_quoted':1e-40,'open_orders':float(np.log10(upper/lower))}
print(json.dumps(out,indent=1))
json.dump(out,open('/workspace/uft-work/runs/phy143/results.json','w'),indent=1)
