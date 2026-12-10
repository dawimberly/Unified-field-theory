# PHY-166: what G, c, hbar, the trade-off and the published bounds do and do not fix about the CQ-gravity kernel length scale. PRELIMINARY.
import re, html, math, json, urllib.request
RUN='/workspace/uft-work/runs/phy166'
def nist(q):  # noqa   # fetch the NIST CODATA page (CITED), value in SI
    t=open(RUN+'/nist_'+q+'.html',encoding='utf-8',errors='ignore').read()   # saved with curl from physics.nist.gov/cgi-bin/cuu/Value?<q>, 2026-12-09
    t=html.unescape(re.sub('<[^>]+>',' ',t)); i=t.find('Numerical value'); s=re.sub(r'\s+',' ',t[i+15:i+80])
    m=re.match(r'\s*([0-9][0-9 .]*?)(?:\.\.\.)?\s+x 10 (-?\d+)',s)
    if m: v=float(m.group(1).replace(' ','')); e=int(m.group(2))
    else: v=float(re.match(r'\s*([0-9 ]+?)\s+m s',s).group(1).replace(' ','')); e=0
    return v*10**e
G=nist('bg'); hbar=nist('hbar'); c=nist('c')
out={'G':G,'hbar':hbar,'c':c}
lP=math.sqrt(hbar*G/c**3); out['planck_length_m']=lP
# dimensionless coupling D_gamma = D2 G^2 / c^3  (2302.07283, after Eq. 26); D2 in kg^2 s m^-3
conv=G**2/c**3; out['G2_over_c3']=conv
# bounds from 2203.01982 (local continuous delta-kernel, Newtonian limit): sigma_a ~ 1e-7 m/s^2 -> D2 <= 1e-41; fullerene -> D2 >= 1e-24
out['D2_upper_2203']=1e-41; out['D2_lower_2203']=1e-24
out['Dgamma_from_D2_upper']=1e-41*conv; out['Dgamma_from_D2_lower']=1e-24*conv
out['squeeze_inverted_by_dex']=math.log10(1e-24/1e-41)   # lower bound exceeds upper bound by 17 dex for a Phi-independent local kernel
# published dimensionless windows (as printed)
out['DG_2402.17844']={'upper_mm_masses':1e-44,'upper_LPF':1e-54,'lower_Mlambda':1e-63,'window_dex_LPF_to_lower':9}
out['OS26_D2']={'tensor_upper_LVK':3.3e-67,'lower_matterwave':1e-71,'window_dex':math.log10(3.3e-67/1e-71),
                'scalar_full_positivity_upper':1.3e-66,'scalar_transverse_upper_LPF':1.0e-55}
# length in Planck units for the repo's conditional window
for name,l in (('6nm',6e-9),('35um',35e-6),('50um',50e-6)):
    out['ell_over_lP_'+name]=l/lP
# What a dimensionless coupling would have to do: ell = lP * f(D). Only lP can be built from G,c,hbar.
# Numerology (ASSUMED, not a derivation, not used for the verdict): exponent p in ell = lP * D^-p needed to reach the window
for D in (1e-54,1e-63,1e-71):
    out['p_needed_for_6nm_at_D=%g'%D]=math.log(6e-9/lP)/math.log(1/D)
    out['p_needed_for_50um_at_D=%g'%D]=math.log(50e-6/lP)/math.log(1/D)
out['ell_if_p_half']={ 'D=%g'%D: lP*D**-0.5 for D in (1e-54,1e-63,1e-71)}
# inverse map under the same ASSUMED relation ell = lP/sqrt(D) (no paper derives it): D that would give the repo window edges
for name,l in (('6nm',6e-9),('35um',35e-6),('50um',50e-6)): out['D_for_ell_'+name+'_if_p_half']=(lP/l)**2
print(json.dumps(out,indent=1)); json.dump(out,open(RUN+'/results.json','w'),indent=1)
