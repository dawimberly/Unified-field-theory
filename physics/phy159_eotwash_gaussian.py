# PHY-159: Eot-Wash 2020 (arXiv 2002.11761) vs Gaussian-smeared Newton V = -G m1 m2 erf(r/2l)/r (PRELIMINARY)
# Prereg: docs/chatgpt/eotwash-gaussian-prereg/prereg-2026-12-09.md (commit d87f106). numpy + pymupdf.
import numpy as np, json, math
import pymupdf as fitz
RUN='/workspace/uft-work/runs/phy159'
r_min=52e-6                          # arXiv 2002.11761 (CITED)
LAM_GATE=38.6e-6                     # |alpha|=1 limit, arXiv 2002.11761 (CITED)
# ---- DIGITISED EW2020 |alpha| 95% curve from arXiv source fig5b1.pdf vector paths
X0,X1,Y0,Y1=122.32,462.47,353.47,47.33   # plot frame (pt), lambda 2e-6..1e-3, |alpha| 1e-3..1e6 (axis labels)
def lam(x): return 10**(np.log10(2e-6)+(x-X0)/(X1-X0)*np.log10(1e-3/2e-6))
def alp(y): return 10**(-3+(Y0-y)/(Y0-Y1)*9)
p=fitz.open(RUN+'/src/fig5b1.pdf')[0]; segs=[]
for x in p.get_drawings():
    if x['color'] and tuple(round(c,2) for c in x['color'])==(0.33,0.0,1.0) and (x['width'] or 0)>1.2:
        for it in x['items']:
            if it[0]=='l': segs.append(((it[1].x,it[1].y),(it[2].x,it[2].y)))
chains=[]
for a,b in segs:
    for c in chains:
        if math.hypot(c[-1][0]-a[0],c[-1][1]-a[1])<0.3: c.append(b); break
    else: chains.append([a,b])
m=True
while m:
    m=False
    for i in range(len(chains)):
        for j in range(len(chains)):
            if i!=j and math.hypot(chains[i][-1][0]-chains[j][0][0],chains[i][-1][1]-chains[j][0][1])<0.3:
                chains[i]+=chains[j][1:]; chains.pop(j); m=True; break
        if m: break
def curve(c):
    c=np.array(c); L=lam(c[:,0]); A=alp(c[:,1]); o=np.argsort(L); return L[o],A[o]
def lam_at1(L,A):
    for i in range(len(L)-1):
        if (A[i]-1)*(A[i+1]-1)<=0 and A[i]!=A[i+1]:
            return 10**(np.log10(L[i])+(0-np.log10(A[i]))*(np.log10(L[i+1])-np.log10(L[i]))/(np.log10(A[i+1])-np.log10(A[i])))
    return None
cands=[(abs(lam_at1(*curve(c))/LAM_GATE-1),curve(c)) for c in chains if lam_at1(*curve(c))]
err,(LEW,AEW)=min(cands,key=lambda t:t[0])
out={'digitisation_gate':dict(lam_at_alpha1=float(lam_at1(LEW,AEW)),cited=LAM_GATE,rel_err=float(err),PASS=bool(err<0.05)),
     'EW_curve_range_m':[float(LEW.min()),float(LEW.max())]}
def alphaEW(l):   # log-log interpolation; None outside digitised range
    if l<LEW.min() or l>LEW.max(): return None
    return float(10**np.interp(np.log10(l),np.log10(LEW),np.log10(AEW)))
json.dump(dict(lam=list(map(float,LEW)),alpha=list(map(float,AEW))),open(RUN+'/ew2020_alpha_digitised.json','w'))
# ---- methods
def erfc(x): return np.vectorize(math.erfc)(x)
def method_b(l):     # slope-matched at r_min
    x0=r_min/(2*l); E=math.erfc(x0); inv=(2/math.sqrt(math.pi))*math.exp(-x0*x0)/(2*l*E)
    lb=1/inv; la=math.log(E)+r_min/lb; ab=math.exp(min(la,700)); aew=alphaEW(lb)
    return dict(lam=lb,alpha=ab,alpha_EW=aew,excluded=bool(aew is not None and ab>aew))
lgrid=np.logspace(np.log10(LEW.min()),np.log10(LEW.max()),400)
def method_aprime(l):   # truncated domination on [r_min, r_min+5 lambda]
    best=None
    for lb in lgrid:
        r=np.linspace(r_min,r_min+5*lb,400); amax=float(np.min(erfc(r/(2*l))*np.exp(r/lb))); aew=alphaEW(lb)
        rat=amax/aew
        if best is None or rat>best['ratio']: best=dict(lam=float(lb),alpha_max=amax,alpha_EW=aew,ratio=rat)
    best['excluded']=bool(best['ratio']>1); return best
def method_a_strict(l):   # sup over r>=r_min of |alpha| e^{-r/lambda}/erfc(r/2l) is infinite for any alpha>0
    r=np.array([1e-3,1e-2,3e-2]); lb=1e-3
    return dict(note='erfc(r/2l)e^{r/lambda} -> 0 as r -> inf for every lambda, so max dominated |alpha| = 0',
                example_min_over_r_up_to_3cm=float(np.min(erfc(r/(2*l))*np.exp(r/lb))),excluded=False)
L111=111e-6
out['l111']=dict(a_strict=method_a_strict(L111),a_prime=method_aprime(L111),b=method_b(L111))
def edge(fn, lo=3e-6, hi=5.5e-4):
    # scan l in [3 um, 550 um] (550 um keeps the matched/dominated lambda inside the digitised curve, which ends at 1 mm)
    ls=np.logspace(np.log10(lo),np.log10(hi),111); ex=[fn(l)["excluded"] for l in ls]
    idx=None
    for i in range(len(ls)-1,-1,-1):
        if ex[i]: idx=i
        else: break
    if idx is None: return dict(l_star=None,any_excluded=bool(any(ex)))
    if idx==0: return dict(l_star=float(ls[0]),note='excluded down to scan start')
    a,b=ls[idx-1],ls[idx]
    for _ in range(40):
        m=np.sqrt(a*b)
        if fn(m)["excluded"]: b=m
        else: a=m
    return dict(l_star=float(b),scan_range=[lo,hi],note='excluded for all l in [l_star, 550 um]')
out['edge_b']=edge(method_b); out['edge_a_prime']=edge(method_aprime)
out['verdict']=('UNDETERMINED' if out['l111']['b']['excluded'] else 'NO') if out['digitisation_gate']['PASS'] else 'UNDETERMINED (digitisation gate failed)'
json.dump(out,open(RUN+'/results.json','w'),indent=1,default=float)
print(json.dumps(out,indent=1,default=float))
