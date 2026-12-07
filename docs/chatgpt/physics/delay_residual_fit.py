"""PHY-106 part 2 (test c): do measured-minus-theory attosecond delay residuals look like one constant? Fits constant / linear, stated errors."""
import csv, numpy as np
from math import erfc, sqrt
rows=list(csv.DictReader(open('delay_residuals.csv')))
def num(x):
    try: return float(x)
    except: return None
def chi2sf(c,k):
    # survival function via regularised gamma (series) for small k
    from math import exp, lgamma, log
    a=k/2.0; x=c/2.0
    if x<=0: return 1.0
    # lower incomplete gamma by series
    s=1.0/a; term=s; n=0
    while abs(term)>1e-14*abs(s) and n<10000:
        n+=1; term*=x/(a+n); s+=term
    P=exp(-x+a*log(x)-lgamma(a))*s
    return max(0.0,1-P)
def fit_const(r,s):
    w=1/s**2; m=(w*r).sum()/w.sum(); e=1/np.sqrt(w.sum()); c=(w*(r-m)**2).sum()
    return m,e,c,len(r)-1
def fit_lin(x,r,s):
    w=1/s**2; A=np.vstack([np.ones_like(x),x]).T
    C=np.linalg.inv(A.T@(A*w[:,None])); p=C@(A.T@(w*r)); c=(w*(r-A@p)**2).sum()
    return p,np.sqrt(np.diag(C)),c,len(r)-2
def report(name,ids,lin=False):
    sel=[x for x in rows if int(x['id']) in ids]
    r=np.array([float(x['residual_as']) for x in sel]); s=np.array([float(x['sigma_resid_as']) for x in sel])
    m,e,c,d=fit_const(r,s); z2=((r/s)**2).sum()
    print(f"\n[{name}] n={len(r)} ids={sorted(ids)}")
    print(f"  residual = 0 (what a universal tau_c predicts for DIFFERENCES): chi2={z2:.1f}/{len(r)} dof, p={chi2sf(z2,len(r)):.2g}")
    print(f"  constant fit: c = {m:+.2f} +- {e:.2f} as, chi2={c:.1f}/{d}, p={chi2sf(c,d) if d>0 else float('nan'):.2g}")
    if lin:
        x=np.array([float(x['dIE_eV']) for x in sel])
        p,pe,c2,d2=fit_lin(x,r,s)
        print(f"  linear fit  : a={p[0]:+.1f}+-{pe[0]:.1f} as, b={p[1]:+.2f}+-{pe[1]:.2f} as/eV (dIE=IE1-IE2), chi2={c2:.1f}/{d2}" + (f", p={chi2sf(c2,d2):.2g}" if d2>0 else " (0 dof: exactly determined, no test)"))
        print(f"  slope significance {abs(p[1]/pe[1]):.1f} sigma; chi2 improvement over constant {c-c2:.1f} for 1 extra parameter")
    return m,e
print("Residual = measured - (calculated Wigner + continuum-continuum), all RELATIVE delays, orientation: less-bound minus more-bound.")
report("A: cross-atom, 90 eV only",{1,2},lin=True)
report("B: cross-atom, all 8 rows (rows 3-8 share measured values, NOT independent)",{1,2,3,4,5,6,7,8},lin=True)
report("B': cross-atom, independent rows only (1,2,3,4,5)",{1,2,3,4,5},lin=True)
report("C: within-atom Xe (90 eV)",{9,10,11})
report("D: within-atom Ar 3p-3s vs RPAE (sigma 50 as)",{12,13,14})
report("E: all independent rows pooled (1,2,3,4,5,9,10,11,12,13,14,15)",{1,2,3,4,5,9,10,11,12,13,14,15})
report("F: high-precision rows only (sigma<=5.5 as): 1,2,9,10,15",{1,2,9,10,15})
# sensitivity
smin=min(float(x['sigma_resid_as']) for x in rows)
print(f"\nSmallest 1-sigma residual error in the data set: {smin:.1f} as. tau_c = 0.35-0.9 as is {0.35/smin:.2f}-{0.9/smin:.2f} of that.")
print("A universal constant tau_c adds the SAME amount to every absolute delay, so it cancels in every difference listed here (expected residual contribution 0).")
