"""PHY-137 (PRELIMINARY): smeared-Newton CQ gravity vs Eot-Wash 2020 |alpha|-lambda limit. Implements eotwash-smeared-gravity-prereg-2026-12-08.md (7a417b1).
Units: micrometres. Slab anomaly a(s) normalised to the infinite-slab Newtonian force 2 pi G rho1 rho2 t1 t2."""
import numpy as np, json, sys
from scipy.integrate import quad
from scipy.special import erfc
from scipy.optimize import brentq
RAW = '/workspace/uft-work/runs/phy137/'
t1, t2 = 54.0, 99.0                                                     # CITED (Pt detector / attractor)
v = json.load(open(RAW+'fig5_vectors.json'))
P = sorted({(round(l*1e6, 4), a) for l, a in v['green'] if l*1e6 > 6.0})  # drop the top-frame corner point
lam_c = np.array([p[0] for p in P]); alim_c = np.array([p[1] for p in P])
def alim(l): return float(10**np.interp(np.log10(l), np.log10(lam_c), np.log10(alim_c), left=np.nan, right=np.nan))
# ---- kernels: g(r) with delta-potential = +G g(r)/r (removed attraction) ----
def g_gauss(r, l): return erfc(r/(2*l))
def g_lor(r, l): return np.exp(-r/l)
def g_top(r, l):
    R = np.sqrt(5)*l; x = r/R
    return 0.0 if x >= 2 else 1 - x*(6/5 - x**2/2 + 3*x**3/16 - x**5/160)
def I_num(x, g, l, rmax):
    return 2*np.pi*quad(lambda r: (r-x)*g(r, l), x, max(rmax, x+1e-9), limit=400)[0]
def I_closed(x, kind, l):
    if kind == 'gauss':
        u = x/(2*l); i2 = ((1+2*u*u)*erfc(u) - 2*u*np.exp(-u*u)/np.sqrt(np.pi))/4; return 8*np.pi*l*l*i2
    if kind == 'lor': return 2*np.pi*l*l*np.exp(-x/l)
def I_of(kind, l):
    if kind == 'top': return lambda x: I_num(x, g_top, l, 2*np.sqrt(5)*l)
    return lambda x: I_closed(x, kind, l)
def a_slab(I, s): return (I(s) - I(s+t1) - I(s+t2) + I(s+t1+t2))/(2*np.pi*t1*t2)
def aY(s, lam, alpha=1.0): return alpha*lam**2*np.exp(-s/lam)*(1-np.exp(-t1/lam))*(1-np.exp(-t2/lam))/(t1*t2)
out = {}
# ---- gates ----
out['V1'] = dict(alim_38p6=alim(38.6), lam_at_alpha1=brentq(lambda l: np.log(alim(l)), 20, 60))
out['V2'] = max(abs(I_num(x, g_lor, 30, 30*60)/I_closed(x, 'lor', 30) - 1) for x in (52, 72, 151, 205))
out['V3'] = max(abs(I_num(x, g_gauss, 30, x+60*30)/I_closed(x, 'gauss', 30) - 1) for x in (52, 72, 151, 205))
print('gates', out['V1'], 'V2', out['V2'], 'V3', out['V3'])
S = np.linspace(52, 300, 125); LAMS = np.exp(np.linspace(np.log(6.3), np.log(300), 200))
def judge(kind, l):
    I = I_of(kind, l); a = np.array([a_slab(I, s) for s in S])
    r = a[0]/a[np.argmin(abs(S-72))]
    if r <= 1: m1 = dict(call='ALLOWED', note='no decay')
    else:
        lam_eff = 20/np.log(r); alpha_eff = a[0]/aY(52, lam_eff); al = alim(lam_eff)
        m1 = dict(lam_eff=lam_eff, alpha_eff=alpha_eff, alpha_lim=al, call=('OUT-OF-CURVE' if np.isnan(al) else ('EXCLUDED' if alpha_eff > al else 'ALLOWED')))
    exc = alw = None
    for lam in LAMS:
        al = alim(lam)
        if np.isnan(al): continue
        B = aY(S, lam, al); q = a/B
        if exc is None and q.min() >= 1: exc = lam
        if alw is None and q.max() <= 1: alw = lam
    m2 = 'EXCLUDED' if exc and not alw else ('ALLOWED' if alw and not exc else ('CONFLICT' if exc and alw else 'NO-CALL'))
    return dict(m1=m1, m2=m2, m2_excl_by_lam=exc, m2_allow_by_lam=alw, a52=a[0], a_frac={int(s): a_slab(I, s) for s in (10, 20, 30, 40, 52)})
cands = [21.04, 23.12, 47.10, 51.77, 88.08]
out['cands'] = {}
for kind in ('gauss', 'lor', 'top'):
    for l in cands:
        j = judge(kind, l); out['cands'][f'{kind},{l}'] = j
        m1 = j['m1']; prim = m1['call']
        final = ('UNDECIDED' if (j['m2'] in ('EXCLUDED', 'ALLOWED') and j['m2'] != prim) else prim)
        j['final'] = final
        print(f"{kind:5s} l={l:6.2f}  M1: lam_eff={m1.get('lam_eff', np.nan):6.2f} alpha_eff={m1.get('alpha_eff', np.nan):.3g} alpha_lim={m1.get('alpha_lim', np.nan):.3g} -> {prim:9s}  M2: {j['m2']:8s}  => {final}   a(52um)={j['a52']:.3e}")
# ---- l_max scans ----
out['lmax'] = {}
for kind in ('gauss', 'lor', 'top'):
    res = {'M1': None, 'M2_allowed_up_to': None, 'M2_excluded_from': None}
    for l in np.arange(5, 121, 1.0):
        j = judge(kind, l)
        if j['m1']['call'] == 'ALLOWED': res['M1'] = l
        if j['m2'] == 'ALLOWED': res['M2_allowed_up_to'] = l
        if j['m2'] == 'EXCLUDED' and res['M2_excluded_from'] is None: res['M2_excluded_from'] = l
    out['lmax'][kind] = res; print('l_max', kind, res)
json.dump(out, open(RAW+'results.json', 'w'), indent=1, default=float)
