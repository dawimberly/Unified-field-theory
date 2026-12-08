"""PHY-134 (PRELIMINARY). Implements cq-gravity-mesoscopic-data-prereg-2026-12-08.md (commit 7cb16ec). Run from docs/chatgpt/."""
import numpy as np, json
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
G, c, hbar, DA = 6.674e-11, 2.998e8, 1.0546e-34, 1.66054e-27
KP = (25/9)*(4*np.pi*G)**2; LVK = 1.3e-66
def F(x):
    x = np.asarray(x, float); out = np.empty_like(x); sm = x < 1e-2
    out[sm] = 1 - x[sm]**2/10; xx = x[~sm]; out[~sm] = 3*(np.sin(xx)-xx*np.cos(xx))/xx**3; return out
def _int(R, l, p, N=400_000):
    """ integral_0^inf k^p F(kR)^2 exp(-k^2 l^2) dk, numeric to k0=min(200/R,9/l) + asymptotic tail (F^2 -> 9/(2 (kR)^4))"""
    k0 = 200/R; kmax = min(k0, 9/l); k = np.linspace(0, kmax, N+1)
    f = k**p*F(k*R)**2*np.exp(-(k*l)**2); val = np.trapezoid(f, k)
    if kmax >= k0:
        if p == 4: tail = 9/(2*R**4)*np.sqrt(np.pi)/(2*l)*erfc(k0*l)
        else: tail = quad(lambda q: q**p*9/(2*(q*R)**4)*np.exp(-(q*l)**2), k0, min(1e3*k0, 40/l), limit=400)[0]
        val += tail
    return val
def J2(R, l): return _int(R, l, 4)/(6*np.pi**2)
def invr(R, l): return (2/np.pi)*_int(R, l, 0)
def dI(l, M, R, s, N=4_000_000):
    kmax = min(9/l, 400/R); k = np.linspace(0, kmax, N)[1:]
    w = k**2*F(k*R)**2*np.exp(-(k*l)**2)*(1-np.sinc(k*s/np.pi)); return M**2/(2*np.pi**2)*np.trapezoid(w, k)
# ---- data ----
Mp, Rp, sp, tp = 172e3*DA, 4e-9, 133e-9, 2*0.983/160
twopi = 2*np.pi
M_nano = 2.8e-18
H = {  # name: (M, R, Edot_meas_plus1sigma, Edot_meas_minus1sigma, atomic mass u)
 'Delic2020': (M_nano, 71.5e-9, hbar*twopi*305e3*twopi*(20.6+2.3)*1e3, hbar*twopi*305e3*twopi*(20.6-2.3)*1e3, 20),
 'Magrini2021': (M_nano, 71.5e-9, hbar*twopi*104e3*twopi*(19.7+1.5)*1e3, hbar*twopi*104e3*twopi*(19.7-1.5)*1e3, 20),
 'Tebbenjohanns2021': (1e-18, 50e-9, hbar*twopi*77.6e3*twopi*(5.5+0.3)*1e3, hbar*twopi*77.6e3*twopi*(5.5-0.3)*1e3, 20),
 'Hofer2023': (5.6e-9, 50e-6, (5e-18)**2/(4*5.6e-9), (5e-19)**2/(4*5.6e-9), 190),
 'LPF': (1.928, 28.5e-3, 1.928/2*(3.0e-30/2), 1.928/2*(3.0e-30/2), 195),
}
def AB(name, l, smeared=True):
    M, R = H[name][0], H[name][1]
    ir = invr(R, l) if smeared else 6/(5*R)
    return M*c**3*ir/(48*np.pi), hbar**2*(KP/c**3)*M*J2(R, l)/2
def roots(name, l, which=2, smeared=True, Nfac=1.0):
    A, B = AB(name, l, smeared); B *= Nfac; Em = H[name][which]
    disc = Em**2-4*A*B
    if disc < 0: return None, None, 2*np.sqrt(A*B)
    r = np.sqrt(disc); return 2*B/(Em+r), (Em+r)/(2*A), 2*np.sqrt(A*B)   # numerically stable roots
def Nfac(name): M = H[name][0] if name != 'Pedalino' else Mp; u = H[name][4] if name != 'Pedalino' else 23; return (M/(u*DA))**(2/3)
def pedalino_floor(l, Nf=1.0): return KP*tp*dI(l, Mp, Rp, sp)/c**3*Nf
out = {}
# ---- gates ----
lstar = brentq(lambda l: np.log10(LVK/pedalino_floor(l)), 2e-9, 1e-7, xtol=1e-13); out['G1'] = dict(lstar_nm=lstar*1e9, ok=abs(lstar*1e9-10.64)/10.64 < 0.01)
A_, _ = AB('LPF', 1e-9); Dlpf = H['LPF'][2]/A_; out['G2'] = dict(D_LPF=Dlpf, ref=1.0e-55, ratio=Dlpf/1.0e-55)
g3 = {}
for nm, l in (('Magrini2021', 1e-7), ('Hofer2023', 1e-5)):
    M, R = H[nm][0], H[nm][1]; s = 1e-3*min(l, R); num = dI(l, M, R, s, N=4_000_000); ana = M**2*s**2/2*J2(R, l)
    g3[f'{nm}@{l:.0e}'] = dict(dI_small_s=num, J2_form=ana, ratio=num/ana)
out['G3'] = g3
g4 = {}
for R, l in ((1e-6, 1e-9), (1e-6, 1e-12), (1e-9, 1e-6), (4e-9, 1e-5)):
    g4[f'R={R},l={l}'] = dict(invr=invr(R, l), pred_R_gg_l=6/(5*R), pred_R_ll_l=1/(np.sqrt(np.pi)*l), J2=J2(R, l), J2_Rggl=3*np.sqrt(np.pi)/(8*np.pi**2*R**4*l), J2_Rlll=1/(16*np.pi**1.5*l**5))
out['G4'] = g4
# ---- scan ----
ls = np.unique(np.r_[np.logspace(-15, -3, 49), lstar]); res = []
def evaluate(l, smeared=True, which=2, use_N=False, ceilLVK=True):
    floors = {}; ceils = {}; empty = []
    floors['Pedalino'] = pedalino_floor(l, Nfac('Pedalino') if use_N else 1.0)
    for nm in H:
        lo, hi, hmin = roots(nm, l, which, smeared, Nfac(nm) if use_N else 1.0)
        if lo is None: empty.append(nm); continue
        floors[nm] = lo; ceils[nm] = hi
    if ceilLVK: ceils['LVK'] = LVK
    fb = max(floors, key=floors.get) if floors else None; cb = min(ceils, key=ceils.get)
    allowed = (not empty) and floors[fb] <= ceils[cb]
    return dict(l=l, floors=floors, ceils=ceils, empty=empty, floor=floors[fb] if fb else 0, fbind=fb, ceil=ceils[cb], cbind=cb, allowed=bool(allowed))
variants = {'G': dict(), 'M': dict(ceilLVK=False), 'G_unsmeared': dict(smeared=False), 'G_N23': dict(use_N=True), 'G_minus1sigma': dict(which=3), 'B2': dict(ceilLVK=False)}
scans = {}
for v, kw in variants.items():
    scans[v] = [evaluate(l, **kw) for l in ls]
out['scans'] = scans
def window(v):
    ab = [r for r in scans[v] if r['l'] > lstar*1.0001]; al = [r['l'] for r in ab if r['allowed']]
    allall = [r['l'] for r in scans[v] if r['allowed']]
    return dict(n_above=len(ab), n_allowed_above=len(al), allowed_above_range=(min(al), max(al)) if al else None, allowed_all_range=(min(allall), max(allall)) if allall else None,
                ruled_out_all_above=len(al) == 0)
out['windows'] = {v: window(v) for v in scans}
# min margin above ell*: log10(ceil/floor)
out['margin_above'] = {v: [(r['l'], float(np.log10(r['ceil']/r['floor'])), r['fbind'], r['cbind']) for r in scans[v] if r['l'] > lstar*1.0001][::6] for v in ('G', 'M')}
# D-independent heating floor test: 2 sqrt(AB) vs Emeas at selected l
hm = {}
for nm in H:
    hm[nm] = [(l, 2*np.sqrt(np.prod(AB(nm, l)))/H[nm][2]) for l in (1e-9, 1e-8, 1e-7, 1e-6, 1e-5)]
out['Hmin_over_Emeas'] = hm
# PHY-133 micron numbers
M1, R1 = 1e-14, 1e-6; mic = {}
for l in (1e-9, 1e-7):
    dd = dI(l, M1, R1, 250e-6); mic[f'l={l:.0e}'] = {k: KP*dd/(c**3*Dv) for k, Dv in (('D=LVK 1.3e-66', LVK), ('D=LPF 1.0e-55', 1.0e-55))}
    # tightest mesoscopic heating ceiling at this l (no LVK)
    dm = min(r['ceil'] for r in scans['M'] if abs(r['l']-(l if l in ls else lstar)) < 1e-30) if l in ls else None
out['micron'] = mic
out['micron_Dmeso_min_ceiling_at_l'] = {f'{l:.0e}': evaluate(l, ceilLVK=False)['ceil'] for l in (1e-9, 1e-7)}
# ---- plot ----
fig, ax = plt.subplots(figsize=(9.5, 6)); r0 = scans['G']
ax.loglog(ls, [r['floors']['Pedalino'] for r in r0], 'r-', lw=2, label='floor: Pedalino coherence')
col = dict(zip(H, ['tab:blue', 'tab:orange', 'tab:green', 'tab:purple', 'tab:brown']))
for nm in H:
    fl = [r['floors'].get(nm, np.nan) for r in r0]; ce = [r['ceils'].get(nm, np.nan) for r in r0]
    ax.loglog(ls, fl, color=col[nm], ls='--', label=f'floor: {nm} (D0 heating)'); ax.loglog(ls, ce, color=col[nm], ls=':', label=f'ceiling: {nm} (D2 heating)')
ax.axhline(LVK, color='k', lw=2, label='ceiling: LVK 1.3e-66 (variant G)')
ax.axvline(lstar, color='gray', ls='--'); ax.set_ylim(1e-80, 1e-30); ax.set_xlabel('ℓ [m]'); ax.set_ylabel('bound on D2 (dimensionless)')
ax.set_title('PHY-134 PRELIMINARY: floors (dashed/red) vs ceilings (dotted/black)'); ax.legend(fontsize=6, ncol=2); fig.tight_layout(); fig.savefig('physics/cq_mesoscopic_2026-12-08.png', dpi=130)
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)): return float(o)
    if isinstance(o, (np.bool_, bool)): return bool(o)
    if isinstance(o, np.integer): return int(o)
    return o
json.dump(clean(out), open('/workspace/uft-work/runs/phy134/results.json', 'w'), indent=1)
print(json.dumps(clean({k: v for k, v in out.items() if k != 'scans'}), indent=1))
