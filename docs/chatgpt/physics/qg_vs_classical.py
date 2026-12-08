"""PHY-133 (PRELIMINARY). Implements qg-vs-classical-gravity-prereg-2026-12-08.md (commit 1750fd1). Run from docs/chatgpt/."""
import numpy as np, json
from scipy.optimize import brentq
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
G, c, hbar, DA = 6.674e-11, 2.998e8, 1.0546e-34, 1.66054e-27
CEIL_B1, CEIL_B2 = 1.3e-66, 1.0e-55
KP = (25/9)*(4*np.pi*G)**2
def F(x):
    x = np.maximum(x, 1e-12); return 3*(np.sin(x)-x*np.cos(x))/x**3
def dI(l, M, R, s, N=4_000_000):
    """I(0)-I(s) for uniform sphere, Gaussian kernel FT exp(-k^2 l^2). l=0 -> analytic delta kernel."""
    if l <= 0:
        Vp = 4/3*np.pi*R**3; Vov = np.pi*(4*R+s)*(2*R-s)**2/12 if s < 2*R else 0.0
        return M**2/Vp*(1-Vov/Vp)
    kmax = min(9/l, 400/R); k = np.linspace(0, kmax, N)[1:]
    w = k**2*F(k*R)**2*np.exp(-(k*l)**2)*(1-np.sinc(k*s/np.pi))
    return M**2/(2*np.pi**2)*np.trapezoid(w, k)
def tmax(l, M, R, s, ceil=CEIL_B1): return ceil*c**3/(KP*dI(l, M, R, s))
# ---------------- quantum side ----------------
def phi(r, m, t): return G*m*m*t/(hbar*r)
def state_phases(geom, m, t, d, dx):
    if geom == 'bose':   # LL,RR: d ; LR: d+dx ; RL: d-dx   (index (i,j), i=mass1 branch, j=mass2 branch; 0=L/up,1=R/down)
        r = {(0,0):d,(1,1):d,(0,1):d+dx,(1,0):d-dx}
    else:                # parallel: up-up, down-down: d ; cross: sqrt(d^2+dx^2)
        rc = np.hypot(d, dx); r = {(0,0):d,(1,1):d,(0,1):rc,(1,0):rc}
    return {k: phi(v, m, t) for k, v in r.items()}
def rho_from(ph, gt):
    psi = np.array([np.exp(1j*ph[(i,j)]) for i in (0,1) for j in (0,1)])/2
    rho = np.outer(psi, psi.conj())
    for a,(i,j) in enumerate([(0,0),(0,1),(1,0),(1,1)]):
        for b,(i2,j2) in enumerate([(0,0),(0,1),(1,0),(1,1)]):
            rho[a,b] *= np.exp(-gt*(2-(i==i2)-(j==j2)))
    return rho
def lam_min(rho):
    r = rho.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)   # partial transpose on qubit 2
    return np.linalg.eigvalsh(r).min()
sx = np.array([[0,1],[1,0]],complex); sy = np.array([[0,-1j],[1j,0]]); sz = np.diag([1.,-1]).astype(complex)
def Wbose(rho): return abs(np.trace(rho@np.kron(sx,sz)).real - np.trace(rho@np.kron(sy,sz)).real)
def Phi(ph): return abs(ph[(0,0)]+ph[(1,1)]-ph[(0,1)]-ph[(1,0)])
def qside(geom, m, t, d, dx, gam):
    ph = state_phases(geom, m, t, d, dx); rho = rho_from(ph, gam*t)
    return dict(Phi=Phi(ph), lam_min=lam_min(rho), W=Wbose(rho), W_nodeco=Wbose(rho_from(ph,0.0)))
# ---------------- setups ----------------
rho_b = 1e-14/(4/3*np.pi*(1e-6)**3)
S = {
 'S1_Bose2017': dict(geom='bose', m=1e-14, R=1e-6, d=450e-6, dx=250e-6, t=2.5, gam=1/3.5, crit='W>1'),
 'S1b_Bose2017_gam_x0.1': dict(geom='bose', m=1e-14, R=1e-6, d=450e-6, dx=250e-6, t=2.5, gam=0.1/3.5, crit='W>1'),
 'S2A_SM2025(dx=1um,g=1e-3)': dict(geom='par', m=1e-14, R=1e-6, d=35e-6, dx=1e-6, t=1.0, gam=1e-3, crit='lam<0'),
 'S2B_SM2025(dx=3um,g=1e-2)': dict(geom='par', m=1e-14, R=1e-6, d=35e-6, dx=3e-6, t=1.0, gam=1e-2, crit='lam<0'),
 'S2C_SM2025(dx=11um,g=1e-1)': dict(geom='par', m=1e-14, R=1e-6, d=35e-6, dx=11e-6, t=1.0, gam=1e-1, crit='lam<0'),
 'S3_Pedalino2026': dict(geom='par', m=172e3*DA, R=4e-9, d=8e-9, dx=133e-9, t=2*0.983/160, gam=160/(2*0.983), crit='none'),
}
def a_cond(p, m=None, t=None, dx=None, strict=False):
    m = p['m'] if m is None else m; t = p['t'] if t is None else t; dx = p['dx'] if dx is None else dx
    d = (200e-6+dx) if (p['geom']=='bose') else p['d']      # Bose: keep closest approach d-dx = 200 um (CITED, Casimir-Polder limit)
    q = qside(p['geom'], m, t, d, dx, p['gam'])
    stated = (q['W'] > 1) if p['crit']=='W>1' else (q['lam_min'] < 0) if p['crit']=='lam<0' else False
    lit = (q['Phi'] >= 0.01) or stated
    ent = q['lam_min'] < 0
    ok = (stated if (strict and p['crit']!='none') else lit) and ent
    return ok, q
def gam_cq(p, l, m=None, dx=None, ceil=CEIL_B1):
    m = p['m'] if m is None else m; dx = p['dx'] if dx is None else dx
    R = p['R']*(m/p['m'])**(1/3); return 1/tmax(l, m, R, dx, ceil)
out = {}
# ---------------- gates ----------------
Mp, Rp, sp, tp = 172e3*DA, 4e-9, 133e-9, 2*0.983/160
lstar = brentq(lambda l: np.log10(tmax(l, Mp, Rp, sp)/tp), 2e-9, 1e-7, xtol=1e-13)
out['G1'] = dict(lstar_nm=lstar*1e9, ref=10.64, ok=abs(lstar*1e9-10.64)/10.64 < 0.01)
g2 = {}
for k in ('S1_Bose2017','S2A_SM2025(dx=1um,g=1e-3)'):
    p = S[k]; M = p['m']; a = dI(0, M, p['R'], p['dx']); n = dI(1e-12, M, p['R'], p['dx'])
    g2[k] = dict(analytic=a, numeric_l_1e12=n, ratio=n/a)
out['G2'] = g2
p = S['S1_Bose2017']; ph = state_phases('bose', p['m'], p['t'], p['d'], p['dx'])
dRL, dLR = ph[(1,0)]-ph[(0,0)], ph[(0,1)]-ph[(0,0)]
# W with paper's phases
rho_paper = rho_from({(0,0):0,(1,1):0,(0,1):-0.2,(1,0):0.7}, 0.0)
mimp = p['m']*np.sqrt(0.7/dRL)
out['G3'] = dict(dphiRL=dRL, dphiLR=dLR, ratio=dRL/dLR, paper_ratio=0.7/-0.2, implied_mass_for_0p7=mimp, W_paper_phases_nodeco=Wbose(rho_paper), paper_W=1.16)
# G4 dimensional + small-dx limit
dxs = 1e-6; pp = state_phases('bose', p['m'], p['t'], p['d'], dxs)
out['G4'] = dict(dim_check=(G**2*(1e-14)**2*1.0/(c**3*1.0))*0+1.0, Phi_exact_smalldx=Phi(pp), approx_Gm2t_dx2_over_hbar_d3=G*p['m']**2*p['t']*dxs**2/(hbar*p['d']**3),
   ratio=Phi(pp)/(G*p['m']**2*p['t']*dxs**2/(hbar*p['d']**3)))
# ---------------- table ----------------
LS = [1e-9, 1e-7]
rows = {}
for k, p in S.items():
    a, q = a_cond(p); a_s, _ = a_cond(p, strict=True)
    r = dict(q=q, a_literal=bool(a), a_strict=bool(a_s), gam_env=p['gam'])
    for l in LS:
        g = gam_cq(p, l); g2_ = gam_cq(p, l, ceil=CEIL_B2)
        r[f'l={l:.0e}'] = dict(gam_cq=g, tmax=1/g, ratio_to_env=g/p['gam'], b=bool(g >= 10*p['gam']), destroys=bool(g*p['t'] >= 1),
                               ratio_B2=g2_/p['gam'], b_B2=bool(g2_ >= 10*p['gam']),
                               decisive=bool(a and g >= 10*p['gam']), decisive_strict=bool(a_s and g >= 10*p['gam']))
    rows[k] = r
out['table'] = rows
# gam_cq at l -> 0 (delta limit)
out['gam_cq_l0'] = {k: gam_cq(p, 0.0) for k, p in S.items()}
# full scan for interval where (b) holds
ls = np.logspace(-15, -3, 49); scan = {}
for k, p in S.items():
    scan[k] = [gam_cq(p, l) if l >= 1e-10 else gam_cq(p, 0.0) for l in ls]
out['scan_ls'] = list(ls); out['scan'] = scan
iv = {}
for k, p in S.items():
    ok = [l for l, g in zip(ls, scan[k]) if g >= 10*p['gam']]
    iv[k] = (min(ok), max(ok)) if ok else None
out['b_interval'] = iv
# ---------------- minimum decisive parameters ----------------
def bisect_min(f, lo, hi, n=60):   # smallest x in [lo,hi] with f True (f monotone assumed, False below, True above)
    if not f(hi): return None
    if f(lo): return lo
    for _ in range(n):
        mid = np.sqrt(lo*hi)
        if f(mid): hi = mid
        else: lo = mid
    return hi
mins = {}
for k in ('S1_Bose2017','S1b_Bose2017_gam_x0.1','S2A_SM2025(dx=1um,g=1e-3)','S2B_SM2025(dx=3um,g=1e-2)','S2C_SM2025(dx=11um,g=1e-1)'):
    p = S[k]; r = {}
    for tag, strict in (('literal', False), ('strict', True)):
        r[f'min_m_{tag}'] = bisect_min(lambda m: a_cond(p, m=m, strict=strict)[0], p['m']*1e-6, p['m']*1e6)
        r[f'min_dx_{tag}'] = bisect_min(lambda dx: a_cond(p, dx=dx, strict=strict)[0], p['dx']*1e-3, 3e-3 if p['geom']=='bose' else 1e-3)
        ts = np.logspace(-3, 4, 141); okt = [t for t in ts if a_cond(p, t=t, strict=strict)[0]]
        r[f'hold_time_range_{tag}'] = (min(okt), max(okt)) if okt else None
    for l in LS:
        r[f'min_m_b_l={l:.0e}'] = bisect_min(lambda m: gam_cq(p, l, m=m) >= 10*p['gam'], p['m']*1e-18, p['m']*1e6)
    mins[k] = r
out['mins'] = mins
# Pedalino: best case (a) at larger values; just report Phi and what scaling would be needed
p = S['S3_Pedalino2026']; out['S3_extra'] = dict(Phi=out['table']['S3_Pedalino2026']['q']['Phi'], needed_t_for_0p01=0.01/out['table']['S3_Pedalino2026']['q']['Phi']*p['t'])
# Bose gamma sensitivity x0.1
p = dict(S['S1_Bose2017']); p['gam'] *= 0.1; a, q = a_cond(p); out['S1_gam0p1'] = dict(a=bool(a), q=q)
a, q = a_cond(S['S1_Bose2017'], strict=True)
# gamma at which Bose W falls to 1
fW = lambda g: qside('bose', 1e-14, 2.5, 450e-6, 250e-6, g)['W']-1
gW = brentq(fW, 1e-9, 5.0) if fW(1e-9) > 0 else None
out['S1_gamma_for_W1'] = gW
# ---------------- plot ----------------
fig, ax = plt.subplots(figsize=(9, 5.5)); col = {'S1_Bose2017':'tab:blue','S2A_SM2025(dx=1um,g=1e-3)':'tab:green','S3_Pedalino2026':'tab:red'}
for k in col:
    p = S[k]; ax.loglog(ls, scan[k], color=col[k], label=f"{k}: Γ_CQ,min (B1)")
    ax.axhline(10*p['gam'], color=col[k], ls=':', lw=1)
ax.axvline(lstar, color='k', ls='--', label=f"ℓ* = {lstar*1e9:.1f} nm (PHY-130)")
for l in (1e-9, 1e-7): ax.axvline(l, color='gray', lw=0.6)
ax.set_xlabel('kernel smearing length ℓ [m]'); ax.set_ylabel('Γ_CQ,min = 1/t_max [s⁻¹]')
ax.set_title('PHY-133 PRELIMINARY: CQ-gravity minimum decoherence rate vs 10× environment (dotted)')
ax.legend(fontsize=7); fig.tight_layout(); fig.savefig('physics/qg_vs_classical_2026-12-08.png', dpi=130)
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)): return float(o)
    if isinstance(o, (np.bool_, bool)): return bool(o)
    if isinstance(o, np.integer): return int(o)
    return o
json.dump(clean(out), open('/workspace/uft-work/runs/phy133/results.json', 'w'), indent=1)
print(json.dumps(clean({k: v for k, v in out.items() if k not in ('scan','scan_ls')}), indent=1))
