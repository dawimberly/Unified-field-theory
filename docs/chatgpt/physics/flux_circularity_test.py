#!/usr/bin/env python3
"""Weak points 1 and 2 of the v5.6 audit (2026-12-01), numpy only.

WP1  lost flux: does multiplying absolute photoabsorption by |H_mp|^2 respect the
     Thomas-Reiche-Kuhn (TRK) sum rule and Kramers-Kronig (KK)?  How much oscillator
     strength goes missing, where can it go, and would measured f1 see it?
WP2  circular reference data: recompute every bound with its actual comparison.

Data: data/ffast_Si_Ar.csv (NIST FFAST, Chantler, SRD 66 v2.2; sqlite sha256 in the md).
Constants are CODATA values typed here (hbar, r_e, k_B, hc); everything else is derived.
Labels in output: DERIVED / ASSUMED / CITED.
"""
import os, sys
import numpy as np

HBAR = 6.582119569e-16      # eV s (CODATA 2018, exact-derived)
R_E = 2.8179403262e-15      # m    (CODATA 2018)
K_B = 1.380649e-23          # J/K  (exact)
HC = 12398.419843320026     # eV Angstrom (exact-derived)

FAIL = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + (('  [' + info + ']') if info else ''))
    if not ok: FAIL.append(name)

here = os.path.dirname(os.path.abspath(__file__))
raw = np.loadtxt(os.path.join(here, 'data', 'ffast_Si_Ar.csv'), delimiter=',', comments='#')
def table(Z):
    a = raw[raw[:, 0] == Z][:, 1:]
    a = a[np.argsort(a[:, 0], kind='stable')]
    return a[:, 0] * 1e3, a[:, 1], a[:, 2], a[:, 3], a[:, 6]   # E(eV), f1, f2, mu_pe, mu_K

# CITED binding energies, X-ray Data Booklet Table 1-1 (xdb.lbl.gov), fetched 2026-12-01
EB = {14: dict(K=1839.0, L1=149.7, L2=99.82, L3=99.42),
      18: dict(K=3205.9, L1=326.3, L2=250.6, L3=248.4)}

def fine(E, y, edges, n=300000):
    """Power-law interpolation on a log grid; absorption edges treated as steps."""
    g = np.geomspace(E[0], E[-1], n)
    i = np.clip(np.searchsorted(E, g) - 1, 0, len(E) - 2)
    e0, e1, y0, y1 = E[i], E[i + 1], y[i], y[i + 1]
    pos = (y0 > 0) & (y1 > 0)
    k = np.where(pos, np.log(np.where(pos, y1, 1) / np.where(pos, y0, 1)) / np.log(e1 / e0), 0)
    out = np.where(pos, y0 * (g / e0) ** k, y0 + (y1 - y0) * (g - e0) / (e1 - e0))
    for eb in edges:
        j = np.searchsorted(E, eb)
        m = (g > E[j - 1]) & (g < E[j]); lo = g < eb
        kL = np.log(y[j - 1] / y[j - 2]) / np.log(E[j - 1] / E[j - 2])
        kR = np.log(y[j + 1] / y[j]) / np.log(E[j + 1] / E[j])
        out[m & lo] = y[j - 1] * (g[m & lo] / E[j - 1]) ** kL
        out[m & ~lo] = y[j] * (g[m & ~lo] / E[j]) ** kR
    return g, out

def pv_kk(g, f2, e):
    """(2/pi) PV int eps f2(eps)/(eps^2 - e^2) d eps  (so f1(e) = f1(inf) - this)."""
    fe = np.interp(e, g, f2)
    den = g ** 2 - e ** 2
    integ = (g * f2 - e * fe) / np.where(den == 0, 1, den)
    integ[den == 0] = 0
    s = np.trapezoid(integ, g)
    a, b = g[0], g[-1]
    s += fe * 0.5 * (np.log(abs((b - e) / (b + e))) - np.log(abs((a - e) / (a + e))))
    return 2 / np.pi * s

def strength(g, f2):          # TRK oscillator strength (2/pi) int f2/eps d eps
    return 2 / np.pi * np.trapezoid(f2 / g, g)

def H2(Ekin, tau):
    x = np.clip(Ekin, 0, None) * tau / HBAR
    return 1 / (1 + x ** 2)

def tau_bound(eps, E):        # DERIVED: 1-|H|^2 = eps at E
    return HBAR * np.sqrt(eps / (1 - eps)) / E

print('=== Setup ===')
data = {}
for Z in (14, 18):
    E, f1, f2, pe, muK = table(Z)
    eb = EB[Z]
    fK = np.where(pe > 0, f2 * muK / np.where(pe > 0, pe, 1), 0)
    edges = sorted(e for e in (eb['K'], eb['L3'], eb['L1']) if E[2] < e < E[-1])
    g, F2 = fine(E, f2, edges)
    FK = np.where(g >= eb['K'], np.interp(np.log(g), np.log(E), fK), 0)
    FK = np.minimum(FK, F2)
    data[Z] = dict(E=E, f1=f1, f2=f2, g=g, F2=F2, FK=FK, Fr=F2 - FK, eb=eb)
    print(f'Z={Z}: {len(E)} FFAST rows, {E[0]:.3g}-{E[-1]:.4g} eV')

print('\n=== F1  KK machinery reproduces FFAST f1 (DERIVED vs CITED table) ===')
d = data[14]
b5 = -pv_kk(d['g'], d['F2'], 5000.)
t5 = np.interp(np.log(5000.), np.log(d['E']), d['f1'])
worst = 0
for Ep in (8048., 17480., 22163., 100000.):
    kk = -pv_kk(d['g'], d['F2'], Ep) - b5
    tab = np.interp(np.log(Ep), np.log(d['E']), d['f1']) - t5
    worst = max(worst, abs(kk - tab))
    print(f'  Si f1({Ep/1e3:.3f} keV)-f1(5 keV): KK {kk:+.4f}  FFAST {tab:+.4f}')
check('F1 KK of FFAST f2 reproduces FFAST f1 differences to < 0.002 e', worst < 2e-3, f'max dev {worst:.1e} e')

print('\n=== F2  TRK bookkeeping of FFAST f2 (DERIVED) ===')
for Z in (14, 18):
    d = data[Z]
    Ntot = strength(d['g'], d['F2']); NK = strength(d['g'], d['FK'])
    m = d['g'] >= 100
    print(f'  Z={Z}: (2/pi)int f2/E over table = {Ntot:.2f} (Z={Z}); K shell {NK:.3f}; E>100 eV {strength(d["g"][m], d["F2"][m]):.2f}')
    d['NK'] = NK
check('F2 tabulated strength does not exceed Z (low-energy remainder sits below the FFAST range/accuracy)',
      all(strength(data[Z]['g'], data[Z]['F2']) < Z for Z in (14, 18)))

def missing(Z, tau):
    d = data[Z]; g = d['g']; eb = d['eb']
    eL = eb['L3']   # ASSUMED: all non-K strength released with E_kin = E - E_L3 (overstates L1 by <=50 eV)
    S = d['FK'] * (1 - H2(g - eb['K'], tau)) + d['Fr'] * (1 - H2(g - eL, tau))
    return S

TAUS = [('0.35 as', 0.35e-18), ('0.90 as', 0.90e-18), ('113 zs', 113e-21), ('69 zs', 69e-21),
        ('48 zs', 48e-21), ('47 zs', 47e-21), ('21 zs', 21e-21)]
print('\n=== F3  Missing oscillator strength dN if sigma -> |H|^2 sigma with no compensation (DERIVED) ===')
dN = {}
for Z in (14, 18):
    for lab, t in TAUS:
        S = missing(Z, t); dN[(Z, lab)] = strength(data[Z]['g'], S)
    print(f'  Z={Z}: ' + ', '.join(f'{lab}: {dN[(Z, lab)]:.3f}' for lab, _ in TAUS))
check('F3a uncompensated |H|^2 violates TRK: dN(Si, 48 zs) > 0', dN[(14, '48 zs')] > 0, f'{dN[(14,"48 zs")]:.3f} e/atom')
check('F3b motivating range removes a large part of the K+L strength: dN(Si,0.35 as) > 0.5', dN[(14, '0.35 as')] > 0.5,
      f'{dN[(14,"0.35 as")]:.2f}, {dN[(14,"0.90 as")]:.2f} e/atom; K shell alone {data[14]["NK"]:.2f}')

print('\n=== F4  Uncompensated case: f1(0) = dN != 0 -> optical refractivity of Ar (DERIVED vs CITED) ===')
# Borzsonyi et al. 2008 (Appl. Opt. 47, 4856) via refractiveindex.info database file, 273 K, 1000 mbar
lam = 0.8  # um
n2m1 = 20332.29e-8 * lam**2 / (lam**2 - 206.12e-6) + 34458.31e-8 * lam**2 / (lam**2 - 8.066e-3)
nm1 = np.sqrt(1 + n2m1) - 1
Nden = 1e5 / (K_B * 273.0)
shift_per_e = R_E * (lam * 1e-6) ** 2 * Nden / (2 * np.pi)
ratio = shift_per_e * dN[(18, '113 zs')] / nm1
print(f'  Ar n-1 (800 nm, 273 K, 1 bar) = {nm1:.4e} (CITED formula); extra -delta per missing electron = {shift_per_e:.3e}')
print(f'  dN(Ar,113 zs) = {dN[(18,"113 zs")]:.3f} -> refractivity change = {ratio*100:.0f}% of the measured n-1')
check('F4 uncompensated suppression at the gas bound would change Ar optical n-1 by > 100% -> TRK compensation is mandatory',
      ratio > 1, f'{ratio:.1f}x')

print('\n=== F5  Compensated case: dN re-deposited elsewhere; Si f1 at Mo and Ag K-alpha-bar (DERIVED, conditional) ===')
# CITED wavelengths 0.7093 and 0.5594 Angstrom (Deutsch & Hart f' list, Aust. J. Phys. 41, 423 (1988), search excerpt)
d = data[14]; g = d['g']; EMO, EAG = HC / 0.7093, HC / 0.5594
def df1(tau, Ep, eps0=20.):
    S = missing(14, tau); g0 = strength(g, S)
    # removing S changes f1 by +pv_kk(S); adding g0 at eps0 adds g0*eps0^2/(Ep^2-eps0^2)
    return pv_kk(g, S, Ep) + g0 * eps0 ** 2 / (Ep ** 2 - eps0 ** 2)
TOL = 0.005  # ASSUMED: 2.5x the +-2 me accuracy of Deutsch & Hart 1984; ~5% of f' (Wang & Chia 1988: 3-5%)
for lab, t in TAUS:
    print(f'  {lab:>8}: df1(Mo) sink 20 eV {df1(t,EMO):+.4f}, 1.85 keV {df1(t,EMO,1850.):+.4f}, 100 keV {df1(t,EMO,1e5):+.4f};'
          f'  df1(Ag) sink 20 eV {df1(t,EAG):+.4f} e')
mot = min(abs(df1(t, EMO, s0)) for t in (0.35e-18, 0.9e-18) for s0 in (20., 1850., 1e5))
check('F5a motivating range shifts Si f1(Mo Ka) by > 10x the tolerance for every sink tried', mot > 10 * TOL, f'min |df1| = {mot:.3f} e')
scan = np.geomspace(10e-21, 1e-18, 60)
blind = [t for t in scan if max(abs(df1(t, EMO)), abs(df1(t, EAG))) < TOL]
iv, cur = [], []
for t in scan:
    if t in blind: cur.append(t)
    elif cur: iv.append((cur[0], cur[-1])); cur = []
if cur: iv.append((cur[0], cur[-1]))
print('  scan 10 zs-1 as; both probes below tolerance (low-energy sink) at: ' + ', '.join(f'{a*1e21:.0f}-{b*1e21:.0f} zs' for a, b in iv))
check('F5b honest negative: df1 changes sign; the two-probe f1 test is blind in part of 30-60 zs, so it does not improve the 48 zs bound',
      any(30e-21 < t < 60e-21 for t in blind))
above = [t for t in scan if t > 55e-21]
check('F5c conditional cross-check: for 55 zs < tau < 1 as at least one probe exceeds the tolerance (low-energy sink)',
      all(max(abs(df1(t, EMO)), abs(df1(t, EAG))) > TOL for t in above))

print('\n=== F6  Can TRK compensation hide where data are poor? (DERIVED vs CITED FFAST Table 2) ===')
# FFAST Table 2: f2 uncertainty below 200 eV 50-100% (gases) / 100-200% (solids)
for Z in (14, 18):
    m = data[Z]['g'] < 200
    s200 = strength(data[Z]['g'][m], data[Z]['F2'][m])
    print(f'  Z={Z}: tabulated strength below 200 eV {s200:.2f} e (+ unresolved remainder {Z - strength(data[Z]["g"], data[Z]["F2"]):.2f}); '
          f'dN at the bound: {dN[(Z, "48 zs" if Z == 14 else "113 zs")]:.3f}')
check('F6 dN at the bounds is < 50% of the poorly known (<200 eV) strength: TRK can be met without touching the test energies',
      dN[(14, '48 zs')] < 0.5 * strength(data[14]['g'][data[14]['g'] < 200], data[14]['F2'][data[14]['g'] < 200]))

print('\n=== F7  Shell-weighted suppression at the Si attenuation bound (DERIVED) ===')
d = data[14]; e5 = 5000.
fK5 = np.interp(e5, d['g'], d['FK']); f25 = np.interp(e5, d['g'], d['F2'])
def supp(t):
    return (fK5 * (1 - H2(e5 - 1839., t)) + (f25 - fK5) * (1 - H2(e5 - 99.42, t))) / f25
print(f'  K fraction of photoabsorption at 5 keV = {fK5/f25:.3f}; suppression at 47.8 zs, K-only E: 5.0%; shell-weighted: {100*supp(47.8e-21):.2f}%')
check('F7 using K-shell E_kin only is conservative', supp(47.8e-21) >= 0.05)

print('\n=== F8  Bounds re-derived with the actual comparison (DERIVED from ASSUMED tolerances) ===')
rows = [('Si attenuation XERT vs ab initio (XCOM/FFAST), 5 keV, 5%', 0.05, 3161., 47.8),
        ('Si attenuation, 5 keV, 10%', 0.10, 3161., 69.4),
        ('Si attenuation, 20 keV, 5%', 0.05, 20000. - 1839., 8.3),
        ('Si attenuation, 20 keV, 10%', 0.10, 20000. - 1839., 12.1),
        ('Ar gas monitor vs radiometer, 4.4 keV, 4% (diversion branch)', 0.04, 4400. - 3205.9, 113),
        ('  6%', 0.06, 1194.1, 139), ('  8%', 0.08, 1194.1, 163),
        ('Si W constancy 50-1500 eV (Scholze), 1.5 keV, 1% (diversion, relative)', 0.01, 1500. - 99.42, 47.2),
        ('  same at the quoted 0.03/3.66 = 0.82%', 0.03 / 3.66, 1500. - 99.42, 42.7),
        ('Si photodiode 5 keV, PTB service <1% (no comparison) -> DROPPED', 0.01, 3161., 20.9)]
ok = True
for lab, eps, E, ref in rows:
    t = tau_bound(eps, E) * 1e21
    print(f'  {lab}: E={E:.0f} eV -> {t:.1f} zs')
    ok &= abs(t - ref) / ref < 0.01
check('F8 bounds reproduce (to 1%) the values quoted in the draft', ok)
x100 = 1 - H2(100., 163e-21)   # E_kin <= photon energy 100 eV; largest gas bound
check('F8b XGMD VUV calibration (<=100 eV) is unaffected at every gas bound (1-|H|^2 < 1e-3)', x100 < 1e-3, f'{x100:.1e}')

print('\n=== F9  Mixture of suppression (fraction 1-f of the lost flux) and diversion (fraction f) (DERIVED) ===')
# Si attenuation (XERT vs ab initio) sees only the suppressed part: d_A = (1-f) L_A.
# Gas monitor vs radiometer, Henke sigma taken as MEASURED on the real gas (conservative): sigma_meas = sigma0 (1-(1-f)L_G),
# ions ~ sigma0 (1-L_G)  ->  d_G = 1 - (1-L_G)/(1-(1-f)L_G) = f L_G / (1-(1-f) L_G)   (>= f L_G; f L_G is the small-x form)
def Lf(E, t): return 1 - H2(E, t)
def mix_ok(t, eA, EA, eG, EG, exact=True):
    LA, LG = Lf(EA, t), Lf(EG, t)
    f = max(0.0, 1 - eA / LA)
    dG = f * LG / (1 - (1 - f) * LG) if exact else f * LG
    return dG <= eG, f
def mix_bound(eA, EA, eG, EG, exact=True):
    lo, hi = 1e-22, 1e-17
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if mix_ok(mid, eA, EA, eG, EG, exact)[0]: lo = mid
        else: hi = mid
    return lo, mix_ok(lo, eA, EA, eG, EG, exact)[1]
def closed(eA, EA, eG, EG):   # small-x-free closed form for the f*L_G (linear) gas response
    return HBAR * np.sqrt((eA / EA**2 + eG / EG**2) / (1 - eA - eG))
EA, EG = 3161., 4400. - 3205.9
for eA, eG in ((0.05, 0.04), (0.10, 0.04), (0.05, 0.06), (0.05, 0.08), (0.10, 0.08)):
    tl, fl = mix_bound(eA, EA, eG, EG, exact=False); te, fe = mix_bound(eA, EA, eG, EG, exact=True)
    print(f'  eps_A={eA:.0%}, eps_G={eG:.0%}: worst mixture tau < {te*1e21:.1f} zs at f = {fe:.2f} (exact gas response); '
          f'linear response {tl*1e21:.1f} zs at f = {fl:.2f}; closed form {closed(eA,EA,eG,EG)*1e21:.1f} zs')
    if (eA, eG) == (0.05, 0.04): T54, F54, T54l = te, fe, tl
check('F9a linear-response mixture bound equals the closed form hbar*sqrt((eA/EA^2+eG/EG^2)/(1-eA-eG))',
      abs(T54l / closed(0.05, EA, 0.04, EG) - 1) < 1e-6, f'{T54l*1e21:.2f} zs')
check('F9b worst mixture (5%/4%) is weaker than either pure bound: 113 zs < tau_mix < 130 zs, worst f in 0.75-0.9',
      112.5e-21 < T54 < 130e-21 and 0.75 < F54 < 0.9, f'{T54*1e21:.1f} zs at f = {F54:.2f}')
# brute-force over f to confirm the worst case is the boundary solution
fs = np.linspace(0, 1, 20001)
def allowed(t):
    LA, LG = Lf(EA, t), Lf(EG, t)
    return np.any(((1 - fs) * LA <= 0.05) & (fs * LG / (1 - (1 - fs) * LG) <= 0.04))
check('F9c brute-force scan over f agrees (allowed just below, excluded just above the bound)',
      allowed(T54 * 0.999) and not allowed(T54 * 1.001))
# if the Henke 4.4 keV value were ab initio, the gas test sees the whole loss L_G for every f -> 112.5 zs for any mixture
check('F9d if Henke(4.4 keV) is theory-based, the gas test alone bounds every mixture at 112.5 zs',
      abs(tau_bound(0.04, EG) * 1e21 - 112.5) < 0.1)
tS, fS = mix_bound(0.05, EA, 0.01, 1401., exact=True)
print(f'  conditional variant with the Scholze W test (1%, E = 1401 eV) in place of the gas: {tS*1e21:.1f} zs at f = {fS:.2f}')

print('\n=== F10  The minimum-phase kernel can only remove strength (TRK as a second argument) (DERIVED) ===')
Eg = np.geomspace(1, 1e6, 2000)
mx = max(np.max(H2(Eg, t)) for _, t in TAUS)
check('F10a |H_mp|^2 = 1/(1+x^2) <= 1 at every energy and tau: the kernel adds no oscillator strength anywhere', mx <= 1.0)
for lab, t in (('48 zs', 48e-21), ('113 zs', 113e-21), ('0.35 as', 0.35e-18)):
    print(f'  x^2 at 200 eV, tau = {lab}: {(200*t/HBAR)**2:.2e}')
check('F10b dN > 0 for every tau > 0: the compensation the sum rule needs must come from outside the kernel',
      all(dN[(Z, lab)] > 0 for Z in (14, 18) for lab, _ in TAUS))
x113 = (100 * 113e-21 / HBAR) ** 2 / (1 + (100 * 113e-21 / HBAR) ** 2)
check('F10c (review reproduction) 1-|H|^2 at 100 eV and 113 zs = 2.9e-4', abs(x113 - 2.95e-4) < 0.1e-4, f'{x113:.2e}')

print('\nALL PASS' if not FAIL else f'\n{len(FAIL)} FAIL: ' + '; '.join(FAIL))
sys.exit(1 if FAIL else 0)
