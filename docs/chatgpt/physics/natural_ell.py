"""PHY-136 (PRELIMINARY): candidate zero-parameter smearing lengths vs the CQ window. Implements natural-ell-prereg-2026-12-08.md (85fb593).
Reuses PHY-134 definitions (physics/cq_mesoscopic.py data block). Run from docs/chatgpt/."""
import numpy as np, json, sys
src = open('physics/cq_mesoscopic.py').read().split('out = {}')[0]; exec(src)
from scipy.optimize import brentq
from scipy.special import erfc
# CITED constants fetched this session (NIST CODATA; Planck 2018 abstract)
hbar, G, c = 1.054571817e-34, 6.67430e-11, 299792458.0
mp, lP, rp = 1.67262192595e-27, 1.616255e-35, 0.84075e-15
H0 = 67.4e3/3.0856775814913673e22; Om = 0.315; OL = 1-Om               # DERIVED Omega_L (flat)
uL = OL*3*H0**2*c**2/(8*np.pi*G)                                          # dark-energy density, J/m^3 (DERIVED)
DT_LVK, D2_LVK = 3.3e-67, 1.3e-66                                        # OS26 Eq 91 / table (CITED)
LH = c/H0; LdS = c/(H0*np.sqrt(OL))
cand = {
 'C1 Planck length': lP,
 'C2 nucleon Compton': hbar/(mp*c),
 'C3 proton radius': rp,
 'C4 grav. Bohr radius of nucleon': hbar**2/(G*mp**3),
 'C5 Ng foam (lP^2 L_H)^(1/3)': (lP**2*LH)**(1/3),
 'C6 CKN (lP L_H)^(1/2)': np.sqrt(lP*LH),
 'C7 dark-energy cutoff (hbar c/u_L)^(1/4)': (hbar*c/uL)**0.25,
 'C8 CQ noise = zero-point, lP/sqrt(2 pi D_T) (lower bound)': lP/np.sqrt(2*np.pi*DT_LVK),
}
variants = {'C6 with L = de Sitter radius': np.sqrt(lP*LdS), 'C6 with reduced Planck mass': np.sqrt(lP*LH)/(8*np.pi)**0.25,
            'C6 de Sitter + reduced': np.sqrt(lP*LdS)/(8*np.pi)**0.25}
lstar = brentq(lambda l: np.log10(LVK/(KP*tp*dI(l, Mp, Rp, sp)/c**3)), 2e-9, 1e-7, xtol=1e-13)
lo, hi = lstar, 1e-3
# ISL (Eot-Wash, UNVERIFIED mapping): erfc(r/2l) = exp(-r/lambda) at r = 52 um, lambda = 38.6 um
l_isl = brentq(lambda l: erfc(52e-6/(2*l)) - np.exp(-52/38.6), 1e-7, 1e-3)
def floor_all(l):
    f = {'Pedalino': KP*tp*dI(l, Mp, Rp, sp)/c**3}
    for nm in H:
        a, b, _ = roots(nm, l)
        if a is not None: f[nm] = a
    k = max(f, key=f.get); return f[k], k
# C9: smallest l where the budget can be met with D_T >= floor/4
gneed = lambda l: 4*np.pi*G*l**3*H0*uL/c**5                              # D_T giving rho_GW(1/H0) = u_L
ls = np.logspace(-9, 6, 61); c9 = []
for l in ls:
    fl, k = floor_all(l); c9.append((l, gneed(l), fl/4, k))
ok = [r for r in c9 if r[1] >= r[2]]
l_c9 = ok[0][0] if ok else None
def gam_min(l, M, R, s): return KP*dI(l, M, R, s)/(c**3*D2_LVK)
setups = {'Bose2017 (1e-14 kg, R=1um, dx=250um, t=2.5s)': (1e-14, 1e-6, 250e-6, 2.5),
          'Schut-Mazumdar2025 (1e-14 kg, R=1um, dx=1um, t=1s, gamma~1e-3 Hz)': (1e-14, 1e-6, 1e-6, 1.0),
          'Pedalino2026 (172 kDa, R=4nm, dx=133nm, t=12.3ms)': (Mp, Rp, sp, tp)}
out = dict(lstar=lstar, window=(lo, hi), l_isl_max=l_isl, uL=uL, H0=H0, LH=LH, cand={}, variants={}, C9=dict(l_min=l_c9, table=c9[::4]))
print(f"window ({lo:.3e}, {hi:.0e}] m; ISL-limited upper end (if drift smeared) ~ {l_isl:.3e} m; u_L = {uL:.3e} J/m3; c/H0 = {LH:.4e} m")
for k, v in {**cand, **variants}.items():
    st = 'IN' if lo < v <= hi else ('OUT-below' if v <= lo else 'OUT-above')
    rec = dict(l=v, status=st)
    if st == 'IN':
        fl, fb = floor_all(v); rec.update(floor=fl, floor_by=fb, margin_vs_LVK=float(np.log10(D2_LVK/fl)), isl='excluded' if v > l_isl else 'ok',
                                         c9_budget='over budget (rho_GW > u_L even at minimum D)' if gneed(v) < fl/4 else 'ok')
        rec['pred'] = {}
        for nm, (M, R, s, t) in setups.items():
            g = gam_min(v, M, R, s); rec['pred'][nm] = dict(gamma_min=g, gamma_t=g*t)
        # next-gen Pedalino-type requirement: Gamma_min*tau = 1
        req_small = np.sqrt(32*np.pi**1.5*v**5*c**3*D2_LVK/KP)                   # M*dx*sqrt(tau) for dx << l, R << l
        req_large = np.sqrt(8*np.pi**1.5*v**3*c**3*D2_LVK/KP)                    # M*sqrt(tau) for dx >> l, R << l
        rec['nextgen'] = dict(M_dx_sqrt_tau_kg_m_s05=req_small, M_sqrt_tau_kg_s05_dx_gg_l=req_large,
                              M_at_pedalino_dx_tau_Da=req_small/(sp*np.sqrt(tp))/DA, M_dx_gg_l_tau1s_kg=req_large)
    (out['cand'] if k in cand else out['variants'])[k] = rec
    print(f"{k:58s} l = {v:.3e} m  {st}" + (f"  floor {rec['floor']:.2e} ({rec['floor_by']}) margin {rec['margin_vs_LVK']:.2f}  ISL {rec['isl']}  C9 {rec['c9_budget']}" if st == 'IN' else ''))
    if st == 'IN':
        for nm, p in rec['pred'].items(): print(f"      Gamma_min {nm}: {p['gamma_min']:.3e} s^-1 (Gamma*t = {p['gamma_t']:.2e})")
        print(f"      next-gen: M*dx*sqrt(tau) >= {req_small:.3e} (dx<<l) -> at Pedalino dx,tau: M >= {rec['nextgen']['M_at_pedalino_dx_tau_Da']:.3e} Da; dx>>l, tau=1 s: M >= {req_large:.3e} kg")
print(f"C9: smallest l where rho_GW(1/H0) <= u_L is possible with D_T >= floor/4: {l_c9}")
for r in c9[::4]: print(f"   l={r[0]:.2e}  D_T needed {r[1]:.2e}  min D_T {r[2]:.2e} ({r[3]})")
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
