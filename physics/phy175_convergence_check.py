#!/usr/bin/env python3
"""PHY-175 convergence diagnostic (post-review, correction 4b). NOT a scored run.

Loads the committed solver physics/phy175_anchor.py (5cd3a61) without changing it: the definitions are
executed as-is, and the inner relaxation and outer minimiser are wrapped to record status. The original
run.log / results.json are untouched.

For every Part B lambda point (and gates G1, G3) it records, over all inner relaxations made during that solve:
  - inner converged flag (the solver's own test: |dE| < 1e-13 max(1,|E|) and max|grad| < 1e-9),
  - inner iterations, final max |grad|, damping-limit hits (mu > 1e3),
  - outer minimize_scalar success, status, nit, and distance of ln R from the bracket edges,
and at the final R: the inner status again, the continuous Euler-Lagrange residual of the f equation
(candidate-action sec. 4) away from the clipped region, and the derivative dE/dlnR by central differences
(outer stationarity). The frozen limit has no numerical solve.
"""
import math, sys, json
import numpy as np
from scipy.optimize import minimize_scalar as _ms

SRC = sys.argv[1] if len(sys.argv) > 1 else "physics/phy175_anchor.py"
code = open(SRC).read().split("out = {")[0]
code = code.replace("from scipy.optimize import minimize, minimize_scalar", "from scipy.optimize import minimize")
g = {"__name__": "phy175_defs", "sys": sys, "minimize_scalar": None}
exec(code, g)

REC = []   # per inner call
OUTER = []

def energy_at_R_diag(R, lam, kappa, r, v=1.0, f0=None):
    from scipy.linalg import solve_banded
    n = len(r) - 1
    f = np.ones(n) if f0 is None else f0.copy()
    dr = np.diff(r); rm = 0.5 * (r[1:] + r[:-1])
    w = np.empty_like(r); w[1:-1] = 0.5 * (r[2:] - r[:-2]); w[0] = 0.5 * dr[0]; w[-1] = 0.5 * dr[-1]
    q = 16 * R**2 / (r**2 + R**2)**2
    k = 4 * math.pi * rm**2 * v**2 / dr
    Ecur, grad = g["energy_f"](f, r, R, lam, v)
    mu = 0.0
    converged = False; damp_limit = 0; its = 0
    for it in range(500):
        its = it + 1
        fa = np.append(f, 1.0)
        diag = np.zeros(n + 1)
        diag[1:] += k; diag[:-1] += k
        diag += 4 * math.pi * w * r**2 * (2 * v**2 * q + lam * v**4 * (3 * fa**2 - 1.0))
        diag = diag[:-1]
        off = -k[:n - 1]
        while True:
            ab = np.zeros((3, n)); ab[0, 1:] = off; ab[1] = diag + mu * np.abs(diag).max(); ab[2, :-1] = off
            step = solve_banded((1, 1), ab, -grad)
            fn = np.clip(f + step, 0.0, 1.5)
            En, gn = g["energy_f"](fn, r, R, lam, v)
            if En <= Ecur + 1e-14 * abs(Ecur):
                mu = mu * 0.3 if mu > 1e-12 else 0.0
                break
            mu = max(mu * 10, 1e-8)
            if mu > 1e3:
                damp_limit += 1
                break
        conv = abs(Ecur - En) < 1e-13 * max(1.0, abs(Ecur)) and np.abs(gn).max() < 1e-9
        f, Ecur, grad = fn, En, gn
        if conv:
            converged = True
            break
    E = 16 * math.pi**2 * v**2 * R + 16 * math.pi**2 * kappa / R + Ecur
    REC.append({"R": R, "converged": converged, "iters": its, "maxgrad": float(np.abs(grad).max()),
                "damp_limit_hits": damp_limit, "fmin": float(f.min()), "f": f.copy(), "E": E})
    return E, f

def ms_wrap(*a, **kw):
    res = _ms(*a, **kw)
    OUTER.append({"success": bool(res.success), "status": int(res.status), "nit": int(res.nit), "x": float(res.x),
                  "message": str(res.message)})
    return res

g["energy_at_R"] = energy_at_R_diag
g["minimize_scalar"] = ms_wrap

ALPHA = g["ALPHA"]; KAPPA = 1.0 / (16 * math.pi * ALPHA)
A0 = g["A0"]; LBAR_C = g["LBAR_C"]

def el_residual(f, r, R, lam):
    """max |f'' + 2 f'/r - 32 f/(1+s^2)^2 - lam R^2 f (f^2-1)| / max(|terms|), s = r/R, interior points 2..N-3, excluding clipped f<=1e-12."""
    ff = np.append(f, 1.0)
    d1 = np.gradient(ff, r, edge_order=2); d2 = np.gradient(d1, r, edge_order=2)
    s2 = (r / R)**2
    t1 = d2; t2 = 2 * d1 / np.where(r > 0, r, 1.0); t3 = -32 * ff / (1 + s2)**2; t4 = -lam * R**2 * ff * (ff**2 - 1)
    res = t1 + t2 + t3 + t4
    scale = np.abs(t1) + np.abs(t2) + np.abs(t3) + np.abs(t4)
    idx = np.arange(len(r)); m = (idx >= 2) & (idx <= len(r) - 3) & (ff > 1e-12)
    return float(np.max(np.abs(res[m]) / np.maximum(scale[m], 1e-300)))

def dEdlnR(R, lam, kappa, r, f):
    h = 1e-4
    Ep, _ = energy_at_R_diag(R * math.exp(h), lam, kappa, r, 1.0, f)
    Em, _ = energy_at_R_diag(R * math.exp(-h), lam, kappa, r, 1.0, f)
    E0 = REC[-3]["E"]
    return (Ep - Em) / (2 * h), E0

points = [("G1", 1.0, 1.0, 1200, 4000.0), ("G3a", 1.0, KAPPA, 2400, 8000.0), ("G3b", 0.01, KAPPA, 2400, 8000.0)]
points += [(f"B lam={lam:g}", lam, KAPPA, 1200, 4000.0) for lam in (1e-2, 1e-1, 1.0, 10.0, 100.0, 1000.0)]
print("PHY-175 convergence diagnostic (post-review; not scored). Solver:", SRC)
print(f"kappa_alpha = {KAPPA:.6f}")
print("point | lam | kappa | N | E | R_code | R_pred[m] | inner calls | inner all conv | max inner iters | worst max|grad| | damp-limit hits | outer success | outer nit | outer msg | lnR to bracket edge | final inner conv | final max|grad| | EL rel residual | |dE/dlnR|/E | f_min")
summary = []
allok = True
for name, lam, kap, N, rmax in points:
    REC.clear(); OUTER.clear()
    s = g["solve"](lam, kap, N=N, rmax=rmax)
    inners = list(REC)
    r = g["grid"](N, rmax)
    Rf = s["R"]
    Ef, ff = energy_at_R_diag(Rf, lam, kap, r, 1.0, inners[-1]["f"])
    fin = REC[-1]
    dE, _ = dEdlnR(Rf, lam, kap, r, fin["f"])
    el = el_residual(fin["f"], r, Rf, lam)
    o = OUTER[-1]
    R0 = math.sqrt(kap)
    edge = min(o["x"] - (math.log(R0) - 3.0), (math.log(R0) + 3.0) - o["x"])
    allconv = all(x["converged"] for x in inners)
    worst = max(x["maxgrad"] for x in inners)
    dlim = sum(x["damp_limit_hits"] for x in inners)
    ok = allconv and fin["converged"] and o["success"] and dlim == 0 and edge > 0.1
    allok = allok and ok
    Rp = Rf * Ef * LBAR_C
    print(f"{name} | {lam:g} | {kap:.4f} | {N} | {Ef:.4f} | {Rf:.5f} | {Rp:.4e} | {len(inners)} | {allconv} | {max(x['iters'] for x in inners)} | {worst:.2e} | {dlim} | {o['success']} | {o['nit']} | {o['message']} | {edge:.3f} | {fin['converged']} | {fin['maxgrad']:.2e} | {el:.2e} | {abs(dE)/abs(Ef):.2e} | {s['fmin']:.4f} | {'CLEAN' if ok else 'NOT CLEAN'}")
    summary.append({"point": name, "clean": ok})
Rf = 32 * math.pi**2 * KAPPA
print(f"B lam=inf (frozen, analytic, no numerical solve) | E = {32*math.pi**2*math.sqrt(KAPPA):.4f} | R = {math.sqrt(KAPPA):.5f} | R E = {Rf:.4f} | R_pred = {Rf*LBAR_C:.4e} m | R_pred/a0 = {Rf*LBAR_C/A0:.6f}")
lb = 16 * math.pi**2 * KAPPA
print(f"positivity bound: E R >= 16 pi^2 kappa = {lb:.4f} -> R_phys >= {lb*LBAR_C:.4e} m = {lb*LBAR_C/A0:.6f} a0 (pi a0 = {math.pi:.6f} a0)")
print("ALL SCORED/GATE POINTS CLEAN:", allok)
