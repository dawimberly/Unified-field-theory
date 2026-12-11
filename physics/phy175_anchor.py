#!/usr/bin/env python3
"""PHY-175 parameter anchor test (PRELIMINARY). Prereg: docs/chatgpt/anchor-test-prereg/prereg-2026-12-10.md (52df20b).

Part A: structural count for Candidate 0 (v, lambda, kappa) vs repo-linked measured non-gravity numbers.
Part B: kappa from alpha (PHY-91 I1-I2), v from m_e (I4), knot radius R_pred = (R*E)_code * lambdabar_C
        over the preregistered lambda grid, vs electron radius bound 2e-20 m.
Restricted family as candidate-action.md sec. 4: fixed degree-1 Hopf n-profile (scale R), rho = v f(r) relaxed.
No tuning: the grid, gates and pass rule are fixed in the prereg.
"""
import json, math, sys, time
import numpy as np
from scipy.optimize import minimize, minimize_scalar

t0 = time.time()
# ---- CITED inputs (NIST CODATA 2022 allascii, fetched 2026-12-10 23:00 CT; raw copy in runs/anchor-test) ----
ALPHA = 7.2973525643e-3
ME_MEV = 0.51099895069
HBARC_MEV_FM = 197.3269804
LBAR_C = 3.8615926744e-13   # m
A0 = 5.29177210544e-11      # m
R_BOUND = 2e-20             # m, LEP contact interaction via Gabrielse group page (CITED)
R_BOUND_G2 = 1e-18          # m, UNVERIFIED (search snippet only), information only
REPO_E_RELAXED = 251.23527833   # PHY-170, v=lambda=kappa=1 (REPO)

def grid(N, rmax, c=0.02):
    t = np.linspace(0.0, math.log(rmax / c + 1.0), N)
    return c * (np.exp(t) - 1.0)

def energy_f(f_int, r, R, lam, v=1.0):
    """f-dependent part of E (excluding analytic 16 pi^2 v^2 R and quartic). f(rmax)=1 fixed."""
    f = np.append(f_int, 1.0)
    dr = np.diff(r)
    rm = 0.5 * (r[1:] + r[:-1])
    df = np.diff(f) / dr
    kin = 4 * math.pi * np.sum(rm**2 * 0.5 * v**2 * df**2 * dr)
    w = np.empty_like(r); w[1:-1] = 0.5 * (r[2:] - r[:-2]); w[0] = 0.5 * dr[0]; w[-1] = 0.5 * dr[-1]
    q = 16 * R**2 / (r**2 + R**2)**2
    dens = v**2 * q * (f**2 - 1.0) + 0.25 * lam * v**4 * (f**2 - 1.0)**2
    pot = 4 * math.pi * np.sum(w * r**2 * dens)
    # gradient
    g = np.zeros_like(f)
    coef = 4 * math.pi * rm**2 * v**2 * df   # d kin / d df * ... (dr cancels)
    g[1:] += coef; g[:-1] -= coef
    g += 4 * math.pi * w * r**2 * (2 * v**2 * q * f + lam * v**4 * (f**2 - 1.0) * f)
    return kin + pot, g[:-1]

def energy_at_R(R, lam, kappa, r, v=1.0, f0=None):
    """Damped Newton on the discretised energy (tridiagonal Hessian). Replaces v1 L-BFGS-B (did not converge, G1)."""
    from scipy.linalg import solve_banded
    n = len(r) - 1
    f = np.ones(n) if f0 is None else f0.copy()
    dr = np.diff(r); rm = 0.5 * (r[1:] + r[:-1])
    w = np.empty_like(r); w[1:-1] = 0.5 * (r[2:] - r[:-2]); w[0] = 0.5 * dr[0]; w[-1] = 0.5 * dr[-1]
    q = 16 * R**2 / (r**2 + R**2)**2
    k = 4 * math.pi * rm**2 * v**2 / dr          # stiffness of each interval
    Ecur, g = energy_f(f, r, R, lam, v)
    mu = 0.0
    for it in range(500):
        fa = np.append(f, 1.0)
        diag = np.zeros(n + 1)
        diag[1:] += k; diag[:-1] += k
        diag += 4 * math.pi * w * r**2 * (2 * v**2 * q + lam * v**4 * (3 * fa**2 - 1.0))
        diag = diag[:-1]
        off = -k[:n - 1]
        while True:
            ab = np.zeros((3, n)); ab[0, 1:] = off; ab[1] = diag + mu * np.abs(diag).max() ; ab[2, :-1] = off
            step = solve_banded((1, 1), ab, -g)
            fn = np.clip(f + step, 0.0, 1.5)
            En, gn = energy_f(fn, r, R, lam, v)
            if En <= Ecur + 1e-14 * abs(Ecur):
                mu = mu * 0.3 if mu > 1e-12 else 0.0
                break
            mu = max(mu * 10, 1e-8)
            if mu > 1e3:
                break
        conv = abs(Ecur - En) < 1e-13 * max(1.0, abs(Ecur)) and np.abs(gn).max() < 1e-9
        f, Ecur, g = fn, En, gn
        if conv:
            break
    E = 16 * math.pi**2 * v**2 * R + 16 * math.pi**2 * kappa / R + Ecur
    return E, f

def solve(lam, kappa, N=1200, rmax=4000.0, v=1.0):
    r = grid(N, rmax)
    if lam == math.inf:
        R = math.sqrt(kappa) / v
        return {"E": 32 * math.pi**2 * v * math.sqrt(kappa), "R": R, "fmin": 1.0}
    cache = {}
    def obj(lnR):
        E, f = energy_at_R(math.exp(lnR), lam, kappa, r, v, cache.get("f"))
        cache["f"] = f
        return E
    R0 = math.sqrt(kappa) / v
    sol = minimize_scalar(obj, bounds=(math.log(R0) - 3.0, math.log(R0) + 3.0), method="bounded",
                          options={"xatol": 1e-6})
    R = math.exp(sol.x)
    E, f = energy_at_R(R, lam, kappa, r, v, cache.get("f"))
    return {"E": E, "R": R, "fmin": float(f.min())}

out = {"inputs": {"alpha": ALPHA, "me_MeV": ME_MEV, "lbarC_m": LBAR_C, "a0_m": A0, "R_bound_m": R_BOUND}}
print("PHY-175 anchor test (PRELIMINARY)")

# ---- Gates ----
g1 = solve(1.0, 1.0)
g1_rel = g1["E"] / REPO_E_RELAXED - 1
g2 = solve(1e6, 1.0)
g2_E = g2["E"] / (32 * math.pi**2) - 1; g2_R = g2["R"] - 1
print(f"G1 lambda=kappa=1 relaxed E = {g1['E']:.4f} (repo 251.2353) rel diff {g1_rel:+.2e} -> {'PASS' if abs(g1_rel) < 5e-3 else 'FAIL'}")
print(f"G2 lambda=1e6: E/32pi^2 - 1 = {g2_E:+.2e}, R - 1 = {g2_R:+.2e} -> {'PASS' if abs(g2_E) < 1e-2 and abs(g2_R) < 1e-2 else 'FAIL'}")
gates_ok = abs(g1_rel) < 5e-3 and abs(g2_E) < 1e-2 and abs(g2_R) < 1e-2

# ---- Part A ----
KAPPA = 1.0 / (16 * math.pi * ALPHA)           # O1, DERIVED given I1-I2
print(f"\nPart A: kappa_alpha = 1/(16 pi alpha) = {KAPPA:.6f}  (PHY-91 g = {KAPPA/2:.4f})")
# scaling check: explicit v = 2 vs 2 * (v = 1)
sv1 = solve(1.0, KAPPA, v=1.0); sv2 = solve(1.0, KAPPA, v=2.0)
print(f"scaling: E(v=2)/E(v=1) = {sv2['E']/sv1['E']:.6f} (expect 2), R(v=2)/R(v=1) = {sv2['R']/sv1['R']:.6f} (expect 0.5)")
# Jacobian of (O1 = 1/(16 pi kappa), O2 = v G(lam, kappa)) wrt (v, lam, kappa) at lam = 1
h = 1e-3
G = sv1["E"]
dG_dlam = (solve(1.0 + h, KAPPA)["E"] - solve(1.0 - h, KAPPA)["E"]) / (2 * h)
dG_dk = (solve(1.0, KAPPA * (1 + h))["E"] - solve(1.0, KAPPA * (1 - h))["E"]) / (2 * h * KAPPA)
J = np.array([[0.0, 0.0, -1.0 / (16 * math.pi * KAPPA**2)], [G, dG_dlam, dG_dk]])
sv = np.linalg.svd(J, compute_uv=False)
rank = int(np.sum(sv > 1e-10 * sv[0]))
null = np.linalg.svd(J)[2][-1]
print(f"Jacobian rank = {rank} of 3 unknowns; singular values {sv}; null direction (dv, dlam, dkappa) = {null}")
nEq, nUnk = 2, 3
partA = "PASS" if nEq >= nUnk + 1 else "STRUCTURAL OBSTRUCTION"
print(f"equations {nEq}, unknowns {nUnk} -> Part A: {partA}")

# ---- Part B ----
lams = [1e-2, 1e-1, 1.0, 10.0, 100.0, 1000.0, math.inf]
rows = []
print("\nPart B: lambda | E_code | R_code | (R E)_code | v [MeV] | R_pred [m] | R_pred/a0 | f_min | m_sigma [MeV]")
for lam in lams:
    s = solve(lam, KAPPA)
    RE = s["R"] * s["E"]
    vMeV = ME_MEV / s["E"]
    Rp = RE * LBAR_C
    msig = math.sqrt(2 * lam) * vMeV if lam != math.inf else math.inf
    rows.append({"lambda": lam if lam != math.inf else "inf", "E_code": s["E"], "R_code": s["R"], "RE": RE,
                 "v_MeV": vMeV, "R_pred_m": Rp, "R_over_a0": Rp / A0, "f_min": s["fmin"], "m_sigma_MeV": msig})
    print(f"{lam:>8} | {s['E']:.4f} | {s['R']:.5f} | {RE:.4f} | {vMeV:.6e} | {Rp:.4e} | {Rp/A0:.4f} | {s['fmin']:.4f} | {msig:.4e}")
frozen_RE = 32 * math.pi**2 * KAPPA
print(f"frozen analytic (R E) = 32 pi^2 kappa = {frozen_RE:.4f} -> R = 2 pi a0 exactly: {frozen_RE*LBAR_C/A0:.6f} / (2 pi) = {frozen_RE*LBAR_C/A0/(2*math.pi):.6f}")
Rmin = min(rw["R_pred_m"] for rw in rows)
# G3: grid doubling at lambda = 1 and lambda = 0.01
g3 = []
for lam in (1.0, 1e-2):
    a = solve(lam, KAPPA); b = solve(lam, KAPPA, N=2400, rmax=8000.0)
    g3.append(abs(b["R"] * b["E"] / (a["R"] * a["E"]) - 1))
print(f"G3 grid/box doubling change in (R E): {g3} -> {'PASS' if max(g3) < 1e-2 else 'FAIL'}")
gates_ok = gates_ok and max(g3) < 1e-2
partB = "PASS" if Rmin <= R_BOUND else "FAIL"
print(f"\nmin R_pred = {Rmin:.4e} m vs bound {R_BOUND:.0e} m: ratio {Rmin/R_BOUND:.3e} (log10 {math.log10(Rmin/R_BOUND):.2f}); vs UNVERIFIED g-2 1e-18 m: ratio {Rmin/R_BOUND_G2:.3e}")
print(f"Part B: {partB} (gates {'all PASS' if gates_ok else 'NOT all passed -> result not scored'})")
out.update({"kappa_alpha": KAPPA, "gates": {"G1_rel": g1_rel, "G2_E": g2_E, "G2_R": g2_R, "G3": g3, "ok": gates_ok},
            "partA": {"rank": rank, "null": null.tolist(), "verdict": partA, "scaling_E_ratio": sv2['E']/sv1['E']},
            "partB": {"rows": rows, "Rmin_m": Rmin, "verdict": partB}, "runtime_s": time.time() - t0})
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "phy175_results.json", "w"), indent=1, default=str)
print(f"runtime {time.time()-t0:.1f} s")
