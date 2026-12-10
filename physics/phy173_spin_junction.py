#!/usr/bin/env python3
"""PHY-173 (PRELIMINARY): does spin alone sort the forces at one RS2 warped junction?
T_p(m) for p=1 (spin-1, weight a^1) and p=3 (spin-2, weight a^3) in the RS2 background a(z)=1/(k|z|+1), k=1.
Prereg: docs/chatgpt/spin-junction-prereg/prereg-2026-12-10.md (commit 288831d). Rule and grid fixed there.
Schrodinger form: -psi'' + V_p psi = m^2 psi, V_p = p(p+2)/(4 x^2) - p delta(z), x=|z|+1.
Usage: python3 phy173_spin_junction.py OUTDIR
"""
import sys, json, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import hankel1

OUT = sys.argv[1] if len(sys.argv) > 1 else "/workspace/uft-work/runs/phy173"
PASS_T1 = 0.1
PASS_T3 = math.exp(-5)

def nu(p): return (p + 1) / 2

def g_exact(x, m, p):
    """outgoing normalized solution g ~ e^{imx}: g = sqrt(pi m/2) sqrt(x) H1_nu(m x) e^{-i(-nu pi/2 - pi/4)}; returns g, dg/dx"""
    n = nu(p); w = m * x
    ph = np.exp(-1j * (-n * np.pi / 2 - np.pi / 4))
    c = math.sqrt(math.pi * m / 2) * ph
    H = hankel1(n, w); Hm = hankel1(n - 1, w)
    g = c * math.sqrt(x) * H
    dH = Hm - (n / w) * H
    dg = c * (H / (2 * math.sqrt(x)) + math.sqrt(x) * m * dH)
    return g, dg

def rhs_psi(x, y, m, p):
    return [y[1], (p * (p + 2) / (4 * x * x) - m * m) * y[0]]

def ode_g0(m, p, X, rtol):
    """integrate psi from x=X (exact outgoing start) down to x=1; returns g(1), g'(1)"""
    g, dg = g_exact(X, m, p)
    sol = solve_ivp(rhs_psi, [X, 1.0], [g, dg], args=(m, p), method="DOP853", rtol=rtol, atol=1e-13)
    return sol.y[0, -1], sol.y[1, -1]

def T_from_g0(g0, dg0, p):
    """matching at z=0: psi(z>0)=g(x), psi(z<0)=B conj(g)(x)+A g(x), x=-z+1; jump psi'(0+)-psi'(0-) = -p psi(0)"""
    # psi'(0+) = dg0 (d/dz = d/dx). psi'(0-) = -B conj(dg0) - A dg0 = dg0 + p g0
    M = np.array([[np.conj(g0), g0], [-np.conj(dg0), -dg0]], dtype=complex)
    rhs = np.array([g0, dg0 + p * g0], dtype=complex)
    B, A = np.linalg.solve(M, rhs)
    flux = abs(abs(B) ** 2 - abs(A) ** 2 - 1) / abs(B) ** 2   # relative flux defect (first run used the absolute defect: gate-implementation bug, see results)
    return 1.0 / abs(B) ** 2, flux

def T_psi(m, p, X, rtol):
    g0, dg0 = ode_g0(m, p, X, rtol)
    return T_from_g0(g0, dg0, p)

def T_exact(m, p):
    g0, dg0 = g_exact(1.0, m, p)
    return T_from_g0(g0, dg0, p)[0]

def T_fform(m, p, X, rtol):
    """independent route: integrate f (weight a^p, f and f' continuous at z=0) across the brane to z=-X, then decompose"""
    def rhs_f(z, y):
        a_ratio = -np.sign(z) / (abs(z) + 1)   # a'/a
        return [y[1], -p * a_ratio * y[1] - m * m * y[0]]
    g, dg = g_exact(X, m, p)           # psi, psi' at z=+X (x=X)
    ap = X ** (-p / 2)                 # a^{p/2}
    f = g / ap
    arat = -1 / X
    # psi' = a^{p/2}(f' + (p/2)(a'/a) f)  =>  f' = psi'/a^{p/2} - (p/2) arat f
    fp = dg / ap - (p / 2) * arat * f
    s1 = solve_ivp(rhs_f, [X, 0.0], [f, fp], method="DOP853", rtol=rtol, atol=1e-13)
    s2 = solve_ivp(rhs_f, [0.0, -X], s1.y[:, -1], method="DOP853", rtol=rtol, atol=1e-13)
    fL, fpL = s2.y[0, -1], s2.y[1, -1]
    psiL = ap * fL
    arat_L = +1 / X                    # a'/a at z=-X (sgn=-1)
    dpsiL = ap * (fpL + (p / 2) * arat_L * fL)
    # psi(z<0) = B conj(g)(x)+A g(x), d/dz = -d/dx
    M = np.array([[np.conj(g), g], [-np.conj(dg), -dg]], dtype=complex)
    B, A = np.linalg.solve(M, np.array([psiL, dpsiL], dtype=complex))
    return 1.0 / abs(B) ** 2

def scan(npd, Xfac, rtol):
    ms = 10 ** np.linspace(-3, 1, int(4 * npd) + 1)
    rows = []
    for m in ms:
        X = Xfac * (50.0 / m + 10.0)
        t1, f1 = T_psi(m, 1, X, rtol); t3, f3 = T_psi(m, 3, X, rtol)
        rows.append((m, t1, t3, f1, f3))
    return np.array(rows)

def verdict(rows):
    ok = (rows[:, 1] >= PASS_T1) & (rows[:, 2] <= PASS_T3)
    return ok

if __name__ == "__main__":
    base = scan(30, 1.0, 1e-8)
    fine = scan(60, 2.0, 1e-9)
    # validation gates on the base grid
    exact1 = np.array([T_exact(m, 1) for m in base[:, 0]]); exact3 = np.array([T_exact(m, 3) for m in base[:, 0]])
    err1 = np.max(np.abs(base[:, 1] / exact1 - 1)); err3 = np.max(np.abs(base[:, 2] / exact3 - 1))
    # f-form direct route on every 4th point (cost)
    sub = base[::4]
    ef1 = max(abs(T_fform(m, 1, 50.0 / m + 10, 1e-9) / t - 1) for m, t in zip(sub[:, 0], sub[:, 1]))
    ef3 = max(abs(T_fform(m, 3, 50.0 / m + 10, 1e-9) / t - 1) for m, t in zip(sub[:, 0], sub[:, 2]))
    flux = float(max(base[:, 3].max(), base[:, 4].max()))
    ok_b = verdict(base); ok_f = verdict(fine)
    # fine grid contains base points at even indices
    fine_at_base = fine[::2]
    rel = float(max(np.max(np.abs(fine_at_base[:, 1] / base[:, 1] - 1)), np.max(np.abs(fine_at_base[:, 2] / base[:, 2] - 1))))
    witness = base[ok_b]
    print("m/k          T1(spin-1)   T3(spin-2)   both?")
    for r, o in zip(base[::6], ok_b[::6]):
        print(f"{r[0]:.4e}  {r[1]:.6e}  {r[2]:.6e}  {bool(o)}")
    print(f"\nVALIDATION: max rel err ODE vs exact Bessel: T1 {err1:.2e}, T3 {err3:.2e}; f-form vs psi-form: T1 {ef1:.2e}, T3 {ef3:.2e}; flux defect max {flux:.2e}")
    print(f"ROBUSTNESS: max rel change base->refined (2x grid, 2x X, 10x tol) {rel:.2e}")
    print(f"PASS points base {int(ok_b.sum())}/{len(base)}, refined {int(ok_f.sum())}/{len(fine)}")
    gates = (err1 < 0.01 and err3 < 0.01 and ef1 < 0.01 and ef3 < 0.01 and flux < 1e-6)
    verdict_pass = bool(ok_b.any() and ok_f.any() and rel < 0.01 and gates)
    # secondary
    lo = (base[:, 0] >= 1e-3) & (base[:, 0] <= 1e-1)
    s, c0 = np.polyfit(np.log(base[lo, 0]), np.log(base[lo, 2]), 1)
    res = np.log(base[lo, 2]) - (s * np.log(base[lo, 0]) + c0)
    r2 = 1 - np.sum(res ** 2) / np.sum((np.log(base[lo, 2]) - np.log(base[lo, 2]).mean()) ** 2)
    s1_, c1_ = np.polyfit(np.log(base[lo, 0]), np.log(base[lo, 1]), 1)
    out = {"gates_ok": gates, "verdict_pass": verdict_pass,
           "window_mk": [float(witness[:, 0].min()), float(witness[:, 0].max())] if len(witness) else None,
           "powerlaw_T3_slope": float(s), "powerlaw_T3_R2": float(r2), "T1_loglog_slope_lowm": float(s1_),
           "err_exact": [float(err1), float(err3)], "err_fform": [float(ef1), float(ef3)], "flux": flux, "robust_rel": rel,
           "max_T1": float(base[:, 1].max()),
           "base": base.tolist()}
    if len(witness):
        mid = witness[len(witness) // 2]; out["witness_mid"] = [float(x) for x in mid[:3]]
        best = witness[np.argmax(witness[:, 1] / np.maximum(witness[:, 2], 1e-300))]; out["witness_best_ratio"] = [float(x) for x in best[:3]]
    json.dump(out, open(f"{OUT}/phy173_results.json", "w"))
    print(f"\nT3 power-law fit on m/k in [1e-3,1e-1]: slope {s:.3f}, R^2 {r2:.5f};  T1 log-log slope there {s1_:.3f}")
    if len(witness):
        print(f"window with both conditions: m/k in [{witness[:,0].min():.3e}, {witness[:,0].max():.3e}], n={len(witness)}; mid point m/k={out['witness_mid'][0]:.3e}: T1={out['witness_mid'][1]:.4f}, T3={out['witness_mid'][2]:.3e}")
    print(f"max T1 on grid {base[:,1].max():.4f}; T1 at m/k=1e-3: {base[0,1]:.4e}; T3 at 1e-3: {base[0,2]:.3e}")
    print("GATES OK" if gates else "GATES FAILED", "| VERDICT:", "PASS" if verdict_pass else "FAIL")
