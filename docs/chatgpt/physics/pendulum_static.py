#!/usr/bin/env python3
"""PHY-104: constant-bias retrapping current i_r(eta) and critical damping of the sine-potential pendulum th'' + eta th' + w0^2 sin th = w0^2 i
(DERIVED numerically; same equation as pendulum_ode.py at constant bias).  Running state exists at bias i iff i > i_r (bisection from a fast initial rotation).
In RCSJ variables alpha = eta/w0 = 1/sqrt(beta_C).  Compare with CITED asymptote I_r/I_c = 4/(pi sqrt(beta_C)) (arXiv:2609.19260).
usage: pendulum_static.py  -> pendulum_static_results.txt"""
import math, os, json
import numpy as np
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get("SOL_OUT", "/workspace/uft-work/runs")
j = json.load(open(os.path.join(RUNS, "inertia_A_k0.5_T200.json"))); W0 = math.sqrt(j["Om_ud"] * j["eta"])

def runs(i, eta, w0=1.0):
    """dimensionless tau=w0 t, alpha=eta/w0; True if running state persists."""
    a = eta / w0
    f = lambda t, y: [y[1], i - a * y[1] - math.sin(y[0])]
    tend = 150 / min(a, 1) + 400
    for v0 in (4.0, 8.0):     # start rotating fast
        y = solve_ivp(f, (0, tend), [0.0, v0], rtol=1e-8, atol=1e-10, method="DOP853", t_eval=[tend - 100, tend])
        if (y.y[0][-1] - y.y[0][0]) > 100 * 0.15: return True   # mean rotation rate over the last 100 tau-units > 0.15 (still running, not trapped)
    return False

def i_r(alpha):
    lo, hi = 0.0, 1.0
    if not runs(1.0 - 1e-6, alpha): return 1.0   # hysteresis absent: running state does not exist even just below i = 1
    for _ in range(26):
        m = 0.5 * (lo + hi)
        if runs(m, alpha): hi = m
        else: lo = m
    return 0.5 * (lo + hi)

if __name__ == "__main__":
    L = [f"PHY-104 static retrapping of the sine pendulum (RCSJ), alpha = eta/w0 = 1/sqrt(beta_C), w0={W0:.4f} (PHY-87 DERIVED) -- PRELIMINARY",
         "alpha  beta_C  i_r(numeric)  4 alpha/pi (CITED asymptote)  ratio"]
    rows = []
    for a in [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0, 1.1, 1.15, 1.2, 1.25, 1.3, 1.5, 2.0]:
        r = i_r(a); rows.append((a, r)); L.append(f"{a:5.2f} {1/a**2:8.2f} {r:8.4f}  {4*a/math.pi:8.4f}  {r/(4*a/math.pi):6.3f}"); print(L[-1], flush=True)
    # critical alpha: smallest alpha at which i_r = 1 (bisect)
    lo, hi = 0.9, 1.6
    for _ in range(14):
        m = 0.5 * (lo + hi)
        if i_r(m) >= 1.0 - 1e-4 and not runs(1.0 - 1e-3, m): hi = m
        else: lo = m
    ac = 0.5 * (lo + hi)
    L.append(f"critical alpha_c (running state vanishes below i=1): {ac:.3f}  -> beta_C,c = {1/ac**2:.3f}; eta_c = alpha_c*w0 = {ac*W0:.3f}  (DERIVED, sine potential, tolerance ~1e-3 in bias)")
    print(L[-1]); json.dump(rows, open(os.path.join(HERE, "pendulum_static_rows.json"), "w"))
    open(os.path.join(HERE, "pendulum_static_results.txt"), "w").write("\n".join(L) + "\n")
