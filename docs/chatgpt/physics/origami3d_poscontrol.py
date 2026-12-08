"""PHY-127 positive control PC(R): Cartesian product of a box-kernel Z^2 torus (1024^2, Chebyshev radius R) and a 64^2 square torus.
Exact lazy-walk return probability via factorisation; frozen v2 readout. Usage: python origami3d_poscontrol.py out.json"""
import sys, json, math
import numpy as np
from scipy.stats import binom
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import spectral_dim_pipeline as sd

LA, LB, TMAX = 1024, 64, 3000

def r_nonlazy(lam, w, nmax):
    r = np.empty(nmax + 1); x = np.ones_like(lam)
    for n in range(nmax + 1):
        r[n] = float((w * x).sum()); x = x * lam
    return r

def control(R):
    degA = (2 * R + 1) ** 2 - 1; degB = 4; D = degA + degB
    k = 2 * math.pi * np.arange(LA // 2 + 1) / LA; wk = np.full(len(k), 2.0); wk[0] = 1; wk[-1] = 1; wk /= LA   # half-spectrum weights (sum 1)
    Dk = 1 + 2 * sum(np.cos(m * k) for m in range(1, R + 1))
    lamA = (np.outer(Dk, Dk) - 1) / degA; wA = np.outer(wk, wk)
    rA = r_nonlazy(lamA, wA, TMAX)
    kb = 2 * math.pi * np.arange(LB) / LB; lamB = (np.cos(kb)[:, None] + np.cos(kb)[None, :]) / 2; wB = np.full(lamB.shape, 1.0 / LB**2)
    rB = r_nonlazy(lamB, wB, TMAX)
    alpha = degA / D; n = np.arange(TMAX + 1)
    Mk = binom.pmf(n[None, :], n[:, None], alpha)           # Mk[n,k]
    idx = n[:, None] - n[None, :]; RB = np.where(idx >= 0, rB[np.clip(idx, 0, None)], 0.0)
    S = (Mk * rA[None, :] * RB).sum(1)                       # S[n]
    Bt = binom.pmf(n[None, :], n[:, None], 0.5)              # Bt[t,n]
    P = Bt @ S; N = float(LA * LA * LB * LB)
    Pt = P - 1.0 / N; Pt[0] = 1 - 1.0 / N
    tsat = TMAX
    for t in range(1, TMAX + 1):
        if P[t] <= 2.0 / N: tsat = t; break
    thi = 0.25 * tsat; Lt = list(range(math.ceil(thi / 3.2), math.floor(thi) + 1))
    c = sd.curve(Pt, True); small = sd.window_stats(c, sd.SMALL); large = sd.window_stats(c, Lt) if Lt and Lt[0] >= 8 else None
    ok_s = small is not None and 1.6 <= small[0] <= 2.2 and small[1] <= 0.3
    ok_l = large is not None and 3.7 <= large[0] <= 4.3 and large[1] <= 0.3
    cv = {t: (None if np.isnan(c[t]) else round(c[t], 3)) for t in sorted(c) if t <= 1000 and (t <= 12 or t % 10 == 0 or t in (2,3,4,5,6,7))}
    return dict(R=R, degA=degA, D=D, N=N, tsat=tsat, Lwin=[Lt[0], Lt[-1]], small=small, large=large, small_ok=bool(ok_s), large_ok=bool(ok_l), pass_=bool(ok_s and ok_l), P_check=dict(P1=float(P[1]), P2=float(P[2]), P1000=float(P[1000])), curve=cv)

if __name__ == "__main__" and sys.argv[1] != "diag":
    res = []
    for R in (3, 5, 8, 12):
        r = control(R); res.append(r)
        print('R', R, 'degA', r['degA'], 'tsat', r['tsat'], 'Lwin', r['Lwin'], 'small', r['small'], 'large', r['large'], 'pass', r['pass_'], 'P', r['P_check'], flush=True)
    json.dump(res, open(sys.argv[1], 'w'))

def diag_nonlazy(R):
    """POST-HOC DIAGNOSTIC (reported only, cannot create a pass): same product graph, non-lazy walk, even t, v2 windows."""
    degA = (2 * R + 1) ** 2 - 1; D = degA + 4; alpha = degA / D
    k = 2 * math.pi * np.arange(LA // 2 + 1) / LA; wk = np.full(len(k), 2.0); wk[0] = 1; wk[-1] = 1; wk /= LA
    Dk = 1 + 2 * sum(np.cos(m * k) for m in range(1, R + 1)); rA = r_nonlazy((np.outer(Dk, Dk) - 1) / degA, np.outer(wk, wk), TMAX)
    kb = 2 * math.pi * np.arange(LB) / LB; rB = r_nonlazy((np.cos(kb)[:, None] + np.cos(kb)[None, :]) / 2, np.full((LB, LB), 1.0 / LB**2), TMAX)
    n = np.arange(TMAX + 1); Mk = binom.pmf(n[None, :], n[:, None], alpha)
    idx = n[:, None] - n[None, :]; RB = np.where(idx >= 0, rB[np.clip(idx, 0, None)], 0.0)
    P = (Mk * rA[None, :] * RB).sum(1); N = float(LA * LA * LB * LB); Pt = P - 2.0 / N; Pt[0] = 1 - 1.0 / N
    c = sd.curve(Pt, False); thi = 750.0; Lt = [t for t in range(math.ceil(thi / 3.2), math.floor(thi) + 1) if t % 2 == 0]
    return dict(R=R, small=sd.window_stats(c, [2, 4, 6]), large=sd.window_stats(c, Lt), curve={t: round(c[t], 3) for t in (2, 4, 6, 8, 12, 20, 50, 100, 200, 300, 500, 700) if t in c and not np.isnan(c[t])})
if len(sys.argv) > 2 and sys.argv[1] == 'diag':
    for R in (3, 5, 8, 12): print('NONLAZY-DIAG', diag_nonlazy(R), flush=True)
