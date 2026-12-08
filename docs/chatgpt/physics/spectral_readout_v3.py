"""Spectral readout v3 (PHY-128), frozen by spectral-readout-v3-prereg-2026-12-08.md.
Non-lazy walk, even t only. Usage: python spectral_readout_v3.py gate OUT.json"""
import sys, json, math, time
import numpy as np, scipy.sparse as sp
from scipy.stats import binom
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import spectral_dim_pipeline as sd

SMALL3 = [6, 8, 10, 12]; TCAP = 3000; M_SRC = 64

def thresholds(small, large):
    ok_s = small is not None and 1.6 <= small[0] <= 2.2 and small[1] <= 0.3
    ok_l = large is not None and 3.7 <= large[0] <= 4.3 and large[1] <= 0.3
    return bool(ok_s), bool(ok_l)

def windows_from_P(Pt, pibar):
    """Pt: array indexed by t (even entries valid). Returns dict with tsat, thi, Lwin, small, large, curve."""
    tsat = TCAP
    for t in range(2, min(len(Pt), TCAP + 1), 2):
        if Pt[t] <= pibar: tsat = t; break
    thi = 0.25 * tsat; Lt = [t for t in range(math.ceil(thi / 3.2), math.floor(thi) + 1) if t % 2 == 0]
    c = sd.curve(Pt, False)
    small = sd.window_stats(c, SMALL3); large = sd.window_stats(c, Lt) if (Lt and math.ceil(thi / 3.2) >= 8) else None
    return dict(tsat=int(tsat), thi=float(thi), Lwin=[Lt[0], Lt[-1]] if Lt else None, small=small, large=large,
                curve={t: (None if np.isnan(c[t]) else round(float(c[t]), 3)) for t in sorted(c) if t <= 60 or t % 10 == 0})

def analyse_v3(A, seed, transitive=False, do_nonlazy=False):
    """Drop-in for sd.analyse: v3 readout on a graph."""
    rng = np.random.default_rng(1000 + seed); A = sd.lcc(A); N = A.shape[0]
    sources = np.array([0]) if transitive else rng.choice(N, M_SRC, replace=False)
    deg = np.asarray(A.sum(1)).ravel(); pi = deg / deg.sum(); pibar = float(pi[sources].mean())
    dH, ecc, d0 = sd.ball_dh(A, rng); bip = sd.bipartite(A, d0); cst = 2.0 if bip else 1.0
    T = (sp.diags(1.0 / deg) @ A).tocsr(); X = np.zeros((N, len(sources))); X[sources, np.arange(len(sources))] = 1.0
    cols = np.arange(len(sources)); Pt = [1.0 - pibar]
    for t in range(1, TCAP + 1):
        X = T @ X; raw = float(X[sources, cols].mean()); Pt.append(raw - cst * pibar)
        if t % 2 == 0 and Pt[t] <= pibar:
            # run on until 1.35 * t_hi + 6 is available (t_hi = 0.25 t) -- already available since t_hi < t
            break
    Pt = np.array(Pt); Pt[Pt <= 0] = np.nan
    res = windows_from_P(np.nan_to_num(Pt, nan=0.0) if False else Pt, pibar)
    res.update(N=int(N), dH=dH, ecc=float(ecc), bip=bool(bip))
    ok_s, ok_l = thresholds(res['small'], res['large']); res['verdict'] = dict(small_ok=ok_s, large_ok=ok_l, dH_ok=False, pass_=bool(ok_s and ok_l))
    res['curve_lazy'] = res['curve']        # key name used by the plotting code
    return res

# ---------------- exact engineered control ----------------
def control_P(R, LA=1024, LB=64, tmax=TCAP):
    degA = (2 * R + 1) ** 2 - 1; D = degA + 4; alpha = degA / D
    def rn(lam, w):
        r = np.empty(tmax + 1); x = np.ones_like(lam)
        for n in range(tmax + 1): r[n] = float((w * x).sum()); x = x * lam
        return r
    k = 2 * math.pi * np.arange(LA // 2 + 1) / LA; wk = np.full(len(k), 2.0); wk[0] = 1; wk[-1] = 1; wk /= LA
    Dk = 1 + 2 * sum(np.cos(m * k) for m in range(1, R + 1)); rA = rn((np.outer(Dk, Dk) - 1) / degA, np.outer(wk, wk))
    kb = 2 * math.pi * np.arange(LB) / LB; rB = rn((np.cos(kb)[:, None] + np.cos(kb)[None, :]) / 2, np.full((LB, LB), 1.0 / LB**2))
    n = np.arange(tmax + 1); Mk = binom.pmf(n[None, :], n[:, None], alpha)
    idx = n[:, None] - n[None, :]; RB = np.where(idx >= 0, rB[np.clip(idx, 0, None)], 0.0)
    P = (Mk * rA[None, :] * RB).sum(1); N = float(LA * LA * LB * LB)
    return P, N, degA, D, rA, rB

def control(R=8):
    P, N, degA, D, rA, rB = control_P(R); pibar = 1.0 / N
    Pt = P - 1.0 * pibar; Pt[0] = 1 - pibar            # product with a non-bipartite factor is non-bipartite: c = 1
    res = windows_from_P(Pt, pibar); ok_s, ok_l = thresholds(res['small'], res['large'])
    res.update(R=R, degA=degA, D=D, N=N, nc=D / 4, small_ok=ok_s, large_ok=ok_l, pass_=bool(ok_s and ok_l), checkP=dict(P2=float(P[2]), P2_expected=1.0 / degA, P750=float(P[750])))
    return res

if __name__ == '__main__':
    out = {}
    if sys.argv[1] == 'gate':
        out['control'] = control(8); c = out['control']
        print('CONTROL', {k: c[k] for k in ('R', 'D', 'nc', 'tsat', 'Lwin', 'small', 'large', 'small_ok', 'large_ok', 'pass_', 'checkP')}, flush=True)
        print('CONTROL curve', {t: c['curve'][t] for t in (6, 8, 10, 12, 20, 50, 100, 200, 300, 500, 700) if t in c['curve']}, flush=True)
        out['z4'] = []
        for L in (10, 13, 16):
            r = analyse_v3(sd.torus4(L), 0, transitive=True); r['L'] = L; out['z4'].append(r)
            print('Z4', L, 'N', r['N'], 'bip', r['bip'], 'tsat', r['tsat'], 'Lwin', r['Lwin'], 'small', r['small'], 'large', r['large'], 'dH', r['dH'], r['verdict'], flush=True)
            print('Z4 curve', {t: r['curve'][t] for t in (2, 4, 6, 8, 10, 12, 16, 20, 30, 40) if t in r['curve']}, flush=True)
        z = {r['L']: r for r in out['z4']}
        G1 = c['pass_']; G2 = all(z[L]['verdict']['large_ok'] for L in (13, 16)); G3 = all(not z[L]['verdict']['small_ok'] for L in (13, 16))
        out['gate'] = dict(G1=G1, G2=G2, G3=G3, passed=bool(G1 and G2 and G3)); print('GATE', out['gate'], flush=True)
        json.dump(out, open(sys.argv[2], 'w'), default=float)
