"""Frozen pipeline from spectral-dimension-prereg-2026-12-07.md (v2). Run: python spectral_dim_pipeline.py [validate|nulls|families]"""
import sys, json, time, math
import numpy as np, scipy.sparse as sp
from scipy.sparse.csgraph import connected_components, dijkstra

SMALL = list(range(2, 8)); TCAP = 3000; M_SRC = 64; N_BALL = 16

# ---------------- graph builders ----------------
def from_edges(e, n):
    e = np.asarray(e); e = e[e[:, 0] != e[:, 1]]
    A = sp.coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n)).tocsr()
    A = ((A + A.T) > 0).astype(float).tocsr(); A.setdiag(0); A.eliminate_zeros(); return A

def torus4(L):
    idx = np.arange(L**4).reshape(L, L, L, L); e = []
    for ax in range(4):
        e.append(np.stack([idx.ravel(), np.roll(idx, -1, axis=ax).ravel()], 1))
    return from_edges(np.concatenate(e), L**4)

def er(N, rng, k=8):
    m = N * k // 2; return from_edges(rng.integers(0, N, (m, 2)), N)

def regular(N, rng, k=8):
    st = np.repeat(np.arange(N), k); rng.shuffle(st); return from_edges(st.reshape(-1, 2), N)

def ba(N, rng, m=4):
    edges = []; rep = list(range(m)); tg = list(range(m))
    for v in range(m, N):
        for u in set(tg): edges.append((v, u))
        rep.extend(tg); rep.extend([v] * m)
        tg = [rep[i] for i in rng.integers(0, len(rep), m)]
    return from_edges(edges, N)

def ws(N, rng, k=8, p=0.1):
    i = np.arange(N); e = []
    for s in range(1, k // 2 + 1):
        j = (i + s) % N; flip = rng.random(N) < p; j = np.where(flip, rng.integers(0, N, N), j)
        e.append(np.stack([i, j], 1))
    return from_edges(np.concatenate(e), N)

def comb(B):
    T = B; e = []
    idx = lambda i, j: i * T + j
    for i in range(B):
        if i + 1 < B: e.append((idx(i, 0), idx(i + 1, 0)))
        for j in range(1, T): e.append((idx(i, j), idx(i, j - 1)))
    return from_edges(e, B * T)

def f1(n):
    edges = [(0, 1)]; N = 2
    for _ in range(n):
        new = []; 
        for (a, b) in edges:
            new.append((a, N)); new.append((b, N)); N += 1
        edges = edges + new
    return from_edges(edges, N)

def f2(n):
    edges = [(0, 1)]; N = 2
    for _ in range(n):
        new = []
        for (a, b) in edges:
            m1, m2, c = N, N + 1, N + 2; N += 3
            new += [(a, m1), (m1, m2), (m2, b), (c, m1), (c, m2)]
        edges = new
    return from_edges(edges, N)

def f3(N, rng):
    adj = [set() for _ in range(N)]
    def add(a, b): adj[a].add(b); adj[b].add(a)
    add(0, 1); add(1, 2); add(0, 2)
    for v in range(3, N):
        p = v - 1; d2 = set()
        for u in adj[p]: d2 |= adj[u]
        d2 -= adj[p]; d2.discard(p)
        if d2: q = list(d2)[rng.integers(len(d2))]
        else: q = list(adj[p])[rng.integers(len(adj[p]))]
        add(v, p); add(v, q)
    return from_edges([(a, b) for a in range(N) for b in adj[a] if a < b], N)

# ---------------- pipeline ----------------
def lcc(A):
    nc, lab = connected_components(A, directed=False)
    if nc == 1: return A
    big = np.argmax(np.bincount(lab)); keep = np.where(lab == big)[0]; return A[keep][:, keep].tocsr()

def run_walk(A, lazy, sources, tmax, stop_floor=None):
    N = A.shape[0]; deg = np.asarray(A.sum(1)).ravel(); pi = deg / deg.sum()
    Dinv = sp.diags(1.0 / deg); T = (Dinv @ A).tocsr()
    X = np.zeros((N, len(sources))); X[sources, np.arange(len(sources))] = 1.0
    cols = np.arange(len(sources)); P = [1.0]; Pt = None; out = []; floor = pi[sources]
    raw = [1.0]; 
    for t in range(1, tmax + 1):
        X = 0.5 * X + 0.5 * (T @ X) if lazy else (T @ X)
        r = X[sources, cols]; raw.append(r.mean())
        out.append(r - floor)
        if stop_floor is not None and lazy and r.mean() <= 2.0 / N: break
    return np.array(raw), np.array([np.ones(len(sources)) - floor] + out).mean(1), floor.mean()

def ds_at(lnP, t, lazy):
    """lnP: dict-like array indexed by t; returns d_s(t) or nan"""
    if lazy:
        tm = min(t - 1, math.floor(t / 10**0.1)); tp = max(t + 1, math.ceil(t * 10**0.1))
    else:
        tm = min(t - 2, 2 * (math.floor(t / 10**0.1) // 2)); tp = max(t + 2, 2 * math.ceil(t * 10**0.1 / 2))
        if tm < 1: tm = t
    if tp >= len(lnP) or tm < 1: return float('nan')
    return -2 * (lnP[tp] - lnP[tm]) / (math.log(tp) - math.log(tm))

def curve(Pt, lazy):
    with np.errstate(all='ignore'): lnP = np.log(np.where(Pt > 0, Pt, np.nan))
    ts = range(1, len(Pt)); return {t: ds_at(lnP, t, lazy) for t in ts if (lazy or t % 2 == 0)}

def window_stats(c, ts):
    v = np.array([c.get(t, np.nan) for t in ts]); 
    if len(v) == 0 or np.any(np.isnan(v)): return None
    return float(v.mean()), float(v.max() - v.min())

def ball_dh(A, rng, n_src=N_BALL):
    N = A.shape[0]; src = rng.choice(N, n_src, replace=False)
    D = dijkstra(A, directed=False, unweighted=True, indices=src); ecc = np.median(D.max(1))
    rmax = 0.3 * ecc; rlo = max(2, rmax / 3)
    rs = np.arange(math.ceil(rlo), math.floor(rmax) + 1)
    if len(rs) < 3: return None, ecc, D[0]
    V = np.array([(D <= r).sum(1).mean() for r in rs])
    return float(np.polyfit(np.log(rs), np.log(V), 1)[0]), float(ecc), D[0]

def bipartite(A, d0):
    e = A.tocoo(); return not np.any((d0[e.row] % 2) == (d0[e.col] % 2))

def analyse(A, seed, transitive=False, do_nonlazy=True):
    rng = np.random.default_rng(1000 + seed); A = lcc(A); N = A.shape[0]
    sources = np.array([0]) if transitive else rng.choice(N, M_SRC, replace=False)
    raw, Pt, fl = run_walk(A, True, sources, TCAP, stop_floor=True)
    tsat = len(Pt) - 1 if raw[-1] <= 2.0 / N else TCAP
    thi = 0.25 * tsat; Lt = [t for t in range(math.ceil(thi / 3.2), math.floor(thi) + 1)]
    c = curve(Pt, True)
    res = dict(N=int(N), tsat=int(tsat), thi=float(thi), Lwin=[Lt[0], Lt[-1]] if Lt else None)
    res['small'] = window_stats(c, SMALL)
    res['large'] = window_stats(c, Lt) if (Lt and Lt[0] >= 8) else None
    dH, ecc, d0 = ball_dh(A, rng); res['dH'] = dH; res['ecc'] = ecc
    res['curve_lazy'] = {t: (None if np.isnan(c[t]) else round(c[t], 3)) for t in sorted(c) if t <= max(60, int(thi) + 5) and (t <= 20 or t % 5 == 0 or t == int(thi))}
    def verdict(r):
        s, l = r['small'], r['large']
        ok_s = s is not None and 1.6 <= s[0] <= 2.2 and s[1] <= 0.3
        ok_l = l is not None and 3.7 <= l[0] <= 4.3 and l[1] <= 0.3
        ok_h = (r['dH'] is not None and l is not None and abs(r['dH'] - l[0]) <= 1.0)
        return dict(small_ok=bool(ok_s), large_ok=bool(ok_l), dH_ok=bool(ok_h), pass_=bool(ok_s and ok_l and ok_h))
    res['verdict'] = verdict(res)
    if do_nonlazy and Lt:
        bip = bipartite(A, d0); tmax = int(min(TCAP, math.ceil(1.4 * thi) + 6)); tmax += tmax % 2
        raw2, _, _ = run_walk(A, False, sources, tmax)
        # recompute floor-subtracted nonlazy with c = 2 if bipartite
        deg = np.asarray(A.sum(1)).ravel(); pi = deg / deg.sum()
        Pt2 = raw2 - (2 if bip else 1) * pi[sources].mean(); Pt2[0] = 1 - pi[sources].mean()
        c2 = curve(Pt2, False)
        Le = [t for t in Lt if t % 2 == 0]; Se = [2, 4, 6]
        r2 = dict(small=window_stats(c2, Se), large=window_stats(c2, Le) if Lt[0] >= 8 and Le else None, dH=dH, bip=bool(bip))
        r2['verdict'] = verdict(r2); r2['curve'] = {t: (None if np.isnan(c2[t]) else round(c2[t], 3)) for t in sorted(c2) if t <= 20}
        res['nonlazy'] = r2
    return res

# ---------------- jobs ----------------
def job(spec):
    name, kind, par, seed = spec; t0 = time.time(); rng = np.random.default_rng(seed)
    trans = False
    if kind == 'z4': A = torus4(par); trans = True
    elif kind == 'er': A = er(par, rng)
    elif kind == 'rr': A = regular(par, rng)
    elif kind == 'ba': A = ba(par, rng)
    elif kind == 'ws': A = ws(par, rng)
    elif kind == 'comb': A = comb(par)
    elif kind == 'f1': A = f1(par)
    elif kind == 'f2': A = f2(par)
    elif kind == 'f3': A = f3(par, rng)
    r = analyse(A, seed, transitive=trans); r.update(name=name, kind=kind, par=par, seed=seed, secs=round(time.time() - t0, 1))
    return r

NS = [10000, 25000, 60000]
NULL_JOBS = ([('Z4', 'z4', L, 0) for L in (10, 13, 16)] +
             [(n, k, N, s) for (n, k) in (('ER', 'er'), ('RandReg8', 'rr'), ('BA', 'ba'), ('WS', 'ws')) for N in NS for s in range(3)] +
             [('Comb', 'comb', B, 0) for B in (100, 158, 245)])
FAM_JOBS = ([('F1', 'f1', n, 0) for n in (9, 10, 11)] + [('F2', 'f2', n, 0) for n in (6, 7)] +
            [('F3', 'f3', N, s) for N in NS for s in range(3)])

if __name__ == '__main__':
    from multiprocessing import Pool
    mode = sys.argv[1]; jobs = NULL_JOBS if mode == 'nulls' else FAM_JOBS
    out = sys.argv[2]; res = []
    with Pool(4) as p:
        for r in p.imap_unordered(job, jobs):
            res.append(r); print(r['name'], r['par'], r['seed'], 'N', r['N'], 'small', r['small'], 'large', r['large'], 'dH', r['dH'], r['verdict'], r['secs'], flush=True)
            json.dump(res, open(out, 'w'))
