"""PHY-127 3D origami flat-fold spectral dimension. Frozen by origami3d-flatfold-prereg-2026-12-08.md.
Usage: python origami3d_flatfold.py debug | one MODE TARGET SEED | run OUT.json"""
import sys, json, math, time
import numpy as np
from scipy.spatial import ConvexHull, QhullError
from scipy.spatial.distance import pdist
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import spectral_dim_pipeline as sd

EPS = 1e-12; K_SAMPLES = 3; MAXFOLDS = 600; VOLMIN = 1e-14

class Cell:
    __slots__ = ('F', 'U', 'o', 'rank', 'faces')
    def __init__(s, F, U, o, rank, faces): s.F, s.U, s.o, s.rank, s.faces = F, U, o, rank, faces

class Stats:
    dropped = 0

def piece(P_F, P_U):
    try:
        if len(P_F) < 4: raise QhullError('few')
        h = ConvexHull(P_F)
        if h.volume < VOLMIN: raise QhullError('sliver')
        return P_F[h.vertices], P_U[h.vertices]
    except QhullError:
        Stats.dropped += 1; return None

def cut_cell(c, nrm, off, nid):
    d = c.F @ nrm - off; n = len(d)
    L = d <= EPS; R = d >= -EPS
    cutF, cutU = [], []
    neg = np.where(d < -EPS)[0]; pos = np.where(d > EPS)[0]
    for i in neg:
        for j in pos:
            t = d[i] / (d[i] - d[j]); cutF.append(c.F[i] + t * (c.F[j] - c.F[i])); cutU.append(c.U[i] + t * (c.U[j] - c.U[i]))
    onp = np.where(~(d < -EPS) & ~(d > EPS))[0]
    cutF = np.array(cutF).reshape(-1, 3); cutU = np.array(cutU).reshape(-1, 3)
    onF = c.F[onp]; onU = c.U[onp]
    PF = np.concatenate([cutF, onF]); PU = np.concatenate([cutU, onU])
    # plane in U from the cut section
    if len(PU) < 3: return None
    ctr = PU.mean(0); u, s, vt = np.linalg.svd(PU - ctr); nU = vt[2]; cU = float(nU @ ctr)
    outs = []
    for sign in (-1, 1):
        m = (d < -EPS) if sign == -1 else (d > EPS)
        mm = m | ((d >= -EPS) & (d <= EPS))
        P_F = np.concatenate([c.F[mm], cutF]); P_U = np.concatenate([c.U[mm], cutU])
        outs.append(piece(P_F, P_U))
    res = []
    for sign, pc in zip((-1, 1), outs):
        if pc is None: res.append(None); continue
        F, U = pc
        offp = np.abs(F @ nrm - off) > EPS
        sd_ = np.sign(np.mean(U[offp] @ nU - cU)) if offp.any() else sign
        res.append((F, U, int(sd_)))
    return res, nU, cU

def fold(rng, cells, nid):
    while True:
        Fall = np.concatenate([c.F for c in cells]); lo, hi = Fall.min(0), Fall.max(0)
        p = lo + rng.random(3) * (hi - lo); v = rng.normal(size=3); nrm = v / np.linalg.norm(v); off = float(nrm @ p)
        dmin = np.array([ (c.F @ nrm - off).min() for c in cells]); dmax = np.array([(c.F @ nrm - off).max() for c in cells])
        cut = (dmin < -EPS) & (dmax > EPS)
        if cut.any(): break
    top = rng.random() < 0.5; M = max(c.rank for c in cells) + 1
    def refl(F): return F - 2 * ((F @ nrm - off))[:, None] * nrm[None, :]
    def rrank(r): return M + (M - r) if top else -1 - r
    new = []
    for c, dn, dx, ct in zip(cells, dmin, dmax, cut):
        if not ct:
            if dx <= EPS: new.append(c)                          # stays (left)
            else: new.append(Cell(refl(c.F), c.U, -c.o, rrank(c.rank), c.faces))
            continue
        out = cut_cell(c, nrm, off, nid)
        if out is None: Stats.dropped += 1; continue
        (Lr, Rr), nU, cU = out[0], out[1], out[2]
        if Lr is not None:
            F, U, sdd = Lr; new.append(Cell(F, U, c.o, c.rank, c.faces + [(nid, nU, cU, sdd)]))
        if Rr is not None:
            F, U, sdd = Rr; new.append(Cell(refl(F), U, -c.o, rrank(c.rank), c.faces + [(nid, nU, cU, sdd)]))
        nid += 1
    order = np.argsort([c.rank for c in new], kind='stable')
    for r, k in enumerate(order): new[k].rank = r
    return new, nid

def make_block(seed, target):
    rng = np.random.default_rng(seed); Stats.dropped = 0
    cube = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], float)
    cells = [Cell(cube.copy(), cube.copy(), 1, 0, [])]; nid = 0; k = 0
    while len(cells) < target and k < MAXFOLDS:
        cells, nid = fold(rng, cells, nid); k += 1
    return cells, k, rng

def poly2d(U, nU, cU, tol=1e-8):
    d = np.abs(U @ nU - cU); pts = U[d < tol]
    if len(pts) < 3: return None
    a = np.cross(nU, [1, 0, 0]) if abs(nU[0]) < 0.9 else np.cross(nU, [0, 1, 0]); a /= np.linalg.norm(a); b = np.cross(nU, a)
    P2 = np.stack([pts @ a, pts @ b], 1)
    try:
        h = ConvexHull(P2)
    except QhullError: return None
    if h.volume < 1e-14: return None
    return P2[h.vertices]

def clip_poly(A, B):
    """area of intersection of convex polygons A,B (ccw)"""
    out = A
    for i in range(len(B)):
        p, q = B[i], B[(i + 1) % len(B)]; e = q - p
        if len(out) == 0: return 0.0
        s = e[0] * (out[:, 1] - p[1]) - e[1] * (out[:, 0] - p[0])
        res = []
        for k in range(len(out)):
            a, b = out[k], out[(k + 1) % len(out)]; sa, sb = s[k], s[(k + 1) % len(out)]
            if sa >= 0: res.append(a)
            if sa * sb < 0: res.append(a + (b - a) * sa / (sa - sb))
        out = np.array(res).reshape(-1, 2)
    if len(out) < 3: return 0.0
    x, y = out[:, 0], out[:, 1]; return 0.5 * abs(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))

def face_edges(cells):
    by = {}
    for i, c in enumerate(cells):
        for (fid, nU, cU, sdd) in c.faces:
            P = poly2d(c.U, nU, cU)
            if P is not None: by.setdefault(fid, []).append((i, sdd, P))
    E = set()
    for fid, lst in by.items():
        A = [x for x in lst if x[1] < 0]; B = [x for x in lst if x[1] > 0]
        for (i, _, Pa) in A:
            for (j, _, Pb) in B:
                if clip_poly(Pa, Pb) > 1e-12: E.add((min(i, j), max(i, j)))
    return np.array(sorted(E)).reshape(-1, 2)

def hull_eqs(Fs):
    eqs = []; bb = []
    for F in Fs:
        h = ConvexHull(F); eqs.append(h.equations); bb.append((F.min(0), F.max(0)))
    return eqs, bb

def cover_contacts(Fs, samples, rank_arrays, N, CH=3000):
    """Exact convex containment of sample points in cells; contacts = consecutive covering cells in rank order.
    Processed in point chunks (memory only; each point is independent so the result equals a single pass)."""
    eqs, bb = hull_eqs(Fs); parts = [[] for _ in rank_arrays]; ninc = 0
    for c0 in range(0, len(samples), CH):
        Sc = samples[c0:c0 + CH]; pts, cl = [], []
        for j, (E, (lo, hi)) in enumerate(zip(eqs, bb)):
            sel = np.where(np.all(Sc >= lo - 1e-12, 1) & np.all(Sc <= hi + 1e-12, 1))[0]
            if len(sel) == 0: continue
            ok = np.all(Sc[sel] @ E[:, :3].T + E[:, 3] <= 1e-12, axis=1)
            sel = sel[ok]; pts.append(sel.astype(np.int32)); cl.append(np.full(len(sel), j, dtype=np.int32))
        pt = np.concatenate(pts); cl = np.concatenate(cl); ninc += len(pt)
        for q, ranks in enumerate(rank_arrays):
            key = pt.astype(np.int64) * (N + 1) + ranks[cl]; o = np.argsort(key, kind='stable'); p2, c2 = pt[o], cl[o]
            same = p2[1:] == p2[:-1]; a_, b_ = c2[:-1][same].astype(np.int64), c2[1:][same].astype(np.int64); m = a_ != b_; a_, b_ = a_[m], b_[m]
            parts[q].append(np.unique(np.minimum(a_, b_) * N + np.maximum(a_, b_)))
        del pt, cl
    outs = []
    for q in range(len(rank_arrays)):
        k = np.unique(np.concatenate(parts[q])); outs.append(np.stack([k // N, k % N], 1))
    return outs, ninc

def samples_of(Fs, rng):
    S = []
    for F in Fs:
        w = rng.dirichlet(np.ones(len(F)), size=K_SAMPLES); S.append(w @ F)
    return np.concatenate(S)

def checks(cells, Efa):
    c1 = 0.0
    for c in cells:
        if len(c.F) > 1: c1 = max(c1, float(np.abs(pdist(c.F) - pdist(c.U)).max()))
    d = {}; spread = 0.0; coll = 0
    for c in cells:
        k = np.round(c.U * 1e7).astype(np.int64)
        for kk, f in zip(map(tuple, k), c.F):
            if kk in d: spread = max(spread, float(np.abs(d[kk] - f).max()))
            else: d[kk] = f
    o = np.array([c.o for c in cells]); c3 = int(np.sum(o[Efa[:, 0]] == o[Efa[:, 1]])) if len(Efa) else 0
    return dict(C1_max_isometry_error=c1, C2_max_gluing_spread=spread, C3_orientation_violations=c3, face_pairs=int(len(Efa)))

def adjacency(N, *es):
    E = np.concatenate([e for e in es if len(e)]); return sd.from_edges(E, N)

def job(spec):
    target, seed = spec; t0 = time.time()
    cells, k, rng = make_block(seed, target); N = len(cells)
    info = dict(N=N, folds=k, dropped=Stats.dropped, reached=bool(N >= target)); out = []
    Efa = face_edges(cells); Fs = [c.F for c in cells]; ranks = np.array([c.rank for c in cells]); info['face_edges'] = int(len(Efa))
    info['checks'] = checks(cells, Efa)
    rs = np.random.default_rng(10_000 + seed); S = samples_of(Fs, rs)
    (Ek, EkA), ninc = cover_contacts(Fs, S, [ranks, np.random.default_rng(777 + seed).permutation(N)], N); info['incidences'] = int(ninc); info['t_build'] = round(time.time() - t0, 1)
    # null B: random rigid placement of each cell (and its samples) in the same footprint box
    r3 = np.random.default_rng(888 + seed); lo = np.concatenate(Fs).min(0); hi = np.concatenate(Fs).max(0)
    Fn = []; Sn = []; idx = 0; Cn = []
    for F in Fs:
        Q, _ = np.linalg.qr(r3.normal(size=(3, 3))); ctr = F.mean(0); shift = lo + r3.random(3) * (hi - lo)
        Fn.append((F - ctr) @ Q.T + shift); Sn.append((S[idx:idx + K_SAMPLES] - ctr) @ Q.T + shift); idx += K_SAMPLES
    Sn = np.concatenate(Sn); (EkB,), _ = cover_contacts(Fn, Sn, [r3.permutation(N)], N)
    info['contact_edges'] = dict(fold=int(len(Ek)), nullA=int(len(EkA)), nullB=int(len(EkB)))
    # C2 sensitivity: Null B placement breaks gluing continuity (spread of shared U vertices across cells)
    dd = {}; sp_ = 0.0
    for c, Fq in zip(cells, Fn):
        kk = np.round(c.U * 1e7).astype(np.int64)
        for key, f in zip(map(tuple, kk), Fq):
            if key in dd: sp_ = max(sp_, float(np.abs(dd[key] - f).max()))
            else: dd[key] = f
    info['nullB_C2_spread'] = sp_
    res = []
    for mode, A in (('fold', adjacency(N, Efa, Ek)), ('nullA', adjacency(N, Efa, EkA)), ('nullB', adjacency(N, Efa, EkB)), ('faceonly', adjacency(N, Efa))):
        t1 = time.time(); r = sd.analyse(A, seed); AA = sd.lcc(A)
        r['deg_mean'] = float(AA.nnz / AA.shape[0]); r.update(mode=mode, target=target, seed=seed, info=info, t_ana=round(time.time() - t1, 1)); res.append(r)
    return res

def show(r): print(r['mode'], r['target'], r['seed'], 'N', r['N'], 'small', r['small'], 'large', r['large'], 'dH', r['dH'], 'deg', round(r['deg_mean'], 1), r['verdict'], r['info'] if r['mode'] == 'fold' else '', r['t_ana'], flush=True)

if __name__ == '__main__':
    if sys.argv[1] == 'debug':
        for seed in (0, 1):
            t = time.time(); cells, k, rng = make_block(seed, 150); Efa = face_edges(cells)
            print('N', len(cells), 'folds', k, 'dropped', Stats.dropped, 'face edges', len(Efa), 'checks', checks(cells, Efa), round(time.time() - t, 1), 's')
    elif sys.argv[1] == 'one':
        for r in job((int(sys.argv[2]), int(sys.argv[3]))): show(r)
    else:
        from multiprocessing import Pool
        jobs = [(tgt, s) for tgt in ((10000, 20000) if len(sys.argv) < 4 else (int(sys.argv[3]),)) for s in range(3)]; res = []
        with Pool(int(sys.argv[4]) if len(sys.argv) > 4 else 3) as p:
            for rl in p.imap_unordered(job, jobs):
                for r in rl: res.append(r); show(r)
                json.dump(res, open(sys.argv[2], 'w'))
