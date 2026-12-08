"""PHY-126 origami flat-fold spectral dimension. Frozen by origami-flatfold-prereg-2026-12-08.md.
Usage: python origami_flatfold.py debug | one MODE TARGET SEED | run OUT.json"""
import sys, json, math, time
import numpy as np, scipy.sparse as sp
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import spectral_dim_pipeline as sd

EPS = 1e-12; G = 400

class Facet:
    __slots__ = ('F', 'U', 'tags', 'o', 'rank')
    def __init__(s, F, U, tags, o, rank): s.F, s.U, s.tags, s.o, s.rank = F, U, tags, o, rank

def clip(fc, p, nrm, tang):
    d = (fc.F - p) @ nrm; n = len(d)
    if np.all(d <= EPS): return fc, None, False
    if np.all(d >= -EPS): return None, fc, False
    side = np.where(d > EPS, 1, np.where(d < -EPS, -1, 0))
    out = {-1: ([], [], []), 1: ([], [], [])}
    for i in range(n):
        j = (i + 1) % n; si, sj = side[i], side[j]
        Fi, Fj, Ui, Uj = fc.F[i], fc.F[j], fc.U[i], fc.U[j]; tid, a, b = fc.tags[i]
        cross = (si * sj == -1)
        if cross:
            t = d[i] / (d[i] - d[j]); FX = Fi + t * (Fj - Fi); UX = Ui + t * (Uj - Ui); sx = a + t * (b - a)
        for S in (-1, 1):
            Fl, Ul, Tl = out[S]
            if si == S or si == 0:
                Fl.append(Fi); Ul.append(Ui)
                if cross: Tl.append((tid, a, sx))
                elif sj == -S: Tl.append('CUT')
                else: Tl.append((tid, a, b))
            if cross:
                if si == S: Fl.append(FX); Ul.append(UX); Tl.append('CUT')
                else: Fl.append(FX); Ul.append(UX); Tl.append((tid, sx, b))
    res = [(np.array(out[S][0]), np.array(out[S][1]), out[S][2]) for S in (-1, 1)]
    return res, None, True

def fold(rng, facets, mv, nid):
    while True:
        Fall = np.concatenate([f.F for f in facets]); lo, hi = Fall.min(0), Fall.max(0)
        p = lo + rng.random(2) * (hi - lo); th = rng.random() * math.pi
        nrm = np.array([math.cos(th), math.sin(th)]); tang = np.array([-nrm[1], nrm[0]])
        if any((np.any((f.F - p) @ nrm > EPS) and np.any((f.F - p) @ nrm < -EPS)) for f in facets): break
    top = rng.random() < 0.5; M = max(f.rank for f in facets) + 1
    newf = []
    def refl(F): return F - 2 * ((F - p) @ nrm)[:, None] * nrm[None, :]
    def rrank(r): return M + (M - r) if top else -1 - r
    for fc in facets:
        res, other, cut = clip(fc, p, nrm, tang)
        if not cut:
            if res is not None: newf.append(res)
            else: newf.append(Facet(refl(other.F), other.U, other.tags, -other.o, rrank(other.rank)))
            continue
        (FL, UL, TL), (FR, UR, TR) = res
        def fix(F, T):
            T = list(T)
            for k, tg in enumerate(T):
                if tg == 'CUT':
                    T[k] = (nid, float((F[k] - p) @ tang), float((F[(k + 1) % len(F)] - p) @ tang))
            return T
        TL = fix(FL, TL); TR = fix(FR, TR)
        top_o = (-fc.o) if top else fc.o
        mv[nid] = 1 if top_o == 1 else -1
        newf.append(Facet(FL, UL, TL, fc.o, fc.rank))
        newf.append(Facet(refl(FR), UR, TR, -fc.o, rrank(fc.rank)))
        nid += 1
    order = np.argsort([f.rank for f in newf], kind='stable')
    for r, k in enumerate(order): newf[k].rank = r
    return newf, nid

def make_sheet(seed, target):
    rng = np.random.default_rng(seed)
    sq = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    facets = [Facet(sq.copy(), sq.copy(), [(-1, 0.0, 1.0)] * 4, 1, 0)]
    mv = {}; nid = 0; k = 0
    while len(facets) < target:
        facets, nid = fold(rng, facets, mv, nid); k += 1
    return facets, mv, k, rng

def crease_edges(facets):
    by = {}
    for i, f in enumerate(facets):
        for tg in f.tags:
            if tg[0] >= 0 and abs(tg[2] - tg[1]) > 1e-10: by.setdefault(tg[0], []).append((min(tg[1], tg[2]), max(tg[1], tg[2]), i))
    E = set()
    for lst in by.values():
        for x in range(len(lst)):
            for y in range(x + 1, len(lst)):
                if lst[x][2] != lst[y][2] and min(lst[x][1], lst[y][1]) - max(lst[x][0], lst[y][0]) > 1e-10:
                    E.add((min(lst[x][2], lst[y][2]), max(lst[x][2], lst[y][2])))
    return np.array(sorted(E)).reshape(-1, 2)

def contact_edges(Fs, ranks):
    """Raster contact, processed in NB bands of pixel columns (memory only; result identical to one pass)."""
    allv = np.concatenate(Fs); lo, hi = allv.min(0), allv.max(0); side = max(hi - lo) * (1 + 1e-9)
    h = side / G; NB = 16; W = G // NB; n = np.int64(len(Fs)); parts = []; ninc = 0
    I0 = []; I1 = []
    for F in Fs:
        l, u = F.min(0), F.max(0)
        I0.append(np.maximum(np.ceil((l - lo) / h - 0.5), 0).astype(int)); I1.append(np.minimum(np.floor((u - lo) / h - 0.5), G - 1).astype(int))
    I0 = np.array(I0); I1 = np.array(I1)
    for band in range(NB):
        xl, xh = band * W, (band + 1) * W - 1
        pix, fid = [], []
        for i in np.where((I1[:, 0] >= xl) & (I0[:, 0] <= xh))[0]:
            F = Fs[i]; i0 = I0[i].copy(); i1 = I1[i].copy(); i0[0] = max(i0[0], xl); i1[0] = min(i1[0], xh)
            if i1[0] < i0[0] or i1[1] < i0[1]: continue
            xs = lo[0] + (np.arange(i0[0], i1[0] + 1) + 0.5) * h; ys = lo[1] + (np.arange(i0[1], i1[1] + 1) + 0.5) * h
            X, Y = np.meshgrid(xs, ys, indexing='ij'); P = np.stack([X.ravel(), Y.ravel()], 1)
            m_ = len(F); area = 0.5 * np.sum(F[:, 0] * np.roll(F[:, 1], -1) - np.roll(F[:, 0], -1) * F[:, 1]); sg = 1 if area > 0 else -1
            ok = np.ones(len(P), bool)
            for q in range(m_):
                e = F[(q + 1) % m_] - F[q]; ok &= sg * (e[0] * (P[:, 1] - F[q, 1]) - e[1] * (P[:, 0] - F[q, 0])) >= 0
            if ok.any():
                ii, jj = np.meshgrid(np.arange(i0[0], i1[0] + 1), np.arange(i0[1], i1[1] + 1), indexing='ij')
                pix.append((ii.ravel() * G + jj.ravel())[ok].astype(np.int32)); fid.append(np.full(ok.sum(), i, dtype=np.int32))
        if not pix: continue
        pix = np.concatenate(pix); fid = np.concatenate(fid); ninc += len(pix)
        o = np.argsort(pix.astype(np.int64) * (n + 1) + ranks[fid], kind='stable'); pix, fid = pix[o], fid[o]
        same = pix[1:] == pix[:-1]; a_, b_ = fid[:-1][same].astype(np.int64), fid[1:][same].astype(np.int64); del pix, fid, o
        m = a_ != b_; a_, b_ = a_[m], b_[m]
        for c in range(0, len(a_), 10_000_000):
            aa, bb = a_[c:c + 10_000_000], b_[c:c + 10_000_000]
            parts.append(np.unique(np.minimum(aa, bb) * n + np.maximum(aa, bb)))
    k = np.unique(np.concatenate(parts)); E = np.stack([k // n, k % n], 1)
    return E, int(ninc)

def adjacency(N, *edge_sets):
    E = np.concatenate([e for e in edge_sets if len(e)]); return sd.from_edges(E, N)

def check_rules(facets, mv):
    from collections import defaultdict
    vert = defaultdict(dict); key = lambda P: (round(P[0] * 1e6), round(P[1] * 1e6))
    for f in facets:
        n = len(f.U)
        for i in range(n):
            j = (i + 1) % n; a, b = f.U[i], f.U[j]; tid = f.tags[i][0]; d = b - a; L = np.hypot(*d)
            if L < 1e-9: continue
            ang = round(math.atan2(d[1], d[0]), 5); angr = round(math.atan2(-d[1], -d[0]), 5)
            vert[key(a)][ang] = tid; vert[key(b)][angr] = tid
    nint = kaw = mae = 0
    for v, dd in vert.items():
        if any(t == -1 for t in dd.values()): continue
        x, y = v[0] * 1e-6, v[1] * 1e-6
        if min(x, y, 1 - x, 1 - y) < 1e-5: continue
        angs = sorted(dd); deg = len(angs); nint += 1
        if deg < 4: continue
        gaps = np.diff(np.array(angs + [angs[0] + 2 * math.pi]))
        if deg % 2 == 0 and abs(gaps[0::2].sum() - math.pi) < 1e-4 and abs(gaps[1::2].sum() - math.pi) < 1e-4: kaw += 1
        M = sum(1 for a in angs if mv.get(dd[a], 0) == 1); V = sum(1 for a in angs if mv.get(dd[a], 0) == -1)
        if abs(M - V) == 2: mae += 1
    return dict(interior=nint, kawasaki=kaw, maekawa=mae)

def build(seed, target, mode):
    facets, mv, k, rng = make_sheet(seed, target); N = len(facets)
    Ec = crease_edges(facets); Fs = [f.F for f in facets]; ranks = np.array([f.rank for f in facets])
    info = dict(N=N, folds=k, crease_edges=int(len(Ec)))
    if mode == 'crease': return adjacency(N, Ec), info
    if mode == 'fold':
        Ek, npx = contact_edges(Fs, ranks); info['contact_edges'] = int(len(Ek)); info['incidences'] = npx
        info['rules'] = check_rules(facets, mv)
        mv2 = {kk: v for kk, v in zip(mv.keys(), np.random.default_rng(5).permutation(list(mv.values())))}
        info['rules_shuffledMV'] = check_rules(facets, mv2)
        return adjacency(N, Ec, Ek), info
    if mode == 'nullA':
        r2 = np.random.default_rng(777 + seed).permutation(N)
        Ek, npx = contact_edges(Fs, r2); info['contact_edges'] = int(len(Ek)); return adjacency(N, Ec, Ek), info
    if mode == 'nullB':
        r3 = np.random.default_rng(888 + seed); allv = np.concatenate(Fs); lo, hi = allv.min(0), allv.max(0); Fn = []
        for F in Fs:
            c = F.mean(0); th = r3.random() * 2 * math.pi; R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
            Fn.append((F - c) @ R.T + lo + r3.random(2) * (hi - lo))
        Ek, npx = contact_edges(Fn, r3.permutation(N)); info['contact_edges'] = int(len(Ek)); return adjacency(N, Ec, Ek), info

def job(spec):
    mode, target, seed = spec; t0 = time.time()
    if mode == 'z4': A, info = sd.torus4(target), dict(); trans = True
    else: A, info = build(seed, target, mode); trans = False
    t1 = time.time(); r = sd.analyse(A, seed, transitive=trans)
    A = sd.lcc(A); r['deg_mean'] = float(A.nnz / A.shape[0]); r.update(mode=mode, target=target, seed=seed, info=info, t_build=round(t1 - t0, 1), t_ana=round(time.time() - t1, 1))
    return r

def show(r): print(r['mode'], r['target'], r['seed'], 'N', r['N'], 'small', r['small'], 'large', r['large'], 'dH', r['dH'], 'deg', round(r['deg_mean'], 1), r['verdict'], r['info'], r['t_build'], r['t_ana'], flush=True)

if __name__ == '__main__':
    if sys.argv[1] == 'debug':
        for seed in (0, 1):
            facets, mv, k, rng = make_sheet(seed, 300)
            print('N', len(facets), 'folds', k, 'rules', check_rules(facets, mv), 'crease edges', len(crease_edges(facets)))
    elif sys.argv[1] == 'one':
        show(job((sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))))
    else:
        from multiprocessing import Pool
        jobs = [('z4', L, 0) for L in (10, 13, 16)]
        for tgt in (10000, 30000):
            for s in range(5):
                jobs += [('fold', tgt, s), ('nullA', tgt, s), ('nullB', tgt, s)]
            jobs += [('crease', tgt, s) for s in range(2)]
        res = []
        with Pool(3) as p:
            for r in p.imap_unordered(job, jobs):
                res.append(r); show(r); json.dump(res, open(sys.argv[2], 'w'))
