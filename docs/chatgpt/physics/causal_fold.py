"""PHY-129 causal folds, frozen by causal-fold-prereg-2026-12-08.md. Usage: python causal_fold.py 3d|2d OUT.json"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import spectral_dim_pipeline as sd, spectral_readout_v3 as v3
import origami3d_flatfold as of3, origami_flatfold as of2

def causal_filter(E, g):
    return E[np.abs(g[E[:, 0]] - g[E[:, 1]]) <= 1] if len(E) else E

def gen_summary(g):
    gmax = int(g.max()); return dict(gmax=gmax, frac_last=float(np.mean(g == gmax)), frac_last3=float(np.mean(g >= gmax - 2)), median=float(np.median(g)))

def analyse_set(N, Ecrease, Econ, g, seed, target, dim):
    gperm = np.random.default_rng(555 + seed).permutation(g)
    Ec = causal_filter(Econ, g); E2 = causal_filter(Econ, gperm)
    info = dict(N=N, contacts_all=int(len(Econ)), contacts_causal=int(len(Ec)), contacts_null2=int(len(E2)), crease_edges=int(len(Ecrease)), gen=gen_summary(g))
    out = []
    for mode, es in (('causal', (Ecrease, Ec)), ('null1_acausal', (Ecrease, Econ)), ('null2_randlabel', (Ecrease, E2)), ('creaseonly', (Ecrease,))):
        A = sd.from_edges(np.concatenate([e for e in es if len(e)]), N); t1 = time.time()
        r = v3.analyse_v3(A, seed); AA = sd.lcc(A); r['deg_mean'] = float(AA.nnz / AA.shape[0])
        r.update(mode=mode, target=target, seed=seed, dim=dim, info=info, t_ana=round(time.time() - t1, 1)); out.append(r)
    return out

def job3(spec):
    target, seed = spec
    rng = np.random.default_rng(seed); of3.Stats.dropped = 0                       # identical to of3.make_block
    cube = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], float)
    cells = [of3.Cell(cube.copy(), cube.copy(), 1, 0, [])]; nid = 0; k = 0; fold_of = {}
    while len(cells) < target and k < of3.MAXFOLDS:
        n0 = nid; cells, nid = of3.fold(rng, cells, nid); k += 1
        for i in range(n0, nid): fold_of[i] = k
    N = len(cells); g = np.array([fold_of[c.faces[-1][0]] if c.faces else 0 for c in cells])
    Efa = of3.face_edges(cells); Fs = [c.F for c in cells]; ranks = np.array([c.rank for c in cells])
    S = of3.samples_of(Fs, np.random.default_rng(10_000 + seed)); (Ek,), _ = of3.cover_contacts(Fs, S, [ranks], N)
    res = analyse_set(N, Efa, Ek, g, seed, target, '3D')
    for r in res: r['info']['folds'] = k
    return res

def job2(spec):
    target, seed = spec
    rng = np.random.default_rng(seed); sq = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)   # identical to of2.make_sheet
    facets = [of2.Facet(sq.copy(), sq.copy(), [(-1, 0.0, 1.0)] * 4, 1, 0)]; mv = {}; nid = 0; k = 0; fold_of = {}
    while len(facets) < target:
        n0 = nid; facets, nid = of2.fold(rng, facets, mv, nid); k += 1
        for i in range(n0, nid): fold_of[i] = k
    N = len(facets); g = np.array([max([fold_of[t[0]] for t in f.tags if t[0] >= 0], default=0) for f in facets])
    Ec = of2.crease_edges(facets); Ek, _ = of2.contact_edges([f.F for f in facets], np.array([f.rank for f in facets]))
    res = analyse_set(N, Ec, Ek, g, seed, target, '2D')
    for r in res: r['info']['folds'] = k
    return res

def show(r): print(r['dim'], r['mode'], r['target'], r['seed'], 'N', r['N'], 'tsat', r['tsat'], 'L', r['Lwin'], 'small', r['small'], 'large', r['large'], 'deg', round(r['deg_mean'], 2), r['verdict']['pass_'], r['info'] if r['mode'] == 'causal' else '', flush=True)

if __name__ == '__main__':
    from multiprocessing import Pool
    which, out = sys.argv[1], sys.argv[2]; res = []
    jobs, fn, npool = ([(t, s) for t in (10000, 20000) for s in range(3)], job3, 4) if which == '3d' else ([(t, s) for t in (10000, 30000) for s in range(3)], job2, 3)
    with Pool(npool) as p:
        for rl in p.imap_unordered(fn, jobs):
            for r in rl: res.append(r); show(r)
            json.dump(res, open(out, 'w'), default=float)
