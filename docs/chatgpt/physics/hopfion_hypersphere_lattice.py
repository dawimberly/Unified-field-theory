#!/usr/bin/env python3
"""PHY-84: a Q=1 hopfion (Hopf map S^3 -> S^2) on a crystalline 3-sphere.

Lattices (CITED, Wikipedia 600-cell / 24-cell, fetched 2026-12-05):
  24-cell : 24 vertices (+-1,0,0,0 perms; (+-1/2)^4), 96 edges, 96 triangles, edge = radius
  600-cell: 24-cell + 96 even perms of (+-phi, +-1, +-1/phi, 0)/2; 720 edges, 1200 triangles,
            edge = 1/phi * radius
  controls: uniform random point sets on S^3 (N = 600, 2400, 9600) with k=12 nearest-neighbour
            graph (k = 600-cell coordination, ASSUMED) -> "refinement" towards the continuum.
Field (ASSUMED): unit 3-vector n_i at each vertex q_i (unit quaternion).
  Hopf map with axis m:  n_i = q_i m q_i^*  = R(q_i) m      (Wikipedia Hopf fibration: w -> w k w^*)
Energy (ASSUMED discretisation of the Skyrme-Faddeev energy of Ward hep-th/9811176, c2=c4=1):
  E2 = w2 * sum_edges (1 - n_i.n_j)          ~ int (d n)^2
  E4 = w4 * sum_triangles (n_i.(n_j x n_k))^2 ~ int (1/4) F_jk F^jk
  w2, w4 calibrated so the exact Hopf map on S^3 of radius R gives Ward's continuum values
  int E2 = 8/R^2 * 2 pi^2 R^3 = 16 pi^2 R,  int E4 = 16 pi^2 / R  (CITED Ward eq. after (4)).
  Ward (CITED): continuum Hopf map is a solution for all R, unstable iff R > sqrt(2).
Orienting field (ASSUMED, generic torque on the knot axis):
  E_H = -H e.m_est,  m_est = (1/N) sum_i R(q_i)^T n_i   (= m exactly for the Hopf map)
  m_est also serves as the Hopf-alignment order parameter A=|m_est| (A=1 Hopf, A~0 if unwound;
  a PROXY for Q=1, UNVERIFIED as a charge measurement).
Stages: lattices, landscape (rigid), relax (Q stability vs R), rigid_ramp, field_ramp, plots.
Usage: python3 hopfion_hypersphere_lattice.py <stage> ; checkpoints in /tmp/hyper_s3.
"""
import sys, json, os, itertools, time
import numpy as np

OUT = '/tmp/hyper_s3'
os.makedirs(OUT, exist_ok=True)
PHI = (1 + 5 ** 0.5) / 2
RNG = np.random.default_rng(20261205)

# ---------------- geometry ----------------
def cell24():
    v = []
    for i in range(4):
        for s in (1, -1):
            x = np.zeros(4); x[i] = s; v.append(x)
    for s in itertools.product((0.5, -0.5), repeat=4):
        v.append(np.array(s))
    return np.array(v)

def even_perms(n=4):
    out = []
    for p in itertools.permutations(range(n)):
        inv = sum(1 for a in range(n) for b in range(a + 1, n) if p[a] > p[b])
        if inv % 2 == 0: out.append(p)
    return out

def cell600():
    v = list(cell24())
    base = np.array([PHI, 1.0, 1 / PHI, 0.0]) / 2
    for p in even_perms():
        for s in itertools.product((1, -1), repeat=3):
            x = np.array([base[0] * s[0], base[1] * s[1], base[2] * s[2], 0.0])
            y = np.zeros(4)
            for k in range(4): y[p[k]] = x[k]
            v.append(y)
    v = np.array(v)
    # dedupe
    keep = []
    for x in v:
        if not any(np.allclose(x, y) for y in keep): keep.append(x)
    return np.array(keep)

def random_s3(N, rng):
    x = rng.normal(size=(N, 4)); return x / np.linalg.norm(x, axis=1)[:, None]

def graph_shell(Q):
    """nearest-neighbour shell (polytopes)."""
    G = Q @ Q.T; np.fill_diagonal(G, -2)
    dmax = G.max()
    A = np.isclose(G, dmax, atol=1e-6)
    return A

def graph_knn(Q, k=12):
    G = Q @ Q.T; np.fill_diagonal(G, -2)
    idx = np.argsort(-G, axis=1)[:, :k]
    N = len(Q); A = np.zeros((N, N), bool)
    A[np.repeat(np.arange(N), k), idx.ravel()] = True
    return A | A.T

def edges_tris(A):
    N = len(A)
    E = np.array([(i, j) for i in range(N) for j in np.nonzero(A[i])[0] if j > i])
    T = []
    nb = [set(np.nonzero(A[i])[0]) for i in range(N)]
    for i, j in E:
        for k in nb[i] & nb[j]:
            if k > j: T.append((i, j, k))
    return E, np.array(T)

def rotmats(Q):
    w, x, y, z = Q.T
    R = np.empty((len(Q), 3, 3))
    R[:, 0, 0] = 1 - 2 * (y * y + z * z); R[:, 0, 1] = 2 * (x * y - z * w); R[:, 0, 2] = 2 * (x * z + y * w)
    R[:, 1, 0] = 2 * (x * y + z * w); R[:, 1, 1] = 1 - 2 * (x * x + z * z); R[:, 1, 2] = 2 * (y * z - x * w)
    R[:, 2, 0] = 2 * (x * z - y * w); R[:, 2, 1] = 2 * (y * z + x * w); R[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return R

class Lattice:
    def __init__(self, name, Q, A):
        self.name, self.Q = name, Q
        self.E, self.T = edges_tris(A)
        self.R = rotmats(Q)
        self.N = len(Q)
        self.w2 = self.w4 = 1.0
    def hopf(self, m):
        return self.R @ (np.asarray(m) / np.linalg.norm(m))
    def raw(self, n):
        e2 = np.sum(1 - np.einsum('ij,ij->i', n[self.E[:, 0]], n[self.E[:, 1]]))
        t = np.einsum('ij,ij->i', n[self.T[:, 0]], np.cross(n[self.T[:, 1]], n[self.T[:, 2]])) if len(self.T) else np.zeros(0)
        return e2, np.sum(t * t)
    def calibrate(self, R):
        ms = fib_s2(400)
        r = np.array([self.raw(self.hopf(m)) for m in ms])
        self.w2 = 16 * np.pi ** 2 * R / r[:, 0].mean()
        self.w4 = 16 * np.pi ** 2 / R / r[:, 1].mean()
        self.Rad = R
    def energy_grad(self, n, H=0.0, e=None):
        i, j = self.E[:, 0], self.E[:, 1]
        e2 = np.sum(1 - np.einsum('ij,ij->i', n[i], n[j]))
        g = np.zeros_like(n)
        np.add.at(g, i, -self.w2 * n[j]); np.add.at(g, j, -self.w2 * n[i])
        a, b, c = self.T[:, 0], self.T[:, 1], self.T[:, 2]
        bc = np.cross(n[b], n[c]); t = np.einsum('ij,ij->i', n[a], bc)
        e4 = np.sum(t * t)
        np.add.at(g, a, 2 * self.w4 * t[:, None] * bc)
        np.add.at(g, b, 2 * self.w4 * t[:, None] * np.cross(n[c], n[a]))
        np.add.at(g, c, 2 * self.w4 * t[:, None] * np.cross(n[a], n[b]))
        E = self.w2 * e2 + self.w4 * e4
        if H:
            h = self.R @ e  # R_i e
            E -= H / self.N * np.sum(h * n); g -= H / self.N * h
        return E, g, self.w2 * e2, self.w4 * e4
    def mest(self, n):
        return np.einsum('nji,nj->i', self.R, n) / self.N

def fib_s2(M):
    i = np.arange(M) + 0.5
    z = 1 - 2 * i / M; r = np.sqrt(1 - z * z); ph = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([r * np.cos(ph), r * np.sin(ph), z], 1)

def relax(L, n, H=0.0, e=None, tol=1e-7, maxit=20000):
    """projected gradient descent on (S^2)^N with Barzilai-Borwein steps + Armijo backtracking."""
    n = n / np.linalg.norm(n, axis=1)[:, None]
    E, g, *_ = L.energy_grad(n, H, e)
    gp = g - np.sum(g * n, 1)[:, None] * n
    step = 1e-3 / max(L.w2, 1e-9)
    for it in range(maxit):
        gn = np.sqrt(np.mean(np.sum(gp * gp, 1)))
        if gn < tol * (L.w2 + 1): break
        while True:
            nn = n - step * gp; nn /= np.linalg.norm(nn, axis=1)[:, None]
            En, gnw, *_ = L.energy_grad(nn, H, e)
            if En <= E - 1e-4 * step * np.sum(gp * gp) or step < 1e-14: break
            step *= 0.5
        gpn = gnw - np.sum(gnw * nn, 1)[:, None] * nn
        s = (nn - n).ravel(); y = (gpn - gp).ravel()
        sy = s @ y
        step = (s @ s) / sy if sy > 1e-30 else step * 2
        step = min(step, 10.0 / max(L.w2, 1e-9))
        n, E, gp = nn, En, gpn
    return n, E, it, gn

def build(name):
    if name == '24cell': Q = cell24(); A = graph_shell(Q)
    elif name == '600cell': Q = cell600(); A = graph_shell(Q)
    elif name.startswith('randk'):   # kNN graph (first control, superseded)
        N = int(name[5:]); Q = random_s3(N, np.random.default_rng(N)); A = graph_knn(Q, 12)
    elif name.startswith('rand'):    # spherical Delaunay = convex hull in R^4 (ASSUMED best unstructured control)
        N = int(name[4:]); Q = random_s3(N, np.random.default_rng(N)); A = graph_hull(Q)
    elif name.startswith('orb'):     # exact right-2I-symmetric refinement: {a p b : a in G_L, b in 2I}
        Q = orbit_set(name[3:]); A = symmetrize_right(Q, graph_hull(Q))
    return Lattice(name, Q, A)

def qmul(a, b):
    w1, x1, y1, z1 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    w2, x2, y2, z2 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2, w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2], -1)

def uniq(Q, tol=1e-7):
    key = np.round(Q / tol).astype(np.int64)
    _, idx = np.unique(key, axis=0, return_index=True)
    return Q[np.sort(idx)]

def orbit_set(kind):
    I2 = cell600(); p = np.array([0.9, 0.31, 0.21, 0.13]); p /= np.linalg.norm(p)   # generic point (ASSUMED, fixed once)
    if kind == '600':   # cyclic C10 (5-fold) on the left
        u5 = [q for q in I2 if abs(q[0] - PHI / 2) < 1e-9][0]
        GL = [np.array([1., 0, 0, 0])]
        for _ in range(9): GL.append(qmul(GL[-1], u5))
        GL = np.array(GL)
    elif kind == '1440': GL = cell24()
    elif kind == '7200': GL = I2
    Q = qmul(qmul(GL[:, None, :], p[None, None, :]), I2[None, :, :]).reshape(-1, 4)
    Q = uniq(np.concatenate([Q, -Q]))
    return Q

def symmetrize_right(Q, A):
    """qhull triangulates degenerate (cospherical) facets arbitrarily, which breaks the exact right-2I
    symmetry; restore it by taking the union of the edge set over all right multiplications by 2I."""
    I2 = cell600(); key = lambda X: [tuple(r) for r in np.round(X * 1e6).astype(np.int64)]
    look = {k: i for i, k in enumerate(key(Q))}
    i, j = np.nonzero(np.triu(A, 1)); B = A.copy()
    for u in I2:
        Qu = qmul(Q, u[None, :]); perm = np.array([look[k] for k in key(Qu)])
        B[perm[i], perm[j]] = True; B[perm[j], perm[i]] = True
    return B

def graph_hull(Q):
    from scipy.spatial import ConvexHull
    h = ConvexHull(Q)
    N = len(Q); A = np.zeros((N, N), bool)
    for s in h.simplices:
        for a in s:
            for b in s:
                if a != b: A[a, b] = True
    return A

# --------- symmetry axes of the right-action group (vector parts of the vertex quaternions) ---------
def axes(L):
    out = []
    for q in L.Q:
        w, v = q[0], q[1:]
        if np.linalg.norm(v) < 1e-9: continue
        ang = 2 * np.arccos(np.clip(abs(w), -1, 1))
        order = int(round(2 * np.pi / ang)) if ang > 1e-6 else 0
        out.append((order, v / np.linalg.norm(v)))
    return out

def classify(m, ax):
    best = None
    for order, v in ax:
        c = abs(m @ v)
        if best is None or c > best[1]: best = (order, c)
    return best

LATS = ['24cell', '600cell', 'rand600', 'rand2400', 'rand9600']   # symmetric orbit sets: see land_orb (stage landscape_orb)

def stage_lattices(f):
    for nm in LATS:
        L = build(nm)
        deg = np.bincount(L.E.ravel(), minlength=L.N)
        f.write(f"{nm}: N={L.N} edges={len(L.E)} triangles={len(L.T)} degree mean={deg.mean():.2f} min={deg.min()} max={deg.max()}\n")
    Q = cell600(); G = Q @ Q.T; np.fill_diagonal(G, -2)
    f.write(f"600-cell nearest-neighbour dot = {G.max():.6f} -> edge {np.sqrt(2-2*G.max()):.6f} vs CITED 1/phi = {1/PHI:.6f}\n")
    # discrete Hopf fibration check: fibre of m=k through each vertex q: q*exp(k t); count rings of vertices
    for nm in ('24cell', '600cell'):
        L = build(nm); seen = {}
        for order, v in axes(L):
            if order in seen: continue
            seen[order] = v
            n = L.R @ v
            labels = []
            for x in n:
                if not any(np.allclose(x, y, atol=1e-8) for y in labels): labels.append(x)
            f.write(f"{nm}: Hopf map n=q m q* with m on a {order}-fold axis sends {L.N} vertices to {len(labels)} points of S^2 "
                    f"-> {len(labels)} great-circle rings of {L.N//len(labels)} vertices\n")
    f.write("CITED: 24-cell discrete Hopf fibration = 4 hexagons; 600-cell = 12 decagons\n")

def landscape(L, ms):
    return np.array([[L.w2 * a, L.w4 * b] for a, b in (L.raw(L.hopf(m)) for m in ms)])

def stage_landscape(f):
    ms = fib_s2(3000); res = {}
    for nm in LATS:
        L = build(nm); L.calibrate(1.0)
        El = landscape(L, ms); Et = El.sum(1)
        res[nm] = dict(E2=El[:, 0].tolist(), E4=El[:, 1].tolist())
        d2 = El[:, 0].max() - El[:, 0].min(); d4 = El[:, 1].max() - El[:, 1].min()
        # harmonic content of E(m): fit real spherical harmonics up to l=10 via least squares on monomials
        lpow = harmonic_power(ms, Et)
        f.write(f"[{nm}] N={L.N} R=1  E2 range {d2:.3e} (mean {El[:,0].mean():.4f}, Ward 16pi^2={16*np.pi**2:.4f}); "
                f"E4 range {d4:.3e}; total rel. anisotropy {(Et.max()-Et.min())/Et.mean():.3e}\n")
        f.write(f"    harmonic power by l (l=1..10): " + ' '.join(f"{l}:{p:.1e}" for l, p in lpow) + "\n")
        if nm in ('24cell', '600cell') or nm.startswith('orb'):
            mins = local_minima(ms, Et); ax = axes(L if not nm.startswith('orb') else build('600cell'))
            for order, v in sorted({o: v for o, v in ax}.items()):
                a2, b2 = L.raw(L.hopf(v)); f.write(f"    E at {order}-fold axis = {L.w2*a2 + L.w4*b2:.6f}\n")
            kinds = {}
            for k in mins:
                o, c = classify(ms[k], ax); kinds.setdefault((o, round(c, 2)), 0); kinds[(o, round(c, 2))] += 1
            f.write(f"    grid local minima: {len(mins)}; nearest symmetry axis (order, |cos|): {kinds}\n")
            f.write(f"    E min {Et.min():.6f}  max {Et.max():.6f}  barrier scale dE={Et.max()-Et.min():.4e}\n")
    json.dump(dict(ms=ms.tolist(), res=res), open(f"{OUT}/landscape.json", 'w'))

def harmonic_power(ms, E):
    # power in each degree-l subspace using Legendre addition: project via random-free quadrature on Fibonacci grid
    from numpy.polynomial import legendre
    M = len(ms); C = ms @ ms.T
    E0 = E - E.mean(); out = []
    for l in range(1, 11):
        Pl = legendre.legval(C, [0] * l + [1])
        # projection onto degree l: f_l(m) = (2l+1)/(4pi) int P_l(m.m') f(m') dm'
        fl = (2 * l + 1) / M * (Pl @ E0)
        out.append((l, float(np.sqrt(np.mean(fl ** 2)))))
    return out

def local_minima(ms, E, k=8):
    C = ms @ ms.T; nb = np.argsort(-C, axis=1)[:, 1:k + 1]
    return [i for i in range(len(ms)) if np.all(E[i] < E[nb[i]])]

def tangent_basis(n):
    a = np.where(np.abs(n[:, [0]]) < 0.9, np.array([[1., 0, 0]]), np.array([[0., 1, 0]]))
    t1 = np.cross(n, a); t1 /= np.linalg.norm(t1, axis=1)[:, None]
    t2 = np.cross(n, t1)
    return t1, t2

def hessian(L, n, eps=1e-5):
    """Riemannian Hessian of E on (S^2)^N at n (finite differences of the analytic gradient)."""
    t1, t2 = tangent_basis(n); N = L.N
    T = np.zeros((2 * N, N, 3)); T[2 * np.arange(N), np.arange(N)] = t1; T[2 * np.arange(N) + 1, np.arange(N)] = t2
    _, g0, *_ = L.energy_grad(n); lam = np.sum(g0 * n, 1)
    Hm = np.zeros((2 * N, 2 * N))
    for k in range(2 * N):
        _, gp, *_ = L.energy_grad(n + eps * T[k]); _, gm, *_ = L.energy_grad(n - eps * T[k])
        dg = (gp - gm) / (2 * eps)
        Hm[:, k] = np.einsum('kij,ij->k', T, dg)
    Hm = 0.5 * (Hm + Hm.T)
    Hm -= np.diag(np.repeat(lam, 2))
    return np.linalg.eigvalsh(Hm)

def flow(L, n, dmax=0.01, tol=1e-6, maxit=30000, rec_every=200):
    """small-step gradient flow: each step rotates no spin by more than dmax rad (no jumping over barriers)."""
    hist = []
    for it in range(maxit):
        E, g, *_ = L.energy_grad(n)
        gp = g - np.sum(g * n, 1)[:, None] * n
        gm = np.sqrt(np.sum(gp * gp, 1)).max()
        if it % rec_every == 0: hist.append((it, E, float(np.linalg.norm(L.mest(n)))))
        if gm < tol * L.w2: break
        n = n - (dmax / gm) * gp if gm * 0.1 / L.w2 > dmax else n - (0.1 / L.w2) * gp
        n /= np.linalg.norm(n, axis=1)[:, None]
    hist.append((it, E, float(np.linalg.norm(L.mest(n)))))
    return n, E, it, hist

def stage_hessian(f):
    for nm in ['24cell', '600cell']:
        for R in [0.5, 1.0, 2 ** 0.5, 2.0, 3.0]:
            L = build(nm); L.calibrate(R)
            res = []
            for lab, m in (('3-fold', None), ('generic', np.array([0.3, 0.5, 0.8]))):
                if m is None:
                    m = [v for o, v in axes(L) if o == 3][0]
                ev = hessian(L, L.hopf(m))
                neg = ev[ev < -1e-6 * L.w2]; zero = np.sum(np.abs(ev) <= 1e-6 * L.w2)
                res.append(f"m={lab}: lowest eigs {np.array2string(ev[:6], precision=3)}; #neg={len(neg)} #zero={zero}")
            f.write(f"[{nm}] R={R:.3f}: " + ' | '.join(res) + "\n"); f.flush()

def stage_flow(f):
    res = {}
    names = sys.argv[2].split(',') if len(sys.argv) > 2 else ['24cell', '600cell', 'orb600', 'rand600', 'orb1440', 'rand2400']
    Rs = [float(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else [0.5, 1.0, 2.0]
    for nm in names:
        L = build(nm)
        for R in Rs:
            L.calibrate(R)
            m = [v for o, v in axes(build('600cell') if nm != '24cell' else L) if o == 3][0]
            n0 = L.hopf(m); E0, *_ = L.energy_grad(n0)
            n0 = n0 + 1e-3 * np.random.default_rng(7).normal(size=n0.shape)   # 0.1% noise (ASSUMED)
            n, E, it, hist = flow(L, n0 / np.linalg.norm(n0, axis=1)[:, None])
            A = np.linalg.norm(L.mest(n))
            verdict = 'UNWOUND (A<0.2)' if A < 0.2 else ('Hopf-like local minimum kept' if A > 0.8 else 'partially deformed')
            f.write(f"[{nm}] N={L.N} R={R}: E_Hopf={E0:.3f} (Ward {16*np.pi**2*(R+1/R):.3f}) -> E={E:.3f} after {it} steps, A={A:.3f}: {verdict}\n"); f.flush()
            res[f"{nm}_R{R}"] = hist
    json.dump(res, open(f"{OUT}/flow_{'_'.join(names)}.json", 'w'))


def stage_landscape_orb(f):
    """landscape on exactly right-2I-symmetric refinements (symmetrised hull graph)."""
    ms = fib_s2(1500); ax = axes(build('600cell'))
    names = sys.argv[2].split(',') if len(sys.argv) > 2 else ['orb600', 'orb1440', 'orb7200']
    for nm in names:
        t0 = time.time(); L = build(nm); L.calibrate(1.0); El = landscape(L, ms); Et = El.sum(1)
        hp = harmonic_power(ms, Et); mins = local_minima(ms, Et); kinds = {}
        for k in mins:
            o, c = classify(ms[k], ax); kinds[(o, round(c, 2))] = kinds.get((o, round(c, 2)), 0) + 1
        Ea = {o: L.w2 * L.raw(L.hopf(v))[0] + L.w4 * L.raw(L.hopf(v))[1] for o, v in ax}
        f.write(f"[{nm}] N={L.N} edges={len(L.E)} tris={len(L.T)} (right-2I-symmetrised hull graph) R=1: E2 range {np.ptp(El[:,0]):.2e}; "
                f"E4 range {np.ptp(El[:,1]):.4f}; rel anisotropy {np.ptp(Et)/Et.mean():.3e}; "
                f"E at axes {{{', '.join(f'{o}-fold: {e:.4f}' for o, e in sorted(Ea.items()))}}}; minima {len(mins)} {kinds}\n    harmonic power: "
                + ' '.join(f"{l}:{p:.1e}" for l, p in hp) + f"  ({time.time()-t0:.0f}s)\n"); f.flush()

def rigid_track(L, ms_grid, Egrid, Hs, nth=360, cycles=1):
    """quasi-static rigid-knot model: axis m on S^2 in landscape E(m) (exact Hopf map at each m)
    plus -H m.e(theta), e rotating in the x-z plane.  Local-minimum tracking by projected descent."""
    def Ef(m):
        a, b = L.raw(L.hopf(m)); return L.w2 * a + L.w4 * b
    def grad(m, h=1e-5):
        g = np.zeros(3)
        for k in range(3):
            d = np.zeros(3); d[k] = h
            g[k] = (Ef((m + d) / np.linalg.norm(m + d)) - Ef((m - d) / np.linalg.norm(m - d))) / (2 * h)
        return g
    out = {}
    for H in Hs:
        th = np.concatenate([np.linspace(0, 2 * np.pi * cycles, nth * cycles), np.linspace(2 * np.pi * cycles, 0, nth * cycles)])
        m = np.array([1.0, 0, 0]); traj = []
        for t in th:
            e = np.array([np.cos(t), 0, np.sin(t)])
            F = lambda x: Ef(x) - H * (x @ e)
            Fm = F(m); step = 0.05
            for _ in range(300):   # projected descent with Armijo backtracking on the sphere
                g = grad(m) - H * e; g -= (g @ m) * m; gn = np.linalg.norm(g)
                if gn < 1e-7 * (1 + H + abs(Fm)): break
                step = min(step * 2, 0.05 / gn)       # never rotate the axis by more than 0.05 rad per iteration
                while True:
                    mn = m - step * g; mn /= np.linalg.norm(mn); Fn = F(mn)
                    if Fn <= Fm - 1e-4 * step * gn * gn or step < 1e-12: break
                    step *= 0.5
                m, Fm = mn, Fn
            traj.append(m.copy())
        out[H] = (th, np.array(traj))
    return out

def stage_rigid_ramp(f):
    d = json.load(open(f"{OUT}/landscape.json")); res = {}
    names = sys.argv[2].split(',') if len(sys.argv) > 2 else ['24cell', '600cell']
    nth = int(sys.argv[3]) if len(sys.argv) > 3 else 180
    for nm in names:
        L = build(nm); L.calibrate(1.0)
        Et = np.array(d['res'][nm]['E2']) + np.array(d['res'][nm]['E4'])
        dE = Et.max() - Et.min()
        Hs = [x * dE for x in (0.3, 1, 3, 30)]
        tr = rigid_track(L, None, None, Hs, nth=nth)
        for H, (th, M) in tr.items():
            phi = np.unwrap(np.arctan2(M[:, 2], M[:, 0]))
            dphi = np.abs(np.diff(phi)); dth = np.abs(np.diff(th)).max()
            jumps = int(np.sum(dphi > 5 * dth))
            lag = np.degrees(np.abs(np.angle(np.exp(1j * (phi - th)))))
            half = len(th) // 2
            hyst = float(np.degrees(np.max(np.abs(np.interp(th[:half], th[half:][::-1], phi[half:][::-1]) - phi[:half]))))
            f.write(f"[{nm}] H/dE={H/dE:.1f}: jumps (step>5x drive step) fwd+back = {jumps}; max lag {lag.max():.1f} deg; "
                    f"max fwd/back hysteresis {hyst:.1f} deg; out-of-plane |m_y| max {np.abs(M[:,1]).max():.3f}\n")
            res[f"{nm}_{H/dE:.1f}"] = dict(th=th.tolist(), phi=phi.tolist())
        f.flush()
    json.dump(res, open(f"{OUT}/rigid_ramp_{'_'.join(names)}.json", 'w'))

def stage_field_ramp(f):
    res = {}
    for nm in ['24cell', '600cell']:
        for R in [1.0]:
            L = build(nm); L.calibrate(R)
            d = json.load(open(f"{OUT}/landscape.json"))
            Et = np.array(d['res'][nm]['E2']) + np.array(d['res'][nm]['E4']); dE = Et.max() - Et.min()
            for Hrel in (1.0, 10.0):
                H = Hrel * max(dE, 1e-3)
                nth = 90
                th = np.concatenate([np.linspace(0, 2 * np.pi, nth), np.linspace(2 * np.pi, 0, nth)])
                n = L.hopf([1, 0, 0]); rec = []
                for t in th:
                    e = np.array([np.cos(t), 0, np.sin(t)])
                    n, E, it, gn = relax(L, n, H, e, tol=1e-6, maxit=4000)
                    me = L.mest(n); rec.append([t, E, *me])
                rec = np.array(rec)
                phi = np.unwrap(np.arctan2(rec[:, 4], rec[:, 2]))
                A = np.linalg.norm(rec[:, 2:5], axis=1)
                dphi = np.abs(np.diff(phi)); dth = 2 * np.pi / (nth - 1)
                f.write(f"[{nm}] R={R} full-field ramp H={H:.3e} (H/dE={Hrel}): A range {A.min():.3f}..{A.max():.3f}; "
                        f"max step {np.degrees(dphi.max()):.1f} deg vs drive step {np.degrees(dth):.1f}; jumps>5x {int(np.sum(dphi>5*dth))}; "
                        f"final total phi {np.degrees(phi[nth-1]-phi[0]):.0f} deg\n")
                res[f"{nm}_R{R}_H{Hrel}"] = rec.tolist(); f.flush()
    json.dump(res, open(f"{OUT}/field_ramp.json", 'w'))

def stage_plots(f):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    d = json.load(open(f"{OUT}/landscape.json")); ms = np.array(d['ms'])
    fig, axs = plt.subplots(1, 4, figsize=(18, 4.2))
    th = np.degrees(np.arccos(ms[:, 2])); ph = np.degrees(np.arctan2(ms[:, 1], ms[:, 0]))
    for ax, nm in zip(axs, ['24cell', '600cell', 'rand2400', 'rand9600']):
        E = np.array(d['res'][nm]['E2']) + np.array(d['res'][nm]['E4'])
        sc = ax.scatter(ph, 90 - th, c=E - E.mean(), s=6, cmap='coolwarm')
        plt.colorbar(sc, ax=ax); ax.set_title(f"{nm}: E(m)-<E>, rigid Hopf, R=1")
        ax.set_xlabel('axis longitude (deg)'); ax.set_ylabel('axis latitude (deg)')
    fig.tight_layout(); p1 = f"{OUT}/hopfion_hypersphere_landscape.png"; fig.savefig(p1, dpi=110)
    import glob
    r = {}
    for fn in glob.glob(f"{OUT}/rigid_ramp_*.json"): r.update(json.load(open(fn)))
    if r:
        fig, axs = plt.subplots(1, 3, figsize=(16, 4.2))
        for ax, nm in zip(axs, ['24cell', '600cell', 'rand2400']):
            for k, v in r.items():
                if k.startswith(nm + '_'):
                    t = np.degrees(np.array(v['th'])); p = np.degrees(np.array(v['phi']))
                    h = len(t) // 2
                    l, = ax.plot(t[:h], p[:h], lw=1.2, label='H/dE=' + k.split('_')[1] + ' fwd')
                    ax.plot(t[h:], p[h:], lw=1, ls='--', color=l.get_color())
            ax.plot([0, 360], [0, 360], color='k', lw=0.5)
            ax.set_title(f"{nm}: rigid knot axis vs rotating field (solid fwd, dashed back)", fontsize=9); ax.set_xlabel('field angle (deg)'); ax.set_ylabel('knot axis angle (deg)'); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(f"{OUT}/hopfion_hypersphere_ramp.png", dpi=110)
    if os.path.exists(f"{OUT}/field_ramp.json"):
        r = json.load(open(f"{OUT}/field_ramp.json"))
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
        for k, v in r.items():
            v = np.array(v); phi = np.unwrap(np.arctan2(v[:, 4], v[:, 2]))
            axs[0].plot(np.degrees(v[:, 0]), np.degrees(phi), label=k, lw=1)
            axs[1].plot(np.degrees(v[:, 0]), np.linalg.norm(v[:, 2:5], axis=1), label=k, lw=1)
        axs[0].set_xlabel('field angle (deg)'); axs[0].set_ylabel('knot axis angle (deg)'); axs[0].legend(fontsize=7)
        axs[1].set_xlabel('field angle (deg)'); axs[1].set_ylabel('Hopf alignment A'); axs[1].set_title('full-field relaxation')
        fig.tight_layout(); fig.savefig(f"{OUT}/hopfion_hypersphere_fieldramp.png", dpi=110)
    f.write("plots written\n")

if __name__ == '__main__':
    st = sys.argv[1]
    with open(f"{OUT}/{st}{'_' + '_'.join(sys.argv[2:]) if len(sys.argv) > 2 else ''}.txt", 'w') as f:
        t0 = time.time()
        globals()['stage_' + st](f)
        f.write(f"# stage {st} done in {time.time()-t0:.1f}s\n")
    pass
