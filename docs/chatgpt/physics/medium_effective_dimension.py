#!/usr/bin/env python3
"""PHY-78 (2026-12-05): does the effective dimension SEEN BY THE MEDIUM run with scale?

Honesty point (stated up front): the bare cubic lattice graph is trivially 3-dimensional at large scales and its
heat kernel already "runs" at short scales (lattice artefact: d_s(s) -> 0 as s -> 0). So every medium number below is
compared against the bare lattice at the SAME diffusion time s:  Delta d_s(s) = d_s^medium(s) - d_s^bare(s).

Estimators (DERIVED definitions, standard):
  spectral dimension   d_s(s) = -2 dlnP/dlns,  P(s) = Tr exp(-s H)/N  (heat-kernel return probability of operator H)
                        computed by stochastic Lanczos quadrature (Hutchinson vectors), checked against exact sums.
  Hausdorff dimension  d_H from mass-radius M(r) ~ r^d_H on the defect network / cluster (periodic min-image).
  correlator           G(r) ~ r^-(d-2+eta) at criticality (anomalous dimension, NOT a change of d).
Operators "seen by the medium" (ASSUMED choices, declared once, not tuned):
  stiffness Laplacian   bond conductance w_ij = (1 + s_i.s_j)/2 in [0,1]  (excitations hop easily along aligned bonds)
  CP1 covariant Laplac. spinon of the PHY-76 two-component medium hopping with U_ij = z_i^dag z_j (|U|^2=(1+n.n)/2):
                        sees the emergent gauge field a = Im z^dag dz (Berry phase / skyrmion flux)
  charge-1 covariant    probe charge in the compact-U(1) string-net, links e^{i theta}
Media: GP fluid (3D XY proxy), PHY-76 two-component medium (3D O(3)/CP1 proxy, hedgehogs allowed and the PHY-76
hedgehog-suppressed MV variant), PHY-72 compact U(1) 4D (string-net). Phases at K/Kc = 0.66, 1, 1.54 (beta ratio 0.79,1,1.29).
Validation: 3D lattice, 2D slab, random-walk path, percolation cluster at p_c.
Kaluza-Klein: heat kernel on Z^3 x C_Nc; lattice Maxwell polarisation content on R^3 x S^1.
CITED inputs (all fetched 2026-12-05, see doc): p_c(site, sc) = 0.3116077; perc. 3D d_f = 2.52293, d_s = 1.32(6);
K_c(XY) = 0.45420; K_c(Heisenberg) = 0.6930; beta_T(compact U(1)) = 1.0111331; Delta_phi(XY) = 0.519088.
Usage: medium_effective_dimension.py {valid,xy,o3,o3s,u1,kk,report,all} [--quick]. NumPy+SciPy. Fixed seeds.
"""
import numpy as np, json, os, sys, time, argparse
import scipy.sparse as sp
import scipy.sparse.csgraph as csg
from scipy.spatial import cKDTree
from scipy.special import ive

OUT = os.environ.get("MED_OUT", "/workspace/phy78/runs")
HERE = os.path.dirname(os.path.abspath(__file__))
TP = 2 * np.pi
CITED = dict(pc_site_sc=0.3116077, perc3d_df=2.52293, perc3d_ds=1.32, perc3d_ds_err=0.06, perc_ds_AO=4 / 3,
             Kc_XY=0.45420, Kc_O3=0.6930, betaT_U1=1.0111331, Dphi_XY=0.519088,
             CDT_ds_fit="D_S(sigma)=4.02-119/(54+sigma) -> 4.02 (large), 1.80 (sigma->0)")
RATIOS = (0.66, 1.0, 1.54)


def save(name, obj):
    os.makedirs(OUT, exist_ok=True); p = os.path.join(OUT, name)
    with open(p + ".tmp", "w") as f: json.dump(obj, f, default=float, indent=1)
    os.replace(p + ".tmp", p)


def load(name):
    p = os.path.join(OUT, name)
    return json.load(open(p)) if os.path.exists(p) else None


def wrap(a): return (a + np.pi) % TP - np.pi


# ------------------------------------------------------------------ graphs and operators
def lattice_edges(shape, periodic=None):
    shape = tuple(shape); d = len(shape); periodic = periodic or (True,) * d
    idx = np.arange(int(np.prod(shape))).reshape(shape); I, J, A = [], [], []
    for ax in range(d):
        if periodic[ax]:
            if shape[ax] < 3: raise ValueError("periodic axis needs >=3")
            I.append(idx.ravel()); J.append(np.roll(idx, -1, ax).ravel()); A.append(np.full(idx.size, ax))
        else:
            sl = [slice(None)] * d; sl[ax] = slice(0, shape[ax] - 1); s2 = list(sl); s2[ax] = slice(1, None)
            I.append(idx[tuple(sl)].ravel()); J.append(idx[tuple(s2)].ravel()); A.append(np.full(idx[tuple(sl)].size, ax))
    return np.concatenate(I), np.concatenate(J), np.concatenate(A)


def build_op(N, i, j, w):
    """H = sum_bonds |w| (|psi_i|^2+|psi_j|^2) - w psi_i^* psi_j - c.c.  (PSD; w real -> weighted graph Laplacian)."""
    w = np.asarray(w); aw = np.abs(w)
    diag = np.bincount(i, aw, N) + np.bincount(j, aw, N)
    H = sp.coo_matrix((np.concatenate([-w, -np.conj(w)]), (np.concatenate([i, j]), np.concatenate([j, i]))), shape=(N, N)).tocsr()
    return (H + sp.diags(diag)).tocsr()


def slq(H, s_grid, nv=24, m=150, seed=0):
    """P(s) = Tr exp(-sH)/N estimated as the average LOCAL return probability <i|exp(-sH)|i> over nv uniformly random
    sites i, each computed by Lanczos (Gauss) quadrature started from the unit vector e_i. Unbiased for the trace/N; the
    spread is the physical site-to-site variation (zero for a homogeneous lattice). Hutchinson +-1 vectors were tried
    first and rejected: their variance ~ sqrt(P(2s)/N)/P(s) is 10-20 % at the largest s used here."""
    N = H.shape[0]; rng = np.random.default_rng(seed); cplx = np.iscomplexobj(H.data)
    m = min(m, N - 1); Ps = []; lmin = np.inf
    sites = rng.choice(N, min(nv, N), replace=False)
    for site in sites:
        v = np.zeros(N, complex if cplx else float); v[site] = 1.0
        V = np.zeros((m, N), complex if cplx else float); al = np.zeros(m); be = np.zeros(m)
        V[0] = v; k_used = m
        for k in range(m):
            w = H @ V[k]
            al[k] = np.real(np.vdot(V[k], w))
            w = w - al[k] * V[k] - (be[k - 1] * V[k - 1] if k > 0 else 0)
            w = w - V[:k + 1].T @ (V[:k + 1].conj() @ w)            # full re-orthogonalisation
            if k == m - 1: break
            be[k] = np.linalg.norm(w)
            if be[k] < 1e-10: k_used = k + 1; break
            V[k + 1] = w / be[k]
        T = np.diag(al[:k_used]) + np.diag(be[:k_used - 1], 1) + np.diag(be[:k_used - 1], -1)
        th, U = np.linalg.eigh(T); tau2 = U[0] ** 2
        lmin = min(lmin, th[0])
        Ps.append(np.array([np.sum(tau2 * np.exp(-s * th)) for s in s_grid]))
    Ps = np.array(Ps)
    return Ps.mean(0), Ps, float(lmin)


def ds_curve(s, P, P0=0.0):
    """d_s(s) = -2 dln(P-P0)/dlns, central differences on the log grid."""
    y = np.log(np.maximum(P - P0, 1e-300)); x = np.log(s)
    return -2 * np.gradient(y, x)


def exact_torus_P(s, shape, periodic=None):
    """exact heat-kernel trace for the bare (hyper)cubic lattice, periodic or open axes."""
    periodic = periodic or (True,) * len(shape); P = np.ones_like(s)
    for n, per in zip(shape, periodic):
        if per: lam = 2 - 2 * np.cos(TP * np.arange(n) / n)
        else: lam = 2 - 2 * np.cos(np.pi * np.arange(n) / n)     # open chain (Neumann) eigenvalues
        P = P * np.exp(-np.outer(s, lam)).mean(1)
    return P


def bare_ds(s, d): return ds_curve(s, ive(0, 2 * s) ** d)     # infinite Z^d lattice (exact)


def at(s, y, targets):
    return {float(t): (float(np.interp(np.log(t), np.log(s), y)) if s[0] <= t <= s[-1] else None) for t in targets}


# ------------------------------------------------------------------ cluster / defect-network geometry
def components(Nn, i, j):
    A = sp.coo_matrix((np.ones(len(i)), (i, j)), shape=(Nn, Nn)).tocsr(); A = ((A + A.T) > 0).astype(float)
    deg = np.asarray(A.sum(1)).ravel()
    nc, lab = csg.connected_components(A, directed=False)
    return A, deg, lab


def mass_radius(coords, L, radii, ncent=300, seed=0, periodic=True):
    tree = cKDTree(coords, boxsize=L if periodic else None)
    rng = np.random.default_rng(seed); c = coords[rng.choice(len(coords), min(ncent, len(coords)), replace=False)]
    M = np.array([tree.query_ball_point(c, r, return_length=True).mean() for r in radii])
    return M


def slope(x, y):
    x, y = np.log(np.asarray(x, float)), np.log(np.asarray(y, float)); ok = np.isfinite(y)
    if ok.sum() < 2: return None
    return float(np.polyfit(x[ok], y[ok], 1)[0])


def network_dims(Nn, i, j, coords, L, d, tag, sgrid=None, m=200, nv=24):
    """d_H (mass-radius) and d_s (graph Laplacian heat kernel) of the largest connected defect cluster."""
    out = dict(tag=tag, n_segments=int(len(i)))
    if len(i) == 0:
        out.update(n_nodes=0, largest=0); return out
    A, deg, lab = components(Nn, i, j)
    used = deg > 0; labs, cnt = np.unique(lab[used], return_counts=True)
    big = labs[np.argmax(cnt)]; nodes = np.where(lab == big)[0]
    out.update(n_nodes=int(used.sum()), n_clusters=int(len(labs)), largest=int(len(nodes)),
               frac_in_largest=float(len(nodes) / used.sum()), mean_degree_largest=float(deg[nodes].mean()))
    radii = np.array([1.6, 2.2, 3.1, 4.3, 6.1, 8.6, 12.1, 17.1]); radii = radii[radii <= L / 3]   # non-integer: avoids shell jumps
    if len(nodes) >= 30:
        M = mass_radius(coords[nodes].astype(float), L, radii)
        out['M_r'] = dict(zip([float(r) for r in radii], [float(x) for x in M]))
        sel = (radii >= 2) & (radii <= L / 4)
        out['dH_fit_r2_to_L4'] = slope(radii[sel], M[sel]) if sel.sum() >= 2 else None
        out['dH_local'] = {float(radii[k]): slope(radii[k:k + 2], M[k:k + 2]) for k in range(len(radii) - 1)}
        sub = A[nodes][:, nodes].tocoo(); msk = sub.row < sub.col
        H = build_op(len(nodes), sub.row[msk], sub.col[msk], np.ones(msk.sum()))
        sgrid = np.geomspace(0.5, 2000, 60) if sgrid is None else sgrid
        P, _, _ = slq(H, sgrid, nv=nv, m=min(m, len(nodes) - 1), seed=1)
        P0 = 1.0 / len(nodes); dsc = ds_curve(sgrid, P, P0)
        valid = (P - P0) > 5 * P0
        out['ds_at'] = {k: (v if (v is not None and valid[np.argmin(abs(sgrid - k))]) else None) for k, v in at(sgrid, dsc, (2, 8, 32, 128, 512)).items()}
        out['s_valid_max'] = float(sgrid[valid].max()) if valid.any() else None
        if valid.any():
            hi = min(512.0, out['s_valid_max']); sel = (sgrid >= 8) & (sgrid <= hi)
            out['ds_fit_s8_to_%s' % ('512' if hi == 512.0 else 'smax')] = (-2 * slope(sgrid[sel], (P - P0)[sel])) if sel.sum() >= 3 else None
            out['ds_fit_range'] = [8.0, float(hi)]
    return out


# ------------------------------------------------------------------ Monte Carlo media
def mc_xy(L, K, therm, nconf, gap, seed, delta=1.0):
    rng = np.random.default_rng(seed); th = np.zeros((L, L, L))
    par = np.indices((L, L, L)).sum(0) % 2; masks = [par == 0, par == 1]; confs = []; acc = []
    for sw in range(therm + nconf * gap):
        for msk in masks:
            hc = sum(np.cos(np.roll(th, s, a)) for a in range(3) for s in (1, -1))
            hs = sum(np.sin(np.roll(th, s, a)) for a in range(3) for s in (1, -1))
            prop = th + rng.uniform(-delta, delta, th.shape)
            dE = -K * (hc * (np.cos(prop) - np.cos(th)) + hs * (np.sin(prop) - np.sin(th)))
            ok = msk & (rng.random(th.shape) < np.exp(np.minimum(0, -dE)))
            th = np.where(ok, prop, th); acc.append(ok.sum() / msk.sum())
            phi = np.arctan2(hs, hc); th = np.where(msk, wrap(2 * phi - th), th)        # over-relaxation (1x, odd)
        if sw >= therm and (sw - therm) % gap == gap - 1: confs.append(th.copy())
    return confs, float(np.mean(acc))


def rand_unit(shape, rng):
    v = rng.standard_normal(shape + (3,)); return v / np.linalg.norm(v, axis=-1, keepdims=True)


def mc_o3(L, K, therm, nconf, gap, seed, step=0.6, suppress=False):
    rng = np.random.default_rng(seed); n = np.zeros((L, L, L, 3)); n[..., 2] = 1
    if suppress:
        sys.path.insert(0, HERE); from single_medium_battery import fluxes, hedgehogs
        idx = np.indices((L, L, L)); par = (idx[0] % 2) * 4 + (idx[1] % 2) * 2 + (idx[2] % 2); masks = [par == s for s in range(8)]
    else:
        par = np.indices((L, L, L)).sum(0) % 2; masks = [par == 0, par == 1]
    confs = []; acc = []
    for sw in range(therm + nconf * gap):
        for msk in masks:
            h = sum(np.roll(n, s, a) for a in range(3) for s in (1, -1))
            prop = n + step * rng.standard_normal(n.shape); prop /= np.linalg.norm(prop, axis=-1, keepdims=True)
            dE = -K * np.einsum('...i,...i', prop - n, h)
            ok = msk & (rng.random(msk.shape) < np.exp(np.minimum(0, -dE)))
            if suppress:
                new = np.where(ok[..., None], prop, n)
                Q = np.abs(np.rint(hedgehogs(fluxes(new)))) > 0.5; bad = np.zeros_like(Q)
                for dx in (0, 1):
                    for dy in (0, 1):
                        for dz in (0, 1): bad |= np.roll(np.roll(np.roll(Q, dx, 0), dy, 1), dz, 2)
                ok &= ~bad
            n = np.where(ok[..., None], prop, n); acc.append(ok.sum() / msk.sum())
            if not suppress:                                                  # over-relaxation (energy-preserving)
                hn = h / np.maximum(np.linalg.norm(h, axis=-1, keepdims=True), 1e-12)
                ref = 2 * np.einsum('...i,...i', n, hn)[..., None] * hn - n
                n = np.where(msk[..., None], ref, n)
        if sw >= therm and (sw - therm) % gap == gap - 1: confs.append(n.copy())
    return confs, float(np.mean(acc))


def plaquette_vortex_edges(phase, L):
    """vortex segments of a 3D phase field: plaquette winding -> dual link joining cubes x and x - c_hat."""
    idx = np.arange(L ** 3).reshape(L, L, L); I, J = [], []; nv = 0
    for c in range(3):
        a, b = (c + 1) % 3, (c + 2) % 3
        d1 = wrap(np.roll(phase, -1, a) - phase); d2 = wrap(np.roll(np.roll(phase, -1, a), -1, b) - np.roll(phase, -1, a))
        d3 = wrap(np.roll(phase, -1, b) - np.roll(np.roll(phase, -1, a), -1, b)); d4 = wrap(phase - np.roll(phase, -1, b))
        q = np.rint((d1 + d2 + d3 + d4) / TP); sel = q != 0; nv += int(np.abs(q).sum())
        I.append(idx[sel]); J.append(np.roll(idx, 1, c)[sel])
    return np.concatenate(I), np.concatenate(J)


def corr_axis(field_unit, rmax):
    """G(r) = <s(x).s(x+r e_a)> averaged over axes; field_unit (..., ncomp)."""
    return np.array([np.mean([np.einsum('...i,...i', field_unit, np.roll(field_unit, -r, a)).mean() for a in range(3)]) for r in range(rmax + 1)])


def medium_spectral(N, i, j, w, s, nv=48, m=150, seed=0):
    H = build_op(N, i, j, w); P, Ps, lmin = slq(H, s, nv=nv, m=m, seed=seed)
    if np.iscomplexobj(H.data):                       # covariant operators can be gapped: get the true band bottom
        from scipy.sparse.linalg import eigsh
        lmin = float(eigsh(H, k=1, which='SA', tol=1e-6, maxiter=20000)[0][0])
    return P, lmin, Ps


def ds_boot(s, Ps, targets, ref=None, nb=200, seed=0):
    """bootstrap over probe sites: standard error of d_s(s) (or of d_s - ref) at the target s values."""
    rng = np.random.default_rng(seed); vals = []
    for _ in range(nb):
        P = Ps[rng.integers(0, len(Ps), len(Ps))].mean(0); d = ds_curve(s, P) - (0 if ref is None else ref)
        vals.append([v if v is not None else np.nan for v in at(s, d, targets).values()])
    e = np.nanstd(np.array(vals, float), 0)
    return {float(t): (None if not np.isfinite(x) else float(x)) for t, x in zip(targets, e)}


# ------------------------------------------------------------------ stages
S3 = np.geomspace(0.25, 40, 40)


def stage_valid(quick=False):
    out = {}
    # (V1) bare 3D torus: SLQ vs exact
    L = 16 if quick else 32; s = np.geomspace(0.25, L * L / 40, 30)
    i, j, _ = lattice_edges((L, L, L)); H = build_op(L ** 3, i, j, np.ones(len(i)))
    P, Ps, _ = slq(H, s); Pex = exact_torus_P(s, (L, L, L))
    out['V1_cubic'] = dict(L=L, max_rel_err_P=float(np.max(np.abs(P / Pex - 1))), ds_slq=at(s, ds_curve(s, P), (1, 4, 16)),
                           ds_exact=at(s, ds_curve(s, Pex), (1, 4, 16)), ds_bare_inf=at(s, bare_ds(s, 3), (1, 4, 16)))
    print("V1", out['V1_cubic'], flush=True)
    # (V2) slab: L x L x 4, open in thickness
    Ls = 48 if quick else 96; s2 = np.geomspace(0.25, Ls * Ls / 40, 40); shp = (Ls, Ls, 4); per = (True, True, False)
    i, j, _ = lattice_edges(shp, per); H = build_op(int(np.prod(shp)), i, j, np.ones(len(i)))
    P, _, _ = slq(H, s2); Pex = exact_torus_P(s2, shp, per)
    out['V2_slab'] = dict(shape=shp, max_rel_err_P=float(np.max(np.abs(P / Pex - 1))), ds_slq=at(s2, ds_curve(s2, P), (0.5, 2, 8, 32, 128)),
                          ds_exact=at(s2, ds_curve(s2, Pex), (0.5, 2, 8, 32, 128)))
    print("V2", out['V2_slab'], flush=True)
    # (V3) random-walk path: Hausdorff 2
    rng = np.random.default_rng(3); Nst = 50000 if quick else 200000
    steps = np.zeros((Nst, 3), int); ax = rng.integers(0, 3, Nst); steps[np.arange(Nst), ax] = rng.choice([-1, 1], Nst)
    path = np.unique(np.cumsum(steps, 0), axis=0)
    radii = np.array([4, 6, 8, 12, 16, 24, 32, 48, 64])
    M = mass_radius(path.astype(float), None, radii, periodic=False)
    out['V3_rw'] = dict(steps=Nst, distinct=int(len(path)), M_r=dict(zip(radii.tolist(), M.tolist())),
                        dH_fit=slope(radii[radii <= 24], M[radii <= 24]), dH_fit_range=[4, 24], dH_fit_all=slope(radii, M), dH_local={int(radii[k]): slope(radii[k:k + 2], M[k:k + 2]) for k in range(len(radii) - 1)})
    print("V3", out['V3_rw'], flush=True)
    # (V4) percolation cluster at p_c (CITED p_c), largest cluster: d_H and d_s
    Lp = 40 if quick else 72; res = []
    for seed in (range(1) if quick else range(3)):
        rng = np.random.default_rng(100 + seed); occ = rng.random((Lp, Lp, Lp)) < CITED['pc_site_sc']
        i, j, _ = lattice_edges((Lp, Lp, Lp)); keep = occ.ravel()[i] & occ.ravel()[j]
        coords = np.stack(np.unravel_index(np.arange(Lp ** 3), (Lp,) * 3), 1)
        r = network_dims(Lp ** 3, i[keep], j[keep], coords, Lp, 3, "perc", sgrid=np.geomspace(0.5, 3000, 60), m=220, nv=24 if quick else 128)
        res.append(r); print("V4", seed, {k: r.get(k) for k in ('largest', 'dH_fit_r2_to_L4', 'ds_at')}, flush=True)
    out['V4_perc'] = dict(L=Lp, runs=res)
    save("valid.json", out); return out


def medium_block(tag, confs, L, kind):
    """spectral + network + correlator measurements on a list of configurations of a 3D medium."""
    i, j, ax = lattice_edges((L, L, L)); s = np.geomspace(0.25, L * L / 40, 32); N = L ** 3
    rows = dict(stiff=[], cp1=[]); nets = []; G = []; lm = dict(stiff=[], cp1=[]); allP = dict(stiff=[], cp1=[])
    for c, cf in enumerate(confs):
        if kind == 'xy':
            u = np.stack([np.cos(cf), np.sin(cf)], -1); phase = cf
        else:
            u = cf; phase = np.arctan2(cf[..., 1], cf[..., 0])
        uf = u.reshape(N, -1); dot = np.einsum('ij,ij->i', uf[i], uf[j])
        P, lmin, Ps = medium_spectral(N, i, j, (1 + dot) / 2, s, seed=c); rows['stiff'].append(P); lm['stiff'].append(lmin); allP['stiff'].append(Ps)
        if kind == 'o3':
            th = np.arccos(np.clip(uf[:, 2], -1, 1)); ph = np.arctan2(uf[:, 1], uf[:, 0])
            z = np.stack([np.cos(th / 2), np.exp(1j * ph) * np.sin(th / 2)], 1)
            U = np.einsum('ij,ij->i', z[i].conj(), z[j])
            P, lmin, Ps = medium_spectral(N, i, j, U, s, seed=c); rows['cp1'].append(P); lm['cp1'].append(lmin); allP['cp1'].append(Ps)
        if c == 0:
            I, J = plaquette_vortex_edges(phase, L)
            coords = np.stack(np.unravel_index(np.arange(N), (L,) * 3), 1)
            nets.append(network_dims(N, I, J, coords, L, 3, tag + "_vortex"))
        G.append(corr_axis(u, L // 2))
    res = dict(tag=tag, L=L, nconf=len(confs), s=s.tolist())
    ref = ds_curve(s, exact_torus_P(s, (L, L, L)))
    targets = (0.5, 1, 2, 4, 8, 16, 32)
    for op in ('stiff', 'cp1'):
        if not rows[op]: continue
        P = np.mean(rows[op], 0); dsm = ds_curve(s, P)
        res[op] = dict(ds=at(s, dsm, targets), ds_minus_bare=at(s, dsm - ref, targets), ds_err=ds_boot(s, np.concatenate(allP[op]), targets),
                       lmin_ritz=float(np.min(lm[op])),
                       P_s4=float(np.interp(4, s, P)), P_s4_bare=float(np.interp(4, s, exact_torus_P(s, (L, L, L)))))
        # effective diffusion constant: match P(s) to the bare curve P0(D s)
        P0 = exact_torus_P(s * 1.0, (L, L, L)); Dgrid = np.linspace(0.05, 1.2, 231)
        res[op]['D_eff_match'] = float(Dgrid[np.argmin([np.sum((np.log(exact_torus_P(D * s, (L, L, L))) - np.log(P)) ** 2) for D in Dgrid])])
        if op == 'cp1':
            lam0 = float(np.min(lm[op])); dg = ds_curve(s, P * np.exp(s * lam0))
            res[op]['lambda0'] = lam0; res[op]['ds_gap_removed'] = at(s, dg, targets); res[op]['ds_gap_removed_minus_bare'] = at(s, dg - ref, targets)
        res[op]['ds_rescaled_minus_bare'] = at(s, dsm - ds_curve(s, exact_torus_P(res[op]['D_eff_match'] * s, (L, L, L))), targets)
    Gm = np.mean(G, 0); r = np.arange(len(Gm))
    res['G'] = Gm.tolist()
    rr = np.arange(2, L // 4 + 1); res['G_powerlaw_exponent_r2_to_L4'] = slope(rr, Gm[rr]) if np.all(Gm[rr] > 0) else None
    res['networks'] = nets
    return res


def stage_xy(quick=False):
    L = 16 if quick else 32; out = load("xy.json") or {}
    for rt in RATIOS:
        K = round(CITED['Kc_XY'] * rt, 4); key = "K%.4f" % K
        if key in out: continue
        t0 = time.time(); confs, acc = mc_xy(L, K, 300 if quick else 1500, 2 if quick else 4, 100 if quick else 300, seed=int(K * 1e4))
        r = medium_block("xy_" + key, confs, L, 'xy'); r.update(K=K, ratio=rt, acc=acc, m=float(np.mean([abs(np.exp(1j * c).mean()) for c in confs])), sec=time.time() - t0)
        out[key] = r; save("xy.json", out); print("XY", key, json.dumps({k: r[k] for k in ('m', 'stiff', 'G_powerlaw_exponent_r2_to_L4', 'networks')})[:1500], flush=True)
    return out


def stage_o3(quick=False, suppress=False):
    name = "o3s.json" if suppress else "o3.json"; out = load(name) or {}
    L = (12 if quick else 16) if suppress else (16 if quick else 32)
    Ks = [0.2] if suppress else [round(CITED['Kc_O3'] * rt, 4) for rt in RATIOS]   # 0.2 = a PHY-76 scan value
    for K in Ks:
        key = "K%.4f" % K
        if key in out: continue
        t0 = time.time()
        confs, acc = mc_o3(L, K, (100 if quick else 600) if suppress else (300 if quick else 1500), 2 if quick else 3,
                           (50 if quick else 200) if suppress else (100 if quick else 300), seed=int(K * 1e4) + 7, suppress=suppress)
        r = medium_block(("o3s_" if suppress else "o3_") + key, confs, L, 'o3')
        sys.path.insert(0, HERE); from single_medium_battery import fluxes, hedgehogs
        r.update(K=K, acc=acc, suppress=suppress, m=float(np.mean([np.linalg.norm(c.reshape(-1, 3).mean(0)) for c in confs])),
                 hedgehog_density=float(np.mean([np.abs(np.rint(hedgehogs(fluxes(c)))).mean() for c in confs])), sec=time.time() - t0)
        out[key] = r; save(name, out); print("O3", key, json.dumps({k: r.get(k) for k in ('m', 'hedgehog_density', 'stiff', 'cp1', 'networks')})[:2000], flush=True)
    return out


def u1_monopole_edges(th, L):
    sys.path.insert(0, HERE); from string_net_photon_test import plaq, sh
    P = {}
    for mu in range(4):
        for nu in range(mu + 1, 4): P[(mu, nu)] = wrap(plaq(th, mu, nu))
    def p(a, b): return P[(a, b)] if a < b else -P[(b, a)]
    idx = np.arange(L ** 4).reshape((L,) * 4); I, J = [], []; tot = 0
    for (mu, nu, rho), sig in zip([(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)], (3, 2, 1, 0)):
        flux = (sh(p(nu, rho), mu) - p(nu, rho)) - (sh(p(mu, rho), nu) - p(mu, rho)) + (sh(p(mu, nu), rho) - p(mu, nu))
        M = np.rint(flux / TP); sel = M != 0; tot += int(np.abs(M).sum())
        I.append(idx[sel]); J.append(np.roll(idx, 1, sig)[sel])     # 3-cube shared by hypercubes x and x - sigma_hat
    return np.concatenate(I), np.concatenate(J), tot


def stage_u1(quick=False):
    sys.path.insert(0, HERE); from string_net_photon_test import sweep, plaq
    L = 6 if quick else 10; out = load("u1.json") or {}
    for rt in (0.79, 1.0, 1.29):
        beta = round(CITED['betaT_U1'] * rt, 4); key = "b%.4f" % beta
        if key in out: continue
        t0 = time.time(); rng = np.random.default_rng(int(beta * 1e4))
        start = "cold" if beta >= 1.0 else "hot"
        th = np.zeros((4,) + (L,) * 4) if start == "cold" else rng.uniform(-np.pi, np.pi, (4,) + (L,) * 4)
        X = np.indices((L,) * 4).sum(0) % 2; masks = [X == 0, X == 1]
        therm, nconf, gap = (100, 2, 30) if quick else (600, 3, 150); confs = []
        for k in range(therm + nconf * gap):
            sweep(th, beta, rng, masks)
            if k >= therm and (k - therm) % gap == gap - 1: confs.append(th.copy())
        N = L ** 4; i, j, ax = lattice_edges((L,) * 4); s = np.geomspace(0.25, L * L / 16, 28)
        Ps = []; nets = []; plq = []; lm = []; allPs = []
        for c, cf in enumerate(confs):
            w = np.exp(1j * cf.reshape(4, -1)[ax, i])
            P, lmin, Pss = medium_spectral(N, i, j, w, s, seed=c); Ps.append(P); lm.append(lmin); allPs.append(Pss)
            plq.append(float(np.mean([np.cos(plaq(cf, a, b)).mean() for a in range(4) for b in range(a + 1, 4)])))
            if c == 0:
                I, J, tot = u1_monopole_edges(cf, L)
                coords = np.stack(np.unravel_index(np.arange(N), (L,) * 4), 1)
                nets.append(network_dims(N, I, J, coords, L, 4, "u1_monopole")); nets[-1]['monopole_current_total'] = tot
        P = np.mean(Ps, 0); dsm = ds_curve(s, P); ref = ds_curve(s, exact_torus_P(s, (L,) * 4))
        lam0 = float(min(lm)); dg = ds_curve(s, P * np.exp(s * lam0))
        targets = (0.5, 1, 2, 4, 6)
        out[key] = dict(beta=beta, ratio=rt, L=L, start=start, plaquette=float(np.mean(plq)), lmin_ritz=float(min(lm)),
                        ds=at(s, dsm, targets), ds_err=ds_boot(s, np.concatenate(allPs), targets), ds_bare=at(s, ref, targets), ds_minus_bare=at(s, dsm - ref, targets),
                        lambda0=lam0, ds_gap_removed=at(s, dg, targets), ds_gap_removed_minus_bare=at(s, dg - ref, targets),
                        P_s2=float(np.interp(2, s, P)), P_s2_bare=float(np.interp(2, s, exact_torus_P(s, (L,) * 4))), networks=nets, sec=time.time() - t0)
        save("u1.json", out); print("U1", key, json.dumps(out[key])[:1500], flush=True)
    return out


def stage_kk(quick=False):
    out = {}
    s = np.geomspace(0.25, 400, 60)
    P3 = ive(0, 2 * s) ** 3
    for Nc in (8, 16):
        lam = 2 - 2 * np.cos(TP * np.arange(Nc) / Nc); Pc = np.exp(-np.outer(s, lam)).mean(1)
        ds = ds_curve(s, P3 * Pc)
        out['Nc%d' % Nc] = dict(ds=at(s, ds, (1, 2, 4, 8, 16, 32, 64, 128, 256)), crossover_s_est=float(Nc ** 2 / (TP ** 2) * 2))
    out['bare3'] = at(s, ds_curve(s, P3), (1, 4, 16, 64, 256)); out['bare4'] = at(s, ds_curve(s, ive(0, 2 * s) ** 4), (1, 4, 16, 64, 256))
    # numerical check on an actual 24^3 x 8 lattice (SLQ) vs product formula
    L, Nc = (12, 8) if quick else (24, 8); sh_ = (L, L, L, Nc); i, j, _ = lattice_edges(sh_)
    sn = np.geomspace(0.25, L * L / 40, 24); P, _, _ = slq(build_op(int(np.prod(sh_)), i, j, np.ones(len(i))), sn, nv=4)
    out['lattice_check'] = dict(shape=sh_, max_rel_err=float(np.max(np.abs(P / exact_torus_P(sn, sh_) - 1))), ds=at(sn, ds_curve(sn, P), (1, 4, 14)))
    # lattice Maxwell on Z^3 x C_Nc (4 spatial components, real-time classical): polarisation content of omega^2 modes
    Nc = 8; modes = []
    for n5 in (0, 1, 2):
        for kx in (TP / 64, TP / 32):
            k = np.array([kx, 0, 0, TP * n5 / Nc]); Kv = 1 - np.exp(1j * k)            # forward-difference symbols
            M = np.sum(np.abs(Kv) ** 2) * np.eye(4) - np.outer(Kv.conj(), Kv)           # curl^dag curl in momentum space
            w2, vec = np.linalg.eigh(M)
            pol = [dict(omega2=float(w2[a]), weight_3d_transverse=float(np.sum(np.abs(vec[1:3, a]) ** 2)),
                        weight_circle=float(abs(vec[3, a]) ** 2), weight_long=float(abs(vec[0, a]) ** 2)) for a in range(4)]
            modes.append(dict(n5=n5, kx=float(kx), KK_mass2=float(np.abs(Kv[3]) ** 2), modes=pol))
    out['maxwell_R3xS1'] = modes
    # little-group counting (DERIVED): massless spin-1 in D dims has D-2 dof; massless graviton D(D-3)/2
    out['counting'] = dict(maxwell_5D=3, split_4D="2 (photon A_mu) + 1 (scalar A_5 = Wilson line around circle)",
                           graviton_5D=5 * 2 // 2, split_4D_grav="2 (graviton h_mu_nu) + 2 (KK photon g_mu5) + 1 (radion g_55)")
    save("kk.json", out); print("KK", json.dumps(out)[:3000], flush=True); return out


# ------------------------------------------------------------------ report
def f(x, p="%.2f"):
    return "  -  " if x is None else (p % x)


def stage_report():
    V, X, O, OS, U, K = (load(n) for n in ("valid.json", "xy.json", "o3.json", "o3s.json", "u1.json", "kk.json"))
    Lr = []; p = Lr.append
    p("PHY-78 medium effective dimension — results (generated by medium_effective_dimension.py report)")
    p("CITED (fetched 2026-12-05): " + json.dumps(CITED))
    p("Convention: s = diffusion time (lattice units, length ~ sqrt(s)); d_s(s) = -2 dlnP/dlns; 'bare' = same lattice, no medium.")
    p("")
    if V:
        p("## Validation")
        v = V['V1_cubic']; p("V1 3D torus L=%d: SLQ max rel err of P = %.2e; d_s SLQ %s | exact %s | infinite-lattice %s" % (v['L'], v['max_rel_err_P'], v['ds_slq'], v['ds_exact'], v['ds_bare_inf']))
        v = V['V2_slab']; p("V2 slab %s (open thickness): SLQ err %.2e; d_s(s) SLQ %s | exact %s" % (v['shape'], v['max_rel_err_P'], v['ds_slq'], v['ds_exact']))
        v = V['V3_rw']; p("V3 random-walk path (%d steps, %d sites): d_H fit r=4..24 = %.3f (r=4..64: %.3f, finite-length roll-off); local %s" % (v['steps'], v['distinct'], v['dH_fit'], v['dH_fit_all'], v['dH_local']))
        for r in V['V4_perc']['runs']:
            p("V4 percolation p_c, L=%d: largest cluster %d sites; d_H(r=2..L/4) = %s; local %s; d_s(s) %s (valid s <= %s)" % (
                V['V4_perc']['L'], r['largest'], f(r.get('dH_fit_r2_to_L4'), "%.3f"), {k: f(x) for k, x in r.get('dH_local', {}).items()}, {k: f(x) for k, x in r.get('ds_at', {}).items()}, r.get('s_valid_max')) + "; d_s fit s=%s: %s" % (r.get('ds_fit_range'), f(r.get('ds_fit_s8_to_512', r.get('ds_fit_s8_to_smax')), "%.3f")))
        p("  cited: d_f = %.5f, d_s = %.2f(6) (Alexander-Orbach 4/3)" % (CITED['perc3d_df'], CITED['perc3d_ds']))
        p("")
    for name, D in (("GP fluid = 3D XY", X), ("PHY-76 medium = 3D O(3)/CP1, hedgehogs allowed", O), ("PHY-76 MV variant, hedgehogs suppressed", OS)):
        if not D: continue
        p("## " + name)
        for key, r in D.items():
            p("%s  L=%d m=%.3f %s acc=%.2f  G(r) power-law exponent r=2..L/4: %s" % (key, r['L'], r['m'], ("hedgehog density %.4f" % r['hedgehog_density']) if 'hedgehog_density' in r else "", r['acc'], f(r['G_powerlaw_exponent_r2_to_L4'], "%.3f")))
            for op in ('stiff', 'cp1'):
                if op not in r: continue
                q = r[op]
                p("   %-5s d_s(s): %s" % (op, " ".join("%s:%s(%s)" % (k, f(x), f(q['ds_err'].get(k), "%.2f")) for k, x in q['ds'].items())))
                p("         minus bare: %s" % " ".join("%s:%s" % (k, f(x, "%+.2f")) for k, x in q['ds_minus_bare'].items()))
                p("         D_eff=%.3f; after time-rescaling minus bare: %s; lowest Ritz %.4f; P(4)=%.3e (bare %.3e)" % (q['D_eff_match'], " ".join("%s:%s" % (k, f(x, "%+.2f")) for k, x in q['ds_rescaled_minus_bare'].items()), q['lmin_ritz'], q['P_s4'], q['P_s4_bare']))
            if 'cp1' in r and 'lambda0' in r['cp1']:
                q = r['cp1']; p("         CP1 band bottom lambda0=%.4f (gap); gap-removed d_s: %s; minus bare: %s" % (q['lambda0'], " ".join("%s:%s" % (k, f(x)) for k, x in q['ds_gap_removed'].items()), " ".join("%s:%s" % (k, f(x, "%+.2f")) for k, x in q['ds_gap_removed_minus_bare'].items())))
            for n in r['networks']:
                p("   vortex network: segments=%s nodes=%s clusters=%s largest=%s frac=%s <deg>=%s d_H=%s local=%s d_s=%s" % (
                    n['n_segments'], n.get('n_nodes'), n.get('n_clusters'), n.get('largest'), f(n.get('frac_in_largest')), f(n.get('mean_degree_largest')),
                    f(n.get('dH_fit_r2_to_L4'), "%.3f"), {k: f(x) for k, x in n.get('dH_local', {}).items()}, {k: f(x) for k, x in n.get('ds_at', {}).items()}) + " d_s fit s=%s: %s" % (n.get('ds_fit_range'), f(n.get('ds_fit_s8_to_512', n.get('ds_fit_s8_to_smax')), "%.3f")))
        p("")
    if U:
        p("## PHY-72 string-net = compact U(1) 4D (charge-1 covariant Laplacian; bare lattice is 4D)")
        for key, r in U.items():
            p("%s (beta/beta_T=%.2f, %s start) L=%d plaquette=%.4f lowest eig %.4f P(2)=%.3e (bare %.3e)" % (key, r['ratio'], r['start'], r['L'], r['plaquette'], r['lmin_ritz'], r['P_s2'], r['P_s2_bare']))
            p("   d_s(s)+-err: %s | bare %s | minus bare %s" % ({k: f(x) + "(" + f(r['ds_err'].get(k)) + ")" for k, x in r['ds'].items()}, {k: f(x) for k, x in r['ds_bare'].items()}, {k: f(x, "%+.2f") for k, x in r['ds_minus_bare'].items()}))
            p("   band bottom lambda0=%.4f; gap-removed d_s %s; minus bare %s" % (r['lambda0'], {k: f(x) for k, x in r['ds_gap_removed'].items()}, {k: f(x, "%+.2f") for k, x in r['ds_gap_removed_minus_bare'].items()}))
            for n in r['networks']:
                p("   monopole network: current=%s nodes=%s clusters=%s largest=%s frac=%s <deg>=%s d_H=%s local=%s d_s=%s" % (
                    n.get('monopole_current_total'), n.get('n_nodes'), n.get('n_clusters'), n.get('largest'), f(n.get('frac_in_largest')), f(n.get('mean_degree_largest')),
                    f(n.get('dH_fit_r2_to_L4'), "%.3f"), {k: f(x) for k, x in n.get('dH_local', {}).items()}, {k: f(x) for k, x in n.get('ds_at', {}).items()}) + " d_s fit s=%s: %s" % (n.get('ds_fit_range'), f(n.get('ds_fit_s8_to_512', n.get('ds_fit_s8_to_smax')), "%.3f")))
        p("")
    if K:
        p("## Kaluza-Klein: Z^3 x circle")
        for nc in ('Nc8', 'Nc16'):
            p("%s: d_s(s) %s  (crossover s ~ 2 Nc^2/(2pi)^2 = %.1f)" % (nc, {k: f(x) for k, x in K[nc]['ds'].items()}, K[nc]['crossover_s_est']))
        p("bare Z^3 %s; bare Z^4 %s" % ({k: f(x) for k, x in K['bare3'].items()}, {k: f(x) for k, x in K['bare4'].items()}))
        p("lattice check %s" % K['lattice_check'])
        p("Maxwell on Z^3 x C_8 (k along x): omega^2 and polarisation weights (3D-transverse / circle / longitudinal)")
        for m in K['maxwell_R3xS1']:
            p("  n5=%d kx=%.4f KKmass2=%.4f: %s" % (m['n5'], m['kx'], m['KK_mass2'], "; ".join("w2=%.5f T=%.2f C=%.2f L=%.2f" % (q['omega2'], q['weight_3d_transverse'], q['weight_circle'], q['weight_long']) for q in m['modes'])))
        p("counting: %s" % K['counting'])
    txt = "\n".join(Lr) + "\n"
    open(os.path.join(HERE, "medium_effective_dimension_results.txt"), "w").write(txt); print(txt)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("stage", choices=["valid", "xy", "o3", "o3s", "u1", "kk", "report", "all"])
    ap.add_argument("--quick", action="store_true"); a = ap.parse_args()
    if a.quick: OUT = OUT + "_quick"
    if a.stage in ("valid", "all"): stage_valid(a.quick)
    if a.stage in ("kk", "all"): stage_kk(a.quick)
    if a.stage in ("xy", "all"): stage_xy(a.quick)
    if a.stage in ("o3", "all"): stage_o3(a.quick)
    if a.stage in ("o3s", "all"): stage_o3(a.quick, suppress=True)
    if a.stage in ("u1", "all"): stage_u1(a.quick)
    if a.stage in ("report", "all"): stage_report()
