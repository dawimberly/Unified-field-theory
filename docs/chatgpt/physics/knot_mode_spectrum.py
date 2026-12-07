#!/usr/bin/env python3
"""PHY-111 (PRELIMINARY): small-oscillation spectrum of the kappa=0.5, M=1 hopfion on grid A (51^3, h=0.2) with the full kinetic term.
Linearised EOM (same unnormalised Lagrangian as PHY-105/109/110: L = v.M(n)v - E[n]):  2 M0 xi_tt = -Hess E xi,  xi tangent to n0.
=> generalized eigenproblem  Hess xi = omega^2 (2 M0) xi.  M0 is local (3x3 per site), so B = 2 M0 is block-diagonal (2x2 per site in a
tangent basis) and we solve the standard symmetric problem C = B^-1/2 Hess B^-1/2 with ARPACK (smallest algebraic).
Hess-vector product: forward finite difference of the tangent-projected gradient along the retraction normalize(n0 + eps xi)
(= Riemannian Hessian at a critical point; residual |grad| ~ 3e-3 at the base state).  Fixed boundary sites (lat.mask) excluded.
Writes runs/modes/modes.npz and prints frequencies + mode diagnostics."""
import sys, os, time, math, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
from scipy.sparse.linalg import LinearOperator, eigsh
H = S.H; OUT = "/workspace/uft-work/runs/modes"; os.makedirs(OUT, exist_ok=True)
K = int(sys.argv[1]) if len(sys.argv) > 1 else 18
lat = S.lattice("A"); mod = S.Model(lat, 0.5); n0 = np.load(os.path.join(S.OUT, "base_A_k0.5.npy")); h = lat.h; N = lat.N
free = ~lat.mask
ref = np.zeros_like(n0); ref[0] = 1.0; zz = np.zeros_like(n0); zz[2] = 1.0
use = np.abs(n0[2]) < 0.9; ref = np.where(use[None], zz, ref)
e1 = np.cross(n0, ref, axis=0); e1 /= np.linalg.norm(e1, axis=0); e2 = np.cross(n0, e1, axis=0)
dn = [(np.roll(n0, -1, a + 1) - np.roll(n0, 1, a + 1)) / (2 * h) for a in range(3)]
S2 = sum((a * a).sum(0) for a in dn)
def Mv(v):
    o = (1 + S2) * v
    for a in dn: o -= (v * a).sum(0) * a
    return o
B = np.zeros(n0.shape[1:] + (2, 2))
for i, ei in enumerate((e1, e2)):
    Mi = Mv(ei)
    for j, ej in enumerate((e1, e2)): B[..., i, j] = 2 * (Mi * ej).sum(0)
B = B[free]; w, U = np.linalg.eigh(B); Bm12 = U @ (w[:, :, None] ** -0.5 * np.swapaxes(U, 1, 2))
nf = int(free.sum())
def to_field(c):  # 2*nf coefficient vector -> tangent field
    c = c.reshape(nf, 2); f = np.zeros_like(n0)
    for i, ei in enumerate((e1, e2)):
        a = np.zeros(n0.shape[1:]); a[free] = c[:, i]; f += a * ei
    return f
def to_coef(f): return np.stack([(f * e1).sum(0)[free], (f * e2).sum(0)[free]], 1).reshape(-1)
_, _, g0 = mod.eg(n0); gt0 = H.tang(g0, n0); EPS = 1e-4; cnt = [0]; t0 = time.time()
def hess(c):
    xi = to_field(c); nrm = np.sqrt((xi * xi).sum()) + 1e-300
    n1 = n0 + (EPS / nrm) * xi; n1 /= np.linalg.norm(n1, axis=0); n1[:, lat.mask] = n0[:, lat.mask]
    _, _, g1 = mod.eg(n1); d = (H.tang(g1, n1) - gt0) * (nrm / EPS)
    cnt[0] += 1
    if cnt[0] % 100 == 0: print(f"  matvec {cnt[0]} ({time.time()-t0:.0f}s)", flush=True)
    return to_coef(d)
def cop(y):
    y = y.reshape(nf, 2); x = np.einsum("sij,sj->si", Bm12, y).reshape(-1); z = hess(x).reshape(nf, 2)
    return np.einsum("sij,sj->si", Bm12, z).reshape(-1)
Cop = LinearOperator((2 * nf, 2 * nf), matvec=cop, dtype=float)
lam, Y = eigsh(Cop, k=K, which="SA", ncv=max(3 * K, 60), tol=1e-5, maxiter=4000)
o = np.argsort(lam); lam = lam[o]; Y = Y[:, o]
X = np.stack([np.einsum("sij,sj->si", Bm12, Y[:, k].reshape(nf, 2)).reshape(-1) for k in range(K)], 1)
np.savez(os.path.join(OUT, "modes.npz"), lam=lam, X=X)
x = (np.arange(N) - (N - 1) / 2) * h; XX, YY, ZZ = np.meshgrid(x, x, x, indexing="ij"); R = np.sqrt(XX**2 + YY**2 + ZZ**2)
gens = {"Tx": dn[0], "Ty": dn[1], "Tz": dn[2]}
u = np.zeros_like(n0); u[0] = -n0[1]; u[1] = n0[0]; gens["rotor(e3 x n)"] = u
Lz = -(XX * dn[1] - YY * dn[0]); gens["spatial Lz"] = Lz; gens["axial(Lz+rotor)"] = Lz + u
gens = {k: H.tang(v, n0) for k, v in gens.items()}
def Bip(a, b): return float((a * (2 * Mv(b))).sum())
print(f"done {cnt[0]} matvecs, {time.time()-t0:.0f}s")
rows = []
for k in range(K):
    f = to_field(X[:, k]); nn = Bip(f, f)
    ov = {g: Bip(f, v) ** 2 / (nn * Bip(v, v)) for g, v in gens.items()}
    wsq = (f * f).sum(0); inner = float(wsq[R < 3].sum() / wsq.sum()); edge = float(wsq[R > 4].sum() / wsq.sum())
    pr = float(wsq.sum() ** 2 / (wsq ** 2).sum() / free.sum())
    om = math.copysign(math.sqrt(abs(lam[k])), lam[k])
    best = max(ov, key=ov.get)
    rows.append(dict(k=k, lam=float(lam[k]), omega=om, top_overlap=best, overlap=round(ov[best], 3), frac_r_lt_3=round(inner, 3), frac_r_gt_4=round(edge, 3), part_ratio=round(pr, 4)))
    print(json.dumps(rows[-1]), flush=True)
json.dump(rows, open(os.path.join(OUT, "modes.json"), "w"), indent=1)
