#!/usr/bin/env python3
"""PHY-95 (PRELIMINARY, coarse): Dirac fermion on the fixed relaxed kappa=0.5 hopfion background.
H = alpha.p + g sum_a n_a(x) (beta tau_a) + Gamma7 W           (8 components: 4 Dirac x 2 isospin; hbar = c = 1, lengths in L0)
 * alpha_i, beta: Dirac representation; tau_a: isospin Pauli matrices.  {alpha_1..3, beta tau_1..3} are six mutually anticommuting
   Hermitian 8x8 matrices (checked numerically), so in the vacuum n = e3:  H^2 = p^2 + g^2  -> continuum gap |E| >= g (DERIVED).
 * Fermion doubling: symmetric differences p_i -> sin(k h)/h plus a Wilson term W = (r/(2h)) sum_i (2 - S_i^+ - S_i^-), r = 1, multiplied by
   Gamma7, the 7th matrix anticommuting with all six (ASSUMED choice).  In the vacuum H^2 = sum sin^2/h^2 + g^2 + W^2, so the lattice gap edge is
   exactly g and doublers get mass >= 2r/h (DERIVED).  Gamma7 W breaks the chiral (Gamma7) symmetry of the continuum operator.
 * Coupling g n.tau beta: the standard chiral/Yukawa form for an S^2 field (ASSUMED as the electron-knot coupling; charge = fermion U(1) number, ASSUMED).
Background: committed base_A_k0.5.npy (51^3, h=0.2) subsampled by 2 -> 26^3, h=0.4 (coarse), periodic box +-5 (vacuum at the edges).
Eigenvalues: shift-invert was too slow (3D LU fill-in); instead ARPACK (eigsh 'SA', k=20) on the explicit sparse H^2, then H diagonalised in that subspace (Rayleigh-Ritz) for signed E; only Ritz pairs with residual |Hv-Ev| < 1e-4 are kept (an unconverged mixed +-E subspace gives spurious interior Ritz values; this happened in a first vacuum run). Exact degeneracies may be under-counted by ARPACK (multiplicities UNVERIFIED); a LOBPCG cross-check at g=1 gave the same knot levels.
Run: python3 fermion_binding.py"""
import os, sys, json, math, time
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh, LinearOperator, lobpcg
D = os.path.dirname(os.path.abspath(__file__)); RUNS = "/workspace/uft-work/runs"
SUB = int(os.environ.get("SUB", "2")); R_W = 1.0; NEV = 12; NB = 20
GS = [float(x) for x in os.environ.get("GS", "0.5,1,2,3,4").split(",")]
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex)
pa = [sx, sy, sz]
alpha = [np.kron(np.kron(np.array([[0, 1], [1, 0]]), p), s0) for p in pa]          # Dirac (2) x spin (2) x isospin (2)
beta = np.kron(np.kron(np.diag([1., -1.]), s0), s0)
btau = [beta @ np.kron(np.eye(4), t) for t in pa]
G6 = alpha + btau
P = np.eye(8, dtype=complex)
for M in G6: P = P @ M
G7 = None
for ph in (1, 1j, -1, -1j):
    c = ph * P
    if np.allclose(c, c.conj().T) and np.allclose(c @ c, np.eye(8)): G7 = c; break
chk = max(np.abs(A @ B + B @ A - 2 * (i == j) * np.eye(8)).max() for i, A in enumerate(G6 + [G7]) for j, B in enumerate(G6 + [G7]))
n_full = np.load(f"{RUNS}/base_A_k0.5.npy"); Rrms = json.load(open(f"{RUNS}/base_A_k0.5.json"))["R"]
n = n_full[:, ::SUB, ::SUB, ::SUB].copy(); n /= np.linalg.norm(n, axis=0)
CROP = int(os.environ.get("CROP", "0"))                     # keep the central CROP points per axis (box cropped; edges re-set to vacuum check below)
if CROP:
    c0 = (n.shape[1] - CROP) // 2; n = n[:, c0:c0 + CROP, c0:c0 + CROP, c0:c0 + CROP].copy()
EDGE_DEV = float(1 - n[2][[0, -1], :, :].min()), float(1 - n[2][:, [0, -1], :].min()), float(1 - n[2][:, :, [0, -1]].min())
N = n.shape[1]; h = 0.2 * SUB
x = (np.arange(N) - (N - 1) / 2) * h; X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); r = np.sqrt(X**2 + Y**2 + Z**2).ravel()
I1 = sp.identity(N, format="csr"); Sp1 = sp.csr_matrix(np.roll(np.eye(N), 1, axis=1))      # (S+ f)_i = f_{i+1}, periodic
def ax_op(M1, axis):
    ops = [I1, I1, I1]; ops[axis] = M1
    return sp.kron(sp.kron(ops[0], ops[1]), ops[2], format="csr")
Splus = [ax_op(Sp1, a) for a in range(3)]; Smin = [S.T.tocsr() for S in Splus]
Kin = sum(sp.kron(-1j * (Splus[a] - Smin[a]) / (2 * h), alpha[a]) for a in range(3))
W = sum(2 * sp.identity(N ** 3) - Splus[a] - Smin[a] for a in range(3)) * (R_W / (2 * h))
HW = sp.kron(W, G7)
def mass(nf): return sum(sp.kron(sp.diags(nf[a].ravel()), btau[a]) for a in range(3))
M_knot = mass(n); vac = np.zeros_like(n); vac[2] = 1.0; M_vac = mass(vac)
inR = r < Rrms
def analyse(H, g):
    t = time.time()
    Hc = H.tocsr(); H2 = (Hc @ Hc).tocsc()
    w2, V = eigsh(H2, k=NB, which="SA", tol=1e-9, ncv=4 * NB, maxiter=100000)
    V, _ = np.linalg.qr(V)
    Hs = V.conj().T @ (Hc @ V); w, U = np.linalg.eigh((Hs + Hs.conj().T) / 2); v = V @ U      # signed E in the lowest-H^2 subspace
    resid = np.linalg.norm(Hc @ v - v * w, axis=0)
    gap2 = float(np.sqrt(max(w2.min(), 0)))
    keep = resid < 1e-4; w, v, resid = w[keep], v[:, keep], resid[keep]
    o = np.argsort(np.abs(w)); w, v, resid = w[o][:NEV], v[:, o][:, :NEV], resid[o][:NEV]
    dt = time.time() - t
    rows = []
    for k in range(len(w)):
        rho = (np.abs(v[:, k].reshape(N ** 3, 8)) ** 2).sum(1); rho /= rho.sum()
        rows.append(dict(E=float(w[k]), frac=float(rho[inR].sum()), Vp=float(h ** 3 / (rho ** 2).sum()), res=float(resid[k])))
    return rows, dt, gap2
out = [f"PHY-95 (PRELIMINARY) fermion on hopfion, grid {N}^3, h={h}, box +-{x[-1]:.1f} (max 1-n3 on box faces {max(EDGE_DEV):.1e}), Wilson r={R_W} x Gamma7; Clifford check max|{{G_i,G_j}}-2delta| = {chk:.1e}",
       f"knot rms radius R = {Rrms:.3f} L0 (grid A); localisation: fraction of |psi|^2 inside r<R (box-uniform value {inR.mean():.4f}), participation volume Vp = h^3/sum rho^2 (box volume {(N*h)**3:.0f})", ""]
res = []
for g in GS:
    Hk = Kin + HW + g * M_knot; Hv = Kin + HW + g * M_vac
    rk, tk, gk = analyse(Hk, g); rv, tv, gv = analyse(Hv, g)
    res.append(dict(g=g, knot=rk, vac=rv))
    out.append(f"g = {g}: CONTROL vacuum: lowest |E| = sqrt(min E^2) = {gv:.5f} (expected g exactly); lowest converged Ritz |E| = {abs(rv[0]['E']) if rv else float('nan'):.5f}, frac(r<R) = {rv[0]['frac'] if rv else float('nan'):.3f}, Vp = {rv[0]['Vp'] if rv else float('nan'):.0f}   [{tv:.0f}s]")
    out.append("   knot, 12 eigenvalues nearest 0 (E, |E|/g, frac in r<R, Vp): " + "; ".join(f"{q['E']:+.4f} ({abs(q['E'])/g:.3f}, {q['frac']:.2f}, {q['Vp']:.0f})" for q in rk[:8]) + f"   [{tk:.0f}s, max residual of these {max(q['res'] for q in rk[:8]):.1e}]")
    nin = sum(1 for q in rk if abs(q['E']) < 0.95 * gv); nvin = sum(1 for q in rv if abs(q['E']) < 0.95 * gv)
    out.append(f"   in-gap states (|E| < 0.95 g_edge) among the converged lowest 12: knot {nin}, control {nvin}; knot lowest |E| = {abs(rk[0]['E']):.4f} = {abs(rk[0]['E'])/gv:.3f} g_edge")
    print("\n".join(out[-3:]), flush=True)
json.dump(res, open(f"{RUNS}/fermion/fermion_binding_{os.environ.get('TAG', 'main')}.json", "w"))
open(os.path.join(D, f"fermion_binding_results{os.environ.get('OUTSUF', '')}.txt"), "w").write("\n".join(out) + "\n")
