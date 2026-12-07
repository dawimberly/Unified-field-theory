#!/usr/bin/env python3
"""PHY-107: emergent electric field of a rigidly translating Q=1 hopfion (saved relaxed minimisers).
CITED (Schulz et al., Nature Phys. 8, 301 (2012), arXiv:1202.1176, eq. (1), fetched this session): B^e_i = (hbar/2) eps_ijk n.(d_j n x d_k n),
 E^e_i = hbar n.(d_i n x d_t n); majority spin carries emergent charge -1/2, minority +1/2; skyrmion flux = -4 pi hbar; drifting texture E^e = -v x B^e.
(The task text quoted hbar/2, hbar/4: factor-2 convention; this script uses the source's normalisation, hbar=1; results scale trivially.)
Rigid translation n(x - v t) is ASSUMED (first pass): d_t n = -(v.grad) n.   Units: Sutcliffe length units, c=hbar=1, field values are PER UNIT v."""
import os, sys, math, time
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
from inertia_check import dgrad, grid, cr
from scipy.ndimage import map_coordinates
RUNS = "/workspace/uft-work/runs"; OUT = os.path.join(D, "moving_knot_efield_results.txt")
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True)
    with open(OUT, "a") as f: f.write(s + "\n")
def dot(a, b): return (a * b).sum(0)
def Bfield(n, dn):
    return np.stack([dot(n, cr(dn[1], dn[2])), dot(n, cr(dn[2], dn[0])), dot(n, cr(dn[0], dn[1]))])   # = (1/2) eps_ijk n.(d_j n x d_k n)
def Efield(n, dn, nt):
    return np.stack([dot(n, cr(dn[i], nt)) for i in range(3)])
def div(F, h):
    return sum((np.roll(F[i], -1, i) - np.roll(F[i], 1, i)) / (2 * h) for i in range(3))
def line(F, h, N, axis, offs, rmax):
    """integral of F.dl along the line through centre (offs in the two transverse index units), |s|<rmax"""
    c = N // 2; ia = [c, c, c]; tr = [i for i in range(3) if i != axis]
    ia[tr[0]] += offs[0]; ia[tr[1]] += offs[1]
    s = (np.arange(N) - c) * h
    idx = [slice(None) if i == axis else ia[i] for i in range(3)]
    f = F[axis][tuple(idx)]; m = np.abs(s) <= rmax
    return float(np.trapezoid(f[m], s[m]))
def run(g, N, h, kap):
    n = np.load(f"{RUNS}/base_{g}_k{kap}.npy"); X, Y, Z, r = grid(N, h); dn = dgrad(n, h); dv = h**3
    B = Bfield(n, dn); P(f"\n=== grid {g} (N={N}, h={h}, box ±{(N-1)/2*h:.2f}), kappa={kap} ===")
    Bm = np.sqrt((B**2).sum(0)); divB = div(B, h)
    P(f"B^e (hbar=1): max|B|={Bm.max():.3f}; max|div B|={np.abs(divB).max():.3e} (relative {np.abs(divB).max()/Bm.max():.1e}); total |B|-integral={Bm.sum()*dv:.2f}")
    c = N // 2; rho = np.sqrt(X[:, :, c]**2 + Y[:, :, c]**2)
    fl = {R: float(B[2][:, :, c][rho < R].sum() * h * h) for R in (1.0, 1.5, 2.0, 3.0, 4.0)}
    P("flux of B_z through disc rho<R at z=0 (units hbar; skyrmion quantum would be ±4pi=±12.57): " + ", ".join(f"R={R}:{v:+.3f}" for R, v in fl.items()) + f"; whole plane {B[2][:, :, c].sum()*h*h:+.3f} (expect ≈0: closed field lines)")
    for R in (3.0, 4.0, 4.5, 99):
        m = r < R; P(f"  ∫B d^3x over r<{R}: " + " ".join(f"{B[i][m].sum()*dv:+.3f}" for i in range(3)) + "   (conditionally convergent: dipole-tail, shape-dependent)")
    out = {}
    for vax, vn in ((2, "z"), (0, "x")):
        v = np.zeros(3); v[vax] = 1.0                    # unit speed; E scales linearly with v
        nt = -sum(v[i] * dn[i] for i in range(3))
        E = Efield(n, dn, nt)
        mB = -np.cross(v[:, None, None, None], B, axis=0)   # -v x B
        err = np.sqrt(((E - mB)**2).sum() / (mB**2).sum())
        # independent check of d_t n by interpolated shift (cubic), s=0.3h
        s = 0.3 * h; co = lambda sh: [(X + (sh if vax == 0 else 0)) / h + (N - 1) / 2, (Y + (sh if vax == 1 else 0)) / h + (N - 1) / 2, (Z + (sh if vax == 2 else 0)) / h + (N - 1) / 2]
        n_m = np.stack([map_coordinates(n[q], co(-s), order=3, mode="nearest") for q in range(3)])  # n(x - s)
        n_p = np.stack([map_coordinates(n[q], co(+s), order=3, mode="nearest") for q in range(3)])  # n(x + s)
        nt2 = (n_m - n_p) / (2 * s)                      # = -d_v n for unit v
        E2 = Efield(n, dn, nt2); e2 = np.sqrt(((E2 - E)**2).sum() / (E**2).sum())
        Em = np.sqrt((E**2).sum(0)); rho_e = div(E, h)
        P(f"\n -- translation v || {vn} (unit v) --")
        P(f"  |E| max={Em.max():.3f}, rms over r<4: {math.sqrt((Em[r<4]**2).mean()):.3f}; E=-vxB identity (same derivative operator): rel err {err:.1e}; E from interpolated-shift d_t n vs analytic: rel L2 diff {e2:.3f}")
        for R in (3.0, 4.0, 4.5):
            m = r < R
            tot = [E[i][m].sum() * dv for i in range(3)]; Qe = float(rho_e[m].sum() * dv)
            p = [float((rho_e * [X, Y, Z][i])[m].sum() * dv) for i in range(3)]
            P(f"  r<{R}: ∫E d^3x = ({tot[0]:+.3f},{tot[1]:+.3f},{tot[2]:+.3f});  ∫rho_e d^3x (rho_e=div E) = {Qe:+.3f};  dipole ∫x rho_e = ({p[0]:+.3f},{p[1]:+.3f},{p[2]:+.3f});  ∫|E| = {Em[m].sum()*dv:.2f}")
        # asymmetry: net force on each half space (does E push species apart locally?)
        m = r < 4.5
        for ax, nm in enumerate("xyz"):
            pos = [float(E[i][m & ([X, Y, Z][ax] > 0)].sum() * dv) for i in range(3)]
            P(f"  ∫E over {nm}>0 half of r<4.5: ({pos[0]:+.3f},{pos[1]:+.3f},{pos[2]:+.3f})")
        # motive force along straight lines through the knot (|s|<4.5, test charge speed irrelevant: E-force only)
        rows = []
        for ax, an in ((0, "x"), (1, "y"), (2, "z")):
            vals = [line(E, h, N, ax, (o, 0), 4.5) for o in (0, 5 if h <= 0.2 else 4, 10 if h <= 0.2 else 8)]
            rows.append((an, vals))
        P("  ∫E.dl (emergent EMF per unit v; ×q_e=±1/2 for spin down/up, hbar=1) along lines |s|<4.5, offsets 0 / ~1.0 / ~2.0 transverse (index step) : " + "; ".join(f"along {a}: {v[0]:+.3f}/{v[1]:+.3f}/{v[2]:+.3f}" for a, v in rows))
        # circulation around circles at z=0 radius R (v||z): E_phi
        if vax == 2:
            for R in (1.0, 1.5, 2.0, 3.0):
                th = np.linspace(0, 2 * math.pi, 400, endpoint=False)
                xs, ys = R * np.cos(th), R * np.sin(th); co = [xs / h + (N - 1) / 2, ys / h + (N - 1) / 2, np.full_like(xs, (N - 1) / 2)]
                Ex = map_coordinates(E[0], co, order=1); Ey = map_coordinates(E[1], co, order=1)
                circ = float(((-Ex * np.sin(th) + Ey * np.cos(th)) * R).sum() * 2 * math.pi / 400)
                Er = float(((Ex * np.cos(th) + Ey * np.sin(th))).mean())
                P(f"  circle rho={R} at z=0: circulation ∮E.dl = {circ:+.4f}; mean E_rho = {Er:+.4f}")
        out[vn] = E
    return n, B, out
if __name__ == "__main__":
    open(OUT, "w").write("")
    P("PHY-107 moving-knot emergent E-field (PRELIMINARY; rigid translation ASSUMED). Source CITED: Schulz et al. arXiv:1202.1176 eq.(1): B_i=(hbar/2)eps n.(dj n x dk n), E_i=hbar n.(di n x dt n), q_e(minority)=+1/2, q_e(majority)=-1/2, skyrmion flux -4 pi hbar, E=-v x B.")
    for g, (N, h), kap in (("A", (51, 0.2), 0.5), ("A", (51, 0.2), 0.0), ("C", (77, 0.13), 0.5)):
        run(g, N, h, kap)
