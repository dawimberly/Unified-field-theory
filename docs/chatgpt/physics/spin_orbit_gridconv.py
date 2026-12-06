#!/usr/bin/env python3
"""PHY-87 grid convergence helpers. refine <grid> <kappa> <maxit>: continue the free-minimum relaxation (tighter residual);
rigid <grid> <kappa>: rigid internal-rotation barrier at c0+90/180; pin180 <grid> <kappa> <maxit>: relax the rigidly
180-deg-rotated knot with the global phase pinned (single-point saddle estimate, symmetric class)."""
import sys, os, math, json, time, shutil
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
OUT = S.OUT


def refine(grid, kappa, maxit):
    S.GRID = grid; lat = S.lattice(grid); mod = S.Model(lat, kappa)
    p = os.path.join(OUT, f"base_{grid}_k{kappa}.npy")
    src = os.environ.get("FROM_GRID")
    if src:      # trilinear interpolation of the coarser-grid minimum onto this grid (start only)
        from scipy.interpolate import RegularGridInterpolator
        ls = S.lattice(src); ns = np.load(os.path.join(OUT, f"base_{src}_k{kappa}.npy"))
        X = np.stack(np.meshgrid(lat.x, lat.x, lat.x, indexing="ij"), -1)
        Xc = np.clip(X, ls.x[0], ls.x[-1])
        n = np.stack([RegularGridInterpolator((ls.x, ls.x, ls.x), ns[c])(Xc) for c in range(3)])
        n = S.H.normalize(n, lat)
    elif os.path.exists(p):
        shutil.copy(p, p + ".prev"); n = np.load(p)
    else:
        n = S.H.normalize(S.H.hopfion_ansatz(lat.N, lat.h), lat)
    t = time.time()
    n, info = S.relax(n, mod, None, log=1000, maxit=maxit, tol=1e-4)
    info.update(S.diag(n, mod)); info["sec"] = time.time() - t
    np.save(p, n); json.dump(info, open(os.path.join(OUT, f"base_{grid}_k{kappa}.json"), "w"), indent=1); print(info, flush=True)


def rigid(grid, kappa):
    S.GRID = grid; lat = S.lattice(grid); mod = S.Model(lat, kappa)
    n = np.load(os.path.join(OUT, f"base_{grid}_k{kappa}.npy")); E0 = S.NORM * mod.eg(n)[0]
    out = [(a, S.NORM * mod.eg(S.rot_int(n, math.radians(a), lat))[0] - E0) for a in (90, 180)]
    json.dump(dict(rigid=out), open(os.path.join(OUT, f"rigid_{grid}_k{kappa}.json"), "w")); print(out, flush=True)


def pin180(grid, kappa, maxit):
    S.GRID = grid; lat = S.lattice(grid); mod = S.Model(lat, kappa)
    n = np.load(os.path.join(OUT, f"base_{grid}_k{kappa}.npy")); E0 = S.NORM * mod.eg(n)[0]; c0 = mod.c(n)
    m, info = S.relax(S.rot_int(n, math.pi, lat), mod, S.wrap(c0 + math.pi), maxit=maxit, log=500)
    d = S.diag(m, mod); info.update(d); info["dE"] = info["E"] - E0
    info["coh"] = d["absS"] / abs(mod.S(n))
    json.dump(info, open(os.path.join(OUT, f"pin180_{grid}_k{kappa}.json"), "w"), indent=1); print(info, flush=True)


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "refine":
        refine(sys.argv[2], float(sys.argv[3]), int(sys.argv[4]))
    elif st == "rigid":
        rigid(sys.argv[2], float(sys.argv[3]))
    elif st == "pin180":
        pin180(sys.argv[2], float(sys.argv[3]), int(sys.argv[4]))
