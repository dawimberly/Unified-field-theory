#!/usr/bin/env python3
"""PHY-97 (PRELIMINARY, amplitude path): spectral flow of the PHY-95 Dirac operator as the background texture is interpolated trivial -> relaxed kappa=0.5 knot, fixed g.
Reuses the PHY-95 operator (fermion_binding.py: H = alpha.p + g n.(beta tau), Wilson r=1 x Gamma7, 17^3 grid h=0.6, box +-4.8) and solver (ARPACK smallest E^2 + Rayleigh-Ritz).
Path (ASSUMED): UNNORMALISED order parameter, H = alpha.p + g beta sum_a m_a tau_a with m(s) = (1-s) e3 + s n_target (straight line).
  knot target: n_target = the committed relaxed kappa=0.5 knot (Q = 1).  m vanishes where n_target = -e3 at s = 1/2 (on the lattice n3 min is about -0.98, so |m|_min is small but not exactly 0 at s = 0.5).
  control target: the untwisted bump n_c = (sin Theta, 0, cos Theta) (same Theta, phi = 0; Q = 0).  It also reaches -e3 where Theta = pi, so it ALSO passes through |m| ~ 0 at s = 1/2 (stated, not avoided).
  Vacuum identity (DERIVED): where m is uniform H^2 = p^2 + g^2 |m|^2, so the local gap is g|m|; the gap can close only where |m| -> 0.
Usage: python3 spectral_flow.py   (8 worker processes, 1 BLAS thread each)"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("SUB", "3"); os.environ["GS"] = "2"
import sys, json, time, math
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "fermion_binding.py")).read().split('out = [f"PHY-95')[0]
G = {"__file__": os.path.join(HERE, "fermion_binding.py"), "__name__": "fb"}
exec(src, G)
from scipy.sparse.linalg import eigsh
import scipy.sparse as sp
N, h, Kin, HW, btau, mass = G["N"], G["h"], G["Kin"], G["HW"], G["btau"], G["mass"]
nk = G["n"]; GVAL = 2.0; NK = 16
Theta = np.arccos(np.clip(nk[2], -1, 1)); phi = np.arctan2(nk[1], nk[0])
SS = [0.0, 0.2, 0.35, 0.42, 0.46, 0.48, 0.5, 0.52, 0.54, 0.58, 0.65, 0.8, 0.9, 1.0]
def background(kind, s):
    nt = nk if kind == "knot" else np.stack([np.sin(Theta), np.zeros_like(Theta), np.cos(Theta)])
    return (1 - s) * np.array([0.0, 0.0, 1.0])[:, None, None, None] + s * nt
def job(args):
    kind, s = args; t0 = time.time()
    H = (Kin + HW + GVAL * mass(background(kind, s))).tocsr(); H2 = (H @ H).tocsc()
    w2, V = eigsh(H2, k=NK, which="SA", tol=1e-8, ncv=48, maxiter=50000)
    V, _ = np.linalg.qr(V); Hs = V.conj().T @ (H @ V); w, U = np.linalg.eigh((Hs + Hs.conj().T) / 2); v = V @ U
    res = np.linalg.norm(H @ v - v * w, axis=0); keep = res < 1e-4; w = w[keep]; res = res[keep]
    o = np.argsort(np.abs(w)); w = w[o]
    return dict(kind=kind, s=s, E=[float(x) for x in w], sqrtE2min=float(np.sqrt(max(w2.min(), 0))), nconv=int(keep.sum()), sec=time.time() - t0)
if __name__ == "__main__":
    T0 = time.time(); jobs = [("knot", s) for s in SS] + [("control", s) for s in SS]
    out = []
    with Pool(8) as p:
        for r in p.imap_unordered(job, jobs):
            out.append(r); print(r["kind"], r["s"], f"min|E|={abs(r['E'][0]):.4f}", f"{r['sec']:.0f}s", f"elapsed {time.time()-T0:.0f}s", flush=True)
            json.dump(out, open(os.path.join(HERE, f"spectral_flow_amp_data_h{G['h']:.1f}.json"), "w"))
    print("total", time.time() - T0)
