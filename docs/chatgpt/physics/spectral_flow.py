#!/usr/bin/env python3
"""PHY-96 (PRELIMINARY): spectral flow of the PHY-95 Dirac operator as the background texture is interpolated trivial -> relaxed kappa=0.5 knot, fixed g.
Reuses the PHY-95 operator (fermion_binding.py: H = alpha.p + g n.(beta tau), Wilson r=1 x Gamma7, 17^3 grid h=0.6, box +-4.8) and solver (ARPACK smallest E^2 + Rayleigh-Ritz).
Path (ASSUMED): keep |n| = 1; with n3 = cos(Theta), phi = atan2(n2, n1) of the committed knot, n(s) = (sin(s Theta) cos phi, sin(s Theta) sin phi, cos(s Theta)).
  s = 0: n = e3 (Q = 0).  0 < s < 1: the polar angle stays below Theta_max < pi, so the image misses the south pole: Q = 0 (DERIVED, non-surjective map).  s = 1: the committed Q = 1 knot.
  So the Hopf charge jumps 0 -> 1 at s = 1 (the ring where n3 = -1 appears), not smoothly.
Control (Q = 0 at every s): same Theta(x) and s, but constant azimuth phi = 0: n = (sin(s Theta), 0, cos(s Theta)) (non-twisted bump; the hopfion's phase winding removed).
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
nk = G["n"]; GVAL = 2.0; NK = 12
Theta = np.arccos(np.clip(nk[2], -1, 1)); phi = np.arctan2(nk[1], nk[0])
SS = [0.0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.9, 0.94, 0.97, 0.99, 0.995, 1.0]
def background(kind, s):
    t = s * Theta
    ph = phi if kind == "knot" else np.zeros_like(phi)
    return np.stack([np.sin(t) * np.cos(ph), np.sin(t) * np.sin(ph), np.cos(t)])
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
            json.dump(out, open(os.path.join(HERE, f"spectral_flow_data_h{G['h']:.1f}.json"), "w"))
    print("total", time.time() - T0)
