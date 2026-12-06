#!/usr/bin/env python3
"""PHY-87 follow-up: minimum-energy path for one full 2pi slip of the DMI-locked Q=1 hopfion (string method).

Model and code: spin_orbit_locking.py (same energy, grid, M, kappa; commit fd6e40c).
Path: closed loop n0 -> n0 (the free minimum and its 2pi internal-rotation copy, which is the same field).
CITED Krusch & Speight hep-th/0503067 (fetched 2026-12-06): pi_1 of the Q-sector configuration space is Z_2 and the
2pi rotation loop is noncontractible for odd Q.  For the axial knot internal rotation by a = spatial rotation by -a
(DERIVED, PHY-85 phase_c), so this loop is noncontractible for Q=1: a string cannot shrink to the minimum in the
continuum and its maximum is a min-max saddle with E > E0 (DERIVED conditional on the CITED result; on the lattice
the topology is only approximate).
Method (CITED idea: E, Ren, Vanden-Eijnden simplified string method, J. Chem. Phys. 126, 164103 (2007) -- not
fetched this session, so only the algorithm is used, no numbers): images k=1..K-1 initialised by rigid internal
rotation 2pi k/K, endpoints fixed at n0; each iteration = one G-metric gradient step per image (tangent to S^2),
then reparametrisation (interior images get a fixed-seed random kick NOISE=0.01 at start: the symmetric rigid
path sits on a symmetric stationary point, so an unperturbed string cannot find a symmetry-breaking route), to equal L2 arclength (linear interpolation + renormalisation). Images are never constrained
otherwise.
Stage: run <kappa> <K> <maxit> [grid]
"""
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
H = S.H
OUT = S.OUT


def reparam(imgs, lat):
    K = len(imgs) - 1
    d = np.array([0.0] + [math.sqrt(((imgs[k + 1] - imgs[k]) ** 2).sum()) for k in range(K)])
    s = np.cumsum(d); s /= s[-1]
    new = [imgs[0]]
    for k in range(1, K):
        t = k / K; j = min(np.searchsorted(s, t) - 1, K - 1); j = max(j, 0)
        w = (t - s[j]) / max(s[j + 1] - s[j], 1e-15)
        m = (1 - w) * imgs[j] + w * imgs[j + 1]
        new.append(H.normalize(m, lat))
    new.append(imgs[-1])
    return new, float(d.sum())


def run(kappa, K, maxit, grid="A", dt=None, chk=100):
    S.GRID = grid
    lat = S.lattice(grid); mod = S.Model(lat, kappa)
    n0 = np.load(os.path.join(OUT, f"base_{grid}_k{kappa}.npy"))
    E0 = mod.eg(n0)[0] * S.NORM; S0 = abs(mod.S(n0))
    dt = dt or S.DT[grid]
    imgs = [n0] + [S.rot_int(n0, 2 * math.pi * k / K, lat) for k in range(1, K)] + [n0.copy()]
    seed = os.environ.get("SEED", "")
    if seed:   # ASSUMED symmetry-breaking initial routes: position-dependent internal rotation a_k(x) = 2pi k/K + A sin(pi k/K) g(x)
        x = lat.x; X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); rho = np.sqrt(X ** 2 + Y ** 2)
        mid = lat.N // 2; rm = abs(x[np.argmin(n0[2][:, mid, mid])])     # ring radius on the z=0 plane
        g = np.tanh(Z / 0.7) if seed == "z" else np.tanh((rho - rm) / 0.7)
        A = math.pi / 2
        for k in range(1, K):
            a = 2 * math.pi * k / K + A * math.sin(math.pi * k / K) * g
            ca, sa = np.cos(a), np.sin(a); m = n0.copy()
            m[0] = ca * n0[0] - sa * n0[1]; m[1] = sa * n0[0] + ca * n0[1]
            imgs[k] = H.normalize(m, lat)
    noise = float(os.environ.get("NOISE", "0.01"))   # ASSUMED symmetry-breaking seed amplitude (fixed seed 7)
    rng = np.random.default_rng(7)
    for k in range(1, K):
        imgs[k] = H.normalize(imgs[k] + noise * rng.normal(size=imgs[k].shape), lat)
    tag = f"string{os.environ.get('STAG', '')}_{grid}_k{kappa}_K{K}"
    hist = []; t0 = time.time(); it0 = 0
    if os.environ.get("RESUME"):     # continue a previous run from its saved images and history
        imgs = list(np.load(os.path.join(OUT, tag + "_images.npy")))
        hist = json.load(open(os.path.join(OUT, tag + ".json")))["hist"]; it0 = hist[-1]["it"]
    for it in range(it0 + (1 if it0 else 0), it0 + maxit + 1):
        Es = [E0]; res = []
        for k in range(1, K):
            E, parts, g = mod.eg(imgs[k])
            gt = H.tang(g, imgs[k]); gt[:, lat.mask] = 0
            u = H.tang(lat.Ginv(-gt), imgs[k]); u[:, lat.mask] = 0
            Es.append(S.NORM * E); res.append(float(np.abs(gt).max()))
            imgs[k] = H.normalize(imgs[k] + dt * u, lat)
        Es.append(E0)
        imgs, Ltot = reparam(imgs, lat)
        if it % chk == 0 or it == it0 + maxit:
            prof = [dict(k=k, dE=Es[k] - E0, c_deg=math.degrees(mod.c(imgs[k])), coh=float(abs(mod.S(imgs[k])) / S0))
                    for k in range(K + 1)]
            row = dict(it=it, sec=time.time() - t0, Ltot=Ltot, dEmax=max(Es) - E0, kmax=int(np.argmax(Es)), prof=prof)
            if it % (5 * chk) == 0 or it == it0 + maxit:
                for p in prof:
                    p["Q"] = H.hopf_charge(imgs[p["k"]], lat.h)
                    p["min_n3"] = float(imgs[p["k"]][2].min())
            hist.append(row)
            json.dump(dict(kappa=kappa, K=K, grid=grid, E0=E0, dt=dt, hist=hist,
                           rigid_barrier=2 * abs(json.load(open(os.path.join(OUT, f"base_{grid}_k{kappa}.json")))["ED"])),
                      open(os.path.join(OUT, tag + ".json"), "w"), indent=1)
            print(f"it {it} t={time.time()-t0:.0f}s L={Ltot:.2f} dEmax={max(Es)-E0:.5f} k*={int(np.argmax(Es))} "
                  f"prof={[round(e - E0, 4) for e in Es]}", flush=True)
    np.save(os.path.join(OUT, tag + "_images.npy"), np.stack(imgs))


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), *(sys.argv[5:6] or ["A"]))
