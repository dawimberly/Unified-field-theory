#!/usr/bin/env python3
"""PHY-104: full-PDE damping scan.  Same model as spin_orbit_inertia.py (grid A, kappa=0.5, M=1, second-order dynamics, rotating-DMI-frame ramp 0->1.5 Om_ud->0
over T, dt=0.02, Om_ud=(FC/NORM)/(ETA I0) so the ramp is 'bias i = Omega/Om_ud' 0->1.5->0), but ETA is a command-line parameter.
Output: $SOL_OUT/pend_A_eta<ETA>_T<T>.json (does not touch the PHY-87 files).  usage: pendulum_pde.py <eta> <T>"""
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
from spin_orbit_inertia import rotz, FC, KAPPA, DT
H = S.H; OUT = S.OUT

def run(ETA, T):
    lat = S.lattice("A"); mod = S.Model(lat, KAPPA)
    n = np.load(os.path.join(OUT, "base_A_k0.5.npy")); c0 = mod.c(n); S0 = abs(mod.S(n)); E0 = S.NORM * mod.eg(n)[0]
    v0 = np.zeros_like(n); v0[0] = -n[1]; v0[1] = n[0]; v0[:, lat.mask] = 0
    I0 = lat.h ** 3 * (v0 * v0).sum(); Om_ud = (FC / S.NORM) / (ETA * I0)
    vel = np.zeros_like(n); al = 0.0; hist = []; Qs = []; cprev = c0; cun = 0.0; t0 = time.time()
    steps = int(round(T / DT)); name = f"pend_A_eta{ETA:g}_T{T:g}.json"
    for s in range(steps + 1):
        t = s * DT; Om = 1.5 * Om_ud * (2 * t / T if t < T / 2 else 2 * (T - t) / T)
        m = rotz(n, al); E, parts, g0 = mod.eg(m); g = rotz(g0, -al)
        gt = H.tang(g, n); gt[:, lat.mask] = 0
        vel = H.tang(vel + DT * (-gt - ETA * vel), n); vel[:, lat.mask] = 0
        n = H.normalize(n + DT * vel, lat); vel = H.tang(vel, n); al += DT * Om
        if s % 10 == 0:
            mm = rotz(n, al); cn = mod.c(mm); cun += S.wrap(cn - cprev); cprev = cn
            hist.append([t, Om / Om_ud, math.degrees(cun), S.NORM * E - E0, float(abs(mod.S(mm)) / S0)])
        if s % 2500 == 0 or s == steps:
            Qs.append([t, H.hopf_charge(n, lat.h)])
            json.dump(dict(T=T, eta=ETA, Om_ud=Om_ud, I0=I0, hist=hist, Q=Qs, done=(s == steps)), open(os.path.join(OUT, name), "w"))
            print(f"eta={ETA} t={t:.1f} i={Om/Om_ud:.3f} lag={math.degrees(cun):.1f} Q={Qs[-1][1]:.5f} ({time.time()-t0:.0f}s)", flush=True)

if __name__ == "__main__":
    run(float(sys.argv[1]), float(sys.argv[2]))
