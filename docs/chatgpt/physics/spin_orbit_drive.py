#!/usr/bin/env python3
"""PHY-87 physical-drive follow-up: rotating DMI reference frame (drive (a), chosen before any run).

Drive (DERIVED construction): the DMI term's internal frame is rotated about the vacuum axis e3 by alpha(t),
  E_alpha[n] = E_0[R_alpha n]  (Zeeman, boundary and the sigma/Skyrme terms are invariant under R_alpha).
Physically: the chiral (spin-orbit) environment that fixes the knot's handedness slowly turns.  In the frame
co-rotating with the DMI, n' = R_alpha n obeys exactly the same overdamped G-metric flow plus a uniform rigid
rotation velocity:  dn'/dt = -P G^{-1} grad E_0[n'] + Omega(t) e3 x n',  Omega = d alpha/dt.
This is the exact symmetry generator applied pointwise, not the gradient of the global phase c, so it never
singularly winds the measured phase; the knot must physically lag the frame and climb the DMI landscape.
Collective estimate (DERIVED, rigid mode v = e3 x n0): dc/dt = Omega - (dE/dc)/I with I = <v, G v> h^3 (unnormalised),
  so the threshold is Omega_c = F_c / (NORM I).  F_c = 0.0820 (max restoring torque along the K=18 grid-A string,
  a2aeeea), I = 110.21 (grid A base) -> Omega_c = 0.3323.
A-priori strength (ASSUMED, fixed before any drive run): Omega ramps linearly 0 -> 1.5 Omega_c -> 0 over total time T
  (drive spans 0..1.5x the path threshold).  Rates T = 40, 80, 160, 400 (10x).
Release criterion (from the brief, ASSUMED): lag c' - c0 passes 180 deg (the string saddle position) and then 360 deg;
  recorded with E - E0 (saddle 0.169), coherence |S|/|S0| and Q.
Constant-drive bracket: OMC=<x> ramp <kappa> <T> holds Omega = x Omega_c for time T.
Stage: ramp <kappa> <T> [regime]   (regime 'od' overdamped; 'ud' underdamped not run unless stated)
"""
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
H = S.H
OUT = S.OUT
FC_PATH = 0.0820          # DERIVED in a2aeeea (spin_orbit_followup_results.txt)
OMEGA_MAX_FRAC = 1.5      # ASSUMED a priori


def ramp(kappa, T, grid="A"):
    S.GRID = grid
    lat = S.lattice(grid); mod = S.Model(lat, kappa)
    n = np.load(os.path.join(OUT, f"base_{grid}_k{kappa}.npy"))
    E0 = S.NORM * mod.eg(n)[0]; S0 = abs(mod.S(n)); c0 = mod.c(n)
    v = np.zeros_like(n); v[0] = -n[1]; v[1] = n[0]; v[:, lat.mask] = 0
    I = lat.h ** 3 * (v * lat.G(v)).sum()
    Oc = FC_PATH / S.NORM / I
    dt = S.DT[grid]; steps = int(round(T / dt)); hist = []; Qs = []
    cun = 0.0; cprev = c0; t0 = time.time()
    omc = os.environ.get("OMC")            # constant drive Omega = OMC * Omega_c (static-threshold bracket), no ramp
    name = f"drive_{grid}_k{kappa}_T{T:g}.json" if not omc else f"driveconst_{grid}_k{kappa}_O{omc}_T{T:g}.json"
    for s in range(steps + 1):
        t = s * dt
        Om = OMEGA_MAX_FRAC * Oc * (2 * t / T if t < T / 2 else 2 * (T - t) / T) if not omc else float(omc) * Oc
        E, parts, g = mod.eg(n)
        gt = H.tang(g, n); gt[:, lat.mask] = 0
        u = H.tang(lat.Ginv(-gt), n); u[:, lat.mask] = 0
        rot = np.zeros_like(n); rot[0] = -n[1]; rot[1] = n[0]; rot[:, lat.mask] = 0
        n = H.normalize(n + dt * (u + Om * rot), lat)
        if s % 10 == 0:
            cnow = mod.c(n); cun += S.wrap(cnow - cprev); cprev = cnow
            hist.append([t, Om / Oc, math.degrees(cun), S.NORM * E - E0, float(abs(mod.S(n)) / S0)])
        if s % 2500 == 0:
            Qs.append([t, H.hopf_charge(n, lat.h)])
            json.dump(dict(kappa=kappa, T=T, grid=grid, Oc=Oc, I=I, E0=E0, hist=hist, Q=Qs), open(os.path.join(OUT, name), "w"))
            print(f"t={t:.1f} Om/Oc={Om/Oc:.3f} lag={math.degrees(cun):.1f} dE={S.NORM*E-E0:.4f} coh={abs(mod.S(n))/S0:.3f} "
                  f"Q={Qs[-1][1]:.5f} ({time.time()-t0:.0f}s)", flush=True)
    Qs.append([T, H.hopf_charge(n, lat.h)])
    json.dump(dict(kappa=kappa, T=T, grid=grid, Oc=Oc, I=I, E0=E0, hist=hist, Q=Qs, done=True), open(os.path.join(OUT, name), "w"))
    print("done Q_end", Qs[-1][1])


if __name__ == "__main__":
    if sys.argv[1] == "ramp":
        ramp(float(sys.argv[2]), float(sys.argv[3]), *(sys.argv[4:5] or ["A"]))
