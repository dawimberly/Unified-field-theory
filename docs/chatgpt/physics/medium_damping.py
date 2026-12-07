#!/usr/bin/env python3
"""PHY-110 (PRELIMINARY): hopfion n (full second-order Skyrme-Faddeev kinetic term, PHY-105/109 integrator, NO added damping on n)
coupled to a gapless medium phi (massless real pseudoscalar, sound speed CS) on a larger grid with absorbing layers far from the knot.
Unnormalised Lagrangian:  L = t(n,v) - e_alpha(n) + 1/2 phi_t^2 - 1/2 CS^2 |grad phi|^2 - G phi (rho[m] - rho0),  m = R_alpha n (DMI frame)
  rho = kappa m.curl m  (the DMI density = the only part of the static energy density that is not invariant under the rotor's internal
  rotation, so coupling to the full energy density gives the same linear rotor coupling; DERIVED).  rho0 = base minimiser value (ASSUMED:
  removes the static dressing).  Pseudoscalar phi because n.curl n is parity-odd (DMI breaks parity anyway).
n force: dp/dt = dT/dn - grad e_alpha - G R_-alpha [kappa (phi curl m + curl(phi m))]   (discrete adjoint of central-difference curl)
phi:     phi_tt = CS^2 Lap phi - G (rho - rho0) - SIG(r) phi_t, SIG on r > RSP of the medium grid.
COUPLE=dt (default, used for results): L_int = + G rho[m] phi_t  (superfluid-phase-style density coupling to the phase rate, ASSUMED form).
  Static deformations then do not source phi (no static Coulomb-like softening); source = -G d rho/dt.  n force: + G phi_t d rho/dn.
  Linear response: eta_eff = G^2 omega^2 A(omega/CS) / (16 pi^2 CS^3 I)  (DERIVED, same as below with G -> G omega).
COUPLE=static: L_int = -G phi (rho - rho0): found UNSTABLE at G=0.42-0.73, CS=0.25 (static polarisation energy -G^2/CS^2 softens the knot; phi energy grows).
usage: medium_damping.py ring <tag> <G> <CS> <T> [Om0]  |  drive <tag> <G> <CS> <T> <OMAX>  |  eta <CS>
"""
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
H = S.H; NORM = S.NORM
OUT = "/workspace/uft-work/runs/med"; os.makedirs(OUT, exist_ok=True)
COUPLE = os.environ.get("COUPLE", "dt")
KAPPA, MZ = 0.5, 1.0; NP = 101; RSP = 8.0; SIG0 = 1.0
def rotz(n, a):
    c, s = math.cos(a), math.sin(a); m = n.copy(); m[0] = c * n[0] - s * n[1]; m[1] = s * n[0] + c * n[1]; return m
def Dn(f, h): return [(np.roll(f, -1, ax + 1) - np.roll(f, 1, ax + 1)) / (2 * h) for ax in range(3)]
def Dsc(f, h, ax): return (np.roll(f, -1, ax + 1) - np.roll(f, 1, ax + 1)) / (2 * h)
def curl(n, h):
    d = lambda f, ax: (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * h)
    return np.stack([d(n[2], 1) - d(n[1], 2), d(n[0], 2) - d(n[2], 0), d(n[1], 0) - d(n[0], 1)])
def rho1_of(n, h):
    u = np.zeros_like(n); u[0] = -n[1]; u[1] = n[0]
    return KAPPA * ((u * curl(n, h)).sum(0) + (n * curl(u, h)).sum(0))
def base():
    lat = S.lattice("A"); return lat, S.Model(lat, KAPPA), np.load(os.path.join(S.OUT, "base_A_k0.5.npy"))
def inertia(n, h):
    dn = Dn(n, h); u = np.zeros_like(n); u[0] = -n[1]; u[1] = n[0]
    S2 = sum((a * a).sum(0) for a in dn); Mu = (1 + S2) * u
    for a in dn: Mu -= (u * a).sum(0) * a
    return 2 * float((u * Mu).sum()) * h ** 3
def eta_pred(CS, omega=0.36, ndir=300):
    """DERIVED (golden rule / Caldeira-Leggett): eta_eff = G^2 A(omega/CS) / (16 pi^2 CS^3 I),  A(k) = int dOmega |rho1(k Omega)|^2."""
    lat, mod, n = base(); h = lat.h; N = lat.N; x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); r1 = rho1_of(n, h); I = inertia(n, h)
    k0 = omega / CS; gi = np.arange(ndir) + 0.5; th = np.arccos(1 - 2 * gi / ndir); ph = math.pi * (1 + 5 ** 0.5) * gi
    dirs = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], 1)
    msk = np.abs(r1) > 1e-12 * np.abs(r1).max(); pts = np.stack([X[msk], Y[msk], Z[msk]], 1); w = r1[msk] * h ** 3
    vals = [abs((w * np.exp(-1j * k0 * (pts @ d))).sum()) ** 2 for d in dirs]
    A = 4 * math.pi * float(np.mean(vals))
    mono = float(r1.sum() * h ** 3); dip = [float((r1 * q).sum() * h ** 3) for q in (X, Y, Z)]
    quad = float(((r1 * (X**2 - Y**2)).sum()) * h ** 3)
    return dict(CS=CS, omega=omega, k0=k0, A=A, I=I, coef=A / (16 * math.pi ** 2 * CS ** 3 * I), mono=mono, dip=dip, quad_xx_yy=quad)

def run(mode, tag, G, CS, T, par, dt=0.04):
    lat, mod, n = base(); N, h = lat.N, lat.h; dv = h ** 3; n = n.copy()
    off = (NP - N) // 2; sl = (slice(off, off + N),) * 3
    xp = (np.arange(NP) - (NP - 1) / 2) * h; XP, YP, ZP = np.meshgrid(xp, xp, xp, indexing="ij"); RP = np.sqrt(XP**2 + YP**2 + ZP**2)
    sigp = np.where(RP > RSP, SIG0 * ((RP - RSP) / (xp[-1] - RSP)) ** 2, 0.0)
    rho0 = KAPPA * (n * curl(n, h)).sum(0)
    phi = np.zeros((NP,) * 3); pv = np.zeros_like(phi)
    def lap(f): return sum(np.roll(f, 1, a) + np.roll(f, -1, a) for a in range(3)) / h**2 - 6 * f / h**2
    def Mmul(v, dn):
        S2 = sum((a * a).sum(0) for a in dn); o = (1 + S2) * v
        for a in dn: o -= (v * a).sum(0) * a
        return o
    def solveM(n, p2, dn):
        S2 = sum((a * a).sum(0) for a in dn); Am = np.zeros(n.shape[1:] + (3, 3))
        for i in range(3): Am[..., i, i] = 1 + S2
        for a in dn: Am -= np.einsum("i...,j...->...ij", a, a)
        nn = np.einsum("i...,j...->...ij", n, n); Pp = np.eye(3) - nn; Am = Pp @ Am @ Pp + nn
        sol = np.linalg.solve(Am, np.moveaxis(H.tang(p2, n), 0, -1)[..., None])[..., 0]; return np.moveaxis(sol, -1, 0)
    def dTdn(n, v, dn):
        v2 = (v * v).sum(0); o = np.zeros_like(n)
        for ax, a in enumerate(dn): o -= Dsc(2 * v2 * a - 2 * (v * a).sum(0) * v, h, ax)
        return o
    v = np.zeros_like(n)
    if mode == "ring":
        v[0] = -par * n[1]; v[1] = par * n[0]; v[:, lat.mask] = 0
    dn = Dn(n, h); p = 2 * Mmul(v, dn); al = 0.0; c0 = mod.c(n); cprev = c0; cun = 0.0; W = 0.0; Dph = 0.0
    hist = []; t0 = time.time(); steps = int(round(T / dt))
    for s in range(steps + 1):
        t = s * dt
        Om = 0.0 if mode == "ring" else par * (2 * t / T if t < T / 2 else 2 * (T - t) / T)
        m = rotz(n, al); E, parts, g0 = mod.eg(m)
        rho = KAPPA * (m * curl(m, h)).sum(0); src = rho - rho0
        ph = phi[sl] if COUPLE == "static" else -pv[sl]       # weight w: static -> G phi ; dt -> -G phi_t (force = -grad E + G phi_t drho/dn)
        gc = KAPPA * (ph * curl(m, h) + curl(ph[None] * m, h))
        g = rotz(g0 + G * gc, -al)
        if mode != "ring":
            u0 = np.zeros_like(m); u0[0] = -m[1]; u0[1] = m[0]; W += NORM * Om * float(((g0 + G * gc) * u0).sum() * dv) * dt
        if s % 10 == 0:
            cn = mod.c(m); cun += S.wrap(cn - cprev); cprev = cn
            tk = (v * Mmul(v, dn)).sum(0); Eph = NORM * 0.5 * float((pv**2 + CS**2 * sum((np.roll(phi, -1, a) - phi)**2 for a in range(3)) / h**2).sum() * dv)
            hist.append([t, Om, math.degrees(cun), NORM * (E + tk.sum() * dv), Eph, NORM * G * float((phi[sl] * src).sum() * dv) if COUPLE == "static" else 0.0, Dph, W])
        F = dTdn(n, v, dn) - g
        p = H.tang(p + dt * F, n); p[:, lat.mask] = 0
        v = solveM(n, p / 2, dn); v[:, lat.mask] = 0
        n = H.normalize(n + dt * v, lat); p = H.tang(p, n); dn = Dn(n, h)
        v = solveM(n, p / 2, dn); v[:, lat.mask] = 0
        acc = CS**2 * lap(phi) - sigp * pv
        if COUPLE == "static": acc[sl] -= G * src
        else: acc[sl] -= G * (src - src_prev) / dt if s > 0 else 0.0
        src_prev = src
        Dph += NORM * float((sigp * pv**2).sum() * dv) * dt
        pv += dt * acc; phi += dt * pv
        al += dt * Om
        if s % 250 == 0 or s == steps:
            json.dump(dict(mode=mode, tag=tag, G=G, CS=CS, T=T, par=par, dt=dt, cols="t Om lag_deg Hn Ephi Eint Dphi W", hist=hist, done=(s == steps)), open(os.path.join(OUT, f"{tag}.json"), "w"))
            print(f"{tag} t={t:.1f} Om={Om:.3f} lag={hist[-1][2]:.2f} Hn={hist[-1][3]:.5f} Eph={hist[-1][4]:.2e} Dph={Dph:.2e} W={W:.4f} ({time.time()-t0:.0f}s)", flush=True)

if __name__ == "__main__":
    if sys.argv[1] == "eta":
        for cs in [float(c) for c in sys.argv[2].split(",")]:
            print(json.dumps(eta_pred(cs)))
    else:
        mode, tag, G, CS, T = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
        par = float(sys.argv[6]) if len(sys.argv) > 6 else (0.05 if mode == "ring" else 0.8)
        run(mode, tag, G, CS, T, par, dt=float(os.environ.get("DT", "0.04")))
