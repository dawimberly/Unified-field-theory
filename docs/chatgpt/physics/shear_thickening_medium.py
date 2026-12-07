#!/usr/bin/env python3
"""PHY-111 (PRELIMINARY): hopfion n (full second-order Skyrme-Faddeev kinetic term, PHY-105/109/110 integrator, NO damping term on n)
coupled to an ultra-local viscous medium with a REST FRAME (the lab), under the PHY-87/109 rotating-DMI-frame drive (alpha_dot = Omega(t)).
Medium: a 3-vector field psi(x,t) per site (the medium's local 'texture memory'), elastically tied to n and relaxing viscously:
   L_int = -(G/2) |n - psi|^2        (conservative; the only coupling to n; ASSUMED simplest isotropic form)
   nu(s) psi_t = G (n - psi),   s = |psi_t|   (overdamped Maxwell/Kelvin element; the medium is at rest unless dragged)
   nu(s) = nu0 (1 + (s/s_c)^p)   shear-thickening for p>0, Newtonian control p=0.   ASSUMED form; new constants set by hand: G, nu0, s_c, p.
Low-rate limit (DERIVED): psi ~ n - (nu/G) n_t  =>  force on n ~ -nu n_t, i.e. the Newtonian medium is equivalent to a viscous drag on n
relative to the medium rest frame, with Debye roll-off for Omega*tau > 1, tau = nu/G.  Steady co-rotation (n_t = -Omega e3 x n != 0 in the lab)
is therefore dragged, unlike the PHY-110 gapless medium.
psi update: exact exponential relaxation at the frozen-rate viscosity, psi <- n + (psi - n) exp(-dt G / nu(s)), s solved from s nu(s) = G|n-psi|.
Dissipation bookkeeping (exact by construction): D += decrease of the coupling energy during the psi update.  Budget: W = dHn + dEc + D.
usage: shear_thickening_medium.py scale | run <tag> <G> <nu0> <s_c> <p> <T> [OMAX]"""
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
H = S.H; NORM = S.NORM; KAPPA = 0.5
OUT = "/workspace/uft-work/runs/stm"; os.makedirs(OUT, exist_ok=True)
def rotz(n, a):
    c, s = math.cos(a), math.sin(a); m = n.copy(); m[0] = c * n[0] - s * n[1]; m[1] = s * n[0] + c * n[1]; return m
def Dn(f, h): return [(np.roll(f, -1, ax + 1) - np.roll(f, 1, ax + 1)) / (2 * h) for ax in range(3)]
def Dsc(f, h, ax): return (np.roll(f, -1, ax + 1) - np.roll(f, 1, ax + 1)) / (2 * h)
def base():
    lat = S.lattice("A"); return lat, S.Model(lat, KAPPA), np.load(os.path.join(S.OUT, "base_A_k0.5.npy"))
def solve_rate(d, G, nu0, sc, p):
    s = G * d / nu0
    if p == 0: return s
    for _ in range(30):
        f = nu0 * s * (1 + (s / sc) ** p) - G * d; fp = nu0 * (1 + (p + 1) * (s / sc) ** p)
        s = np.maximum(s - f / fp, 0.0)
    return s
def tilt(n, X, Y, Z):
    w = 1 - n[2]; m = [(w * q).sum() / w.sum() for q in (X, Y, Z)]; x, y, z = X - m[0], Y - m[1], Z - m[2]
    Ixx, Iyy, Izz = (w * x * x).sum(), (w * y * y).sum(), (w * z * z).sum(); Ixz, Iyz = (w * x * z).sum(), (w * y * z).sum()
    return float(math.sqrt(Ixz**2 + Iyz**2) / (0.5 * (Ixx + Iyy) - Izz)), float(Ixz / (0.5 * (Ixx + Iyy) - Izz))
def run(tag, G, nu0, sc, p, T, OMAX, dt=0.04):
    lat, mod, n = base(); N, h = lat.N, lat.h; dv = h ** 3; n = n.copy(); psi = n.copy()
    x = (np.arange(N) - (N - 1) / 2) * h; X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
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
    v = np.zeros_like(n); dn = Dn(n, h); p_ = 2 * Mmul(v, dn); al = 0.0; cprev = mod.c(n); cun = 0.0; W = 0.0; D = 0.0
    hist = []; t0 = time.time(); steps = int(round(T / dt)); E00 = None
    for s in range(steps + 1):
        t = s * dt
        Om = OMAX * (2 * t / T if t < T / 2 else 2 * (T - t) / T)
        m = rotz(n, al); E, parts, g0 = mod.eg(m)
        u0 = np.zeros_like(m); u0[0] = -m[1]; u0[1] = m[0]
        W += NORM * Om * float((g0 * u0).sum() * dv) * dt
        if s % 5 == 0:
            cn = mod.c(m); cun += S.wrap(cn - cprev); cprev = cn
            Hn = NORM * (E + float((v * Mmul(v, dn)).sum()) * dv); Ec = NORM * 0.5 * G * float(((n - psi) ** 2).sum() * dv)
            if E00 is None: E00 = Hn + Ec
            un = np.zeros_like(n); un[0] = -n[1]; un[1] = n[0]
            Omk = float((v * un).sum() / (un * un).sum())          # knot's lab-frame isorotation rate (projection)
            tl, tx = tilt(n, X, Y, Z)
            hist.append([t, Om, math.degrees(cun), Hn, Ec, D, W, Omk, tl, tx])
        F = dTdn(n, v, dn) - rotz(g0, -al) - G * (n - psi)
        p_ = H.tang(p_ + dt * F, n); p_[:, lat.mask] = 0
        v = solveM(n, p_ / 2, dn); v[:, lat.mask] = 0
        n = H.normalize(n + dt * v, lat); p_ = H.tang(p_, n); dn = Dn(n, h)
        v = solveM(n, p_ / 2, dn); v[:, lat.mask] = 0
        dvec = n - psi; d = np.sqrt((dvec ** 2).sum(0)); rate = solve_rate(d, G, nu0, sc, p)
        nu = np.where(d > 1e-14, G * d / np.maximum(rate, 1e-300), nu0)
        Eb = (dvec ** 2).sum(); psi = n - dvec * np.exp(-dt * G / nu)[None]
        D += NORM * 0.5 * G * float(Eb - ((n - psi) ** 2).sum()) * dv
        al += dt * Om
        if s % 250 == 0 or s == steps:
            json.dump(dict(tag=tag, G=G, nu0=nu0, sc=sc, p=p, T=T, OMAX=OMAX, dt=dt, cols="t Om lag_deg Hn Ec D W Omk tilt tiltx", hist=hist, done=(s == steps)), open(os.path.join(OUT, f"{tag}.json"), "w"))
            hh = hist[-1]; print(f"{tag} t={t:.1f} Om={Om:.3f} lag={hh[2]:.1f} Omk={hh[7]:.3f} Hn={hh[3]:.4f} Ec={hh[4]:.2e} D={D:.4f} W={W:.4f} clos={W-(hh[3]+hh[4]+D-E00):+.4f} tilt={hh[8]:.3f} ({time.time()-t0:.0f}s)", flush=True)
if __name__ == "__main__":
    if sys.argv[1] == "scale":
        lat, mod, n = base(); h = lat.h; u = np.zeros_like(n); u[0] = -n[1]; u[1] = n[0]
        U2 = float((u * u).sum() * h ** 3); print(json.dumps(dict(U2=U2, NORM=NORM, torque_per_nu_Omega=NORM * U2)))
    else:
        tag = sys.argv[2]; G, nu0, sc, p, T = map(float, sys.argv[3:8]); OMAX = float(sys.argv[8]) if len(sys.argv) > 8 else 0.8
        run(tag, G, nu0, sc, p, T, OMAX, dt=float(os.environ.get("DT", "0.04")))
