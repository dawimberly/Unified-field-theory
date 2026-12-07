#!/usr/bin/env python3
"""PHY-109 (PRELIMINARY): PHY-87 rotating-DMI-frame drive with FULL second-order Skyrme-Faddeev kinetic term (PHY-105 integrator,
Lorentz-invariant kinetic t = |v|^2 + sum|v x d_i n|^2) and damping at field-allowed levels (eta = 0, 0.002, 0.01) plus a sponge.
Grid A (N=51, h=0.2, kappa=0.5, M=1).  Lab frame: potential E_alpha[n] = E0[R_alpha n], alpha' = Omega(t) (as PHY-87/104).
Hamilton form (PHY-105, DERIVED there): p = 2 M(n) v, dp/dt = dT/dn - grad E_alpha - (sigma + eta) p.
Energy budget (DERIVED): W(t) = int Omega dE_alpha/dalpha dt = Delta H_lab + D_sponge + D_eta.
  rotor kinetic: Omega_k = <v,Mu>/<u,Mu>, u = e3 x n, E_rk = Omega_k^2 <u,Mu>;  lock potential U(phi) = A(1 - cos phi), 2A = 0.18386 (PHY-87 rigid)
  radiation = energy outside sphere r > RS + cumulative sponge loss;  internal = (H inside RS) - E0 - E_rk - U.
Drive: Omega ramps 0 -> OMAX -> 0 over T (ASSUMED OMAX = 0.8 ~ 1.85 omega_gap, T = 100).
usage: zero_damping_drive.py <tag> <eta> [T] [OMAX]"""
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
H = S.H; NORM = S.NORM
OUT = "/workspace/uft-work/runs/zd"; os.makedirs(OUT, exist_ok=True)
KAPPA, MZ = 0.5, 1.0; A_LOCK = 0.18386 / 2; RS = 3.0; W_SP = 1.0; S0 = 1.0

def rotz(n, a):
    c, s = math.cos(a), math.sin(a); m = n.copy(); m[0] = c * n[0] - s * n[1]; m[1] = s * n[0] + c * n[1]; return m
def Dn(f, h): return [(np.roll(f, -1, ax + 1) - np.roll(f, 1, ax + 1)) / (2 * h) for ax in range(3)]
def Dsc(f, h, ax): return (np.roll(f, -1, ax + 1) - np.roll(f, 1, ax + 1)) / (2 * h)
def curl(n, h):
    d = lambda f, ax: (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * h)
    return np.stack([d(n[2], 1) - d(n[1], 2), d(n[0], 2) - d(n[2], 0), d(n[1], 0) - d(n[0], 1)])

def run(tag, eta, T=100.0, OMAX=0.8, dt=0.04):
    lat = S.lattice("A"); mod = S.Model(lat, KAPPA); N, h = lat.N, lat.h; dv = h ** 3
    n = np.load(os.path.join(S.OUT, "base_A_k0.5.npy")).copy(); E0 = NORM * mod.eg(n)[0]; c0 = mod.c(n); S0abs = abs(mod.S(n))
    x = (np.arange(N) - (N - 1) / 2) * h; X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); r = np.sqrt(X**2 + Y**2 + Z**2)
    Lin = x[-1 - H.WCLAMP]; d = np.maximum(np.maximum(abs(X), abs(Y)), abs(Z))
    sig = np.where(d > Lin - W_SP, S0 * ((d - (Lin - W_SP)) / W_SP) ** 2, 0.0); out = r > RS
    probes = [(i, j, k) for (i, j, k) in [(N//2 + 16, N//2, N//2), (N//2, N//2 + 16, N//2), (N//2, N//2, N//2 + 16), (N//2 + 11, N//2 + 11, N//2)]]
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
    v = np.zeros_like(n); dn = Dn(n, h); p = 2 * Mmul(v, dn); al = 0.0; W = 0.0; Dsp = 0.0; Deta = 0.0
    hist = []; cprev = c0; cun = 0.0; t0 = time.time(); steps = int(round(T / dt))
    for s in range(steps + 1):
        t = s * dt; Om = OMAX * (2 * t / T if t < T / 2 else 2 * (T - t) / T)
        m = rotz(n, al); E, parts, g0 = mod.eg(m); g = rotz(g0, -al)
        u0 = np.zeros_like(m); u0[0] = -m[1]; u0[1] = m[0]
        tau = float((g0 * u0).sum() * dv)                     # dE_alpha/dalpha (unnormalised)
        Mv = Mmul(v, dn); tk = (v * Mv).sum(0)
        lossd = ((sig + eta) * (p * v).sum(0))                # dissipation density rate (unnormalised)
        if s % 10 == 0:
            cn = mod.c(m); cun += S.wrap(cn - cprev); cprev = cn
            u = np.zeros_like(n); u[0] = -n[1]; u[1] = n[0]; Mu = Mmul(u, dn); uMu = float((u * Mu).sum()); Omk = float((v * Mu).sum()) / uMu
            Erk = NORM * Omk ** 2 * uMu * dv
            ed = lat.e2 + lat.e4 + MZ * 0.5 * (1 - m[2]) + KAPPA * (m * curl(m, h)).sum(0)
            Etot = NORM * (E + tk.sum() * dv); Eout = NORM * ((ed + tk)[out].sum() * dv)
            phi = cun; U = A_LOCK * (1 - math.cos(phi))
            pr = [[float(n[0][q]), float(n[1][q]), float(n[2][q])] for q in probes]
            hist.append(dict(t=t, Om=Om, lag=math.degrees(cun), W=W, H=Etot - E0, Eout=Eout, Dsp=Dsp, Deta=Deta, Erk=Erk, Omk=Omk, U=U,
                             internal=(Etot - Eout) - E0 - Erk - U, coh=float(abs(mod.S(m)) / S0abs), probes=pr))
        # step (symplectic-Euler as PHY-105)
        W += NORM * Om * tau * dt
        Dsp += NORM * float((sig * (p * v).sum(0)).sum() * dv) * dt; Deta += NORM * float((eta * (p * v).sum(0)).sum() * dv) * dt
        F = dTdn(n, v, dn) - g - (sig + eta) * p
        p = H.tang(p + dt * F, n); p[:, lat.mask] = 0
        v = solveM(n, p / 2, dn); v[:, lat.mask] = 0
        n = H.normalize(n + dt * v, lat); p = H.tang(p, n); dn = Dn(n, h)
        v = solveM(n, p / 2, dn); v[:, lat.mask] = 0
        al += dt * Om
        if s % 250 == 0 or s == steps:
            q = H.hopf_charge(n, h) if s % 1000 == 0 or s == steps else None
            json.dump(dict(tag=tag, eta=eta, T=T, OMAX=OMAX, dt=dt, RS=RS, W_SP=W_SP, S0=S0, Lin=Lin, E0=E0, hist=hist, done=(s == steps)), open(os.path.join(OUT, f"{tag}.json"), "w"))
            hh = hist[-1]
            print(f"{tag} t={t:.1f} Om={Om:.3f} lag={hh['lag']:.1f} W={W:.4f} H={hh['H']:.4f} Dsp={Dsp:.4f} Deta={Deta:.4f} Erk={hh['Erk']:.4f} Omk={hh['Omk']:.3f} int={hh['internal']:.4f} Eout={hh['Eout']:.4f} Q={q} ({time.time()-t0:.0f}s)", flush=True)

if __name__ == "__main__":
    run(sys.argv[1], float(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 100.0, float(sys.argv[4]) if len(sys.argv) > 4 else 0.8, dt=float(os.environ.get("DT", "0.04")))
