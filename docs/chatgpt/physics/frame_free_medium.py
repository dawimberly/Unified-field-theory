#!/usr/bin/env python3
"""PHY-112 part B (PRELIMINARY): frame-free nonlinear medium.  Relativistic scalar chi with DBI-type K-essence kinetic term
   L_chi = K(X),  K = (1 - sqrt(1 - 2 BETA X))/BETA  (-> X as BETA -> 0),  X = (chi_t^2 - |grad chi|^2)/2   (c = 1 = the light cone of n's kinetic term; no medium rest frame:
   the vacuum chi = 0 is boost invariant; K'(X) = (1-2 BETA X)^-1/2 grows without bound as chi_t -> 1/sqrt(BETA): stiffens at high rate = frame-free analogue of shear thickening; ASSUMED form).
   Coupling L_int = -G chi (rho[m] - rho0), rho = kappa m.curl m (density invariant under the model's combined space+spin rotation).
   Hamiltonian form: pi = K'(X) chi_t,  pi_t = div(K' grad chi) - G (rho - rho0) - SIG pi (sponge r > 8 of the 101^3 medium grid),
   chi_t = pi sqrt((1 + BETA |grad chi|^2)/(1 + BETA pi^2)) (closed form; well-posed for gradient-dominated X<0, unlike K = X + beta X^2).  n: PHY-105/109/110 full-kinetic integrator, no damping term.
   New constants set by hand: G, BETA (c = 1 fixed by Lorentz invariance).
usage: frame_free_medium.py drive <tag> <G> <BETA> <T> [OMAX]"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from medium_damping import *
import medium_damping as MD
COUPLE = "static"; CS = 1.0
OUTK = "/workspace/uft-work/runs/ffm"; os.makedirs(OUTK, exist_ok=True)
BETA = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
def run(mode, tag, G, CS, T, par, dt=0.04):
    global BETA
    lat, mod, n = base(); N, h = lat.N, lat.h; dv = h ** 3; n = n.copy()
    off = (NP - N) // 2; sl = (slice(off, off + N),) * 3
    xp = (np.arange(NP) - (NP - 1) / 2) * h; XP, YP, ZP = np.meshgrid(xp, xp, xp, indexing="ij"); RP = np.sqrt(XP**2 + YP**2 + ZP**2)
    sigp = np.where(RP > RSP, SIG0 * ((RP - RSP) / (xp[-1] - RSP)) ** 2, 0.0)
    rho0 = KAPPA * (n * curl(n, h)).sum(0)
    phi = np.zeros((NP,) * 3); pv = np.zeros_like(phi); pi_ = np.zeros_like(phi)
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
            tk = (v * Mmul(v, dn)).sum(0); G2h = CS**2 * sum((np.roll(phi, -1, a) - phi)**2 for a in range(3)) / h**2; Xh = 0.5 * (pv**2 - G2h); sq = np.sqrt(np.maximum(1 - 2 * BETA * Xh, 1e-12)); Kh = Xh if BETA == 0 else (1 - sq) / BETA; Eph = NORM * float((pv**2 / sq - Kh).sum() * dv)
            hist.append([t, Om, math.degrees(cun), NORM * (E + tk.sum() * dv), Eph, NORM * G * float((phi[sl] * src).sum() * dv) if COUPLE == "static" else 0.0, Dph, W])
        F = dTdn(n, v, dn) - g
        p = H.tang(p + dt * F, n); p[:, lat.mask] = 0
        v = solveM(n, p / 2, dn); v[:, lat.mask] = 0
        n = H.normalize(n + dt * v, lat); p = H.tang(p, n); dn = Dn(n, h)
        v = solveM(n, p / 2, dn); v[:, lat.mask] = 0
        gr = [(np.roll(phi, -1, a) - phi) / h for a in range(3)]; G2 = CS**2 * sum(q * q for q in gr)
        Kp = 1 / np.sqrt(np.maximum(1 - BETA * (pv**2 - G2), 1e-12))     # K'(X), DBI
        divf = sum((Kp * q - np.roll(Kp * q, 1, a)) / h for a, q in enumerate(gr)) * CS**2
        force = divf - sigp * pi_
        force[sl] -= G * src
        Dph += NORM * float((sigp * pi_ * pv).sum() * dv) * dt
        pi_ += dt * force
        G2n = CS**2 * sum(((np.roll(phi, -1, a) - phi) / h)**2 for a in range(3))
        pv = pi_ * np.sqrt((1 + BETA * G2n) / (1 + BETA * pi_**2)); phi += dt * pv
        al += dt * Om
        if s % 250 == 0 or s == steps:
            json.dump(dict(mode=mode, tag=tag, G=G, CS=CS, T=T, par=par, dt=dt, cols="t Om lag_deg Hn Ephi Eint Dphi W", BETA=BETA, hist=hist, done=(s == steps)), open(os.path.join(OUTK, f"{tag}.json"), "w"))
            print(f"{tag} t={t:.1f} Om={Om:.3f} lag={hist[-1][2]:.2f} Hn={hist[-1][3]:.5f} Eph={hist[-1][4]:.2e} Dph={Dph:.2e} W={W:.4f} ({time.time()-t0:.0f}s)", flush=True)


if __name__ == "__main__":
    tag, G, T = sys.argv[2], float(sys.argv[3]), float(sys.argv[5]); OMAX = float(sys.argv[6]) if len(sys.argv) > 6 else 0.8
    run("drive", tag, G, 1.0, T, OMAX, dt=float(os.environ.get("DT", "0.04")))
