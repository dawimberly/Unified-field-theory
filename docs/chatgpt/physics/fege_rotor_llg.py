#!/usr/bin/env python3
"""PHY-114 (PRELIMINARY): LLG linear modes of a real-parameter FeGe skyrmion-tube cross-section (2D proxy for the ring/hopfion).
Energy density (Zheng et al. 2023 Eq. 1 without demag): A|grad m|^2 + D m.(curl m) - Ms m.B ;  m uniform along z (infinite tube, d/dz = 0) -> 2D, Bloch type.
Reduced units (DERIVED): length l = A/D, field B_D = D^2/(2 Ms A), time 1/(gamma B_D):
   b_eff = 4 Lap m - 4 curl m + h z,  h = B/B_D;  LL form  m_t = -[m x b + alpha m x (m x b)]/(1+alpha^2).
Demag: ASSUMED absent (bulk proxy, as in Zheng's bulk calculations with B_ext = 0.5 B_D, CITED); h = 0.5 (Zheng bulk value) and h = 1.0 (200 mT with no demag) reported.
Kicks: 'rot' = rigid isorotation of all spins about z by 0.05 rad (exactly the hopfion model's rotor/helicity coordinate);
       'ip' = in-plane field pulse (gyration modes); 'oop' = out-of-plane field pulse (breathing).
usage: fege_rotor_llg.py <h> [N] [dx]"""
import sys, os, math, json, time
import numpy as np
OUT = "/workspace/uft-work/runs/llg"; os.makedirs(OUT, exist_ok=True)
h = float(sys.argv[1]); N = int(sys.argv[2]) if len(sys.argv) > 2 else 128; dx = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
x = (np.arange(N) - N / 2 + 0.5) * dx; X, Y = np.meshgrid(x, x, indexing="ij"); R = np.hypot(X, Y); PH = np.arctan2(Y, X)
def lap(m): return (np.roll(m, 1, 1) + np.roll(m, -1, 1) + np.roll(m, 1, 2) + np.roll(m, -1, 2) - 4 * m) / dx**2
def d(f, ax): return (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * dx)
def curl(m): return np.stack([d(m[2], 1), -d(m[2], 0), d(m[1], 0) - d(m[0], 1)])
def beff(m, hz, hx=0.0):
    b = 4 * lap(m) - 4 * curl(m); b[2] += hz; b[0] += hx; return b
def energy(m, hz):
    gx = [d(m, 1), d(m, 2)]
    e = sum((g * g).sum(0) for g in gx) + (m * curl(m)).sum(0) - hz * m[2]   # in units A/l^2 ... (relative only)
    return float(e.sum() * dx * dx)
def rhs(m, hz, alpha, hx=0.0):
    b = beff(m, hz, hx); mxb = np.cross(m, b, axis=0); return -(mxb + alpha * np.cross(m, mxb, axis=0)) / (1 + alpha**2)
def rk4(m, dt, hz, alpha, hx=0.0):
    k1 = rhs(m, hz, alpha, hx); k2 = rhs(m + 0.5 * dt * k1, hz, alpha, hx); k3 = rhs(m + 0.5 * dt * k2, hz, alpha, hx); k4 = rhs(m + dt * k3, hz, alpha, hx)
    m = m + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4); return m / np.linalg.norm(m, axis=0)
# initial Bloch skyrmion, relax with strong damping
r0 = 4.0; th = math.pi * np.exp(-(R / r0) ** 2) * 1.0; th = np.where(R < 3 * r0, 2 * np.arctan(np.exp(-(R - r0) / 1.0)) * 1.0, 0.0) + 0 * th
th = 2 * np.arctan2(r0, R + 1e-9) * np.exp(-(R / (3 * r0)) ** 4)
m = np.stack([-np.sin(th) * np.sin(PH), np.sin(th) * np.cos(PH), np.cos(th)])
DT = 0.016 if dx >= 0.5 else 0.005
t0 = time.time(); E0 = energy(m, h)
for s in range(int(150 / DT)):
    m = rk4(m, DT, h, 1.0)
E1 = energy(m, h); msk = m[2] < 0
rad = math.sqrt((1 - m[2]).sum() * dx * dx / (2 * math.pi))
hel = float((m[0] * (-np.sin(PH)) + m[1] * np.cos(PH))[(R > 0.5 * rad) & (R < 1.5 * rad)].mean())
print(f"h={h}: relaxed E {E0:.2f}->{E1:.2f}, core m_z min {m[2].min():.3f}, effective radius sqrt(N/2pi) = {rad:.2f} l, mean azimuthal comp. {hel:+.3f} ({time.time()-t0:.0f}s)", flush=True)
np.save(os.path.join(OUT, f"sk_h{h}.npy"), m)
ALPHA = 0.001; TR = float(os.environ.get("TR", "400")); res = {}
w = np.exp(-(R / (2.5 * max(rad, 1))) ** 2)
for kick in ("rot", "ip", "oop"):
    mm = m.copy(); hx = 0.0; hz = h
    if kick == "rot":
        a = 0.05; c, s_ = math.cos(a), math.sin(a); mm = np.stack([c * m[0] - s_ * m[1], s_ * m[0] + c * m[1], m[2]])
    sig = []; t1 = time.time()
    for s in range(int(TR / DT)):
        t = s * DT; hxx = 0.02 if (kick == "ip" and t < 1.0) else 0.0; hzz = h + (0.02 if (kick == "oop" and t < 1.0) else 0.0)
        mm = rk4(mm, DT, hzz, ALPHA, hxx)
        if s % 5 == 0:
            az = mm[0] * (-np.sin(PH)) + mm[1] * np.cos(PH); rd = mm[0] * np.cos(PH) + mm[1] * np.sin(PH)
            sig.append([t, float((w * mm[0]).sum()), float((w * mm[1]).sum()), float((w * (1 - mm[2])).sum()), float((w * az).sum()), float((w * rd).sum())])
    res[kick] = sig; print(f"  kick {kick} done ({time.time()-t1:.0f}s)", flush=True)
json.dump(dict(h=h, N=N, dx=dx, DT=DT, ALPHA=ALPHA, radius=rad, helicity=hel, cols="t Mx My Ncore az rd", res=res), open(os.path.join(OUT, f"modes_h{h}.json"), "w"))
