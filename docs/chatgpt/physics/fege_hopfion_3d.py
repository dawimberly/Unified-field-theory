#!/usr/bin/env python3
"""PHY-115 (PRELIMINARY): 3D LLG modes of a FeGe hopfion ring in a confined slab (ASSUMED stabilisation: Sutcliffe / Tai-Smalyukh-type slab,
m = +z fixed on the top and bottom planes = strong perpendicular surface anchoring; periodic in x, y; internal field h = B/B_D along +z; no demag).
Same reduced units as PHY-114: length l = A/D, field B_D = D^2/(2 Ms A), time 1/(gamma B_D);  b = 4 Lap m - 4 curl m + h z.
Initial state: Hopf map (stereographic R^3 -> S^3 -> S^2, scale a), helicity free (relaxation picks it).  Relax by projected gradient flow,
check Hopf charge (Whitehead integral, FFT, slab padded to a cube with m = +z).  Kicks: rigid isorotation 0.05 rad ('rot') and a short out-of-plane
field pulse ('oop'); ringdown at alpha = 0.001; signals: reversed volume N, helicity <m.phi_hat>, ring radius.
usage: fege_hopfion_3d.py <h> <NX> <NZ> <dx> <a> <relaxT> <ringT> [kicks]"""
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hopfion_unlocking_3d import hopf_charge
OUT = "/workspace/uft-work/runs/hop3d"
h, NX, NZ, dx, a0, TRX, TRG = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])
KICKS = sys.argv[8].split(",") if len(sys.argv) > 8 else ["rot", "oop"]
x = (np.arange(NX) - NX / 2 + 0.5) * dx; z = (np.arange(NZ) - (NZ - 1) / 2) * dx
X, Y, Z = np.meshgrid(x, x, z, indexing="ij"); RHO = np.hypot(X, Y); PH = np.arctan2(Y, X)
def fix(m): m[:, :, :, 0] = 0; m[2, :, :, 0] = 1; m[:, :, :, -1] = 0; m[2, :, :, -1] = 1; return m
def sh(f, s, ax): return np.roll(f, s, ax)
def lap(m): return (sh(m, 1, 1) + sh(m, -1, 1) + sh(m, 1, 2) + sh(m, -1, 2) + sh(m, 1, 3) + sh(m, -1, 3) - 6 * m) / dx**2
def d(f, ax): return (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * dx)
def curl(m): return np.stack([d(m[2], 1) - d(m[1], 2), d(m[0], 2) - d(m[2], 0), d(m[1], 0) - d(m[0], 1)])
def beff(m, hz): b = 4 * lap(m) - 4 * curl(m); b[2] += hz; return b
def rhs(m, hz, al):
    b = beff(m, hz); mxb = np.cross(m, b, axis=0); r = -(mxb + al * np.cross(m, mxb, axis=0)) / (1 + al * al); r[:, :, :, 0] = 0; r[:, :, :, -1] = 0; return r
def rk4(m, dt, hz, al):
    k1 = rhs(m, hz, al); k2 = rhs(m + .5 * dt * k1, hz, al); k3 = rhs(m + .5 * dt * k2, hz, al); k4 = rhs(m + dt * k3, hz, al)
    m = m + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4); return m / np.linalg.norm(m, axis=0)
def Q(m):
    Np = max(NX, NZ); pad = np.zeros((3, Np, Np, Np)); pad[2] = 1; o = (Np - NZ) // 2; pad[:, :, :, o:o + NZ] = m; return float(hopf_charge(pad, dx))
def Nrev(m): return float((1 - m[2]).sum() * dx**3)
# Hopf-map initial state
r2 = (X**2 + Y**2 + Z**2) / a0**2
SZ = -1.0 if os.environ.get("FLIP") else 1.0
Z1 = 2 * (X + 1j * Y) / a0 / (1 + r2); Z0 = (2 * SZ * Z / a0 + 1j * (r2 - 1)) / (1 + r2)
W = Z1 / (Z0 + 1e-12); W = W * np.exp(1j * float(os.environ.get("HEL0", "0")))
m = np.stack([2 * W.real, 2 * W.imag, 1 - np.abs(W)**2]) / (1 + np.abs(W)**2); m = fix(m)
t0 = time.time(); print(f"init Q={Q(m):+.3f} N={Nrev(m):.1f}", flush=True)
DT = dx**2 / 30; hist = []
for s in range(int(TRX / DT) + 1):
    b = beff(m, h); bt = b - (b * m).sum(0) * m; m = fix(m + DT * bt); m /= np.linalg.norm(m, axis=0)
    if s % int(10 / DT) == 0:
        q = Q(m); hist.append([s * DT, q, Nrev(m), float(m[2].min())]); print(f"relax t={s*DT:.0f} Q={q:+.3f} N={Nrev(m):.1f} mz_min={m[2].min():.3f} ({time.time()-t0:.0f}s)", flush=True)
np.save(os.path.join(OUT, f"hop_h{h}.npy"), m)
w = (1 - m[2]); Rring = float((w * RHO).sum() / w.sum())
print(f"relaxed: Q={Q(m):+.3f}, N={Nrev(m):.1f} l^3, ring radius <rho>_(1-mz) = {Rring:.2f} l, mz_min {m[2].min():.3f}", flush=True)
res = {}; DTr = float(os.environ.get("DTR", "0.02"))
for kick in KICKS:
    mm = m.copy()
    if kick == "rot":
        c, s_ = math.cos(0.05), math.sin(0.05); mm = fix(np.stack([c * m[0] - s_ * m[1], s_ * m[0] + c * m[1], m[2]]))
    if kick == "ip":  # uniform tilt about y by 0.02 rad (impulsive in-plane kick)
        c, s_ = math.cos(0.02), math.sin(0.02); mm = fix(np.stack([c * m[0] + s_ * m[2], m[1], -s_ * m[0] + c * m[2]]))
    sig = []; t1 = time.time()
    for s in range(int(TRG / DTr)):
        t = s * DTr; hz = h + (0.02 if (kick == "oop" and t < 1.0) else 0.0)
        mm = rk4(mm, DTr, hz, 0.001)
        if s % 5 == 0:
            ww = 1 - mm[2]; az = mm[0] * (-np.sin(PH)) + mm[1] * np.cos(PH)
            sig.append([t, float(ww.sum() * dx**3), float((ww * az).sum() * dx**3), float((ww * RHO).sum() / ww.sum()), float((ww * np.abs(Z)).sum() / ww.sum()), float(mm[0].sum()), float(mm[1].sum())])
        if s % 1000 == 0: print(f"  {kick} t={t:.0f} ({time.time()-t1:.0f}s)", flush=True)
    res[kick] = sig
    json.dump(dict(h=h, NX=NX, NZ=NZ, dx=dx, a0=a0, relax=hist, Rring=Rring, Q=Q(m), cols="t N hel Rring Zabs Mx My", res=res), open(os.path.join(OUT, f"modes3d_h{h}.json"), "w"))
print("done", flush=True)
