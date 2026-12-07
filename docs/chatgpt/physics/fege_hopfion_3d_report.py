#!/usr/bin/env python3
"""PHY-115 report: FFT of 3D FeGe hopfion ringdowns (fege_hopfion_3d.py), GHz conversion (Zheng 2023 FeGe constants, NIST gamma)."""
import json, os, sys, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); L = []
def P(s): print(s); L.append(s)
gam = 1.76085962784e11                      # CITED NIST, fetched 2026-12-07
A, Dm, Ms = 4.75e-12, 0.853e-3, 384e3       # CITED Zheng et al. 2023 (PMC10665190), fetched 2026-12-07
BD = Dm**2 / (2 * Ms * A); fu = gam * BD / (2 * math.pi) / 1e9; ell = A / Dm * 1e9
def peaks(t, y, nmax=5):
    y = np.asarray(y) - np.mean(y); n = len(y); win = np.hanning(n); dt = t[1] - t[0]
    F = np.fft.fft(y * win, 8 * n); w = 2 * math.pi * np.fft.fftfreq(8 * n, dt); a = np.abs(F)
    out = []
    for i in np.argsort(-a):
        if abs(w[i]) < 0.02: continue
        if all(abs(w[i] - o[0]) > 0.04 for o in out): out.append((w[i], a[i]))
        if len(out) >= nmax: break
    amax = out[0][1] if out else 1
    return [(float(ww), float(aa / amax)) for ww, aa in out if aa / amax > 0.05]
P("PHY-115 FeGe 3D hopfion ring LLG ringdown (PRELIMINARY; coarse grid, no demag, anchored slab)")
P(f"Units: l = A/D = {ell:.2f} nm, B_D = {BD*1e3:.1f} mT, f unit = gamma B_D/2pi = {fu:.3f} GHz")
for f in sys.argv[1:]:
    o = json.load(open(f)); h = o["h"]
    P(f"\nfile {os.path.basename(f)}: h = {h} ({h*BD*1e3:.0f} mT), grid {o['NX']}x{o['NX']}x{o['NZ']} dx={o['dx']} l, Hopf charge after relax Q = {o['Q']:+.3f}, ring radius <rho> = {o['Rring']:.2f} l = {o['Rring']*ell:.0f} nm")
    P(f"  bulk magnon gap w'=h -> {h*fu:.2f} GHz; slab pinned lowest uniform-plane mode (DERIVED) w' = h - 1 + 4 pi^2/Lz^2 with Lz=(NZ-1)dx -> {h-1+4*math.pi**2/((o['NZ']-1)*o['dx'])**2:+.3f}")
    P(f"  2D-proxy extrapolation (ASSUMED, PHY-114 ratio 0.84 h) -> w'={0.84*h:.3f} -> {0.84*h*fu:.2f} GHz")
    cols = o["cols"].split()
    for kick, sig in o["res"].items():
        a = np.array(sig); t = a[:, 0]
        for sname in ("N", "hel", "Rring", "Zabs", "M+"):
            y = a[:, 5] + 1j * a[:, 6] if sname == "M+" else a[:, cols.index(sname)]
            pk = peaks(t, y)
            P(f"  kick {kick:3s} {sname:5s}: " + ", ".join(f"w'={w:+.3f} ({abs(w)*fu:.2f} GHz, rel {r:.2f})" for w, r in pk))
open(os.path.join(D, "fege_hopfion_3d_results.txt"), "w").write("\n".join(L) + "\n")
