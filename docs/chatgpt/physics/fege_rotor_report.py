#!/usr/bin/env python3
"""PHY-114 report: FFT ringdown spectra, mode identification, GHz conversion with FeGe (Zheng 2023) and near-Tc (Turgut 2017 sim) units."""
import json, os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); L = []
def P(s): print(s); L.append(s)
gam = 1.76085962784e11
A, Dm, Ms = 4.75e-12, 0.853e-3, 384e3
BD = Dm**2 / (2 * Ms * A); fu = gam * BD / (2 * math.pi) / 1e9; ell = A / Dm * 1e9
# Turgut 2017 SM micromagnetic parameters at 277 K (skyrmion phase): Msat=104.9e3, A=4.35e-13, D=4 pi A/70 nm (CITED via search excerpt of arXiv:1705.03397 SM)
At, Mt = 4.35e-13, 104.9e3; Dt = 4 * math.pi * At / 70e-9; BDt = Dt**2 / (2 * Mt * At); fut = gam * BDt / (2 * math.pi) / 1e9
P("PHY-114 FeGe skyrmion-tube LLG modes (PRELIMINARY; 2D cross-section proxy, no demag)")
P(f"Zheng 2023 params: l = A/D = {ell:.2f} nm, B_D = {BD*1e3:.1f} mT, frequency unit gamma B_D/2pi = {fu:.3f} GHz, L_D = 4 pi A/D = {4*math.pi*ell:.1f} nm")
P(f"Turgut 2017 near-Tc sim params (277 K): B_D = {BDt*1e3:.1f} mT, unit = {fut:.3f} GHz (Turgut SM quotes f_c = 1.87 GHz from the saturation field)")
def peaks(t, y, nmax=4):
    y = np.asarray(y) - np.mean(y); n = len(y); win = np.hanning(n); dt = t[1] - t[0]
    F = np.fft.fft(y * win, 8 * n); w = 2 * math.pi * np.fft.fftfreq(8 * n, dt); a = np.abs(F)
    out = []
    pos = np.argsort(-a)
    for i in pos:
        if abs(w[i]) < 0.02: continue
        if all(abs(w[i] - o[0]) > 0.04 for o in out): out.append((w[i], a[i]))
        if len(out) >= nmax: break
    amax = out[0][1] if out else 1
    return [(float(ww), float(aa / amax)) for ww, aa in out if aa / amax > 0.05]
for h in (0.5, 1.0):
    f = f"/workspace/uft-work/runs/llg/modes_h{h}.json"
    if not os.path.exists(f): P(f"\nh={h}: missing"); continue
    o = json.load(open(f)); P(f"\nh = B/B_D = {h} ({h*BD*1e3:.0f} mT internal field): skyrmion radius sqrt(N/2pi) = {o['radius']:.2f} l = {o['radius']*ell:.1f} nm (diameter {2*o['radius']*ell:.0f} nm); helicity <m.phi> = {o['helicity']:+.3f}; alpha_sim = {o['ALPHA']}; magnon gap omega = h -> {h*fu:.2f} GHz")
    for kick, sigs in (("rot", ("Ncore", "az")), ("oop", ("Ncore",)), ("ip", ("M+",))):
        a = np.array(o["res"][kick]); t = a[:, 0]
        for sname in sigs:
            if sname == "M+": y = a[:, 1] + 1j * a[:, 2]
            else: y = a[:, {"Ncore": 3, "az": 4}[sname]]
            pk = peaks(t, y)
            desc = ", ".join(f"w'={w:+.3f} -> {abs(w)*fu:.2f} GHz [near-Tc units {abs(w)*fut:.2f}] (rel {r:.2f})" for w, r in pk)
            P(f"  kick {kick:3s} signal {sname:5s}: {desc}")
P("\nSign convention for M+ = Mx + i My: positive w' = counterclockwise viewed from +z (the field direction), same sense as free Larmor precession.")
open(os.path.join(D, "fege_rotor_results.txt"), "w").write("\n".join(L) + "\n")
