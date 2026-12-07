#!/usr/bin/env python3
"""PHY-108: map the dimensionless hopfion model (kappa=0.5, M=1) onto FeGe with no tuning.  PRELIMINARY.
Model (unnormalised density, lengths x in model units):  e = d_i n.d_i n + 1/2|d_i n x d_j n|^2 + kappa n.curl n + M(1-n3)/2 ; reported E_norm = NORM*int e.
Micromagnetics (CITED Zheng et al. Nature 623, 718 (2023), Methods, fetched via PMC10665190): E = int [A |grad m|^2 + D m.curl m - Ms m.B] d^3r.
Map r = L x  (DERIVED):  A L int (d m)^2 + D L^2 int m.curl m + Ms B L^3 int (1-m3)  =  A L * int[(d m)^2 + kappa m.curl m + M (1-m3)/2]
   =>  L = kappa A / D ,  B = M A / (2 Ms L^2) = (M/kappa^2) * B_D  with B_D = D^2/(2 Ms A) ,  E_unit(unnormalised) = A L ,  E_SI = E_norm * A L / NORM.
Quartic term 1/2|dn x dn|^2 -> C4 int |d m x d m|^2 d^3r with C4 = A L^2 / 2 : NO measured counterpart in FeGe (ASSUMED).
LL time (DERIVED): dm/dt = -gamma m x B_eff, B_eff = -(1/Ms) dE/dm = -(A/(Ms L^2)) g  =>  t_unit = Ms L^2/(gamma A).
Overdamped (Gilbert) limit: dm/dt = -(alpha/(1+alpha^2)) (gamma A/(Ms L^2)) P g, vs PHY-87 flow dn/dtau = -P G^-1 g  =>  t_SI = tau (1+alpha^2) t_unit / alpha  (G≈1 at long wavelength, ASSUMED)."""
import os, sys, math, numpy as np
D_ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D_)
OUT = os.path.join(D_, "chiral_magnet_mapping_results.txt"); open(OUT, "w").write("")
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); open(OUT, "a").write(s + "\n")
NORM = 1 / (32 * math.sqrt(2) * math.pi ** 2)
# CITED inputs (fetched this session)
A, Dm, Ms = 4.75e-12, 0.853e-3, 384e3                     # FeGe, Zheng 2023 Methods
gam = 1.76085962784e11                                     # CODATA electron gyromagnetic ratio (NIST, magnitude), s^-1 T^-1
kB, e = 1.380649e-23, 1.602176634e-19                      # NIST exact
alphas = {"FeGe single crystal 264 K (Turgut 2017)": 0.066, "sputtered FeGe film 263 K (Turgut 2017, quoted)": 0.021, "FeGe/MgO film 310 K (Zhang, quoted in Turgut 2017)": 0.0036}
kap, M = 0.5, 1.0
L = kap * A / Dm; LD = 4 * math.pi * A / Dm; BD = Dm ** 2 / (2 * Ms * A); B = M * A / (2 * Ms * L ** 2)
EU = A * L; EN = EU / NORM; tU = Ms * L ** 2 / (gam * A); C4 = A * L ** 2 / 2
P("PHY-108 chiral-magnet mapping (PRELIMINARY). Inputs CITED: FeGe A=4.75 pJ/m, D=0.853 mJ/m^2, Ms=384 kA/m (Zheng et al. Nature 2023); gamma_e=1.76085962784e11 s^-1 T^-1 (CODATA/NIST); kB, e exact (NIST).")
P(f"L_unit = kappa A/D = {L*1e9:.3f} nm   (helix period L_D = 4 pi A/D = {LD*1e9:.1f} nm; L_D/L_unit = 4 pi/kappa = {LD/L:.2f})")
P(f"Field: B = (M/kappa^2) B_D = {B:.3f} T ; B_D = D^2/(2 Ms A) = {BD:.4f} T. Vacuum stability kappa^2<M  <=>  B > B_D (DERIVED: same condition).")
P(f"E_unit (unnormalised) = A L = {EU:.3e} J = {EU/e*1e3:.1f} meV ; one NORM-energy unit = A L/NORM = {EN/e:.2f} eV = {EN/kB:.3e} K")
P(f"t_unit (LL precession) = Ms L^2/(gamma A) = {tU*1e12:.3f} ps ; 1/(2 pi t_unit) = {1/(2*math.pi*tU)/1e9:.2f} GHz")
P(f"Quartic coefficient that the model needs: C4 = A L^2/2 = {C4:.3e} J m  (no measured FeGe counterpart; ASSUMED)")
# knot size from saved minimisers
for g, (N, h) in (("A", (51, 0.2)), ("C", (77, 0.13))):
    n = np.load(f"/workspace/uft-work/runs/base_{g}_k0.5.npy"); x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); r = np.sqrt(X**2 + Y**2 + Z**2); rho = np.sqrt(X**2 + Y**2)
    s = (1 - n[2]) / 2; rms = math.sqrt(float((s * r**2).sum() / s.sum()))
    core = n[2] < 0; Rring = float(rho[n[2] < -0.9].mean()); Rout = float(rho[core].max()); zh = float(np.abs(Z[core]).max())
    P(f"knot size grid {g}: <r^2>^1/2 of (1-n3)/2 = {rms:.2f} -> {rms*L*1e9:.2f} nm ; ring of n3<-0.9 at rho = {Rring:.2f} -> {Rring*L*1e9:.2f} nm ; n3<0 region: outer rho {Rout:.2f} ({Rout*L*1e9:.2f} nm, diameter {2*Rout*L*1e9:.1f} nm), half-height {zh:.2f} ({zh*L*1e9:.2f} nm)")
rows = []
def row(name, val_model, si, note):
    rows.append((name, val_model, si, note)); P(f"  {name:45s} model {val_model:<14} -> {si:40s} [{note}]")
P("\nSI conversions:")
for nm, Ebar, lab in (("knot total energy E(κ=0.5) grid A/C", (1.18956, 1.20967), "DERIVED (PHY-87 saved fields)"),
                      ("rigid phase-slip barrier 2A", (0.18386,), "DERIVED PHY-87"),
                      ("relaxed barrier (string, grid A)", (0.1692,), "DERIVED PHY-87 §6"),
                      ("relaxed barrier (string, grid B)", (0.15468,), "DERIVED PHY-87 §6")):
    s = ", ".join(f"{x*EN/e:.2f} eV = {x*EN/kB:.2e} K" for x in Ebar)
    row(nm, "/".join(str(x) for x in Ebar), s, lab)
# Arrhenius check at the observation temperature
for T in (95, 180, 200):
    P(f"  thermal: barrier/kT at {T} K = {0.1547*EN/(kB*T):.0f} (grid B relaxed barrier) -> thermal release rate ~ f0 exp(-that): none")
# magnon gap
wg_rel = math.sqrt(M - kap**2) / 2
wLL0 = M / (2 * tU); wLLmin = (M - kap**2) / (2 * tU)
row("magnon gap, LL (k=kappa/2 minimum)", f"(M-κ²)/2={((M-kap**2)/2):.3f}", f"{wLLmin/2/math.pi/1e9:.2f} GHz = gamma(B-B_D)/2pi = {gam*(B-BD)/2/math.pi/1e9:.2f} GHz", "DERIVED")
row("uniform (k=0) mode, LL = Larmor", "M/2=0.5", f"{wLL0/2/math.pi/1e9:.2f} GHz = gamma B/2pi", "DERIVED")
row("relativistic-model gap 0.433 (c=1 convention)", f"{wg_rel:.3f}", f"naive 0.433/t_unit: {wg_rel/tU/2/math.pi/1e9:.2f} GHz; Hessian map 2ω²/t_unit: {2*wg_rel**2/tU/2/math.pi/1e9:.2f} GHz (= LL gap)", "ASSUMED map")
w_rot = 0.36
row("rotor ω≈0.36 (PHY-105)", "0.36", f"naive ω/t_unit: {w_rot/tU/2/math.pi/1e9:.2f} GHz; Hessian map 2ω²/t_unit: {2*w_rot**2/tU/2/math.pi/1e9:.2f} GHz", "ASSUMED map, UNVERIFIED")
# release threshold under rotating DMI frame (overdamped)
Om_c = 1.175 * 0.3323
P(f"\nRelease threshold (PHY-87 §7.2): Ω_c,true = 1.175 × 0.3323 = {Om_c:.3f} per model time (overdamped G-flow). Ramp rates span r = 0.00375–0.0375 Ω_c(est)/model time; delay exponent β = 0.26 (dimensionless).")
for k, a in alphas.items():
    s = (1 + a**2) * tU / a                                 # seconds per model time unit
    row(f"Ω_c, α={a} ({k})", f"{Om_c:.3f}", f"{Om_c/s:.3e} rad/s = {Om_c/s/2/math.pi/1e6:.1f} MHz frame rotation; Larmor-equivalent ΔB = Ω/γ = {Om_c/s/gam*1e3:.2f} mT; model time unit = {s*1e12:.1f} ps; slowest ramp 0.00375 Ω_c(est)/unit -> {0.00375*0.3323/s**2:.2e} rad/s^2", "ASSUMED (overdamped, G≈1)")
P("\nComparisons with measurements (CITED, fetched this session):")
P("  * FeGe hopfion rings (Zheng 2023): observed in 180-nm-thick plates, images ~450×450 nm², fields ~150–450 mT (rings at 200 mT), T=95–200 K; L_D = 70 nm.")
P("  * Ir/Co/Pt hopfions (Kent 2021): 400-nm-diameter, 95-nm-thick disks.")
P("  * FeGe resonances (Turgut et al., J. Appl. Phys. 122, 183902 (2017), search excerpt): skyrmion CW 2–4 GHz, CCW 1–2 GHz; simulated 1.925/2.55/3.55 GHz; α = 0.066 (crystal, 264 K).")
