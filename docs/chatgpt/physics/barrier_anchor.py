#!/usr/bin/env python3
"""PHY-90: anchor the model's release barrier to a measured ionization energy; does a self-consistent SI scale emerge?  No fit to 0.35-0.9 as.
Inputs: barrier_anchor_inputs_2026-12-06.txt (NIST WebBook IE for He and H2, CODATA 2022; fetched this session); committed PHY-87 files (nothing recalled).
Model structure (DERIVED from the committed functional  E = NORM*int[A (dn)^2 + (B/2)|dn x dn|^2 + ... ], code A=B=1): L0 = sqrt(B/A), E0 = sqrt(AB), E0*L0 = B.
Committed energies are reported as E_code = NORM * E_unnormalised, NORM = 1/(32 sqrt2 pi^2) (CITED Sutcliffe 0705.1468), so 1 Sutcliffe unit = E0/NORM.
Anchor (ASSUMED, Dan's option 1): pinned-180 barrier  =  measured IE.   Then  E0 = IE * NORM / barrier_code.
Second input needed for L0 (ASSUMED):  B = g * hbar c  (g dimensionless; g = 1: the Skyrme coefficient equals one quantum of hbar-scale action).  L0 = B/E0.
Time (ASSUMED, as PHY-89): t0 = L0/c.  Delay law D = t0*B_fit*(3 t0/tau)^(-beta) (FITTED to committed model delays; extrapolated outside T = 80-800 in model time)."""
import re, math, os
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
C = 299792458.0                                   # m/s exact (CODATA 2022)
HBAR_EVS = 6.582119569e-16                        # eV s (exact, CODATA 2022)
HBARC_EVM = HBAR_EVS * C                          # eV m
MEC2_EV = 0.51099895069e6                         # eV (CODATA 2022)
A0 = 5.29177210544e-11                            # m
IE = {"He": 24.58741, "H2": 15.42593}             # eV, NIST WebBook (evaluated)
NORM = 1.0 / (32 * math.sqrt(2) * math.pi ** 2)
txt = open(os.path.join(D, "spin_orbit_drive_results.txt")).read()
Ts = [float(x) for x in re.findall(r"^   T=(\d+) r=", txt, re.M)]
fits = {}
for lab in ("low", "mid", "high"):
    m = re.search(r"FITTED delay vs TRUE threshold \(%s=([0-9.]+), 6 rates\): beta = ([0-9.]+) \+- ([0-9.]+).*delays ([0-9., ]+)" % lab, txt)
    d = np.array([float(x) for x in m.group(4).split(",")]); Tsel = sorted(t for t in Ts if t >= 80)
    r = 3.0 / np.array(Tsel); p = np.polyfit(np.log(r), np.log(d), 1)
    fits[lab] = dict(beta=-p[0], B=math.exp(p[1]), T=Tsel)
EB = float(re.search(r"\[base B\] E=([0-9.]+)", txt).group(1))
bar = {k: float(v) for k, v in re.findall(r"grid ([BC]) h=[0-9.]+: .*?pinned-180 single point=([0-9.]+)", txt)}
loc = open(os.path.join(D, "spin_orbit_locking_results.txt")).read()
RA = float(re.search(r"\[base_A_k0.5\].*?R=([0-9.]+)", loc).group(1))
frac = bar["B"] / EB; fracC = bar["C"] / EB
out = [f"PHY-90 barrier anchor (barrier_anchor.py). Committed: knot E(grid B) = {EB}, pinned-180 barrier grid B/C = {bar['B']:.5f}/{bar['C']:.5f}, "
       f"barrier/knot = {frac:.4f} (B), {fracC:.4f} (C, not converged); rms size R = {RA} L0 (grid A); NORM = {NORM:.6e}",
       f"Delay-law fits to committed delays (T={fits['mid']['T']}): " + "; ".join(f"{k}: beta={f['beta']:.3f}, Bfit={f['B']:.3f}" for k, f in fits.items()),
       f"hbar c = {HBARC_EVM*1e9:.4f} eV nm ; m_e c^2 = {MEC2_EV:.5e} eV", ""]
def Dphys(tau, t0, Bf, be): return t0 * Bf * (3 * t0 / tau) ** (-be)          # as
res = {}
for tgt, ie in IE.items():
    Eknot = ie / frac                                   # eV, knot rest energy implied
    Ebar_code = bar["B"] / NORM                         # barrier in E0 units
    E0 = ie / Ebar_code                                 # eV
    out.append(f"== target {tgt}: IE = {ie} eV (CITED NIST WebBook)")
    out.append(f"  barrier = IE  ->  E0 = sqrt(AB) = {E0:.5f} eV (DERIVED); 1 Sutcliffe unit = {E0/NORM:.3f} eV; implied knot rest energy = {Eknot:.2f} eV (DERIVED)")
    out.append(f"  knot energy vs m_e c^2: m_e c^2 / E_knot = {MEC2_EV/Eknot:.4g}  (mismatch factor; with grid-C fraction {MEC2_EV/(ie/fracC):.4g})")
    out.append(f"  L0 = B/E0 = g*hbar c/E0 = g * {HBARC_EVM/E0:.4e} m ; t0 = L0/c = g * {HBARC_EVM/E0/C*1e18:.5g} as   (g ASSUMED, free)")
    out.append(f"  g = 1: L0 = {HBARC_EVM/E0*1e9:.2f} nm = {HBARC_EVM/E0/A0:.4g} a0 ; rms knot size {RA}*L0 = {RA*HBARC_EVM/E0*1e9:.1f} nm")
    t0g1 = HBARC_EVM / E0 / C * 1e18
    res[tgt] = (E0, t0g1)
    out.append("  g-scan (D scales as t0^(1-beta) = g^(1-beta)); columns: g, t0 (as), T_model(200 as), D(200), D(600), DeltaD (as; mid threshold) [low..high-threshold DeltaD]")
    for g in (1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        t0 = g * t0g1; Tm = 200.0 / t0
        dd = {k: Dphys(600., t0, f["B"], f["beta"]) - Dphys(200., t0, f["B"], f["beta"]) for k, f in fits.items()}
        f = fits["mid"]
        out.append(f"   g={g:8.0e}  t0={t0:10.4g}  T(200as)={Tm:10.4g}  D200={Dphys(200.,t0,f['B'],f['beta']):10.4g}  D600={Dphys(600.,t0,f['B'],f['beta']):10.4g}  dD={dd['mid']:10.4g}  [{dd['low']:.3g}..{dd['high']:.3g}]  {'IN fit range 80-800' if 80<=Tm<=800 else ('fit range needs T>=80' if Tm<80 else 'T>800 extrapolated')}")
    out.append(f"  validity (DERIVED): slow-passage fit needs T_model(200 as) >= 80  <=>  t0 <= 2.5 as  <=>  g <= {2.5/t0g1:.3g}")
    out.append(f"  the atomic-length choice L0 = a0 (PHY-89 row) corresponds to g = {A0*E0/HBARC_EVM:.3e}  (a dimensionless coupling, not fixed by the anchor)")
    # solve g for D(200)=target
    gs = []
    for target in (0.35, 0.9):
        lo, hi = 1e-12, 1e3
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if Dphys(200., mid * t0g1, fits["mid"]["B"], fits["mid"]["beta"]) < target: lo = mid
            else: hi = mid
        gs.append(mid)
    out.append(f"  post-hoc ONLY (after derivation, NOT a prediction): D(200 as) = 0.35..0.9 as needs g = {gs[0]:.3e}..{gs[1]:.3e}  (t0 = {gs[0]*t0g1:.4g}..{gs[1]*t0g1:.4g} as); that is a FIT of g.")
    out.append("")
(E0h, t0h), (E0d, t0d) = res["He"], res["H2"]
out.append(f"Anchor-target sensitivity at fixed g: He vs H2 t0 ratio = {t0d/t0h:.4f}; ΔD ratio = {(t0d/t0h)**(1-fits['mid']['beta']):.4f}  (targets give different scales: the 'universal' knot has no single anchor)")
out.append("Energy-length-unit relation tested for self-consistency: the single anchor (energy) leaves B/(hbar c) = g free; no committed model quantity fixes it.")
open(os.path.join(D, "barrier_anchor_results.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
