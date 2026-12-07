#!/usr/bin/env python3
"""PHY-101 part 1: map the rotor spectrum (PHY-100) to the electron mass and ask whether a J=3/2 rotor excitation can be heavier than
collider excited-electron limits.  Uses rotor_spectrum_inputs.json (inertia a,b and DMI tensor P) and the saved static energies.
Map: M_gs(hbar) = E_total + [E0_odd(hbar) - V(1)]  (E_total = static energy incl. DMI at R=1; V(1)=P-trace is the DMI energy already in E_total).
Energy unit E_u fixed by M_gs = m_e c^2.  Excited-electron mass m* = m_e + (E_3/2 - E0) * E_u,  E_3/2 = lowest odd level with J=3/2 weight > 0.5."""
import os, sys, json, math
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
import rotor_spectrum as RS
ME_MEV = 0.51099895069          # PDG 2026 listing 'e MASS' (MOHR 25, 2022 CODATA), fetched 2026-12-06
LIMITS = {"LEP pair production (OPAL 02G, 95% CL, f=f'): m_e* > 103.2 GeV": 103.2e3,
          "CMS single production 2e2j (20AJ = arXiv:2001.04521, 95% CL, Lambda=m_e*, f=f'=1): m_e* > 5600 GeV": 5.6e6}
inp = json.load(open(os.path.join(D, "rotor_spectrum_inputs.json")))
ETOT = {g: json.load(open(f"/workspace/uft-work/runs/base_{g}_k0.5.json"))["E"] for g in "AC"}
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
P(f"m_e = {ME_MEV} MeV (PDG 2026, CODATA 2022). Static E_total (kappa=0.5): A {ETOT['A']:.5f}, C {ETOT['C']:.5f} (model units)")
for grid in ("C", "A"):
    a, b, Pm = inp[grid]["a"], inp[grid]["b"], np.array(inp[grid]["Pm"]); V1 = float(np.trace(Pm))
    P(f"\n== grid {grid}: a={a:.4f} b={b:.4f} V(1)={V1:+.5f}")
    P("hbar | E0-V1 (rot. excess) | M_gs | E_rot/E_static | w(1/2) | E(3/2)-E0 | ratio (m*-me)/me | E_u [MeV] | m* [MeV]")
    best = 0.0
    for hb in (0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0, 1000.0):
        J2max = 21 if hb <= 0.5 else (13 if hb < 50 else 11)
        J2list = sorted(list(range(1, J2max + 1, 2)))
        B, H0, V = RS.spectrum(a, b, Pm, hb, J2list, J2max + 6)
        w, U, Bs = RS.solve(B, H0, V, "odd")
        Jw = np.array([x[0] for x in Bs])
        wt = lambda i, J2: float((np.abs(U[:, i]) ** 2)[Jw == J2].sum())
        i32 = next((i for i in range(len(w)) if wt(i, 3) > 0.5), None)
        exc = w[0] - V1; Mgs = ETOT[grid] + exc
        gap = w[i32] - w[0] if i32 is not None else float("nan")
        ratio = gap / Mgs; best = max(best, ratio if ratio == ratio else 0)
        Eu = ME_MEV / Mgs
        P(f"{hb:7.1f} | {exc:10.4f} | {Mgs:10.4f} | {exc/ETOT[grid]:9.3f} | {wt(0,1):.4f} | {gap:9.4f} | {ratio:8.3f} | {Eu:.3e} | {ME_MEV + gap*Eu:.4f}")
    P(f"max over scan of (m*-m_e)/m_e = {best:.2f}")
    for k, v in LIMITS.items():
        P(f"  required (m*-m_e)/m_e for [{k}] = {(v - ME_MEV)/ME_MEV:.3e}  -> ratio of required to attainable max: {(v-ME_MEV)/ME_MEV/best:.2e}")
    # analytic limits of the free rotor, k=+-1/2 ladder
    e = lambda J: ((J * (J + 1) - 0.25) / (2 * a) + 0.25 / (2 * b))
    P(f"  free-rotor ratio (E_3/2-E_1/2)/E_1/2 (hbar->inf, static mass negligible) = {(e(1.5)-e(0.5))/e(0.5):.3f}; hbar-> inf of E_3/2/E_1/2 = {e(1.5)/e(0.5):.3f}")
open(os.path.join(D, "excited_lepton_bound_results.txt"), "w").write("\n".join(out) + "\n")
