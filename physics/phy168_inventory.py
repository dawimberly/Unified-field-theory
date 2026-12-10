#!/usr/bin/env python3
"""PHY-168 inventory arithmetic. No simulation. Inputs: NIST CODATA 2022 pages fetched with curl
this session (saved HTML in RUN), Sutcliffe 0705.1468 Table 2 (pdftotext, saved), repo numbers (REPO).
Usage: python3 phy168_inventory.py RUNDIR
"""
import re, sys, json, math, random
RUN = sys.argv[1] if len(sys.argv) > 1 else "/workspace/uft-work/runs/phy168"

def nist(key):
    t = open(f"{RUN}/{key}.html").read()
    t = re.sub(r"<[^>]+>", " ", t).replace("&nbsp;", " ")
    t = re.sub(r"\s+", " ", t)
    m = re.search(r"Numerical value\s+([0-9 ]+\.?[0-9 ]*?)(?:\.\.\.)?(?:\s*x\s*10\s*(-?\d+))?\s*(?:eV s|MeV)?\s+Standard uncertainty", t)
    mant = float(m.group(1).replace(" ", ""))
    return mant * 10 ** int(m.group(2)) if m.group(2) else mant

alpha = nist("alph"); mu_e = nist("mmusme"); p_e = nist("mpsme"); tau_e = nist("mtausme")
hbar_ev = nist("hbarev"); mec2_ev = nist("mec2mev") * 1e6
out = {"CITED": dict(alpha=alpha, mu_e=mu_e, p_e=p_e, tau_e=tau_e, hbar_eVs=hbar_ev, mec2_eV=mec2_ev)}
print("CITED (NIST CODATA 2022, fetched this session):", out["CITED"])

# --- A. alpha from the knot (REPO: em_anchor_results.txt, Mode B, grids A,B,C) ---
aq = [0.8555, 0.6724, 0.5418]
A = [a / alpha for a in aq]
print("\nA. Mode B emergent alpha_q (REPO) / measured alpha:", [round(x, 1) for x in A], "-> not within 1 %: FAIL; Mode A inserts alpha (not an output)")
out["A_alpha_q_over_alpha"] = A

# --- B. hopfion charge-energy law ---
suth = open(f"{RUN}/suth.txt").read()
SUT = [(1,1.204),(2,1.967),(3,2.754),(4,3.445),(5,4.095),(6,4.650),(7,5.242),(8,5.821),(9,6.360),(10,6.905),
       (11,7.391),(12,7.833),(13,8.272),(14,8.761),(15,9.290),(16,9.769)]  # minimal E per Q, REPO transcription
miss = [e for q, e in SUT if f"{e:.3f}" not in suth]
print("\nB. Sutcliffe Table 2 values not found in fetched text:", miss)
E1 = 1.204
kmin = min(e / q ** 0.75 for q, e in SUT); kmax = max(e / q ** 0.75 for q, e in SUT)
print(f"   E/Q^3/4 over Q<=16: {kmin:.3f}..{kmax:.3f}; VK proved c=(3/16)^(3/8)={(3/16)**(3/8):.3f}; Ward conjecture 1")
need = {}
for nm, R in (("mu/e", mu_e), ("tau/e", tau_e), ("p/e", p_e)):
    lo = (R * E1 / kmax) ** (4 / 3); hi = (R * E1 / kmin) ** (4 / 3)
    need[nm] = (lo, hi)
    print(f"   {nm} = {R:.3f}: Q^3/4 law needs Q ~ {lo:,.0f}..{hi:,.0f} (extrapolated far beyond Q<=16; requirement, not output)")
out["B_needed_Q"] = need
ratios_E = {q: e / E1 for q, e in SUT}
print("   E_Q/E_1 (Q=1..16):", {q: round(v, 3) for q, v in ratios_E.items()})
masses = {"e": 1.0, "mu": mu_e, "tau": tau_e, "p": p_e}
best = []
names = list(masses)
for a in names:
    for b in names:
        if masses[a] > masses[b]:
            R = masses[a] / masses[b]
            for q, v in ratios_E.items():
                if q > 1:
                    best.append((abs(R / v - 1), f"{a}/{b}={R:.4f}", q, v))
best.sort()
print("   Exploratory (assignment of particle to Q is hand-chosen, so NOT counted): closest mass-pair-vs-E_Q/E_1:", [(round(d*100,1), n, q, round(v,3)) for d, n, q, v in best[:3]])
# chance of a 1 % hit for one random log-uniform ratio in [1, E16/E1] against Q=2..16
random.seed(168); hit = 0; N = 200000; top = ratios_E[16]
vals = [v for q, v in ratios_E.items() if q > 1]
for _ in range(N):
    R = math.exp(random.uniform(0, math.log(top)))
    if any(abs(R / v - 1) < 0.01 for v in vals): hit += 1
print(f"   chance of a <1 % hit per random ratio in [1,{top:.2f}]: {hit/N:.3f}")
out["B_closest"] = best[:3]

# --- C. glueball-type ratio (lattice, NOT counted) ---
r21 = 1.967 / 1.204
print(f"\nC. Q2/Q1 = {r21:.4f} vs SU(2) lattice 0++*/0++ = 1.620(14) (CITED in knot-glueball-phase2-2026-12-07, Athenodorou-Teper 2106.00364): {100*(r21/1.620-1):+.2f} %, {abs(r21-1.620)/0.014:.1f} sigma. Lattice pure-gauge value is computed, not measured -> does not count; full spectrum test FAILED (phase 2).")
out["C_Q2Q1"] = r21

# --- D. tau_c dimensionless numbers ---
tC = hbar_ev / mec2_ev
print(f"\nD. t_C = hbar/(m_e c^2) = {tC:.4e} s")
for t_as in (0.35, 0.9, 0.14572):
    t = t_as * 1e-18
    print(f"   tau_c = {t_as} as: tau_c/t_C = {t/tC:.1f}; 2/alpha = {2/alpha:.2f} ({100*(t/tC/(2/alpha)-1):+.1f} %), 1/alpha = {1/alpha:.2f}")
print("   tau_c is a window edge / FITTED, not a measured value; the 2/alpha near-match at 0.35 as needs a factor 1/2 chosen by hand (repo labels it numerology).")

# --- E. model-internal ratios (no measured counterpart) ---
print("\nE. 3^(1/3) =", round(3 ** (1/3), 4), "; tilt/rotor = 0.354/0.181 =", round(0.354/0.181, 3), "; barrier/knot 0.1286 (REPO); e^2 = 4 pi^2 K: 39.48 vs 38.5 measured in GP sim (-2.5 %, GP units, no nature counterpart)")

# --- F. D_gamma ---
print("\nF. D_gamma: the knot model contains no G, no CQ kernel, no gravity coupling. Only gravity-flavoured number is E3 = alpha_G=(m_e/m_P)^2, built from measured constants (not an output). No model value to compare with 3.3e-67 / 1e-71.")
json.dump(out, open(f"{RUN}/results.json", "w"), indent=1, default=str)
