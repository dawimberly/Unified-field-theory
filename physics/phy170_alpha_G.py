#!/usr/bin/env python3
"""PHY-170 part (c): alpha_G = G m_e^2/(hbar c) from Candidate 0 (candidate-action.md) -- arithmetic only.
Units hbar = c = 1. Constants from NIST CODATA 2022 pages saved by curl this session (RUN dir).
Usage: python3 phy170_alpha_G.py RUNDIR
"""
import re, sys, math, json
RUN = sys.argv[1] if len(sys.argv) > 1 else "/workspace/uft-work/runs/phy170"

def nist(key):
    t = open(f"{RUN}/{key}.html").read()
    t = re.sub(r"<[^>]+>", " ", t).replace("&nbsp;", " ")
    t = re.sub(r"\s+", " ", t)
    m = re.search(r"Numerical value\s+([0-9 ]+\.?[0-9 ]*?)(?:\.\.\.)?(?:\s*x\s*10\s*(-?\d+))?\s*(?:kg|J s|m s -1|m 3 kg -1 s -2)?\s+Standard uncertainty", t)
    mant = float(m.group(1).replace(" ", ""))
    return mant * 10 ** int(m.group(2)) if m.group(2) else mant

G = nist("bg"); me = nist("me"); hbar = nist("hbar"); c = nist("c")
target = G * me**2 / (hbar * c)
lo, hi = target / 10, target * 10
print(f"CITED G={G:.5e} m_e={me:.10e} hbar={hbar:.9e} c={c:.0f}")
print(f"DERIVED target alpha_G = {target:.4e}; window [{lo:.3e}, {hi:.3e}]")

# --- knot mass in units of v (REPO numbers, candidate-action.md section 4, hydrogen-cloud-workbench.md L15) ---
E_frozen = 32 * math.pi**2          # ansatz min, rho frozen, v=kappa=1: 16 pi^2 (v^2 R + kappa/R), R = sqrt(kappa)/v
E_relaxed = 251.23527833            # restricted family, amplitude relaxed, v=lambda=kappa=1 (REPO)
NORM = 1 / (32 * math.sqrt(2) * math.pi**2)   # Sutcliffe units (REPO, CITED)
E_suth = 1.204 / NORM / 2           # exact FS hopfion Q=1 (Sutcliffe 1.204) mapped to S0 (v sqrt(kappa)/2 * int[...]); DERIVED mapping
print(f"\nm_knot(Q=1)/v at v=lambda=kappa=1: frozen ansatz {E_frozen:.3f} (repo 315.827), relaxed-amplitude {E_relaxed:.3f}, Sutcliffe FS {E_suth:.1f}")
ms = {"relaxed": E_relaxed, "FS-exact": E_suth, "frozen": E_frozen}

# --- induced-gravity coefficient: G = g0 / Lambda^2 (Sakharov; Visser gr-qc/0204062 eq 29: 1/G ~ |str k1| Lambda^2/(2 pi), str k1 ~ O(1)) ---
g0s = {"Visser 2pi": 2 * math.pi, "minimal-scalar N=4: 12pi/N": 12 * math.pi / 4}
print("\nalpha_G = g0 (m_knot/Lambda)^2  [ASSUMED: g0 = O(1) scheme coefficient]")
rows = []
for gname, g0 in g0s.items():
    for lname, lam in (("Lambda=v", 1.0), ("Lambda=4 pi v (NDA strong coupling)", 4 * math.pi), ("Lambda=100 v", 100.0)):
        for mname, m in ms.items():
            a = g0 * (m / lam) ** 2
            rows.append((gname, lname, mname, a, a / target))
            print(f"  {gname:28s} {lname:38s} m={mname:9s} alpha_G={a:.3e}  = {a/target:.2e} x target (log10 {math.log10(a/target):+.1f})")
amin = min(r[3] for r in rows); amax = max(r[3] for r in rows)
print(f"  range over all of the above: {amin:.2e} .. {amax:.2e}; in window? {any(lo <= r[3] <= hi for r in rows)}")

# --- what Lambda/v would be required (g0 = 2 pi, m = relaxed) ---
for mname, m in ms.items():
    need = m * math.sqrt(2 * math.pi / target)
    print(f"\nRequired Lambda/v for alpha_G = target (g0=2pi, m={mname}): {need:.3e}; Lambda/m_e = {need/m:.3e}")
Mp = math.sqrt(hbar * c / G); print(f"M_Planck = {Mp:.4e} kg = {Mp/me:.3e} m_e")

# --- lambda dependence: lambda enters only m_sigma^2 = 2 lambda v^2 (candidate-action.md section 5), i.e. a log term m_sigma^2 ln(Lambda^2/m_sigma^2), subleading to Lambda^2
print("\nlambda: enters via m_sigma^2 = 2 lambda v^2 only; leading term g0/Lambda^2 is lambda-independent (ASSUMED standard heat-kernel structure).")
# --- kappa scan (NOT committed; only to quantify what a free kappa would need) ---
# m_knot = E_suth*sqrt(kappa) (frozen-amplitude exact FS scaling), Lambda = 4 pi v
g0 = 2 * math.pi
kreq = target * (4 * math.pi) ** 2 / (g0 * E_suth**2)
print(f"\nIf kappa were free: alpha_G = g0 (E_suth sqrt(kappa)/(4 pi))^2 -> kappa = {kreq:.2e} needed for the target.")
# EFT validity: knot radius R = sqrt(kappa)/v (candidate-action.md section 4) must exceed 1/Lambda = 1/(4 pi v)
kmin = (1 / (4 * math.pi)) ** 2
amin_valid = g0 * (E_suth * math.sqrt(kmin) / (4 * math.pi)) ** 2
print(f"EFT validity R >= 1/Lambda needs kappa >= {kmin:.3e}; at that edge alpha_G = {amin_valid:.2f} = {amin_valid/target:.2e} x target (log10 {math.log10(amin_valid/target):+.1f})")
print(f"=> kappa needed for the target ({kreq:.1e}) is {kmin/kreq:.1e} x below the validity edge; the knot would be smaller than 1/Lambda.")
json.dump(dict(target=target, lo=lo, hi=hi, G=G, rows=rows, kreq=kreq, kmin=kmin, amin_valid=amin_valid), open(f"{RUN}/results.json", "w"), indent=1)
