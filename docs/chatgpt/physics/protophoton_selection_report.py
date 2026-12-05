#!/usr/bin/env python3
"""Tables for PHY-72 from /tmp/proto checkpoints (run protophoton_selection_rule.py first)."""
import json, glob, math, os
import numpy as np
D = os.environ.get("PROTO_OUT", "/tmp/proto")
L = lambda n: json.load(open(os.path.join(D, n)))

print("== A. driven sources on the Yee/Maxwell lattice (lam=16 cells, R=20, s=1.5) ==")
print(f"{'source':20s} {'E1':>9s} {'M1':>9s} {'E2':>9s} {'M2':>9s} {'l>=3':>9s} {'<m>mp':>8s} {'<m>dir':>8s} {'P/j2':>10s}")
ref = None
for n in ["dipole_z_a0", "rotating_dipole_a0", "current_loop_a0", "linear_quadrupole_a2", "breathing_a0",
          "dipole_z_a0_lam24", "rotating_dipole_a0_lam24", "breathing_a0_lam24", "breathing_a0_lam32"]:
    f = os.path.join(D, f"fdtd_{n}.json")
    if not os.path.exists(f): print(n, "missing"); continue
    r = L(f"fdtd_{n}.json"); b = r["by_l"]
    hi = sum(v["E"] + v["M"] for l, v in b.items() if int(l) >= 3)
    pj = r["P_direct"] / r["j2"]
    print(f"{n:20s} {b['1']['E']:9.2e} {b['1']['M']:9.2e} {b['2']['E']:9.2e} {b['2']['M']:9.2e} {hi:9.2e} "
          f"{r['photon_m_from_multipoles']:+8.4f} {r['photon_m_direct']:+8.4f} {pj:10.3e}  c00E={r['c00_E']:.1e} Pdir/Pmp={r['P_direct']/r['P_mp_unnormalised']:.1f}")
dz = {lam: L(f) for lam, f in [(16, "fdtd_dipole_z_a0.json"), (24, "fdtd_dipole_z_a0_lam24.json")] if os.path.exists(os.path.join(D, f))}
for lam, f in [(16, "fdtd_breathing_a0.json"), (24, "fdtd_breathing_a0_lam24.json"), (32, "fdtd_breathing_a0_lam32.json")]:
    if os.path.exists(os.path.join(D, f)):
        r = L(f); kh = r["k"]
        refd = dz.get(lam, dz[16])
        print(f"breathing lam={lam}: (P/j2)/(P/j2 of z-dipole lam16 or same lam) = {(r['P_direct']/r['j2'])/(refd['P_direct']/refd['j2']):.2e}; k*h={kh:.3f}; l=4 share {r['by_l']['4']['E']:.3f}")

print("\n== B. displaced z-dipole: non-E1 power vs ka ==")
rows = []
for f in sorted(glob.glob(os.path.join(D, "fdtd_dipole_z_a*.json"))):
    if "lam" in f: continue
    r = json.load(open(f)); b = r["by_l"]
    if r["a"] == 0: continue
    nonE1 = 1 - b["1"]["E"]
    rows.append((r["ka"], nonE1 / b["1"]["E"], b["1"]["M"] / b["1"]["E"], (b["2"]["E"] + b["2"]["M"]) / b["1"]["E"]))
rows.sort()
for ka, x, m1, l2 in rows:
    print(f"ka={ka:.3f}  nonE1/E1={x:.4e}  M1/E1={m1:.4e}  l2/E1={l2:.4e}  (nonE1/E1)/(ka)^2={x/ka**2:.4f}")
ka = np.array([r[0] for r in rows[:3]]); y = np.array([r[1] for r in rows[:3]])
sl, ic = np.polyfit(np.log(ka), np.log(y), 1)
print(f"fit (3 smallest ka): nonE1/E1 ~ {math.exp(ic):.4f} * (ka)^{sl:.3f}")
c2 = rows[0][1] / rows[0][0] ** 2
# hydrogen numbers (CITED: NIST ASD Lyman-alpha vacuum wavelength; CODATA 2022 a0) fetched 2026-12-04
lamLya = 121.5673644608e-9; a0 = 5.29177210544e-11
ka0 = 2 * math.pi * a0 / lamLya
print(f"hydrogen Ly-alpha: k*a0 = {ka0:.4e}, (k*a0)^2 = {ka0**2:.3e}; displaced-dipole coefficient x (ka0)^2 = {c2*ka0**2:.2e} (illustrative scale only)")

print("\n== C. hydrogen rates (CITED, fetched 2026-12-04) ==")
A2p = 6.2648e8; AM1 = 2.495e-6; A2g = 8.2284
print(f"A(2p1/2->1s, E1)={A2p:.4e}/s  A(2s->1s, M1 one-photon)={AM1:.3e}/s  A(2s->1s, 2 photons)={A2g}/s")
print(f"ratios: 2gamma/E1 = {A2g/A2p:.2e};  M1/E1 = {AM1/A2p:.2e};  2s lifetime (2-photon only) = {1/A2g:.4f} s vs 2p {1/A2p*1e9:.3f} ns")

print("\n== D. knot release (spectral free Maxwell, E=0 start) ==")
k = L("knot_release.json")
for n in ["hopf_link_Lk+1", "hopf_link_Lk-1", "unlinked_Lk0", "single_ring"]:
    r = k[n]
    print(f"{n:16s} intA.B/(2Phi^2)={r['Hm_over_2Phi2']:+.4f}  H_EM={r['H_EM']:+.4f}  N+-N-={r['N_plus_minus_N_minus']:+.4f}  "
          f"N_tot={r['N_total']:.3f} Phi^2  net fraction={r['net_helicity_fraction']:+.4f}  Jz=0 (E=0)")
q = k["quantised"]
print(f"quantised flux Phi0^2 = pi/alpha = {q['Phi0_sq=pi/alpha']:.2f}: net helicity per link = {q['net_helicity_units_per_link']:.1f} hbar, "
      f"photons in this geometry = {q['total_photons_per_link_this_geometry']:.0f}; one net unit per link would need alpha = pi")
