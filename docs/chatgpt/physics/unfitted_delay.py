#!/usr/bin/env python3
"""PHY-89: can the PHY-87 model time unit be mapped to SI with independently sourced inputs only?  No fit to 0.35-0.9 as.
Inputs: (i) CODATA 2022 constants fetched 2026-12-06 from https://physics.nist.gov/cuu/Constants/Table/allascii.txt
(ii) committed PHY-87 results (spin_orbit_drive_results.txt, spin_orbit_locking_results.txt); nothing recalled.
Model (DERIVED from the energy functional, units L0 = sqrt(B/A), E0 = sqrt(AB), code time unit t0): the committed runs use A = B = 1 in
code units.  Free choices (ASSUMED, none unique): (1) which physical length L0 equals the code length; (2) the time unit t0 = L0/c
(Lorentz-invariant field, unit damping rate c/L0 in the overdamped runs); (3) P2/P3 and the drive depth 1.5 Omega_c of the committed protocol.
Delay law (FITTED to the committed runs, mid threshold): D_model = B r^(-beta), r = 3/T_model (Omega_c per code time), delays from the file.
Physical pulse tau -> T_model = tau/t0 (P2 ASSUMED); D = t0 * B * (3 t0/tau)^(-beta).  Extrapolates the fit beyond T_model = 800 (ASSUMED)."""
import re, math, os
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
C = 299792458.0                                   # exact, NIST allascii.txt
SCALES = {                                        # CODATA 2022, NIST allascii.txt (m)
    "Bohr radius a0": 5.29177210544e-11,
    "reduced Compton wavelength": 3.8615926744e-13,
    "classical electron radius r_e": 2.8179403205e-15,
}
EMEC2 = 8.1871057880e-14                          # J, NIST allascii.txt
EV = 1.602176634e-19                              # J (exact SI; NIST allascii)
txt = open(os.path.join(D, "spin_orbit_drive_results.txt")).read()
Ts = [float(x) for x in re.findall(r"^   T=(\d+) r=", txt, re.M)]
fits = {}
for lab in ("low", "mid", "high"):
    m = re.search(r"FITTED delay vs TRUE threshold \(%s=([0-9.]+), 6 rates\): beta = ([0-9.]+) \+- ([0-9.]+).*delays ([0-9., ]+)" % lab, txt)
    oc, be, se = float(m.group(1)), float(m.group(2)), float(m.group(3)); d = np.array([float(x) for x in m.group(4).split(",")])
    Tsel = [t for t in Ts if t >= 80]
    assert len(Tsel) == len(d) == 6, (Tsel, d)
    r = 3.0 / np.array(sorted(Tsel)); p = np.polyfit(np.log(r), np.log(d), 1)
    fits[lab] = dict(oc=oc, beta_file=be, se=se, beta=-p[0], B=math.exp(p[1]), d=d, T=sorted(Tsel))
EB = float(re.search(r"\[base B\] E=([0-9.]+)", txt).group(1))              # knot energy, Sutcliffe-normalised, grid B
bar = {k: float(v) for k, v in re.findall(r"grid ([BC]) h=[0-9.]+: .*?pinned-180 single point=([0-9.]+)", txt)}
loc = open(os.path.join(D, "spin_orbit_locking_results.txt")).read()
RA = float(re.search(r"\[base_A_k0.5\].*?R=([0-9.]+)", loc).group(1))
out = ["PHY-89 unfitted delay map (unfitted_delay.py). Inputs: CODATA 2022 (NIST allascii, fetched 2026-12-06), committed PHY-87 files.",
       f"model constants from files: knot E (grid B) = {EB} (Sutcliffe units), phase-pinned barrier B/C = {bar}, ratio = {bar['B']/EB:.3f}/{bar['C']/EB:.3f} of knot energy, "
       f"rms size R = {RA} L0 (grid A)", f"t0 = L0/c; delay-law fits to the committed delays at T = {fits['mid']['T']}:"]
for k, f in fits.items():
    out.append(f"  threshold {k} ({f['oc']}): beta = {f['beta']:.3f} (file {f['beta_file']} +- {f['se']}), B = {f['B']:.3f} (FITTED to model delays; D = B r^-beta in code time)")
def Dphys(tau_as, t0_as, B, beta):
    return t0_as * B * (3 * t0_as / tau_as) ** (-beta)
tab = []
for name, L0 in SCALES.items():
    t0 = L0 / C * 1e18                                                         # as
    row = dict(name=name, L0=L0, t0=t0)
    for lab, f in fits.items():
        d200, d600 = Dphys(200., t0, f["B"], f["beta"]), Dphys(600., t0, f["B"], f["beta"])
        row[lab] = (d200, d600, d600 - d200)
    row["bar_keV"] = bar["B"] / EB * EMEC2 / EV / 1e3
    tab.append(row)
    out.append(f"{name}: L0 = {L0:.4e} m -> t0 = {t0:.5g} as; D(200 as) / D(600 as) / Delta D (as), mid threshold: {row['mid'][0]:.4g} / {row['mid'][1]:.4g} / {row['mid'][2]:.4g}; "
               f"low-end {row['low'][2]:.4g}, high-end {row['high'][2]:.4g} (beta {fits['low']['beta']:.2f}..{fits['high']['beta']:.2f}); "
               f"in-range check T_model(200 as)={200/t0:.4g}, T_model(600 as)={600/t0:.4g} (fit covers 80-800)")
out.append("If the knot rest energy is set to m_e c^2 (ASSUMED, a further choice) the pinned barrier is the committed barrier/knot-energy ratio times it: "
           + ", ".join(f"{r['bar_keV']:.1f} keV" for r in tab[:1]) + " (independent of L0; ratio B-grid, not converged)")
# post-hoc only: what t0 would reach 0.35-0.9 as for D(200 as)?  (comparison AFTER derivation; NOT a prediction)
for target in (0.35, 0.9):
    lo, hi = 1e-9, 1e3
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if Dphys(200., mid, fits['mid']['B'], fits['mid']['beta']) < target: lo = mid
        else: hi = mid
    out.append(f"post-hoc (after derivation, NOT a prediction): D(200 as) = {target} as would need t0 = {mid:.4g} as, L0 = c t0 = {mid*1e-18*C:.3e} m = {mid*1e-18*C/SCALES['Bohr radius a0']:.3f} a0")
open(os.path.join(D, "unfitted_delay_results.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
