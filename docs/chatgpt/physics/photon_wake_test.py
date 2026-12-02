#!/usr/bin/env python3
"""Photon wake vs ripple in a 4th-dimension fluid (2026-12-02).

If a separate fluid layer has wave speed c_s and photons couple to it with a
dimensionless strength alpha_g, a photon (speed c) is 'supersonic' when c_s < c
and would radiate a Cherenkov/Mach wake, losing energy. If c_s >= c it only drags
a bound ripple. Labels: DERIVED, ASSUMED, CITED (fetched 2026-12-02; quotes in
docs/chatgpt/photon-wake-test-2026-12-02.md, or CITED in repo), FITTED, UNVERIFIED.
Run: python3 docs/chatgpt/physics/photon_wake_test.py
"""
import math

h = 6.62607015e-34; e = 1.602176634e-19; c = 299792458.0   # exact SI
hbar = h / (2 * math.pi)
hbarc_eVm = hbar * c / e
PC_m = 30856775814913673.0          # CITED Wikipedia/IAU 2015 B2: 1 pc = 648000/pi au
D_CRAB = 2.0e3 * PC_m               # CITED Wikipedia Crab Nebula: 2.0 +- 0.5 kpc
E_CUT_CRAB = 750e12                 # eV, CITED LHAASO 2106.12350: 95% CL E_cut > 750 TeV (Crab)
E_CUT_J2032 = 1140e12               # eV, CITED LHAASO: > 1140 TeV (J2032+4102; distance not given in text fetched)
M_PL_eV = 1.22e28                   # CITED LHAASO: M_pl ~ 1.22e28 eV
E_LIV1 = 1.42e33                    # CITED LHAASO: first-order LIV scale > 1.42e33 eV
E_QG1_GRB = 7.6 * M_PL_eV           # CITED Vasileiou+ 1305.3463: E_QG,1 > 7.6 E_Pl (GRB 090510, subluminal)
E_GRB_PHOTON = 31e9                 # CITED Fermi 0908.1832: 31 GeV photon
KAPPA_TR = (-2e-16, 6e-20)          # CITED Klinkhamer-Schreck 1310.5159: -2e-16 < kappa_tr < 6e-20 (2 sigma)
VC_AMATERASU = 7.4e-24              # CITED in repo: Landau v_c = c within 7.4e-24 (Amaterasu proton)
TAU_C = (0.35e-18, 0.9e-18)         # ASSUMED paper window

HR = "-" * 78
print(HR + "\n1. Wake geometry (DERIVED from CITED rules)")
print(f"  Kelvin deep-water wake half-angle arcsin(1/3) = {math.degrees(math.asin(1/3)):.2f} deg (CITED 19.47)")
for bs in (0.5, 0.9, 0.99, 1 - 1e-6):
    print(f"  c_s/c = {bs}: Mach/Cherenkov wavefront angle to path arcsin(c_s/c) = {math.degrees(math.asin(bs)):.4f} deg;"
          f" emission angle arccos(c_s/c) = {math.degrees(math.acos(bs)):.4f} deg")
print("  c_s >= c: arcsin undefined -> no wake (CITED Kelvin page: 'If c/v > 1 ... no shockwave forms').")

print(HR + "\n2. Energy loss (ASSUMED Frank-Tamm form, CITED structure)")
print("  Frank-Tamm (Gaussian units): dE/dx = (q^2/c^2) int w (1 - c^2/(v^2 n^2)) dw.")
print("  Adapted (ASSUMED): q^2 -> alpha_g hbar c, v = c, phase speed c/n -> c_s:")
print("     dE/dx = (alpha_g hbar / c) (1 - c_s^2/c^2) int_0^w_max w dw.")
print("  ASSUMED cutoff hbar w_max = E_gamma (cannot emit more than it has):")
print("     dE/dx = alpha_g (1 - beta_s^2) E^2 / (2 hbar c);  loss length L = 2 hbar c / (alpha_g (1-beta_s^2) E)   (DERIVED)")
bound = 2 * hbarc_eVm / (E_CUT_CRAB * D_CRAB)
print(f"  Crab: photons with E >= {E_CUT_CRAB/1e12:.0f} TeV arrive without a cutoff from D = {D_CRAB:.3e} m")
print(f"  => alpha_g (1 - c_s^2/c^2) < 2 hbar c /(E D) = {bound:.2e}   (DERIVED, order of magnitude)")
for Eg, lab in ((1.0, "1 eV optical"), (1e3, "1 keV X-ray (photoionization)"), (1e9, "1 GeV")):
    L = 2 * hbarc_eVm / (bound * Eg)
    print(f"    at the bound, a {lab:30s} photon's loss length is {L:.2e} m = {L/PC_m:.2e} pc")
print("  Window: a wake can exist but be invisible only if alpha_g (1-beta_s^2) < ~1e-42.")

print(HR + "\n3. Does a wake cause dispersion (GRB/LHAASO timing)? (DERIVED, order of magnitude)")
print("  Attenuation kappa = (dE/dx)/E = 2 (w/c) Im n  ->  Im n = alpha_g (1-beta_s^2)/4 (frequency-independent).")
print("  Kramers-Kronig then gives |Re n - 1| ~ Im n x O(ln) (ASSUMED log factor of order 1-10).")
imn = bound / 4
print(f"  At the loss bound: Im n < {imn:.1e}; take |Re n - 1| < {10*imn:.1e} (x10 for the log).")
grb = E_GRB_PHOTON / E_QG1_GRB
lha = 1e15 / E_LIV1
print(f"  Compare timing limits: GRB 090510 |dv/c| < E/E_QG1 = {grb:.1e} at 31 GeV; LHAASO E/E_LIV1 = {lha:.1e} at 1 PeV.")
print(f"  => the energy-loss bound is ~{grb/(10*imn):.0e} times stronger than GRB timing: any wake-induced")
print("     dispersion is far below what GRB timing can see. Timing is not the sharpest test; survival is.")

print(HR + "\n4. Matter coupling and the 'ripple' case")
print(f"  If CHARGED matter couples to the fluid, a UHE proton must stay subsonic: c_s >= c (1 - {VC_AMATERASU:.1e}) (CITED repo, Landau).")
print(f"  If the fluid only dresses photons (c_s >= c, ripple): the photon's speed shift acts like kappa_tr;")
print(f"  CITED Klinkhamer-Schreck: {KAPPA_TR[0]:.0e} < kappa_tr < {KAPPA_TR[1]:.0e} (CITED 0809.3217: v_ph = c sqrt((1-k)/(1+k)) ~ c(1-k)) -> |dv/c| < ~1e-16..1e-19.")

print(HR + "\n5. Could a wake supply the paper's release delay? (DERIVED)")
for t in TAU_C:
    need = c * t / 1e-10
    print(f"  tau_c = {t*1e18:.2f} as over an atomic path ~1e-10 m needs |n - 1| ~ c tau/l = {need:.1f}"
          f" -> excluded by a factor ~{need/(10*imn):.0e}")
print("  => a photon wake cannot be the release delay; photoionization delay must come from matter.")
