#!/usr/bin/env python3
"""Superfluid + superconducting spacetime checks (Dan's 4th-dimension fluid idea).

Every numeric input below is either an SI-defined constant (exact by the 2019 SI)
or a value fetched on 2026-12-01 with its source quoted in
docs/chatgpt/superfluid-superconducting-spacetime.md. Nothing is fitted.
Run:  python3 docs/chatgpt/physics/superfluid_spacetime_checks.py
"""
import math

# ---- SI-defined exact constants (2019 SI definitions) ----
h = 6.62607015e-34          # J s (exact)
e = 1.602176634e-19         # C (exact)
c = 299792458.0             # m/s (exact)
hbar = h / (2 * math.pi)
hbar_eVs = hbar / e         # eV s
hbarc_eVm = hbar * c / e    # eV m

# ---- CITED inputs (fetched 2026-12-01; quotes in the .md) ----
M_PL_eV = 1.22e28                   # LHAASO 2106.12350: "M_pl ~ 1.22e28 eV"
E_LIV1_MIN = 1.42e33                # LHAASO: first-order LIV scale "about 1.42e33 eV"
E_LIV2_MIN = 1e-3 * M_PL_eV         # LHAASO: second-order "should exceed 1e-3 M_pl"
SIGMA2_CRAB = 1.3e-26               # Liberati-Maccione 1309.7296 Eq.(7)
SIGMA2_MKN501 = 3e-30               # Liberati-Maccione, Mkn 501
CG_MINUS_C = (-3e-15, 7e-16)        # GW170817 (1710.05834)
BETA_CMB = 1.23357e-3               # Planck 2018 I (1807.06205), v = 369.82 km/s
E_AMATERASU_eV = 244e18             # Telescope Array, Science 382, 903 (2023)
MP_C2_eV = 938.27208943e6           # NIST CODATA proton mass energy equivalent
M_GAMMA_MAX_eV = 1e-18              # PDG 2024 photon mass limit
M_GRAVITON_MAX_eV = 1.76e-23        # PDG 2024 graviton mass limit
M_W_eV = 80.3692e9                  # PDG 2024 W mass
M_Z_eV = 91.1880e9                  # PDG 2024 Z mass
GMU_NG, GMU_AH = 1.5e-7, 3.2e-7     # Planck 2013 XXV, 95% CL
R_EXTRA_MAX_m = 30e-6               # Lee et al. 2020 (Eot-Wash): largest extra dim < 30 um
YUKAWA_MAX_m = 38.6e-6              # Lee et al. 2020: Yukawa range < 38.6 um
ETA_MICROSCOPE = (-1.5e-15, math.hypot(2.3e-15, 1.5e-15))  # MICROSCOPE final

# ---- ASSUMED hypothesis input (repo 2c6676a / ee733ec) ----
TAU_C = (0.35e-18, 0.9e-18)          # s, remaining universal release-time window

l_pl = hbarc_eVm / M_PL_eV           # Planck length from the quoted M_pl
def line(s=""): print(s)

line("=== 0. Scales implied by tau_c (DERIVED) ===")
for t in TAU_C:
    line(f"tau_c={t*1e18:.2f} as: hbar/tau_c={hbar_eVs/t:8.1f} eV, c*tau_c={c*t:.3e} m"
         f" ({c*t/l_pl:.2e} l_Pl)")

line("\n=== 1. Regulator: quantized vortex in a Bogoliubov/GP fluid (DERIVED) ===")
line("xi = hbar/sqrt(2 m g n), c_s^2 = g n/m  =>  xi = hbar/(sqrt2 m c_s)")
line("circulation kappa = h/m; v(r)=kappa/(2 pi r) = hbar/(m r); v(xi) = sqrt2 c_s")
line(f"=> peak superflow speed is bounded: v_max ~ v(xi)/c_s = {math.sqrt(2):.3f} (core profile caps it below this)")
line("Defocusing cubic NLS (=GP) in R^3 is globally well-posed in H^1 (CITED) -> no finite-time blowup.")

line("\n=== 2. If the photon is the fluid's phonon: Bogoliubov dispersion (DERIVED) ===")
line("E^2 = (pc)^2 + (p^2/2m)^2  ->  LHAASO form E^2-p^2 = +a2 p^4 with E_LIV2 = 2 m c^2 = sqrt2 hbar c/xi")
xi_max_q = math.sqrt(2) * hbarc_eVm / E_LIV2_MIN
line(f"LHAASO E_LIV2 > {E_LIV2_MIN:.3e} eV  =>  xi < {xi_max_q:.3e} m = {xi_max_q/l_pl:.0f} l_Pl;"
     f" healing time xi/c < {xi_max_q/c:.3e} s")
for t in TAU_C:
    xi = c * t
    E2 = math.sqrt(2) * hbarc_eVm / xi
    line(f"  xi=c*tau_c={xi:.3e} m -> E_LIV2={E2:8.1f} eV; excluded by factor {E_LIV2_MIN/E2:.2e}")
xi_max_lin = hbarc_eVm / E_LIV1_MIN
line(f"A linear (n=1) term at scale hbar c/xi needs xi < {xi_max_lin:.3e} m = {xi_max_lin/l_pl:.2e} l_Pl"
     " (sub-Planckian -> fluid must forbid odd-order terms)")
line(f"GW170817: (c_g-c)/c in [{CG_MINUS_C[0]:.0e}, {CG_MINUS_C[1]:.0e}] -> graviton phonon and photon phonon "
     "must share one 'sound speed' to <1e-15 (universality problem).")

line("\n=== 3. Viscous / non-Newtonian (dissipative) vacuum (DERIVED from CITED bound) ===")
line("Liberati-Maccione: w^2=c^2k^2 - i sigma2 c^2 k^3/M_Pl, sigma2=(4 nu2 M_Pl)/(3c) [nu2 in natural units]")
line("Dissipative length l_nu = (4/3) nu2/c = sigma2 * hbar c/M_Pl = sigma2 * l_Pl")
for name, s2 in (("Crab 80 TeV", SIGMA2_CRAB), ("Mkn 501", SIGMA2_MKN501)):
    line(f"  {name}: sigma2 <= {s2:.1e} -> l_nu <= {s2*l_pl:.2e} m")
for t in TAU_C:
    nu2 = c**2 * t                       # ASSUMED Maxwell viscoelastic map nu = c^2 tau
    s2 = (4/3) * (nu2 / c) / l_pl
    line(f"  Maxwell map nu2=c^2 tau_c ({t*1e18:.2f} as): sigma2 = {s2:.2e} -> excluded by {s2/SIGMA2_MKN501:.1e} (Mkn501)")

line("\n=== 4. Landau critical velocity (DERIVED) ===")
line("Bogoliubov: v_c = min eps(p)/p = c_s. If c_s = c, v_c = c.")
line(f"Earth vs CMB: beta = {BETA_CMB:.5e}  (<< 1, trivially sub-critical)")
gam = E_AMATERASU_eV / MP_C2_eV
one_minus_beta = 1 / (2 * gam**2)
line(f"Amaterasu proton: gamma = {gam:.3e}, 1-v/c = {one_minus_beta:.2e}")
line(f"=> any medium critical speed below c by more than {one_minus_beta:.1e} c would make it radiate (vacuum Cherenkov);"
     " roton-like minima (v_c < c_s) must be absent to that level.")

line("\n=== 5. Superconducting vacuum: Meissner lengths (DERIVED) ===")
lam_g = hbarc_eVm / M_GAMMA_MAX_eV
line(f"photon m < {M_GAMMA_MAX_eV:.0e} eV -> EM penetration (Proca/London) length > {lam_g:.3e} m")
line(f"graviton m < {M_GRAVITON_MAX_eV:.2e} eV -> gravity screening length > {hbarc_eVm/M_GRAVITON_MAX_eV:.3e} m")
line(f"W: hbar c/m_W = {hbarc_eVm/M_W_eV:.3e} m ; Z: hbar c/m_Z = {hbarc_eVm/M_Z_eV:.3e} m  (the electroweak vacuum IS a 'superconductor' for W,Z)")
lam_L = 100e-9  # ASSUMED illustrative metal London depth
line(f"illustration: London depth 100 nm (ASSUMED) -> photon 'mass' inside = {hbarc_eVm/lam_L:.2f} eV (vs < 1e-18 eV in vacuum)")
for name, gm in (("Nambu-Goto", GMU_NG), ("abelian-Higgs", GMU_AH)):
    eta = math.sqrt(gm / (2 * math.pi)) * M_PL_eV   # ASSUMED mu ~ 2 pi eta^2 (BPS, order of magnitude)
    line(f"cosmic strings ({name}) G mu < {gm:.1e} -> condensate scale eta < ~{eta/1e9:.1e} GeV (mu~2pi eta^2 ASSUMED)")

line("\n=== 6. Mass = stiffness, not friction (DERIVED) ===")
line("Proca/Meissner: w^2 = c^2 k^2 + (m c^2/hbar)^2 (real: reactive, lossless).  Friction: w^2 = c^2 k^2 - i w gamma (lossy).")
line("London eq. E = mu0 lambda^2 dJ/dt: superconductor mass term is an INDUCTANCE (kinetic inductance), R = 0.")
eta0, deta = ETA_MICROSCOPE
line(f"Gravity-as-drag: drag accel ~ (area/mass)*rho*v^2 depends on body; MICROSCOPE eta = {eta0:.1e} +/- {deta:.1e}"
     " -> composition-dependent forces are consistent with zero at the few x 1e-15 level of g.")

line("\n=== 7. 4th spatial dimension / KK circle (DERIVED) ===")
line(f"Eot-Wash: largest extra dimension radius < {R_EXTRA_MAX_m*1e6:.0f} um; Yukawa range < {YUKAWA_MAX_m*1e6:.1f} um")
line(f"=> first KK mode mass > hbar c/R = {hbarc_eVm/R_EXTRA_MAX_m*1e3:.2f} meV")

lo, hi = hbar_eVs / TAU_C[1], hbar_eVs / TAU_C[0]
line(f"\nhbar/tau_c window = [{lo:.0f}, {hi:.0f}] eV (no coincidence screen run: no extra scales fetched)")
