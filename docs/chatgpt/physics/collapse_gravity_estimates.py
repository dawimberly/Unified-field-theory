#!/usr/bin/env python3
"""Order-of-magnitude estimates for "collapse sources gravity" (Dan's hypothesis, 2026-12-04).

Pure Python (math only). Every INPUT is tagged CITED with the source fetched in this
session (2026-12-04). Every OUTPUT is tagged DERIVED (follows from stated inputs by the
stated formula) or ASSUMED (needs an O(1) prefactor / scaling I did not verify).
Nothing is tuned, fitted, or recalled from memory. Run:  python3 collapse_gravity_estimates.py
"""
import math

# ---------------------------------------------------------------- CITED inputs
# NIST CODATA 2022 (physics.nist.gov/cgi-bin/cuu/Value?bg / ?hbar / ?u), fetched 2026-12-04
G    = 6.67430e-11          # m^3 kg^-1 s^-2
HBAR = 1.054571817e-34      # J s
M0   = 1.66053906892e-27    # kg, atomic mass constant (used as the CSL nucleon mass m0)

# Bounds on CSL lambda at r_C = 1e-7 m (Carlesso et al. arXiv:2203.04231 review, Table 1 and text;
# X-ray bound primary: Donadi et al. arXiv:2107.11237 Eq. 15, lambda < 5.2e-13 s^-1 at 95 %)
R_C = 1e-7
LAMBDA_BOUNDS = {
    "X-ray emission, Gran Sasso Ge (Donadi+ 2107.11237)": 5.2e-13,
    "Heating of Neptune (review Table 1)": 6.6e-11,
    "Cantilever, tailored setup (review text)": 2.0e-10,
    "LISA Pathfinder (review text; Carlesso+ 1606.04581)": 3.8e-9,
    "Heating of intergalactic medium (review Table 1)": 1e-8,
}
LAMBDA_ADLER = 4e-8          # review text: Adler value at r_C = 1e-7 m (range x/÷ 10^2)
LAMBDA_GRW   = 1e-16         # review text: GRW value (1606.04581 quotes 1e-17; sources differ)

# Diosi-Penrose cutoff R0: lower bound R0 >= 0.54e-10 m (Donadi+ 2111.13490, Nature Phys. 17, 74)
R0_MIN = 0.54e-10
R0_PENROSE_NATURAL = 5e-12   # review: R0 ~ 5e-12 m expected from Penrose's prescription for Ge at 77 K
R0_TD2015_NATURAL  = 1e-14   # Tilloy-Diosi 1509.08705 Sec. IV.3: "natural cutoff sigma ~ 1e-12 cm"
R0_PLD2017_EXCLUDED_BELOW = 1e-15  # Tilloy-Diosi 1706.01856: DP falsified for sigma < 1e-13 cm

# Bose et al. arXiv:1707.06050 (spin-entanglement witness) benchmark
BOSE_M      = 1e-14          # kg
BOSE_R      = 1e-6           # m, micro-sphere radius ("r ~ 1 um")
BOSE_DX     = 250e-6         # m, branch separation
BOSE_D      = 450e-6         # m, centre-to-centre trap separation
BOSE_CLOSE  = 200e-6         # m, closest approach d - dx
BOSE_TAU    = 2.5            # s, free-fall interaction time in their step 2
BOSE_W      = 1.16           # witness value quoted from phase accumulation alone
# Lee et al. arXiv:2002.11761: 1/r^2 law tested to 52 um; gravitational-strength Yukawa ranges < 38.6 um excluded
LEE_MIN_SEP = 52e-6
LEE_YUKAWA  = 38.6e-6
# Fein et al. 2019 (Nature Phys., title): molecule superposition "beyond 25 kDa"
FEIN_MASS_DA = 25e3

def sci(x): return f"{x:.3g}"

def main():
    out = []
    p = out.append
    p("=== Inputs (all CITED, see header) ===")
    p(f"G={G} HBAR={HBAR} m0={M0}")

    # ---- 1. PLD relation lambda(r_C) and where it sits relative to bounds
    p("\n=== E1  Tilloy-Diosi least-decoherence relation vs CSL upper bounds (DERIVED from CITED eqs) ===")
    p("CITED 1706.01856 Eq.(19) as printed: lambda ~ G m0^2 /(pi hbar r_C)")
    p("CITED same paper: gamma_CSL ~ 8 pi G m0^2 sigma^2 (hbar=1) and lambda = gamma_CSL/(4 pi sigma^2)^(3/2)")
    lam_printed = G * M0**2 / (math.pi * HBAR * R_C)
    lam_rederived = (8 * math.pi * G * M0**2 * R_C**2 / HBAR) / (4 * math.pi * R_C**2) ** 1.5
    p(f"  DERIVED: lambda printed-form   = {sci(lam_printed)} s^-1")
    p(f"  DERIVED: lambda re-derived     = {sci(lam_rederived)} s^-1  (= G m0^2/(sqrt(pi) hbar r_C); differs from printed Eq.19 by factor sqrt(pi)={math.sqrt(math.pi):.3f}: a small inconsistency in the printed equation, harmless at order-of-magnitude level)")
    for k, v in LAMBDA_BOUNDS.items():
        p(f"  bound {sci(v):>8} s^-1 [{k}] -> bound / lambda_PLD = {sci(v/lam_rederived)}")
    p(f"  GRW value / lambda_PLD = {sci(LAMBDA_GRW/lam_rederived)} (paper says ~7 orders)")

    # ---- 2. DP cutoff vs bound
    p("\n=== E2  Diosi-Penrose cutoff R0 vs the Gran Sasso lower bound (DERIVED ratios of CITED numbers) ===")
    for k, v in [("Penrose parameter-free (review)", R0_PENROSE_NATURAL),
                 ("Tilloy-Diosi 2015 'natural' 1e-12 cm", R0_TD2015_NATURAL),
                 ("Tilloy-Diosi 2017 excluded-below", R0_PLD2017_EXCLUDED_BELOW)]:
        p(f"  R0={sci(v)} m : bound/R0 = {sci(R0_MIN/v)}  -> {'EXCLUDED' if v < R0_MIN else 'allowed'} by R0 >= {R0_MIN} m")

    # ---- 3. Steady gravity for ordinary matter, CSL-type kernel
    p("\n=== E3  Minimum collapse rate for a steadily gravitating solid, CSL-type kernel ===")
    p("Model (CITED): gravity sourced by signal rho_t = <rho_sigma> + noise; CSL kernel noise <d rho d rho> = m0^2/(4 gamma_CSL) delta^3 delta(t)")
    p("  [1706.01856 Eq.17 + ME(9): gamma(x,y)=4 gamma_CSL/m0^2 delta(x-y)], lambda = gamma_CSL/(4 pi sigma^2)^(3/2).")
    p("DERIVED: noise of the signal averaged over one cell V=(4 pi sigma^2)^(3/2) for time T has relative size")
    p("         eps = 1/(2 N_cell sqrt(lambda T)),  N_cell = rho V / m0  (i.e. steady iff N_cell^2 lambda T >> 1: the cell's own collapse rate x T)")
    rho = 3 * BOSE_M / (4 * math.pi * BOSE_R**3)   # DERIVED from CITED Bose m and r (no separate density input)
    V = (4 * math.pi * R_C**2) ** 1.5
    ncell = rho * V / M0
    p(f"  rho = 3m/(4 pi r^3) from Bose's m,r = {sci(rho)} kg/m^3 ;  V = {sci(V)} m^3 ;  N_cell = {sci(ncell)} nucleons")
    lam_min_by_eps = {}
    for T in (1e-3, 1.0, 1e3):
        for eps in (0.1,):
            lam_min = 1 / (4 * eps**2 * ncell**2 * T)
            lam_min_by_eps[(T, eps)] = lam_min
            p(f"  T={T:g} s, eps={eps}: lambda_min(single r_C cell) = {sci(lam_min)} s^-1")
    lam_min = lam_min_by_eps[(1.0, 0.1)]
    p(f"  lambda_PLD (E1) = {sci(lam_rederived)} s^-1 is {'below' if lam_rederived<lam_min else 'above'} the single-cell steady threshold {sci(lam_min)} (T=1 s, 10 %)")
    eps_cell = 1 / (2 * ncell * math.sqrt(lam_rederived * 1.0))
    p(f"  -> with lambda_PLD a single 100-nm cell's density signal fluctuates by eps = {sci(eps_cell)} per second (>=100 % means: not steady on the cell scale)")
    # macroscopic body: independent cells average (ASSUMED: independence, 1/sqrt(N) averaging, O(1) geometric weights ignored)
    for M in (1e-14, 1e-6, 1e-3, 1.0):
        ncells_body = M / (rho * V)
        p(f"  ASSUMED 1/sqrt(N) averaging: body M={M:g} kg has {sci(ncells_body)} cells -> eps_body ~ {sci(eps_cell/math.sqrt(ncells_body))} (T=1 s, lambda_PLD)")
    top = min(LAMBDA_BOUNDS.values())
    p(f"  Window for 'steady at 10 %/1 s on one cell': lambda in [{sci(lam_min)}, {sci(top)}] s^-1 = {math.log10(top/lam_min):.1f} decades wide (upper edge: Gran Sasso X-ray bound at r_C=1e-7 m)")
    p(f"  Same upper edge vs Adler value {sci(LAMBDA_ADLER)}: Adler is {sci(LAMBDA_ADLER/top)}x above the X-ray bound (excluded, as the review states)")

    # ---- 4. BMV numbers
    p("\n=== E4  BMV benchmark and what Diosi-Penrose-type collapse-sourced gravity does to it ===")
    phi = lambda dist: G * BOSE_M**2 * BOSE_TAU / (HBAR * dist)
    pc, pd, pf = phi(BOSE_CLOSE), phi(BOSE_D), phi(BOSE_D + BOSE_DX)
    p(f"  DERIVED: Newtonian phases G m^2 tau/(hbar r): r=200 um {pc:.3f} rad ; 450 um {pd:.3f} ; 700 um {pf:.3f}")
    p(f"  DERIVED: simple differences (200-450) = {pc-pd:.3f}, (700-450) = {pf-pd:.3f} rad. Bose et al. quote 0.7 and -0.2 (CITED, W~{BOSE_W}); my naive differencing does not reproduce those two numbers (UNVERIFIED why: their d, dx, tau are rounded '~' values). Order of magnitude (~0.1-1 rad) agrees.")
    # decoherence between far-separated branches for the PLD/DP kernel D = G/|x-y|, ME(10): rate = (1/2) G int int drho drho/|x-y|
    # uniform sphere self-term: int int rho rho /|x-y| = (6/5) M^2/R  (standard electrostatics identity), cross term -> 0 for branches > 2R apart
    gamma_dp = 1.2 * G * BOSE_M**2 / (HBAR * BOSE_R)
    p(f"  DERIVED (CITED kernel D=G/r from 1706.01856 Eq.14, ME Eq.10; standard sphere identity): decoherence rate between branches > 2R apart")
    p(f"      Gamma = (6/5) G M^2/(hbar R) = {sci(gamma_dp)} s^-1 -> tau_deco = {sci(1/gamma_dp)} s")
    p(f"      coherence factor after tau={BOSE_TAU} s: exp(-Gamma tau) = exp(-{sci(gamma_dp*BOSE_TAU)})")
    p("      valid when the smearing sigma << R (all of sigma >= R0_MIN up to ~R satisfy this); lattice 'lumpiness' adds a small extra term, not included.")
    # sigma > R: ASSUMED scaling Gamma ~ c G M^2/(hbar sigma), c ~ 1
    p("  ASSUMED scaling for sigma >= R: Gamma ~ G M^2/(hbar sigma) (c=1, unverified)")
    for label, s in (("sigma=R (1 um)", BOSE_R), ("sigma=Lee Yukawa limit 38.6 um", LEE_YUKAWA), ("sigma=Lee min separation 52 um", LEE_MIN_SEP), ("sigma=100 um", 100e-6), ("sigma=1 mm", 1e-3)):
        g = G * BOSE_M**2 / (HBAR * s)
        p(f"      {label:34s}: Gamma = {sci(g):>9} s^-1 ; Gamma*tau = {sci(g*BOSE_TAU):>9} ; exp(-Gamma tau) = {math.exp(-g*BOSE_TAU):.3g}")
    sig_needed = G * BOSE_M**2 * BOSE_TAU / HBAR
    p(f"  ASSUMED: Gamma*tau < 1 would need sigma > ~{sci(sig_needed)} m = {sci(sig_needed*1e6)} um, i.e. beyond the 52 um length where the 1/r^2 law is verified (Lee et al.).")
    p("  => any DP/PLD-type version consistent with the 1/r^2 tests (sigma <~ tens of um) predicts the Bose-scale masses lose coherence within tau (E4), so a 'no entanglement' null is expected for TWO reasons (classical channel AND collapse), and cannot discriminate Dan's idea from classical-gravity models by itself.")
    fein_kg = FEIN_MASS_DA * M0
    p(f"  DERIVED: largest cited matter-wave mass ~{sci(fein_kg)} kg (25 kDa) vs Bose 1e-14 kg: ratio {sci(BOSE_M/fein_kg)}")

    # ---- 5. Noise on a probe of size L (PLD kernel): potential noise <dPhi dPhi'> = hbar G/(2|x-y|) delta(t-t')
    p("\n=== E5  Gravitational-potential noise of the PLD kernel and a 'steady field' check ===")
    p("DERIVED: delta Phi = V * delta rho, cov = V gamma^-1 V^T = -V/2 = G/(2 r) (hbar restored: hbar G/(2 r) delta(t-t')), using CITED gamma = -2V (1706.01856 Eq.13).")
    p("ASSUMED (O(1) prefactor not derived): a probe resolving scale L averaged over T feels acceleration noise a_rms ~ sqrt(hbar G /(L^3 T)).")
    a_src = G * 1.0 / 0.1**2   # 1 kg source at 10 cm: arbitrary illustration, DERIVED from G only
    p(f"  illustration source: 1 kg at 0.1 m -> a_mean = G M/r^2 = {sci(a_src)} m/s^2")
    for L in (R0_MIN, 1e-9, 1e-7, 1e-6, 1e-4, 1e-2):
        a = math.sqrt(HBAR * G / (L**3 * 1.0))
        p(f"      L={sci(L):>8} m, T=1 s: a_rms ~ {sci(a):>9} m/s^2   ({'noise > signal' if a>a_src else 'signal > noise'})")
    p("  This is a scale-dependence statement only; the actual bounds on this noise are the Gran Sasso / LISA Pathfinder / Neptune limits in E2.")
    # ---- 6. Heating scaling (DP, free gas), CITED formula dT/dt = 4 pi m0 G hbar /(3 kB R0^3), ~1e-4 K/s at R0 = 1e-15 m
    p("\n=== E6  DP collapse heating scaling (DERIVED from the CITED R0^-3 law and CITED reference value) ===")
    p("CITED 2111.13490 main text: dT/dt = 4 pi m0 G hbar/(3 kB R0^3) ~ 1e-4 K/s for R0 ~ 1e-15 m, 'in contradiction with experiment'")
    ref_rate, ref_R0 = 1e-4, 1e-15
    for R0 in (1e-15, R0_TD2015_NATURAL, R0_PENROSE_NATURAL, R0_MIN):
        p(f"  R0={sci(R0)} m -> dT/dt ~ {sci(ref_rate*(ref_R0/R0)**3)} K/s  (free non-interacting gas; the paper notes dissipation could change the steady state)")
    return "\n".join(out)

if __name__ == "__main__":
    print(main())
