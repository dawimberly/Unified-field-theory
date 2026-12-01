#!/usr/bin/env python3
"""Cross-track interrelation map and synthesis checks (2026-12-01, PHY-56).

Companion to docs/chatgpt/cross-track-synthesis-2026-12-01.md.  NumPy only,
< 1 s, prints ALL PASS.  Every input constant below was fetched on 2026-12-01
(quote + source in the .md, Sec. "Inputs").  Values carried from earlier repo
commits are tagged REPO(<commit>).  No tuned parameters: the only free inputs
are the window edges tau_c = 0.35, 0.90 as (REPO 0b41390/ee733ec) and fixed
tolerances (5 %, 10 %) stated in advance.

Sections
  P  pairwise scale checks between tracks (core, fluid, knots, spin-2, dark energy)
  C1 causality / Hilbert-transform dichotomy for a universal release kernel
     + absolute X-ray attenuation data (XERT, Si 5-20 keV, Au 38-50 keV)
  C2 quantum speed limit (Margolus-Levitin) vs a universal release time
  C3 vortex-reconnection timescale with electron parameters (coincidence check)
  C4 missing-flux loophole: ionization yield vs calorimetry (2026-12-01 follow-up)
"""
import numpy as np

# ---------------------------------------------------------------- inputs (fetched 2026-12-01)
HBAR_EVS = 6.582119569e-16      # NIST CODATA, reduced Planck constant in eV s (exact)
HBARC_MEVFM = 197.3269804       # NIST CODATA, hbar c in MeV fm (exact)
C = 299792458.0                 # NIST CODATA, m/s (exact)
G = 6.67430e-11                 # NIST CODATA 2022, m^3 kg^-1 s^-2
MP_MEV = 938.27208943           # NIST CODATA, proton mass energy equivalent in MeV
AU_TIME = 2.4188843265864e-17   # NIST CODATA 2022, atomic unit of time, s
A0 = 5.29177210544e-11          # NIST CODATA 2022, Bohr radius, m
PC_M = 30856775814913673.0      # IAU 2015 B2 via Wikipedia "Parsec": 648000/pi au
H0_KMS_MPC = 67.4               # Planck 2018 VI abstract
OMEGA_M = 0.315                 # Planck 2018 VI abstract
OMEGA_B_H2 = 0.0224             # Planck 2018 VI abstract
E_K_SI = 1839.0                 # X-ray Data Booklet Table 1-1, Si K 1s binding, eV
E_L3_AU = 11919.0               # X-ray Data Booklet Table 1-1, Au L3 2p3/2, eV
E_L1_AU = 14353.0               # X-ray Data Booklet Table 1-1, Au L1 2s, eV
E_K_NE = 870.2                  # X-ray Data Booklet Table 1-1, Ne K 1s, eV
E_K_AR = 3205.9                 # X-ray Data Booklet Table 1-1, Ar K 1s, eV
E_L3_KR = 1678.4                # X-ray Data Booklet Table 1-1, Kr L3 2p3/2, eV
E_L23_SI = 99.42                # X-ray Data Booklet Table 1-1, Si L3 2p3/2, eV
SAINADH_BOUND_AS = 1.8          # Sainadh et al. Nature 2019 abstract, tunnelling-delay upper limit
# REPO values
WIN = (0.35, 0.90)              # as, REPO(ee733ec) remaining tau_c window
ATTOCLOCK_95_AS = 10.3          # REPO(ee733ec) conservative 95 % bound
FLUID_EXCL = 1e22               # REPO(0eedd10) tau_c excluded as healing time by >=1e22
E_LO = 10.0                     # eV, slow reference line, REPO(c9c509f)

AS = 1e-18
EV_J = 1.602176634e-19          # NIST CODATA, elementary charge (exact), fetched 2026-12-01
FAILS = []


def check(ok, msg):
    print(("  PASS " if ok else "  FAIL ") + msg)
    if not ok:
        FAILS.append(msg)


def x_of(E_ev, tau_as):
    return E_ev * tau_as * AS / HBAR_EVS


# ---------------------------------------------------------------- P: pairwise scales
def pairwise():
    print("=== P. Pairwise scale checks ===")
    Elock = [HBAR_EVS / (t * AS) for t in WIN]
    print(f"  lock energy hbar/tau_c = {Elock[1]:.0f} - {Elock[0]:.0f} eV (window {WIN} as)")
    # dark energy
    H0 = H0_KMS_MPC * 1e3 / (1e6 * PC_M)                     # s^-1
    rho_crit = 3 * H0 ** 2 / (8 * np.pi * G)                 # kg/m^3
    om_L = 1 - OMEGA_M                                       # ASSUMED flat, radiation neglected
    rhoL_ev_m3 = om_L * rho_crit * C ** 2 / EV_J             # eV/m^3
    hbarc_ev_m = HBARC_MEVFM * 1e6 * 1e-15                   # eV m
    EL = (rhoL_ev_m3 * hbarc_ev_m ** 3) ** 0.25              # eV
    h = H0_KMS_MPC / 100
    n_b = OMEGA_B_H2 / h ** 2 * rho_crit * C ** 2 / EV_J / (MP_MEV * 1e6)   # baryons/m^3
    rho_lock = [n_b * e for e in Elock]                     # eV/m^3, ASSUMED <=1 locked electron/baryon
    print(f"  rho_crit = {rho_crit:.3e} kg/m^3; rho_Lambda = {rhoL_ev_m3:.3e} eV/m^3; scale rho^(1/4) = {EL*1e3:.3f} meV")
    print(f"  n_b = {n_b:.3f} /m^3; lock-energy density n_b*hbar/tau_c = {rho_lock[0]:.0f} - {rho_lock[1]:.0f} eV/m^3")
    r = [rhoL_ev_m3 / x for x in rho_lock]
    print(f"  rho_Lambda / rho_lock = {min(r):.2e} - {max(r):.2e};  energy-scale ratio hbar/tau_c / rho^(1/4) = {Elock[0]/EL:.2e} - {Elock[1]/EL:.2e}")
    check(min(r) > 1e6, "lock-energy density is >1e6 below dark energy: no link (track d)")
    check(Elock[0] / EL > 1e5, "lock energy scale is >1e5 above the dark-energy scale: no shared scale")
    print(f"  Volovik equilibrium relation rho_vac ~ rho_matter: Omega_L/Omega_m = {om_L/OMEGA_M:.2f} (order one; qualitative, not a prediction)")
    print(f"  core <-> fluid: tau_c as healing time excluded by >= {FLUID_EXCL:.0e} (REPO 0eedd10)")
    return dict(Elock=Elock, EL=EL, rhoL=rhoL_ev_m3, rho_lock=rho_lock, n_b=n_b)


# ---------------------------------------------------------------- C1: causality dichotomy
def gamma_kernel(E, tau, k):
    """Gamma release-time density, mean tau, shape k (k=1: exponential).
    H = (1 + i w tau/k)^-k ; |H|^2, group delay, phase delay."""
    y = x_of(E, tau) / k
    H2 = (1 + y ** 2) ** (-k)
    tg = tau / (1 + y ** 2)
    return H2, tg


def c1():
    print("\n=== C1. Causality/Hilbert dichotomy + absolute X-ray attenuation ===")
    # coherent (amplitude-level) exponential kernel = minimum-phase filter 1/(1+i x)
    cases = [("Si K, hv=5 keV", 5000 - E_K_SI), ("Si K, hv=10 keV", 10000 - E_K_SI),
             ("Si K, hv=20 keV", 20000 - E_K_SI), ("Au L1, hv=38 keV", 38000 - E_L1_AU),
             ("Au L3, hv=50 keV", 50000 - E_L3_AU), ("H2/He-like, Ekin=785 eV", 785.0)]
    print("  predicted sigma_meas/sigma_theory = 1/(1+x^2), x = E_kin tau/hbar (coherent, min-phase):")
    out = {}
    for name, E in cases:
        s = [1 / (1 + x_of(E, t) ** 2) for t in WIN]
        out[name] = (E, s)
        print(f"    {name:26s} E_kin={E:7.0f} eV : ratio {s[1]:.4f} (0.90 as) .. {s[0]:.4f} (0.35 as)")
    # XERT: theory-experiment discrepancies ~5 % (Si), ~2 % midway between theories (Au)
    s5 = out["Si K, hv=5 keV"][1][0]
    check(s5 < 0.30, f"Si 5 keV: coherent window predicts >= {100*(1-s5):.0f} % suppression vs observed ~5 % discrepancy")
    # bounds on tau for tolerance eps: x^2 <= eps/(1-eps)
    bounds = {}
    for eps in (0.05, 0.10):
        xmax = np.sqrt(eps / (1 - eps))
        for name in ("Si K, hv=5 keV", "Si K, hv=20 keV", "H2/He-like, Ekin=785 eV"):
            E = out[name][0]
            tmax = xmax * HBAR_EVS / E / AS * 1000      # zs
            bounds[(eps, name)] = tmax
            print(f"    tolerance {int(eps*100):2d} %: {name:26s} -> tau_c(coherent) < {tmax:6.1f} zs")
    check(bounds[(0.10, "Si K, hv=5 keV")] < 350, "coherent min-phase branch: whole window (>=350 zs) excluded even at 10 % tolerance")
    # model-independent small-x statement: 1-|H|^2 ~ (w sigma_t)^2 for any normalized positive kernel
    sig_max = {eps: np.sqrt(eps) * HBAR_EVS / (5000 - E_K_SI) / AS * 1000 for eps in (0.05, 0.10)}
    print(f"  any positive amplitude-level kernel: release-time spread sigma_t <~ {sig_max[0.05]:.0f} zs (5 %) / {sig_max[0.10]:.0f} zs (10 %) [leading order]")
    # Generic positive amplitude-level kernels.  Constraints (fixed in advance):
    #  (i)  Si K at hv = 5 keV (E_kin 3161 eV): |H|^2 >= 1 - eps  (XERT ~5 % theory-exp; eps = 5 %, 10 %)
    #  (ii) He absolute cross section, E_kin 0.5-95 eV: |H|^2 >= 0.97 (Samson 1-2 %; theory-exp
    #       deviations up to 2.6 % [arXiv:1008.4165]) -> 3 % tolerance.
    E_si, E_hi = 5000 - E_K_SI, 5000.0
    E_he = np.linspace(0.5, 95.0, 200)
    W = lambda E: np.asarray(E) / HBAR_EVS * AS          # rad per as

    def gdelay(Hfun, E):
        w = W(E); d = 1e-5 * w
        return -(np.angle(Hfun(w + d)) - np.angle(Hfun(w - d))) / (2 * d)

    def scan(family, eps, he_tol=0.03):
        best = (0.0, None)
        for params, Hfun in family():
            if abs(Hfun(W(E_si))) ** 2 < 1 - eps:
                continue
            if np.min(np.abs(Hfun(W(E_he))) ** 2) < 1 - he_tol:
                continue
            S = gdelay(Hfun, E_LO) - gdelay(Hfun, E_hi)
            if S > best[0]:
                mean = params[-1]
                best = (S, params)
        return best

    def gamma_family():
        for k in np.geomspace(0.02, 500, 120):
            for tau in np.geomspace(0.003, 200, 160):
                yield (k, tau, tau), (lambda w, k=k, tau=tau: (1 + 1j * w * tau / k) ** (-k))

    def mix_family():
        for pp in np.geomspace(1e-4, 0.5, 90):
            for tau in np.geomspace(0.003, 200, 160):
                yield (pp, tau, pp * tau), (lambda w, pp=pp, tau=tau: (1 - pp) + pp / (1 + 1j * w * tau))

    print("  generic positive coherent kernels, max S(5 keV) = tg(10 eV) - tg(5 keV) allowed by Si(5 keV) AND He(0-95 eV) data:")
    Smax_all = {}
    for eps in (0.05, 0.10):
        g = scan(gamma_family, eps); m = scan(mix_family, eps)
        Smax_all[eps] = g; Smax_all[("mix", eps)] = m
        print(f"    eps={int(eps*100):2d} %: gamma family S_max = {g[0]*1000:6.1f} zs (k={g[1][0]:.3g}, mean {g[1][2]*1000:.0f} zs);"
              f" prompt+exp mixture S_max = {m[0]*1000:6.1f} zs (p={m[1][0]:.3g}, tau={m[1][1]:.3g} as, mean {m[1][2]*1000:.0f} zs)")
    for tol in (0.02, 0.05):
        m = scan(mix_family, 0.05, he_tol=tol)
        print(f"    sensitivity: He tolerance {int(tol*100)} % -> mixture S_max = {m[0]*1000:.1f} zs (p={m[1][0]:.3g}, tau={m[1][1]:.3g} as)")
        Smax_all[("mix_he", tol)] = m
    win_S = [gamma_kernel(E_LO, t, 1)[1] - gamma_kernel(E_hi, t, 1)[1] for t in WIN]
    print(f"  proposal (c9c509f) window signature S_group(5 keV) = {win_S[0]*1000:.0f} - {win_S[1]*1000:.0f} zs")
    check(max(Smax_all[0.10][0], Smax_all[("mix", 0.10)][0]) < win_S[0],
          "positive coherent kernels allowed by X-ray data give S(5 keV) below the window's prediction")
    # surviving coherent branch: causal Blaschke all-pass, unit modulus, DELAY
    print("  all-pass branch (UHP-analytic Blaschke; delay +2 tau_a/(1+x^2); |H|=1):")
    for tc in WIN:
        ta = tc / 2                                   # low-energy group delay 2 tau_a = tau_c
        tg = lambda E: 2 * ta / (1 + x_of(E, ta) ** 2)
        Eh = 2 * HBAR_EVS / (tc * AS)
        print(f"    tau_c={tc:.2f} as: tau_a={ta*1000:.0f} zs, E_1/2 = 2 hbar/tau_c = {Eh:.0f} eV;"
              f" S(1.5 keV)={1000*(tg(E_LO)-tg(1500)):.0f} zs, S(5 keV)={1000*(tg(E_LO)-tg(5000)):.0f} zs, |H|=1 at all E")
    # incoherent branch: random time shift -> delay = <t> = tau_c at every E, S = 0
    print(f"  pure-delay / clock-offset branch (H=exp(i E tau/hbar)): delay = tau_c at all E, S(E)=0; only an absolute clock, referenced to the field, can see it:"
          f" attoclock 95 % bound {ATTOCLOCK_95_AS} as (REPO), Sainadh's own limit {SAINADH_BOUND_AS} as")
    check(WIN[1] < SAINADH_BOUND_AS, "motivating-range upper edge lies below the published absolute attoclock bound (alive, untested)")
    return dict(out=out, bounds=bounds, Smax=Smax_all, win_S=win_S, sig_max=sig_max)



# ---------------------------------------------------------------- C4: missing-flux loophole
def tau_max(E_ev, eps):
    """Coherent min-phase bound: |H|^2 = 1/(1+x^2) >= 1-eps  =>  tau < (hbar/E) sqrt(eps/(1-eps))."""
    return np.sqrt(eps / (1 - eps)) * HBAR_EVS / E_ev / AS * 1000   # zs


def c4():
    print("\n=== C4. Missing-flux loophole: ionization yield vs calorimetry ===")
    # predicted suppression for the window, ionization = |H|^2
    cases = [
        ("Si K, hv=5 keV (photodiode)", 5000 - E_K_SI),
        ("Si K, hv=8 keV (photodiode)", 8000 - E_K_SI),
        ("Si L, hv=1.5 keV (Scholze range)", 1500 - E_L23_SI),
        ("Ne K, hv=4.4 keV (Kato lower edge)", 4400 - E_K_NE),
        ("Ar K, hv=4.4 keV (conservative gas)", 4400 - E_K_AR),
        ("Kr L3, hv=4.4 keV", 4400 - E_L3_KR),
        ("Ne K, hv=1.3 keV (Suzuki/Saito ion chamber)", 1300 - E_K_NE),
        ("Ar K, hv=13.8 keV (Kato upper edge)", 13800 - E_K_AR),
    ]
    print("  coherent min-phase |H|^2 = ionization yield / theory:")
    for name, E in cases:
        r = [1 / (1 + x_of(E, t) ** 2) for t in WIN]
        print(f"    {name:55s} E_kin={E:7.1f} eV : {r[1]:.4f} (0.90 as) .. {r[0]:.4f} (0.35 as)")
    # ionization/calorimetry tolerances, fixed in advance from cited agreements
    print("  tau_c upper bounds from 1-|H|^2 <= eps:")
    rows = [
        ("Si photodiode vs ESR, 1 %, hv=5 keV", 5000 - E_K_SI, 0.01),
        ("Si photodiode vs ESR, 1 %, hv=8 keV", 8000 - E_K_SI, 0.01),
        ("Scholze W(Si), 1 %, hv=1.5 keV (L-shell)", 1500 - E_L23_SI, 0.01),
        ("XGMD vs AIST radiometer, 4 %, Ne K at 4.4 keV", 4400 - E_K_NE, 0.04),
        ("XGMD vs AIST radiometer, 4 %, Ar K at 4.4 keV (conservative)", 4400 - E_K_AR, 0.04),
        ("XGMD vs AIST radiometer, 4 %, Kr L3 at 4.4 keV", 4400 - E_L3_KR, 0.04),
        ("Suzuki/Saito Ne ion chamber, 2 %, hv=1.3 keV", 1300 - E_K_NE, 0.02),
    ]
    bounds = {}
    for name, E, eps in rows:
        tm = tau_max(E, eps)
        bounds[name] = tm
        print(f"    {name:62s} -> tau_c < {tm:6.1f} zs")
    # headline bounds
    cons = bounds["XGMD vs AIST radiometer, 4 %, Ar K at 4.4 keV (conservative)"]
    tight = bounds["Si photodiode vs ESR, 1 %, hv=5 keV"]
    check(cons < 350, f"conservative gas-phase ionization bound {cons:.1f} zs is below the 350 zs window edge")
    check(tight < 48, f"Si photodiode 1 % bound at 5 keV ({tight:.1f} zs) is tighter than the 48 zs attenuation bound")
    # window suppression vs 4 % agreement
    r_ar = 1 / (1 + x_of(4400 - E_K_AR, WIN[0]) ** 2)
    check(r_ar < 0.80, f"even the conservative Ar 4.4 keV, 0.35 as case predicts {100*(1-r_ar):.0f} % ionization loss, far above 4 %")
    return dict(bounds=bounds, cons=cons, tight=tight)


# ---------------------------------------------------------------- C2: quantum speed limit
def c2():
    print("\n=== C2. Margolus-Levitin speed limit vs universal tau_c ===")
    k = np.pi * HBAR_EVS / 2                         # eV s
    for E in (10, 100, 800, 1000, 5000):
        print(f"    <E - E0> = {E:5d} eV : tau_ML >= {k/E/AS:8.2f} as")
    Emin = [k / (t * AS) for t in WIN]
    print(f"  tau_c in window can be a full orthogonalisation time only if <E-E0> >= {Emin[1]:.0f} - {Emin[0]:.0f} eV")
    check(k / 800 / AS > WIN[1], "for the 800 eV H2 photons that motivated the window, tau_ML > tau_c (window is NOT a full bound->free time)")
    return dict(Emin=Emin)


# ---------------------------------------------------------------- C3: reconnection timescale
def c3():
    print("\n=== C3. Vortex-reconnection time with electron parameters ===")
    # delta^2 = A^2 Gamma |t - t_r| (Villois et al. 2020), Gamma = h/m. With m=m_e, delta=a0:
    t = AU_TIME / (2 * np.pi)                        # m_e a0^2 / h = (m_e a0^2/hbar)/(2 pi)
    print(f"  t = a0^2/(h/m_e) = (atomic unit of time)/2pi = {t/AS:.2f} as (A=1)")
    need = [np.sqrt(w * AS / t) for w in WIN]
    print(f"  to hit the window needs delta/(A a0) = {need[0]:.2f} - {need[1]:.2f}: an O(1) choice; A+/A- not fixed by theory")
    check(0.1 < need[0] < 1 and 0.1 < need[1] < 1, "window = atomic time x O(1) factor: dimensional coincidence, not a derivation")
    return dict(t=t, need=need)


if __name__ == "__main__":
    P = pairwise(); R1 = c1(); R2 = c2(); R3 = c3(); R4 = c4()
    print("\nALL PASS" if not FAILS else f"\n{len(FAILS)} FAIL(S)")
