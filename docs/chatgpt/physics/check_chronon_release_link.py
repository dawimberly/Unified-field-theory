#!/usr/bin/env python3
"""Chronon tau_c = do-si-do release time: scales, constraints and the He delay test.

Companion to docs/chatgpt/chronon-release-time-link.md.  NumPy only; <1 s.
All inputs are quoted in the doc with source and location (fetched 2026-11-30).
Exit code 1 if any assertion fails.
"""
import sys
import numpy as np

# --- CITED constants (NIST CODATA 2022, allascii.txt) -----------------------
HBAR_EVS = 6.582119569e-16      # eV s
C = 299792458.0                 # m/s
G = 6.67430e-11                 # m^3 kg^-1 s^-2
ME_KG, MP_KG = 9.1093837139e-31, 1.67262192595e-27
A0 = 5.29177210544e-11          # m
EV_J = 1.602176634e-19          # J per eV (exact SI)
ME_EV = 0.51099895069e6
EP_EV = 1.220890e28             # Planck mass energy equivalent
MP_EV = 938.27208943e6          # proton mass energy equivalent
HARTREE_EV = 27.211386245981
T_AU = 2.4188843265864e-17      # atomic unit of time, s

# --- CITED repo inputs -------------------------------------------------------
D1_MATCHED, D1_CONS = 425e-21, 489e-21          # STAGE52 audit l.54
TAU0_A = (0.76e-18, 0.90e-18)                   # do-si-do deep dive l.31
E_E = 735.0                                     # eV, STAGE52 l.23 / deep dive l.23
V_OBS = (0.50, 0.58)                            # deep dive l.31

# --- CITED external bounds ---------------------------------------------------
MG_MAX = 2.42e-23            # eV, GWTC-3 TGR (arXiv:2112.06861) abstract
ALPHA_YUK_01NM = 16.5e22     # |alpha| at lambda=0.1 nm, 95%, Haddock+ arXiv:1712.02984
EOTWASH_LAMBDA = 38.6e-6     # m, alpha=1 excluded above this (arXiv:2002.11761 abstract)
ALPHA_PHI_EE = 8e-31         # HB bound, m << keV (Hardy & Lasenby arXiv:1611.05852 Eq. 3.5)
ALPHA_PHI_NN_RG = 1e-25      # RG resonant (Eq. 3.9)
H1S2S_FRAC = 4.2e-15         # Parthey+ arXiv:1107.3101 abstract

# Ossiander et al., Nat. Phys. 13, 280 (2017), Table 1: dtau = tau_SU - tau_d (as)
HE = np.array([  # photon eV, exp, s.e., theory
    [93.9, -12.6, 0.99, -12.7],
    [97.2, -10.6, 0.85, -11.0],
    [108.2, -5.0, 1.01, -5.9],
    [113.0, -4.9, 1.60, -5.8]])
IP_HE, SU_N2, SU_N3 = 24.6, 40.8, 47.5   # eV, same paper p. 280


def scales(tau):
    m = HBAR_EVS/tau
    return dict(tau=tau, fc=1/(2*np.pi*tau), m_eV=m, range_m=C*tau)


def delta_phase(E, tau):
    """ASSUMED fork-A phase-delay convention: arctan(E tau/hbar)/(E/hbar)."""
    w = E/HBAR_EVS
    return np.arctan(w*tau)/w


def delta_group(E, tau):
    """ASSUMED group-delay convention: d/dw arctan(w tau) = tau/(1+(w tau)^2)."""
    w = E/HBAR_EVS
    return tau/(1+(w*tau)**2)


def he_extra(tau_fn, conv, su=SU_N2):
    Ed = HE[:, 0] - IP_HE
    Esu = Ed - su
    return (conv(Esu, tau_fn(Esu)) - conv(Ed, tau_fn(Ed)))*1e18  # as


def chi2(extra):
    res = HE[:, 1] - HE[:, 3]
    return float((((res - extra)/HE[:, 2])**2).sum())


def main():
    fails = []
    def check(ok, msg):
        print(("PASS " if ok else "FAIL ") + msg)
        if not ok: fails.append(msg)

    # 1. reading scales
    print("reading                          tau [s]     f_c [Hz]    m c^2 [eV]   range [m]")
    readings = {"(i) tau0 fork-A 0.76 as": TAU0_A[0], "(i) tau0 fork-A 0.90 as": TAU0_A[1],
                "(ii) d1 matched 425 zs": D1_MATCHED, "(ii) d1 conservative 489 zs": D1_CONS,
                "(iii) hbar/E_e at 735 eV": HBAR_EVS/E_E}
    for k, t in readings.items():
        s = scales(t)
        print(f"{k:30s} {t:10.3e} {s['fc']:11.3e} {s['m_eV']:11.4g} {s['range_m']:11.3e}")
    check(abs(HBAR_EVS/E_E*1e21 - 896) < 1, f"hbar/E_e = {HBAR_EVS/E_E*1e21:.1f} zs reproduces repo 896 zs")
    tau0_ceiling = [HBAR_EVS/E_E*np.sqrt(1/v - 1) for v in V_OBS]
    check(abs(tau0_ceiling[0]*1e18 - 0.90) < 0.01 and abs(tau0_ceiling[1]*1e18 - 0.76) < 0.01,
          f"fork-A ceiling 896 zs*sqrt(1/V-1) = {tau0_ceiling[1]*1e18:.3f}-{tau0_ceiling[0]*1e18:.3f} as")
    # circularity: tau0 = hbar/E_e gives F = 1/2 = lower visibility benchmark
    F = 1/(1 + (E_E/HBAR_EVS*HBAR_EVS/E_E)**2)
    check(F == 0.5, "tau0 = hbar/E_e gives F = 1/2, identical to the V_obs = 0.50 benchmark (circular)")
    print(f"INFO hbar/(1 as) = {HBAR_EVS/1e-18:.1f} eV; hbar/(425 zs) = {HBAR_EVS/425e-21:.1f} eV")

    # 2. constraints
    fmax = max(scales(t)["fc"] for t in readings.values())
    fmin = min(scales(t)["fc"] for t in readings.values())
    check(fmin > 1e16, f"all readings f_c in [{fmin:.2e}, {fmax:.2e}] Hz >> kHz: not radiable in any GW band")
    mmin = min(scales(t)["m_eV"] for t in readings.values())
    print(f"INFO graviton-mass reading excluded by factor {mmin/MG_MAX:.2e} (m >= {mmin:.0f} eV vs {MG_MAX} eV)")
    lam = [scales(t)["range_m"] for t in readings.values()]
    print(f"INFO Compton ranges {min(lam)*1e10:.2f}-{max(lam)*1e10:.2f} Angstrom "
          f"(Eot-Wash reach {EOTWASH_LAMBDA*1e6} um is {EOTWASH_LAMBDA/max(lam):.1e} x longer)")
    print(f"INFO gravitational-strength alpha=1 vs neutron bound |alpha|<{ALPHA_YUK_01NM:.2e} at 0.1 nm: "
          f"margin {ALPHA_YUK_01NM:.1e}")
    g_e = ME_EV/EP_EV
    a_ee = g_e**2/(4*np.pi)
    g_N = MP_EV/EP_EV
    a_NN = g_N**2/(4*np.pi)
    print(f"INFO grav.-strength Yukawa couplings: alpha_ee = {a_ee:.2e} (bound {ALPHA_PHI_EE:.0e}, margin {ALPHA_PHI_EE/a_ee:.1e}); "
          f"alpha_NN = {a_NN:.2e} (RG bound {ALPHA_PHI_NN_RG:.0e}, margin {ALPHA_PHI_NN_RG/a_NN:.1e})")
    check(a_ee < ALPHA_PHI_EE*1e-10 and a_NN < ALPHA_PHI_NN_RG*1e-10, "stellar-cooling bounds trivially safe at gravitational strength")
    U = G*ME_KG*MP_KG/A0/EV_J          # eV, e-p gravitational energy at a0 (alpha=1 Yukawa at most doubles)
    E1S2S = 0.75*HARTREE_EV/2       # eV (3/4 Rydberg, nonrelativistic; order of magnitude only)
    print(f"INFO e-p gravitational energy at a0 = {U:.2e} eV; 1S-2S resolution ~ {E1S2S*H1S2S_FRAC:.1e} eV; "
          f"margin {E1S2S*H1S2S_FRAC/U:.1e}")
    check(U < 1e-30, "atomic spectroscopy trivially safe at gravitational strength")

    # 3. He direct vs shake-up test (Ossiander 2017 Table 1)
    res = HE[:, 1] - HE[:, 3]
    c0 = chi2(np.zeros(4))
    print(f"\nHe residuals exp-theory (as): {res}; chi2(no extra) = {c0:.2f} / 4")
    results = {}
    for su, lab in [(SU_N2, "n=2"), (SU_N3, "n=3")]:
        for conv, cn in [(delta_phase, "phase"), (delta_group, "group")]:
            ex = he_extra(lambda E: HBAR_EVS/E, conv, su)
            results[(lab, cn)] = (ex, chi2(ex))
            print(f"(iii) tau=hbar/E [{lab}, {cn}]: extra = {np.round(ex, 2)} as; chi2 = {chi2(ex):.0f}; "
                  f"min |extra|/s.e. = {np.min(ex/HE[:, 2]):.1f}")
    check(min(v[1] for v in results.values()) - c0 > 25,
          "energy-dependent reading tau=hbar/E excluded by He data (delta chi2 > 25 in every convention)")
    taus = np.logspace(-22, -15, 1401)
    out = {}
    for conv, cn in [(delta_phase, "phase"), (delta_group, "group")]:
        ch = np.array([chi2(he_extra(lambda E, t=t: t + 0*E, conv)) for t in taus])
        excl = taus[ch - ch.min() > 3.84]
        out[cn] = (excl.min(), excl.max()) if excl.size else None
        at = {k: chi2(he_extra(lambda E, t=t: t + 0*E, conv)) - ch.min() for k, t in readings.items() if "(iii)" not in k}
        mx = max(abs(he_extra(lambda E, t=t: t + 0*E, conv)).max() for k, t in readings.items() if "(iii)" not in k)
        print(f"universal tau [{cn}]: excluded window (dchi2>3.84) = "
              f"{out[cn][0]*1e18:.2f}-{out[cn][1]*1e18:.0f} as; max |extra| for readings (i),(ii) = {mx*1e3:.1f} zs; "
              f"dchi2 at readings = {max(at.values()):.3f}")
        check(out[cn][0] > TAU0_A[1], f"[{cn}] readings (i),(ii) lie below the He-excluded window: allowed, untested")

    # 4. the one forward prediction: keV vs ~10 eV photoelectrons, same atom
    print("\nprediction: extra relative delay delta(E_lo=10 eV) - delta(E_hi), universal tau_c")
    for k, t in readings.items():
        if "(iii)" in k: continue
        for E_hi in (735.0, 1500.0):
            p = (delta_phase(10.0, t) - delta_phase(E_hi, t))*1e21
            g = (delta_group(10.0, t) - delta_group(E_hi, t))*1e21
            print(f"  {k:30s} E_hi={E_hi:6.0f} eV: phase {p:6.1f} zs, group {g:6.1f} zs")
    print(f"INFO Ossiander absolute-zero precision claim: T_au/25 = {T_AU/25*1e18:.2f} as")
    print("\nsummary:", "FAIL" if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
