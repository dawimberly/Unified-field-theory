#!/usr/bin/env python3
"""All-pass keV-streaking and incoherent-attoclock precision spec
for the motivating range tau_c = 0.35-0.9 as, and the attoclock ceiling
(PHY-56/57 revision, 2026-12-01).

Convention (ONE throughout):
    time factor e^{-i E t / hbar};
    causal  <=>  H(E) analytic in the upper half-plane (UHP);
    group delay  tau_g = + hbar d(arg H)/dE.

Causal minimum-phase kernel (excluded by attenuation/ionization):
    H_mp = 1/(1 - i x),  x = E tau_c / hbar,
    pole at E = -i hbar/tau_c (LHP);  tau_g = + tau_c / (1+x^2).
    |H_mp|^2 = 1/(1+x^2) is unchanged by the convention repair.

Causal all-pass (Blaschke / inner function):
    H_ap = (E - i gamma)/(E + i gamma),  gamma = hbar/tau_a,  tau_a = tau_c/2,
    zero in the UHP, pole in the LHP;  |H|=1 on the real axis;
    phi = -2 arctan(gamma/E)  (E>0);
    tau_g = + 2 tau_a / (1+x^2),  a DELAY, largest at low E.
A unimodular function analytic in the UHP is an inner function; its phase
derivative is non-negative, so a causal all-pass cannot be an advance
(Bechhoefer 2011; Dang & Qian 2011).

The PHY-56 / first PHY-57 write-up used delay = -hbar d(arg)/dE on the
same Blaschke factor, which incorrectly flipped the all-pass into an
advance, and wrote H_mp = 1/(1+i x), which has a UHP pole and is not
the causal min-phase kernel in this convention.  |S| tables are unchanged
(they depend only on magnitudes).

The 0.35-0.9 as interval is a motivating range of H2 ceilings, not a
lower bound on an isotropic tau_c.  The only real ceiling on a universal
tau_c is the attoclock (10.3 as at 95%).

Inputs fetched 2026-12-01 (quotes in the companion .md).  No tuned
parameters.  NumPy + matplotlib.  Prints ALL PASS.
"""
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---- constants, fetched 2026-12-01 ----
HBAR = 6.582119569e-16       # eV s, NIST CODATA, exact
C = 299792458.0              # m/s, NIST CODATA, exact
MEC2 = 0.51099895069e6       # eV, NIST CODATA electron mass energy
A0 = 5.29177210544e-11       # m, NIST CODATA 2022 Bohr radius
AS = 1e-18
T_LO, T_HI = 0.35, 0.90      # as, motivating range (H2 ceilings; not a lower bound on isotropic tau_c)
Z3, Z95 = 3.0, 1.645
E_LO = 10.0                  # eV, slow reference line, kinetic energy (REPO c9c509f)
DEMO_XFEL = 10.0             # as, Driver 2024 angular-gradient error "~ 10 as"
ATTOCLOCK_NOW = 6.3          # as, REPO ee733ec (incl. 10% intensity)
ATTOCLOCK_95 = 10.3          # as, REPO ee733ec, 95% ceiling on universal tau_c
NE_K = 870.2                 # eV, X-ray Data Booklet Table 1-1 (companion h nu numbers)
HV_H2 = 800.0                # eV, Grundmann photon energy (STAGE52)
EK_H2 = 735.0                # eV, Grundmann electron kinetic energy (STAGE52)
HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.normpath(os.path.join(HERE, "..", "figures", "allpass_streaking_signature.png"))
PAPER_FIG = os.path.normpath(os.path.join(HERE, "..", "..", "paper", "figures", "allpass_streaking_signature.png"))
FAILS = []


def check(ok, msg):
    print(("  PASS " if ok else "  FAIL ") + msg)
    if not ok:
        FAILS.append(msg)


def x_of(E, tau_as):
    return E * tau_as * AS / HBAR


# ---- kernels in the e^{-iEt/hbar} convention ----
def H_minphase(E, tc):
    """Causal min-phase: analytic in the UHP."""
    return 1.0 / (1.0 - 1j * x_of(E, tc))


def H_allpass(E, tc):
    """Causal Blaschke all-pass: zero in the UHP, pole in the LHP."""
    ta = tc / 2.0
    gamma = HBAR / (ta * AS)          # eV
    return (E - 1j * gamma) / (E + 1j * gamma)


def H_illegal_allpass(E, tc):
    """PHY-56 form (1-ix)/(1+ix): pole in the UHP, not causal in this convention."""
    ta = tc / 2.0
    x = x_of(E, ta)
    return (1.0 - 1j * x) / (1.0 + 1j * x)


def H_illegal_minphase(E, tc):
    """First-draft H_mp = 1/(1+ix): pole in the UHP."""
    return 1.0 / (1.0 + 1j * x_of(E, tc))


# group delays in attoseconds, tau_g = +hbar d(arg)/dE
def tg_allpass(E, tc):
    """Signed group delay of the UHP-analytic all-pass, in as.  Positive = delay."""
    ta = tc / 2.0
    return 2.0 * ta / (1.0 + x_of(E, ta) ** 2)


def tg_minphase(E, tc):
    """Causal min-phase group delay (positive delay), in as."""
    return tc / (1.0 + x_of(E, tc) ** 2)


def S_mag(E_hi, tc, e_lo=E_LO):
    """|delta(e_lo) - delta(E_hi)| for the all-pass, as."""
    return abs(tg_allpass(e_lo, tc) - tg_allpass(E_hi, tc))


def S_minphase(E_hi, tc, e_lo=E_LO):
    return tg_minphase(e_lo, tc) - tg_minphase(E_hi, tc)


def v_of(E):
    """Non-relativistic photoelectron speed, m/s."""
    return C * np.sqrt(2.0 * E / MEC2)


def numerical_delay(H, E, dE=None):
    """Finite-difference tau_g = +hbar d(arg H)/dE, in as.  H is a callable."""
    if dE is None:
        dE = max(1e-4, 1e-6 * abs(E))
    # principal-value difference avoids 2pi jumps
    dphi = np.angle(H(E + dE) / H(E - dE))
    return HBAR * dphi / (2.0 * dE) / AS


def ift_h(H, t, Emax=2.0e5, n=40001):
    """h(t) = ∫ H(E) e^{-i E t / hbar} dE / (2 π hbar), trapezoid on a real E grid."""
    E = np.linspace(-Emax, Emax, n)
    integrand = H(E) * np.exp(-1j * E * t / HBAR)
    return np.trapezoid(integrand, E) / (2.0 * np.pi * HBAR)


def sign_and_causality_checks():
    print("=== Sign convention and numerical checks ===")
    print("  convention: e^{-i E t / hbar}; causal <=> analytic in UHP; tau_g = +hbar d(arg H)/dE")
    tc = T_LO
    ta = tc / 2.0
    gamma = HBAR / (ta * AS)
    # poles / zeros
    # H_mp = 1/(1-ix) pole at E = -i hbar/tau  (LHP)
    # H_ap pole at E = -i gamma (LHP), zero at +i gamma (UHP)
    print(f"  H_mp pole at E = -i hbar/tau_c  (LHP);  H_ap zero at +i {gamma:.1f} eV (UHP), pole at -i {gamma:.1f} eV (LHP)")
    # finite-difference delays vs analytic
    for name, H, analytic, Es in (
        ("H_mp", lambda E: H_minphase(E, tc), lambda E: tg_minphase(E, tc), (10.0, 100.0, 1500.0, 5000.0)),
        ("H_ap", lambda E: H_allpass(E, tc), lambda E: tg_allpass(E, tc), (10.0, 100.0, 1500.0, 5000.0)),
    ):
        for E in Es:
            num = numerical_delay(H, E)
            ana = analytic(E)
            print(f"    {name} at E={E:.0f} eV: numeric tau_g = {num*1000:.3f} zs, analytic = {ana*1000:.3f} zs")
            check(num > 0, f"{name} finite-difference delay is positive at {E:.0f} eV ({num*1000:.2f} zs)")
            check(abs(num - ana) / max(abs(ana), 1e-12) < 1e-4,
                  f"{name} numeric delay matches analytic at {E:.0f} eV")
    # illegal forms have the opposite numeric delay (or are acausal)
    for E in (10.0, 5000.0):
        d_ill = numerical_delay(lambda e: H_illegal_allpass(e, tc), E)
        print(f"    illegal (1-ix)/(1+ix) at E={E:.0f} eV: numeric tau_g = {d_ill*1000:.3f} zs (opposite sign)")
        check(d_ill < 0, f"illegal all-pass has negative delay (advance) at {E:.0f} eV")
    # IFT causality: h(t) vanishes for t<0.
    # H_ap -> 1 as |E|->oo, so it contains a delta(t); the regular part H_ap-1
    # (equivalently -2 i gamma/(E+i gamma)) is what must be causal.
    # H_mp -> 0 at infinity, so no subtraction is needed.
    t_pos = 0.5 * ta * AS
    t_neg = -0.5 * ta * AS
    # Subtract the E->+oo limit so the integrand is O(1/E) (no truncated delta).
    hap_inf = 1.0                          # H_ap -> 1
    hill_inf = -1.0                        # (1-ix)/(1+ix) -> -1
    tests = (
        ("H_mp", lambda E: H_minphase(E, tc), False),
        ("H_ap - 1 (regular part)", lambda E: H_allpass(E, tc) - hap_inf, False),
        ("illegal all-pass + 1 (regular part)", lambda E: H_illegal_allpass(E, tc) - hill_inf, True),
    )
    for name, H, expect_acausal in tests:
        hp, hn = ift_h(H, t_pos), ift_h(H, t_neg)
        ratio = abs(hn) / max(abs(hp), 1e-30)
        print(f"    {name} IFT: |h(t=+0.5 tau_a)|={abs(hp):.4e}, |h(t=-0.5 tau_a)|={abs(hn):.4e}, ratio={ratio:.3e}")
        if expect_acausal:
            check(abs(hn) > 0.5 * abs(hp),
                  f"{name} IFT has support at t<0 (acausal), ratio={ratio:.2e}")
        else:
            check(ratio < 0.05, f"{name} IFT is causal (|h(t<0)/h(t>0)|={ratio:.2e} < 0.05)")
    print("  general: a unimodular UHP-analytic H is an inner function; d(arg H)/dE >= 0, so tau_g >= 0.")


def allpass_shape():
    print("\n=== All-pass kernel (UHP-analytic Blaschke factor) ===")
    print("  H(E) = (E - i gamma)/(E + i gamma), gamma = hbar/tau_a, tau_a = tau_c/2")
    print("  signed tau_g(E) = +2 tau_a / (1+(E tau_a/hbar)^2)   [DELAY, largest at low E]")
    for tc in (T_LO, T_HI):
        e12 = 2.0 * HBAR / (tc * AS)
        print(f"  tau_c={tc:.2f} as: tau_a={tc/2*1000:.0f} zs, E_1/2=2 hbar/tau_c={e12:.0f} eV  (if E is kinetic energy)")
        for E in (10, 50, 100, 300, 735, 1500, 3000, 5000, 9000, 12800):
            sm = S_mag(E, tc)
            print(f"    |S|({E_LO:.0f} vs {E:5d} eV) = {sm*1000:7.1f} zs;  "
                  f"tau_g({E:5d} eV) = {tg_allpass(E, tc)*1000:7.1f} zs")
    s15 = [S_mag(1500, t) * 1000 for t in (T_LO, T_HI)]
    s5 = [S_mag(5000, t) * 1000 for t in (T_LO, T_HI)]
    print(f"  |S|(1.5 keV) = {s15[0]:.0f} / {s15[1]:.0f} zs;  |S|(5 keV) = {s5[0]:.0f} / {s5[1]:.0f} zs")
    check(abs(s15[0] - 48) < 1 and abs(s5[0] - 224) < 1, "|S| at 0.35 as matches prior magnitudes (48, 224 zs)")
    check(abs(s15[1] - 461) < 1 and abs(s5[1] - 829) < 1, "|S| at 0.90 as matches prior magnitudes (461, 829 zs)")
    for tc in (T_LO, T_HI):
        s10, s50, s100 = [S_mag(5000, tc, e) for e in (10, 50, 100)]
        print(f"  tau_c={tc:.2f} as: |S|(5 keV) with E_lo=10/50/100 eV: "
              f"{s10*1000:.1f} / {s50*1000:.1f} / {s100*1000:.1f} zs")
        check(abs(s100 / s10 - 1) < 0.03, "moving the slow line to 100 eV changes |S|(5 keV) by < 3%")
    # companion: if the energy variable is h nu = E_kin + I, with I = Ne K
    print("  companion (energy variable = h nu = E_kin + I, I = Ne K 870.2 eV, E_lo still 10 eV kinetic for the slow line):")
    for tc in (T_LO, T_HI):
        for Ek in (5000, 9000, 12800):
            sk, sn = S_mag(Ek, tc), S_mag(Ek + NE_K, tc)
            print(f"    tau_c={tc:.2f} as, E_kin={Ek} eV: |S|(E_kin)={sk*1000:.1f} zs, "
                  f"|S|(h nu)={sn*1000:.1f} zs  ({100*(sn/sk-1):+.1f} % if the fast-line energy is h nu)")
    print("  The keV-test specification (which kinetic energies to scan, E_1/2) is conditional on identifying E with kinetic energy.")
    print("  Using h nu only strengthens the min-phase exclusion; it shifts the all-pass half-saturation to lower kinetic energy by the binding energy of the shell.")
    return dict(s15=s15, s5=s5)


def precision_table():
    print("\n=== Required timing precision on |S| = |delta(E_lo)-delta(E_hi)| ===")
    print("  Framing: 3-sigma detection IF tau_c equals the lower/upper edge of the motivating range;")
    print("  '95% excl. of 0.35 as' means 95% exclusion of an all-pass |S| as large as the 0.35 as curve,")
    print("  not exclusion of a bounded window (there is no lower bound on isotropic tau_c).")
    energies = (300, 735, 1500, 3000, 5000, 9000, 12800)
    out = {}
    print(f"  {'E_fast':>8s}  {'|S| 0.35-0.90 as':>20s}  "
          f"{'3sig@0.35':>10s}  {'3sig@0.90':>10s}  {'95% of 0.35':>12s}  {'gap vs 10 as':>12s}")
    for E in energies:
        slo, shi = S_mag(E, T_LO), S_mag(E, T_HI)
        r3lo, r3hi, r95 = slo / Z3, shi / Z3, slo / Z95
        out[E] = dict(slo=slo, shi=shi, r3lo=r3lo, r3hi=r3hi, r95=r95, gap=DEMO_XFEL / r3lo)
        print(f"  {E:6.0f} eV  {slo*1000:6.0f}–{shi*1000:<5.0f} zs          "
              f"{r3lo*1000:6.1f} zs  {r3hi*1000:6.1f} zs  {r95*1000:6.1f} zs   "
              f"x{DEMO_XFEL/r3lo:5.0f} (3sig@0.35) / x{DEMO_XFEL/r95:4.0f} (95%)")
    print(f"  LCLS-II-HE top (12.8 keV): 3sig@0.35 needs {out[12800]['r3lo']*1000:.1f} zs;  "
          f"95% of 0.35 as {out[12800]['r95']*1000:.1f} zs;  gap vs 10 as: "
          f"x{DEMO_XFEL/out[12800]['r3lo']:.0f} / x{DEMO_XFEL/out[12800]['r95']:.0f}")
    return out


def energy_pairs(prec):
    print("\n=== Which energy pairs maximize the signal ===")
    for tc in (T_LO, T_HI):
        sat = abs(tg_allpass(E_LO, tc))
        e12 = 2 * HBAR / (tc * AS)
        print(f"  tau_c={tc:.2f} as, saturation |S|-> {sat*1000:.0f} zs, E_1/2={e12:.0f} eV (kinetic-energy reading):")
        for E in (1500, 3000, 5000, 9000, 12800):
            frac = S_mag(E, tc) / sat
            print(f"    E_hi={E:5d} eV: |S|/tau_c = {frac:.3f}")
    print("  mid-energy pairs (both lines away from the low-E plateau) are weaker:")
    for lo, hi in ((300, 1500), (735, 3000), (1500, 5000), (10, 5000), (10, 12800), (100, 12800)):
        s = S_mag(hi, T_LO, lo)
        print(f"    {lo:5d} vs {hi:5d} eV: |S|(0.35 as) = {s*1000:.1f} zs")
    check(S_mag(12800, T_LO, 100) > S_mag(5000, T_LO, 10) * 0.9,
          "100 eV vs 12.8 keV beats 10 eV vs 5 keV (higher fast line wins)")
    return prec[12800]


def _S_power(E, A, n, elo=E_LO):
    """S(E) = A (elo^{-n} - E^{-n}); n=0 is the log limit A ln(E/elo)."""
    E = np.asarray(E, dtype=float)
    if abs(n) < 1e-12:
        return A * np.log(E / elo)
    return A * (elo ** (-n) - E ** (-n))


def _fit_power(E, S, n=None, n_grid=None):
    E = np.asarray(E, dtype=float)
    S = np.asarray(S, dtype=float)

    def fit_fixed(nfix):
        if abs(nfix) < 1e-12:
            d = np.log(E / E_LO)
        else:
            d = E_LO ** (-nfix) - E ** (-nfix)
        denom = np.dot(d, d)
        A = (np.dot(d, S) / denom) if denom > 0 else 0.0
        pred = A * d
        rms = float(np.sqrt(np.mean((S - pred) ** 2)))
        return {"n": float(nfix), "A": float(A), "pred": pred, "rms": rms}

    if n is not None:
        return fit_fixed(n)
    best = None
    grid = n_grid if n_grid is not None else np.concatenate(([0.0], np.linspace(0.02, 2.5, 500)))
    for ntry in grid:
        rec = fit_fixed(ntry)
        if best is None or rec["rms"] < best["rms"]:
            best = rec
    return best


def chi2_3sigma(k):
    """Exact 3-sigma (two-sided, P = erf(3/sqrt2) = 0.9973002) chi^2 quantile for k = 1 or 2 dof.
    k=1: x = 3^2 = 9 exactly.  k=2: CDF = 1 - exp(-x/2) => x = -2 ln(erfc(3/sqrt2)) = 11.829.
    (no scipy needed; equals scipy.stats.chi2.ppf(0.9973002039, k))"""
    if k == 1:
        return 9.0
    if k == 2:
        return -2.0 * math.log(math.erfc(3.0 / math.sqrt(2.0)))
    raise ValueError("only k=1,2 implemented")


DCHI2 = {1: chi2_3sigma(1), 2: chi2_3sigma(2)}


def sig_equiv(delta, k):
    """Gaussian-equivalent significance (two-sided) of Delta chi^2 = delta at k dof; k=1,2."""
    if k == 1:
        return math.sqrt(delta)
    p = math.exp(-delta / 2.0)                    # k=2 tail probability
    lo, hi = 0.0, 10.0
    for _ in range(100):                           # bisect erfc(z/sqrt2) = p
        mid = 0.5 * (lo + hi)
        if math.erfc(mid / math.sqrt(2.0)) > p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def shape_discrimination():
    """Lorentzian all-pass S vs A E^{-1/2}, A E^{-1/2}+B (B drops out of S), and A E^{-n}."""
    print("\n=== Shape discrimination: all-pass Lorentzian vs power-law Wigner forms ===")
    print("  Observable S(E)=delta(E_lo)-delta(E) with E_lo=10 eV.  A constant B cancels in S,")
    print("  so A E^{-1/2}+B is the same test as A E^{-1/2}.")
    print("  Wigner ~ E^{-1/2} only in a Coulomb-like regime, away from thresholds and resonances.")
    print("  Sigma convention: chi^2 = sum_i resid_i^2 / sigma^2 over N points;")
    print("  require Delta chi^2 = D_k vs the noiseless all-pass => sigma = sqrt(sum resid^2 / D_k)")
    print("  = rms * sqrt(N) / sqrt(D_k), rms = sqrt(mean(resid^2)).  D_k is the exact two-sided 3-sigma")
    print(f"  (99.73%) chi^2 quantile for k fitted parameters of the alternative: D_1 = {DCHI2[1]:.4f} (= 9),")
    print(f"  D_2 = {DCHI2[2]:.4f}.  The older single-threshold D = 9 for k = 2 is only ~{sig_equiv(9.0, 2):.2f} sigma (lenient).")
    print("  Caveat: the all-pass tau_c is itself a fitted parameter, so the test is not strictly nested;")
    print("  D_k is the standard approximation, not a Monte-Carlo calibration.")
    grids = {
        "proposed 1-13 keV (6 pts)": np.array([1000., 1500., 3000., 5000., 9000., 12800.]),
        "dense 1-13 keV (13 pts)": np.geomspace(1000.0, 13000.0, 13),
        "two-line 5 and 12.8 keV": np.array([5000., 12800.]),
        "scan through E_1/2 from 0.2 keV (12 pts)": np.array(
            [200., 400., 700., 1000., 1500., 2000., 3000., 4000., 5000., 7000., 9000., 12800.]
        ),
    }

    # Convention (stated in the paper): chi^2 = sum_i resid_i^2 / sigma^2 over N points;
    # require Delta chi^2 = D_k between the noiseless all-pass and the best-fit alternative,
    # D_k = exact 3-sigma (two-sided 99.73%) chi^2 quantile for k parameters (k = 1: 9; k = 2: 11.83).
    #   sigma = sqrt(sum resid^2 / D_k) = rms * sqrt(N) / sqrt(D_k).
    def sigma_3s(rms, N, k):
        sig = rms * np.sqrt(N) / np.sqrt(DCHI2[k])
        return sig, N

    results = {}
    for tc in (T_LO, T_HI):
        print(f"  true model: all-pass at tau_c = {tc:.2f} as  (E_1/2 = {2*HBAR/(tc*AS):.0f} eV)")
        for gname, E in grids.items():
            Strue = np.array([S_mag(e, tc) * 1000.0 for e in E])  # zs
            print(f"    {gname}: S = [{', '.join(f'{s:.1f}' for s in Strue)}] zs")
            for label, nfix, k in (("A E^{-1/2}", 0.5, 1), ("A E^{-n} (free n, incl. log)", None, 2)):
                fit = _fit_power(E, Strue, n=nfix)
                sig, dof = sigma_3s(fit["rms"], len(E), k)
                print(f"      {label}: n={fit['n']:.3f}, k={k}, rms={fit['rms']:.2f} zs, "
                      f"sigma (Delta chi^2={DCHI2[k]:.2f}, N={dof}) <= {sig:.2f} zs")
                results[(tc, gname, label)] = (fit, sig)
    # dynamic range
    s15, s128 = S_mag(1500, T_LO) * 1000, S_mag(12800, T_LO) * 1000
    r_ap = s128 / s15
    r_w = (E_LO ** (-0.5) - 12800 ** (-0.5)) / (E_LO ** (-0.5) - 1500 ** (-0.5))
    print(f"  dynamic range 1.5-12.8 keV: all-pass (0.35 as) S ratio = {r_ap:.2f}; "
          f"E^{{-1/2}} S ratio = {r_w:.3f} (only {(r_w-1)*100:.1f} % rise).")
    # checks
    fit_half, sig_half = results[(T_LO, "proposed 1-13 keV (6 pts)", "A E^{-1/2}")]
    check(fit_half["rms"] > 80.0,
          f"E^{{-1/2}} is not degenerate with all-pass on the 1-13 keV 6-pt scan (rms={fit_half['rms']:.1f} zs)")
    # reproduce the stated formula from the residual vector
    E6 = grids["proposed 1-13 keV (6 pts)"]
    S6 = np.array([S_mag(e, T_LO) * 1000.0 for e in E6])
    pred6 = _fit_power(E6, S6, n=0.5)["pred"]
    sumsq = float(np.sum((S6 - pred6) ** 2))
    sig_from_sum = np.sqrt(sumsq / 9.0)
    check(abs(DCHI2[2] - 11.829) < 0.001 and abs(sig_equiv(9.0, 2) - 2.5) < 0.1 and abs(sig_equiv(DCHI2[2], 2) - 3.0) < 1e-6,
          f"2-dof 3-sigma threshold = {DCHI2[2]:.3f} (Delta chi^2=9 at 2 dof is only {sig_equiv(9.0, 2):.2f} sigma)")
    check(abs(sig_from_sum - sig_half) < 0.02,
          f"sigma formula sqrt(sum resid^2 / 9) reproduces the printed value ({sig_half:.2f} zs)")
    check(85.0 < sig_half < 96.0,
          f"3sigma distinction from E^{{-1/2}} on that grid needs sigma <= {sig_half:.1f} zs (Delta chi^2=9)")
    fit_n, sig_n = results[(T_LO, "proposed 1-13 keV (6 pts)", "A E^{-n} (free n, incl. log)")]
    sumsq_n = float(np.sum((S6 - _fit_power(E6, S6, n=None)["pred"]) ** 2))
    check(abs(np.sqrt(sumsq_n / DCHI2[2]) - sig_n) < 0.02 and 58.0 < sig_n < 66.0,
          f"free-n 2-dof sigma = sqrt(sum resid^2 / {DCHI2[2]:.2f}) = {sig_n:.2f} zs reproduces the printed value")
    check(fit_n["rms"] > 60.0,
          f"free-n power law is not degenerate on the 6-pt 1-13 keV scan (rms={fit_n['rms']:.1f} zs)")
    fit_2, sig_2 = results[(T_HI, "two-line 5 and 12.8 keV", "A E^{-n} (free n, incl. log)")]
    check(fit_2["rms"] < 2.0,
          f"two-line 5 & 12.8 keV at 0.90 as IS nearly degenerate with free n (rms={fit_2['rms']:.2f} zs); a scan through E_1/2 is required")
    print("  Verdict: over the proposed 1-13 keV scan, a fixed E^{-1/2} (and E^{-1/2}+B) is")
    print("  clearly distinguishable: it is already almost flat, while the 0.35 as all-pass is")
    print("  still rising through E_1/2.  Free n is not degenerate on that scan either")
    print(f"  (rms={fit_n['rms']:.0f} zs; sigma <~ {sig_n:.0f} zs at 6 points, 2-dof threshold).  A two-point")
    print("  5 and 12.8 keV measurement is nearly degenerate with A E^{-n} at 0.90 as")
    print("  (both points sit past E_1/2, on the plateau).  Discrimination requires a scan")
    print("  through E_1/2, not two high-energy lines alone.")
    return results


def two_population_deficit():
    """H = (1-p) + p/(1-i x).  p is an amplitude weight, not an electron fraction.
    |H|^2 = (1-p)^2 + p^2 |Hmp|^2 + 2(1-p)p Re(Hmp).  Delayed flux is p^2 |Hmp|^2.
    At high E, |H|^2 -> (1-p)^2, deficit = 2p-p^2 ~= 2p."""
    print("\n=== Two-population flux decomposition (p is an amplitude weight) ===")
    print("  H(E) = (1-p) + p/(1 - i E tau/hbar).  p is an AMPLITUDE weight, not an electron fraction.")
    print("  |H|^2 = (1-p)^2  [prompt]  +  p^2 |Hmp|^2  [delayed flux]  +  2(1-p)p Re(Hmp)  [cross term],")
    print("  with Hmp = 1/(1-ix) and Re(Hmp) = 1/(1+x^2).")
    print("  As E -> oo, delayed and cross terms vanish, |H|^2 -> (1-p)^2, deficit = 2p-p^2 ~= 2p.")
    # numerical check at large E, and the p=0.016, tau=28 as case from the synthesis scan
    E_inf = 1.0e7  # eV
    for p, tau in ((0.02, 1.0), (0.016, 28.0), (0.10, 1.0)):
        x = E_inf * tau * AS / HBAR
        H = (1 - p) + p / (1 - 1j * x)
        defc = 1.0 - abs(H) ** 2
        exact = 1.0 - (1 - p) ** 2
        approx = 2 * p
        print(f"    p={p}, tau={tau} as, E={E_inf:.0e} eV: deficit={defc:.6f}, "
              f"2p-p^2={exact:.6f}, 2p={approx:.4f}")
        check(abs(defc - exact) < 1e-6,
              f"high-E deficit equals 2p-p^2 for p={p}")
        if p <= 0.02:
            check(abs(approx - exact) / exact < 0.02,
                  f"2p approximates 2p-p^2 to <2% at p={p}")
    # also check a finite keV energy is already close
    p, tau, E = 0.016, 28.0, 5000.0
    x = E * tau * AS / HBAR
    H = (1 - p) + p / (1 - 1j * x)
    defc = 1.0 - abs(H) ** 2
    exact = 1.0 - (1 - p) ** 2
    print(f"    at 5 keV, p=0.016, tau=28 as: deficit={defc:.6f} (exact high-E 2p-p^2={exact:.6f})")
    check(abs(defc - exact) / exact < 0.02, "at 5 keV the deficit is already within 2% of 2p-p^2")

    # Flux fractions: delayed component vs interference
    print("  Flux decomposition |H|^2 = prompt + delayed + cross, p is an amplitude weight:")
    p = 0.016
    # x=0 (low-energy / short-tau limit): delayed flux = p^2
    prompt0 = (1 - p) ** 2
    delayed0 = p ** 2
    cross0 = 2 * (1 - p) * p
    print(f"    p={p} at x=0: prompt={(prompt0)*100:.4f}%, delayed={delayed0*100:.4f}% (=p^2), "
          f"cross={cross0*100:.4f}%, sum={(prompt0+delayed0+cross0)*100:.4f}%")
    check(abs(delayed0 - p ** 2) < 1e-18, "at x=0 the delayed flux equals p^2")
    check(abs(prompt0 + delayed0 + cross0 - 1.0) < 1e-15, "prompt+delayed+cross = 1 at x=0")
    check(0.00020 < delayed0 < 0.00031,
          f"at p=0.016 the delayed tail carries p^2 = {delayed0*100:.4f}% of the flux, not p")
    check(cross0 > 10 * delayed0,
          "the cross term, not the delayed flux, dominates the coherent signal at x=0")
    for E, tau in ((10.0, 28.0), (100.0, 28.0), (5000.0, 28.0)):
        x = E * tau * AS / HBAR
        Hmp = 1.0 / (1.0 - 1j * x)
        prompt = (1 - p) ** 2
        delayed = (p ** 2) * abs(Hmp) ** 2
        cross = 2 * (1 - p) * p * Hmp.real
        total = abs((1 - p) + p * Hmp) ** 2
        print(f"    p={p}, tau={tau} as, E={E:.0f} eV (x={x:.3g}): "
              f"prompt={prompt:.6f}, delayed={delayed:.8f} ({100*delayed:.4f}%), "
              f"cross={cross:.6f}, |H|^2={total:.6f}")
        check(abs(prompt + delayed + cross - total) < 1e-12,
              f"flux components sum to |H|^2 at E={E:.0f} eV")


def attoclock_incoherent():
    print("\n=== Incoherent / pure-delay branch, and all-pass at low energy: attoclock spec ===")
    print("  A constant shift H = exp(i E tau_c / hbar) is a pure time translation: unit modulus,")
    print("  delay = tau_c at every E, so S(E)=0.  It is a global clock offset, not a 'rate-level'")
    print("  mechanism.  It is visible only if it is nonzero relative to the attoclock's zero,")
    print("  which is set by the driving field (peak / ellipse major axis).")
    print("  All-pass: tau_g -> +tau_c at low E, so the attoclock sees a DELAY of magnitude tau_c.")
    print("  Sign: both surviving branches are delays.  The 2019 residual exp-TDSE = -10.6 +- 6.3 as")
    print("  is the WRONG sign for both.  It is not evidence, and the attoclock sign can no longer")
    print("  distinguish all-pass from a pure delay.  The two-line keV scan is the only discriminator.")
    print(f"  The only real ceiling on a universal tau_c is the attoclock: {ATTOCLOCK_95} as at 95%.")
    print("  Nothing bounds isotropic tau_c from below.  The 0.35 as figure is |d|<350 zs on an")
    print("  angle-dependent H2 term, which does not constrain an isotropic tau_c.")
    print("  The incoherent/pure-delay branch is allowed anywhere under the 10.3 as ceiling.")
    lam = 770e-9
    apd = lam / C / 360 / AS
    print(f"  770 nm: 1 deg = {apd:.3f} as.")
    T = {"3sig@0.35 (motivating lower edge)": T_LO / Z3,
         "3sig@0.90 (motivating upper edge)": T_HI / Z3,
         "95% excl. of tau_c >= 0.35 as": T_LO / Z95}
    for k, v in T.items():
        print(f"    {k:36s}: total sigma <= {v:.3f} as = {v/apd:.4f} deg   "
              f"(vs current 6.3 as: x{ATTOCLOCK_NOW/v:.0f})")
    tgt = T["95% excl. of tau_c >= 0.35 as"]
    print(f"  Bringing the attoclock ceiling down to 0.35 as still needs sigma <= {tgt:.3f} as, x{ATTOCLOCK_NOW/tgt:.0f}.")
    print("  Intensity scale <= 0.27%, theory <= 0.017 deg, data x~650: UNCHANGED in magnitude.")
    check(abs(tgt - 0.213) < 0.002, "95% exclusion of tau_c >= 0.35 as still needs 0.213 as")
    return T


def margolus_levitin():
    print("\n=== Margolus-Levitin, using energy above the ground state (h nu) ===")
    def tau_ml(E):
        return np.pi * HBAR / (2.0 * E) / AS
    def E_ml(t):
        return np.pi * HBAR / (2.0 * t * AS)
    e_lo, e_hi = E_ml(T_HI), E_ml(T_LO)
    print(f"  tau_ML = pi hbar / (2 <E-E0>), <E-E0> = h nu.")
    print(f"  A complete bound-to-free orthogonalization in time tau_c requires")
    print(f"    h nu >= {e_hi:.0f} eV (0.35 as) or {e_lo:.0f} eV (0.90 as).")
    print(f"  H2 experiment (STAGE52): E_kin = {EK_H2:.0f} eV, h nu = {HV_H2:.0f} eV.")
    print(f"    tau_ML(E_kin={EK_H2:.0f} eV) = {tau_ml(EK_H2):.3f} as")
    print(f"    tau_ML(h nu={HV_H2:.0f} eV) = {tau_ml(HV_H2):.3f} as  (thresholds move down; still > 0.90 as).")
    print("  Using the correct, larger energy shortens the speed-limit bound and still forbids")
    print("  a 0.35-0.9 as complete orthogonalization at the motivating measurement.")
    check(tau_ml(HV_H2) > T_HI, "tau_ML at the H2 photon energy still exceeds 0.90 as")
    return dict(E_035=e_hi, E_090=e_lo, t_ml_hv=tau_ml(HV_H2), t_ml_ek=tau_ml(EK_H2))


def make_figure(prec):
    print("\n=== Figure ===")
    E = np.logspace(np.log10(10), np.log10(20000), 400)
    fig, (ax0, ax1) = plt.subplots(
        2, 1, figsize=(8.2, 8.0), sharex=True,
        gridspec_kw={"height_ratios": [1, 1.15], "hspace": 0.08},
    )
    ax0.plot(E, [tg_allpass(e, T_LO) * 1000 for e in E], color="#1f4e79", lw=2.2,
             label=r"all-pass $\tau_g$, $\tau_c=0.35$ as")
    ax0.plot(E, [tg_allpass(e, T_HI) * 1000 for e in E], color="#c45911", lw=2.2,
             label=r"all-pass $\tau_g$, $\tau_c=0.90$ as")
    ax0.axhline(0, color="0.4", lw=0.8)
    for tc, col in ((T_LO, "#1f4e79"), (T_HI, "#c45911")):
        ax0.axvline(2 * HBAR / (tc * AS), color=col, ls=":", lw=1.0, alpha=0.8)
    ax0.set_xscale("log")
    ax0.set_xlim(20, 20000)
    ax0.set_ylim(-80, 1000)
    ax0.set_ylabel(r"signed group delay $\tau_g(E)$  (zs)")
    ax0.set_title("All-pass release signature (UHP-analytic kernel), motivating range")
    ax0.legend(loc="upper right", fontsize=8, framealpha=0.92)
    ax0.grid(True, which="both", alpha=0.25)
    ax0.annotate("delay (slow electron later)", xy=(30, 700), fontsize=8, color="0.25")

    ax1.plot(E, [S_mag(e, T_LO) * 1000 for e in E], color="#1f4e79", lw=2.2,
             label=r"all-pass $|S|$, $\tau_c=0.35$ as")
    ax1.plot(E, [S_mag(e, T_HI) * 1000 for e in E], color="#c45911", lw=2.2,
             label=r"all-pass $|S|$, $\tau_c=0.90$ as")
    ax1.plot(E, [S_minphase(e, T_LO) * 1000 for e in E], color="#1f4e79", lw=1.2,
             ls="--", alpha=0.7, label=r"excluded min-phase $S$, $0.35$ as")
    ax1.plot(E, [S_minphase(e, T_HI) * 1000 for e in E], color="#c45911", lw=1.2,
             ls="--", alpha=0.7, label=r"excluded min-phase $S$, $0.90$ as")
    for tc, col in ((T_LO, "#1f4e79"), (T_HI, "#c45911")):
        ax1.axvline(2 * HBAR / (tc * AS), color=col, ls=":", lw=1.0, alpha=0.8)
    ax1.axvspan(5000, 12800, color="#2e7d32", alpha=0.10, label="LCLS-II-HE 5–12.8 keV")
    ax1.axvline(9000, color="#6a1b9a", ls="-.", lw=1.2, alpha=0.8,
                label="EuXFEL 9 keV attosecond pulses")
    ax1.axvspan(1770, 12400, color="#0277bd", alpha=0.06,
                label="SwissFEL Aramis 1.77–12.4 keV")
    ax1.set_xscale("log")
    ax1.set_xlim(20, 20000)
    ax1.set_ylim(0, 980)
    ax1.set_xlabel(r"fast-line kinetic energy $E$ (eV), vs a 10 eV slow line")
    ax1.set_ylabel(r"$|S|=|\delta(10\,\mathrm{eV})-\delta(E)|$  (zs)")
    ax1.legend(loc="upper left", fontsize=7.5, framealpha=0.92)
    ax1.grid(True, which="both", alpha=0.25)
    ax1.text(2 * HBAR / (T_HI * AS), 20, r"$E_{1/2}(0.90\,\mathrm{as})$",
             color="#c45911", fontsize=8, ha="right", va="bottom", rotation=90)
    ax1.text(2 * HBAR / (T_LO * AS), 20, r"$E_{1/2}(0.35\,\mathrm{as})$",
             color="#1f4e79", fontsize=8, ha="right", va="bottom", rotation=90)
    fig.tight_layout()
    for path in (FIG, PAPER_FIG):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        fig.savefig(path, dpi=150)
        print(f"  wrote {path}")
        check(os.path.isfile(path), f"signature figure written: {path}")
    plt.close(fig)


def main():
    sign_and_causality_checks()
    allpass_shape()
    p = precision_table()
    energy_pairs(p)
    shape_discrimination()
    two_population_deficit()
    attoclock_incoherent()
    margolus_levitin()
    make_figure(p)
    print("\nALL PASS" if not FAILS else f"\n{len(FAILS)} FAIL(S): {FAILS}")
    return 0 if not FAILS else 1


if __name__ == "__main__":
    raise SystemExit(main())
