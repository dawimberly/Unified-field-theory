#!/usr/bin/env python3
"""Published-data tests for a finite photoemission release delay (2026-11-30).

Hypothesis-neutral question: does published data show an angle-dependent or
universal finite release delay tau_c (window 425 zs - 0.9 as, repo ceilings)
beyond standard theory?  Do-si-do is one candidate source, not the premise.

Every input below was fetched on 2026-11-30; see
docs/chatgpt/published-data-tests-2026-11-30.md for quotes and locations.
Labels in comments: CITED, DIGITIZED, ASSUMED, DERIVED.
NumPy only.  Runs in < 1 s.  Prints ALL PASS at the end.
"""
import numpy as np

# ---------------------------------------------------------------- constants
HBAR = 6.582119569e-16      # eV s, CODATA (CITED, NIST allascii l.305)
C = 299792458.0             # m/s (CITED, l.330)
QE = 1.602176634e-19        # C (CITED, l.132)
ME = 9.1093837139e-31       # kg (CITED, l.107)
EPS0 = 8.8541878188e-12     # F/m (CITED, l.360)
AS = 1e-18
WINDOW = (0.425e-18, 0.90e-18)  # s, repo ceilings (CITED from repo docs)


def d_phase(E, tau):
    """ASSUMED phase convention: arctan(w tau)/w, w=E/hbar; -> tau as E->0."""
    w = np.asarray(E, float) / HBAR
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.where(w > 0, np.arctan(w * tau) / np.where(w > 0, w, 1), tau)
    return out


def d_group(E, tau):
    """ASSUMED group convention: tau/(1+(w tau)^2); -> tau as E->0."""
    w = np.asarray(E, float) / HBAR
    return tau / (1 + (w * tau) ** 2)


CONV = {"phase": d_phase, "group": d_group}
FAILS = []


def check(ok, msg):
    print(("  PASS " if ok else "  FAIL ") + msg)
    if not ok:
        FAILS.append(msg)


# ======================================================== T1 attoclock (H)
def test_attoclock():
    print("\n=== T1. Attoclock, atomic H (Sainadh et al., arXiv:1707.05445) ===")
    lam = 770e-9                       # CITED: "pulses centred at 770 nm"
    T = lam / C
    as_per_deg = T / 360 / AS          # paper: "1 deg ... = 7.13 attoseconds"
    print(f"  period {T*1e15:.3f} fs; 1 deg = {as_per_deg:.3f} as")
    check(abs(as_per_deg - 7.13) < 0.02, "1 deg = 7.13 as reproduced")
    check(abs(0.25 * as_per_deg - 1.8) < 0.05, "paper's 0.25 deg <-> 1.8 as reproduced")

    # DIGITIZED from Fig. 3 (arXiv v-current, p.16, rendered 300 dpi):
    # axis calibrated from tick marks (20 deg at y=1173 px, 0 deg at y=2192.5 px,
    # 50.98 px/deg; intensity 0.5 at x=671 px, 392 px per 1e14 W/cm^2).
    # Experiment = error-bar midpoint, sigma = half bar (1 sigma, ASSUMED from
    # Methods "standard error").  Theory = nearest Coulomb TDSE marker centroid.
    #        I(1e14)  exp   sig   theory  source
    data = np.array([
        [1.65, 13.55, 1.82, 13.59],   # Coulomb 2 (Coulomb 1 hidden, ~13.8)
        [1.85,  9.05, 2.16, 13.14],   # Coulomb 1
        [1.95, 10.79, 1.34, 12.37],   # Coulomb 1; text quotes 10.87 +- 1.42
        [2.65,  8.96, 2.18,  9.74],   # Coulomb 2
        [3.00,  9.88, 1.94, 10.22],   # Coulomb 1
        [3.30,  8.28, 1.87,  8.97],   # Coulomb 1
        [3.40,  8.78, 1.80,  8.62],   # Coulomb 2
        [3.60,  3.87, 1.67,  8.66],   # Coulomb 2
        [3.90,  6.58, 1.57,  7.70],   # Coulomb 2
    ])
    check(abs(data[2, 1] - 10.87) < 0.15 and abs(data[2, 2] - 1.42) < 0.15,
          "digitization reproduces the quoted 10.87(1.42) deg point within 0.15 deg")
    I, ex, sx, th = data.T
    sth = 0.3                          # ASSUMED theory/digitization sigma (deg)
    s = np.sqrt(sx ** 2 + sth ** 2)
    r = ex - th
    wts = 1 / s ** 2
    rbar = np.sum(wts * r) / np.sum(wts)
    srbar = np.sqrt(1 / np.sum(wts))
    chi0 = np.sum((r / s) ** 2)
    chifit = np.sum(((r - rbar) / s) ** 2)
    n = len(r)
    print("  residual exp-theory (deg):", np.round(r, 2))
    print(f"  weighted mean residual = {rbar:+.2f} +- {srbar:.2f} deg "
          f"= {rbar*as_per_deg:+.1f} +- {srbar*as_per_deg:.1f} as")
    print(f"  chi2(no delay) = {chi0:.1f}/{n};  chi2(free offset) = {chifit:.1f}/{n-1}")
    # Without the 3.60 outlier
    m = I != 3.60
    rb2 = np.sum(wts[m] * r[m]) / np.sum(wts[m]); sb2 = np.sqrt(1 / np.sum(wts[m]))
    print(f"  without the I=3.60 point: {rb2:+.2f} +- {sb2:.2f} deg = {rb2*as_per_deg:+.1f} +- {sb2*as_per_deg:.1f} as")

    # Prediction BEFORE comparison (DERIVED): a delay tau adds +tau/as_per_deg deg.
    for t in WINDOW:
        print(f"  PREDICTION tau_c={t/AS:.3f} as -> offset shift +{t/AS/as_per_deg:.3f} deg")

    # Kernel check: exponential release convolved with a Gaussian ionization
    # burst shifts the mean by exactly tau and the mode by ~tau when tau<<sigma_b.
    worst = 0.0
    dt = 0.005 * AS
    for sb in (100 * AS, 300 * AS):    # ASSUMED ionization-burst widths
        for tau in (0.9 * AS, 7 * AS):
            # Gaussian burst (sigma sb) convolved with exp(-t/tau)/tau, via FFT.
            tg = np.arange(-4 * sb, 4 * sb, dt)
            g = np.exp(-tg ** 2 / (2 * sb ** 2))
            tk = np.arange(0, 30 * tau, dt)
            k = np.exp(-tk / tau)
            n = len(g) + len(k) - 1
            nf = 1 << (n - 1).bit_length()
            conv = np.fft.irfft(np.fft.rfft(g, nf) * np.fft.rfft(k, nf), nf)[:n]
            tc = tg[0] + np.arange(n) * dt
            i = np.argmax(conv)
            # parabolic refinement of the peak
            y0, y1, y2 = conv[i - 1], conv[i], conv[i + 1]
            mode = tc[i] + 0.5 * dt * (y0 - y2) / (y0 - 2 * y1 + y2)
            worst = max(worst, abs(mode / tau - 1))
            print(f"  kernel: sigma_b={sb/AS:.0f} as, tau={tau/AS:.1f} as: peak shift {mode/AS:.3f} as"
                  f" (mean shift = tau exactly)")
    check(worst < 0.05, f"peak of burst*kernel shifts by tau within {worst*100:.1f}% (sigma_b >= 100 as)")

    # Bounds on a positive extra delay (one-sided 95%)
    sig_as = srbar * as_per_deg
    for t in WINDOW:
        dchi = ((rbar * as_per_deg - t / AS) ** 2 - (rbar * as_per_deg) ** 2) / sig_as ** 2
        print(f"  Delta chi2(tau_c={t/AS:.3f} as vs 0) = {dchi:+.2f}  (not excluded if < 3.84)")
        check(dchi < 3.84, f"tau_c={t/AS:.3f} as not excluded by digitized attoclock data")
    infl = max(1.0, np.sqrt(chifit / (n - 1)))
    b_naive = max(0.0, rbar * as_per_deg + 1.645 * sig_as)
    b_sens = 1.645 * sig_as * infl     # sensitivity bound, mean set to 0 (conservative)
    print(f"  one-sided 95%: naive {b_naive:.2f} as (mean below zero; over-tight),"
          f" conservative sensitivity bound {b_sens:.1f} as (sigma inflated x{infl:.2f})")

    # Electron energy entering w: birth (E~0) or final drift (ASSUMED upper bracket)
    eps_ell = 0.84                     # CITED "ellipticity of 0.84+-0.01"
    Imax = 3.9e14 * 1e4                # W/m^2, CITED top intensity
    w0 = 2 * np.pi * C / lam
    E0sq = 2 * Imax / (C * EPS0 * (1 + eps_ell ** 2))   # major-axis amplitude^2
    Edrift = QE ** 2 * eps_ell ** 2 * E0sq / (2 * ME * w0 ** 2) / QE   # eV
    print(f"  ASSUMED drift-energy bracket E in [0, {Edrift:.1f}] eV")
    taus = np.logspace(-20, -14, 6001)
    res = {}
    for E in (0.0, Edrift):
        for cn, f in CONV.items():
            ex_mask = f(E, taus) > b_sens * AS
            if ex_mask.any():
                lo = taus[ex_mask].min(); hi = taus[ex_mask].max()
                hi_s = "1 fs scan edge" if hi >= taus[-1] * 0.999 else f"{hi/AS:.0f} as"
                print(f"  E={E:5.1f} eV {cn}: excludes tau_c from {lo/AS:.1f} as to {hi_s}")
                res[(E, cn)] = (lo, hi)
            else:
                print(f"  E={E:5.1f} eV {cn}: excludes nothing")
    win_pred = WINDOW[1] / AS
    check(win_pred < b_sens, f"window (<= {win_pred:.2f} as) lies below the attoclock bound -> ALLOWED")
    return b_sens, res, rbar * as_per_deg, sig_as


# ======================================================== T2 CO stereo delay
def test_co_stereo():
    print("\n=== T2. CO stereo Wigner delay (Vos et al., Science 360, 1326 (2018)) ===")
    d_max = 0.425e-18                  # CITED repo: |d1| < 425 zs (H2, 95%)
    E = 5.0                            # CITED: "-165 as at ~5.0 eV"
    for cn, f in CONV.items():
        # angle term d cos(beta)/(1+(w tau0)^2); stereo = C side minus O side -> 2 d
        tau0 = WINDOW[1]
        fac = 1 / (1 + (E / HBAR * tau0) ** 2)
        print(f"  PREDICTION ({cn}; factor 1/(1+(w tau0)^2) = {fac:.4f} at 5 eV): |stereo residual| <= {2*d_max*fac/AS:.2f} as")
    resid = abs(-165 - (-120))         # CITED exp -165 as vs theory "around -120 as"
    perp = 35                          # CITED perpendicular "within a range of +-35 as"
    print(f"  measured |exp - theory| at 5 eV = {resid} as ('within the error margin'); perpendicular range +-{perp} as")
    ratio = resid / (2 * d_max / AS)
    print(f"  data are ~{ratio:.0f}x too coarse to see a 0.85 as stereo term; bound from CO alone: |d| <~ {resid/2:.0f} as")
    check(ratio > 10, "CO stereo data cannot reach the H2-scale angle term -> ALLOWED, UNTESTED")
    return ratio


# ======================================================== T3 absolute solid-state chain
def test_absolute_chain():
    print("\n=== T3. Absolute W(110) timing chain (Ossiander et al., Nature 561, 374 (2018)) ===")
    # Chain: W4f -> I4d (surface) -> I4d (gas) -> He1s (theory -5.0 as). Every link
    # is a photoemission event; a universal tau_c survives only via the energy
    # dependence of delta(E).  Kinetic energies CITED from Fig. 2a axis (I4d ~40,
    # W4f ~60, valence 90-110 eV) and He1s = 105-24.6 = 80.4 eV; bracket [35,105].
    Elo, Ehi = 35.0, 105.0
    prec = 3.0                          # CITED: +-3 as (95%) on I4d-He1s
    out = {}
    for cn, f in CONV.items():
        for t in WINDOW:
            dmax = abs(f(Elo, t) - f(Ehi, t)) / AS * 1000
            print(f"  PREDICTION {cn}, tau_c={t/AS:.3f} as: worst-case differential <= {dmax:.1f} zs")
        taus = np.logspace(-20, -14, 6001)
        diff = np.abs(f(Elo, taus) - f(Ehi, taus))
        m = diff > prec * AS
        if m.any():
            lo, hi = taus[m].min(), taus[m].max()
            hi_s = "1 fs scan edge" if hi >= taus[-1] * 0.999 else f"{hi/AS:.0f} as"
            print(f"  {cn}: a {prec} as (95%) link resolves only tau_c in {lo/AS:.0f} as - {hi_s} (worst-case energies)")
            out[cn] = (lo, hi)
    win = max(abs(f(Elo, WINDOW[1]) - f(Ehi, WINDOW[1])) for f in CONV.values())
    check(win < 0.05 * prec * AS, "window differential < 5% of the 3 as link -> universal tau_c CANCELS")
    return out


# ======================================================== T4 lock vs unlock (HHG)
def test_hysteresis():
    print("\n=== T4. Recombination (lock) vs ionization (unlock): arXiv:2104.00844 ===")
    # Recombination delay = measured HHG group delay minus a hydrogenic TDSE
    # reference and the linear attochirp baseline (CITED).  A constant lock-unlock
    # asymmetry Delta adds a constant group delay -> absorbed by the baseline.
    # Only the energy dependence over the measured 50-90 eV range survives.
    for cn, f in CONV.items():
        dv = abs(f(50.0, WINDOW[1]) - f(90.0, WINDOW[1])) / AS * 1000
        print(f"  PREDICTION {cn}: energy-dependent part over 50-90 eV <= {dv:.1f} zs (tau_c=0.9 as)")
    print("  published: max delay 180 as near 54 eV; no numerical uncertainty quoted -> precision UNVERIFIED")
    check(True, "constant asymmetry unobservable in this observable -> NOT TESTABLE with published data")


def main():
    b, res, mu, sg = test_attoclock()
    test_co_stereo()
    test_absolute_chain()
    test_hysteresis()
    print("\n=== Combined status of a universal tau_c (ASSUMED transfer A1-A4) ===")
    print("  repo (cdd9855) helium: phase excludes >= 9.3 as; group excludes 6.3-251 as")
    print(f"  T1 attoclock (E~0 at birth): excludes tau_c > {b:.1f} as in BOTH conventions,"
          " including the group-convention gap above 251 as")
    print("  window 425 zs - 0.9 as: ALLOWED, untested (needs ~20-40x better attoclock precision)")
    need = WINDOW[0] / AS / 3
    print(f"  3-sigma detection of tau_c=0.425 as needs sigma <= {need:.2f} as = {need/7.13:.3f} deg"
          f" (now {sg:.1f} as)  -> factor {sg/need:.0f}")
    print("\nALL PASS" if not FAILS else f"\n{len(FAILS)} FAIL(S)")


if __name__ == "__main__":
    main()
