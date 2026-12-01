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

    # VECTOR-EXTRACTED (2026-11-30, superseding the 300-dpi pixel read of the
    # first version): Fig. 3 of the accepted manuscript, NSF PAR
    # https://par.nsf.gov/servlets/purl/10094702 p.2, is embedded as vector paths.
    # extract_sainadh_fig3_vector.py -> data/sainadh2019_fig3_vector.csv.
    # Values land on 0.01-deg steps (e.g. 10.87, err 1.417 vs text 10.87 +- 1.42),
    # i.e. the plotted numbers themselves.  Bars = standard errors (Methods).
    #        I(1e14)  exp    sig    theory  sig_th  (theory = Coulomb TDSE at same I;
    #                                                 at 1.65 the mean of groups 1 and 2)
    data = np.array([
        [1.65, 13.55, 1.813, 13.71, 0.21],   # C1 13.83(22), C2 13.59(19)
        [1.85,  9.05, 2.170, 13.14, 0.21],   # C1
        [1.95, 10.87, 1.417, 12.38, 0.20],   # C1; text: 10.87 +- 1.42
        [2.65,  8.95, 2.180,  9.74, 0.14],   # C2
        [3.00,  9.88, 1.937, 10.24, 0.21],   # C1
        [3.30,  8.28, 1.869,  8.98, 0.18],   # C1
        [3.40,  8.78, 1.795,  8.63, 0.16],   # C2
        [3.60,  3.88, 1.682,  8.65, 0.18],   # C2
        [3.90,  6.58, 1.581,  7.70, 0.14],   # C2
    ])
    # All Coulomb TDSE points (both groups), for the smooth curve used in the
    # intensity-scale nuisance:  (I, theta)
    coul = np.array([[1.00, 16.14], [1.20, 15.43], [1.40, 14.07], [1.65, 13.83],
                     [1.85, 13.14], [1.95, 12.38], [3.00, 10.24], [3.30, 8.98],
                     [1.65, 13.59], [2.65, 9.74], [3.40, 8.63], [3.60, 8.65],
                     [3.90, 7.70]])
    yuk = np.array([0.04, -0.01, -0.06, 0.11, 0.12, 0.13, -0.10, -0.07,
                    -0.10, 0.02, 0.03, 0.07, 0.02, 0.00, 0.04])   # Yukawa, deg
    check(abs(data[2, 1] - 10.87) < 0.01 and abs(data[2, 2] - 1.42) < 0.01,
          "vector extraction reproduces the quoted 10.87(1.42) deg point")
    check(np.max(np.abs(yuk)) < 0.25, f"Yukawa offsets max |{np.max(np.abs(yuk)):.2f}| deg < 0.25 deg (paper's bound basis)")
    I, ex, sx, th, sth = data.T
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
    m = I != 3.60
    rb2 = np.sum(wts[m] * r[m]) / np.sum(wts[m]); sb2 = np.sqrt(1 / np.sum(wts[m]))
    print(f"  without the I=3.60 point: {rb2:+.2f} +- {sb2:.2f} deg = {rb2*as_per_deg:+.1f} +- {sb2*as_per_deg:.1f} as")

    # Intensity-scale nuisance (CITED, Sainadh thesis 2018 Sec. 4.7: the in situ
    # intensity technique "typically suffers from 10% error").  Common scale
    # I_true = I_nom (1+u), Gaussian prior sigma_u = 0.10 (ASSUMED fully correlated).
    pc = np.polyfit(np.log(coul[:, 0]), np.log(coul[:, 1]), 2)
    f = lambda x: np.exp(np.polyval(pc, np.log(x)))
    us = np.linspace(-0.3, 0.3, 1201)
    prof = []
    for u in us:
        rr = ex - (th + f(I * (1 + u)) - f(I))
        mu = np.sum(wts * rr) / np.sum(wts)
        prof.append((np.sum(((rr - mu) / s) ** 2) + (u / 0.10) ** 2, mu, u))
    prof = np.array(prof)
    k = np.argmin(prof[:, 0])
    # profile likelihood in the delay: scan tau_deg, minimise over u
    tgp = np.linspace(-6, 6, 2401)
    Rm = ex[None, :] - (th[None, :] + f(I[None, :] * (1 + us[:, None])) - f(I)[None, :])
    chi = (((Rm[None, :, :] - tgp[:, None, None]) / s) ** 2).sum(-1) + (us[None, :] / 0.10) ** 2
    pl = chi.min(1); pl -= pl.min()
    tbest = tgp[np.argmin(pl)]
    inside = tgp[pl < 1.0]
    sig_u = (inside.max() - inside.min()) / 2
    print(f"  with 10% intensity-scale nuisance: best u = {prof[k,2]:+.3f}, delay = {tbest:+.2f} deg"
          f" (+-{sig_u:.2f}) = {tbest*as_per_deg:+.1f} +- {sig_u*as_per_deg:.1f} as")
    ul = tgp[(pl < 2.71) & (tgp > 0)]
    ub_prof = ul.max() * as_per_deg if len(ul) else 0.0
    print(f"  profile-likelihood one-sided 95% upper limit on a delay: {ub_prof:.1f} as")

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
        dchi = float(np.interp(t / AS / as_per_deg, tgp, pl) - np.interp(0.0, tgp, pl))
        print(f"  profile Delta chi2(tau_c={t/AS:.3f} as vs 0) = {dchi:+.2f}  (not excluded if < 3.84)")
        check(dchi < 3.84, f"tau_c={t/AS:.3f} as not excluded by the attoclock data")
    infl = max(1.0, np.sqrt(chifit / (n - 1)))
    b_naive = max(0.0, rbar * as_per_deg + 1.645 * sig_as)
    b_sens = 1.645 * max(sig_as * infl, sig_u * as_per_deg)   # sensitivity bound, mean set to 0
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
    return b_sens, res, rbar * as_per_deg, max(sig_as, sig_u * as_per_deg)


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


# ======================================================== T5 H2 angle slope vs TDSE
def test_h2_vs_tdse():
    print("\n=== T5. H2 birth-delay slope vs correlated TDSE (Grundmann thesis 2022, Fig. 12.4C/12.5C) ===")
    import csv, os
    here = os.path.dirname(os.path.abspath(__file__))
    rows = list(csv.DictReader(open(os.path.join(here, "data", "grundmann2022_fig12_vector.csv"))))
    A0 = 5.29177210544e-11              # m, CODATA (CITED, l.61)
    out = {}
    # (fig, v_ph/c from caption, TDSE series, model series, systematic wedge slopes zs)
    for fig, vph, red, blk, wedge in (("12.4C", 0.027, "TDSE_red5", "model_black3", (334, 563)),
                                      ("12.5C", 0.028, "TDSE_red3", "model_black4", (238, 482))):
        conv = 1.4 * A0 / (vph * C) / 1e-21   # zs per unit cos(alpha0), caption Eq. 6.18
        E = np.array([[float(r["cos_beta"]), float(r["cos_alpha0"]), float(r["err_cos_alpha0"])]
                      for r in rows if r["fig"] == fig and r["series"] == "exp"])
        T = np.array(sorted([[float(r["cos_beta"]), float(r["cos_alpha0"])]
                             for r in rows if r["fig"] == fig and r["series"] == red]))
        x, y, sy = E.T

        def wfit(yy):
            A = np.vstack([np.ones_like(x), x]).T / sy[:, None]
            cov = np.linalg.inv(A.T @ A)
            pp = cov @ A.T @ (yy / sy)
            return pp, np.sqrt(np.diag(cov)), np.sum(((yy - pp[0] - pp[1] * x) / sy) ** 2)
        p, e, chi = wfit(y)
        tdse_slope = np.polyfit(T[:, 0], T[:, 1], 1)[0] * conv
        pr, er, chir = wfit(y - np.interp(x, T[:, 0], T[:, 1]))
        d, sd_bar = pr[1] * conv, er[1] * conv
        syst = (wedge[1] - wedge[0]) / 2
        sd_tot = np.sqrt(36.0 ** 2 + 32.0 ** 2 + syst ** 2)  # Stage 52 stat & fit-model (CITED repo) + wedge
        print(f"  {fig}: exp slope {p[1]*conv:.0f} +- {e[1]*conv:.0f} zs (chi2 {chi:.1f}/13); TDSE slope {tdse_slope:.0f} zs;"
              f" R/c model 247 zs")
        print(f"     PREDICTION (release angle term): residual slope d = 0 if no extra term; repo bound |d| < 425 zs")
        print(f"     residual vs TDSE: d = {d:+.0f} +- {sd_bar:.0f} zs (thesis bars);  systematic wedge {wedge[0]}-{wedge[1]} zs"
              f" -> +-{syst:.0f};  total +-{sd_tot:.0f} zs -> {d/sd_tot:.1f} sigma")
        lo, hi = d - 1.96 * sd_tot, d + 1.96 * sd_tot
        print(f"     95% interval for d: [{lo:.0f}, {hi:.0f}] zs  ->  |d| < {max(abs(lo), abs(hi)):.0f} zs")
        check(wedge[0] <= tdse_slope <= wedge[1], f"{fig}: TDSE slope lies inside the systematic wedge")
        out[fig] = (d, sd_tot, max(abs(lo), abs(hi)))
    return out


def main():
    b, res, mu, sg = test_attoclock()
    test_co_stereo()
    test_absolute_chain()
    test_hysteresis()
    h2 = test_h2_vs_tdse()
    print("\n=== Combined status of a universal tau_c (ASSUMED transfer A1-A4) ===")
    print("  repo (cdd9855) helium: phase excludes >= 9.3 as; group excludes 6.3-251 as")
    print(f"  T1 attoclock (E~0 at birth): excludes tau_c > {b:.1f} as in BOTH conventions,"
          " including the group-convention gap above 251 as")
    print(f"  T5: H2 angle residual vs correlated TDSE: |d| < {h2['12.4C'][2]:.0f} zs (fast electron), "
          f"{h2['12.5C'][2]:.0f} zs (two-electron wave), 95%")
    print("  window lower edge (reading ii) moves from 425 zs to the T5 bound; upper edge 0.9 as unchanged")
    print("  window: ALLOWED, untested")
    need = WINDOW[0] / AS / 3
    print(f"  3-sigma detection of tau_c=0.425 as needs sigma <= {need:.2f} as = {need/7.13:.3f} deg"
          f" (now {sg:.1f} as incl. 10% intensity scale)  -> factor {sg/need:.0f}")
    print("\nALL PASS" if not FAILS else f"\n{len(FAILS)} FAIL(S)")


if __name__ == "__main__":
    main()
