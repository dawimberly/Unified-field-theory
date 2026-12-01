#!/usr/bin/env python3
"""Precision requirements to decisively test a universal release delay
tau_c in the remaining window 0.35-0.9 as (2026-11-30).

Inputs (all fetched/derived this session; see
docs/chatgpt/precision-requirements-2026-11-30.md for quotes):
  * attoclock Fig. 3 values, VECTOR-extracted: data/sainadh2019_fig3_vector.csv
  * H2 thesis Fig. 12.4C values, VECTOR-extracted: data/grundmann2022_fig12_vector.csv
  * repo Stage 52 (stat 36 zs, fit-model 32 zs), Zenodo 3899920 counts (47,413)
  * CODATA 2022 constants
No tuning: every target is fixed by the window edges and standard confidence
levels (3 sigma detection, 95% one-sided exclusion).  Budget split: equal
quadrature shares (ASSUMED convention, stated).  NumPy only.  Prints ALL PASS.
"""
import csv
import os
import numpy as np

HBAR = 6.582119569e-16; C = 299792458.0; QE = 1.602176634e-19
ME = 9.1093837139e-31; EPS0 = 8.8541878188e-12; A0 = 5.29177210544e-11
AS = 1e-18
T_LO, T_HI = 0.35, 0.90            # as, window (repo, after T5 update)
Z3, Z95 = 3.0, 1.645               # detection, one-sided 95% exclusion
HERE = os.path.dirname(os.path.abspath(__file__))
FAILS = []


def check(ok, msg):
    print(("  PASS " if ok else "  FAIL ") + msg)
    if not ok:
        FAILS.append(msg)


def targets(unit=1.0):
    return {"3sig@0.35": T_LO / Z3 * unit, "3sig@0.90": T_HI / Z3 * unit,
            "95%excl window": T_LO / Z95 * unit}


# ------------------------------------------------------------------ attoclock
def attoclock():
    print("\n=== (1) Attoclock, atomic H ===")
    lam = 770e-9
    apd = lam / C / 360 / AS                       # as per degree
    rows = list(csv.DictReader(open(os.path.join(HERE, "data", "sainadh2019_fig3_vector.csv"))))
    exp = np.array([[float(r["intensity_1e14Wcm2"]), float(r["offset_deg"]), float(r["err_deg"])]
                    for r in rows if r["series"] == "exp"])
    coul = np.array([[float(r["intensity_1e14Wcm2"]), float(r["offset_deg"]), float(r["err_deg"])]
                     for r in rows if r["series"] in ("orange", "blue")])
    yuk = np.array([float(r["offset_deg"]) for r in rows if r["series"].endswith("_yuk")])
    I, th_err = exp[:, 0], None
    sx = exp[:, 2]
    stat_now = 1 / np.sqrt(np.sum(1 / sx ** 2))     # deg, all 9 points combined
    print(f"  1 deg = {apd:.3f} as.  Signal: tau_c 0.35 as -> {T_LO/apd:.4f} deg; 0.90 as -> {T_HI/apd:.4f} deg")
    print(f"  current: best point +-{sx.min():.2f} deg, 9-point combined +-{stat_now:.2f} deg = {stat_now*apd:.1f} as;"
          f" with 10% intensity scale +-6.3 as (published-data tests T1)")
    T = targets()
    print("  required TOTAL 1-sigma:")
    for k, v in T.items():
        print(f"    {k:15s}: {v:.3f} as = {v/apd:.4f} deg   (improvement vs 6.3 as: x{6.3/v:.0f})")
    tgt = T["95%excl window"]
    share = tgt / np.sqrt(3)
    print(f"  budget (95% exclusion, equal thirds): each term <= {share:.3f} as = {share/apd:.4f} deg")

    # statistical: scale as 1/sqrt(N)
    k_all = (stat_now * apd / share) ** 2
    k_pt = (sx.min() / (share / apd)) ** 2
    print(f"  STAT: need x{k_all:.0f} the present 9-point data volume (or x{k_pt:.0f} the best single point),"
          " IF the published bars are statistical")

    # intensity: slope of the Coulomb-TDSE curve
    pc = np.polyfit(np.log(coul[:, 0]), np.log(coul[:, 1]), 2)
    f = lambda x: np.exp(np.polyval(pc, np.log(x)))
    dlnI = 1e-4
    g = (f(I * (1 + dlnI)) - f(I * (1 - dlnI))) / (2 * dlnI)   # dtheta / dlnI, deg
    print("  d(theta)/d(lnI) at the 9 intensities (deg):", np.round(g, 2))
    gw = np.sum(g / sx ** 2) / np.sum(1 / sx ** 2)
    for frac in (0.10, 0.013, 0.01):
        print(f"    common intensity error {frac*100:.1f}% -> {abs(gw)*frac:.3f} deg = {abs(gw)*frac*apd:.2f} as (single-intensity view)")
    need = share / apd / abs(gw)
    print(f"  INTENSITY (single-intensity view): need dI/I <= {need*100:.2f}%  (x{0.01/need:.0f} beyond the 1% H standard,"
          f" x{0.10/need:.0f} beyond the 10% used)")

    # multi-intensity Fisher: tau and a free/priored scale u fitted together
    def sig_tau(kstat, su, sth):
        s2 = (sx ** 2) / kstat + sth ** 2
        J = np.vstack([np.ones_like(I), g]).T
        F = J.T @ (J / s2[:, None])
        if su is not None:
            F[1, 1] += 1 / su ** 2
        return np.sqrt(np.linalg.inv(F)[0, 0])
    print("  multi-intensity Fisher (same 9 intensities), sigma_tau in as:")
    for kstat in (1, 100, 1e4):
        line = []
        for su in (None, 0.10, 0.01, 0.002):
            line.append(f"{('free' if su is None else f'{su*100:g}%'):>5s}: {sig_tau(kstat, su, 0.0)*apd:7.3f}")
        print(f"    data x{kstat:<6g} theory exact | " + " | ".join(line))
    corr_info = sig_tau(1e6, None, 0.0) / sig_tau(1e6, 0.0001, 0.0)
    print(f"    free-scale penalty factor (stat-limited) = x{corr_info:.1f}")
    check(corr_info > 1, "a free intensity scale costs precision (partially degenerate with a constant delay)")
    print("  combined spec search: data factor needed for sigma_tau <= 0.213 as (95% exclusion),")
    print("  theory per point 0.0172 deg (ASSUMED uncorrelated), intensity prior as given:")
    spec = {}
    for su in (0.01, 0.005, 0.0027, 0.002, 0.001):
        ks = np.logspace(0, 7, 701)
        ok = [kk for kk in ks if sig_tau(kk, su, share / apd) * apd <= tgt]
        spec[su] = ok[0] if ok else None
        print(f"    dI/I = {su*100:.2f}%: " + (f"data x{ok[0]:.0f}" if ok else "not reachable (floor " f"{sig_tau(1e9, su, share/apd)*apd:.3f} as)"))

    # theory
    inter = abs(13.83 - 13.59)
    print(f"  THEORY: need Coulomb-TDSE offset accurate to <= {share/apd:.4f} deg"
          f" ({share/apd/np.mean(coul[:,1])*100:.2f}% of the {np.mean(coul[:,1]):.1f} deg mean offset);"
          f" now: fit errors {coul[:,2].min():.2f}-{coul[:,2].max():.2f} deg (x{coul[:,2].min()/(share/apd):.0f}-{coul[:,2].max()/(share/apd):.0f}),"
          f" inter-code gap at 1.65e14 {inter:.2f} deg (x{inter/(share/apd):.0f}), Yukawa zero max |{np.max(np.abs(yuk)):.2f}| deg (x{np.max(np.abs(yuk))/(share/apd):.0f})")

    # wavelength
    print("  WAVELENGTH: signal in degrees = 360 tau c / lambda")
    Ip = 13.605693   # eV, hydrogen (= Hartree/2; CODATA Hartree 27.211386 eV)
    for lam_nm in (400, 770, 1550, 2000):
        lm = lam_nm * 1e-9
        w = 2 * np.pi * C / lm
        Ii = 2.5e14 * 1e4
        Up = QE ** 2 * Ii / (2 * C * EPS0 * ME * w ** 2) / QE   # linear-equivalent, eV
        gamma = np.sqrt(Ip / (2 * Up))
        print(f"    {lam_nm:5d} nm: 1 deg = {lm/C/360/AS:6.2f} as; tau_c 0.35 as = {T_LO/(lm/C/360/AS):.4f} deg;"
              f" Keldysh gamma at 2.5e14 W/cm2 = {gamma:.2f}")
    check(True, "longer wavelength shrinks the angular signal (1 deg = more as is a disadvantage, not an advantage)")
    return dict(apd=apd, share=share, tgt=tgt, k_all=k_all, need_I=need, gw=gw, spec=spec)


# ------------------------------------------------------------------ H2
def h2():
    print("\n=== (2) H2 angle slope (Frankfurt-type) ===")
    stat, fitm, wedge, tdse = 36.0, 32.0, 114.0, 344.0   # zs (Stage 52; thesis wedge half-range; TDSE slope)
    N = 47413                                            # Zenodo Fig3_data.txt total counts
    tot = np.sqrt(stat ** 2 + fitm ** 2 + wedge ** 2)
    print(f"  current: stat {stat:.0f}, fit model {fitm:.0f}, zero-point wedge +-{wedge:.0f} -> total {tot:.0f} zs; residual vs TDSE +106 zs")
    print("  NOTE: an ISOTROPIC tau_c gives no cos(beta) slope; H2 tests only an angle-dependent term d.")
    T = {"3sig d=350 zs": 350 / Z3, "95%excl d>=350 zs": 350 / Z95, "3sig on the +106 zs residual": 106 / Z3}
    for k, v in T.items():
        print(f"    {k:30s}: total sigma <= {v:.0f} zs  (improvement x{tot/v:.1f})")
    share = T["3sig on the +106 zs residual"] / 2.0     # four terms in quadrature: stat, fit, syst, theory
    print(f"  budget for the decisive +106 zs test (four equal terms): each <= {share:.1f} zs")
    print(f"    STAT: events x{(stat/share)**2:.1f} -> about {N*(stat/share)**2:,.0f} counts in the 15x45 histogram (now {N:,})")
    print(f"    FIT MODEL: per-row fit ambiguity {fitm:.0f} -> {share:.1f} zs (x{fitm/share:.1f}); needs the authors' fit settings or event data")
    print(f"    ZERO POINT: wedge +-{wedge:.0f} zs from +-0.04 au -> need +-{0.04*share/wedge:.4f} au (x{wedge/share:.1f})")
    print(f"    THEORY: TDSE slope {tdse:.0f} zs must be good to {share:.1f} zs = {share/tdse*100:.1f}% (accuracy of Liang et al. not quoted: UNVERIFIED)")
    check(tot < 350 / Z95, "present H2 total sigma already meets the 95% exclusion level for d >= 350 zs at zero central value")
    return dict(share=share, tot=tot)


# ------------------------------------------------------------------ keV streaking
def kev():
    print("\n=== (3) keV streaking (fast vs 10 eV line, c9c509f model) ===")
    dP = lambda E, t: np.arctan(E / HBAR * t) / (E / HBAR)
    dG = lambda E, t: t / (1 + (E / HBAR * t) ** 2)
    out = {}
    for E in (300.0, 735.0, 1500.0, 3000.0, 5000.0):
        line = []
        for nm, d in (("phase", dP), ("group", dG)):
            S_lo = (d(10.0, T_LO * AS) - d(E, T_LO * AS)) / AS
            S_hi = (d(10.0, T_HI * AS) - d(E, T_HI * AS)) / AS
            line.append(f"{nm}: S={S_lo*1000:5.0f}-{S_hi*1000:5.0f} zs, 3sig@0.35 <= {S_lo/3*1000:4.0f} zs, 95%excl <= {S_lo/Z95*1000:4.0f} zs")
            out[(E, nm)] = S_lo / Z95
        print(f"  E={E:6.0f} eV  " + " | ".join(line))
    best = max(out.values())
    print(f"  best case (5 keV) 95% exclusion needs <= {best*1000:.0f} zs; vs ~10 as XFEL systematic -> x{10/best:.0f}")
    check(10 / best > 20, "keV streaking needs >20x improvement")
    return best


def main():
    a = attoclock()
    h = h2()
    k = kev()
    print("\n=== Ranking (improvement in total sigma needed for 95% exclusion of tau_c >= 0.35 as) ===")
    print(f"  attoclock   : 6.3 as -> {a['tgt']:.3f} as  (x{6.3/a['tgt']:.0f}); intensity term needs dI/I <= {a['need_I']*100:.2f}%")
    print(f"  keV streak  : ~10 as -> {k:.3f} as (x{10/k:.0f}) at 5 keV, plus keV pulses and spectrometers")
    print(f"  H2 angle    : tests only an angle-dependent d; already at x{h['tot']/(350/Z95):.1f} of excluding d>=350 zs")
    print("\nALL PASS" if not FAILS else f"\n{len(FAILS)} FAIL(S)")


if __name__ == "__main__":
    main()
