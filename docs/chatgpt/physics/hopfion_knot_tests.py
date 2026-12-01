#!/usr/bin/env python3
"""Hopfion / knotted-soliton "knot locking" tests (2026-12-01).

Standard library only. Every input below was fetched on 2026-12-01 and is quoted
with its source in docs/chatgpt/hopfion-knot-locking-tests.md. Nothing is tuned
except where a line says FITTED (an overall scale), and look-elsewhere effects
are estimated by Monte Carlo with a fixed seed.

Run:  python3 docs/chatgpt/physics/hopfion_knot_tests.py
"""
import itertools
import math
import random

random.seed(20261201)
HR = "-" * 78

# ---------------------------------------------------------------------------
# CITED inputs
# ---------------------------------------------------------------------------
# Sutcliffe, "Knots in the Skyrme-Faddeev model", Proc. R. Soc. A 463 (2007) 3001,
# arXiv:0705.1468, Table 2 (energies in units with Ward's conjectured bound E>=Q^{3/4}).
SUTCLIFFE = [  # (Q, type, E)
    (1, "A1,1", 1.204), (2, "A2,1", 1.967), (3, "Ae3,1", 2.754), (4, "A2,2", 3.445),
    (5, "L1,1/1,2", 4.095), (6, "L1,1/2,2", 4.650), (7, "K3,2", 5.242),
    (8, "L1,1/3,3", 5.821), (8, "K3,2", 5.824), (9, "L2,2,2/1,1,1", 6.360),
    (9, "K3,2", 6.385), (10, "L2,2,2/1,1,2", 6.905), (10, "L2,2/3,3", 6.923),
    (10, "K3,2", 6.973), (11, "L2,2,2/1,2,2", 7.391), (11, "K5,2", 7.502),
    (11, "L2,2/3,4", 7.533), (11, "K3,2", 7.614), (12, "L2,2,2/2,2,2", 7.833),
    (12, "K4,3", 7.857), (12, "K5,2", 8.070), (12, "L2,2/4,4", 8.093),
    (13, "K4,3", 8.272), (13, "X13", 8.462), (13, "K5,2", 8.574), (13, "L3,3/3,4", 8.633),
    (14, "K4,3", 8.761), (14, "K5,3", 8.807), (14, "K5,2", 9.124), (15, "X15", 9.290),
    (15, "L4,4,4/1,1,1", 9.404), (15, "K5,3", 9.408), (16, "X16", 9.769),
]
REL_ACC = 0.001     # Sutcliffe: relative energies accurate to "around 0.1%"
C_VK = (3.0 / 16.0) ** 0.375   # proved bound E >= c Q^{3/4}, c = (3/16)^{3/8} ~ 0.534

# Morningstar & Peardon, PRD 60 (1999) 034509, hep-lat/9901004, Table (continuum r0*m_G):
# (label, value, stat, syst)
MP99 = [("0++", 4.21, .11, .04), ("2++", 5.85, .02, .06), ("0-+", 6.33, .07, .06),
        ("0*++", 6.50, .44, .07), ("1+-", 7.18, .04, .07), ("2-+", 7.55, .03, .08),
        ("3+-", 8.66, .04, .09), ("0*-+", 8.88, .11, .09), ("3++", 8.99, .04, .09),
        ("1--", 9.40, .06, .09), ("2*-+", 9.50, .04, .09), ("2--", 9.59, .04, .10),
        ("3--", 10.06, .21, .10), ("2+-", 10.10, .07, .10), ("0+-", 11.57, .12, .12)]
# Athenodorou & Teper, JHEP 11 (2020) 172, arXiv:2007.06422, Table 17 (M_G/sqrt(sigma)):
AT20 = [("0++", 3.405, .021), ("0-+", 5.276, .045), ("0++*", 5.855, .041), ("0-+*", 7.29, .13),
        ("2++", 4.894, .022), ("2-+", 6.32, .09), ("2+-", 8.74, .12), ("2--", 8.08, .15),
        ("2++*", 6.788, .040), ("2-+*", 8.18, .08), ("1-+", 8.48, .12), ("1+-", 6.065, .040),
        ("1--", 8.31, .10), ("1-+*", 8.57, .13), ("1+-*", 7.82, .06), ("1-+**", 8.66, .15),
        ("3++", 7.71, .09), ("3+-", 7.27, .12), ("4++", 7.60, .12), ("4+-", 9.02, .10)]

# Buniy & Kephart, Phys. Lett. B 576 (2003) 127, hep-ph/0209339, Table 1.
BK_LADDER = [4 * math.pi, 16.4, 6 * math.pi + 2, 21.2, 21.4, 24.2, 24.7, 24.9, 25.9, 27.3,
             8 * math.pi + 3, 28.6, 28.9, 29.1, 8 * math.pi + 4, 29.2, 29.3, 30.5, 30.9,
             31.0, 32.7, 33.2, 33.9, 37.0, 37.6, 38.3, 40.0, 44.8, 47.0]
# PDG masses quoted in BK Table 1 for states BK identify with ground-state (unbracketed) knots
BK_STATES = [("f0(980)", 980, 10), ("f1(1285)", 1281.9, 0.6), ("f1(1420)", 1426.3, 1.1),
             ("f0(1500)", 1507, 5), ("f0(1710)", 1713, 6), ("f2(2010)", 2011, 70),
             ("f4(2050)", 2025, 8), ("f2(2300)", 2297, 28), ("f2(2340)", 2339, 60)]

# AME2020 (IAEA AMDC mass_1.mas20.txt) binding energy per nucleon, keV
AME_BA = {2: ("2H", 1112.2831), 3: ("3He", 2572.68044), 4: ("4He", 7073.9156),
          6: ("6Li", 5332.3312), 7: ("7Li", 5606.4401), 8: ("8Be", 7062.4356),
          12: ("12C", 7680.1446)}
M_P, M_N = 938.27208943, 939.56542194        # CODATA 2022, MeV
MU_E, TAU_E = 206.7682827, 3477.23            # CODATA 2022 mass ratios
R_P = 8.4075e-16                              # CODATA 2022 proton rms charge radius, m
LAMBDA_E = 3.8615926744e-13                   # CODATA 2022 reduced Compton wavelength, m
C = 299792458.0

# Lau & Manton, PRL 113 (2014) 232503, arXiv:1408.6680 (Skyrme units, m = 1)
LM_E4, LM_E12_D3H, LM_SLOPE_PRED = 613.0, 1816.0, 12699.0 / 5039.0
LM_SLOPE_EXP = 0.707 / 0.289

# Kleckner, Kauffman & Irvine, Nat. Phys. 12 (2016) 650, arXiv:1507.07579
T_UNKNOT = (3.5, 4.0)        # <t_unknot> = (3.5-4.0) r0^2 / Gamma, Gamma = 2*pi (hbar=m=1, xi=1)
JUMPS = {"untie": 0.344 + 0.418 + 0.125, "retie": 0.031 + 0.058 + 0.003}

# Repo inputs (this repo)
XI_MAX = 2.3e-32             # superfluid-superconducting-spacetime.md (0eedd10): healing length bound
WINDOW_AS = (0.35, 0.9)      # precision-requirements (2c6676a): open universal tau_c window, attoseconds


def emin_by_q():
    out = {}
    for q, t, e in SUTCLIFFE:
        if q not in out or e < out[q][1]:
            out[q] = (t, e)
    return out


def fit_scale(model, data, sig, model_rel):
    """Minimise chi2(s) = sum ((s*m - d)^2 / (sig^2 + (model_rel*s*m)^2)) by golden search."""
    def chi2(s):
        return sum((s * m - d) ** 2 / (e ** 2 + (model_rel * s * m) ** 2)
                   for m, d, e in zip(model, data, sig))
    s0 = sum(d for d in data) / sum(model)
    lo, hi = 0.3 * s0, 3.0 * s0
    g = (math.sqrt(5) - 1) / 2
    for _ in range(200):
        a, b = hi - g * (hi - lo), lo + g * (hi - lo)
        if chi2(a) < chi2(b):
            hi = b
        else:
            lo = a
    s = 0.5 * (lo + hi)
    return s, chi2(s)


def chi2_sf(x, k):
    """Survival function of chi^2 with k dof (series for regularised gamma)."""
    if x <= 0:
        return 1.0
    a, z = k / 2.0, x / 2.0
    term = 1.0 / a
    tot = term
    n = 1
    while term > 1e-15 * tot and n < 10000:
        term *= z / (a + n)
        tot += term
        n += 1
    p = tot * math.exp(-z + a * math.log(z) - math.lgamma(a))
    return max(0.0, 1.0 - p)


def best_assignment_chi2(model, levels, sig, model_rel, scales):
    """Each model state may pick any level (look-elsewhere freedom); free overall scale."""
    best = float("inf")
    for s in scales:
        tot = 0.0
        for m in model:
            tot += min((s * m - d) ** 2 / (e ** 2 + (model_rel * s * m) ** 2)
                       for d, e in zip(levels, sig))
        best = min(best, tot)
    return best


def section_A():
    print(HR + "\nA. Faddeev-Skyrme hopfion energies (Sutcliffe 2007) -- DERIVED checks on CITED table")
    em = emin_by_q()
    e1 = em[1][1]
    print(f" proved bound constant c = (3/16)^(3/8) = {C_VK:.4f}")
    print(" Q  type            E      E/Q^3/4  E/(cQ^3/4)  E_Q/E_1  Q^3/4  binding 1-E_Q/(Q E_1)")
    for q in sorted(em):
        t, e = em[q]
        print(f" {q:2d} {t:14s} {e:6.3f}  {e / q**0.75:6.3f}   {e / (C_VK * q**0.75):6.3f}    "
              f"{e / e1:6.3f}  {q**0.75:6.3f}   {1 - e / (q * e1):6.3f}")
    rat = [em[q][1] / q ** 0.75 for q in em]
    print(f" E/Q^3/4 range {min(rat):.3f}-{max(rat):.3f}: spectrum is ~ one-parameter curve E ~ 1.22 Q^(3/4)")
    print(" Static energy ratios contain NO free parameter (the two couplings only set energy & length units).")
    return em


def section_B(em):
    print(HR + "\nB. Hopfion energy ratios vs lattice SU(3) glueballs")
    e = [em[q][1] for q in sorted(em)]
    e1 = e[0]
    for name, rows, errf in (("Morningstar-Peardon 1999 (r0 m, stat only)", MP99, lambda r: r[2]),
                             ("Morningstar-Peardon 1999 (r0 m, stat+syst)", MP99, lambda r: math.hypot(r[2], r[3])),
                             ("Athenodorou-Teper 2020 (m/sqrt(sigma))", AT20, lambda r: r[2])):
        rows = sorted(rows, key=lambda r: r[1])
        lev = [r[1] for r in rows]
        sig = [errf(r) for r in rows]
        print(f"\n {name}: {len(rows)} states, mass ratio range 1-{lev[-1] / lev[0]:.3f}")
        nhop = sum(1 for x in e if x / e1 <= lev[-1] / lev[0] * 1.0001)
        print(f"  classical minimal-energy hopfions in that ratio range: Q=1..{nhop} ({nhop} states) "
              f"vs {len(rows)} glueballs -> counting fails by {len(rows) - nhop}")
        # B1: sorted order, one-to-one, lowest N
        for n in (2, 3, 4, 6, 8):
            for rel, tag in ((REL_ACC, "0.1%"), (0.05, "5% quantum allowance")):
                s, c2 = fit_scale(e[:n], lev[:n], sig[:n], rel)
                print(f"  B1 lowest {n} in order, theory err {tag:20s}: chi2 = {c2:9.1f} / {n - 1} dof, "
                      f"p = {chi2_sf(c2, n - 1):.2e}")
        # B3: 2++/0++ ratio
        r0 = next(r for r in rows if r[0] == "0++")
        r2 = next(r for r in rows if r[0] == "2++")
        ratio = r2[1] / r0[1]
        dr = ratio * math.hypot(errf(r2) / r2[1], errf(r0) / r0[1])
        pred = e[1] / e[0]
        print(f"  B3 2++/0++ = {ratio:.3f} +- {dr:.3f}; hopfion E2/E1 = {pred:.3f} "
              f"-> pull {(pred - ratio) / math.hypot(dr, pred * 0.0014):.1f} sigma")
        # B2: free assignment with look-elsewhere (Q=1..nhop, any level, free scale)
        model = e[:nhop]
        scales = [lev[0] / e1 * (0.6 + 1.0 * i / 3000) for i in range(3001)]
        obs = best_assignment_chi2(model, lev, sig, REL_ACC, scales)
        # Q=1 forced onto 0++
        s_fix = lev[0] / e1
        forced = sum(min((s_fix * m - d) ** 2 / (u ** 2 + (REL_ACC * s_fix * m) ** 2)
                         for d, u in zip(lev, sig)) for m in model[1:])
        nmc, hit, hitf = 4000, 0, 0
        relsig = [u / d for u, d in zip(sig, lev)]
        for _ in range(nmc):
            fake = sorted([lev[0]] + [random.uniform(lev[0], lev[-1]) for _ in range(len(lev) - 1)])
            fsig = [rs * d for rs, d in zip(relsig, fake)]
            c = best_assignment_chi2(model, fake, fsig, REL_ACC, scales[::10])
            hit += c <= obs
            cf = sum(min((s_fix * m - d) ** 2 / (u ** 2 + (REL_ACC * s_fix * m) ** 2)
                         for d, u in zip(fake, fsig)) for m in model[1:])
            hitf += cf <= forced
        print(f"  B2 free assignment, Q=1..{nhop}, free scale: chi2_min = {obs:.2f}; "
              f"random-spectrum p(chi2<=obs) = {hit / nmc:.2f}")
        print(f"  B2' Q=1 fixed to 0++, Q=2..{nhop} to nearest level: chi2 = {forced:.2f}; "
              f"random-spectrum p = {hitf / nmc:.2f}")
        for q, m in enumerate(model[1:], start=2):
            for key, how in ((lambda x: abs(s_fix * m - x[0]), "nearest in mass"),
                             (lambda x: (s_fix * m - x[0]) ** 2 / (x[1] ** 2 + (REL_ACC * s_fix * m) ** 2),
                              "smallest chi2")):
                d, u, lab = min(((d, u, r[0]) for d, u, r in zip(lev, sig, rows)), key=key)
                print(f"     Q={q}: predicted {s_fix * m:.3f}; {how:15s}: {lab} {d:.3f}({u:.3f}), "
                      f"diff {100 * (s_fix * m - d) / d:+.1f}%, chi2 {((s_fix * m - d) / u) ** 2:.2f}")
    # B4 aside: rigid rotor ratio test on AT20 0++,2++,4++
    m0, m2, m4 = 3.405, 4.894, 7.60
    d2, d4 = math.hypot(.022, .021), math.hypot(.12, .021)
    r = (m4 - m0) / (m2 - m0)
    dr = r * math.hypot(d4 / (m4 - m0), d2 / (m2 - m0))
    print(f"\n B4 aside (generic rigid rotor, not hopfion-specific): (E4-E0)/(E2-E0) AT20 = {r:.2f}+-{dr:.2f}"
          f" vs J(J+1) rotor 20/6 = {20 / 6:.2f} -> {(20 / 6 - r) / dr:.1f} sigma")


def section_C():
    print(HR + "\nC. Buniy-Kephart tight-knot ladder: look-elsewhere reconstruction")
    lev = BK_LADDER
    masses = [m for _, m, _ in BK_STATES]
    errs = [u for _, _, u in BK_STATES]
    s_grid = [50 + 0.02 * i for i in range(1001)]  # MeV per unit length

    def stat(ms, us):
        best = (float("inf"), None)
        for s in s_grid:
            tot = sum(min((m - s * x) ** 2 / (u ** 2 + (0.01 * s * x) ** 2) for x in lev)
                      for m, u in zip(ms, us))
            if tot < best[0]:
                best = (tot, s)
        return best
    obs, s = stat(masses, errs)
    print(f" {len(masses)} f-states, slope-only (BK found intercept ~0), free assignment: "
          f"chi2 = {obs:.1f}, slope {s:.2f} MeV/unit (BK quote 59.1+-2.1)")
    nmc, hit = 600, 0
    lo, hi = min(masses) * 0.98, max(masses) * 1.02
    for _ in range(nmc):
        fake = [random.uniform(lo, hi) for _ in masses]
        hit += stat(fake, errs)[0] <= obs
    print(f" random masses in [{lo:.0f},{hi:.0f}] MeV with same errors: p(chi2<=obs) = {hit / nmc:.2f}")
    gaps = sorted(b - a for a, b in zip(sorted(lev), sorted(lev)[1:]))
    print(f" ladder: {len(lev)} rungs over eps {min(lev):.1f}-{max(lev):.1f}; median gap "
          f"{gaps[len(gaps) // 2]:.2f} = {100 * gaps[len(gaps) // 2] / 28:.1f}% at eps~28")


def section_D(em):
    print(HR + "\nD. Binding: hopfions/skyrmions as nuclei")
    mavg = 0.5 * (M_P + M_N)
    e1 = em[1][1]
    print(" A   nucleus  B/A(keV)  real binding frac   hopfion 1-E_Q/(Q E_1)   ratio")
    for a, (nm, ba) in sorted(AME_BA.items()):
        real = ba / 1000 / mavg
        hop = 1 - em[a][1] / (a * e1) if a in em else float("nan")
        print(f" {a:2d}  {nm:5s}  {ba:9.2f}   {real:.5f}           {hop:.3f}                {hop / real:6.0f}")
    b12 = 12 * AME_BA[12][1] - 3 * 4 * AME_BA[4][1]
    tot = 3 * 4 * mavg * 1000
    sky = (3 * LM_E4 - LM_E12_D3H) / (3 * LM_E4)
    print(f" 12C vs 3 alpha: real {b12 / 1000:.3f} MeV = {100 * b12 / tot:.3f}% ; "
          f"Skyrme (Lau-Manton energies) {100 * sky:.2f}% -> x{sky / (b12 / tot):.0f} too large")
    print(f" Parameter-free Skyrme success: 12C Hoyle/ground band-slope ratio {LM_SLOPE_PRED:.2f} vs exp "
          f"{LM_SLOPE_EXP:.2f} ({100 * (LM_SLOPE_PRED / LM_SLOPE_EXP - 1):+.1f}%)")


def section_E(em):
    print(HR + "\nE. Leptons as hopfions?")
    k = 1.22  # Sutcliffe: E/Q^{3/4} ~ 1.2-1.26 up to Q=16 (extrapolation is ASSUMED)
    for nm, r in (("mu/e", MU_E), ("tau/e", TAU_E)):
        q = (r * em[1][1] / k) ** (4 / 3)
        print(f" {nm} = {r:.4f}: Q^3/4 scaling needs Q ~ {q:,.0f} (extrapolated far beyond computed Q<=16)")
    print(" Krusch-Speight: odd Q can be fermions, but Q=1 FR ground state |L L3 K3> = |1/2,-1/2,1/2>:")
    print("  spin 1/2 comes locked to half-integer 'isospin' K3 (target-space rotation) -- doublet, no mass ratio.")


def section_F():
    print(HR + "\nF. Knot untying (GP superfluid vortex knots) vs tau_c window")
    tmean = sum(T_UNKNOT) / 2
    coef = tmean / (2 * math.pi)   # t = coef * (r0/xi)^2 * xi / c_s   (xi=1, c_s=1 in GPE units)
    print(f" <t_unknot> = {tmean} r0^2/Gamma, Gamma=2pi -> t = {coef:.3f} (r0/xi)^2 xi/c_s")
    print(f" ASSUMED c_s = c (photon as phonon), xi <= {XI_MAX:.1e} m (repo 0eedd10)")
    tmin = coef * 15 ** 2 * XI_MAX / C
    print(f" smallest simulated knot r0=15 xi: t <= {tmin:.2e} s = {tmin / 1e-18:.1e} as")
    for t_as in WINDOW_AS:
        r0 = math.sqrt(t_as * 1e-18 * C * XI_MAX / coef)
        print(f" t = {t_as} as needs r0 = {r0:.2e} m (r0/xi = {r0 / XI_MAX:.1e}) -- one free size fitted to one number")
    for nm, r0 in (("proton charge radius", R_P), ("electron reduced Compton", LAMBDA_E)):
        t = coef * (r0 / XI_MAX) ** 2 * XI_MAX / C
        print(f" knot of {nm} size {r0:.3e} m: t >= {t:.2e} s  ({t / 1e-18:.1e} as)")
    print(f" GP reconnection jumps: untie {JUMPS['untie']:.3f} vs retie {JUMPS['retie']:.3f} "
          f"-> asymmetry {JUMPS['untie'] / JUMPS['retie']:.1f}:1")


def main():
    em = section_A()
    section_B(em)
    section_C()
    section_D(em)
    section_E(em)
    section_F()


if __name__ == "__main__":
    main()
