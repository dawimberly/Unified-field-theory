#!/usr/bin/env python3
"""PHY-77: barrier-switch delay trends vs published attosecond delay data.

NumPy + stdlib only. Reads data/attosecond_delays_2026-12-05.csv (every row cited).
Labels: CITED inputs (CSV / constants below, fetched 2026-12-05), DERIVED arithmetic,
ASSUMED mappings (drive -> kinetic energy, shake-up ensemble -> n=2), FITTED = least-squares
amplitude used only to derive an UPPER BOUND (no tuning to the tau_c window).
"""
import csv, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "data", "attosecond_delays_2026-12-05.csv")

# CITED constants (fetched 2026-12-05)
RY_EV = 13.605693122990          # CODATA 2022 R_inf hc in eV (physics.nist.gov, rydhcev)
IP_HE = 24.5874                  # He ionization potential, eV (Heuser et al. arXiv:1503.08966, Fig. 2 caption)
HARTREE_EV = 2 * RY_EV           # DERIVED
AU_TIME_AS = 24.188843265864     # CODATA 2022 atomic unit of time = 2.4188843265864e-17 s (physics.nist.gov, aut)
WINDOW = (0.35, 0.90)            # REPO window (as), motivating range, not a measurement

def rows():
    with open(CSV) as f:
        return list(csv.DictReader(f))

# ---------------- Part A: standard Coulomb EWS delay vs energy (DERIVED from textbook phase)
def re_digamma_1_plus_i_eta(eta, N=200000):
    n = np.arange(1, N + 1, dtype=float)
    s = np.sum(1.0 / (n * (n * n + eta * eta)))
    s += 1.0 / (2 * N * N)  # tail
    return -0.5772156649015329 + eta * eta * s

def coulomb_wigner_delay_as(E_eV, l=1, Z=1.0):
    """tau_W = d sigma_l / dE, sigma_l = arg Gamma(l+1+i eta) with Sommerfeld eta = -Z/k
    for an attractive charge Z (a.u.). d sigma/d eta = Re psi(l+1+i eta) (even in eta);
    d eta/dE = +Z/k^3, so tau_W = +(Z/k^3) Re psi(l+1+i|eta|) > 0."""
    E = E_eV / HARTREE_EV
    k = math.sqrt(2 * E)
    eta = Z / k
    rpsi = re_digamma_1_plus_i_eta(eta) + sum(j / (j * j + eta * eta) for j in range(1, l + 1))
    return (Z / k**3) * rpsi * AU_TIME_AS

def powerlaw_exponent(E, t):
    E, t = np.asarray(E, float), np.asarray(t, float)
    p = np.polyfit(np.log(E), np.log(np.abs(t)), 1)
    return p[0]

def partA(R):
    print("## Part A: does standard theory already make the delay fall with energy? (trend 1 confound)")
    W = [r for r in R if r["row_id"].startswith("W")]
    E = [float(r["kinetic_energy_eV"]) for r in W]
    tW = [float(r["value_as"]) for r in W]
    print("He 1s->Ep, RPAE Wigner delay (CITED Ivanov et al. Table 1) vs textbook Coulomb l=1 (DERIVED):")
    print(f"{'E_kin(eV)':>9} {'tau_W RPAE':>11} {'tau_W Coulomb':>14}")
    tc = []
    for e, t in zip(E, tW):
        c = coulomb_wigner_delay_as(e)
        tc.append(c)
        print(f"{e:9.1f} {t:11.1f} {c:14.1f}")
    print(f"log-log slope over 3.3-12.6 eV: RPAE {powerlaw_exponent(E, tW):+.2f}, Coulomb {powerlaw_exponent(E, tc):+.2f}")
    print("barrier-switch slopes: near-threshold -0.50 (first-order variant), strong-drive -1.00 (DERIVED PHY-71)")
    for e in (30, 70, 100):
        print(f"  Coulomb l=1 tau_W at {e} eV: {coulomb_wigner_delay_as(e):.2f} as")
    # where does the plain Coulomb (Z=1, l=1) Wigner delay cross the window edges? (DERIVED)
    for target in WINDOW[::-1]:
        lo, hi = 5.0, 2000.0
        for _ in range(60):
            mid = math.sqrt(lo * hi)
            if coulomb_wigner_delay_as(mid) > target: lo = mid
            else: hi = mid
        print(f"  Coulomb l=1 tau_W = {target} as at E_kin = {mid:.0f} eV")
    print()
    return tc

# ---------------- Part B: He shake-up vs direct residual (exp - ab initio) vs switch forms
def partB(R):
    print("## Part B: He direct vs shake-up (Ossiander 2017) -- residual beyond full ab initio theory")
    O = [r for r in R if r["dataset"] == "Ossiander2017"]
    hv = np.array([float(r["photon_energy_eV"]) for r in O])
    x = np.array([float(r["value_as"]) for r in O])
    th = np.array([float(r["theory_as"]) for r in O])
    s = np.array([float(r["err_as"]) for r in O])
    res = x - th
    dE_su = RY_EV * 4 * (1 - 1 / 4.0)      # He+ 1s->n=2 = 40.81 eV (DERIVED from CODATA Ry, Z=2, no reduced mass)
    Ed = hv - IP_HE
    Esu = Ed - dE_su                        # ASSUMED: shake-up ensemble dominated by n=2
    print(f"He+ n=2 excitation (DERIVED): {dE_su:.3f} eV")
    print(f"{'hv':>6} {'E_d':>6} {'E_SU':>6} {'exp':>6} {'th':>6} {'res':>5} {'sig':>5} {'res/sig':>7}")
    for i in range(len(hv)):
        print(f"{hv[i]:6.1f} {Ed[i]:6.1f} {Esu[i]:6.1f} {x[i]:6.1f} {th[i]:6.1f} {res[i]:+5.1f} {s[i]:5.2f} {res[i]/s[i]:+7.2f}")
    w = 1 / s**2
    mean = np.sum(w * res) / np.sum(w); emean = 1 / math.sqrt(np.sum(w))
    chi0 = np.sum((res / s) ** 2)
    print(f"weighted mean residual {mean:+.2f} +- {emean:.2f} as (stat only); chi2(null)={chi0:.2f} for 4 dof")
    print("NOTE: theory uncertainty not given per point; thesis states systematic errors of both below 1 as (CITED).")
    # trend shape check: does residual grow toward LOW energy as trend 1 predicts?
    slope = np.polyfit(hv, res, 1, w=1 / s)[0]
    print(f"residual slope d(res)/d(hv) = {slope:+.3f} as/eV (trend 1 predicts NEGATIVE: larger residual at low hv)")
    Eref = 50.0  # eV, ASSUMED reference energy for quoting the bound (inside the data range 28-89 eV)
    out = {}
    for name, p in (("near-threshold (E)^-1/2", 0.5), ("strong-drive (E)^-1", 1.0), ("universal const (p=0)", 0.0)):
        g = (Esu / Eref) ** (-p) - (Ed / Eref) ** (-p)   # predicted residual per unit tau_sw(Eref)
        if np.allclose(g, 0):
            print(f"{name}: predicted residual identically 0 -> cancels, NO constraint")
            out[name] = None
            continue
        A = np.sum(w * g * res) / np.sum(w * g * g)
        eA = 1 / math.sqrt(np.sum(w * g * g))
        chi = np.sum(((res - A * g) / s) ** 2)
        ub = max(A, 0) + 1.645 * eA if A > 0 else 1.645 * eA
        ub95_2s = A + 1.96 * eA
        print(f"{name}: g = {np.round(g,3)}; FITTED tau_sw({Eref:.0f} eV) = {A:+.2f} +- {eA:.2f} as, chi2={chi:.2f} (3 dof);"
              f" 95% upper bound (A+1.96 sigma) = {ub95_2s:.2f} as")
        lo, hi = WINDOW
        print(f"   window {lo}-{hi} as {'NOT excluded' if ub95_2s > hi else 'partly excluded'};"
              f" sigma needed to exclude 0.35 as at 2 sigma ~ {lo/1.96:.2f} as on tau_sw -> per-point precision factor {eA/(lo/1.96):.1f}x")
        out[name] = (A, eA, ub95_2s)
    print()
    return out

# ---------------- Part C: other datasets: resolution vs the sub-as switch scale
def partC(R):
    print("## Part C: precision of other datasets vs a <=0.9 as switch delay")
    for r in R:
        if r["dataset"] in ("Klunder2011", "Isinger2017", "Heuser2016") and r["err_as"]:
            e = float(r["err_as"])
            print(f"{r['row_id']} {r['target']} {r['observable'][:45]:45s} err {e:5.1f} as -> {e/WINDOW[1]:5.0f}x the window top")
        elif r["dataset"] == "Heuser2016":
            print(f"{r['row_id']} {r['target']} angle anisotropy up to {r['value_as']} as; exp-theory agreement 10-15 as -> {10/WINDOW[1]:.0f}-{15/WINDOW[1]:.0f}x the window top")
    print()

# ---------------- Part D: barrier-switch functional forms (DERIVED from PHY-71 model)
def partD():
    print("## Part D: what each trend predicts (DERIVED in the PHY-71 model; mapping ASSUMED)")
    print("trend 1 near threshold: tau ~ (d - d_th)^-1/2 (PHY-71 exponent fit -0.455 at small delta)")
    print("trend 1 strong drive : tau_unlock(1/2) -> (ln2/2gamma) hbar/(eps_d mu)  ~ 1/E_dep")
    print("trend 2 ramp         : unlock50 = 0.67, 1.70, 3.81 hbar/mu for ramp 0, 2, 8 hbar/mu (5.7x)")
    for E in (1, 2, 5, 10, 20, 50):
        print(f"   E={E:3d} eV ratio tau(E)/tau(50 eV): p=1/2 -> {(E/50)**-0.5:5.2f}   p=1 -> {(E/50)**-1:6.1f}   Coulomb -> {coulomb_wigner_delay_as(E)/coulomb_wigner_delay_as(50):8.1f}")
    print()

if __name__ == "__main__":
    R = rows()
    print(f"loaded {len(R)} cited rows from {os.path.relpath(CSV, HERE)}\n")
    partA(R)
    partB(R)
    partC(R)
    partD()
