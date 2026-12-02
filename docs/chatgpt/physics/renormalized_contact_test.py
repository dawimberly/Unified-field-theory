#!/usr/bin/env python3
"""
PHY-60: does a properly renormalized contact (Friedrichs a^+ c) coupling survive the hydrogen test?

Model (ASSUMED, as in Appendix A.3 of working paper v5.6):
    H = H_atom + eps0 a^+a + g (a^+ psi(0) + h.c.),   psi(0) = electron field at the nucleus,
    g fixed by the free-electron response: Gamma_w(E* = gamma) = 2 gamma, gamma = 2 hbar/tau_c (tau_c = 0.35, 0.90 as).
Atomic units (m_e = hbar = e = a0 = 1) internally; energies printed in eV.

The mode propagator is 1/D(E), D(E) = E - eps0 - g^2 G_C(0,0;E).  G_C(r,0;E) is the Coulomb Green function; its short-distance
expansion (DERIVED here numerically from the exact Whittaker form when mpmath is available; CITED structure: Kong & Ravndal 1999):
    G_C(r,0;E) = -1/(2 pi r) + (Z/pi) ln r + (Z/pi)[ln 2kappa + psi(1-nu) + 1/(2nu) + 2 gamma_E - 1] + O(r ln r),
    E = -kappa^2/2, nu = Z/kappa.
Both the linear (1/r) and the logarithmic (Z ln r) divergences are energy independent, so they are absorbed by eps0 alone:
    eps0(r0) = -g^2/(2 pi r0) + (g^2 Z/pi) ln(r0) + lam g^2 Z/pi          (renormalization at mu = 1/a0; lam = -ln(mu a0) shifts mu)
The free condition (Z = 0, mode at threshold) fixes the 1/r part; the Z ln r part and its finite coefficient lam are NOT fixed by any
free-electron datum.  Script: numpy only (mpmath optional, for one cross-check).  Run: python3 renormalized_contact_test.py
"""
import math
import sys
import time
import numpy as np

FAILS = []
def check(ok, msg):
    print(("  PASS " if ok else "  FAIL ") + msg)
    if not ok:
        FAILS.append(msg)
def banner(s):
    print("\n" + "=" * 110 + "\n" + s + "\n" + "=" * 110)

# ---------------------------------------------------------------- constants (CITED, NIST CODATA 2022 pages fetched 2026-12-01)
EH = 27.211386245981            # eV, Hartree energy
HBAR = 6.582119569e-16          # eV s (exact)
HB = HBAR * 1e18                # eV as
ALPHA = 1 / 137.035999177
MEC2 = 0.51099895069e6          # eV
HPLANCK = 2 * math.pi * HBAR    # eV s
C_LIGHT = 299792458.0
LBAR_C_FM = HBAR * C_LIGHT / MEC2 * 1e15      # reduced Compton wavelength, fm (DERIVED from the above)
EUL = 0.5772156649015329
TAUS = (0.35, 0.90)

B2K = [1/6, -1/30, 1/42, -1/30, 5/66, -691/2730, 7/6]
def digamma(z):
    z = np.atleast_1d(np.asarray(z, dtype=complex)).copy(); acc = np.zeros_like(z)
    while True:
        m = np.abs(z) < 15
        if not m.any():
            break
        acc[m] -= 1 / z[m]; z[m] += 1
    s = np.log(z) - 1 / (2 * z)
    for k, b in enumerate(B2K, 1):
        s -= b / (2 * k * z ** (2 * k))
    return s + acc

def gam_au(tc): return 2 * HB / tc / EH
def g2_of(tc):
    g = gam_au(tc); k = math.sqrt(2 * g); rho = k / (2 * math.pi ** 2)
    return g / (math.pi * rho)

def sigma_R(E, g2, Z=1.0, branch_plus=True):
    """renormalized self-energy (mu = 1/a0, lam excluded).  E < 0 real, or E > 0 on the E + i0 side."""
    E = np.atleast_1d(np.asarray(E, dtype=complex))
    with np.errstate(invalid="ignore"):
        kap = np.where(E.real > 0, -1j * np.sqrt(np.abs(2 * E.real)), np.sqrt(-2 * E))
    if Z == 0:
        return g2 * kap / (2 * np.pi)
    nu = Z / kap
    return g2 * ((Z / np.pi) * (np.log(2 * kap) + digamma(1 - nu) + 2 * EUL - 1) + kap / (2 * np.pi))
def D_an(E, g2, lam, Z=1.0):
    return np.atleast_1d(np.asarray(E, complex)) - lam * g2 * Z / np.pi - sigma_R(E, g2, Z)

def bisect(f, lo, hi, it=300):
    flo = f(lo)
    for _ in range(it):
        m = 0.5 * (lo + hi); fm = f(m)
        if (fm > 0) == (flo > 0):
            lo, flo = m, fm
        else:
            hi = m
        if hi - lo <= 4e-16 * max(1.0, abs(m)):
            break
    return 0.5 * (lo + hi)
def levels_an(g2, lam, Z=1.0, nlev=3, Emin=-1e16):
    """all roots of D below the n = nlev pole: one root in (-inf, E_1) and one in each (E_n, E_{n+1}) (D is increasing between poles)"""
    poles = [-Z ** 2 / (2 * n * n) for n in range(1, nlev + 1)]
    br = [(Emin, poles[0] * (1 + 1e-14))] + [(poles[i] * (1 - 1e-14), poles[i + 1] * (1 + 1e-14)) for i in range(nlev - 1)]
    f = lambda E: D_an(E, g2, lam, Z).real[0]
    return np.array([bisect(f, lo, hi) for lo, hi in br])

def Rn(n, g2, Z=1.0, eta=1e-6):
    """regular part of g^2 G_C at the pole E_n: [Sigma_R(E_n + eta) + Sigma_R(E_n - eta)]/2 (the pole term cancels exactly)"""
    En = -Z ** 2 / (2 * n * n)
    return 0.5 * (sigma_R(En + eta, g2, Z) + sigma_R(En - eta, g2, Z)).real[0]
def shift_exact(n, g2, lam, Z=1.0):
    """shift of the level adjacent to E_n.  Large |eps_R|: fixed point of delta = V_n^2/(E_n + delta - eps_R - R_n) (exact to O(delta^2 R_n'))"""
    En = -Z ** 2 / (2 * n * n); Vn2 = g2 * Z ** 3 / (math.pi * n ** 3); epsR = lam * g2 * Z / math.pi
    if abs(epsR) > 2e3:
        d = 0.0; R = Rn(n, g2, Z)
        for _ in range(50):
            d = Vn2 / (En + d - epsR - R)
        return d
    w = levels_an(g2, lam, Z, nlev=4)
    return w[np.argmin(np.abs(w - En))] - En          # nearest level of the coupled spectrum (generous to the model)

def argD_plus(EeV, g2, lam, Z):
    E = EeV / EH
    return np.angle(D_an(E, g2, lam, Z))[0] if Z else np.angle(E - sigma_R(E, g2, 0.0))[0]
def tau_model(EeV, g2, lam, Z=1.0, rel=1e-5):
    """delay of the mode-induced factor S = D(E-i0)/D(E+i0) = conj(D)/D:  tau = -2 hbar d arg D(E+i0)/dE   (as)"""
    a1, a2 = np.unwrap([argD_plus(EeV * (1 - rel), g2, lam, Z), argD_plus(EeV * (1 + rel), g2, lam, Z)])
    return -2 * HB * (a2 - a1) / (2 * EeV * rel)
def tau_allpass(EeV, tc):
    g = gam_au(tc) * EH
    return 2 * HB * g / (EeV ** 2 + g ** 2)

# ---------------------------------------------------------------- grid (independent check of the analytic renormalized solution)
def g00_grid(E, h, R, Z):
    N = int(round(R / h)); r = h * np.arange(1, N + 1)
    d = 1.0 / h ** 2 - Z / r; b2 = (0.5 / h ** 2) ** 2
    E = np.atleast_1d(np.asarray(E, float))
    t = 1.0 / (E - d[-1])
    for i in range(N - 2, -1, -1):
        t = 1.0 / (E - d[i] - b2 * t)
    return t
def sigma_grid(E, h, R, Z, g2):
    return g2 / (4 * np.pi * h ** 3) * g00_grid(E, h, R, Z)
def levels_grid(h, R, Z, g2, eps_bare, nlev=3, lo=-5e4, hi=-0.01, iters=52):
    N = int(round(R / h)); r = h * np.arange(1, N + 1)
    diag = np.concatenate([[eps_bare], 1.0 / h ** 2 - Z / r])
    off2 = np.concatenate([[g2 / (4 * np.pi * h ** 3)], np.full(N - 1, (0.5 / h ** 2) ** 2)])
    L = np.full(nlev, float(lo)); H = np.full(nlev, float(hi)); ks = np.arange(1, nlev + 1)
    for _ in range(iters):
        x = 0.5 * (L + H)
        p = diag[0] - x; cnt = (p < 0).astype(int)
        for i in range(1, N + 1):
            p = diag[i] - x - off2[i - 1] / p
            cnt += (p < 0)
        m = cnt >= ks
        H = np.where(m, x, H); L = np.where(m, L, x)
    return 0.5 * (L + H)
def extrap(vals):
    """E(h) = E_inf + A h^p from the last three halvings"""
    e1, e2, e3 = vals[-3:]
    r = (e2 - e3) / (e1 - e2)
    return e3 + (e3 - e2) * r / (1 - r), -math.log2(r)

t_start = time.time()
# ================================================================ R1
banner("R1. Literature (CITED, fetched 2026-12-01)")
print("""   * 3D delta / zero-range interactions need regularization AND renormalization of the coupling (the bare strength -> 0 as the cutoff
     is removed; only a renormalized low-energy parameter is physical): Phillips, Beane & Cohen, Ann. Phys. 263, 255 (1998),
     arXiv:hep-th/9706070 ("The study of such potentials requires regularization and renormalization"); Manuel & Tarrach,
     Phys. Lett. B 328, 113 (1994), arXiv:hep-th/9309013; textbook treatment: Albeverio, Gesztesy, Hoegh-Krohn, Holden,
     Solvable Models in Quantum Mechanics (Springer 1988) [cited via the two arXiv papers, not opened].
   * Coulomb + point interaction (rigorous): Albeverio, Gesztesy, Hoegh-Krohn & Streit, "Charged particles with short range
     interactions", Ann. Inst. H. Poincare A 38, 263 (1983) [bibliographic page fetched; body not read: UNVERIFIED beyond the title].
   * Coulomb-dressed contact interaction in EFT: Kong & Ravndal, arXiv:nucl-th/9811076 (Phys. Lett. B 450, 320 (1999)).  The
     Coulomb-dressed bubble is UV divergent; in PDS, J0 = (alpha M^2/4pi)[ln(mu sqrt(pi)/alpha M) + 1 - (3/2)C_E - H(eta)] - mu M/4pi,
     H(eta) = psi(i eta) + 1/(2 i eta) - ln(i eta): a LINEAR divergence (mu M/4pi) plus a LOGARITHMIC one proportional to the
     charge product (alpha M ln mu), both absorbed into the single contact coupling C0(mu) (their Eqs. for 1/a_pp(mu)).
     Our G_C(0,0;E) is the attractive (Z = 1, m = 1) analogue: the same psi-function structure and the same Z ln(mu) running.""")

# ================================================================ R2
banner("R2. Coulomb + contact: short-distance structure, analytic renormalized solution, and an independent grid check")
ref = {0.3: -3.502524222200133, -0.7: -2.073952793628704, (1 - 2j): (0.7145915153739776 - 1.3208072826422301j),
       (0.5 + 30j): (3.4011510763585218 + 1.5707963267948966j), (1 - 0.06j): (-0.5729016517560173 - 0.09846305047765455j)}
dev = max(abs(digamma(z)[0] - v) for z, v in ref.items())
check(dev < 1e-12, f"complex digamma (recurrence + asymptotic series) matches mpmath reference values to {dev:.1e}")
try:
    import mpmath as mp
    mp.mp.dps = 40
    devs = []
    for E in (-0.1, -0.7, -2.0, -30.0):
        k = mp.sqrt(-2 * mp.mpf(E)); nu = 1 / k; r = mp.mpf('1e-10')
        Gex = -mp.gamma(1 - nu) * mp.whitw(nu, mp.mpf(1) / 2, 2 * k * r) / (2 * mp.pi * r)
        reg = Gex + 1 / (2 * mp.pi * r) - mp.log(r) / mp.pi
        guess = (1 / mp.pi) * (mp.log(2 * k) + mp.digamma(1 - nu) + 1 / (2 * nu) + 2 * mp.euler - 1)
        devs.append(abs(float(reg - guess)))
    check(max(devs) < 1e-8, f"mpmath: exact G_C(r,0;E) = -Gamma(1-nu) W_(nu,1/2)(2 kappa r)/(2 pi r) has the stated expansion (max dev {max(devs):.1e} at r = 1e-10)")
except ImportError:
    print("   (mpmath not installed: the Whittaker-function check of the expansion is skipped; the grid check below tests it independently)")

g2 = g2_of(0.35)
for EeV in (10.0, 1000.0, 5000.0):
    E = EeV / EH; k = math.sqrt(2 * E); eta = 1 / k
    Gw = -2 * sigma_R(E, g2).imag[0]
    som = g2 * k / math.pi * 2 * math.pi * eta / (1 - math.exp(-2 * math.pi * eta))
    check(abs(Gw / som - 1) < 1e-10, f"E = {EeV:.0f} eV: Gamma_w = -2 Im Sigma_R = (g^2 k/pi) x Sommerfeld factor 2 pi eta/(1-exp(-2 pi eta)) = {Gw*EH:.0f} eV (free: {g2*k/math.pi*EH:.0f} eV)")
for n in (1, 2, 3):
    En = -1 / (2 * n * n); eta = 1e-7
    res = 0.5 * eta * (sigma_R(En + eta, g2) - sigma_R(En - eta, g2)).real[0]
    check(abs(res / (g2 / (math.pi * n ** 3)) - 1) < 1e-4, f"pole of g^2 G_C at E_{n}: residue = g^2 |psi_{n}s(0)|^2 = g^2/(pi n^3) = {g2/(math.pi*n**3)*EH**2:.0f} eV^2  (V_{n}s = {math.sqrt(g2/(math.pi*n**3))*EH:.1f} eV)")

print("   Grid: s-wave radial finite differences (spacing h, box R), mode coupled to u(h)/(h sqrt(4 pi)); exact continued fractions / Sturm counts (no truncation of the spectrum).")
Es = np.array([-0.62, -1.0, -3.0, -10.0, -0.3, -0.09])
SR = sigma_R(Es, g2).real
offs = {}
for R in (40.0, 80.0):
    for h in (0.04, 0.02, 0.01, 0.005, 0.0025, 0.00125):
        if R == 80.0 and h < 0.005:
            continue
        sf = sigma_grid(Es[:4], h, R, 0.0, g2); Cf = sf - g2 * np.sqrt(-2 * Es[:4]) / (2 * np.pi)
        sc = sigma_grid(Es, h, R, 1.0, g2)
        offs[(R, h)] = (Cf.mean(), sc - Cf.mean() - (g2 / np.pi) * math.log(h) - SR, sc - Cf.mean() - SR)
hs = (0.04, 0.02, 0.01, 0.005, 0.0025, 0.00125)
print("   offset(E, h) = Sigma_grid,Z=1(E) - C_free(h) - (g^2/pi) ln h - Sigma_R(E)   [E_h], E = " + ", ".join(f"{e:g}" for e in Es) + " E_h:")
for h in hs:
    print(f"     h = {h:<8g}: " + "  ".join(f"{v:8.4f}" for v in offs[(40.0, h)][1]) + f"   spread {np.ptp(offs[(40.0, h)][1]):.3f}")
spreads = [np.ptp(offs[(40.0, h)][1]) for h in hs]
check(all(spreads[i + 1] < 0.55 * spreads[i] for i in range(len(hs) - 1)), "the E-dependence of the offset vanishes linearly in h (spread halves per halving of h): the grid confirms the analytic Sigma_R(E) up to an E-independent constant")
rich = 2 * offs[(40.0, 0.00125)][1] - offs[(40.0, 0.0025)][1]
c_grid = float(np.mean(rich))
check(np.ptp(rich) < 0.02, f"Richardson-extrapolated offset is E-independent: {c_grid:.4f} E_h (spread {np.ptp(rich):.4f}); this constant is the grid's scheme, lam_grid = {c_grid/(g2/math.pi):.4f}")
check(max(abs(offs[(40.0, h)][1] - offs[(80.0, h)][1]).max() for h in (0.04, 0.02, 0.01, 0.005)) < 1e-3, "box size R = 40 vs 80 a0: offsets identical to < 1e-3 E_h")
noct = [offs[(40.0, h)][2][0] for h in hs]
dln = [(noct[i + 1] - noct[i]) / (g2 / math.pi * math.log(0.5)) for i in range(len(hs) - 1)]
check(all(dln[i + 1] < dln[i] for i in range(len(dln) - 1)) and abs(dln[-1] - 1) < 0.08, "WITHOUT the log counterterm the constant drifts by (g^2/pi) ln 2 per halving of h (ratios to (g^2/pi) ln 2 -> 1 as h -> 0: " + ", ".join(f"{x:.3f}" for x in dln) + "): the source of the v5.6 non-convergence is the Z ln h divergence")

print("   Levels on the grid (eV), tau_c = 0.35 as, R = 40 a0.  'old' = v5.6 scheme (eps_bare = -C_free(h), no log counterterm); 'log-ct' = eps_bare = -C_free(h) - (g^2/pi) ln h:")
gl_old, gl_new, gl_H = [], [], []
for h in (0.04, 0.02, 0.01, 0.005, 0.0025):
    Cf = offs[(40.0, h)][0]
    wH = levels_grid(h, 40.0, 1.0, 0.0, 1e6)
    wo = levels_grid(h, 40.0, 1.0, g2, -Cf)
    wn = levels_grid(h, 40.0, 1.0, g2, -Cf - (g2 / math.pi) * math.log(h))
    gl_H.append(wH * EH); gl_old.append(wo * EH); gl_new.append(wn * EH)
    print(f"     h = {h:<7g}: hydrogen grid {', '.join(f'{x:.3f}' for x in wH*EH)};  old {', '.join(f'{x:.2f}' for x in wo*EH)};  log-ct {', '.join(f'{x:.3f}' for x in wn*EH)}")
gl_new = np.array(gl_new); gl_old = np.array(gl_old)
d_old = np.diff(gl_old[:, 0]); d_new = np.diff(gl_new[:, 0])
check(all(abs(d_old[i + 1]) > abs(d_old[i]) for i in range(len(d_old) - 1)), "old scheme: lowest level runs away (steps " + ", ".join(f"{x:.0f}" for x in d_old) + " eV): not convergent")
check(all(abs(d_new[i + 1]) < 0.75 * abs(d_new[i]) for i in range(len(d_new) - 1)), "log counterterm: steps shrink geometrically (" + ", ".join(f"{x:.2f}" for x in d_new) + " eV): CONVERGENT")
w_an_grid = levels_an(g2, c_grid / (g2 / math.pi)) * EH
ex = [extrap(gl_new[:, j]) for j in range(3)]
for j, (lab) in enumerate(("lowest", "second", "third")):
    check(abs(ex[j][0] / w_an_grid[j] - 1) < 0.01, f"{lab} level: grid extrapolated {ex[j][0]:.3f} eV (h^{ex[j][1]:.2f}) vs analytic renormalized solution at lam_grid {w_an_grid[j]:.3f} eV")

# ================================================================ R3
banner("R3. Universal renormalization: what the free-electron condition fixes, and the converged shifts for natural scale choices")
check(all(abs(D_an(0.3 / EH * 1000, g2, lam, 0.0)[0] - D_an(0.3 / EH * 1000, g2, 0.0, 0.0)[0]) < 1e-12 for lam in (-5.0, 3.0, 1e6)),
      "Z = 0: D(E) is independent of lam -> the free-electron all-pass condition (and any free scattering parameter) cannot fix lam")
print("   lam is the finite part of the counterterm multiplying Z g^2/pi; it is universal if one value is used for every Z (operator ~ Z a^+a),")
print("   atom-specific if chosen per atom.  It is a NEW parameter beyond tau_c.  Natural choices: mu = 1/a0 (lam = 0), mu = k_gamma (lam = -ln k_gamma),")
print("   mu = m_e c/hbar = 1/(alpha a0) (lam = -ln 137.036), and the grid scheme lam_grid.  Converged shifts (eV; shift = level - E_n):")
nat = {}
for tc in TAUS:
    g2t = g2_of(tc); kg = math.sqrt(2 * gam_au(tc))
    for name, lam in (("mu=1/a0", 0.0), ("mu=k_gamma", -math.log(kg)), ("mu=m_e c/hbar", -math.log(1 / ALPHA)), ("grid scheme", c_grid / (g2 / math.pi))):
        w = levels_an(g2t, lam) * EH
        En = np.array([-EH / 2, -EH / 8, -EH / 18])
        # identify: lowest root <-> 1S, second <-> 2S (the mode is hybridized with 1S at these lam)
        s1, s2 = w[0] - En[0], w[1] - En[1]
        nat[(tc, name)] = (w, s1, s2)
        print(f"     tau_c = {tc:.2f} as, {name:14s} lam = {lam:+.3f}: levels {w[0]:.3f}, {w[1]:.4f}, {w[2]:.4f};  1S shift {s1:+.2f}, 2S shift {s2:+.3f}, 1S-2S shift {s1-s2:+.2f}")
allS = [abs(v[1]) for v in nat.values()]
check(min(allS) > 5.0, f"for every natural scale choice the converged 1S shift is {min(allS):.1f}-{max(allS):.1f} eV: finite, but 10^14-10^16 times the 1S-2S precision")

# ================================================================ R4
banner("R4. Tuning: is there ANY lam that keeps both the keV delay and hydrogen spectroscopy?")
h10 = HPLANCK * 10.0
tol_1s2s = h10
tol_1s3s = HPLANCK * 0.72e3
dfs = (2 / 3) * ALPHA ** 4 * MEC2 * (0.8482 / LBAR_C_FM) ** 2
tol_rp = dfs * 2 * 0.0038 / 0.8482
print(f"   CITED: f(1S-2S) = 2 466 061 413 187 035(10) Hz (Parthey et al., PRL 107, 203001 (2011)) -> 10 Hz = {tol_1s2s:.2e} eV")
print(f"   CITED: f(1S-3S) = 2 922 743 278 665.79(72) kHz, r_p = 0.8482(38) fm (Grinin et al., Science 370, 1061 (2020)) -> 0.72 kHz = {tol_1s3s:.2e} eV")
print(f"   DERIVED (leading-order finite-size formula (2/3)(Z alpha)^4 m c^2 (r_p/lambdabar_C)^2, ASSUMED): 1S finite-size shift {dfs:.2e} eV = {dfs/HPLANCK/1e6:.2f} MHz;")
print(f"     its uncertainty from delta r_p = 0.0038 fm is {tol_rp:.2e} eV = {tol_rp/HPLANCK/1e3:.1f} kHz.  ASSUMED QED-experiment tolerance for an extra 1S shift: this value.")
g2 = g2_of(0.35); V1 = g2 / math.pi * EH ** 2
print(f"   Exact relation near the pole (DERIVED): delta_1S = V_1S^2/(E_1 - eps_R - R_1),  V_1S^2 = g^2/pi = {V1:.4g} eV^2 (tau_c = 0.35 as), eps_R = lam g^2/pi.")
print("   => |delta_1S| <= t needs |E_1 - eps_R - R_1| >= V^2/t, i.e. the mode pushed |eps_R| >~ V^2/t from threshold.  The SAME D(E) controls H photoionization.")
lamscan = np.concatenate([-np.logspace(16, -2, 181), [0.0], np.logspace(-2, 16, 181)])
rows = []
for lam in lamscan:
    sh = [shift_exact(n, g2, lam) * EH for n in (1, 2, 3)]
    taus = [tau_model(E, g2, lam) / tau_allpass(E, 0.35) for E in (1000.0, 5000.0, 13000.0)]
    rows.append((lam, sh, taus))
print("   Level deviation = distance from E_n (n = 1, 2, 3) to the NEAREST level of the coupled spectrum (generous: ignores which level is which).")
res = {}
for tname, tol in (("1S-2S experiment, 10 Hz", tol_1s2s), ("r_p-limited QED test, ~10 kHz", tol_rp), ("1 MHz", HPLANCK * 1e6), ("1 GHz", HPLANCK * 1e9), ("1 meV", 1e-3), ("0.1 eV", 0.1)):
    ok = [r for r in rows if max(abs(x) for x in r[1]) <= tol]
    best = max((max(abs(x) for x in r[2]) for r in ok), default=0.0)
    lam_min = min((abs(r[0]) for r in ok), default=float('nan'))
    res[tname] = best
    print(f"     tolerance {tname:32s} ({tol:.1e} eV): needs |lam| >= {lam_min:.2e} (|eps_R| >= {lam_min*g2/math.pi*EH:.1e} eV); best |tau_H/tau_allpass| at 1, 5, 13 keV = {best:.1e}")
check(res["r_p-limited QED test, ~10 kHz"] < 1e-9, f"at the ~10 kHz QED-experiment level the mode-induced H photoionization delay is <= {res['r_p-limited QED test, ~10 kHz']:.1e} of the all-pass value: the delay is gone")
check(res["1 meV"] < 2e-3, f"even at a 1 meV tolerance (2.4e10 x looser than 1S-2S) the delay is <= {res['1 meV']*100:.2f}% of the all-pass value; at 0.1 eV it is <= {res['0.1 eV']*100:.0f}%")
Lmod = np.linspace(-50, 50, 401)
gdev = [max(abs(shift_exact(n, g2, L)) for n in (1, 2, 3)) * EH for L in Lmod]
im = int(np.argmin(gdev))
print(f"   Best moderate tuning (|lam| <= 50, i.e. |eps_R| <= {50*g2/math.pi*EH:.0f} eV): min over lam of max_n |deviation| = {gdev[im]:.3f} eV at lam = {Lmod[im]:+.2f}")
print("     (the deviation falls only as 1/|lam| toward the edge of the window, as the pole relation requires)")
g9 = g2_of(0.90)
lam9 = [L for L in np.logspace(8, 16, 161) if max(abs(shift_exact(n, g9, s_ * L)) for n in (1, 2, 3) for s_ in (1,)) * EH <= tol_rp and max(abs(shift_exact(n, g9, -L)) for n in (1, 2, 3)) * EH <= tol_rp]
L9 = min(lam9)
r9 = max(abs(tau_model(E, g9, sg * L9) / tau_allpass(E, 0.90)) for E in (1000.0, 5000.0, 13000.0) for sg in (1, -1))
print(f"   tau_c = 0.90 as (V_1S^2 = {g9/math.pi*EH**2:.3g} eV^2): ~10 kHz needs |lam| >= {L9:.2e} (|eps_R| >= {L9*g9/math.pi*EH:.1e} eV); keV delay then <= {r9:.1e} of the all-pass")
check(r9 < 1e-8, "tau_c = 0.90 as: same conclusion")
check(gdev[im] > 1e9 * tol_rp, f"no moderate lam brings all of 1S, 2S, 3S within {gdev[im]:.2f} eV of hydrogen (> 10^9 x the QED-experiment tolerance)")
# FITTED lam: best keV delay match in hydrogen
Egrid = np.linspace(1000.0, 13000.0, 13)
def mism(L):
    return float(np.sqrt(np.mean([(tau_model(E, g2, L) / tau_allpass(E, 0.35) - 1) ** 2 for E in Egrid])))
Ls = np.linspace(-30, 30, 601); ms = [mism(L) for L in Ls]
Lb = Ls[int(np.argmin(ms))]
Lf = np.linspace(Lb - 0.1, Lb + 0.1, 201); mf = [mism(L) for L in Lf]; Lb = Lf[int(np.argmin(mf))]
s1b, s2b, s3b = (shift_exact(n, g2, Lb) * EH for n in (1, 2, 3))
wb = levels_an(g2, Lb, nlev=4) * EH
print(f"   FITTED: lam that best reproduces the all-pass delay for hydrogen at 1-13 keV: lam = {Lb:.3f} (rms relative mismatch {min(mf):.2f}); coupled levels {', '.join(f'{x:.2f}' for x in wb)} eV;")
print(f"     nearest-level deviations from 1S, 2S, 3S: {s1b:+.2f}, {s2b:+.3f}, {s3b:+.3f} eV")
check(abs(s1b) > 1.0, "the delay-optimised lam rearranges the spectrum by eV: excluded")


# ================================================================ R5 (added after the Claude review of the v5.7 draft)
banner("R5. g_c^2 in eV, the size of lam, and why the tolerance is the e-H vs mu-H r_p consistency")
for tc in TAUS:
    g2t = g2_of(tc)
    print(f"   tau_c = {tc:.2f} as: g_c^2 = {g2t:.2f} E_h^2 a0^3 = {g2t*EH**2:.4g} eV^2 a0^3, FIXED by the free-electron width condition Gamma_w(gamma) = 2 gamma (A.3);"
          f" eps_R per unit lam = g_c^2 Z/(pi a0^3) = {g2t/math.pi*EH:.1f} eV")
check(abs(g2_of(0.35) - 52.2) < 0.05 and abs(g2_of(0.90) - 32.6) < 0.05, "g_c^2 = 52.2 and 32.6 E_h^2 a0^3 as printed in A.3: lam is then the only free parameter (Z = 0 check above)")
def lam_needed(g2v, t):
    out = []
    for sg in (1, -1):
        lo, hi = 1e2, 1e16
        for _ in range(120):
            mid = math.sqrt(lo * hi)
            if max(abs(shift_exact(n, g2v, sg * mid)) for n in (1, 2, 3)) * EH <= t: hi = mid
            else: lo = mid
        out.append(hi)
    return max(out)
lam_an = EH / tol_rp
lamA = lam_needed(g2, tol_rp); lamB = lam_needed(g9, tol_rp)
print(f"   ~10 kHz: analytic |lam| >= V_1S^2/(t g_c^2/pi) = E_h/t = {lam_an:.3e} (independent of tau_c); bisection {lamA:.3e} (0.35 as), {lamB:.3e} (0.90 as)")
check(abs(lamA / lam_an - 1) < 0.01 and abs(lamB / lam_an - 1) < 0.01, "the required |lam| is E_h/t = 6.5e11 for both tau_c (the R4 scan's 7.9e11 / 7.1e11 are its 0.1-decade grid points)")
print(f"   renormalization scale mu = exp(-lam)/a0 -> log10(mu a0) = -/+{lam_an/math.log(10):.2e}: mu = 10^(-/+2.8e11)/a0, not a physical scale")
# contact shift has the finite-size n-dependence
L = 1e12
d = [shift_exact(n, g2, L) for n in (1, 2, 3)]
rat = [d[i] * (i + 1) ** 3 / d[0] for i in range(3)]
check(all(abs(r - 1) < 1e-9 for r in rat), f"at |lam| = 1e12 the shifts scale exactly as |psi_ns(0)|^2 ~ 1/n^3 (n^3 dE_n/dE_1 - 1 = {rat[1]-1:.1e}, {rat[2]-1:.1e}): the finite-size pattern, s-states only")
print("   => for electronic hydrogen alone the contact shift is absorbed into r_p^2 (Delta r^2 = dE_1S / [(2/3) alpha^4 m c^2 / lambdabar_C^2]);")
print("      only a probe that does not couple to the mode (muonic hydrogen; the mode is electron-specific, ASSUMED) separates them.")
cfs = (2 / 3) * ALPHA ** 4 * MEC2 / LBAR_C_FM ** 2       # eV per fm^2 (1S)
print(f"   1S finite-size coefficient {cfs:.3e} eV/fm^2; the ~10 kHz tolerance = Delta r^2 of {tol_rp/cfs:.4f} fm^2 = 2 r_p dr_p with dr_p = 0.0038 fm")
# CITED (PubMed abstracts fetched 2026-12-01): Grinin 2020 r_p = 0.8482(38) fm; Antognini (CREMA) 2013 r_E = 0.84087(39) fm; PRad 2019 0.831(7)(12) fm
rH, sH, rMu, sMu = 0.8482, 0.0038, 0.84087, 0.00039
dr2 = rH ** 2 - rMu ** 2; sdr2 = math.hypot(2 * rH * sH, 2 * rMu * sMu)
lim2 = abs(dr2) + 2 * sdr2
t_mu = cfs * lim2
print(f"   e-H (Grinin) vs mu-H (CREMA): r_eH^2 - r_muH^2 = {dr2:+.4f} +- {sdr2:.4f} fm^2 ({dr2/sdr2:.1f} sigma); |Delta r^2| <= {lim2:.4f} fm^2 at 2 sigma")
rP, sP = 0.831, math.hypot(0.007, 0.012)
dr2P = rP ** 2 - rMu ** 2; sdr2P = math.hypot(2 * rP * sP, 2 * rMu * sMu)
print(f"   e-p (PRad) vs mu-H: {dr2P:+.4f} +- {sdr2P:.4f} fm^2 -> |Delta r^2| <= {abs(dr2P)+2*sdr2P:.4f} fm^2 (weaker; in Born approximation a constant contact amplitude also mimics r_p^2 in e-p scattering)")
lam_mu = lam_needed(g2, t_mu)
dl = max(abs(tau_model(E, g2, sg * lam_mu) / tau_allpass(E, 0.35)) for E in (1000.0, 5000.0, 13000.0) for sg in (1, -1))
print(f"   r_p-consistency tolerance t = {t_mu:.2e} eV = {t_mu/HPLANCK/1e3:.0f} kHz -> |lam| >= {lam_mu:.2e} (|eps_R| >= {lam_mu*g2/math.pi*EH:.1e} eV); keV delay <= {dl:.1e} of the all-pass")
check(dl < 1e-9, "with the looser e-H vs mu-H consistency tolerance the keV delay is still < 1e-9 of the all-pass value: conclusion unchanged")
check(abs(HPLANCK * 1e4 - 4.1e-11) < 0.05e-11 and abs(V1 / (HPLANCK * 1e4) / 3e14 - 1) < 0.05,
      f"(review reproduction) 10 kHz = {HPLANCK*1e4:.2e} eV and |D| >~ V_1S^2/t = {V1/(HPLANCK*1e4):.2e} eV")

banner("VERDICT")
print("""   * Convergence: with the logarithmic counterterm (g^2 Z/pi) ln h the grid levels converge (geometric steps) to the analytic renormalized
     solution; the v5.6 non-convergence was the uncancelled Z ln h divergence, not a numerical artefact.  (DERIVED)
   * The finite part lam of that counterterm is not fixed by any free-electron (Z = 0) datum; it is one new universal parameter.  (DERIVED)
   * For natural scale choices the converged 1S shift is 22-349 eV.  For ANY lam, |delta_1S| x |E_1 - eps_R - R_1| = V_1S^2 ~ 1.2e4 eV^2,
     and the same D(E) sets the hydrogen photoionization delay: spectroscopy at the kHz level forces |eps_R| ~ 10^14-10^15 eV and
     suppresses the keV delay to <~10^-10 of the all-pass value.  No value of lam keeps both.  Verdict: the renormalized contact model does NOT survive the
     hydrogen test, with any amount of tuning of its one free parameter.  (DERIVED within the ASSUMED model; tolerance ASSUMED from CITED data)
   * Not tested: vertices not located at the nucleus, extended (non-contact) form factors, several modes, relativistic/Dirac treatment.""")
print(f"\n   runtime {time.time()-t_start:.0f} s")
print("\nALL PASS" if not FAILS else "\nFAILURES: " + "; ".join(FAILS))
sys.exit(1 if FAILS else 0)
