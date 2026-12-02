#!/usr/bin/env python3
"""Referee audit of working paper v5.5 (Dan's message t272u): checks for the Hamiltonian note's audit section 2.   NumPy + stdlib only.

Sections
  R0  independent re-computation of the referee's numerical table (hbar from NIST, exact in eV s)
  RA  rephasing: RABBITT-type two-path toy; consistent basis rephasing is invisible, H on the ionisation amplitude only is not
  RB  neutral scalar g phi psibar psi: real emission e -> e + phi is kinematically forbidden for a free electron
  RC  contact vertex: normalisation, matrix element, validity parameter, self-consistent and grid (non-perturbative) checks
  RD  threshold phase: Levinson sign, effective-range analyticity, H = S versus H = exp(i delta) (Watson)
  RE  photon-side phase: common phase cancels; an unreferenced relative phase does not
  RN  nondipole parameter k a0 at the quoted photon energies
  RG  gas-monitor tolerance: measured agreement / reported uncertainty / assumed tolerance / derived bound
Labels: DERIVED (computed here), ASSUMED (model choice), CITED (value from a source fetched 2026-12-01; see the note), UNVERIFIED.
"""
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import allpass_streaking_spec as sp   # noqa: E402  (HBAR in eV s, tg_allpass)

FAILS = []
HB = sp.HBAR * 1e18                  # eV as (CITED: NIST CODATA 2022 hbar = 6.582119569e-16 eV s, exact)
EH = 27.211386245981                 # eV, CITED NIST CODATA 2022 Hartree energy
MEC2 = 0.51099895069e6               # eV, CITED NIST CODATA 2022
ALPHA = 7.2973525643e-3              # CITED NIST CODATA 2022
A0 = 5.29177210544e-11               # m, CITED NIST CODATA 2022
C = 299792458.0                      # m/s, exact
H_EVS = 2 * math.pi * sp.HBAR
TAUS = (0.35, 0.9)


def check(ok, msg):
    print(("  PASS " if ok else "  FAIL ") + msg)
    if not ok:
        FAILS.append(msg)


def gam_of(tc):
    return HB / (tc / 2.0)


def banner(s):
    print("\n" + "=" * 100 + "\n" + s + "\n" + "=" * 100)


def tau_bound(eps, E):
    """tau (zs) at which 1-|H_mp|^2 = eps for kinetic energy E (eV): x = sqrt(eps/(1-eps)), tau = hbar x / E."""
    return HB * 1000.0 * math.sqrt(eps / (1 - eps)) / E


# ------------------------------------------------------------------------------------------------ R0
banner("R0. Independent recomputation of the referee's table (DERIVED; hbar CITED NIST)")
SI_K, AR_K, SI_L3 = 1839.0, 3205.9, 99.42        # eV, X-ray Data Booklet values already used in the paper / repo (CITED there)
rows = [
    ("Si 5 keV, 5%",       tau_bound(0.05, 5000 - SI_K), 48.0, 47.77),
    ("Si 5 keV, 10%",      tau_bound(0.10, 5000 - SI_K), 69.0, 69.41),
    ("Si 20 keV, 5%",      tau_bound(0.05, 20000 - SI_K), 8.3, 8.315),
    ("Ar 4.4 keV, 4%",     tau_bound(0.04, 4400 - AR_K), 113.0, 112.53),
    ("Si 5 keV, 1% (cond.)", tau_bound(0.01, 5000 - SI_K), 21.0, 20.93),
    ("Si 1.5 keV L3, 1% (cond.)", tau_bound(0.01, 1500 - SI_L3), 47.0, 47.25),
]
for name, v, paper, ref in rows:
    print(f"   {name:28s}: computed {v:8.3f} zs   paper {paper:6.1f}   referee {ref:7.3f}")
    check(abs(v - ref) < 0.05 and abs(v - paper) < 0.6, f"{name}: agrees with paper (rounding) and referee")
for tc, ref in zip(TAUS, (3761.21, 1462.69)):
    check(abs(gam_of(tc) - ref) < 0.02, f"gamma(tau_c = {tc}) = {gam_of(tc):.2f} eV (referee {ref})")
check(abs(A0 / C * 1e21 - 176.51) < 0.02, f"a0/c = {A0/C*1e21:.2f} zs (referee 176.51)")
check(abs(0.074e-9 / C * 1e21 - 246.84) < 0.02, f"0.74 Angstrom / c = {0.074e-9/C*1e21:.2f} zs (referee 246.84)")
for tc in TAUS:
    g = gam_of(tc)
    drift = g / math.pi * math.log(5000.0 / 10.0)
    print(f"   tau_c = {tc}: half-line drift (gamma/pi) ln 500 = {drift:.0f} eV = {drift/g:.3f} gamma")
check(abs(math.log(500) / math.pi - 1.978) < 1e-3, "drift = (1/pi) ln 500 = 1.978 gamma (both tau_c): referee confirmed")
# kinetic energy of the quoted gas test
print(f"   Ar K at 4.4 keV photons: E_kin = {4400 - AR_K:.1f} eV; |H|^2 at tau_c = 0.35 as: {1/(1+((4400-AR_K)*0.35/HB)**2):.3f}")

# ------------------------------------------------------------------------------------------------ RA
banner("RA. Rephasing |E> -> exp(i chi(E))|E>: when is an all-pass factor an observable delay?  (DERIVED toy; RMP 87, 765 CITED for the structure)")
rng = np.random.default_rng(5)
hw = 1.55                                   # eV, IR photon
Ef = 3000.0                                 # eV, sideband kinetic energy
Ea, Ee = Ef - hw, Ef + hw                   # intermediate energies: absorb IR from Ea ; emit IR from Ee
Dd = {E: rng.normal() + 1j * rng.normal() for E in (Ea, Ee)}                # photoionisation amplitudes D(E) = <E|d|g>
Cc = {E: rng.normal() + 1j * rng.normal() for E in (Ea, Ee)}                # cc amplitudes C(Ef, E) = <Ef|V_L|E>
Hap = lambda E, g: (E - 1j * g) / (E + 1j * g)
g_ = gam_of(0.9)


def rabbit_phase(D, Cm):
    Ma = Cm[Ea] * D[Ea]                      # path 1
    Me = Cm[Ee] * D[Ee]                      # path 2
    return np.angle(Me * np.conj(Ma))        # phase of the 2 omega oscillation (sideband interference)


phi0 = rabbit_phase(Dd, Cc)
chi = {E: rng.uniform(0, 2 * np.pi) for E in (Ea, Ee, Ef)}                  # arbitrary, even erratic, basis phases
D1 = {E: np.exp(-1j * chi[E]) * Dd[E] for E in Dd}
C1 = {E: np.exp(-1j * chi[Ef] + 1j * chi[E]) * Cc[E] for E in Cc}
phi1 = rabbit_phase(D1, C1)
check(abs(np.angle(np.exp(1j * (phi1 - phi0)))) < 1e-12, f"consistent rephasing of D, C (and the detector state): RABBIT phase unchanged ({abs(np.angle(np.exp(1j*(phi1-phi0)))):.1e} rad)")
D2 = {E: Hap(E, g_) * Dd[E] for E in Dd}                                      # all-pass on the ionisation amplitude only
phi2 = rabbit_phase(D2, Cc)
dphi = np.angle(np.exp(1j * (phi2 - phi0)))
tau_rab = HB * dphi / (2 * hw)                                                # as ; delay = phase / (2 omega), 2 hbar omega = 2 hw
tau_g = sp.tg_allpass(Ef, 0.9)
print(f"   H on D only: RABBIT phase shift {dphi:+.6f} rad -> delay {tau_rab*1000:.3f} zs ; all-pass group delay at {Ef:.0f} eV: {tau_g*1000:.3f} zs")
check(abs(tau_rab - tau_g) < 5e-3 * abs(tau_g) + 1e-6, "an all-pass factor entering D (but not C) is read out as its group delay (finite-difference over 2 hbar omega)")
# H also on the cc transition and detector state, as a consistent unitary U = diag(H) on the continuum would do:
C3 = {E: Hap(Ef, g_) * np.conj(Hap(E, g_)) * Cc[E] for E in Cc}               # |E>' = H*(E)|E>: C' = H(Ef) H*(E) C, D' = H(E) D
phi3 = rabbit_phase(D2, C3)
check(abs(np.angle(np.exp(1j * (phi3 - phi0)))) < 1e-12, "H on D AND on the cc matrix elements (consistent unitary on the continuum): the delay cancels exactly")
print("   => observability criterion: the factor must multiply the ionisation (pump) amplitude D(E) but NOT the continuum-continuum probe amplitudes and not the detector projection,")
print("      i.e. it must be a property of the emission vertex / of the free-asymptotic reference (RMP 87, 765: delay = hbar d arg<E|z|g>/dE; RABBIT t_R = atomic delay + cc shift).")

# ------------------------------------------------------------------------------------------------ RB
banner("RB. Neutral scalar g phi psibar psi: can the free electron radiate a real phi?  (DERIVED kinematics)")
def min_excess(pkin_eV, m_phi, ngrid=2000):
    p = math.sqrt((pkin_eV + MEC2) ** 2 - MEC2 ** 2)              # eV/c
    kk = np.geomspace(1e-3, 20 * p, ngrid)                       # |k| in eV/c, from 1 meV/c
    ct = np.linspace(-1, 1, 801)
    K, CT = np.meshgrid(kk, ct)
    pq2 = p ** 2 + K ** 2 - 2 * p * K * CT
    dE = np.sqrt(MEC2 ** 2 + pq2) + np.sqrt(m_phi ** 2 + K ** 2) - np.sqrt(MEC2 ** 2 + p ** 2)
    return dE.min(), K.ravel()[dE.argmin()]
for kin in (10.0, 5000.0, 12800.0):
    for mphi in (0.0, 1.0, 1e3):
        dEmin, kat = min_excess(kin, mphi)
        print(f"   electron KE {kin:8.0f} eV, m_phi = {mphi:7.1f} eV: min over (k, angle) of E(p-k)+E_phi(k)-E(p) = {dEmin:.3e} eV (at |k| = {kat:.2e} eV/c; for m_phi = 0 the excess -> 0 only as k -> 0)")
        check(dEmin > 0, "energy conservation cannot be satisfied for any k > 0: no real emission e -> e + phi from a free electron")
print("   Invariant-mass argument: (e + phi) has invariant mass >= m_e + m_phi > m_e, so the on-shell electron is stable against phi emission for any m_phi >= 0.")
print("   => the free-electron self-energy of a neutral scalar has Im Sigma = 0 on shell (mass renormalisation only): NO width and no all-pass phase for a free electron.")
print("   With a recoiling ion present, e + ion -> e + ion + phi is allowed above threshold (|S| < 1, inelastic); exchange of virtual phi with the ion is an ordinary Yukawa potential")
print("   (target-dependent short-range phase shift, delta -> 0 at high E in Born approximation). Not computed here: whether a strongly coupled variant could mimic the all-pass (UNVERIFIED).")

# ------------------------------------------------------------------------------------------------ RC
banner("RC. The 37 eV hydrogen shift: normalisation, matrix element, validity condition, non-perturbative checks")
print("   Vertex (ASSUMED): V = g_c a^+ psi(0), psi(0) = sum_k c_k/sqrt(Vol); free density of states at the origin rho(E) = m k/(2 pi^2 hbar^2)  [atomic units: k/(2 pi^2) per E_h per a0^3]")
print("   Width Gamma_w(E) = 2 pi g_c^2 rho(E)  = 2 a sqrt(E);  matching Gamma_w(E* = gamma) = 2 gamma  =>  g_c^2 = gamma/(pi rho(gamma)),  a = sqrt(gamma);  mode at eps0' = 0.")
print("   Bound s state n: V_n = g_c psi_ns(0), |psi_ns(0)|^2 = 1/(pi n^3 a0^3) (point nucleus, Z = 1).  Mode propagator (renormalised, E < 0): G_a^-1(E) = E - a sqrt(-E).")
res = {}
for tc in TAUS:
    gam = gam_of(tc); gh = gam / EH
    k = math.sqrt(2 * gh); rho = k / (2 * math.pi ** 2)
    gc2 = gh / (math.pi * rho)                      # E_h^2 a0^3
    a = math.sqrt(gh)                               # E_h^{1/2}
    out = {}
    for n in (1, 2):
        En = -0.5 / n ** 2
        V2 = gc2 / (math.pi * n ** 3)               # E_h^2
        den = En - a * math.sqrt(abs(En))
        d1 = V2 / den                               # first-order with dressed mode ("37 eV" convention)
        lam = math.sqrt(V2) / abs(den)              # mixing amplitude V_n / |E_n - Sigma-dressed mode|
        # self-consistent (Brillouin-Wigner): E = E_n + V2/(E - a sqrt(-E))
        Es = -np.geomspace(1e-4, 50.0, 400001)       # E_h, negative energies
        f = Es - En - V2 / (Es - a * np.sqrt(-Es))
        roots = []
        s = np.sign(f)
        for i in np.where(s[1:] * s[:-1] < 0)[0]:
            lo, hi = Es[i], Es[i + 1]
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                fm = mid - En - V2 / (mid - a * math.sqrt(-mid))
                if np.sign(fm) == np.sign(f[i]): lo = mid
                else: hi = mid
            roots.append(0.5 * (lo + hi))
        out[n] = dict(En=En, V=math.sqrt(V2) * EH, den=den * EH, d1=d1 * EH, lam=lam, ratio=abs(d1) / abs(En), roots=[r * EH for r in sorted(roots)])
    res[tc] = (gc2, a, out)
    print(f"   tau_c = {tc}: gamma = {gam:.1f} eV; k_gamma = {k:.3f}/a0; rho(gamma) = {rho:.4f}; g_c^2 = {gc2:.3f} E_h^2 a0^3 = {gc2*EH**2:.0f} eV^2 a0^3; a = {a:.4f} E_h^1/2")
    for n in (1, 2):
        o = out[n]
        print(f"      n = {n}: V_n = {o['V']:.1f} eV; denominator E_n - a sqrt|E_n| = {o['den']:.0f} eV; mixing V/|den| = {o['lam']:.2f}; first-order shift {o['d1']:+.1f} eV = {o['ratio']:.1f} x |E_n|; "
              f"BW self-consistent level {', '.join(f'{r:.1f}' for r in o['roots'][:3])} eV (shift {', '.join(f'{r-o['En']*EH:+.1f}' for r in o['roots'][:3])} eV)")
    d12 = out[1]['d1'] - out[2]['d1']
    print(f"      first-order 1S-2S shift: {d12:+.1f} eV (the note's '37 eV')")
check(all(36.0 < abs(res[tc][2][1]['d1'] - res[tc][2][2]['d1']) < 38.5 for tc in TAUS), "first-order 1S-2S shift reproduces the note: 36.7-38.1 eV")
check(all(res[tc][2][1]['ratio'] > 1.0 for tc in TAUS), "validity condition |shift| << |E_n| FAILS (shift/binding = 3.7-3.8 for 1S): first order is not quantitatively valid")
print("   Validity condition for first-order perturbation theory: |V_n| << |E_n - eps0' - Sigma_a(E_n)| and |shift_n| << min(|E_n|, level spacing).  Both are violated (mixing amplitude 0.3-0.6; shift/binding ~ 4).")
print("   => the 37 eV is an uncontrolled perturbative WARNING of the scale, not a prediction.  Non-perturbative checks follow.")

print("\n   Grid diagonalisation (non-perturbative): s-wave hydrogen on a uniform radial grid (spacing h, R = 40 a0, finite-difference kinetic term, point nucleus) + mode a coupled to psi(0) ~ u(h)/(h sqrt(4 pi)).")
print("   The bare mode energy is fixed by the FREE (Z = 0) grid: eps_bare = -C(h), where Sigma_free(E<0) = C(h) + a sqrt(-E) (the linearly UV-divergent constant is absorbed, i.e. eps0' = 0).")
print("   Check of the calibration, then eigenvalues of the full (N+1) matrix:")


def grid_case(gamma_eV, h, R=40.0):
    gh = gamma_eV / EH; k = math.sqrt(2 * gh); rho = k / (2 * math.pi ** 2); gc2 = gh / (math.pi * rho); a = math.sqrt(gh)
    N = int(round(R / h)); r = h * np.arange(1, N + 1)
    off = -0.5 / h ** 2 * np.ones(N - 1)
    def Hm(Z):
        return np.diag(1.0 / h ** 2 - Z / r) + np.diag(off, 1) + np.diag(off, -1)
    vec = np.zeros(N); vec[0] = math.sqrt(gc2) / (math.sqrt(4 * math.pi) * h ** 1.5)
    w0, v0 = np.linalg.eigh(Hm(0.0)); c = v0.T @ vec
    Es = np.array([-0.1, -0.3, -0.6])
    Cs = [np.sum(c ** 2 / (E - w0)) - a * math.sqrt(-E) for E in Es]
    Cmean = float(np.mean(Cs)); spread = float(np.max(Cs) - np.min(Cs))
    w1 = np.linalg.eigvalsh(Hm(1.0))[:3]
    Hf = np.zeros((N + 1, N + 1)); Hf[:N, :N] = Hm(1.0); Hf[N, N] = -Cmean; Hf[:N, N] = vec; Hf[N, :N] = vec
    wf, vf = np.linalg.eigh(Hf)
    return Cmean, spread, w1 * EH, wf[:4] * EH, vf[N, :4] ** 2


grid = {}
t0 = time.time()
for tc in TAUS:
    for h in (0.04, 0.02, 0.01):
        Cm, spr, w1, wf, aw = grid_case(gam_of(tc), h)
        grid[(tc, h)] = (Cm, spr, w1, wf, aw)
        print(f"   tau_c = {tc}, h = {h:.2f} a0: C(h) = {Cm:8.1f} E_h (calibration spread {spr:.2f}); hydrogen grid 1S,2S,3S = {w1[0]:.3f}, {w1[1]:.3f}, {w1[2]:.3f} eV;")
        print(f"        with the vertex: lowest levels {', '.join(f'{x:.2f}' for x in wf)} eV (mode weight of lowest {aw[0]:.2f})")
print(f"   (grid runtime {time.time()-t0:.0f} s)")
for tc in TAUS:
    l1 = [grid[(tc, h)][3][0] for h in (0.04, 0.02, 0.01)]
    l2 = [grid[(tc, h)][3][1] for h in (0.04, 0.02, 0.01)]
    check(all(abs(grid[(tc, h)][1]) < 0.01 * abs(grid[(tc, h)][0]) for h in (0.04, 0.02, 0.01)), f"tau_c = {tc}: free-space calibration Sigma_free = C + a sqrt(-E) holds to < 1% (constant C varies < 1% across E = -0.1...-0.6 E_h)")
    check(l1[0] > l1[1] > l1[2] and abs(l1[2] - l1[1]) > 0.1 * abs(l1[1]), f"tau_c = {tc}: lowest level does NOT converge with h ({l1[0]:.0f}, {l1[1]:.0f}, {l1[2]:.0f} eV): UV-sensitive: the contact model is not controlled as it stands")
    check(all(x > -14.0 + 0.0 and x < -3.5 for x in l2), f"tau_c = {tc}: the next level moves from -3.40 eV (2S) to {l2[0]:.1f}, {l2[1]:.1f}, {l2[2]:.1f} eV: shift of order 4-5 eV, not of order 10 Hz")
print("   => non-perturbatively the s-wave spectrum is rearranged by O(10-100+) eV for this normalisation, and the 1S result is cutoff-dependent (not converged as h -> 0): the model with one")
print("      universal normalisation is not predictive in hydrogen as it stands. A renormalised version would need an extra counterterm; a UNIVERSAL counterterm fixed by one common")
print("      renormalisation condition need not break universality, an atom-specific one (or atom-specific eps0') would. Not computed: whether any renormalised version survives.")
print("      Robust: the shifts are not small compared to E_n and the 1S-2S interval at ANY of the three cutoffs; not robust: the number 37 eV (first order) and the 1S value (cutoff-dependent).")

# ------------------------------------------------------------------------------------------------ RD
banner("RD. Threshold behaviour of the phase: H(0) = -1, overall pi, Levinson sign, effective-range analyticity")
g1 = 1.0
# (i) phase and delay near threshold
x = np.array([1e-4, 1e-3, 1e-2])
argH = np.angle((x - 1j * g1) / (x + 1j * g1))           # in (-pi, pi]; -pi + 2x ...
unwrap = -2 * np.arctan(g1 / x)                         # continuous branch: -pi at 0+, 0 at infinity
print("   arg H(E) = -2 arctan(gamma/E): -pi at E -> 0+, 0 at E -> infinity.  arg H + pi = 2E/gamma - ...:",
      "  ".join(f"x={xx:g}: {u+math.pi:.3e} (2x = {2*xx:.1e})" for xx, u in zip(x, unwrap)))
check(np.allclose(unwrap + math.pi, 2 * x, rtol=1e-3), "arg H(E) + pi = 2E/gamma + O(E^3): LINEAR in E at threshold, finite delay 2 hbar/gamma at E -> 0")
# (ii) Levinson sign
print("   Levinson (CITED: Poliatzky hep-th/9302093 Eqs. 4-5, citing Levinson 1949, Newton 1960; local potential, V < 1/r^2 at 0 and falling faster than 1/r): eta_l(0) - eta_l(inf) = n_l pi,")
print("   and (n_0 + 1/2) pi for an s-wave zero-energy resonance: ALWAYS >= 0, i.e. the integrated Eisenbud-Wigner delay int tau dE = -2 hbar n pi is <= 0 for potential scattering.")
print("   Reading 1 (H = S = exp(2 i delta), the one-port): delta(0) - delta(inf) = -pi/2 : half-integer (zero-energy resonance) AND negative (needs a non-potential state: Friedrichs mode a / CDD-type).")
print("   Reading 2 (H = exp(i delta), Watson: arg D = delta, RMP 87, 765 Eq. 2.27 CITED; S = H^2):  delta(0) - delta(inf) = -pi : an integer winding, S(0) = +1, NO zero-energy resonance;")
print("             the sign is still opposite to Levinson, so one extra non-potential (elementary / CDD) state is still required.")
print("   The overall sign of H is irrelevant to the delay but NOT to S: a physical S -> 1 at E -> infinity (Born limit), which fixes the constant; the invariant is H(0)/H(infinity) = -1.")
Hs = lambda E: (E - 1j * g1) / (E + 1j * g1)
check(abs(Hs(1e-9) / Hs(1e9) + 1) < 1e-6 and abs((-Hs(1e-9)) / (-Hs(1e9)) + 1) < 1e-6, "H and -H both have H(0)/H(inf) = -1: the referee's 'overall pi freedom' does not remove the half-integer winding in Reading 1")
# (iii) effective-range analyticity: Omnes construction near threshold
def Lfun_general(theta_fun, xs, SMAX=1e8, n=60001):
    u = np.linspace(math.log(1e-9), math.log(SMAX), n); s = np.exp(u); du = u[1] - u[0]
    th = theta_fun(s); out = []
    for xv in np.atleast_1d(xs):
        thx = float(theta_fun(np.array([xv]))[0])
        d = s - xv
        f = np.where(np.abs(d) > 1e-12 * max(xv, 1.0), (th - thx) / d, 0.0)
        integ = np.sum(f * s) * du
        out.append((integ + thx * math.log((SMAX - xv) / xv) + 1.0 / SMAX * thx) / math.pi)
    return np.array(out)
th1 = lambda s: np.arctan(1.0 / s)            # Reading 1: arg F = arctan(gamma/E), theta(0+) = pi/2
xs = np.geomspace(1e-5, 3e-2, 14)
L1 = Lfun_general(th1, xs)
h1 = L1 + 0.5 * np.log(xs)                      # ln(Gamma/sqrt(x)) = ln2 + 0.5 ln x - 0.5 ln(1+x^2) + L = ln 2 - 0.5 ln(1+x^2) + h1
# fit h1 = c0 + A x ln x + B x
M = np.vstack([np.ones_like(xs), xs * np.log(xs), xs]).T
coef, *_ = np.linalg.lstsq(M, h1, rcond=None)
print(f"   Reading 1 Omnes F: ln[Gamma/sqrt(E)] near threshold = c0 + A (E/gamma) ln(E/gamma) + B (E/gamma): fit A = {coef[1]:.4f} (analytic expectation 1/pi = {1/math.pi:.4f}), c0 = {coef[0]:.4f}, B = {coef[2]:.3f}")
check(abs(coef[1] - 1 / math.pi) < 0.01, "the threshold expansion of Gamma(E) contains (E/(pi gamma)) ln E: a NON-ANALYTIC E ln E term (k^2 ln k), absent for short-range form factors analytic in k^2")
print("   Equivalent statement for the scattering phase (Reading 1, S = H = exp(2 i delta)): tan(delta) = -gamma/E, so cot(delta) = -E/gamma and k cot(delta) = -k^3/gamma: ODD in k;")
print("   a short-range potential has k cot(delta) analytic in k^2, i.e. EVEN in k (CITED qm.qft.org effective-range page; Bethe 1949): delta - delta(0) = -k a + O(k^3), no k^2 term.")
print("   => a finite delay at threshold needs delta - delta(0) ~ +2k^2/gamma (a k^2 term): absent for short-range forces; the all-pass needs a non-analytic (power-law, long-range-type) threshold structure.")
# Reading 2: Gamma ~ E at threshold
th2 = lambda s: 2 * np.arctan(1.0 / s)
xs2 = np.geomspace(1e-5, 1e-2, 8)
L2 = Lfun_general(th2, xs2)
G2 = 2 * xs2 * np.sin(2 * np.arctan(1.0 / xs2)) * np.exp(L2)
slope = np.polyfit(np.log(xs2), np.log(G2), 1)[0]
print(f"   Reading 2 (S = H^2): Gamma(E) ~ E^{slope:.2f} at threshold (vs the Wigner s-wave law E^0.5): also not a short-range threshold law.")
check(abs(slope - 1.0) < 0.05, "Reading 2 gives Gamma ~ E (slope 1), not sqrt(E): a different, equally non-Wigner threshold")
# (iv) the Watson reading is an identification, not a property of the Friedrichs model: a dipole coupled to the bare continuum gives a NON-unimodular amplitude
nfa = 3000; Lam_f = 40.0; eps_f = np.linspace(-Lam_f, Lam_f, nfa); dlf = eps_f[1] - eps_f[0]
Gf, e0f = 2.0, 3.0; Vf = math.sqrt(Gf * dlf / (2 * math.pi))
Hfa = np.zeros((nfa + 1, nfa + 1)); Hfa[:nfa, :nfa] = np.diag(eps_f); Hfa[nfa, nfa] = e0f; Hfa[:nfa, nfa] = Vf; Hfa[nfa, :nfa] = Vf
wfa, vfa = np.linalg.eigh(Hfa)
dvec = np.zeros(nfa + 1); dvec[:nfa] = 1.0
Dsq = (vfa.T @ dvec) ** 2
errs = []
for Ex in (-5.0, 0.0, 1.0, 5.0, 10.0):
    j = int(np.argmin(np.abs(wfa - Ex))); Ej = wfa[j]
    Dl = (Gf / (2 * math.pi)) * math.log(abs((Ej + Lam_f) / (Ej - Lam_f)))
    pred = (Ej - e0f) ** 2 / abs(complex(Ej - e0f - Dl, Gf / 2)) ** 2
    errs.append(abs(Dsq[j] - pred))
    print(f"   E = {Ej:6.3f}: |D|^2 = {Dsq[j]:.3f} (discretised model), |E - e0|^2/|F|^2 = {pred:.3f}")
check(max(errs) < 0.01, "dipole to the bare continuum: |D|^2 = |E - e0|^2/|F|^2 (Fano antiresonance), NOT unimodular: 'H = exp(i delta)' is a phenomenological identification (ASSUMED reading)")
print("   Verdict D: (a) the sign freedom does not remove the half-integer winding in Reading 1; (b) the zero-energy-resonance requirement is reading-dependent (absent in Reading 2);")
print("   (c) what survives in BOTH readings: negative Levinson winding (an elementary/CDD state) AND a non-analytic (non-short-range) threshold structure.")

# ------------------------------------------------------------------------------------------------ RE
banner("RE. Photon-side phase: a common, unreferenced phase cancels; an unreferenced RELATIVE phase does not (DERIVED toy)")
nom = 400
om = np.linspace(2000.0, 8000.0, nom)
gs_, gd_ = rng.normal(size=nom) + 1j * rng.normal(size=nom), rng.normal(size=nom) + 1j * rng.normal(size=nom)
Fp = lambda w: (w - 1j * gam_of(0.9)) / (w + 1j * gam_of(0.9))
den = 7000.0 - om + 0.05e3 * 1j
amp0 = np.sum(gs_ * gd_ / den)
amp_common = np.sum((gs_ * np.conj(Fp(om))) * (gd_ * Fp(om)) / den)                     # same F at emission and absorption (common reference)
amp_rel = np.sum((gs_ * np.conj(Fp(om))) * (gd_ * Fp(om) * np.exp(1j * om * 0.35 / HB)) / den)   # detector arm referenced to a different origin (extra path delay 0.35 as)
check(abs(amp_common - amp0) < 1e-10 * abs(amp0), f"common phase at source and detector: amplitude unchanged ({abs(amp_common-amp0)/abs(amp0):.1e})")
check(abs(amp_rel - amp0) > 0.05 * abs(amp0), f"phase referenced differently between the two arms: amplitude changes by {abs(amp_rel-amp0)/abs(amp0):.2f} (observable, like any optical path/group delay)")
print("   => wording: 'a common, unreferenced photon-side phase cancels in this source-to-detector measurement', not 'any universal photon-side phase is unobservable'.")

# ------------------------------------------------------------------------------------------------ RN
banner("RN. Nondipole parameter k a0 = E_photon a0/(hbar c) = E_photon / (alpha m_e c^2)  (DERIVED; constants CITED)")
print(f"   a0/c = {A0/C*1e21:.2f} zs;  k a0 = omega * (a0/c).  Orbital-scale parameter for a shell of effective charge Z: k a0/Z (ASSUMED orbital radius a0/Z).")
IP_NE_K = 870.2
cases = [("photon 5 keV (referee)", 5000.0), ("photon 12.8 keV (LCLS-II-HE top, referee)", 12800.0),
         ("5 keV KINETIC, Ne K: h nu = 5870.2 eV", 5000.0 + IP_NE_K), ("12.8 keV KINETIC, Ne K: h nu = 13670.2 eV", 12800.0 + IP_NE_K)]
for name, E in cases:
    ka0 = E / (ALPHA * MEC2)
    print(f"   {name:46s}: k a0 = {ka0:.3f}; k a0/Z = {ka0/1:.3f} (Z=1), {ka0/2:.3f} (Z=2), {ka0/10:.3f} (Z=10)")
check(abs(5000.0 / (ALPHA * MEC2) - 1.341) < 0.002 and abs(12800.0 / (ALPHA * MEC2) - 3.433) < 0.002, "referee's 1.34 and 3.43 verified for PHOTON energies 5 and 12.8 keV")
check(abs((5000.0 + IP_NE_K) / (ALPHA * MEC2) - 1.575) < 0.002, "the paper's 5 / 12.8 keV are KINETIC energies of the fast line: for Ne K the photon energies are 5.87 / 13.67 keV, k a0 = 1.58 / 3.67")
print("   Retardation across the orbital = k a0 / Z in phase, i.e. (a0/Z)/c = 176.5/Z zs in time: unchanged by this parameter.  No keV nondipole delay calculation was fetched: UNQUANTIFIED, potentially important.")

# ------------------------------------------------------------------------------------------------ RG
banner("RG. Gas-monitor bound: measured agreement / reported uncertainty / assumed tolerance / derived bound")
Eg = 4400.0 - AR_K
print(f"   Setting (CITED in the repo; gas species UNVERIFIED in Kato's own text): Ar K at 4.4 keV -> E_kin = {Eg:.1f} eV (conservative end of the 4.4-13.8 keV range).")
print("   CITED this session: Kato et al., APL 101, 023503 (2012), abstract: 'agreement within 3.3%' (4.4-16.8 keV; radiometer vs gas monitor detector).")
print("   CITED: Sorokin et al., JSR 26, 1092 (2019): 'agreement ... (within 4%) is well below their combined relative standard uncertainty' (range quoted 4.4-13.8 keV); XGM absolute pulse-energy")
print("          relative standard uncertainty 'ranges between 5% and 8%'; contributions: total photoionisation cross section 2-5%, ion mean charge 2-3%, ion current 2-5%.")
print("   CITED: Tanaka et al., J. Phys. Conf. Ser. 425, 072003 (2012): cryogenic radiometer relative combined standard uncertainty 1.1 / 1.1 / 1.8 / 3.5 / 4.3 % at 4.4 / 5.8 / 9.6 / 13.6 / 16.8 keV.")
print("   NOT verified: the referee's '~6% gas monitor in Kato'; the only 6% found is the LCLS SXR gas-detector pulse-energy uncertainty (Opt. Express 22, 21214; JSR 2015), a different instrument.")
print("   tolerance eps (suppression 1-|H|^2) -> bound tau_c < hbar sqrt(eps/(1-eps))/E_kin:")
for eps in (0.033, 0.04, 0.05, 0.06, 0.08, 0.15, 0.20):
    tag = {0.033: "Kato measured agreement", 0.04: "Sorokin-quoted agreement (paper's tolerance)", 0.05: "lower end of XGM 5-8%", 0.06: "referee's 6%", 0.08: "upper end of XGM 5-8%", 0.15: "~ agreement + 2 sigma (sigma 5.4%, ASSUMED)", 0.20: "~ agreement + 2 sigma (sigma 8%, ASSUMED)"}[eps]
    print(f"      {eps*100:5.1f}%  ({tag:48s}): tau_c < {tau_bound(eps, Eg):6.1f} zs")
check(abs(tau_bound(0.06, Eg) - 139.3) < 0.2, f"referee's 139 zs at 6%: computed {tau_bound(0.06, Eg):.1f} zs")
check(abs(tau_bound(0.04, Eg) - 112.5) < 0.2, f"4% gives {tau_bound(0.04, Eg):.1f} zs (paper: 113)")
sup = [1 - 1 / (1 + (Eg * tc / HB) ** 2) for tc in TAUS]
print(f"   Predicted suppression at the motivating-range edges (Ar K, 4.4 keV): {sup[0]*100:.1f}% (0.35 as), {sup[1]*100:.1f}% (0.90 as). Break-even tolerance for excluding 0.35 as: {sup[0]*100:.1f}%.")
print(f"   In units of the 5-8% XGM uncertainty that is {sup[0]*100/8:.1f}-{sup[0]*100/5:.1f} sigma (the radiometer adds 1.1% at 4.4 keV; ASSUMED independent, quadrature).")
check(0.28 < sup[0] < 0.30, "0.35 as is excluded for any suppression tolerance below 28.7% (a statement independent of the 3.3/4/6% choice)")

# ------------------------------------------------------------------------------------------------ RX
banner("RX. Checks of the GPT review of the v5.6 draft (Dan's message t273u)")
# RX1 delay formula with energy-dependent width; convention e^{-iEt/hbar}, tau = +hbar d arg S/dE
try:
    import sympy as sy
    Es_ = sy.symbols('E', real=True)
    Af = sy.Function('A', real=True)(Es_); Gf = sy.Function('G', real=True)(Es_)
    phi = -2 * sy.atan(Gf / (2 * Af))                 # arg[(A - iG/2)/(A + iG/2)] on the branch A > 0 (derivative branch-independent)
    tau_sym = sy.diff(phi, Es_)
    target = (Gf * sy.diff(Af, Es_) - Af * sy.diff(Gf, Es_)) / (Af ** 2 + Gf ** 2 / 4)
    check(sy.simplify(tau_sym - target) == 0, "SymPy: d arg S/dE = [Gamma_w (1 - Delta') - A Gamma_w'] / (A^2 + Gamma_w^2/4), A = E - eps0 - Delta (GPT correction 1 holds)")
    g, Ee_ = sy.symbols('gamma E', positive=True)
    tau_ap = sy.diff(-2 * sy.atan(g / Ee_), Ee_)
    check(sy.simplify(tau_ap - 2 * g / (Ee_ ** 2 + g ** 2)) == 0, "SymPy sign check: A = E, Gamma_w = 2 gamma gives +2 gamma/(E^2 + gamma^2) > 0 (causal, matches tg_allpass)")
    Asym, Gsym = sy.symbols('A G', real=True)
    sol = sy.solve(sy.expand((Asym - sy.I * Gsym / 2) * (Ee_ + sy.I * g) - (Ee_ - sy.I * g) * (Asym + sy.I * Gsym / 2)), Asym)
    check(len(sol) == 1 and sy.simplify(sol[0] - Ee_ * Gsym / (2 * g)) == 0, "SymPy: S = H  <=>  A gamma = E Gamma_w / 2 (GPT correction 2 holds; constant width + eps0 + Delta = 0 is one solution)")
    SYMPY = True
except ImportError:
    SYMPY = False
    print("   (sympy not installed in this interpreter: symbolic RX1/RX2 skipped, numeric versions below)")
# numeric versions, with arbitrary smooth A(E), Gamma(E)
Ex = np.linspace(1.0, 3.0, 2001)
Afn = lambda E: E - 0.3 * np.sin(2 * E) + 0.4
Gfn = lambda E: 1.0 + 0.5 * E ** 2
ph = np.unwrap(np.angle((Afn(Ex) - 0.5j * Gfn(Ex)) / (Afn(Ex) + 0.5j * Gfn(Ex))))
tau_num = np.gradient(ph, Ex)
dA = np.gradient(Afn(Ex), Ex); dG = np.gradient(Gfn(Ex), Ex)
tau_full = (Gfn(Ex) * dA - Afn(Ex) * dG) / (Afn(Ex) ** 2 + Gfn(Ex) ** 2 / 4)
tau_old = Gfn(Ex) * dA / (Afn(Ex) ** 2 + Gfn(Ex) ** 2 / 4)
check(np.max(np.abs(tau_num - tau_full)[5:-5]) < 1e-5, f"numeric: full formula matches d arg S/dE (max dev {np.max(np.abs(tau_num - tau_full)[5:-5]):.1e}); v5.6-draft formula off by up to {np.max(np.abs(tau_num - tau_old)):.2f}")
# On the A.2 Omnes solution (units gamma = 1): A = E e^L cos(theta), Gamma = 2 E e^L sin(theta)
xo = np.geomspace(0.05, 20.0, 25); dx = 1e-4
def omn(x):
    L = Lfun_general(th1, x); th = np.arctan(1.0 / x)
    return x * np.exp(L) * np.cos(th), 2 * x * np.exp(L) * np.sin(th)
A0, G0 = omn(xo); Ap, Gp = omn(xo * (1 + dx)); Am, Gm = omn(xo * (1 - dx))
dA = (Ap - Am) / (2 * dx * xo); dG = (Gp - Gm) / (2 * dx * xo)
t_full = (G0 * dA - A0 * dG) / (A0 ** 2 + G0 ** 2 / 4); t_old = G0 * dA / (A0 ** 2 + G0 ** 2 / 4); t_H = 2 / (1 + xo ** 2)
check(np.max(np.abs(t_full / t_H - 1)) < 2e-3, f"Omnes solution of A.2: full formula reproduces the all-pass delay (max rel dev {np.max(np.abs(t_full/t_H-1)):.1e})")
print(f"   ... while dropping the Gamma_w' term errs by up to {np.max(np.abs(t_old/t_H-1))*100:.0f}% on the same solution (so correction 1 matters exactly where A.2 needs it)")
check(np.max(np.abs(A0 * 1.0 - xo * G0 / 2)) < 1e-9 * np.max(xo * G0), "Omnes solution satisfies A gamma = E Gamma_w/2 identically (A/(Gamma/2) = cot theta = E/gamma)")
check(np.max(np.abs(G0 - 2.0)) > 0.3 and np.max(np.abs(A0 - xo)) > 0.1, f"... with NON-constant width (Gamma_w/gamma from {G0.min():.2f} to {G0.max():.2f}) and eps0 + Delta != 0: the constant-width conditions are sufficient, not necessary")
# RX3 R2 'if and only if': a factor on BOTH D and the cc amplitudes, not a consistent rephasing, is still observable
C4 = {E: Hap(E, 2 * g_) * Cc[E] for E in Cc}
phi4 = rabbit_phase(D2, C4)
check(abs(np.angle(np.exp(1j * (phi4 - phi0)))) > 1e-6, f"H on D plus an unrelated phase on the cc amplitudes still shifts the sideband phase ({np.angle(np.exp(1j*(phi4-phi0))):+.2e} rad): 'only if' is false, GPT correction 3 holds")
# RX5 hydrogen-shift provenance
print("   Hydrogen 1S/2S grid shifts (eV; shift = coupled level - hydrogen grid level at the same h), spacing h = 0.04/0.02/0.01 a0, R = 40 a0:")
for tc in TAUS:
    s1 = [grid[(tc, h)][3][0] - grid[(tc, h)][2][0] for h in (0.04, 0.02, 0.01)]
    s2 = [grid[(tc, h)][3][1] - grid[(tc, h)][2][1] for h in (0.04, 0.02, 0.01)]
    si = [a - b for a, b in zip(s1, s2)]
    print(f"     tau_c = {tc} as: 1S {', '.join(f'{v:.1f}' for v in s1)};  2S {', '.join(f'{v:.1f}' for v in s2)};  1S-2S interval {', '.join(f'{v:.1f}' for v in si)}")
s035 = [grid[(0.35, h)][3][0] - grid[(0.35, h)][2][0] for h in (0.04, 0.02, 0.01)]
s090 = [grid[(0.9, h)][3][0] - grid[(0.9, h)][2][0] for h in (0.04, 0.02, 0.01)]
check(all(abs(a - b) < 0.1 for a, b in zip(s035, (-134.6, -192.4, -262.5))), "draft Table 3 numbers (-134.6/-192.4/-262.5) = 1S shifts for tau_c = 0.35 as")
check(all(abs(a - b) < 0.1 for a, b in zip(s090, (-120.8, -169.5, -227.3))), "summary numbers (121/170/227) = 1S shifts for tau_c = 0.90 as, SAME three grid spacings (not different cutoffs)")
# RX6 the break-even tolerance does not remove the bound on larger tau_c
eps_be = sup[0]
check(abs(tau_bound(eps_be, Eg) - 350.0) < 1.0, f"at the break-even tolerance {eps_be*100:.1f}% the bound equals 0.35 as ({tau_bound(eps_be, Eg):.1f} zs)")
bnds = [tau_bound(e, Eg) for e in (0.3, 0.5, 0.9)]
check(all(np.isfinite(bnds)) and bnds[0] < bnds[1] < bnds[2], f"above it the bound is weaker but finite: 30/50/90% -> {bnds[0]:.0f}/{bnds[1]:.0f}/{bnds[2]:.0f} zs (GPT correction 6 holds)")

print("\n" + "=" * 100 + "\nVERDICT\n" + "=" * 100)
print("   R0 referee's table: agrees (all 10 rows); drift 1.978 gamma confirmed.")
print("   RA  observability criterion derived and checked: consistent rephasing invisible; H on D only = group delay; H on D and cc probe cancels.")
print("   RB  neutral scalar: free-electron real emission kinematically forbidden (min excess > 0): no width; scope narrowing is right, the note's 'open channel' sentence was too strong.")
print("   RC  37 eV: normalisation stated; first order invalid (shift/binding 3.7-3.8, mixing 0.3-0.6); grid diagonalisation: spectrum rearranged by >= 4-5 eV (2S) and >= 120 eV (1S) but cutoff-dependent.")
print("   RD  H -> -H does not remove the half-integer winding in the H = S reading; zero-energy resonance is reading-dependent; negative Levinson sign + non-analytic threshold survive.")
print("   RE  wording fixed.  RN k a0 verified for PHOTON energies; paper's energies are kinetic.  RG 139 zs at 6% verified; 6% as Kato's own number NOT verified.")
print("   RX  GPT review of the v5.6 draft: corrections 1, 2, 3, 6 verified; 5 = tau_c 0.35 vs 0.90 (same cutoffs); 4 is a scope (wording) point.")
print("\nALL PASS" if not FAILS else "\nFAILURES: " + "; ".join(FAILS))
sys.exit(1 if FAILS else 0)
