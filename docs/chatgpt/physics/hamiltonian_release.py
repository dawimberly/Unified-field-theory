#!/usr/bin/env python3
"""Can a Hamiltonian give the paper's UNIVERSAL all-pass release delay?  (2026-12-01)   NumPy + stdlib only.

Target (paper convention e^{-iEt/hbar}, tau_g = +hbar d(arg H)/dE, causal <=> analytic in the upper half plane):
    H(E) = (E - i g)/(E + i g),  g = hbar/tau_a = 2 hbar/tau_c,   tau_c in {0.35, 0.9} as.
Model: Fano-Anderson / Friedrichs  H = sum_k e_k c+c + e0 a+a + sum_k (V_k a+c_k + h.c.)   (quadratic => exact).
  Self-energy  Sigma(E) = Delta(E) - i Gam(E)/2,  Gam(E) = 2 pi sum_k |V_k|^2 delta(E-e_k),  Delta = Hilbert transform.
  One-port S-matrix of the continuum:  S(E) = (E - e0 - Delta - i Gam/2)/(E - e0 - Delta + i Gam/2)       [DERIVED]
  (pole at E = e0+Delta - i Gam/2 in the lower half plane, zero in the upper: UHP-analytic, |S| = 1 exactly).
Labels: DERIVED (from the model, checked numerically here), ASSUMED (a model choice), CITED (value from a source
fetched this session, URLs in the note), FITTED (free parameters chosen to give the model its best chance),
UNVERIFIED.  No input value is recalled: constants come from sp.HBAR (NIST) or the CITED block below.
"""
import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import allpass_streaking_spec as sp   # noqa: E402  (HBAR, tg_allpass, NE_K; main() is guarded)

FAILS = []
HB = sp.HBAR * 1e18                     # eV as   (CITED: NIST CODATA 2022 hbar in eV s, exact)
TAUS = (0.35, 0.9)                      # as, the paper's range


def check(ok, msg):
    print(("  PASS " if ok else "  FAIL ") + msg)
    if not ok:
        FAILS.append(msg)


# ------------------------------------------------------------------ CITED constants (fetched 2026-12-01)
CITED = dict(
    mec2_eV=0.51099895069e6,            # NIST CODATA 2022 https://physics.nist.gov/cgi-bin/cuu/Value?mec2mev
    Eh_eV=27.211386245981,              # NIST CODATA 2022 Hartree energy in eV (Value?hrev)
    a0_m=5.29177210544e-11,             # NIST CODATA 2022 Bohr radius (Value?bohrrada0)
    alpha=7.2973525643e-3,              # NIST CODATA 2022 (Value?alph)
    gfac=1.00115965218059,              # Fan et al. PRL 130, 071801 / arXiv:2209.13084: g/2 = 1.001 159 652 180 59 (13)
    gfac_unc=1.3e-13,                   # same: 0.13 ppt = 1.3e-13
    f1S2S_Hz=2466061413187035.0,        # Parthey et al. PRL 107, 203001 / arXiv:1107.3101: 2 466 061 413 187 035 (10) Hz
    f1S2S_unc_Hz=10.0,                  # same (4.2e-15 fractional)
    lamb_kHz=1057829.8, lamb_unc_kHz=3.2,   # Bezginov et al., Science 365, 1007 (2019): 2S1/2-2P1/2 = 1 057 829.8 (3.2) kHz (CODATA 2018 Table X, A29)
)
H_EVS = 2 * math.pi * sp.HBAR           # eV s (h = 2 pi hbar)


def gam_of(tc):
    return HB / (tc / 2.0)              # eV: gamma = hbar/tau_a = 2 hbar/tau_c


# ------------------------------------------------------------------ Fano-Anderson self-energies (closed forms)
def S_of(D, G):
    return (D - 0.5j * G) / (D + 0.5j * G)


def delay_as(Sfun, E):
    """tau = hbar d arg S/dE (as), centred difference of the phase ratio (no unwrapping needed)."""
    E = np.asarray(E, float)
    h = E * 1e-5
    return HB * np.angle(Sfun(E + h) / Sfun(E - h)) / (2 * h)


def model_sym_flat(G0, Lam):            # flat width on (-Lam, Lam)
    return (lambda E: (G0 / (2 * np.pi)) * np.log(np.abs((E + Lam) / (E - Lam))), lambda E: G0 + 0 * E)


def model_half_flat(G0, Lam):           # flat width on (0, Lam): threshold at E = 0
    return (lambda E: (G0 / (2 * np.pi)) * np.log(np.abs(E / (E - Lam))), lambda E: G0 + 0 * E)


def model_contact(c, Lam):              # Gam = 2 pi c sqrt(E) on (0, Lam): contact vertex, Wigner threshold law
    sL = np.sqrt(Lam)
    return (lambda E: c * (-2 * sL + np.sqrt(E) * np.log((sL + np.sqrt(E)) / (sL - np.sqrt(E)))),
            lambda E: 2 * np.pi * c * np.sqrt(E))


def S_model(model, e0):
    Dl, Gm = model
    return lambda E: S_of(E - e0 - Dl(E), Gm(E))


def S_allpass(g):
    return lambda E: S_of(E, 2 * g * np.ones_like(E))


def pv_hilbert(f, a, b, E, n=400001, sub=None):
    """P int_a^b f(e)/(E-e) de by singularity subtraction (checks the closed forms above)."""
    e = np.linspace(a, b, n)
    num = f(e) - f(np.array([E]))[0]
    with np.errstate(divide="ignore", invalid="ignore"):
        integrand = np.where(np.abs(E - e) > 1e-12, num / (E - e), 0.0)
    return np.trapezoid(integrand, e) + f(np.array([E]))[0] * math.log(abs((E - a) / (E - b)))


# =================================================================== 0. closed-form self-energies vs numerical Hilbert transform
print("=" * 100 + "\n0. Self-energy closed forms vs numerical principal-value integral (DERIVED, checked)\n" + "=" * 100)
G0t, Lt = 3000.0, 2.0e5
for name, mod, f, a, b in (
        ("flat half band", model_half_flat(G0t, Lt), lambda e: G0t / (2 * np.pi) + 0 * e, 0.0, Lt),
        ("flat sym band ", model_sym_flat(G0t, Lt), lambda e: G0t / (2 * np.pi) + 0 * e, -Lt, Lt),
        ("sqrt contact  ", model_contact(0.7, Lt), lambda e: 0.7 * np.sqrt(np.maximum(e, 0)), 0.0, Lt)):
    for E in (500.0, 4000.0):
        ref = pv_hilbert(f, a, b, E, n=2000001)
        got = mod[0](np.array([E]))[0]
        check(abs(ref - got) < 2e-3 * max(1.0, abs(ref)) + 1e-2, f"{name} Delta({E:g} eV): closed {got:.4f}  numeric {ref:.4f} eV")

# =================================================================== 1. exact all-pass requirements
print("\n" + "=" * 100 + "\n1. Which conditions give the all-pass EXACTLY?  (DERIVED)\n" + "=" * 100)
print("   S = (D - i Gam/2)/(D + i Gam/2) is the target iff  Gam(E) = 2 g (const)  and  e0 + Delta(E) = 0  for every real E where the")
print("   channel exists.  Kramers-Kronig ties Delta to Gam: constant Gam on the whole real line gives Delta = 0 (resonance at E = e0).")
print("   Constant Gam on a half line, Gam = 2g Theta(E), gives Delta = (g/pi) ln|E/(E-Lam)|  (log singular at the threshold).")
for tc in TAUS:
    g = gam_of(tc)
    print(f"   tau_c = {tc} as: g = hbar/tau_a = {g:.1f} eV (half width; FWHM energy width 2g = {2*g:.1f} eV; "
          f"E_1/2 = g = {g:.1f} eV; hbar*Gamma_resonator = g, amplitude rate 1/tau_a = {1/(tc/2):.3f} /as)")
Egrid = np.geomspace(1000.0, 13000.0, 60)          # keV-range scan
Egrid_wide = np.geomspace(200.0, 13000.0, 80)
print("\n   max relative delay error over 0.2-13 keV vs the exact all-pass (e0 = 0, Gam0 = 2g fixed, no tuning):")
for tc in TAUS:
    g = gam_of(tc)
    ref = delay_as(S_allpass(g), Egrid_wide)
    for Lam in (1e5, 1e6, 1e7):
        m = model_sym_flat(2 * g, Lam)
        err = np.max(np.abs(delay_as(S_model(m, 0.0), Egrid_wide) / ref - 1))
        print(f"     symmetric flat band (-L, L), L = {Lam:8.0e} eV, tau_c = {tc}: max |tau/tau_ap - 1| = {err:.2e}")
    if tc == TAUS[0]:
        errs = [np.max(np.abs(delay_as(S_model(model_sym_flat(2 * g, L), 0.0), Egrid_wide) / ref - 1)) for L in (1e5, 1e6, 1e7)]
        check(errs[0] / errs[1] > 9 and errs[1] / errs[2] > 9 and errs[2] < 1e-3, "symmetric flat band converges to the exact all-pass as L -> infinity (error falls as 1/L, since Delta ~ (2g/2pi)(2E/L))")

# =================================================================== 2. the energy variable
print("\n" + "=" * 100 + "\n2. The energy-variable problem: 'resonance at E = 0' of what?  (DERIVED)\n" + "=" * 100)
mec2 = CITED["mec2_eV"]
for tc in TAUS:
    g = gam_of(tc)
    print(f"   tau_c = {tc}: g/mc^2 = {g/mec2:.3e};  gap between the electron and positron continua 2mc^2 = {2*mec2/1e3:.0f} keV = {2*mec2/g:.0f} g")
print("   (a) E = kinetic energy of the outgoing electron: the only continuum is E >= 0, so the band is a HALF line and Delta has the")
print("       log divergence above.  A symmetric band needs states at E < 0 that do not exist (bound-state energies are discrete;")
print("       the Dirac negative continuum starts 2mc^2 below).  e0 = 0 sits exactly AT the threshold, where the model's own wide-band")
print("       approximation fails (the relevant scale g ~ 1.5-3.8 keV is the same size as the distance to the threshold).")
print("   (b) E = photon energy: threshold = ionisation energy I_p, shell- and atom-specific  =>  not universal in the observable E_kin.")
for tc in TAUS:
    g = gam_of(tc)
    for Ek in (1000.0, 5000.0):
        d0 = sp.tg_allpass(Ek, tc) * 1000.0
        d1 = sp.tg_allpass(Ek + sp.NE_K, tc) * 1000.0
        print(f"     tau_c = {tc}: delay at E_kin = {Ek:.0f} eV, all-pass in E_kin: {d0:7.1f} zs;  in photon energy with I_p = {sp.NE_K} eV (Ne K, repo value): {d1:7.1f} zs  (shell-dependent spread {d0-d1:+.1f} zs)")

# =================================================================== 3. half-line flat band: best-case e0
print("\n" + "=" * 100 + "\n3. Flat width on the physical half line E >= 0 (threshold at 0): best case over e0 (FITTED, generous)\n" + "=" * 100)
best3 = {}
GRID_KEV = np.geomspace(1000.0, 13000.0, 60)
print("   metric A = max |tau/tau_ap - 1| on the grid; e0 scanned over +-6 g (outside this the resonance leaves the band and tau -> 0, metric -> 1).")
for tc in TAUS:
    g = gam_of(tc)
    for gname, grid in (("0.2-13 keV", Egrid_wide), ("1-13 keV", GRID_KEV)):
        ref = delay_as(S_allpass(g), grid)
        for Lam in (1e5, 1e6):
            m = model_half_flat(2 * g, Lam)
            t0 = delay_as(S_model(m, 0.0), grid)
            err0 = np.max(np.abs(t0 / ref - 1))
            e0s = np.linspace(-6 * g, 6 * g, 1201)
            tt = [delay_as(S_model(m, e0), grid) for e0 in e0s]
            errs = np.array([np.max(np.abs(t / ref - 1)) for t in tt])
            absz = np.array([np.max(np.abs(t - ref)) * 1000.0 for t in tt])        # zs
            i = int(np.argmin(errs)); j = int(np.argmin(absz))
            best3[(tc, gname, Lam)] = (err0, errs[i], e0s[i] / g, absz[j])
            print(f"   tau_c = {tc}, {gname:10s}, cutoff {Lam:.0e} eV: e0 = 0: error {err0:5.2f} (min delay {t0.min():+8.3f} as);  best e0 = {e0s[i]/g:+5.2f} g -> {errs[i]:.3f};  "
                  f"best ABSOLUTE max |tau - tau_ap| = {absz[j]:.0f} zs at e0 = {e0s[j]/g:+5.2f} g")
print("   Origin (DERIVED):  tau = hbar Gam (1 - Delta')/((E-e0-Delta)^2 + Gam^2/4);  on the half line Delta' = (g/pi)[1/E + 1/(Lam-E)] > 0, so the factor")
print("   (1 - Delta') is large and can change sign for E < g/pi: the threshold log distorts the delay at exactly the energies of interest.")
check(all(v[1] > 0.3 for v in best3.values()), "half-line flat band cannot reproduce the all-pass delay to better than 30% (max relative error) for any e0 in +-6 g")

# =================================================================== 4. contact vertex (Wigner threshold law)
print("\n" + "=" * 100 + "\n4. Contact (point) vertex: flat V_k  <=>  coupling at one spatial point;  Gam ~ sqrt(E)  (DERIVED)\n" + "=" * 100)
# density of free s-wave-at-origin states per volume per energy per spin: rho = m k/(2 pi^2 hbar^2)  (check by box counting)
Eh = CITED["Eh_eV"]; a0 = CITED["a0_m"]
def rho0_au(E_eV):                      # in atomic units (Eh^-1 a0^-3): rho = k/(2 pi^2), k = sqrt(2E/Eh) in 1/a0
    return math.sqrt(2 * E_eV / Eh) / (2 * math.pi ** 2)
kmax = 40.0; nbox = 20.0                # box counting: states with |n| in shell, k = 2 pi n / L, L = 2 pi nbox/kmax-ish
L = 2 * math.pi * nbox / kmax * 1.0
nn = np.arange(-int(nbox * 1.3), int(nbox * 1.3) + 1)
nx, ny, nz = np.meshgrid(nn, nn, nn, indexing="ij")
kk = 2 * math.pi / L * np.sqrt(nx ** 2 + ny ** 2 + nz ** 2)
kc, dk = 20.0, 2.0
cnt = np.sum((kk > kc - dk / 2) & (kk < kc + dk / 2))
rho_box = cnt / L ** 3 / (dk * kc) * (1.0)          # dN/V per dk -> per dE: dE = k dk  (au)
check(abs(rho_box - kc / (2 * math.pi ** 2)) / (kc / (2 * math.pi ** 2)) < 0.03, f"rho(E) = k/(2 pi^2) (a.u.): box counting {rho_box:.4f} vs analytic {kc/(2*math.pi**2):.4f}")
print("   Gam(E) = 2 pi g_c^2 rho(E) ~ sqrt(E)  (Wigner threshold law for a contact vertex); with Lam -> infinity Delta -> const (absorbed in e0).")
print("   A FLAT Gam(E) over 0.2-13 keV needs an energy-dependent vertex |V(k)|^2 ~ 1/k (non-local, ASSUMED); then it is no longer a point coupling.")
print("   Closed form for Lam -> infinity:  S = (E - e0' - i a sqrt(E))/(E - e0' + i a sqrt(E)),  a = pi c;  for e0' = 0 this is (k - i q)/(k + i q) in k = sqrt(E).")
print("   Its delay at e0' = 0:  tau = hbar a /( sqrt(E)(E + a^2) )  ~ E^-1/2 at low E (diverges at threshold), E^-3/2 at high E (the Wigner-like tail),")
print("   versus the all-pass: finite at E = 0 (tau_c) and E^-2 at high E.")
Lam_c = 1e9
def S_contact_exact(a, e0):
    return lambda E: (E - e0 - 1j * a * np.sqrt(E)) / (E - e0 + 1j * a * np.sqrt(E))
Etest = np.array([100.0, 1000.0, 5000.0])
a_t = 30.0; sq = S_contact_exact(a_t, 0.0)
tau_closed = HB * a_t / (np.sqrt(Etest) * (Etest + a_t ** 2))
check(np.max(np.abs(delay_as(sq, Etest) / tau_closed - 1)) < 1e-5, "contact-vertex delay = hbar a/(sqrt(E)(E+a^2)) (numeric vs closed form)")
mc = model_contact(a_t / math.pi, Lam_c)
chk = np.max(np.abs(delay_as(S_model(mc, 0.0), Etest) / delay_as(S_model((lambda E: -2 * (a_t / math.pi) * math.sqrt(Lam_c) + 0 * E, mc[1]), 0.0), Etest) - 1))
check(chk < 5e-3, f"Lam -> infinity: the finite-cutoff contact model reduces to the closed form after absorbing the constant (rel. diff {chk:.1e})")

# natural, untuned matching: Gam(E*) = 2 g at E* = g (the all-pass half-delay energy), e0' = 0
print("\n   Untuned matching  Gam(E*) = 2g at E* = g, e0' = 0  ->  a = sqrt(g):   delay (as) vs the all-pass:")
print("      tau_c   E (eV):     10        100       1000      5000      13000")
for tc in TAUS:
    g = gam_of(tc)
    Es = np.array([10.0, 100.0, 1000.0, 5000.0, 13000.0])
    t_ap = np.array([sp.tg_allpass(e, tc) for e in Es])
    t_ct = delay_as(S_contact_exact(math.sqrt(g), 0.0), Es)
    print(f"      {tc}  all-pass: " + " ".join(f"{v:9.3f}" for v in t_ap))
    print(f"      {tc}  contact : " + " ".join(f"{v:9.3f}" for v in t_ct))
# fitted best case: (a, e0') to the all-pass delay curve over 0.2-13 keV
print("\n   FITTED best case: (a, e0') chosen to minimise max relative delay error:")
best4 = {}
for tc in TAUS:
    g = gam_of(tc)
    for gname, grid in (("0.2-13 keV", Egrid_wide), ("1-13 keV", GRID_KEV)):
        ref = delay_as(S_allpass(g), grid)
        bestv = (9e9, None); besta = (9e9, None)
        for a in np.geomspace(0.05 * math.sqrt(g), 20 * math.sqrt(g), 120):
            for e0 in np.linspace(-6 * g, 6 * g, 121):
                with np.errstate(all="ignore"):
                    t = delay_as(S_contact_exact(a, e0), grid)
                    err = np.max(np.abs(t / ref - 1)); ab = np.max(np.abs(t - ref)) * 1000.0
                if np.isfinite(err) and err < bestv[0]:
                    bestv = (err, (a, e0))
                if np.isfinite(ab) and ab < besta[0]:
                    besta = (ab, (a, e0))
        best4[(tc, gname)] = bestv + (besta[0],)
        print(f"      tau_c = {tc}, {gname:10s}: best max rel. error {bestv[0]:.3f} at a = {bestv[1][0]/math.sqrt(g):.2f} sqrt(g), e0' = {bestv[1][1]/g:+.2f} g;  "
              f"best ABSOLUTE max |tau - tau_ap| = {besta[0]:.0f} zs at a = {besta[1][0]/math.sqrt(g):.2f} sqrt(g), e0' = {besta[1][1]/g:+.2f} g")
check(all(v[0] > 0.1 for v in best4.values()), "a contact-vertex resonance does not reproduce the all-pass delay to 10% even with (a, e0') fitted")

# =================================================================== 5. Ward identity (charge) check on a 3-mode toy
print("\n" + "=" * 100 + "\n5. U(1) charge conservation: a+ c_k coupling requires the mode a to carry the electron's charge  (DERIVED, exact toy)\n" + "=" * 100)
def jw_ops(n):
    I = np.eye(2); Z = np.diag([1.0, -1.0]); cm = np.array([[0, 1], [0, 0]], float)   # annihilation: |1> -> |0>
    ops = []
    for j in range(n):
        m = np.array([[1.0]])
        for l in range(n):
            m = np.kron(m, Z if l < j else (cm if l == j else I))
        ops.append(m)
    return ops
a_, c1, c2 = jw_ops(3)
Hint = 0.7 * (a_.T @ c1 + c1.T @ a_) + 0.3 * (a_.T @ c2 + c2.T @ a_)
Q_charged = a_.T @ a_ + c1.T @ c1 + c2.T @ c2                    # q_a = q_c = -e
Q_neutral_a = c1.T @ c1 + c2.T @ c2                              # a neutral
comm = lambda A, B: A @ B - B @ A
n1 = np.linalg.norm(comm(Q_charged, Hint)); n2 = np.linalg.norm(comm(Q_neutral_a, Hint))
check(n1 < 1e-12, f"[Q, H_int] = 0 when a carries the electron charge (norm {n1:.1e})")
check(n2 > 0.1, f"[Q, H_int] != 0 for a neutral a: the coupling would violate charge conservation (norm {n2:.2f})")
print("   => a gauge-invariant universal coupling must go to a CHARGED, spin-1/2 partner state (an 'excited-electron' mode), or must be")
print("      a neutral-boson Froehlich-type vertex c+ c b, whose intermediate (electron + boson) states are an OPEN channel => |S| < 1.")
print("   The quadratic model is exactly many-body solvable: the N-electron S-matrix is the product of one-electron S's (no saturation).")

# =================================================================== 6. what the vertex does to bound states (if it is universal)
print("\n" + "=" * 100 + "\n6. A universal contact vertex also acts on bound electrons: hydrogen level shifts (ASSUMED vertex, DERIVED scaling)\n" + "=" * 100)
print("   Same vertex V = g_c a+ psi(0): bound s state couples with V_n = g_c psi_n(0).  Matching Gam(E*) = 2g at E* = g fixes g_c^2:")
print("   g_c^2 = 2g/(2 pi rho(g)).  Second-order shift of an s level with the mode at e0' = 0:  dE_n = g_c^2 |psi_n(0)|^2 / E_n  (negative).")
shift = {}
for tc in TAUS:
    g = gam_of(tc)
    rho = rho0_au(g)                                          # 1/(Eh a0^3)
    gc2 = 2 * g * Eh / (2 * math.pi * rho)                    # eV^2 a0^3: Gam = 2 pi gc2 rho(E), rho in 1/(Eh a0^3)
    aa = math.sqrt(g)                                         # a = pi c with Gam(E) = 2 a sqrt(E): a sqrt(g) = g  -> a = sqrt(g)
    pert, dress = {}, {}
    for n in (1, 2):
        psi2 = 1.0 / (math.pi * n ** 3)                       # |psi_ns(0)|^2 in 1/a0^3 (hydrogen, Z = 1)
        En = -Eh / (2 * n ** 2)
        Vn2 = gc2 * psi2                                      # eV^2
        pert[n] = Vn2 / En                                    # bare mode at e0' = 0, width ignored
        dress[n] = Vn2 / (En - aa * math.sqrt(abs(En)))       # mode dressed by its own continuum: G_a^-1(E<0) = E - e0' - a sqrt(-E) (physical sheet)
    shift[tc] = dict(pert=pert, dress=dress, d1S2S=dress[1] - dress[2])
    print(f"   tau_c = {tc}: g = {g:.0f} eV, rho(g) = {rho:.4f} (a.u.)")
    print(f"      bare-mode 2nd order (invalid, shown as upper scale): dE_1S = {pert[1]:+.1f} eV, dE_2S = {pert[2]:+.1f} eV")
    print(f"      dressed mode G_a(E_n) = 1/(E_n - a sqrt(-E_n)): dE_1S = {dress[1]:+.1f} eV, dE_2S = {dress[2]:+.1f} eV, dE(1S-2S) = {dress[1]-dress[2]:+.1f} eV"
          f"   (1S binding {Eh/2:.2f} eV, 1S-2S interval {Eh*3/8:.2f} eV)")
dE_Hz = {tc: abs(shift[tc]["d1S2S"]) / H_EVS for tc in TAUS}
dL_Hz = {tc: abs(shift[tc]["dress"][2]) / H_EVS for tc in TAUS}            # 2P has psi(0)=0 -> the Lamb interval moves by dE_2S
for tc in TAUS:
    r1 = dE_Hz[tc] / CITED["f1S2S_unc_Hz"]
    r2 = dL_Hz[tc] / (CITED["lamb_unc_kHz"] * 1e3)
    print(f"   tau_c = {tc}: 1S-2S shift {dE_Hz[tc]:.2e} Hz = {r1:.1e} x the CITED 10 Hz uncertainty;  Lamb (2S-2P) shift {dL_Hz[tc]:.2e} Hz = {r2:.1e} x the CITED 3.2 kHz")
print("   The dressed shift is still several times the 13.6 eV binding energy, so first-order perturbation theory in V_n is not quantitatively")
print("   valid either; the robust statement is that the vertex which gives a keV-wide free-electron resonance perturbs the atom by O(10-100 eV),")
print("   i.e. the atom as measured could not exist unchanged.  To evade, |V(bound)|^2 must be suppressed relative to |V(continuum)|^2 by at least the")
print("   following factors (linear-response scaling), which means the coupling distinguishes bound from outgoing electrons = atom-dependent = not universal:")
for tc in TAUS:
    print(f"      tau_c = {tc}: <= {CITED['f1S2S_unc_Hz']/dE_Hz[tc]:.1e} (1S-2S),  <= {CITED['lamb_unc_kHz']*1e3/dL_Hz[tc]:.1e} (Lamb)")
check(all(dE_Hz[tc] / CITED["f1S2S_unc_Hz"] > 1e10 for tc in TAUS), "contact vertex (dressed): 1S-2S shift exceeds the CITED precision by > 1e10")

# =================================================================== 7. precision QED: order-of-magnitude scalings (ASSUMED coefficient)
print("\n" + "=" * 100 + "\n7. Precision-QED sensitivity of a keV-scale electron resonance (ORDER OF MAGNITUDE, coefficient ASSUMED = 1)\n" + "=" * 100)
a_e = CITED["gfac"] - 1.0
print(f"   a_e = g/2 - 1 = {a_e:.12e} (CITED), experimental uncertainty on g/2 = {CITED['gfac_unc']:.1e} (CITED, 0.13 ppt)")
print("   Scaling: a universal modification of the electron propagator on the scale g (<< mc^2) changes the one-loop Schwinger term a_e = alpha/2pi")
print("   by a relative amount (g/mc^2)^p, p = 1 (generic) or 2 (decoupling).  ASSUMED, coefficient not derived; this is a scale argument only.")
qed = {}
for tc in TAUS:
    g = gam_of(tc)
    for p in (1, 2):
        da = (CITED["alpha"] / (2 * math.pi)) * (g / mec2) ** p
        qed[(tc, p)] = da / CITED["gfac_unc"]
        print(f"   tau_c = {tc}, p = {p}: delta a_e ~ {da:.2e}  = {da/CITED['gfac_unc']:.1e} x experimental uncertainty")
check(all(v > 1e4 for v in qed.values()), "g-2 scale estimate exceeds the measurement uncertainty by > 1e4 for p = 1, 2 and both tau_c")
print("   (To remain invisible the coefficient must be below the inverse ratio; a universal coupling with such a coefficient is fine tuning,")
print("    and no Hamiltonian fixing it has been specified: UNVERIFIED as an exclusion, DERIVED only as a scale comparison.)")

# =================================================================== 8. low-energy limit of the all-pass (time translation)
print("\n" + "=" * 100 + "\n8. Low-energy limit: all-pass = pure time translation + O((E/g)^3)  (DERIVED)\n" + "=" * 100)
for tc in TAUS:
    g = gam_of(tc)
    E = np.array([13.6, 100.0, 1000.0])
    phi = -2 * np.arctan(g / E) + math.pi * 0                 # arg S up to constant
    lin = 2 * E / g
    rem = (2 * np.arctan(E / g)) - lin
    print(f"   tau_c = {tc}: phase 2 arctan(E/g) - 2E/g at E = 13.6/100/1000 eV: " + " ".join(f"{r:.2e}" for r in rem) + "  rad")
print("   At bound-state energies (E ~ 10 eV << g) the filter is a constant delay tau_c: unobservable by itself.  The observable content is the")
print("   cubic and higher terms and the keV-scale shape: so the idea is only testable at keV, exactly where it can also not be separated from the")
print("   atomic background (see allpass_identifiability.py).")

# =================================================================== 9. sum rule (Kramers-Kronig / Levinson-type)
print("\n" + "=" * 100 + "\n9. Delay sum rule: int_0^inf tau_g dE = hbar [arg S(inf) - arg S(0)]  (DERIVED, checked)\n" + "=" * 100)
g = gam_of(0.9)
s_grid = np.linspace(1e-6, math.sqrt(1e10), 4000001)          # E = s^2 substitution for the sqrt(E) singularity
E_ = s_grid ** 2
I_ap = np.trapezoid(2 * HB * g / (E_ ** 2 + g ** 2) * 2 * s_grid, s_grid)
a_ = math.sqrt(g)
I_ct = np.trapezoid(HB * a_ / (np.sqrt(E_) * (E_ + a_ ** 2)) * 2 * s_grid, s_grid)
check(abs(I_ap / (math.pi * HB) - 1) < 1e-3, f"all-pass: int tau dE = {I_ap/HB:.5f} hbar (pi = {math.pi:.5f}): total phase winding pi from -1 (E=0) to +1 (E->inf)")
check(abs(I_ct / (math.pi * HB) - 1) < 1e-3, f"contact threshold resonance (e0'=0): int tau dE = {I_ct/HB:.5f} hbar: the same winding pi, with a different shape")
print("   => unit modulus + causality fix only the TOTAL winding (Levinson-type); the shape (all-pass vs Wigner/threshold) is dynamics, and the")
print("      '|S| = 1' property alone does not select the paper's Lorentzian delay; any optical sum rule constrains |S|-weighted cross sections, not this phase.")

# =================================================================== verdict
print("\n" + "=" * 100 + "\nVERDICT (computed from the tables above)\n" + "=" * 100)
print(f"   - Exact all-pass needs a flat width AND a symmetric band (e0 + Delta = 0).  Symmetric band: exact (error ~ E/L).  Physical half-line band:")
print(f"     best-case max delay error {min(v[1] for v in best3.values()):.2f}-{max(v[1] for v in best3.values()):.2f} (e0 fitted), zero-e0 error "
      f"{min(v[0] for v in best3.values()):.1f}-{max(v[0] for v in best3.values()):.1f}.")
print(f"   - Contact (flat V_k) vertex: Wigner Gam ~ sqrt(E); best-case (a, e0' fitted) max delay error "
      f"{min(v[0] for v in best4.values()):.2f}-{max(v[0] for v in best4.values()):.2f} relative, {min(v[2] for v in best4.values()):.0f}-{max(v[2] for v in best4.values()):.0f} zs absolute "
      f"(vs the sigma ~ 60-100 zs that Table 1 / the identifiability note require); E^-3/2 tail instead of E^-2.")
print(f"     half-line flat band absolute best-case {min(v[3] for v in best3.values()):.0f}-{max(v[3] for v in best3.values()):.0f} zs.")
print(f"   - If the vertex is universal it also acts on bound electrons: 1S-2S shift / precision = "
      f"{min(dE_Hz[t]/CITED['f1S2S_unc_Hz'] for t in TAUS):.1e}-{max(dE_Hz[t]/CITED['f1S2S_unc_Hz'] for t in TAUS):.1e}; g-2 scale ratio "
      f"{min(qed.values()):.1e}-{max(qed.values()):.1e}.")
print("\nALL PASS" if not FAILS else "\nFAILURES: " + "; ".join(FAILS))
sys.exit(1 if FAILS else 0)
