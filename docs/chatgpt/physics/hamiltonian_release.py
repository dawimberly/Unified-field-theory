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
print("\n" + "=" * 100 + "\n7. g-2: dimensional (gamma/mc^2)^p scaling -- SUPERSEDED by section 14 (no decoupling for gamma << m); NOT a bound\n" + "=" * 100)
a_e = CITED["gfac"] - 1.0
print(f"   a_e = g/2 - 1 = {a_e:.12e} (CITED), experimental uncertainty on g/2 = {CITED['gfac_unc']:.1e} (CITED, 0.13 ppt)")
print("   Scaling used in v1 of this note: relative change (g/mc^2)^p of the Schwinger term alpha/2pi, p = 1 or 2.  ASSUMED; it presupposes a decoupling law,")
print("   which is unjustified when the new scale is BELOW m_e (audit, section 14).  Kept only to show what a decoupling-type estimate would give.")
qed = {}
for tc in TAUS:
    g = gam_of(tc)
    for p in (1, 2):
        da = (CITED["alpha"] / (2 * math.pi)) * (g / mec2) ** p
        qed[(tc, p)] = da / CITED["gfac_unc"]
        print(f"   tau_c = {tc}, p = {p}: delta a_e ~ {da:.2e}  = {da/CITED['gfac_unc']:.1e} x experimental uncertainty")
check(all(v > 1e4 for v in qed.values()), "dimensional (decoupling-type) g-2 estimate exceeds the uncertainty by > 1e4 (superseded; see section 14)")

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

# =================================================================== AUDIT EXTENSION (GPT review t269u of the v1 note)
print("\n" + "#" * 100 + "\nAUDIT EXTENSION: checks added after the external review (sections 10-17)\n" + "#" * 100)

# ---------------------------------------------------------------- 10. half-line drift
print("\n" + "=" * 100 + "\n10. Half-line flat band: drift of Re Sigma between a 10 eV slow line and a 5 keV fast line (DERIVED, checked)\n" + "=" * 100)
print("   Closed form (checked against a numerical PV integral in section 0):  Delta(E) = (Gam/2pi) ln[E/(Lam - E)],  Gam = 2g  =>  Delta ~ (g/pi) ln(E/Lam).")
for tc in TAUS:
    g = gam_of(tc)
    for Lam in (1e5, 1e6):
        Dl, _ = model_half_flat(2 * g, Lam)
        dr = Dl(np.array([5000.0]))[0] - Dl(np.array([10.0]))[0]
        print(f"   tau_c = {tc}, Lam = {Lam:.0e} eV: Delta(5 keV) - Delta(10 eV) = {dr:+9.1f} eV = {dr/g:+.3f} g   [(1/pi) ln 500 = {math.log(500)/math.pi:.3f}]")
        if tc == TAUS[0] and Lam == 1e6:
            check(abs(dr / g / (math.log(500) / math.pi) - 1) < 0.01, "drift = (g/pi) ln(5000/10) = 1.98 g to 1%: GPT's 'about 2 gamma'")
print("   Effect on the Table-1 style observable S = delta(10 eV) - delta(5 keV) (zs), all-pass vs half-line band (e0 = 0, and e0 fitted +-6g to minimise |S error|):")
print("      tau_c  Lam      S_allpass  S_halfline(e0=0)  err      best-e0   S_halfline(best)  err_best")
for tc in TAUS:
    g = gam_of(tc)
    Ef = np.array([10.0, 5000.0])
    t_ap = delay_as(S_allpass(g), Ef)
    S_ap = (t_ap[0] - t_ap[1]) * 1000.0
    for Lam in (1e5, 1e6):
        m = model_half_flat(2 * g, Lam)
        t0 = delay_as(S_model(m, 0.0), Ef); S0 = (t0[0] - t0[1]) * 1000.0
        best = (9e9, None, None)
        for e0 in np.linspace(-6 * g, 6 * g, 2401):
            t = delay_as(S_model(m, e0), Ef); Sv = (t[0] - t[1]) * 1000.0
            if abs(Sv - S_ap) < best[0]:
                best = (abs(Sv - S_ap), e0 / g, Sv)
        print(f"      {tc:5.2f}  {Lam:.0e}  {S_ap:9.1f}  {S0:16.1f}  {S0-S_ap:+8.1f}  {best[1]:+6.2f} g  {best[2]:16.1f}  {best[0]:8.1f}")
print("   The note's 157-901 zs (section 3) is the MAX over a whole scan grid (0.2-13 keV or 1-13 keV) of |tau - tau_ap| at the best e0, not the error of this")
print("   single 10 eV / 5 keV pair; it depends only on: Gam0 = 2g flat, band (0, Lam), e0 scanned +-6g, grid, metric.  It does not depend on any vertex definition.")
print("   Even with e0 tuned over +-6 g the single 10 eV / 5 keV pair is off by 0.7-1.3 as (1.5-3.3x |S|) because the delay carries the factor (1 - Delta') and")
print("   Delta' = (g/pi)/E = ~ -/+ 375 at 10 eV: the drift of Re Sigma is 2g (GPT's number), but its SLOPE at the slow line is what ruins the delay there.")
print("   (A wider e0 range or a slow line at higher E_lo can reduce this; the scan metric of section 3 is the less line-dependent statement.)")

# ---------------------------------------------------------------- 11. inverse scattering on E > 0
print("\n" + "=" * 100 + "\n11. Inverse scattering: an energy-dependent Gam(E) on E > 0 that gives H(E) EXACTLY (DERIVED, constructed, checked)\n" + "=" * 100)
print("   Fano-Anderson denominator F(z) = z - e0 - Sigma(z) is analytic in the cut plane (cut E > 0), real on E < 0, and S(E) = F(E - i0)/F(E + i0).")
print("   S = H requires arg F(E+i0) = theta(E) = arctan(g/E)  (theta(0+) = pi/2, theta(inf) = 0; arg S = -2 theta runs from -pi to 0).")
print("   Omnes solution without zeros (no bound state):  F(z) = z Omega(z),  Omega(z) = exp[(1/pi) int_0^inf theta(s)/(s - z) ds].  Then")
print("      Gam(E) = 2 Im F(E+i0) = 2 E sin(theta) exp[L(E)],   L(E) = (1/pi) P int_0^inf arctan(g/s)/(s - E) ds,   Re F = E exp[L] cos(theta).")
xs_g = 1.0                                  # units of g
SMAX = 1e8
UG = np.linspace(math.log(1e-8), math.log(SMAX), 80001); SG = np.exp(UG); dU = UG[1] - UG[0]
def Lfun(x):
    x = np.atleast_1d(np.asarray(x, float)); out = np.empty_like(x)
    th_s = np.arctan(1.0 / SG)
    for i, xv in enumerate(x):
        d = SG - xv
        thx = math.atan(1.0 / xv)
        with np.errstate(divide="ignore", invalid="ignore"):
            f = np.where(np.abs(d) > 1e-12 * max(xv, 1.0), (th_s - thx) / d, 0.0)
        integ = np.sum(f * SG) * dU                             # int (theta(s)-theta(x))/(s-x) ds  (log grid, ds = s du)
        main = integ + thx * math.log((SMAX - xv) / xv) + 1.0 / SMAX
        out[i] = main / math.pi
    return out
def Gam_inv(x):                               # Gam/g as function of x = E/g
    x = np.asarray(x, float)
    return 2 * x / np.sqrt(x ** 2 + 1) * np.exp(Lfun(x))
xt = np.array([1e-4, 1e-2, 0.3, 1.0, 3.0, 30.0, 1e3])
Gt = Gam_inv(xt)
print("   x = E/g :   " + "  ".join(f"{v:9.2e}" for v in xt))
print("   Gam/g   :   " + "  ".join(f"{v:9.4f}" for v in Gt))
check(np.all(Gt > 0), "Gam(E) > 0 for all tested E (physical sign)")
check(abs(Gt[-1] / 2 - 1) < 0.01 and abs(Gt[-2] / 2 - 1) < 0.1, "Gam(E) -> 2 g at high E (flat, wide-band asymptotics)")
wig = Gt[:2] / np.sqrt(xt[:2])
check(abs(wig[0] / wig[1] - 1) < 0.03, f"Gam(E) ~ sqrt(E) at threshold (Wigner law): Gam/sqrt(E) = {wig[0]:.3f}, {wig[1]:.3f} (x = 1e-4, 1e-2)")
# dispersion consistency: Re F = x - Delta_sub with Delta_sub(x) = P int Gam(s)/(2 pi) * x/(s (x - s)) ds   (once-subtracted; constant absorbed in e0' = 0)
NS = 3001
us = np.linspace(math.log(1e-6), math.log(1e6), NS); ss = np.exp(us); du_s = us[1] - us[0]
Gs = Gam_inv(ss)
def Dsub(x):
    f = Gs / (2 * np.pi * ss)                                       # Gam/(2 pi s)  (units g)
    fx = np.interp(math.log(x), us, f)
    d = x - ss
    with np.errstate(divide="ignore", invalid="ignore"):
        integ = np.where(np.abs(d) > 1e-9 * x, (f - fx) / d, 0.0)
    val = np.sum(integ * ss) * du_s + fx * math.log(x / (1e6 - x))
    tail = -(1.0 / np.pi) * x / 1e6                                 # Gam -> 2 g beyond 1e6 g: int_{S}^{inf} (1/pi) x/(s(x-s)) ds ~ -(x/pi)/S
    return x * (val) + tail * 1.0
for xv in (0.1, 1.0, 10.0):
    ReF = xv * math.exp(Lfun(np.array([xv]))[0]) * math.cos(math.atan(1 / xv))
    ds_ = xv - Dsub(xv)
    check(abs(ReF - ds_) < 2e-2 * max(1.0, abs(ReF)), f"dispersion consistency at x = {xv:g}: Re F = {ReF:.4f}  vs  x - Delta_sub[Gam] = {ds_:.4f}")
print("   => this Gam(E) with e0' = e0 + Sigma(0) = 0 reproduces H EXACTLY on E > 0 (S = F*/F = exp(-2i arctan(g/E)) by construction).")
print("   Physicality: Gam > 0, Wigner sqrt(E) at threshold, Gam -> 2g at high E (Delta then grows like (g/pi) ln: absorbed into the bare e0).  The vertex is")
print("   |V(k)|^2 = Gam/(2 pi rho(E)) with rho ~ sqrt(E): constant at k -> 0, falling like 1/sqrt(E) = 1/k above k_g = sqrt(2 m g): a form factor with range 1/k_g.")
for tc in TAUS:
    g = gam_of(tc); kg = math.sqrt(2 * g / Eh)
    print(f"      tau_c = {tc}: k_g = {kg:.2f}/a0 -> form-factor range 1/k_g = {a0/kg*1e9:.3f} nm = {1/kg:.3f} a0 (a point-like scale, smaller than the atom)")
# fine tuning
tcx = 0.9; gx = gam_of(tcx); Egr = gx * np.geomspace(0.01, 10.0, 400)
xg = Egr / gx
Lg = Lfun(xg); thg = np.arctan(1 / xg)
def S_pert(delta=0.0, eta=0.0):
    D = xg * np.exp(Lg) * np.cos(thg)                  # D = Re F (units g), e0' = 0
    G = 2 * xg * np.exp(Lg) * np.sin(thg)
    Dp = D - eta * (xg - D) - delta                    # width scaled by (1+eta) (Delta_sub scales too), e0' = delta g
    Gp = (1 + eta) * G
    return (Dp - 0.5j * Gp) / (Dp + 0.5j * Gp)
def tau_of(Sv):
    ph = np.angle(Sv[1:] / Sv[:-1])
    return HB * ph / (Egr[1:] - Egr[:-1]), 0.5 * (Egr[1:] + Egr[:-1])
t0_, Em = tau_of(S_pert())
t_ap_ = np.array([sp.tg_allpass(e, tcx) for e in Em])
check(np.max(np.abs(t0_ - t_ap_)) < 5e-3 * 1.0, f"constructed Gam reproduces tau_allpass numerically (max diff {np.max(np.abs(t0_-t_ap_))*1000:.2f} zs, 14.6 eV-14.6 keV, tau_c = 0.9)")
mk = Em >= 1000.0
def err_pair(Sv):
    t, _ = tau_of(Sv)
    return np.max(np.abs(t - t_ap_)) * 1000, np.max(np.abs(t - t_ap_)[mk]) * 1000
print("   Fine tuning (tau_c = 0.9; max |tau - tau_ap| in zs over 14.6 eV - 14.6 keV | over 1 - 14.6 keV only):")
dl = (1e-4, 1e-3, 1e-2, 1e-1)
print("      e0' shift delta/g :   " + "  ".join(f"{v:13.0e}" for v in dl))
print("      max error (zs)    :   " + "  ".join("{:6.1f} | {:6.1f}".format(*err_pair(S_pert(delta=v))) for v in dl))
et = (-1e-1, -1e-2, 1e-2, 1e-1)
print("      width scale eta   :   " + "  ".join(f"{v:+13.0e}" for v in et))
print("      max error (zs)    :   " + "  ".join("{:6.1f} | {:6.1f}".format(*err_pair(S_pert(eta=v))) for v in et))
print("   So: (i) e0' must sit at the zero-energy resonance (S(0) = -1) to <~ 1e-4 g (0.15 eV) for < ~45 zs error over the whole 15 eV-15 keV range, or to ~1e-2 g (15 eV)")
print("   for ~15 zs if only E >= 1 keV is used (0.1 g gives 154 zs); (ii) Gam(E) must have the Omnes shape to ~1% (whole range) or ~10% (keV only) for ~2-45 zs.")
print("   Count: ONE function (fixed by the single number g) plus one threshold condition: not many parameters, but a specific form factor and a zero-energy")
print("   resonance for EVERY scatterer.  It also needs one CHARGED discrete state per scatterer (item 2 below), i.e. a CDD-type extra state, see 12.")

# ---------------------------------------------------------------- 12. translation invariance: mixing, not decay
print("\n" + "=" * 100 + "\n12. Charged partner with momentum conservation: level repulsion, no width (DERIVED, exact 2-band check); CDD correspondence (CITED)\n" + "=" * 100)
print("   Translation-invariant mixing  g(a+_p psi_p + h.c.)  is diagonal in p: at each p a 2x2 Hermitian matrix [[p^2/2m, g],[g, e_a(p)]]  => real eigenvalues, no continuum")
print("   to decay into: the dispersion crossing is an avoided crossing (gap 2g), not a resonance.  A width needs (i) a recoil sink (atom/lattice: not universal) or")
print("   (ii) an emitted extra particle (|S| < 1).  Check with ASSUMED a-band e_a(p) = E_c + p^2/(2M), M = 10 m, E_c = g_scale, coupling g = g_scale/2:")
for tc in TAUS:
    gs = gam_of(tc)
    Ecr, gcp, Mr = gs, gs / 2, 10.0
    ks = np.linspace(0.0, 40.0, 4001)                           # 1/a0
    ep = ks ** 2 / 2 * Eh; ea = Ecr + ks ** 2 / (2 * Mr) * Eh
    tr = (ep + ea) / 2; df = (ep - ea) / 2; rt = np.sqrt(df ** 2 + gcp ** 2)
    Em_, Ep_ = tr - rt, tr + rt
    gap = np.min(Ep_ - Em_)
    check(np.all(np.isfinite(Em_)) and abs(gap - 2 * gcp) / (2 * gcp) < 1e-3, f"tau_c = {tc}: eigenvalues real for all p; minimum gap {gap:.1f} eV = 2g = {2*gcp:.1f} eV (avoided crossing, Im E = 0)")
    # electron-like branch group velocity vs free: accumulated delay per nm
    vg_free = np.gradient(ep, ks); vg_mix = np.gradient(np.where(ep < ea, Em_, Ep_), ks)      # eV a0 (hbar = 1 units): dE/dk in eV*a0
    # delay per length: dt/dL = dk/dE = 1/(dE/dk /hbar) ; dE/dk in eV*a0 -> velocity = (dE/dk)/hbar * a0 ... use hbar in eV s
    L_nm = 1.0
    for Ev in (0.5 * gs, gs, 2 * gs, 5000.0):
        i = int(np.argmin(np.abs(ep - Ev)))
        if i < 2 or i > len(ks) - 3: continue
        # ep in eV, ks in 1/a0 => dE/dk in eV a0; v = (1/hbar) dE/dk (eV a0 / (eV s)) = a0/s -> times a0 (m) gives m/s
        vf = vg_free[i] / (sp.HBAR) * a0
        vm = vg_mix[i] / (sp.HBAR) * a0
        dt_as = (1e-9 / vm - 1e-9 / vf) * 1e18
        print(f"      tau_c = {tc}: E = {Ev:7.0f} eV: v_free = {vf:.3e} m/s, v_mixed = {vm:.3e} m/s, extra delay over L = 1 nm: {dt_as:+9.3f} as (accumulates with L)")
print("   => in a translation-invariant theory the effect is a modified DISPERSION: a delay proportional to propagation length, not a fixed release delay at the")
print("      emission event, and it applies to every free electron (beam, drift, detector) at once.")
print("   CDD / extra-state correspondence (CITED, fetched this session):")
print("     - arXiv:1001.1659 (Remarks on the origin of Castillejo-Dalitz-Dyson poles): CDD poles 'arise when the interaction of particles includes intermediate states")
print("       that are internally different from combined-particle states. These are discrete eigenstates of the system ... referred to as elementary particle or")
print("       compound states'; S = D(s-i0)/D(s+i0), D = Lambda - Pi.  NUANCE: CDD poles are not automatically new particles; 'primitives' lie on the cut and are not S-matrix poles.")
print("     - Prog. Theor. Phys. 29, 87 (generalized Jost function): a one-particle singularity due to an ELEMENTARY particle gives a Jost-function pole, a composite")
print("       (bound) state does not; CDD singularities are separated; generalized Levinson relation.")
print("     - S-matrix bootstrap (JHEP 11 (2017) 143): CDD factors with poles in the physical strip are the only factors giving poles for stable asymptotic particles.")
print("   Here: S = H = (E - ig)/(E + ig) = D*/D with D = E + ig-type: a single-channel unitary S whose phase winding (arg S: -pi -> 0, Levinson-type winding of pi) is carried by a")
print("   discrete intermediate state of the Dyson/Fano type (a CDD-type pole structure); that matches the Fano-Anderson mode a of section 11 (F has no zeros: no extra bound state).")
print("   UNVERIFIED: that every unit-modulus S with this winding REQUIRES a new state in a local relativistic theory (the sources give the correspondence for the Dyson model,")
print("   not a no-go theorem for all completions).")

# ---------------------------------------------------------------- 13. bound-state suppression arithmetic
print("\n" + "=" * 100 + "\n13. Bound-state shifts: the note's ~37 eV normalisation, and 'even 1e-6 suppression leaves >= 1e9'  (DERIVED arithmetic)\n" + "=" * 100)
d_eV = {tc: abs(shift[tc]["d1S2S"]) for tc in TAUS}
for tc in TAUS:
    print(f"   tau_c = {tc}: |dE(1S-2S)| = {d_eV[tc]:.1f} eV = {d_eV[tc]/H_EVS:.2e} Hz = {d_eV[tc]/H_EVS/CITED['f1S2S_unc_Hz']:.2e} x 10 Hz;  2S shift {abs(shift[tc]['dress'][2]):.1f} eV = "
          f"{abs(shift[tc]['dress'][2])/H_EVS/(CITED['lamb_unc_kHz']*1e3):.2e} x 3.2 kHz")
print("   Definition of the vertex behind these numbers (ASSUMED, a reply to 'depends on the vertex definition'): contact coupling V = g_c a+ psi(0), g_c fixed by")
print("   Gam(E*=g) = 2g with Gam = 2 pi g_c^2 rho(E), rho = m k/(2 pi^2 hbar^2); mode at e0' = 0; s-state level shift = |g_c psi_n(0)|^2 G_a(E_n), G_a^-1 = E_n - a sqrt(-E_n),")
print("   a = sqrt(g).  It is a normalisation, not a derived off-shell completion: on-shell phases do not fix the bound-state couplings (GPT's point), so only the SCALING is robust.")
print("   Suppression table (s = factor by which |V(bound)|^2 is reduced; amplitude suppression a gives s = a^2):")
print("      suppression of |V|^2 :   1e-6         1e-9        1e-12        (amplitude 1e-6 => |V|^2 1e-12)")
for tc in TAUS:
    r1 = d_eV[tc] / H_EVS / CITED['f1S2S_unc_Hz']; r2 = abs(shift[tc]['dress'][2]) / H_EVS / (CITED['lamb_unc_kHz'] * 1e3)
    print(f"      tau_c = {tc}: 1S-2S ratio  {r1*1e-6:9.1e}   {r1*1e-9:9.1e}   {r1*1e-12:9.1e};   Lamb ratio {r2*1e-6:9.1e}   {r2*1e-9:9.1e}   {r2*1e-12:9.1e}")
r1m = min(d_eV[tc] / H_EVS / CITED['f1S2S_unc_Hz'] for tc in TAUS)
check(0.5e9 < r1m * 1e-6 < 2e9, f"|V|^2 suppression of 1e-6 leaves {r1m*1e-6:.1e} (~1e9) for 1S-2S: GPT's 'at least 1e9' holds as ~1e9 (0.9e9), NOT '>= 1e9' strictly; Lamb ratio 1e6 only")
print("   Honest reading: the claim holds if '1e-6 overlap suppression' means |V|^2 (shift) suppression and for 1S-2S only (0.9e9); for AMPLITUDE suppression 1e-6 (|V|^2 1e-12) the")
print("   1S-2S ratio is ~1e3 and the Lamb ratio ~1 (not excluded).  The required suppression is ~1e-15 (1S-2S) / ~1e-12 (Lamb), as in section 6.")

# ---------------------------------------------------------------- 14. g-2 re-evaluation
print("\n" + "=" * 100 + "\n14. g-2: no decoupling for gamma << m_e  (GPT's argument evaluated; the v1 (gamma/m)^p range is retracted as a bound)\n" + "=" * 100)
alpha = CITED["alpha"]; unc = CITED["gfac_unc"]
for tc in TAUS:
    g = gam_of(tc)
    print(f"   tau_c = {tc}: gamma = {g:.1f} eV;  sqrt(m c^2 gamma) = {math.sqrt(mec2*g)/1e3:.2f} keV;  sqrt(2 m c^2 gamma) = pc at E = gamma: {math.sqrt(2*mec2*g)/1e3:.2f} keV/c")
check(abs(math.sqrt(mec2 * gam_of(0.35)) / 1e3 - 44) < 1.0, "sqrt(m c^2 * 3761 eV) = 43.8 keV (GPT: 'about 44 keV')")
print("   Decoupling laws (e.g. delta a ~ (m/M)^2) hold for new physics HEAVIER than the electron.  Here the new scale (gamma, or the splitting m_partner - m_e) is far BELOW m_e,")
print("   so loops with momenta up to ~m_e resolve it: no suppression by (gamma/m)^p.  An O(1)-coupled new state then gives delta a ~ coupling^2/(4 pi^2) x O(1):")
print(f"      gauge-coupled charged partner (coupling e):  alpha/pi = {alpha/math.pi:.3e}  ->  {alpha/math.pi/unc:.1e} x the 1.3e-13 uncertainty  (ASSUMED coefficient 1, no cancellation)")
print(f"      vacuum-polarisation-type effect only (a same-charge state running in the photon loop, if direct vertex effects cancelled for a degenerate copy): (alpha/pi)^2 = {(alpha/math.pi)**2:.2e} -> {(alpha/math.pi)**2/unc:.1e} x")
print("   (the coefficients are NOT computed here: both numbers are scale comparisons, UNVERIFIED as exclusions.)")
print("   DECISION: the note quotes the unsuppressed scale (alpha/pi: ~2e10; (alpha/pi)^2: ~4e7 as a floor for a pure vacuum-polarisation effect) and states plainly that")
print("   none of them is a bound; the earlier 7e4-7e7 range (gamma/m)^p is withdrawn as a bound (it assumed a decoupling law).  The g-2 argument does not carry the verdict;")
print("   the structural item (bound-state coupling) and the extra charged state do.")
G2 = dict(unsupp=alpha / math.pi / unc, vp=(alpha / math.pi) ** 2 / unc)

# ---------------------------------------------------------------- 15. Route A: photon-side unitary phase; nondipole retardation
print("\n" + "=" * 100 + "\n15. Route A: unimodular phase F(omega) on the photon field; nondipole retardation scale\n" + "=" * 100)
rng = np.random.default_rng(11)
nom = 400
om = np.linspace(2000.0, 8000.0, nom)                           # photon energies, eV
gs_, gd_ = rng.normal(size=nom) + 1j * rng.normal(size=nom), rng.normal(size=nom) + 1j * rng.normal(size=nom)
Fph = lambda w, g: (w - 1j * g) / (w + 1j * g)
g_t = gam_of(0.9)
Fo = Fph(om, g_t)
amp0 = np.sum(gs_ * gd_ / (7000.0 - om + 0.05j * 1e3))                                  # source emits mode w, detector absorbs mode w
amp_univ = np.sum((gs_ * np.conj(Fo)) * (gd_ * Fo) / (7000.0 - om + 0.05j * 1e3))        # F on BOTH vertices (a_w -> e^{-i phi} a_w, a+_w -> e^{+i phi} a+_w), H' = U H U^dag
amp_det = np.sum(gs_ * (gd_ * Fo) / (7000.0 - om + 0.05j * 1e3))                         # F on the absorbing vertex only ('electron-only'/'absorption-only')
check(abs(amp_univ - amp0) < 1e-10 * abs(amp0), f"universal photon phase: source->detector amplitude unchanged (|diff|/|amp| = {abs(amp_univ-amp0)/abs(amp0):.1e}): UNOBSERVABLE")
check(abs(amp_det - amp0) > 0.1 * abs(amp0), f"absorption-only phase changes the amplitude (|diff|/|amp| = {abs(amp_det-amp0)/abs(amp0):.2f}): observable, but it then breaks universality (couplings differ between vertices)")
w = np.linspace(100.0, 5000.0, 7)
check(np.max(np.abs(Fph(w, g_t) * Fph(-w, g_t) - 1)) < 1e-12, "F(w) F(-w) = 1 exactly (real-time), so unimodular real-analytic phases cancel in time-ordered loops")
wE = np.linspace(100.0, 5000.0, 7)
FE = lambda x: (x - g_t) / (x + g_t)                              # F(i w_E) = (w_E - g)/(w_E + g)
check(np.max(np.abs(FE(wE) * FE(-wE) - 1)) < 1e-12, "Euclidean form [(wE-g)/(wE+g)][(wE+g)/(wE-g)] = 1")
print("   Universal version: H' = U H U^dag has the identical spectrum, so sections 6 and 7 pass exactly -- and the phase is not observable: tau_c cancels between source and detector (a NULL, not a branch).")
print("   Electron-only or absorption-only version: observable, but the coupling is then not charge-universal (violates e-mu universality: ASSUMED consequence, not computed) and in")
print("   loops the mismatch between vertices (the k.p/m-type vertex) removes the F(w)F(-w) cancellation (GPT's estimate; no number computed here).")
c_ = 299792458.0
print("   Nondipole retardation scale: c tau_c = " + " / ".join(f"{c_*tc*1e-18*1e9:.4f} nm = {c_*tc*1e-18/a0:.2f} a0 (tau_c = {tc} as)" for tc in TAUS))
check(abs(c_ * 0.35e-18 / a0 - 1.98) < 0.02 and abs(c_ * 0.9e-18 / a0 - 5.10) < 0.02, "c tau_c = 2.0 a0 (0.35 as) and 5.1 a0 (0.9 as): GPT's '2-5 a0' verified (Bohr radius CITED, NIST)")
print(f"   Travel time of light across one Bohr radius a0/c = {a0/c_*1e21:.1f} zs; across a0/Z for Z = 1, 2, 10 (K-shell scale, ASSUMED orbital size): "
      + ", ".join(f"{a0/Zz/c_*1e21:.1f} zs" for Zz in (1, 2, 10)))
print("   CITED magnitudes: Grundmann et al., Science 370, 339 (2020) / arXiv:2010.08298: birth-time delay = photon travel time across the H2 bond (0.074 nm / c = 247 zs, measured at 800 eV);")
print("   'one to two orders of magnitude shorter than the Wigner delay'.  Ultrafast Science 0160 (theory, nondipole vs dipole partial waves): ~10 as differences near 10 eV, from centrifugal effects.")
print("   arXiv:2010.11142 (Amusia & Chernysheva): forward-backward photoelectron delay differences carry the nondipole information and are 'quite measurable' (magnitude not quoted in the abstract).")
print("   => scale comparison: retardation ~ (orbital size)/c ~ 177 zs (valence/a0 scale) down to ~18 zs (K shell, Z = 10), vs the claimed signal |S| ~ 224-829 zs at 5 keV and the 10-100 zs per-point sigma")
print("      the identifiability note requires: COMPARABLE for valence-scale orbitals (177 zs vs 224 zs), 10-45x smaller for deep K shells, but at or above the per-point sigma in both cases.  It depends on the emission direction relative to the photon (cos alpha), unlike a universal energy-only delay, so angle-resolved data")
print("      can separate it; but it is an atom-specific systematic that the paper does not currently bound.  (Scale argument, DERIVED travel time; no keV nondipole delay calculation fetched.)")

# ---------------------------------------------------------------- 16. Routes B, C, D
print("\n" + "=" * 100 + "\n16. Routes B, C, D (assessment; B quantified)\n" + "=" * 100)
print("   B. Continuum-projected vertex (a couples only to the atom's own E > 0 scattering states): bound-state shifts vanish by construction, but (i) it needs the atom's spectral")
print("      projector (non-local, unprincipled), (ii) the coupling is to the atom's Coulomb-distorted continuum, so the width inherits Z dependence, (iii) a charged a per scatterer (item 2).")
print("      Quantified with the Gamow-Sommerfeld factor G(eta) = 2 pi eta/(1 - exp(-2 pi eta)) for |psi(0)|^2 (CITED: arXiv:nucl-th/9908079 Eq. 1; eta = Z/(v) in a.u.), at E = g:")
def Gam_som(eta):
    x = 2 * math.pi * eta
    return x / (1 - math.exp(-x))
for tc in TAUS:
    g = gam_of(tc); k = math.sqrt(2 * g / Eh)                    # a.u.
    row = []
    for Zz in (1, 10, 30):
        row.append(f"Z = {Zz}: G = {Gam_som(Zz / k):.2f}")
    print(f"      tau_c = {tc}: k = {k:.2f}/a0;  " + ";  ".join(row) + f";  width ratio G(Z=10)/G(Z=1) = {Gam_som(10/k)/Gam_som(1/k):.1f}, G(Z=30)/G(Z=1) = {Gam_som(30/k)/Gam_som(1/k):.1f}")
check(Gam_som(10 / math.sqrt(2 * gam_of(0.9) / Eh)) / Gam_som(1 / math.sqrt(2 * gam_of(0.9) / Eh)) > 3, "continuum-projected vertex: the width varies by > 3x between Z = 1 and Z = 10 at E = g: not universal")
print("      (Z here is the effective charge seen near the nucleus, where the vertex acts; the asymptotic charge of the residual ion is 1: the true factor lies between these cases.  ASSUMED.)")
print("   C. Field-dependent vertex (coupling ~ field strength): evades all linear weak-field tests (attenuation, yields, spectroscopy) but is not a one-photon release time;")
print("      only strong-field (attoclock-type) data constrain it and it is hard to separate from tunnelling-delay physics; the keV one-photon program would test nothing.  Not quantified.")
print("   D. Pure delay e^{iE tau/hbar}: a constant delay is a time translation, cancels in S(E) = d(E_lo) - d(E) (a clock offset), needs no resonance or partner; its only Hamiltonian")
print("      realisation is a causal delay of the field at the electron (route A).  Allowed under the 10.3 as attoclock bound, but it is a convention, not a mechanism.")
tt = np.array([sp.tg_allpass(e, 0.9) for e in (13.6, 100.0)])
check(abs(tt[0] - 0.9) < 1e-3, f"all-pass delay at E = 13.6 eV is tau_c = {tt[0]:.4f} as (pure time translation to 0.01%): the low-energy content is the offset")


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
      f"{min(dE_Hz[t]/CITED['f1S2S_unc_Hz'] for t in TAUS):.1e}-{max(dE_Hz[t]/CITED['f1S2S_unc_Hz'] for t in TAUS):.1e} (normalisation-dependent scaling; |V|^2 suppression 1e-6 still leaves ~9e8).")
print(f"   - g-2: unsuppressed scale estimates (coefficient assumed): alpha/pi -> {G2['unsupp']:.1e}; (alpha/pi)^2 -> {G2['vp']:.1e} x the uncertainty; NOT bounds.  The v1 (gamma/m)^p range is withdrawn.")
print("   - Inverse scattering: a positive Gam(E) (Wigner sqrt(E) at threshold, -> 2g at high E) reproduces H EXACTLY on E > 0: a fine-tuned form factor + zero-energy resonance + a charged extra state.")
print("   - Universal photon-side phase: unobservable (cancels).  Nondipole retardation ~ a0/(Z c) = 18-177 zs is a comparable atom-specific systematic.")
print("\nALL PASS" if not FAILS else "\nFAILURES: " + "; ".join(FAILS))
sys.exit(1 if FAILS else 0)
