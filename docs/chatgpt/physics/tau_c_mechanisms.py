#!/usr/bin/env python3
"""tau_c mechanism search (PHY-58, 2026-12-01).

Question: does any known physical mechanism PREDICT (not fit) a universal
photoemission release time tau_c in the surviving window 0.35-0.9 as, in one
of the two surviving forms
  (i)  energy-independent lag (incoherent, or equivalently a pure-delay
       inner factor exp(i E tau/hbar)); only absolute clocks see it;
  (ii) causal Blaschke all-pass, UHP zero gamma = 2 hbar / tau_c
       (slow-electron ADVANCE; gamma = 1.46-3.76 keV)?

Every constant is a NIST CODATA value fetched 2026-12-01; every literature
number is quoted with its source in ../tau-c-mechanism-search-2026-12-01.md.
Nothing is fitted.  The coincidence (look-elsewhere) analysis uses a fixed
grammar chosen before looking at hits, and a fixed RNG seed.
NumPy only.  Prints ALL PASS.
"""
import itertools
import numpy as np

# ---- NIST CODATA, fetched 2026-12-01 ----
HBAR_J = 1.054571817e-34        # J s (exact)
HBAR = 6.582119569e-16          # eV s (exact)
C = 299792458.0                 # m/s (exact)
ALPHA = 7.2973525643e-3         # fine-structure constant
T_AU = 2.4188843265864e-17      # s, atomic unit of time
A0 = 5.29177210544e-11          # m, Bohr radius
RE = 2.8179403205e-15           # m, classical electron radius
LAMBDA_C = 2.42631023538e-12    # m, Compton wavelength
MEC2 = 0.51099895069e6          # eV
ME = 9.1093837139e-31           # kg
G = 6.67430e-11                 # m^3 kg^-1 s^-2
T_P = 5.391247e-44              # s, Planck time
L_P = 1.616255e-35              # m, Planck length

# ---- REPO / CITED values ----
W_LO, W_HI = 0.35e-18, 0.90e-18   # s, surviving window (REPO ee733ec)
AS, ZS = 1e-18, 1e-21
ATTOCLOCK_AS_PER_DEG = 7.135       # as/deg (REPO 0b41390)
SAINADH_BOUND = 1.8e-18            # s, Sainadh 2019 own tunnelling-delay bound
GRW_F_NUCLEON = 1e-16              # s^-1 (SEP, eq. 5)
GRW_D = 1e-7                       # m  (SEP: d = 1e-5 cm)
GRW_ELECTRON_REDUCTION = 2000.0    # SEP: electrons "reduced by about 2000 times"
H2_BOND = 0.74e-10                 # m, Grundmann 2020 "average 0.74 A bond length"
H2_BIRTH = 247e-21                 # s, Grundmann 2020 quoted value
E_RADIUS_BOUND = 1e-18             # m, electron radius upper bound (Wikipedia 'Electron')
E_RADIUS_TRAP = 1e-22              # m, Penning-trap suggestion (same source)
BLOCK_MINPHASE = 113e-21           # s, REPO synthesis s9 (gas-phase bound)
FAILS = []


def check(ok, msg):
    print(("  PASS " if ok else "  FAIL ") + msg)
    if not ok:
        FAILS.append(msg)


def in_window(t):
    return W_LO <= t <= W_HI


def fmt(t):
    if t >= 1e-15 or t < 1e-24:
        return f"{t:.3e} s"
    return f"{t/ZS:9.4g} zs" if t < 1e-19 else f"{t/AS:7.4g} as"


ROWS = []


def row(name, tau, form, universal, verdict, label):
    """tau: predicted time (s) or None if the mechanism has no scale."""
    ROWS.append((name, tau, form, universal, verdict, label))
    r = "n/a" if tau is None else fmt(tau)
    if tau is not None:
        ratio = (W_LO / tau) if tau < W_LO else (tau / W_HI if tau > W_HI else 1.0)
        rtxt = "IN WINDOW" if in_window(tau) else f"x{ratio:.3g} outside"
    else:
        rtxt = "no scale"
    print(f"  {name:<44s} {r:>16s}  {rtxt:<18s} form={form}; universal={universal}; {verdict} [{label}]")


def identities():
    print("\n== 1. Identities among the candidate scales (DERIVED) ==")
    hbar_mc2 = HBAR / MEC2
    check(abs(ALPHA**2 * T_AU / hbar_mc2 - 1) < 1e-8, f"alpha^2 t_au = hbar/mc^2 = {hbar_mc2:.4e} s")
    check(abs(ALPHA * T_AU / (A0 / C) - 1) < 1e-8, f"alpha t_au = a0/c = {A0/C/ZS:.2f} zs")
    check(abs(ALPHA**3 * T_AU / (RE / C) - 1) < 1e-8, f"alpha^3 t_au = r_e/c = {RE/C:.4e} s")
    check(abs(LAMBDA_C / (2 * np.pi) / C / hbar_mc2 - 1) < 1e-8, "lambda_C/(2 pi c) = hbar/mc^2")
    g_lo, g_hi = 2 * HBAR / W_HI, 2 * HBAR / W_LO
    print(f"  all-pass zero energy gamma = 2 hbar/tau_c = {g_lo:.1f}-{g_hi:.1f} eV")
    print(f"  alpha m c^2 = hbar c / a0 = {ALPHA*MEC2:.1f} eV  (tau = 2 hbar/(alpha mc^2) = 2 a0/c = {2*A0/C/ZS:.1f} zs)")
    check(g_lo <= ALPHA * MEC2 <= g_hi, "alpha mc^2 lies inside the gamma range (edge) -> flagged as COINCIDENCE, see s4")
    check(abs(ALPHA * MEC2 - HBAR * C / A0) / (ALPHA * MEC2) < 1e-8, "alpha mc^2 = hbar c / a0 (photon with reduced wavelength a0)")
    return hbar_mc2


def mechanisms(hbar_mc2):
    print("\n== 2. Mechanism table (predicted tau vs window 0.35-0.90 as) ==")
    # 2.1 Compton
    row("Compton time hbar/mc^2", hbar_mc2, "scale only", "yes", "no mechanism makes it a delay; below window", "DERIVED")
    row("Compton period h/mc^2", 2 * np.pi * hbar_mc2, "scale only", "yes", "below window", "DERIVED")
    # 2.2 Zitterbewegung: angular frequency 2mc^2/hbar -> period pi hbar/mc^2
    t_zb = np.pi * hbar_mc2
    row("Zitterbewegung period pi hbar/mc^2", t_zb, "oscillation, zero mean", "yes (free e-)", "no net lag; artifact in QFT; below window", "CITED+DERIVED")
    # 2.3 r_e / c and Abraham-Lorentz
    row("r_e/c", RE / C, "scale only", "yes", "below window by 4.6 decades", "DERIVED")
    tau0 = 2 * RE / (3 * C)
    row("Abraham-Lorentz tau_0 = 2 r_e/3c", tau0, "ADVANCE, |H|<1, acausal pole", "yes", "WRONG sign for a causal all-pass (a delay); also acausal and 5.6e4-1.4e5 too small", "CITED+DERIVED")
    check(abs(tau0 - 6.266e-24) / 6.266e-24 < 1e-3, f"tau_0 = {tau0:.4e} s (Wikipedia: 'approximately 1e-24 sec')")
    # 2.4 vacuum polarization: range lambda_bar_C/2; extra transit-delay upper estimate
    lbar = hbar_mc2 * C
    v10 = C * np.sqrt(1 - (MEC2 / (MEC2 + 10.0))**2)
    v1k = C * np.sqrt(1 - (MEC2 / (MEC2 + 1000.0))**2)
    vp10 = (2 * ALPHA / (3 * np.pi)) * lbar / v10
    vp1k = (2 * ALPHA / (3 * np.pi)) * lbar / v1k
    row("Vacuum polarization (Uehling), 10 eV e-", vp10, "potential phase, E-dependent", "no (1/v, Z)", "upper estimate; non-universal; ~1e3 below", "ASSUMED estimate")
    row("Vacuum polarization (Uehling), 1 keV e-", vp1k, "potential phase, E-dependent", "no (1/v, Z)", "falls with energy -> not universal", "ASSUMED estimate")
    check(vp10 / vp1k > 9, f"VP estimate changes x{vp10/vp1k:.1f} between 10 eV and 1 keV -> not energy-independent")
    # 2.5 QED self-energy: only hbar/mc^2 times powers of alpha (and Z alpha) -> grammar of s4
    row("QED self-energy / mass renormalization", None, "no new time scale", "-", "hbar/mc^2 x alpha^n only -> covered by s4", "ASSUMED (structural)")
    # 2.6 Salecker-Wigner / Ng-van Dam / Page-Wootters / time of arrival
    row("Salecker-Wigner, electron as its own clock", hbar_mc2, "resolution, not shift", "yes", "delta t^2 >= hbar T/(mc^2), delta t=T -> Compton", "DERIVED")
    sw_window = np.sqrt(hbar_mc2 * W_LO), np.sqrt(hbar_mc2 * W_HI)
    print(f"    SW resolution at T=window, M=m_e: {sw_window[0]/ZS:.1f}-{sw_window[1]/ZS:.1f} zs (a spread, not a lag)")
    t_ng = (1e-18 * T_P**2) ** (1 / 3)
    row("Ng-van Dam (T t_P^2)^(1/3), T = 1 as", t_ng, "resolution, not shift", "yes", "1e16 too small", "CITED+DERIVED")
    row("Page-Wootters relational time", None, "framework", "-", "scale set by clock Hamiltonian = free parameter", "CITED")
    toa10, toa1k = HBAR / 10.0, HBAR / 1000.0
    row("Aharonov ToA limit hbar/E_k, E_k=10 eV", toa10, "resolution, not shift", "no (1/E_k)", "tau=hbar/E excluded by He (REPO cdd9855)", "CITED+DERIVED")
    row("Aharonov ToA limit hbar/E_k, E_k=1 keV", toa1k, "resolution, not shift", "no (1/E_k)", "in window only for E_k=0.73-1.88 keV", "CITED+DERIVED")
    # 2.7 collapse models
    f_e = GRW_F_NUCLEON / GRW_ELECTRON_REDUCTION
    row("GRW/CSL hit time for one electron", 1 / f_e, "stochastic localization", "yes", f"~1e37 too long; d={GRW_D:.0e} m >> atom", "CITED+DERIVED")
    p_hit = f_e * W_HI
    check(p_hit < 1e-36, f"GRW hit probability within 0.9 as: {p_hit:.1e}")
    e_g_c = G * ME**2 / lbar
    e_g_p = G * ME**2 / L_P
    row("Diosi-Penrose hbar/E_G, R = lambda_bar_C", HBAR_J / e_g_c, "collapse lifetime", "yes", "~1e42 too long", "CITED+DERIVED")
    row("Diosi-Penrose hbar/E_G, R = Planck length", HBAR_J / e_g_p, "collapse lifetime", "yes", "even at R=l_P: ~1e19 too long", "CITED+DERIVED")
    # 2.8 Bohmian
    row("Bohmian tunnelling time (Sainadh range 10 as)", 10 * AS, "barrier transit", "no (barrier)", "Sainadh: excluded by 1.8 as bound", "CITED")
    check(10 * AS > SAINADH_BOUND, "Bohmian time range (>=10 as) above Sainadh 1.8 as bound -> excluded as a delay")
    # 2.9 photon travel across the target (Grundmann birth-time delay)
    t_h2 = H2_BOND / C
    check(abs(t_h2 - H2_BIRTH) / H2_BIRTH < 0.01, f"H2 bond/c = {t_h2/ZS:.1f} zs reproduces Grundmann 247 zs")
    row("Photon travel across H2 (R/c)", t_h2, "direction-odd (cos beta)", "no (geometry)", "standard physics; already in data/theory", "CITED")
    row("Photon travel across H atom (2 a0/c)", 2 * A0 / C, "direction-odd; 0 mean at nucleus", "no (size)", "edge hit; non-universal; zero centroid lag", "DERIVED")
    for z, lab in [(1, "H 1s"), (2, "He+ 1s"), (18, "Ar17+ 1s (hydrogenic)")]:
        r = 1.5 * A0 / z
        print(f"    <r>/c for {lab:<24s}: {r/C/ZS:7.2f} zs")
    check((1.5 * A0 / 1) / (1.5 * A0 / 18) == 18.0, "light-crossing scale varies x18 between H 1s and Ar 1s (hydrogenic) -> not universal")
    # 2.10 universal electron form factor with zero at gamma
    g_lo, g_hi = 2 * HBAR / W_HI, 2 * HBAR / W_LO
    size_lo, size_hi = HBAR * C / g_hi, HBAR * C / g_lo
    row("Electron form-factor zero at gamma (size)", None, "Blaschke zero (ii)", "yes", f"needs size {size_lo*1e12:.0f}-{size_hi*1e12:.0f} pm vs bound 1e-18 m", "DERIVED+CITED")
    check(size_lo / E_RADIUS_BOUND > 1e7, f"form-factor size exceeds electron-radius bound by {size_lo/E_RADIUS_BOUND:.1e}")
    # 2.11 vacuum-medium readings (REPO)
    row("Vacuum-medium / Lorentz-violating lag", None, "-", "yes", "excluded by >=1e22 (REPO 0eedd10)", "REPO")


def radiation_reaction_sign():
    print("\n== 3. Sign and analyticity of the Abraham-Lorentz response (DERIVED) ==")
    tau0 = 2 * RE / (3 * C)
    # m a - m tau0 a_dot = F, e^{-i w t}:  v = F / (-i w m (1 + i w tau0))
    w = np.array([1e15, 1e18, 1e21])
    H = 1.0 / (1.0 + 1j * w * tau0)
    phase = np.unwrap(np.angle(H))
    dw = w * 1e-6
    Hp = 1.0 / (1.0 + 1j * (w + dw) * tau0)
    tg = (np.angle(Hp) - phase) / dw        # e^{-i w t}: delay = +d(arg)/dw
    check(np.all(tg < 0), f"group delay negative (advance): {tg[0]:.3e} s at w=1e15/s")
    check(abs(tg[0] + tau0) / tau0 < 1e-3, "|advance| -> tau_0 at low frequency")
    pole = 1j / tau0
    check(pole.imag > 0, "pole at w = +i/tau_0 (upper half-plane, e^{-iwt}) -> acausal: pre-acceleration")
    print("  -> WRONG sign for a causal all-pass, which is a delay (inner function, d arg/dE >= 0). Also |H|<1, acausal, and 1e5 too small.")


def pure_delay_is_branch_i():
    print("\n== 3b. A pure-delay factor exp(i E tau/hbar) is causal, unit-modulus, and E-independent (DERIVED) ==")
    tau = 0.5 * AS
    E = np.linspace(1, 5000, 50)
    Ei = 1j * np.linspace(0.1, 5000, 50)  # upper half-plane points
    H = np.exp(1j * E * tau / HBAR)
    check(np.allclose(np.abs(H), 1.0), "|exp(i E tau/hbar)| = 1 on the real axis")
    check(np.all(np.abs(np.exp(1j * Ei * tau / HBAR)) <= 1.0), "bounded in the UHP (inner function: causal)")
    tg = HBAR * np.gradient(np.unwrap(np.angle(H)), E)
    check(np.allclose(tg, tau, rtol=1e-6), "group delay = +tau at every E (a lag; cancels in relative delays)")
    print("  -> branch (i) need not be 'incoherent': a universal coherent pure delay is observationally identical.")


def coincidences():
    print("\n== 4. Look-elsewhere: n/m * pi^q * alpha^p * t_au (grammar fixed before looking) ==")
    P = range(-1, 4)           # alpha^-1 t_au ... alpha^3 t_au (= r_e/c)
    Q = range(-2, 3)
    NM = sorted({n / m for n in range(1, 5) for m in range(1, 5)})
    vals = {}
    for p, q, f in itertools.product(P, Q, NM):
        v = f * np.pi**q * ALPHA**p * T_AU
        key = round(np.log10(v), 9)
        vals.setdefault(key, (v, p, q, f))
    allv = np.array(sorted(v[0] for v in vals.values()))
    hits = sorted([vals[k] for k in vals if in_window(vals[k][0])])
    print(f"  grammar: p in [-1,3], q in [-2,2], n/m with n,m in 1..4 ({len(NM)} ratios) -> {len(allv)} distinct values")
    print(f"  values in window: {len(hits)}")
    for v, p, q, f in hits:
        print(f"    {v/ZS:7.1f} zs = {f:.4g} * pi^{q} * alpha^{p} * t_au")
    lw = np.log(W_HI / W_LO)
    lo, hi = np.log(allv.min()), np.log(allv.max())
    rng = np.random.default_rng(58)
    starts = rng.uniform(lo, hi - lw, 200000)
    la = np.log(allv)
    idx = np.searchsorted(la, starts)
    has = (idx < len(la)) & (la[np.minimum(idx, len(la) - 1)] <= starts + lw)
    p_val = has.mean()
    nexp = len(allv) * lw / (hi - lo)
    print(f"  random window of the same log-width (x{W_HI/W_LO:.2f}) over the grammar's range: P(>=1 hit) = {p_val:.3f}")
    print(f"  mean expected hits per window = {nexp:.1f}; observed {len(hits)}")
    check(p_val > 0.9, "p-value > 0.9: landing a combo in the window is expected by chance (no evidence)")
    # strict 'natural' grammar: alpha^p t_au times {1, 2, 1/2, 2pi, 1/(2pi)}, p in 0..3
    strict = [(f * ALPHA**p * T_AU, p, lab) for p in range(0, 4)
              for f, lab in [(1, "1"), (2, "2"), (0.5, "1/2"), (2 * np.pi, "2pi"), (1 / (2 * np.pi), "1/2pi")]]
    sv = np.array(sorted(s[0] for s in strict))
    sh = [s for s in strict if in_window(s[0])]
    ls = np.log(sv)
    starts = rng.uniform(ls.min(), ls.max() - lw, 200000)
    idx = np.searchsorted(ls, starts)
    has = (idx < len(ls)) & (ls[np.minimum(idx, len(ls) - 1)] <= starts + lw)
    p_strict = has.mean()
    print(f"  strict grammar (20 values): hits = {[f'{s[2]}*alpha^{s[1]}*t_au={s[0]/ZS:.1f} zs' for s in sh]}")
    print(f"  strict grammar P(>=1 hit) = {p_strict:.3f}")
    check(len(sh) == 1 and abs(sh[0][0] - 2 * A0 / C) < 1e-25, "the only strict hit is 2 alpha t_au = 2 a0/c = 353 zs, 0.9 % above the lower edge")
    check(p_strict > 0.3, "strict-grammar p-value > 0.3: not significant")
    return p_val, p_strict, len(hits), len(allv)


def falsifiable_target():
    print("\n== 5. If one insists on the numerological target tau* = 2 a0/c (NOT a prediction) ==")
    t = 2 * A0 / C
    ang = t / AS / ATTOCLOCK_AS_PER_DEG
    print(f"  tau* = {t/AS:.4f} as -> attoclock offset +{ang:.4f} deg for BOTH branches (a delay). The attoclock sign no longer distinguishes them; the keV all-pass shape does.")
    print(f"  3 sigma on tau* needs sigma <= {t/AS/3:.3f} as (cf. PHY-52 spec 0.213 as for the full window)")
    print(f"  branch (ii) zero energy gamma* = alpha mc^2 = {ALPHA*MEC2:.1f} eV; |S| half-saturation at E = gamma*")
    check(t / AS / 3 < 0.213, "a 3-sigma test of tau* is slightly harder than the existing window spec")


def main():
    h = identities()
    mechanisms(h)
    radiation_reaction_sign()
    pure_delay_is_branch_i()
    p, ps, nh, nv = coincidences()
    falsifiable_target()
    n_in = sum(1 for r in ROWS if r[1] is not None and in_window(r[1]))
    n_univ_in = sum(1 for r in ROWS if r[1] is not None and in_window(r[1]) and r[3].startswith("yes"))
    print(f"\n== Summary: {len(ROWS)} rows; {n_in} land in the window; {n_univ_in} of those are universal ==")
    check(n_univ_in == 0, "no universal mechanism lands in the window")
    print("\nALL PASS" if not FAILS else f"\n{len(FAILS)} FAIL(S)")


if __name__ == "__main__":
    main()
