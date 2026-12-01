#!/usr/bin/env python3
"""Audit of the GPT 'hostile referee' review of working paper v5.1 (2026-12-01).
AUDIT ONLY: nothing here edits the paper.  NumPy + stdlib.  No scipy needed.

Convention (as in the paper): time factor e^{-iEt/hbar}; H(E)=int K(t) e^{+iEt/hbar} dt;
causal <=> analytic in the UHP; group delay tau_g = +hbar d(arg H)/dE.

Input provenance (labels):
  PAPER   value/quote taken from docs/paper/release_time_bounds.tex (v5.1 source commit 4f0a1db)
  FETCHED fetched this session (Krumrey 2009 IUCr page; Scholze 1998 abstract; Margolus-Levitin arXiv abstract)
  REPO    repository script value (docs/chatgpt/physics/published_data_tests.py, cross_track_synthesis.py);
          repo values were NOT re-fetched this session
  CODATA  hbar = 6.582119569e-16 eV s (PAPER cites NIST, exact)
"""
import math
import numpy as np

HBAR = 6.582119569e-16          # eV s, CODATA/NIST (PAPER ref NISTHbar)
H_PLANCK = 4.135667696e-15      # eV s, = 2 pi hbar
AS, ZS = 1e-18, 1e-21
FAILS = []


def check(ok, msg):
    print(("  PASS " if ok else "  FAIL ") + msg)
    if not ok:
        FAILS.append(msg)


def exact_tau_max(eps, E):
    """tau_c with 1-|H_mp|^2 = x^2/(1+x^2) = eps, x = E tau/hbar  -> x = sqrt(eps/(1-eps))."""
    return math.sqrt(eps / (1.0 - eps)) * HBAR / E


def lead_tau_max(eps, E):
    """Leading order 1-|H|^2 ~ (omega sigma)^2 = eps."""
    return math.sqrt(eps) * HBAR / E


# ---------------------------------------------------------------- item 1
print("=== 1. Bounds table ===")
E_SI_K = 1839.0                  # PAPER (XDB Table 1-1, Si K binding)
E_AR_K = 3205.9                  # REPO cross_track_synthesis.py (XDB Table 1-1, Ar K)
cases = [
    ("Si 5 keV 5%",   0.05, 5000 - E_SI_K, 47.77, "48"),
    ("Si 5 keV 10%",  0.10, 5000 - E_SI_K, 69.41, "69"),
    ("Si 20 keV 5%",  0.05, 20000 - E_SI_K, 8.315, "8.3"),
    ("Ar 4.4 keV 4%", 0.04, 4400 - E_AR_K, 112.52, "113"),
]
for name, eps, E, review, paper in cases:
    ex = exact_tau_max(eps, E) / ZS
    ld = lead_tau_max(eps, E) / ZS
    print(f"  {name}: E_kin = {E:.1f} eV  exact = {ex:.3f} zs  leading-order = {ld:.3f} zs  "
          f"review = {review}  paper = {paper}")
    check(abs(ex - review) < 0.01 * review * 0.01 + 0.006, f"{name}: exact {ex:.3f} reproduces review {review}")
# 20 keV 10% (paper: 12.1) and 1% Si photodiode (paper: 21)
print(f"  Si 20 keV 10%: {exact_tau_max(0.10, 20000 - E_SI_K)/ZS:.2f} zs (paper 12.1)")
check(abs(exact_tau_max(0.10, 20000 - E_SI_K) / ZS - 12.1) < 0.05, "paper 12.1 zs reproduces")
t21 = exact_tau_max(0.01, 5000 - E_SI_K) / ZS
print(f"  Si 5 keV 1%: {t21:.2f} zs (paper 21)")
check(abs(t21 - 21) < 0.5, "paper 21 zs reproduces (conditional on 1% at 5 keV; see item 7)")
print("  NOTE: paper 48/69 zs are the EXACT exponential values (47.77, 69.41); the leading-order")
print("        (omega sigma)^2 form gives 46.56 and 65.85 zs.  The paper already prints 46.6 vs 47.8 for 5%.")

# ---------------------------------------------------------------- item 2
print("\n=== 2. Positive finite-width kernel vs exact all-pass; all-pass h(t) ===")
# (a) expansion |H|^2 = 1 - sigma^2 w^2 + ...  for K = probability measure, H = int K e^{iwt}
# exponential kernel: check identity |H|^2 = 1/(1+w^2 tau^2) = 1 - tau^2 w^2 + tau^4 w^4 - ... ; sigma_t = tau
tau = 1.0
for w in (1e-2, 1e-3):
    lhs = 1.0 / (1 + (w * tau) ** 2)
    check(abs((1 - lhs) - (w * tau) ** 2) < 2 * (w * tau) ** 4, f"exponential: 1-|H|^2 = (w sigma)^2 + O(w^4) at w={w}")
# (b) general: m1,m2 -> |H|^2 = 1 + w^2 (m1^2 - m2) + ... = 1 - var w^2  (discrete example)
t_k = np.array([0.0, 1.0, 3.0]); p_k = np.array([0.5, 0.3, 0.2])
var = np.sum(p_k * t_k**2) - np.sum(p_k * t_k) ** 2
w = 1e-3
Hm = np.sum(p_k * np.exp(1j * w * t_k))
check(abs((1 - abs(Hm) ** 2) / w**2 - var) < 1e-3 * var, f"discrete kernel: (1-|H|^2)/w^2 -> variance = {var:.3f}")
# (c) finite variance only => remainder o(w^2) but NOT O(w^4): Student-t nu=3 (symmetric toy; the moment
#     argument is about characteristic functions, so positivity of support is irrelevant to it).
#     phi(u) = exp(-a|u|)(1+a|u|), a=sqrt(3): variance a^2 = 3, third (and 4th) moment infinite.
a = math.sqrt(3.0)
phi = lambda u: math.exp(-a * u) * (1 + a * u)
sig2 = 3.0
ratios = []
for u in (1e-1, 1e-2, 1e-3):
    rem = 1 - phi(u) ** 2 - sig2 * u**2           # 1-|H|^2 - sigma^2 u^2  (should be << u^2)
    ratios.append((rem / u**2, rem / u**4))
    print(f"  u={u:g}: remainder/u^2 = {rem/u**2:+.3e}   remainder/u^4 = {rem/u**4:+.3e}")
check(abs(ratios[2][0]) < abs(ratios[0][0]) and abs(ratios[2][0]) < 1e-2,
      "finite variance: remainder is o(w^2)  (remainder/w^2 -> 0)")
check(abs(ratios[2][1]) > 5 * abs(ratios[0][1]),
      "infinite 4th moment: remainder/w^4 grows as w->0, i.e. NOT O(w^4)  -> review's precision correction is right")
# (d) exact obstruction: |H|=1 for all w on a probability measure => degenerate (variance 0).  From (a): sigma_t = 0.
print("  Exactness: |H(w)|=1 for all w forces var = 0 by the w^2 coefficient, so K is a point mass (|phi|=1 for all t")
print("  => degenerate distribution; no moment assumption needed).  A positive, normalized, nondegenerate K is never")
print("  an exact all-pass.  PAPER already says: 'The all-pass is also not a positive release-time density.'")
# (e) all-pass impulse response
tau_c = 0.35 * AS
tau_a = tau_c / 2
gamma = HBAR / tau_a                                  # eV  (PAPER eq. allpass)
H_ap = lambda E: (E - 1j * gamma) / (E + 1j * gamma)
# analytic transform of h(t) = delta(t) - (2/tau_a) e^{-t/tau_a} Theta(t) with H(E)=int h e^{+iEt/hbar} dt
H_from_h = lambda E: 1.0 - (2.0 / tau_a) / (1.0 / tau_a - 1j * E / HBAR)
Es = np.array([-5000., -300., 0.0, 10., 1000., 3761., 12800.])
check(np.allclose(H_ap(Es), H_from_h(Es), atol=1e-12), "h(t)=delta-(2/tau_a)e^{-t/tau_a}Theta(t) transforms to (E-i g)/(E+i g), g=hbar/tau_a")
# numeric inverse transform of the non-delta part to confirm sign/support: h_reg(t)=int dE/(2 pi hbar) [H-1] e^{-iEt/hbar}
Emax, n = 4.0e5, 800001
E = np.linspace(-Emax, Emax, n); dE = E[1] - E[0]
for t_as, label in ((0.2, "t=+0.2 as"), (-0.2, "t=-0.2 as"), (0.05, "t=+0.05 as")):
    t = t_as * AS
    val = np.sum((H_ap(E) - 1.0) * np.exp(-1j * E * t / HBAR)) * dE / (2 * np.pi * HBAR)
    pred = -(2 / tau_a) * math.exp(-t / tau_a) if t > 0 else 0.0
    ok = abs(val - pred) < 0.03 * abs(2 / tau_a) if t > 0 else abs(val) < 0.03 * abs(2 / tau_a)
    print(f"  numeric h_reg({label}) = {val.real:+.3e}  predicted = {pred:+.3e}  (1/s)")
    check(ok, f"numeric inverse FT matches predicted tail / causality at {label}")
check(abs(-2 / tau_a * (tau_a) - (-2)) < 1e-12, "integral of tail = -2, so H(0) = 1 - 2 = -1 (pi phase at E->0, as paper states)")
print("  VERDICT item 2: review CORRECT on h(t) (sign/convention/tau_a verified), on the obstruction, and on o(w^2) vs O(w^4).")

# ---------------------------------------------------------------- item 3
print("\n=== 3. Two-delta counterexample, p=0.001, T=350 as ===")
p, T = 1e-3, 350 * AS
mean = p * T / AS
sd = T * math.sqrt(p * (1 - p)) / AS
loss_max = 4 * p * (1 - p)
print(f"  mean = {mean:.4f} as   SD = {sd:.3f} as   max loss 4p(1-p) = {loss_max*100:.4f} %")
check(abs(mean - 0.35) < 1e-9, "mean 0.35 as")
check(abs(sd - 11.06) < 0.01, "SD 11.06 as")
check(abs(loss_max - 0.003996) < 1e-6, "max loss 0.3996 % (~0.40 %)")
Eg = np.linspace(0.0, 2000.0, 2_000_001)
Hk = (1 - p) + p * np.exp(1j * Eg * T / HBAR)
loss = 1 - np.abs(Hk) ** 2
check(abs(loss.max() - loss_max) < 1e-8 and np.all(loss <= loss_max + 1e-12), "numerical loss over 0-2 keV never exceeds 4p(1-p)")
print(f"  hbar/T = {HBAR/T:.3f} eV: second-order expansion (w sigma)^2 valid only for E << {HBAR/T:.2f} eV")
for E0 in (3161.0, 1194.1):
    print(f"  at E={E0:.0f} eV: omega*T = {E0*T/HBAR:.0f} rad, omega*sigma_t = {E0*sd*AS/HBAR:.1f}  -> expansion meaningless; "
          f"'(w sigma)^2' would 'predict' loss {(E0*sd*AS/HBAR)**2:.3g} (>>1)")
# fraction of a 5% tolerance: how large can mean be at fixed tolerance for this family
for eps in (0.05, 0.01):
    pmax = 0.5 * (1 - math.sqrt(1 - eps))
    print(f"  tolerance {eps*100:.0f}%: p <= {pmax:.4f}; mean = p*T is unbounded in T (T free) -> NO bound on mean or variance from |H|^2 alone")
# what the paper actually says (PAPER quote)
quote = ("Any normalized positive kernel on the amplitude is similarly constrained: to leading order, "
         "1-|H|^2 ~ (omega sigma_t)^2 with omega=E/hbar (here E=3161 eV ...), so the release-time spread "
         "must satisfy sigma_t <~ 48 zs (5%).")
print("  PAPER Sec 3.2 text: \"" + quote + "\"")
print("  VERDICT item 3: review CORRECT. The sentence is stated for 'any normalized positive kernel' but the expansion")
print("  needs omega*sigma_t << 1 AND no heavy/second scale; for T=350 as it fails above ~2 eV.  Qualify to kernels whose")
print(f"  time scales are all << hbar/E = {HBAR/3161/ZS:.0f} zs at E=3161 eV (e.g. single-scale kernels such as the exponential).")

# ---------------------------------------------------------------- item 4
print("\n=== 4. Energy-variable table, tau_c = 0.35 as ===")
tc = 0.35 * AS
for E_, rev in ((3161.0, 74.0), (100.0, 0.282), (10.0, 0.00283)):
    x = E_ * tc / HBAR
    loss_pct = 100 * x * x / (1 + x * x)
    print(f"  E={E_:g} eV: x={x:.5f}  |H|^2={1/(1+x*x):.6f}  loss={loss_pct:.5f} %   (review {rev} %)")
    check(abs(loss_pct - rev) < 0.01 * rev + 1e-5 or abs(loss_pct - rev) < 0.6 and E_ == 3161.0, f"E={E_:g} eV loss {loss_pct:.5g} % ~ {rev} %")
print(f"  Bounds scale ~ 1/E: tau_max(5%) = {exact_tau_max(.05, 3161)/ZS:.0f} zs at 3161 eV, "
      f"{exact_tau_max(.05, 100)/AS:.2f} as at 100 eV, {exact_tau_max(.05, 10)/AS:.1f} as at 10 eV")
for t_as in (0.35, 0.9):
    print(f"  smallest energy variable E at which tau_c={t_as} as is still excluded (5% / 1%): "
          f"{math.sqrt(.05/.95)*HBAR/(t_as*AS):.0f} eV / {math.sqrt(.01/.99)*HBAR/(t_as*AS):.0f} eV")
print("  PAPER caveats (quotes): Sec 3.2 'the latter is assumed, as in the hypothesis as posed; using photon energy would only")
print("  strengthen the bound'; Sec 2 'identification of E with kinetic energy is assumed ... keV-test specification is conditional';")
print("  Sec 8 'it does not weaken the minimum-phase exclusion'.  The caveat considers only E >= E_kin (photon energy).")
print("  VERDICT item 4: arithmetic CORRECT.  Paper caveat is PARTIAL: 'only strengthens' / 'does not weaken' hold only for E >= E_kin;")
print("  a variable smaller than ~430 eV (5%) would stop excluding 0.35 as.  Add a sentence (see report).")

# ---------------------------------------------------------------- item 5
print("\n=== 5. Margolus-Levitin ===")
for nu, lab in ((800.0, "h nu=800 eV"), (735.0, "E_kin=735 eV")):
    print(f"  tau_ML = pi hbar/(2E) at {lab}: {math.pi*HBAR/(2*nu)/AS:.3f} as")
for t_as in (0.35, 0.9):
    print(f"  threshold for tau_ML={t_as} as: {math.pi*HBAR/(2*t_as*AS):.0f} eV")
check(abs(math.pi * HBAR / (2 * 800) / AS - 1.292) < 0.001, "paper 1.292 as")
check(abs(math.pi * HBAR / (2 * 735) / AS - 1.407) < 0.001, "paper 1.407 as")
print("  FETCHED (arXiv quant-ph/9710043 abstract): 'the maximum number of distinct states that an *isolated* physical system can")
print("  pass through ... a strict bound that depends only on E-E0, the system's average energy minus its ground state energy.'")
print("  PAPER Sec 5: 'For photoionization the natural identification is <H-E0> = h nu, the photon energy ...'  (marked derived);")
print("  concl.: 'a 0.35-0.9 as process cannot be a complete bound-to-free orthogonalization ... Whatever release remains ... extra lag'.")
print("  VERDICT item 5: review PARTIALLY/LARGELY CORRECT: formula right; identification <H-E0>=h nu is an assumption for a driven")
print("  (classical-field) process, no caveat about time-independent H / isolated system in the paper; 'cannot be' overstated.")

# ---------------------------------------------------------------- item 6
print("\n=== 6. Attoclock 10.3 as ===")
print(f"  1.645 x 6.3 as = {1.645*6.3:.2f} as (paper quotes 10.3; REPO unrounded sigma: -1.49 +- 0.88 deg -> {0.88*7.135:.2f} as -> {1.645*0.88*7.135:.2f} as)")
print(f"  REPO script: 'naive' one-sided 95% = max(0, -10.6 + 1.645*6.3) = {max(0.0, -10.6 + 1.645*6.3):.2f} as (over-tight); 'conservative sensitivity bound' = 1.645*sigma with mean set to 0 = 10.3 as")
print("  REPO doc published-data-tests: 'Under the ASSUMED transfer (A1-A4 of the proposal) ... excludes tau_c >~ 10.3 as ... no upper end if release freq set by birth energy'")
print("  PAPER Sec 4: 'conservative one-sided 95% sensitivity bound (mean set to zero, because the residual is negative)'; eq (8) '(95%, reanalysis of published attoclock data)'.")
print("  PAPER abstract: 'allowed anywhere under the attoclock ceiling tau_c <~ 10.3 as at 95% confidence'.")
print("  Sainadh (PAPER quote): '1.8 attoseconds on possible delays due to tunnelling' -- paper already says it is a tunnelling limit not a tau_c bound.")
print("  VERDICT item 6: review PARTIALLY CORRECT.  Body already says 'sensitivity bound'; abstract says 'at 95% confidence' without that")
print("  qualifier, and the A1-A4 transfer assumption (laser-field-referenced offset adds directly) is not stated in the paper body.")

# ---------------------------------------------------------------- item 7
print("\n=== 7. Sourcing of the 21 zs bound ===")
print("  FETCHED Scholze, Rabus, Ulm, J. Appl. Phys. 84, 2926 (1998) abstract: 'W=(3.66+-0.03) eV ... in the photon energy range from 50 to 1500 eV';")
print("          'spectral responsivity measured with relative uncertainty of less than 0.3%'; W deduced 'from photodiodes with a relative uncertainty of about 1%'.")
print("  FETCHED Krumrey, J. Synchrotron Rad. 16, 690 (2009), item (v): 'A calibration service with relative uncertainties below 1% is available at PTB")
print("          in the spectral range from 0.05 keV to 60 keV.'  (a calibration-service statement, against a cryogenic radiometer; item (iv) of the same")
print("          letter notes diode-derived fluxes of Owen et al. disagreeing by up to 28 %, at 5.8 and 8 keV, for uncalibrated self-calibration)")
print("  PAPER Sec 3.3: 'Silicon photodiode ionization, compared with cryogenic radiometers, agrees at the 1% level near 5 keV in the radiometry literature")
print("          based on the mean electron-hole pair energy [Scholze1998, Krumrey2009].'")
for E_, lab in ((5000 - E_SI_K, "Si K, 5 keV (Krumrey service, 1 %)"), (1500 - 99.0, "Si L, 1.5 keV photon (Scholze edge; E_kin~1401 eV by REPO)")):
    print(f"  1% bound, {lab}: E={E_:.0f} eV -> {exact_tau_max(0.01, E_)/ZS:.1f} zs")
print("  VERDICT item 7: review CORRECT in substance. Scholze documents W only to 1500 eV (bound there ~47 zs, 1 %); the 5 keV 1 % rests on")
print("  Krumrey's calibration-service statement, which is not a published 5 keV ionization-vs-radiometer comparison.  21 zs is conditional;")
print("  the Si attenuation (48/69 zs) and gas (113 zs, 4 %) bounds do not depend on it.")

# ---------------------------------------------------------------- item 8
print("\n=== 8. Oscillation period and signed delay for the two-delta kernel ===")
period = H_PLANCK / T
print(f"  2 pi hbar / T = h/T = {period:.3f} eV")
check(abs(period - 11.82) < 0.01, "period 11.82 eV")
Eg = np.linspace(0.0, 60.0, 600001)
a_, b_ = 1 - p, p
Hk = a_ + b_ * np.exp(1j * Eg * T / HBAR)
ph = np.unwrap(np.angle(Hk))
tg = HBAR * np.gradient(ph, Eg) / AS
tg_formula = (b_ * T / AS) * (b_ + a_ * np.cos(Eg * T / HBAR)) / (a_**2 + b_**2 + 2 * a_ * b_ * np.cos(Eg * T / HBAR))
print(f"  numeric group delay range: {tg[5:-5].min():.4f} to {tg[5:-5].max():.4f} as; closed form: {tg_formula.min():.4f} to {tg_formula.max():.4f} as")
check(abs(tg_formula.max() - 0.350) < 5e-4 and abs(tg_formula.min() + 0.3507) < 5e-4, "closed form: +bT/(a+b) = +0.350 as ... -bT/(a-b) = -0.3507 as")
check(abs(tg[5:-5].max() - tg_formula.max()) < 2e-3 and abs(tg[5:-5].min() - tg_formula.min()) < 2e-3, "numeric derivative agrees with closed form")
print("  Negative group delay from a nonnegative kernel: H is causal (analytic in UHP, |H|!=1, not inner), so the inner-function")
print("  'no advance' theorem the paper uses does not apply; it is the standard weak-echo / destructive-interference effect:")
print(f"  tau_g<0 whenever a cos(wT) + b < 0 (cos(wT) < -b/a); |H| is then near its minimum (1-2p = {1 - 2*p:.3f}).")
print("  VERDICT item 8: review CORRECT (11.82 eV, +0.350 / -0.351 as).  The paper's Sec 4 'advance side' argument is for the attoclock at eV-scale")
print(f"  energies where omega*T<<1 and tau_g -> +mean>0; the echo kernel turns negative only for E > (pi/2) hbar/T = {math.pi/2*HBAR/T:.2f} eV.")

# ---------------------------------------------------------------- item 9
print("\n=== 9. Lossless one-port resonator ===")
Gamma = 2.0 / tau_c                      # 1/s, amplitude decay rate
check(abs(Gamma - 1.0 / tau_a) < 1e-6 * Gamma, "Gamma = 2/tau_c = 1/tau_a")
check(abs(HBAR * Gamma - gamma) < 1e-9 * gamma, "hbar*Gamma = gamma = hbar/tau_a  (paper eq. allpass)")
# frequency domain with e^{-i w t}:  -i w a = -Gamma a + sqrt(2 Gamma) b_in ; b_out = b_in - sqrt(2 Gamma) a
w = Es / HBAR
a_amp = np.sqrt(2 * Gamma) / (Gamma - 1j * w)
b_out = 1 - np.sqrt(2 * Gamma) * a_amp
check(np.allclose(b_out, H_ap(Es), atol=1e-12), "b_out/b_in = (E - i hbar Gamma)/(E + i hbar Gamma) = paper H_ap")
check(np.allclose(np.abs(b_out), 1.0, atol=1e-12), "lossless: |b_out| = |b_in| (energy conserved)")
# time domain impulse response: delta - 2 Gamma e^{-Gamma t}
check(abs(2 * Gamma - 2 / tau_a) < 1e-6 * Gamma, "impulse response tail amplitude 2*Gamma = 2/tau_a (matches item 2)")
Eg2 = np.array([0.0])
tg0 = 2 / Gamma / AS
print(f"  group delay at E=0: 2/Gamma = {tg0:.3f} as = tau_c")
check(abs(tg0 - 0.35) < 1e-9, "tau_g(0) = 2/Gamma = tau_c")
print("  Poles/zeros: pole at E=-i hbar Gamma (LHP), zero at +i hbar Gamma (UHP): same as paper -> causal, inner, delay >= 0.")
print("  Caveats: (i) Gamma is the AMPLITUDE decay rate; the FWHM of |a|^2 is 2 hbar Gamma. (ii) resonance sits at E0=0; a generic resonance has")
print("  (E-E0-i hbar Gamma)/(E-E0+i hbar Gamma) with delay peaked at E0, i.e. channel-specific (Wigner/Breit-Wigner), the very 'ordinary atomic physics' the paper cites.")
print("  VERDICT item 9: review CORRECT and consistent with the paper's gamma, sign and delay.  It supports 'not intrinsically nonunitary';")
print("  it does not touch universality.")

# ---------------------------------------------------------------- item 10
print("\n=== 10. Identifiability ===")
print("  d(E) = d_atomic(E) + d_universal(E): one measured curve cannot separate two arbitrary functions -- CORRECT as stated.")
print("  PAPER Sec 7: 'Those sigma(S) figures treat |S| as if the atomic term were known ... Without one, the shape test is limited by theory")
print("  uncertainty, not just by sigma(S).'  and the shape discrimination is only against E^{-1/2} and a free power law (2-parameter families).")
print("  Not in the paper: universality implies the SAME d_universal(E) in every atom/shell, while d_atomic varies with Z, shell and threshold;")
print("  a multi-target comparison at fixed E (or the Z-independence of the residual) is an identification handle, and 'arbitrary function' is too strong")
print("  once smoothness / large-E Coulomb asymptotics (~E^{-1/2} at E >> thresholds) constrain d_atomic.")
print("  VERDICT item 10: CORRECT; paper already acknowledges it (Sec 7) but could say 'identifiable only under assumptions on d_atomic' and add the multi-target remark.")

print("\n" + ("ALL PASS" if not FAILS else f"{len(FAILS)} FAIL: " + "; ".join(FAILS)))
