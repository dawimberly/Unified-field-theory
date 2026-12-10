#!/usr/bin/env python3
"""PHY-174 (PRELIMINARY): running-coupling / dimensional-transmutation test.
Prereg: docs/chatgpt/running-coupling-prereg/prereg-2026-12-10.md (commit 590d6d5). Stdlib only.
All inputs are parsed from files fetched this session into RAW (NIST CODATA 2022, PDG 2025)."""
import math, re, json, sys
RAW = "/workspace/uft-work/runs/phy174/"
PI = math.pi

def nist(key):
    h = open(RAW + "nist_%s.html" % key, encoding="utf8", errors="ignore").read()
    t = re.sub(r"<[^>]*>", " ", h).replace("&nbsp;", " ")
    t = re.sub(r"\s+", " ", t)
    m = re.search(r"Numerical value ([\d\. ]+?) x 10 (-?\d+)", t)
    mant = float(m.group(1).replace(" ", "")); ex = int(m.group(2))
    return mant * 10.0 ** ex

def pdgfloat(fname, pat):
    s = open(RAW + fname, encoding="utf8", errors="ignore").read()
    m = re.search(pat, s)
    return float(m.group(1)), float(m.group(2))

G = nist("bg"); me = nist("me"); mp = nist("mp"); MP = nist("plkm")
alpha_mz, dalpha = pdgfloat("qcd2025.txt", r"αs \(m2Z \) = (0\.\d+) ± (0\.\d+)\s+\(PDG 2025 average\)")
mZ, _ = pdgfloat("rpp2025-sum-gauge-higgs-bosons.txt", r"Mass m = (91\.\d+) ± (0\.\d+) GeV")
mc, _ = pdgfloat("rpp2025-sum-quarks.txt", r"m c = (1\.\d+) ± (0\.\d+) GeV")
mb, _ = pdgfloat("rpp2025-sum-quarks.txt", r"m b = (4\.\d+) ± (0\.\d+) GeV")
mt, _ = pdgfloat("rpp2025-sum-quarks.txt", r"Mass \(direct measurements\) m = (172\.\d+) ± (0\.\d+) GeV")
qcd = open(RAW + "qcd2025.txt", encoding="utf8", errors="ignore").read()
assert "(33 − 2nf )/(12π)" in qcd and "153" in qcd and "19n" in qcd
assert "c11" in qcd and "c20" in qcd
srd = open(RAW + "sred.txt", encoding="utf8", errors="ignore").read()
assert "3λ2 /16π 2" in srd and "Λmax ≃ mph e16π" in srd
print("INPUTS (parsed from fetched files)")
print("  G  = %.5e m3/kg/s2 (CODATA 2022, CITED)" % G)
print("  m_e= %.10e kg; m_p = %.11e kg; M_P = %.6e kg (CITED)" % (me, mp, MP))
print("  alpha_s(mZ)= %.4f +- %.4f (PDG 2025 Eq 9.25, CITED); mZ=%.4f GeV; mc(mc)=%.4f; mb(mb)=%.3f; mt=%.2f GeV" % (alpha_mz, dalpha, mZ, mc, mb, mt))
Nstar = math.log(MP / me)
Nproton = math.log(MP / mp)
lo, hi = Nstar - math.log(10) / 2, Nstar + math.log(10) / 2
print("  N* = ln(M_P/m_e) = %.4f  (window %.4f..%.4f)" % (Nstar, lo, hi))
print("  ln(M_P/m_p) = %.4f ; ln(m_p/m_e) = %.4f  (DERIVED)" % (Nproton, math.log(mp / me)))
assert mt > mZ  # no top threshold between mZ and below

def b0f(nf): return (33 - 2 * nf) / (12 * PI)
def b1f(nf): return (153 - 19 * nf) / (24 * PI ** 2)
C20 = -11 / (72 * PI ** 2)   # PDG: MS-bar heavy-quark mass at mu = m_h (CITED)

def run(a, mu1, mu2, nf, loops, steps=4000):
    """integrate d a/dt = -(b0 a^2 + b1 a^3), t = ln mu^2, from mu1 to mu2"""
    b0, b1 = b0f(nf), (b1f(nf) if loops == 2 else 0.0)
    t1, t2 = math.log(mu1 ** 2), math.log(mu2 ** 2)
    h = (t2 - t1) / steps
    f = lambda x: -(b0 * x * x + b1 * x ** 3)
    for _ in range(steps):
        k1 = f(a); k2 = f(a + h / 2 * k1); k3 = f(a + h / 2 * k2); k4 = f(a + h * k3)
        a += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return a

def match_down(a_up, loops):
    """alpha^(nf+1)(m_h) = alpha^(nf)(1 + c20 alpha^2) [two loops]; continuous at one loop"""
    if loops == 1: return a_up
    x = a_up
    for _ in range(100): x = a_up / (1 + C20 * x * x)
    return x

def lam1(a, mu, nf): return mu * math.exp(-1 / (2 * b0f(nf) * a))

def lam2(a, mu, nf):
    b0, b1 = b0f(nf), b1f(nf)
    g = lambda t: (1 / (b0 * t)) * (1 - b1 * math.log(t) / (b0 ** 2 * t)) - a
    # large-t branch: scan down from t=200 until sign change
    t = 200.0; prev = g(t)
    while t > 1.5:
        t2 = t - 0.001; cur = g(t2)
        if prev * cur <= 0: break
        t, prev = t2, cur
    lo_, hi_ = t2, t
    for _ in range(200):
        mid = 0.5 * (lo_ + hi_)
        if g(lo_) * g(mid) <= 0: hi_ = mid
        else: lo_ = mid
    tt = 0.5 * (lo_ + hi_)
    return mu * math.exp(-tt / 2)

def chain(amz, loops):
    a5b = run(amz, mZ, mb, 5, loops)
    a4b = match_down(a5b, loops)
    a4c = run(a4b, mb, mc, 4, loops)
    a3c = match_down(a4c, loops)
    L = (lam1 if loops == 1 else lam2)
    return {"a5(mZ)": amz, "a5(mb)": a5b, "a4(mb)": a4b, "a4(mc)": a4c, "a3(mc)": a3c,
            "L5": L(amz, mZ, 5), "L4": L(a4b, mb, 4), "L3": L(a3c, mc, 3)}

# code check (prereg): one-loop numeric integration vs closed form, nf=5, mZ -> 10 GeV
L5 = lam1(alpha_mz, mZ, 5)
num = run(alpha_mz, mZ, 10.0, 5, 1, steps=20000)
cf = 1 / (b0f(5) * math.log(100.0 / L5 ** 2))
relerr = abs(num / cf - 1)
print("\nCODE CHECK one-loop numeric vs closed form at 10 GeV: rel err = %.2e (need < 1e-6): %s" % (relerr, "OK" if relerr < 1e-6 else "FAILED"))

print("\nPART A (running alpha_s with thresholds mb(mb), mc(mc))")
resA = {}
for loops in (1, 2):
    r = chain(alpha_mz, loops)
    resA[loops] = r
    print(" %d-loop: alpha5(mb)=%.4f alpha4(mc)=%.4f alpha3(mc)=%.4f" % (loops, r["a5(mb)"], r["a4(mc)"], r["a3(mc)"]))
    for k in ("L5", "L4", "L3"):
        print("    Lambda^(%s) = %.1f MeV  ln(M_P/Lambda)=%.3f" % (k[1], r[k] * 1e3, math.log(MP * 2.99792458e8 ** 2 / 1.602176634e-19 / 1e9 / r[k])))
# M_P in GeV via kg: M_P c^2 / (e * 1e9)
c = 299792458.0; e = 1.602176634e-19   # exact SI definitions (CITED, NIST: c and e exact)
MPGeV = MP * c * c / e / 1e9
mpGeV = mp * c * c / e / 1e9
print(" M_P = %.5e GeV ; m_p = %.6f GeV (DERIVED from kg, c, e)" % (MPGeV, mpGeV))
winlo, winhi = math.exp(-1.5), math.exp(1.5)
verdA = {}
for loops in (1, 2):
    L3 = resA[loops]["L3"]
    NL = math.log(MPGeV / L3)
    d = NL - math.log(MPGeV / mpGeV)
    ok = abs(d) <= 1.5
    verdA[loops] = (L3, NL, d, ok)
    print(" %d-loop: Lambda3/m_p = %.4f (window %.4f..%.4f); ln(M_P/Lambda3) = %.3f vs ln(M_P/m_p) = %.3f; diff = %+.3f -> %s" % (loops, L3 / mpGeV, winlo, winhi, NL, math.log(MPGeV / mpGeV), d, "PASS" if ok else "FAIL"))
print(" alpha_s(mZ) +-1 sigma on two-loop Lambda3:")
for da in (-dalpha, 0, dalpha):
    r = chain(alpha_mz + da, 2)
    print("    alpha=%.4f  Lambda3=%.1f MeV  Lambda3/m_p=%.3f  ln(M_P/L3)=%.3f" % (alpha_mz + da, r["L3"] * 1e3, r["L3"] / mpGeV, math.log(MPGeV / r["L3"])))
print(" PART A VERDICT (two-loop is the committed criterion): %s" % ("PASS (known physics)" if verdA[2][3] else "FAIL"))
print(" Gap to the electron target: N* - ln(M_P/m_p) = %.3f = ln(m_p/m_e); the electron mass is a Yukawa coupling the SM does not explain, so no QCD-type running supplies it" % (Nstar - Nproton))
print(" Sensitivity (DERIVED): at fixed b0, N = 1/(2 b0 alpha_UV), so dN/N = -d alpha_UV/alpha_UV; staying within +-1.5 of 44.0 needs alpha_UV to %.1f%%; hitting the +-1.15 N* window needs %.1f%%" % (100 * 1.5 / Nproton, 100 * 1.1513 / Nstar))

print("\nPART B (model couplings; one-loop, committed evaluations only)")
lam = 1.0
lamS = 6 * lam
N_lam = 16 * PI ** 2 / (3 * lamS)
print(" lambda (rho self-coupling), U=(lam/4)(rho^2-v^2)^2 -> lam_S = 6 lam; d lam/d ln mu = 9 lam^2/(8 pi^2) > 0 (Landau pole = UV scale, wrong sign)")
print("   at committed lam=1 (ASSUMED): N_lam = ln(Lambda_pole/v) = 16 pi^2/(3 lam_S) = 8 pi^2/(9 lam) = %.3f ; Lambda_pole/v = %.3e (reviewer's UNVERIFIED ~1e4 v: consistent)" % (N_lam, math.exp(N_lam)))
lam_req = 8 * PI ** 2 / (9 * Nstar)
print("   REQUIREMENT (not a fit, cannot count): N_lam = N* needs lam = %.4f (%.1fx below the committed 1); N_lam - N* = %.2f" % (lam_req, 1 / lam_req, N_lam - Nstar))
print("   |N_lam - N*| = %.2f >= ln10 = %.3f -> order-of-magnitude-miss FAIL; and sign is UV, so the pole cannot make m_e from M_P" % (abs(N_lam - Nstar), math.log(10)))
print("   Landau-pole exponent vs EFT scale ln(4 pi) = %.2f: the pole lies %.1f e-folds above v, beyond the NDA cutoff (4 pi v)" % (math.log(4 * PI), N_lam))
print(" kappa (Skyrme-Faddeev F^2 coefficient, non-renormalizable EFT): additive log running Gamma/(16 pi^2) per e-fold; Gamma for the S^2 target NOT sourced (UNVERIFIED)")
print("   algebra only: kappa(mu)=0 at ln(mu0/Lambda) = 16 pi^2 kappa0/Gamma = %.1f kappa0/Gamma; N* would need kappa0/Gamma = %.4f (i.e. Gamma = %.2f for kappa0=1)" % (16 * PI ** 2, Nstar / (16 * PI ** 2), 16 * PI ** 2 / Nstar))
print("   N* = %.1f is %.0fx the EFT range ln(4 pi) = %.2f; sign of Gamma UNVERIFIED -> no verdict possible beyond non-pass" % (Nstar, Nstar / math.log(4 * PI), math.log(4 * PI)))
print(" DMI kappa_DMI=0.5, Zeeman M=1: relevant operators (power-law scales), no log transmutation")
print(" gauge/Yukawa/matter couplings: none in the model")
for eps in (251.2, 315.8):
    print(" info: unit map v = m_e c^2/eps (eps=%.1f, ASSUMED, PHY-171): ln(M_P c^2/v) = N* + ln eps = %.2f" % (eps, Nstar + math.log(eps)))
adm = {"v": False, "lambda": False, "kappa": False, "DMI/Zeeman": False}
print(" admissible independently fixed start values (PHY-172 sec 3 rule): %s" % adm)
anyPass = any(adm.values()) and False
print(" PART B VERDICT: %s" % ("PASS" if anyPass else "FAIL = UNTESTABLE (no coupling has an independently fixed start); additionally lambda has the wrong sign (Landau pole) and the wrong magnitude (N_lam=%.2f at lam=1), kappa unsourced" % N_lam))
json.dump({"N_star": Nstar, "N_proton": Nproton, "A": {str(k): {"Lambda3_GeV": v[0], "lnMP_over_L": v[1], "diff": v[2], "pass": v[3]} for k, v in verdA.items()},
           "chain2": resA[2], "chain1": resA[1], "N_lambda": N_lam, "lambda_required": lam_req}, open(RAW + "results.json", "w"), indent=1)
