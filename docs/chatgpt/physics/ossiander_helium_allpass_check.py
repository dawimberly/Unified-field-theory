"""PHY-62: does the Ossiander et al. (Nat. Phys. 13, 280 (2017)) helium
direct-vs-shake-up timing constrain the causal all-pass universal delay?

Inputs (cited, Ossiander 2017, Table 1 and Fig. 1 text; author-hosted PDF
https://www.ph.nat.tum.de/fileadmin/w00bya/e11/Publications/Ossiander_Nature_Physics_2016.pdf):
  photon energy (eV), dtau_exp (as), standard error (as), dtau_theory (as),
  dtau = tau_SU - tau_d (negative = shake-up earlier);
  He ionization energy 24.6 eV, n=2 shake-up excitation 40.8 eV.
Model (paper Eq. tg): tau_g(E) = tau_c / (1 + (E tau_c / 2 hbar)^2), E = kinetic energy (assumed).
An all-pass adds S = tau_g(E_SU) - tau_g(E_d) > 0 to dtau (slower electron later).
A pure clock offset adds nothing (cancels). Theory uncertainty on dtau_theory is
not quoted in Table 1 and is set to zero here (assumed).
"""
import numpy as np

HBAR = 0.6582119569  # eV fs (CODATA 2022, as in paper)
hv = np.array([93.9, 97.2, 108.2, 113.0])
dexp = np.array([-12.6, -10.6, -5.0, -4.9])
se = np.array([0.99, 0.85, 1.01, 1.60])
dth = np.array([-12.7, -11.0, -5.9, -5.8])
IP, DSU = 24.6, 40.8
Ed, Esu = hv - IP, hv - IP - DSU
r = dexp - dth


def tg(E, tc_as):
    tc = tc_as * 1e-3  # fs
    return tc_as / (1 + (E * tc / (2 * HBAR)) ** 2)


def S(tc):
    return tg(Esu, tc) - tg(Ed, tc)


w = 1 / se**2
rbar, sbar = np.sum(w * r) / np.sum(w), 1 / np.sqrt(np.sum(w))
print("kinetic energies direct:", Ed, " shake-up:", Esu)
print("residuals exp-theory (as):", r, " weighted mean %.3f +- %.3f as" % (rbar, sbar))

grid = np.linspace(0, 200, 200001)
chi2 = np.array([np.sum(((r - S(t)) / se) ** 2) for t in grid])
i0 = np.argmin(chi2)
print("chi2 at tc=0: %.3f ; best fit tc=%.2f as, chi2=%.3f" % (chi2[0], grid[i0], chi2[i0]))
# profile-likelihood one-sided 95% (delta chi2 = 2.71) above the best fit, tc >= 0
up = grid[(grid > grid[i0]) & (chi2 > chi2[i0] + 2.71)]
print("95%% upper limit (dchi2=2.71 from best fit): tc < %.2f as" % up[0])
# sensitivity bound: residual mean set to zero (as for the attoclock in the paper)
chi2z = np.array([np.sum((S(t) / se) ** 2) for t in grid])
print("95%% sensitivity bound (mean set to zero, dchi2=2.71): tc < %.2f as" % grid[chi2z > 2.71][0])
Smax = np.array([S(t).max() for t in grid])
print("max over the S curve: S peaks at %.2f as for tc=%.1f as" % (Smax.max(), grid[np.argmax(Smax)]))
for t in [0.35, 0.9, 1.0, 2.0, 5.0, 10.3]:
    print("tc=%5.2f as: S per line (as) =" % t, np.round(S(t), 5))
# self-checks
assert abs(S(0.35)).max() < 1e-3  # motivating range: zs-level, no constraint
assert np.allclose(tg(np.array([0.0]), 3.0), 3.0)
print("ALL PASS")

# S is not monotonic in tc (tau_g -> 0 at all E for very large tc), so report the excluded window
big = np.logspace(0, 4, 400001)
c2b = np.array([np.sum(((r - S(t)) / se) ** 2) for t in big])
exc = big[c2b > chi2[i0] + 2.71]
print("excluded window (dchi2>2.71 from best fit): %.2f as < tc < %.0f as" % (exc[0], exc[-1]))
c2bz = np.array([np.sum((S(t) / se) ** 2) for t in big])
excz = big[c2bz > 2.71]
print("excluded window (sensitivity, mean zero): %.2f as < tc < %.0f as" % (excz[0], excz[-1]))
m = (big >= exc[0]) & (big <= exc[-1])
assert np.all(c2b[m] > chi2[i0] + 2.71), "window not contiguous"
print("window contiguous: yes")
