#!/usr/bin/env python3
"""PHY-113 (PRELIMINARY): FeGe lock/release prediction from MEASURED Gilbert damping.
Inputs (CITED, fetched 2026-12-07):
  A = 4.75 pJ/m, D = 0.853 mJ/m^2, Ms = 384 kA/m : Zheng et al., Nature 623, 718 (2023), Methods, https://pmc.ncbi.nlm.nih.gov/articles/PMC10665190/
  gamma_e = 1.76085962784e11 s^-1 T^-1 : NIST CODATA, https://physics.nist.gov/cgi-bin/cuu/Value?gammae
  alpha (FeGe Gilbert damping):
    0.066 +- 0.003  B20 single crystal, 264 K (bulk)          Turgut et al., JAP 122, 183902 (2017)  [publisher page text via search excerpt]
    0.021 +- 0.005  sputtered film on Si(111), 263 K           (quoted in Turgut 2017, same excerpt)
    0.0036 +- 0.0003 film on MgO, 310 K                        (Zhang et al., quoted in Turgut 2017, same excerpt)
    0.038 +- 0.005  thin film, 258 K                           Turgut et al., PRB 95, 134416 (2017) [search excerpt only]
    0.003 +- 0.001  strained epitaxial film on Ge(111), 72 nm, room T (OP); IP 0.0185  Budhathoki et al., JMMM 564, 170053 (2022), https://par.nsf.gov/servlets/purl/10417678
Mapping alpha -> eta (DERIVED for a circularly polarised precessional mode; ellipticity factor xi ASSUMED = 1):
  LLG mode at omega0 decays in amplitude at alpha*omega0 (linewidth); pendulum theta'' + eta theta' + w0^2 theta decays at eta/2  =>  eta = 2 alpha xi omega0,
  beta_C = (omega0/eta)^2 = 1/(4 alpha^2 xi^2)  (unit-free).
Pendulum (PHY-104, RCSJ): release at i = 1 (Omega_ud = w0^2/eta = w0/(2 alpha)), recapture i_r = 4/(pi sqrt(beta_C)) = 8 alpha/pi  =>  Omega_r = 4 w0/pi (alpha-independent).
Units (PHY-108 map, ASSUMED): L = kappa A/D, B = (M/kappa^2) B_D, B_D = D^2/(2 Ms A), t_unit = Ms L^2/(gamma A); f = Omega/(2 pi t_unit) (naive second-order map).
Larmor-equivalent field for a frame rotation Omega: dB = 2 pi f / gamma (ASSUMED equivalence; Gilbert damping breaks it, see note)."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); L = []
def P(s): print(s); L.append(s)
A, Dm, Ms, gam = 4.75e-12, 0.853e-3, 384e3, 1.76085962784e11
kappa, M = 0.5, 1.0
Lu = kappa * A / Dm; BD = Dm**2 / (2 * Ms * A); B = M / kappa**2 * BD; tu = Ms * Lu**2 / (gam * A)
P("PHY-113 FeGe lock/release prediction (PRELIMINARY)")
P(f"Units (DERIVED from CITED A, D, Ms, gamma): L = {Lu*1e9:.3f} nm, B_D = {BD:.4f} T, model field B = {B:.3f} T, t_unit = {tu*1e12:.3f} ps, 1 model rad/time = {1/(2*math.pi*tu)/1e9:.2f} GHz")
sys.path.insert(0, HERE)
import pendulum_ode as PO
W0 = PO.W0; P(f"PHY-87/104 rotor: w0 = {W0:.4f} (nominal rigid torque), magnon gap of that code sqrt((M-kappa^2)/2)*... see note; full-kinetic rotor 0.354, gap 0.433")
alphas = [("Budhathoki 2022 strained film 72 nm RT (OP)", 0.003), ("Zhang (via Turgut 2017) film/MgO 310 K", 0.0036), ("Turgut 2017 sputtered film 263 K", 0.021),
          ("Turgut PRB 2017 thin film 258 K", 0.038), ("Turgut JAP 2017 single crystal 264 K", 0.066)]
fG = 1 / (2 * math.pi * tu) / 1e9
P("\nalpha     beta_C   eta(PHY-87 code)  Omega_ud  i_r     Omega_r   f_release[GHz]  f_recapture[GHz]  dB_rel[T]  dB_rec[T]   source")
for src, a in alphas:
    bc = 1 / (4 * a * a); eta = 2 * a * W0; Oud = W0**2 / eta; ir = 4 / (math.pi * math.sqrt(bc)); Orec = ir * Oud
    P(f"{a:<8.4f} {bc:8.0f}  {eta:8.4f}        {Oud:7.2f}  {ir:.4f}  {Orec:6.3f}    {Oud*fG:9.0f}        {Orec*fG:7.1f}          {2*math.pi*Oud*fG*1e9/gam:7.1f}   {2*math.pi*Orec*fG*1e9/gam:6.2f}    {src}")
P(f"Magnon band bottom for comparison (PHY-108): 16.8 GHz; full-kinetic rotor 0.354 -> {0.354*fG:.1f} GHz (naive map).")
# ODE same ramp as the PDE run (eta = 0.03 ~ alpha 0.021, T = 100, i: 0 -> 1.5 -> 0)
for T in (100.0, 400.0, 4000.0):
    r = PO.ramp(0.03, T); P(f"\nPendulum ODE, eta=0.03 (alpha~0.021), ramp i 0->1.5->0 over T={T:g} (ramp accel dOmega/dt = {3*W0**2/0.03/T:.3f} vs w0^2 = {W0**2:.3f}): " + (f"release i={r['rel']:.3f}, recapture i={r['rec']:.3f}, gap {r['gap']:.3f}, slips {r['slips']}" if r else "no release/recapture"))
for TT in (100, 400):
  f = os.path.join(os.environ.get("SOL_OUT", "/workspace/uft-work/runs"), f"pend_A_eta0.03_T{TT}.json")
  if os.path.exists(f):
      o = json.load(open(f)); h = np.array(o["hist"]); t, i, lag = h[:, 0], h[:, 1], h[:, 2]; T = o["T"]; up = t <= T / 2
      Q = o["Q"][-1][1] if o["Q"] else float("nan")
      s = f"\nFull-field PDE (PHY-104 code, grid A, eta=0.03, T={T:g}): done={o['done']} t_end={t[-1]:.1f}, Om_ud={o['Om_ud']:.2f}, Hopf Q(last)={Q:.4f}"
      ix = np.where(np.abs(lag) >= 180)[0]
      if len(ix):
          k = np.floor((np.abs(lag) + 180) / 360); ch = np.where(np.diff(k) != 0)[0]; j = ch[-1] + 1
          s += f"\n   release i={i[ix[0]]:.3f} ({'up' if up[ix[0]] else 'down'}) = Omega {i[ix[0]]*o['Om_ud']:.2f} -> {i[ix[0]]*o['Om_ud']*fG:.0f} GHz; last slip i={i[j]:.3f} ({'up' if up[j] else 'down'}) = Omega {i[j]*o['Om_ud']:.2f} -> {i[j]*o['Om_ud']*fG:.0f} GHz; slips {int(k.max())}; gap {i[ix[0]]-i[j]:.3f}"
      else: s += "\n   no release"
      s += f"; max|lag| {np.abs(lag).max():.0f} deg; up-ramp lag at i=0.05/0.1: {lag[np.argmin(np.abs(i-0.05)+(~up)*9)]:.0f}/{lag[np.argmin(np.abs(i-0.1)+(~up)*9)]:.0f} deg"
      P(s)
open(os.path.join(HERE, "fege_lock_release_results.txt"), "w").write("\n".join(L) + "\n")
