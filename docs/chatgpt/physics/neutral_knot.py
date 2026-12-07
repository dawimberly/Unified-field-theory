#!/usr/bin/env python3
"""PHY-94: identify the knot with a neutral (Majorana-like) particle.  Is its toroidal moment consistent with sourced neutrino bounds, and does any sourced quantity fix the scale?  No tuning.
Model side (committed, DERIVED earlier): T_code = -48.647 (grid C), Richardson -51.454 (PHY-92); knot energy E_norm = 1.20967 (grid C); NORM = 1/(32 sqrt2 pi^2).
Family (DERIVED, PHY-91/92, identifications I1, I2 ASSUMED): B_coef = hbar c/(32 pi alpha_q); E0 = m c^2 NORM/E_norm (ASSUMED: knot rest energy = neutrino mass m);
 L0 = [E_norm/(32 pi NORM alpha_q)] * hbar/(m c);  T_phys = c q L0^2 |T_code| /(8 pi alpha_q), q = e sqrt(alpha_q/alpha).
Bounds: KATRIN m < 0.45 eV; charge radius -1.3e-32 < <r^2> < 3.32e-32 cm^2 (Giunti-Studenikin Eq. 102); a = <r^2>/6 (SM, model dependent); T = e c a (ASSUMED bridge)."""
import os, math
D = os.path.dirname(os.path.abspath(__file__))
C = 299792458.0; HB = 1.054571817e-34; ALPHA = 7.2973525643e-3; QE = 1.602176634e-19; EV = 1.602176634e-19
NORM = 1 / (32 * math.sqrt(2) * math.pi ** 2); ENORM = 1.20967
TC = {"grid C": 48.64714, "Richardson p=2.5": 51.454}
M_EV = 0.45                                       # CITED KATRIN upper limit (90% CL)
R2_UP, R2_LO = 3.32e-32, -1.3e-32                 # cm^2 CITED (Giunti-Studenikin Eq. 102)
A_UP = R2_UP / 6 * 1e-4                           # m^2 (a = r^2/6), upper end
T_BOUND = QE * C * A_UP                           # A m^3 (ASSUMED bridge T = e c a)
lam_nu = HB * C / (M_EV * EV)                     # hbar/(m c) in m for m at the bound
out = ["PHY-94 neutral-knot test (neutral_knot.py).",
       f"Inputs: m_nu < {M_EV} eV (KATRIN, CITED); <r^2> in [{R2_LO:.2e}, {R2_UP:.2e}] cm^2 (CITED, Giunti-Studenikin Eq.102); a = <r^2>/6 (CITED, SM, model dependent) -> |a| < {A_UP*1e4:.2e} cm^2 = {A_UP:.2e} m^2; "
       f"bridge T = e c a (ASSUMED) -> |T| < {T_BOUND:.2e} A m^3.  hbar/(m c) at 0.45 eV = {lam_nu:.3e} m.", ""]
def pred(aq, tc, m_ev=M_EV):
    q = QE * math.sqrt(aq / ALPHA); lam = HB * C / (m_ev * EV)
    L0 = ENORM / (32 * math.pi * NORM * aq) * lam
    return L0, c_T(q, L0, aq, tc)
def c_T(q, L0, aq, tc): return C * q * L0 ** 2 * tc / (8 * math.pi * aq)
for lab, tc in TC.items():
    out.append(f"|T_code| = {tc} ({lab}):")
    for aq in (ALPHA, 0.01, 0.1, 1.0, 4 * math.pi):
        L0, T = pred(aq, tc); a_m2 = T / (QE * C)
        out.append(f"   alpha_q = {aq:.4g}: L0 = {L0:.3e} m, |T| = {T:.3e} A m^3 ; a = T/(e c) = {a_m2*1e4:.2e} cm^2 ; ratio to bound = {T/T_BOUND:.2e}")
    # alpha_q at which |T| = bound: |T| ~ alpha_q^(-5/2)
    L0a, Ta = pred(ALPHA, tc); aq_star = ALPHA * (Ta / T_BOUND) ** (2 / 5)
    L0s, Ts = pred(aq_star, tc)
    out.append(f"   |T| = bound requires alpha_q = {aq_star:.3e} (= {aq_star/ALPHA:.2e} x alpha; |T| ~ alpha_q^(-5/2)), i.e. q = {math.sqrt(aq_star/ALPHA):.2e} e, L0 = {L0s:.2e} m ({L0s/lam_nu:.2e} x hbar/(m c))")
out += ["", "Mass dependence (alpha_q = alpha, grid C): T ~ L0^2 ~ m^(-2), so the bound mass 0.45 eV gives the SMALLEST T over the allowed masses (lighter neutrinos make it larger):"]
for m in (0.45, 0.1, 0.05):
    L0, T = pred(ALPHA, TC["grid C"], m); out.append(f"   m = {m} eV: L0 = {L0:.3e} m, |T| = {T:.3e} A m^3, ratio to bound = {T/T_BOUND:.2e}  (m = 0.1, 0.05 eV are illustrative, not sourced)")
out += ["", "Count: unknowns E0, L0, q.  Equations: knot energy = m_nu c^2 (m_nu only an UPPER bound, not a value) and I1+I2.  The bounds are inequalities, so they fix no equation; at most they exclude a range of alpha_q.  The scale is not fixed.",
        "Natural-case check (alpha_q = alpha, i.e. the emergent photon is the real one, ASSUMED): L0 ~ 0.3 mm and |T| ~ 1e-15 A m^3, about 1e32 times the bound.",
        "Otherwise the bound is met only for alpha_q ~ 3.5e10 (q ~ 2e6 e) and L0 ~ 7e-17 m, about 1e-10 of hbar/(m c): a coupling ~1e12 times alpha and a knot far smaller than its own Compton wavelength, i.e. not a sensible regime."]
open(os.path.join(D, "neutral_knot_results.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
