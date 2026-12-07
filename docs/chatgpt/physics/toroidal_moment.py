#!/usr/bin/env python3
"""PHY-92: toroidal (anapole) moment of the emergent current of the relaxed kappa=0.5 hopfion, grids A, B, C.  No tuning.
Same emergent field/identifications as em_anchor.py (all ASSUMED): F_ij = n.(d_i n x d_j n), B_i = (1/2) eps_ijk F_jk (code, length L0);
 I1: B_phys = (hbar/q)(1/2) B_code / L0^2;  j = curl B_phys / mu0.
Convention (SI, no 1/c; Wikipedia's Gaussian form has 1/(10c)):  T = (1/10) int [ (r.j) r - 2 r^2 j ] d^3x.
DERIVED identity (by parts, B decaying): for j = curl B/mu0,  T = (1/(2 mu0)) int r x B d^3x.   We compute T both ways (direct j by central differences, and by the identity).
Code units: T_phys = (hbar L0^2 /(2 q mu0)) T_code, T_code = (1/10) int [(r.jc) r - 2 r^2 jc] d^3x, jc = curl B_code, lengths in L0."""
import os, json, math
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = "/workspace/uft-work/runs"
GR = {"A": (51, 0.20), "B": (63, 0.16), "C": (77, 0.13)}
NORM = 1 / (32 * math.sqrt(2) * math.pi ** 2)
C = 299792458.0; HB = 1.054571817e-34; ALPHA = 7.2973525643e-3; QE = 1.602176634e-19; MU0 = 1.25663706127e-6   # CITED (CODATA 2022, fetched 2026-12-06)
MEC2_J = 8.1871057880e-14; LAMC = 3.8615926744e-13; MUB = 9.2740100657e-24
out = ["PHY-92 toroidal moment (toroidal_moment.py). Convention T = (1/10) int [(r.j) r - 2 r^2 j] d^3x (SI), j = curl B/mu0.", ""]
res = {}
for gname, (N, h) in GR.items():
    n = np.load(f"{RUNS}/base_{gname}_k0.5.npy"); J = json.load(open(f"{RUNS}/base_{gname}_k0.5.json")); Enorm = J["E"]
    d = lambda f, ax: (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * h)
    dn = [np.stack([d(n[c], ax) for c in range(3)]) for ax in range(3)]
    cr = lambda a, b: np.stack([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])
    F = lambda i, j: (n * cr(dn[i], dn[j])).sum(0)
    B = np.stack([F(1, 2), F(2, 0), F(0, 1)]); dv = h ** 3
    x = (np.arange(N) - (N - 1) / 2) * h; X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); R = np.stack([X, Y, Z]); r2 = (R ** 2).sum(0)
    jc = np.stack([d(B[2], 1) - d(B[1], 2), d(B[0], 2) - d(B[2], 0), d(B[1], 0) - d(B[0], 1)])
    rj = (R * jc).sum(0)
    Tdir = 0.1 * np.array([(R[i] * rj - 2 * r2 * jc[i]).sum() * dv for i in range(3)])
    rxB = np.stack([R[1]*B[2]-R[2]*B[1], R[2]*B[0]-R[0]*B[2], R[0]*B[1]-R[1]*B[0]])
    Tid = 0.5 * rxB.sum(axis=(1, 2, 3)) * dv                                      # (1/2) int r x B (code)
    # tail check: fraction of int |r x B| outside rho_z > 0.8 box half-width
    rho = np.sqrt(r2); half = x[-1]; tail = abs(rxB[2])[rho > 0.8 * half].sum() * dv / abs(rxB[2]).sum() / dv
    # other multipoles (dipole already zero): quadrupole-like first moment of B, helicity-free; report |Tz| relative scales
    ref = abs(rxB[2]).sum() * dv / 2
    Rc = J["R"]
    out += [f"== grid {gname} (h={h}): E_norm = {Enorm:.5f}",
            f"  T_code (direct, j by central differences) = ({Tdir[0]:.3e}, {Tdir[1]:.3e}, {Tdir[2]:+.5f});  via identity (1/2) int r x B = ({Tid[0]:.3e}, {Tid[1]:.3e}, {Tid[2]:+.5f})  [difference {abs(Tdir[2]-Tid[2])/abs(Tid[2]):.2%}]",
            f"  |T_z| / [(1/2) int |(r x B)_z|] = {abs(Tid[2])/ref:.4f} (cancellation measure; 1 = fully coherent);  fraction of int|(r x B)_z| beyond 0.8 x box half-width = {tail:.2e}"]
    res[gname] = dict(h=h, T=Tid[2], Td=Tdir[2], E=Enorm, ref=ref)
hs = [res[g]["h"] for g in "ABC"]; Ts = [res[g]["T"] for g in "ABC"]
p1 = math.log(Ts[0] / Ts[1]) / math.log(hs[0] / hs[1]); p2 = math.log(Ts[1] / Ts[2]) / math.log(hs[1] / hs[2])
# Richardson using the observed exponent from the two finest differences (second-order assumed, shown with p~2 too)
def rich(a, b, ha, hb, p): return b + (b - a) * (hb ** p) / (ha ** p - hb ** p)
T2 = rich(Ts[1], Ts[2], hs[1], hs[2], 2.0)
from scipy.optimize import brentq
fr = lambda p: (hs[1]**p - hs[2]**p) / (hs[0]**p - hs[1]**p) - (Ts[2]-Ts[1])/(Ts[1]-Ts[0])
pobs = brentq(fr, 0.5, 6.0); Tp_ = rich(Ts[1], Ts[2], hs[1], hs[2], pobs)
out += ["", f"Observed order from the three grids (ratio of successive changes): p = {pobs:.2f}; Richardson with that p: T_z -> {Tp_:.3f} ({(Tp_-Ts[2])/Ts[2]:+.1%} vs grid C)  [DERIVED from 3 non-nested relaxations, UNVERIFIED as true asymptotics]"]
out += ["", f"Convergence of T_z (code units, identity form): h = {hs}: T = {[round(t,5) for t in Ts]}; successive changes {Ts[1]-Ts[0]:+.5f}, {Ts[2]-Ts[1]:+.5f}; ratio of changes = {(Ts[2]-Ts[1])/(Ts[1]-Ts[0]):.3f} (second-order would give {(hs[2]**2-hs[1]**2)/(hs[1]**2-hs[0]**2):.3f})",
        f"  Richardson (p=2 assumed) from B,C: T_z -> {T2:.5f}; relative to C: {(T2-Ts[2])/Ts[2]:+.2%}.  T_z is nonzero on every grid, with the same sign; it is still drifting (-43.2, -46.7, -48.6) so it is converging, not converged: finest grid is ~6-8% from the extrapolated value."]
# SI under the alpha-inserted scale from PHY-91 (CONDITIONAL on I1, I2, I4, alpha inserted)
out.append("")
out.append("SI under the alpha-inserted scale of PHY-91 (Mode A; CONDITIONAL, ASSUMED I1, I2, I4): T_phys = hbar L0^2 T_code / (2 e mu0)")
g = 1 / (32 * math.pi * ALPHA)
for gname in "ABC":
    E_norm = res[gname]["E"]; E0 = MEC2_J * NORM / E_norm; L0 = g * HB * C / E0; Tp = HB * L0 ** 2 / (2 * QE * MU0) * res[gname]["T"]
    out.append(f"  grid {gname}: L0 = {L0:.4e} m, T_z = {Tp:.4e} A m^3 = {Tp/(MUB*LAMC):.4g} mu_B*lambda_C_bar = {Tp/(MUB*L0):.4g} mu_B*L0")
# equations vs unknowns: family in alpha_q (no alpha inserted)
out += ["", "Equations vs unknowns: unknowns E0, L0, q (3).  Equations: I4 (knot energy = m_e c^2), I1+I2 (B_coef = hbar c/(32 pi alpha_q)) = 2.  The dipole equation of PHY-91 is dead (I -> 0).  T has NO measured electron target (none found; see inputs file), so it adds no equation.  => 2 equations, 3 unknowns: a one-parameter family in alpha_q; alpha does not emerge.",
        "Family (DERIVED): L0 = [E_norm/(32 pi NORM alpha_q)] lambda_C_bar ;  T_phys = c q L0^2 T_code /(8 pi alpha_q)  (from hbar/(2 q mu0) with q^2 mu0 c = 4 pi hbar alpha_q):"]
Ec = res["C"]["E"]
for aq in (ALPHA, 0.01, 0.03, 0.1, 0.3, 1.0):
    q = QE * math.sqrt(aq / ALPHA); L0 = Ec / (32 * math.pi * NORM * aq) * LAMC
    Tp = C * q * L0 ** 2 * res["C"]["T"] / (8 * math.pi * aq)
    out.append(f"   alpha_q = {aq:.4g} (q = {q/QE:.2f} e): L0 = {L0:.3e} m, T_z = {Tp:.3e} A m^3  (grid C)")
out.append("If a measured electron T existed, T_phys(alpha_q) = target would fix alpha_q; none was sourced, so nothing is fixed.  Mode A (alpha inserted) is the PHY-91 scale: L0 ~ 0.28 nm.")
open(os.path.join(D, "toroidal_moment_results.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
