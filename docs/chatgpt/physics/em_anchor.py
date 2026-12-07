#!/usr/bin/env python3
"""PHY-91: second anchor from the knot's emergent electromagnetism.  No tuning, no fit to 0.35-0.9 as.
Fields: committed relaxed kappa=0.5 knot (runs/base_{A,B}_k0.5.npy; E from the committed json).  Emergent (Faddeev) field
 F_ij = n.(d_i n x d_j n),  B_i = (1/2) eps_ijk F_jk  (code units, length L0).  DERIVED identity: E4-density (1/2)|d_i n x d_j n|^2 = (1/2) F_ij F_ij = |B|^2.
IDENTIFICATIONS (all ASSUMED):
 I1 charge/flux: an electron-like probe of charge q follows n with Berry phase = (1/2) solid angle, so physical B = (hbar/q) * (1/2) B_code / L0^2 (flux of Q-type unit = h/q).
 I2 field energy: the quartic term B_coef |B_code|^2 (coefficient B = g hbar c) IS the emergent magnetic energy int B_phys^2/(2 mu0) d^3x.
 I3 moment: m = (1/2) int r x j, j = curl B_phys/mu0   =>  (exact for a localised field, by parts)  m = (1/mu0) int B_phys d^3x.
 I4 mass: knot rest energy = m_e c^2 (E_knot = E_norm * E0/NORM).   I5 moment target: |m| = mu_B^(q) = q hbar/(2 m_e) (g=2; real ratio 1.00116, CITED, shown).
Algebra (DERIVED, with alpha_q = q^2 mu0 c/(4 pi hbar)):  (I1,I2): B_coef = hbar c/(32 pi alpha_q);  I4: E0 = m_e c^2 NORM/E_norm;  L0 = B_coef/E0.
 I3: m_z = hbar L0 I/(2 q mu0), I = int B_z,code d^3x.
Run: python3 em_anchor.py"""
import os, re, json, math
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = "/workspace/uft-work/runs"
GR = {"A": (51, 0.20), "B": (63, 0.16), "C": (77, 0.13)}
NORM = 1 / (32 * math.sqrt(2) * math.pi ** 2)
# CITED, CODATA 2022 fetched this session (em_anchor_inputs_2026-12-06.txt)
C = 299792458.0; HB = 1.054571817e-34; ALPHA = 7.2973525643e-3; QE = 1.602176634e-19; MU0 = 1.25663706127e-6
MEC2_J = 8.1871057880e-14; LAMC = 3.8615926744e-13; MUB = 9.2740100657e-24; MUE_RATIO = 1.00115965218046; MUE = 9.2847646917e-24
ME = MEC2_J / C ** 2
txt = open(os.path.join(D, "spin_orbit_drive_results.txt")).read()
Ts = [float(x) for x in re.findall(r"^   T=(\d+) r=", txt, re.M)]
fits = {}
for lab in ("low", "mid", "high"):
    m = re.search(r"FITTED delay vs TRUE threshold \(%s=([0-9.]+), 6 rates\): beta = ([0-9.]+) \+- ([0-9.]+).*delays ([0-9., ]+)" % lab, txt)
    d = np.array([float(x) for x in m.group(4).split(",")]); Tsel = sorted(t for t in Ts if t >= 80)
    p = np.polyfit(np.log(3.0 / np.array(Tsel)), np.log(d), 1); fits[lab] = dict(beta=-p[0], B=math.exp(p[1]))
def Dphys(tau, t0, f): return t0 * f["B"] * (3 * t0 / tau) ** (-f["beta"])
out = ["PHY-91 emergent-EM anchor (em_anchor.py).  Committed relaxed kappa=0.5 knot, grids A, B.", ""]
res = {}
for gname in ("A", "B", "C"):
    N, h = GR[gname]; n = np.load(f"{RUNS}/base_{gname}_k0.5.npy"); J = json.load(open(f"{RUNS}/base_{gname}_k0.5.json"))
    d = lambda f, ax: (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * h)
    dn = [np.stack([d(n[c], ax) for c in range(3)]) for ax in range(3)]            # dn[i][c]
    cr = lambda a, b: np.stack([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])
    F = {}
    for i, j in ((1, 2), (2, 0), (0, 1)): F[(i, j)] = (n * cr(dn[i], dn[j])).sum(0)
    B = np.stack([F[(1, 2)], F[(2, 0)], F[(0, 1)]])                              # B_i = 1/2 eps F_jk = F_jk (cyclic)
    dv = h ** 3; E4 = NORM * (B ** 2).sum() * dv                                     # (1/2) F_ij F_ij = |B|^2 summed
    div = (d(B[0], 0) + d(B[1], 1) + d(B[2], 2)); k0 = N // 2
    flux0 = B[2][:, :, k0].sum() * h * h
    xx = (np.arange(N) - (N - 1) / 2) * h; XX, YY = np.meshgrid(xx, xx, indexing="ij"); RR = np.hypot(XX, YY)
    rcore = RR.flat[np.argmin(n[2][:, :, k0])]; fdisc = B[2][:, :, k0][RR < rcore].sum() * h * h          # flux through the disc bounded by the n3=-1 core ring
    fz = [B[2][:, :, k].sum() * h * h / (4 * math.pi) for k in range(N)]; Iabs = abs(B[2]).sum() * dv
    Isigned = B[2].sum() * dv; I = abs(Isigned); Ix, Iy = B[0].sum() * dv, B[1].sum() * dv
    # helicity via Coulomb-gauge A = curl^-1 B (periodic FFT; field localised, box +-%g)
    kx = 2 * np.pi * np.fft.fftfreq(N, d=h); K = np.stack(np.meshgrid(kx, kx, kx, indexing="ij")); K2 = (K ** 2).sum(0); K2[0, 0, 0] = 1.0
    Bk = np.fft.fftn(B, axes=(1, 2, 3)); Ak = 1j * np.stack([K[1]*Bk[2]-K[2]*Bk[1], K[2]*Bk[0]-K[0]*Bk[2], K[0]*Bk[1]-K[1]*Bk[0]]) / K2
    Ak[:, 0, 0, 0] = 0; A = np.real(np.fft.ifftn(Ak, axes=(1, 2, 3))); Hel = (A * B).sum() * dv
    Enorm = J["E"]; Q = J["Q"]
    out += [f"== grid {gname} (N={N}, h={h}): E_norm = {Enorm:.5f} (committed), Q = {Q:.5f}",
            f"  E4 recomputed from B = {E4:.5f} vs committed {J['E4']:.5f} (identity check); max|div B|*h/max|B| = {abs(div).max()*h/abs(B).max():.2e}",
            f"  n3 at centre = {n[2][k0,k0,k0]:.3f}, core ring (min n3 = {n[2][:,:,k0].min():.3f}) at rho = {rcore:.2f}: n goes +e3 -> -e3 -> +e3 along z=0 (degree-0 plane)",
            f"  flux through full z=0 plane = {flux0/(4*math.pi):+.4f} x 4pi ; max |plane flux| over all z-planes = {max(abs(v) for v in fz):.4f} x 4pi (topologically each plane has degree 0 -> 0; residual = discretisation)",
            f"  flux through the disc rho < core ring at z=0 = {fdisc/(4*math.pi):+.4f} x 4pi (expected +-1: one flux unit, DERIVED up to discretisation)",
            f"  int B_z d^3x = I = {Isigned:.4f}, int |B_z| d^3x = {Iabs:.2f}, |I|/int|B_z| = {abs(Isigned)/Iabs:.4f}",
            f"  I = int B_z d^3x = {I:.4f} (Bx,By integrals {Ix:.2e}, {Iy:.2e}); int |B|^2 d^3x = {(B**2).sum()*dv:.3f}",
            f"  helicity int A.B d^3x (Coulomb gauge, periodic box) = {Hel:.2f} = {Hel/(16*math.pi**2):.4f} x 16 pi^2 (Hopf Q = {Q:.4f}; topological identity expects 1; box-truncation error)"]
    # ---- Mode B: alpha NOT inserted: unknowns (E0, L0, q); equations I4, (I1+I2), I3+I5
    K_ = Enorm / (32 * math.pi * NORM)                                              # L0 = K_/alpha_q * lamC   (from I2, I4)
    # I3,I5: L0 = (4 pi/I) alpha_q lamC  ->  alpha_q^2 = K_ I /(4 pi)
    aq2 = K_ * I / (4 * math.pi); aq = math.sqrt(aq2)
    out += [f"  [Mode B: 3 unknowns E0, L0, q ; 3 equations I4, I1+I2, I3+I5] emergent alpha_q^2 = E_norm I/(128 pi^2 NORM)*... = {aq2:.4f}; alpha_q = {aq:.4f}; 1/alpha_q = {1/aq:.4f}; measured alpha = {ALPHA:.6e} (1/alpha = {1/ALPHA:.3f}); alpha_q/alpha = {aq/ALPHA:.1f}",
            f"      (alpha_q > 1 would be a non-perturbative coupling: the matched 'charge' is q = {math.sqrt(aq/ALPHA):.2f} e)"]
    # ---- Mode A: alpha inserted (CITED): unknowns (E0, L0); equations I4, I1+I2 -> fixed; I3+I5 becomes a check
    g = 1 / (32 * math.pi * ALPHA); E0_J = MEC2_J * NORM / Enorm; L0 = g * HB * C / E0_J; t0 = L0 / C * 1e18
    mom_ratio = (HB * L0 * I / (2 * QE * MU0)) / (QE * HB / (2 * ME))              # m_em / mu_B  (q = e)
    Eknot_eV = MEC2_J / 1.602176634e-19
    out += [f"  [Mode A: alpha inserted (CITED) -> g = 1/(32 pi alpha) = {g:.4f}] E0 = {E0_J/1.602176634e-19:.4f} eV, L0 = {L0:.4e} m = {L0/LAMC:.3f} lamC_bar = {L0/5.29177210544e-11:.3e} a0; t0 = L0/c = {t0:.4g} as; rms knot size R = 2.185 L0 = {2.1854*L0:.3e} m",
            f"      emergent moment / mu_B(e) = L0 I/(4 pi alpha lamC) = {mom_ratio:.4f}  [(vs 1 for g=2; the measured |mu_e|/mu_B = {MUE_RATIO:.6f})] ; mismatch factor {mom_ratio:.4g}",
            f"      emergent-flux check: flux quantum h/e = {2*math.pi*HB/QE:.4e} Wb; peak B_phys = {(HB/(2*QE))*abs(B).max()/L0**2:.3e} T"]
    for lab, f in fits.items():
        out.append(f"      delay ({lab} threshold, beta={f['beta']:.3f}): T_model(200 as)={200/t0:.3g}; D(200)={Dphys(200.,t0,f):.4g} as, D(600)={Dphys(600.,t0,f):.4g} as, dD={Dphys(600.,t0,f)-Dphys(200.,t0,f):.4g} as  (fit range T 80-800)")
    out.append("")
    res[gname] = dict(I=I, aq=aq, L0=L0, mom=mom_ratio, t0=t0, h=h)
rA, rB, rC = res["A"], res["B"], res["C"]
p1 = math.log(rA["I"] / rB["I"]) / math.log(rA["h"] / rB["h"]); p2 = math.log(rB["I"] / rC["I"]) / math.log(rB["h"] / rC["h"])
out += [f"Convergence of the emergent dipole integral I = |int B_z d^3x| with h = 0.20, 0.16, 0.13: {rA['I']:.3f}, {rB['I']:.3f}, {rC['I']:.3f}; local exponents I ~ h^p: p = {p1:.2f}, {p2:.2f} (-> 0 as h -> 0; the continuum value is 0 by flux topology).",
        f"Mode B alpha_q (formula alpha_q^2 = E_norm I/(128 pi^2 NORM...)) therefore tracks I and is a discretisation artefact: {rA['aq']:.3f}, {rB['aq']:.3f}, {rC['aq']:.3f}; it has no continuum limit except 0 (the moment equation cannot be satisfied with finite L0).",
        f"Grid sensitivity (A,B,C) Mode A: L0 {rA['L0']:.3e}, {rB['L0']:.3e}, {rC['L0']:.3e} m; t0 {rA['t0']:.4f}, {rB['t0']:.4f}, {rC['t0']:.4f} as (these use only E_norm, so they converge)",
        "Unknown/equation count: unknowns (E0, L0, q) [A,B -> (E0,L0); q = emergent-photon coupling].  Equations: I4 (mass), I1+I2 (field energy normalisation), I3+I5 (moment) = 3.",
        "Mode B (nothing measured except m_e c^2 inserted): the moment equation needs I = int B_z != 0, but I -> 0 as h -> 0 (zero flux through every plane), so it has NO finite solution: alpha does not emerge.  Mode A inserts measured alpha (hence e, mu0, g = 1/(32 pi alpha)), fixes L0 from I2+I4 alone, and the emergent moment (0 in the continuum) cannot match mu_B.",
        "Every identification I1-I5 is ASSUMED; changing a factor (e.g. flux convention h/q vs h/2q, 2/3 vs 1 in the moment, g=2 vs 2.0023) rescales alpha_q or the check by that factor."]
open(os.path.join(D, "em_anchor_results.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
