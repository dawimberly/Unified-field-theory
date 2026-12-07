#!/usr/bin/env python3
"""PHY-100 part 2: rotor-in-potential spectrum on SU(2).  Needs rotor_spectrum_inputs.json from rotor_spectrum.py.
H = hbar^2 [ (J(J+1)-k^2)/(2a) + k^2/(2b) ] + V(R),  V(R) = sum_jl P_jl R_jl (rigid DMI pinning, unrelaxed), Wigner-D basis |J m k>,
Pi-odd = half-odd J (fermion), Pi-even = integer J (boson).  q = m - k is conserved (diagonal rotation)."""
import os, sys, math, json
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
import rotor_spectrum as RS
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def brute_check():
    """Direct dense-grid integration of one set of matrix elements, to validate selection rules + normalisation."""
    rng = np.random.default_rng(1); Pm = rng.normal(size=(3, 3))
    J2list = [1, 2, 3]
    B, V = RS.potential(Pm, J2list, 12)
    na, nb_, ng = 24, 40, 48
    al = (np.arange(na) + 0.5) * 2 * math.pi / na; ga = (np.arange(ng) + 0.5) * 4 * math.pi / ng
    xs, ws = np.polynomial.legendre.leggauss(nb_); be = np.arccos(xs)
    dd = {J2: RS.wigner_d(J2, be) for J2 in J2list}
    Rf = np.zeros((na, nb_, ng))
    for i, a in enumerate(al):
        for q, b in enumerate(be):
            for g_i, g in enumerate(ga):
                Rf[i, q, g_i] = (Pm * (RS.Rz(a) @ RS.Ry(b) @ RS.Rz(g))).sum()
    def Dfun(J2, m2, k2):
        d = dd[J2][(m2 + J2) // 2, (k2 + J2) // 2]
        return np.exp(-1j * m2 / 2 * al)[:, None, None] * d[None, :, None] * np.exp(-1j * k2 / 2 * ga)[None, None, :]
    worst = 0.0
    pairs = [(0, 1), (3, 7), (5, 5), (2, 9), (10, 14), (4, 12), (7, 16)]
    for ia, ib in pairs:
        if ia >= len(B) or ib >= len(B): continue
        a, b = B[ia], B[ib]
        Da, Db = Dfun(*a), Dfun(*b)
        integ = (np.conj(Da) * Rf * Db * ws[None, :, None]).sum() * (2 * math.pi / na) * (4 * math.pi / ng)
        val = integ * math.sqrt((a[0] + 1) * (b[0] + 1)) / (16 * math.pi ** 2)
        worst = max(worst, abs(val - V[ia, ib]))
        if abs(V[ia, ib]) > 1e-6 or abs(val) > 1e-6: P(f"  brute {a}->{b}: dense {val.real:+.6f}{val.imag:+.6f}j vs Fourier {V[ia,ib].real:+.6f}{V[ia,ib].imag:+.6f}j")
    # norm check
    Da = Dfun(*B[3]); nrm = (np.abs(Da) ** 2 * ws[None, :, None]).sum() * (2 * math.pi / na) * (4 * math.pi / ng) * (B[3][0] + 1) / (16 * math.pi ** 2)
    P(f"  brute-force check worst |dense - Fourier| = {worst:.2e}; norm of one D function = {nrm:.6f}; Hermitian V: {np.abs(V-V.conj().T).max():.1e}")

def analyse(a, b, Pm, hbar, J2max, label, nq=None):
    J2list = list(range(1, J2max + 1, 2)) + list(range(0, J2max + 1, 2))
    J2list.sort()
    B, H0, V = RS.spectrum(a, b, Pm, hbar, J2list, nq or (J2max + 6))
    qv = np.array([(x[1] - x[2]) / 2 for x in B])
    res = {}
    for par in ("odd", "even"):
        w, U, Bs = RS.solve(B, H0, V, par)
        Jw = np.array([x[0] for x in Bs])
        # ground state (average over exact degeneracy)
        deg = np.where(np.abs(w - w[0]) < 1e-9)[0]
        wt = {}
        for J2 in sorted(set(Jw)):
            wt[J2 / 2] = float(np.mean([(np.abs(U[:, i]) ** 2)[Jw == J2].sum() for i in deg]))
        JJ = float(np.mean([(np.abs(U[:, i]) ** 2 * (Jw / 2) * (Jw / 2 + 1)).sum() for i in deg]))
        gap = next((w[i] - w[0] for i in range(len(w)) if w[i] - w[0] > 1e-7), float("nan"))
        res[par] = dict(E0=float(w[0]), deg=len(deg), wt=wt, JJ=JJ, gap=gap, E=w[:6].tolist())
    return res

if __name__ == "__main__":
    P("PHY-100 rotor spectrum (PRELIMINARY). Units: Sutcliffe energy/length units, c=1; hbar_t is a free parameter (scanned).")
    P("Validation of the Wigner-D matrix elements:"); brute_check()
    inp = json.load(open(os.path.join(D, "rotor_spectrum_inputs.json")))
    for grid in ("A", "C"):
        v = inp[grid]; a, b = v["a"], v["b"]; Pm = np.array(v["Pm"])
        P(f"\n== grid {grid}: a={a:.4f}, b={b:.4f}; P_perp={Pm[0,0]:+.5f}, P_zz={Pm[2,2]:+.5f} (V = P_perp (R_xx+R_yy) + P_zz R_zz; V(1)={np.trace(Pm):+.5f})")
        # free-rotor check
        for hbar in (0.15, 0.25, 0.35, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0):
            J2max = 15 if hbar >= 0.5 else 21
            r = analyse(a, b, Pm, hbar, J2max, grid)
            o, e = r["odd"], r["even"]
            wt = {k: round(x, 4) for k, x in o["wt"].items() if x > 5e-5}
            P(f"hbar={hbar:4.2f}  E0(odd)={o['E0']:+.4f} E0(even)={e['E0']:+.4f} split={o['E0']-e['E0']:+.4f}  gap_odd={o['gap']:.4f} gap_even={e['gap']:.4f}  odd GS deg={o['deg']}  J-weights(odd GS)={wt}  <J(J+1)>={o['JJ']:.3f}  even GS J0 weight={e['wt'].get(0.0,0):.4f}")
        # convergence at one hbar
        for hb in (0.25, 1.0):
            r1 = analyse(a, b, Pm, hb, 13, grid); r2 = analyse(a, b, Pm, hb, 21, grid)
            P(f"  convergence hbar={hb}: Jmax 13/2 vs 21/2: E0(odd) {r1['odd']['E0']:+.5f} vs {r2['odd']['E0']:+.5f}; w(J=1/2) {r1['odd']['wt'].get(0.5,0):.4f} vs {r2['odd']['wt'].get(0.5,0):.4f}")
    # PHY-87-style kinetic term, grid C, for contrast
    I4m = np.array(inp["C"]["I4m"]); a2, b2 = 0.5 * (I4m[0, 0] + I4m[1, 1]), I4m[2, 2]; Pm = np.array(inp["C"]["Pm"])
    P(f"\n== contrast: PHY-87-style kinetic term (no quartic), grid C: a={a2:.4f}, b={b2:.4f}")
    for hbar in (0.25, 0.5, 1.0, 2.0):
        r = analyse(a2, b2, Pm, hbar, 17, "C"); o, e = r["odd"], r["even"]
        P(f"hbar={hbar:4.2f}  split={o['E0']-e['E0']:+.4f} gap_odd={o['gap']:.4f}  w(J=1/2)={o['wt'].get(0.5,0):.4f}  w(3/2)={o['wt'].get(1.5,0):.4f}")
    open(os.path.join(D, "rotor_spectrum_results.txt"), "w").write("\n".join(out) + "\n")

def ground_q(a, b, Pm, hbar, J2max=13):
    """conserved q = (m - k) of the lowest levels per sector (m, k = space-fixed, body-fixed projections)."""
    J2list = sorted(list(range(1, J2max + 1, 2)) + list(range(0, J2max + 1, 2)))
    B, H0, V = RS.spectrum(a, b, Pm, hbar, J2list, J2max + 6)
    o = []
    for par in ("odd", "even"):
        w, U, Bs = RS.solve(B, H0, V, par)
        q = np.array([(x[1] - x[2]) / 2 for x in Bs])
        qs = [float(np.round((np.abs(U[:, i]) ** 2 * q).sum(), 3)) for i in range(4)]
        o.append((par, [round(float(x), 4) for x in w[:4]], qs))
    return o
