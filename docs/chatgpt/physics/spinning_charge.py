#!/usr/bin/env python3
"""PHY-93: does a spinning relaxed kappa=0.5 hopfion carry net emergent electric charge?  No tuning.
Emergent fields (code units, L0 = length, t0 = time; same identification I1 as em_anchor.py, ASSUMED):
  F_ij = n.(d_i n x d_j n), B_i = (1/2)eps_ijk F_jk, E_i = n.(d_t n x d_i n);  DERIVED identity: d_t B = -curl E  (Faraday), div B = 0.
Rigid motion generators (DERIVED): spatial rotation about z at rate w_s: d_t n = w_s (y d_x - x d_y) n ; isospin rotation about e3 at rate w_i: d_t n = w_i zhat x n.
Stationarity under the residual (diagonal) symmetry means d_t n = 0 for the combined rotation; we find the sign s that minimises |(y d_x - x d_y) n + s zhat x n|.
Charge: Q_e = int div E d^3x = (surface flux of E at large r); we report the ball integral Q(r) and the full-box value.
Leading electric multipole: d = int r rho = -int E d^3x (by parts).  Physical: B_phys = (hbar/q)(1/2)B_code/L0^2, E_phys = (hbar/q)(1/2)E_code/(L0 t0) (so that d_t B = -curl E holds); t0 = L0/c (ASSUMED)."""
import os, json, math
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = "/workspace/uft-work/runs"
GR = {"A": (51, 0.20), "B": (63, 0.16), "C": (77, 0.13)}
NORM = 1 / (32 * math.sqrt(2) * math.pi ** 2)
C = 299792458.0; HB = 1.054571817e-34; ALPHA = 7.2973525643e-3; QE = 1.602176634e-19; MU0 = 1.25663706127e-6; EPS0 = 1 / (MU0 * C ** 2)
MEC2_J = 8.1871057880e-14; LAMC = 3.8615926744e-13
out = ["PHY-93 spinning-knot emergent charge (spinning_charge.py). CODATA 2022 values as fetched 2026-12-06 (em_anchor_inputs_2026-12-06.txt).", ""]
res = {}
for gname, (N, h) in GR.items():
    n = np.load(f"{RUNS}/base_{gname}_k0.5.npy"); J = json.load(open(f"{RUNS}/base_{gname}_k0.5.json")); Enorm = J["E"]
    d = lambda f, ax: (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * h)
    dn = [np.stack([d(n[c], ax) for c in range(3)]) for ax in range(3)]
    x = (np.arange(N) - (N - 1) / 2) * h; X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); r = np.sqrt(X**2 + Y**2 + Z**2); dv = h ** 3
    cr = lambda a, b: np.stack([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])
    zh = np.zeros_like(n); zh[2] = 1.0
    Gi = cr(zh, n)                                                              # isospin generator zhat x n
    Gs = Y * dn[0] - X * dn[1]                                                   # spatial generator (y d_x - x d_y) n
    # residual symmetry: find s minimising |Gs + s Gi|^2
    s = -(Gs * Gi).sum() / (Gi * Gi).sum(); resid = np.sqrt(((Gs + s * Gi) ** 2).sum() * dv); norm_s = np.sqrt((Gs ** 2).sum() * dv); norm_i = np.sqrt((Gi ** 2).sum() * dv)
    sym = {sg: np.sqrt(((Gs + sg * Gi) ** 2).sum() * dv) for sg in (+1.0, -1.0)}
    def Efield(u): return np.stack([(n * cr(u, dn[i])).sum(0) for i in range(3)])
    def divv(V): return d(V[0], 0) + d(V[1], 1) + d(V[2], 2)
    out += [f"== grid {gname} (h={h}), E_norm={Enorm:.5f}",
            f"  generators: |spatial|={norm_s:.3f}, |isospin|={norm_i:.3f}; best combination Gs + s Gi with s={s:+.4f}, residual {resid:.3e} (relative {resid/norm_s:.2e}); residual at s=+1: {sym[1.0]:.3e}, s=-1: {sym[-1.0]:.3e}",
            f"  => s = +1 is the residual (diagonal) symmetry, but the knot is only approximately invariant: the relative generator residual {resid/norm_s:.2f} does not shrink with h (cause not resolved, UNVERIFIED: possible incomplete relaxation, res ~ 2.7e-3, or a real non-axisymmetric part)."]
    resg = {}
    for lab, G in (("isorotation alone (zhat x n; NOT a symmetry with DMI)", Gi), ("combined residual-symmetry rotation (Gs + Gi, s=+1)", Gs + Gi)):
        E_ = Efield(G); rho = divv(E_); Qtot = rho.sum() * dv
        Qb = {R_: rho[r < R_].sum() * dv for R_ in (2.0, 3.0, 3.5, 4.0, 4.5)}
        absr = abs(rho).sum() * dv; Emax = np.sqrt((E_ ** 2).sum(0)).max(); Eedge = np.sqrt((E_ ** 2).sum(0))[r > 4.5].max()
        lam = 1.0 / math.log(abs(Qb[3.0]) / abs(Qb[4.0])) if Qb[3.0] * Qb[4.0] > 0 and abs(Qb[3.0]) > abs(Qb[4.0]) else float("nan")
        Qext = Qb[4.0] * math.exp(-(10.0 - 4.0) / lam) if lam == lam else float("nan")
        dip = -E_.sum(axis=(1, 2, 3)) * dv
        M = np.array([[(X_ * E_[j]).sum() + (X2 * E_[i]).sum() for j, X_ in enumerate((X, Y, Z))] for i, X2 in enumerate((X, Y, Z))]) * dv   # M_ij = int (x_i E_j + x_j E_i) ... see below
        # int rho x_i x_j = -int (x_i E_j + x_j E_i): build explicitly
        Mq = np.zeros((3, 3)); Xs = (X, Y, Z)
        for i in range(3):
            for j in range(3): Mq[i, j] = -((Xs[i] * E_[j] + Xs[j] * E_[i]).sum()) * dv
        Qzz = 3 * Mq[2, 2] - np.trace(Mq)
        Isig = 2 * (G ** 2).sum() * dv; Isky = 2 * sum((cr(G, dn[i]) ** 2).sum() for i in range(3)) * dv
        out += [f"  [{lab}] per unit omega:",
                f"     int div E (whole periodic box, trivially 0) = {Qtot:.1e}; int|div E| = {absr:.3f}; max|E| = {Emax:.3f}, max|E| for r>4.5 = {Eedge:.3e}",
                f"     ball integral Q(r<R), R=2,3,3.5,4,4.5: " + ", ".join(f"{Qb[k]:+.4f}" for k in sorted(Qb)) + f"  -> tail e-fold length ~ {lam:.2f}; naive extrapolation to r=10 (UNVERIFIED): {Qext:.1e}",
                f"     electric dipole d = -int E = ({dip[0]:.1e}, {dip[1]:.1e}, {dip[2]:+.2e}) ;  quadrupole Q_zz = int (3z^2-r^2) rho = {Qzz:+.3f}  (trace-free; diag of int rho x_i x_j = {np.diag(Mq).round(3)})",
                f"     moment of inertia I = {Isig+Isky:.2f} (sigma {Isig:.2f} + quartic {Isky:.2f}) code units"]
        resg[lab] = dict(Qb4=Qb[4.0], dz=dip[2], Qzz=Qzz, I=Isig + Isky)
    k0, k1 = list(resg)
    res[gname] = dict(h=h, E=Enorm, s=s, iso=resg[k0], comb=resg[k1])
out += ["", "Convergence summary (per unit omega):"]
for key, nm in (("iso", "isorotation alone"), ("comb", "combined residual rotation")):
    out.append(f"  {nm}: Q(r<4) = " + ", ".join(f"{res[g][key]['Qb4']:+.3f}" for g in 'ABC') + "; dipole d_z = " + ", ".join(f"{res[g][key]['dz']:+.2e}" for g in 'ABC') + "; Q_zz = " + ", ".join(f"{res[g][key]['Qzz']:+.3f}" for g in 'ABC') + "; I = " + ", ".join(f"{res[g][key]['I']:.1f}" for g in 'ABC'))
out += ["", "Net charge: Q_e = int div E d^3x is the flux of E through a sphere at infinity.  E = n.(d_t n x d_i n) vanishes where n -> e3 (exponentially), so Q_e = 0 for ANY omega (DERIVED, Gauss).  The ball integrals above are the flux through r = R and fall with R (e-fold length ~0.78 L0 for isorotation, box limited to R<=4.5); they are not a net charge.",
        "What fixes omega (ASSUMED): spin J = I omega = hbar/2 with hbar_code = 1/g, from the moment of inertia I above (iso rotation I = 318-347 vs the committed collective rotor 71.2 of PHY-87: different definitions, UNVERIFIED).  Since Q_e = 0 for any omega, omega enters no equation and I do not convert to SI.",
        "Leading multipoles: dipole and quadrupole of the emergent charge density both fall to 0 with h (approx h^2) for either motion, so none is nonzero in the continuum within resolution; the combined rotation's whole E field shrinks with h (max|E| 0.277, 0.172, 0.113)."]
out += ["",
        "Equations vs unknowns: unknowns E0, L0, q (3); equations I4 (mass), I1+I2 (field energy) = 2.  Net charge Q_e = 0 for any omega (Gauss), so 'charge = e' is NOT an equation here (it would read 0 = e).  Electric dipole/quadrupole: no measured electron target (the EDM is only a bound, and the electron has no quadrupole by spin 1/2) -> no equation.",
        "=> 2 equations, 3 unknowns: alpha_q free; alpha does NOT emerge.  Nothing forced."]
open(os.path.join(D, "spinning_charge_results.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
