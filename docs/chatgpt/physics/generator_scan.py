#!/usr/bin/env python3
"""PHY-102: is the 12-17% diagonal-symmetry residual a convention bug in L_z + λ I_z?
Post-processing only, on saved relaxed minimisers (and the unrelaxed A_{1,1} ansatz as a control).

Generators (right-hand, same as PHY-93/100):
  (L_z n)_a = (y ∂_x - x ∂_y) n_a     # n'(x) = n(R_z(-α) x), active spatial rotation about z
  (I_z n)_a = (ê₃ × n)_a               # n' = R_z(β) n, isospin about the vacuum axis e₃
  G(λ) = L_z + λ I_z
For the A_{1,1} ansatz (Sutcliffe 0705.1468; Q = m n with (m,n)=(1,1)), a spatial rotation by α
is cancelled by an isospin rotation by +α, so G(λ)n = 0 at λ = +1 (CITED KS hep-th/0503067 plus
the ansatz phase: W ~ (x+iy) times a z-even profile).  λ is scanned in [-2, 2].

Norm (amplitude, not squared), volume-weighted L2:
  ||F|| = sqrt( Σ_{a,x} F_a(x)^2 ΔV )
Residual (primary):  r(λ) = ||G(λ)n|| / (||L_z n|| + ||I_z n||)
Also report r_L(λ) = ||G(λ)n|| / ||L_z n||  (PHY-93's 17% figure used this, at λ = +1).
λ_min is the exact minimiser of ||G||^2, λ = -<L,I>/<I,I>, refined on a fine λ grid.
"""
import os, sys, math, json
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
sys.path.insert(0, D)
import hopfion_unlocking_3d as H
RUNS = "/workspace/uft-work/runs"
GR = {"A": (51, 0.20), "B": (63, 0.16), "C": (77, 0.13)}
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def diffs(n, h, mode="roll"):
    """Central differences. mode='roll' is the PHY-93/100 periodic wrap (inconsistent with Dirichlet).
    mode='edge' uses first-order one-sided differences at the faces."""
    if mode == "roll":
        d = lambda f, ax: (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * h)
        return [np.stack([d(n[c], ax) for c in range(3)]) for ax in range(3)]
    dn = []
    for ax in range(3):
        sl_p = [slice(None)] * 4; sl_m = [slice(None)] * 4
        sl_p[ax + 1] = slice(2, None); sl_m[ax + 1] = slice(None, -2)
        interior = (n[(slice(None),) + tuple(sl_p[1:])] - n[(slice(None),) + tuple(sl_m[1:])]) / (2 * h)
        outd = np.empty_like(n)
        sl_i = [slice(None)] * 4; sl_i[ax + 1] = slice(1, -1)
        outd[(slice(None),) + tuple(sl_i[1:])] = interior
        # one-sided at the two faces
        sl0 = [slice(None)] * 4; sl1 = [slice(None)] * 4
        sl0[ax + 1] = 0; sl1[ax + 1] = 1
        outd[(slice(None),) + tuple(sl0[1:])] = (n[(slice(None),) + tuple(sl1[1:])] - n[(slice(None),) + tuple(sl0[1:])]) / h
        slN = [slice(None)] * 4; slNm = [slice(None)] * 4
        slN[ax + 1] = -1; slNm[ax + 1] = -2
        outd[(slice(None),) + tuple(slN[1:])] = (n[(slice(None),) + tuple(slN[1:])] - n[(slice(None),) + tuple(slNm[1:])]) / h
        dn.append(outd)
    return dn

def generators(n, h, mode="roll"):
    N = n.shape[1]
    x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    dn = diffs(n, h, mode)
    L = Y * dn[0] - X * dn[1]                         # L_z
    I = np.stack([-n[1], n[0], np.zeros_like(n[0])])  # I_z = e3 x n
    I1 = np.stack([np.zeros_like(n[0]), -n[2], n[1]]) # e1 x n, sanity
    I2 = np.stack([n[2], np.zeros_like(n[0]), -n[0]])
    rho = np.sqrt(X ** 2 + Y ** 2); r = np.sqrt(X ** 2 + Y ** 2 + Z ** 2)
    return L, I, I1, I2, X, Y, Z, rho, r, h ** 3

def nrm(F, dv, mask=None):
    if mask is None:
        return float(np.sqrt((F ** 2).sum() * dv))
    return float(np.sqrt(((F ** 2).sum(0)[mask]).sum() * dv))

def lam_min(L, I, dv, mask=None):
    if mask is None:
        num = (L * I).sum(); den = (I * I).sum()
    else:
        num = (L * I).sum(0)[mask].sum(); den = (I * I).sum(0)[mask].sum()
    return float(-num / den) if abs(den) > 0 else float("nan")

def resid(L, I, lam, dv, mask=None, how="sum"):
    G = L + lam * I
    nL, nI, nG = nrm(L, dv, mask), nrm(I, dv, mask), nrm(G, dv, mask)
    den = (nL + nI) if how == "sum" else nL
    return nG / den if den > 0 else float("nan"), nG, nL, nI

def radial_bins(G, r, dv, edges=(0.3, 0.8, 1.5, 2.5, 3.5, 4.5, 99)):
    g2 = (G ** 2).sum(0)
    parts = []; prev = 0.0
    for e in edges:
        m = (r >= prev) & (r < e)
        parts.append((prev, e, float(np.sqrt((g2[m]).sum() * dv))))
        prev = e
    return parts

def analyse(n, h, label, mode="roll"):
    L, I, I1, I2, X, Y, Z, rho, r, dv = generators(n, h, mode)
    boxes = {
        "full": None,
        "interior |x,y,z|<0.8 Lmax": (np.abs(X) < 0.8 * np.abs(X).max()) & (np.abs(Y) < 0.8 * np.abs(Y).max()) & (np.abs(Z) < 0.8 * np.abs(Z).max()),
        "off-axis rho>2h": rho > 2 * h,
        "interior and off-axis": (np.abs(X) < 0.8 * np.abs(X).max()) & (np.abs(Y) < 0.8 * np.abs(Y).max()) & (np.abs(Z) < 0.8 * np.abs(Z).max()) & (rho > 2 * h),
    }
    rows = {}
    for bname, mask in boxes.items():
        lm = lam_min(L, I, dv, mask)
        # refine on a small grid around lm (and report r at ±1, 0, 2 as well)
        lams = np.unique(np.concatenate([
            np.linspace(-2, 2, 81),
            np.linspace(lm - 0.15, lm + 0.15, 61) if lm == lm else [],
        ]))
        rs = np.array([resid(L, I, lam, dv, mask)[0] for lam in lams])
        i = int(np.nanargmin(rs)); lam_g, r_g = float(lams[i]), float(rs[i])
        r1, _, nL, nI = resid(L, I, 1.0, dv, mask)
        rm1 = resid(L, I, -1.0, dv, mask)[0]
        rL1 = resid(L, I, 1.0, dv, mask, how="L")[0]
        rLg = resid(L, I, lam_g, dv, mask, how="L")[0]
        rows[bname] = dict(lam=lam_g, r=r_g, r1=r1, rm1=rm1, rL1=rL1, rLg=rLg, nL=nL, nI=nI, nI_over_nL=nI / nL if nL else float("nan"))
    # sanity: I about x, y should not cancel L_z
    lx = lam_min(L, I1, dv); ly = lam_min(L, I2, dv)
    rx = resid(L, I1, lx, dv)[0]; ry = resid(L, I2, ly, dv)[0]
    Gbest = L + rows["full"]["lam"] * I
    G1 = L + I
    bins = radial_bins(G1, r, dv)
    # cylindrical: residual near the axis vs the core ring (rho ~ 1.1)
    axis = nrm(G1, dv, rho < 2 * h); core = nrm(G1, dv, (rho > 0.6) & (rho < 1.8)); far = nrm(G1, dv, rho > 3.0)
    return rows, (lx, rx, ly, ry), bins, dict(axis=axis, core=core, far=far, nG1=nrm(G1, dv)), L, I, r, rho, dv

if __name__ == '__main__':
    P("PHY-102 generator scan (PRELIMINARY). r(λ)=||L_z+λ I_z||/(||L_z||+||I_z||), amplitude L2.")
    P("Convention: L_z n=(y d_x-x d_y)n, I_z n=e3×n.  Expected λ=+1 for A_{1,1}.")

    cases = []
    # unrelaxed ansatz control on each grid
    for g in ("A", "B", "C"):
        N, h = GR[g]
        n = H.normalize(H.hopfion_ansatz(N, h), type("L", (), {"N": N, "h": h, "mask": np.zeros((N,)*3, bool)})())
        # hopfion_unlocking normalize needs lat.mask; simpler manual normalize:
        n = H.hopfion_ansatz(N, h)
        n = n / np.maximum(np.sqrt((n ** 2).sum(0, keepdims=True)), 1e-15)
        cases.append((f"ansatz A11, grid {g}, h={h}", n, h))
    # saved minimisers
    for kap in (0.0, 0.5, 0.25, 0.75):
        for g in ("A", "B", "C"):
            p = f"{RUNS}/base_{g}_k{kap}.npy"
            if not os.path.exists(p):
                continue
            n = np.load(p)
            N, h = GR[g]
            cases.append((f"relaxed κ={kap}, grid {g}, h={h}", n, h))

    summary = []
    for lab, n, h in cases:
        P(f"\n== {lab}  (Q estimate later; N={n.shape[1]})")
        for mode in ("roll", "edge"):
            rows, (lx, rx, ly, ry), bins, loc, L, I, r, rho, dv = analyse(n, h, lab, mode)
            fr = rows["full"]
            P(f"  diffs={mode}: λ_min={fr['lam']:+.4f}  r(λ_min)={fr['r']:.4f}  r(λ=+1)={fr['r1']:.4f}  r(λ=-1)={fr['rm1']:.4f}  r_L(λ=+1)={fr['rL1']:.4f}  r_L(λ_min)={fr['rLg']:.4f}  ||I||/||L||={fr['nI_over_nL']:.4f}")
            P(f"    interior 0.8-box: λ={rows['interior |x,y,z|<0.8 Lmax']['lam']:+.4f} r={rows['interior |x,y,z|<0.8 Lmax']['r']:.4f} r_L(+1)={rows['interior |x,y,z|<0.8 Lmax']['rL1']:.4f}")
            P(f"    off-axis ρ>2h:     λ={rows['off-axis rho>2h']['lam']:+.4f} r={rows['off-axis rho>2h']['r']:.4f} r_L(+1)={rows['off-axis rho>2h']['rL1']:.4f}")
            P(f"    both:              λ={rows['interior and off-axis']['lam']:+.4f} r={rows['interior and off-axis']['r']:.4f} r_L(+1)={rows['interior and off-axis']['rL1']:.4f}")
            if mode == "roll":
                P(f"    sanity I about x,y: λ_x={lx:+.3f} r={rx:.3f}; λ_y={ly:+.3f} r={ry:.3f} (should not cancel)")
                P(f"    ||(L+I)n|| radial bins (r lo,hi,norm): " + ", ".join(f"[{a:.1f},{b:.1f})={c:.3f}" for a,b,c in bins))
                P(f"    ||(L+I)n|| by ρ: axis(<2h)={loc['axis']:.3f}, core-ring(0.6-1.8)={loc['core']:.3f}, far(>3)={loc['far']:.3f}, total={loc['nG1']:.3f}")
                summary.append(dict(lab=lab, mode=mode, **{("full_"+k): v for k, v in fr.items()}))

    # also report a few scanned r(λ) values for the main cases (relaxed κ=0.5 A/C, ansatz C)
    P("\n== r(λ) samples, diffs=roll, full box")
    for lab, n, h in cases:
        if not any(s in lab for s in ("relaxed κ=0.5, grid A", "relaxed κ=0.5, grid B", "relaxed κ=0.5, grid C", "ansatz A11, grid C", "relaxed κ=0.0, grid A")):
            continue
        L, I, *_rest, dv = generators(n, h, "roll")[:4] + (generators(n, h, "roll")[-1],)
        L, I, I1, I2, X, Y, Z, rho, r, dv = generators(n, h, "roll")
        lams = [-2, -1, -0.5, 0, 0.5, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.5, 2.0]
        parts = [f"λ={lam:+.2f}:{resid(L,I,lam,dv)[0]:.4f}" for lam in lams]
        P(f"  {lab}: " + " ".join(parts))

    open(os.path.join(D, "generator_scan_results.txt"), "w").write("\n".join(out) + "\n")
