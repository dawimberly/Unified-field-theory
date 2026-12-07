#!/usr/bin/env python3
"""PHY-111 analysis: mode identification (extra generators), ratio / resonance tests with a random-spectrum look-elsewhere baseline."""
import os, sys, math, json, itertools, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
H = S.H; L = []
def P(s): print(s); L.append(s)
rows = json.load(open("/workspace/uft-work/runs/modes/modes.json")); Z = np.load("/workspace/uft-work/runs/modes/modes.npz")
lat = S.lattice("A"); n0 = np.load(os.path.join(S.OUT, "base_A_k0.5.npy")); h = lat.h; N = lat.N; free = ~lat.mask
ref = np.zeros_like(n0); ref[0] = 1.0; zz = np.zeros_like(n0); zz[2] = 1.0; ref = np.where((np.abs(n0[2]) < 0.9)[None], zz, ref)
e1 = np.cross(n0, ref, axis=0); e1 /= np.linalg.norm(e1, axis=0); e2 = np.cross(n0, e1, axis=0)
dn = [(np.roll(n0, -1, a + 1) - np.roll(n0, 1, a + 1)) / (2 * h) for a in range(3)]; S2 = sum((a * a).sum(0) for a in dn)
def Mv(v):
    o = (1 + S2) * v
    for a in dn: o -= (v * a).sum(0) * a
    return o
nf = int(free.sum())
def to_field(c):
    c = c.reshape(nf, 2); f = np.zeros_like(n0)
    for i, ei in enumerate((e1, e2)):
        a = np.zeros(n0.shape[1:]); a[free] = c[:, i]; f += a * ei
    return f
x = (np.arange(N) - (N - 1) / 2) * h; X, Y, Zc = np.meshgrid(x, x, x, indexing="ij"); C = [X, Y, Zc]
def iso(ax): e = np.zeros((3, 1, 1, 1)); e[ax] = 1; return np.cross(np.broadcast_to(e, n0.shape), n0, axis=0)
def spat(ax):  # -(r x grad)_ax n
    i, j = [(1, 2), (2, 0), (0, 1)][ax]; return -(C[i] * dn[j] - C[j] * dn[i])
G = {"Tx": dn[0], "Ty": dn[1], "Tz": dn[2], "isoX": iso(0), "isoY": iso(1), "isoZ(rotor)": iso(2), "Lx": spat(0), "Ly": spat(1), "Lz": spat(2),
     "Lz+isoZ": spat(2) + iso(2), "Lz-isoZ": spat(2) - iso(2), "Lx+isoX": spat(0) + iso(0), "Ly+isoY": spat(1) + iso(1),
     "breathing r.grad": sum(C[a] * dn[a] for a in range(3))}
G = {k: H.tang(v, n0) for k, v in G.items()}
for v in G.values(): v[:, lat.mask] = 0
def Bip(a, b): return float((a * (2 * Mv(b))).sum())
GAP = math.sqrt(1 - 0.25) / 2
P("PHY-111 knot small-oscillation spectrum (PRELIMINARY), kappa=0.5, M=1, grid A 51^3 h=0.2 (box ±5, fixed boundary), full kinetic term.")
P(f"Magnon gap omega_g = sqrt(M-kappa^2)/2 = {GAP:.4f} (DERIVED, vacuum dispersion minimum).")
P("k  omega     B-normalised overlaps^2 >= 0.05 with symmetry generators        frac(r<3)  frac(r>4)  part.ratio")
for r in rows:
    f = to_field(Z["X"][:, r["k"]]); nn = Bip(f, f)
    ov = {g: Bip(f, v) ** 2 / (nn * Bip(v, v)) for g, v in G.items()}
    s = ", ".join(f"{g} {o:.2f}" for g, o in sorted(ov.items(), key=lambda q: -q[1]) if o >= 0.05) or "none"
    r["ov"] = s
    P(f"{r['k']:2d} {r['omega']:.4f} {'BOUND' if r['omega'] < GAP else 'above gap'}  [{s}]  {r['frac_r_lt_3']:.2f} {r['frac_r_gt_4']:.2f} {r['part_ratio']:.3f}")
# distinct frequencies (merge degenerate pairs), drop pseudo-zero translation modes (omega<0.1)
om = []
for r in rows:
    if r["omega"] < 0.1: continue
    if om and abs(r["omega"] - om[-1]) < 1e-4: continue
    om.append(r["omega"])
om = np.array(om); P(f"\nDistinct internal frequencies (translations, omega<0.1, dropped; degenerate pairs merged): {np.round(om,4).tolist()}")
bound = om[om < GAP]; P(f"Below gap (genuinely bound): {np.round(bound,4).tolist()}; above-gap entries are box-quantised continuum / resonances (grid- and box-dependent).")
PHI = (1 + 5 ** 0.5) / 2
targets = {"2": 2, "3": 3, "4": 4, "3/2": 1.5, "4/3": 4 / 3, "5/3": 5 / 3, "5/4": 1.25, "7/4": 1.75, "5/2": 2.5, "7/3": 7 / 3, "phi": PHI, "phi^2": PHI ** 2}
TOL = 0.01
def matches(f, tol=TOL):
    out = []
    for i, j in itertools.combinations(range(len(f)), 2):
        q = f[j] / f[i]
        for nm, t in targets.items():
            if abs(q / t - 1) < tol: out.append((i, j, nm, q))
    return out
def resonances(f, tol=0.02):
    out = []
    for i in range(len(f)):
        for j in range(len(f)):
            if i != j and abs(2 * f[i] / f[j] - 1) < tol: out.append(("2w", i, j))
    for i, j in itertools.combinations_with_replacement(range(len(f)), 2):
        for k in range(len(f)):
            if k not in (i, j) and abs((f[i] + f[j]) / f[k] - 1) < tol: out.append(("sum", i, j, k))
    return out
def baseline(nmodes, lo, hi, fn, trials=20000, seed=1):
    rng = np.random.default_rng(seed); return np.array([len(fn(np.sort(rng.uniform(lo, hi, nmodes)))) for _ in range(trials)])
for label, f in (("all distinct (11)", om), ("bound + first two resonances (omega<0.75)", om[om < 0.75])):
    m = matches(f); P(f"\n[{label}] ratio matches within {TOL*100:.0f}% of {{integers 2-4, p/q with q<=4, phi, phi^2}}: {len(m)}")
    for i, j, nm, q in m: P(f"   w{j}/w{i} = {f[j]:.4f}/{f[i]:.4f} = {q:.4f} ~ {nm}")
    b = baseline(len(f), f.min(), f.max(), matches); P(f"   random baseline (uniform spectra, same count & range, 20000 draws): mean {b.mean():.2f} matches, P(>= {len(m)}) = {(b >= len(m)).mean():.3f}")
    rs = resonances(f); P(f"   resonance conditions within 2% (2w_i~w_j, w_i+w_j~w_k): {len(rs)}")
    for r in rs: P("     " + (f"2*{f[r[1]]:.4f} = {2*f[r[1]]:.4f} ~ {f[r[2]]:.4f}" if r[0] == "2w" else f"{f[r[1]]:.4f}+{f[r[2]]:.4f} = {f[r[1]]+f[r[2]]:.4f} ~ {f[r[3]]:.4f}"))
    b = baseline(len(f), f.min(), f.max(), resonances, trials=5000); P(f"   random baseline: mean {b.mean():.2f}, P(>= {len(rs)}) = {(b >= len(rs)).mean():.3f}")
wr = [r["omega"] for r in rows if "isoZ(rotor) 0.9" in r["ov"]][0]; w1 = bound[0]
P(f"\nRotor mode omega_r = {wr:.4f} (overlap with e3 x n > 0.9; PHY-105 rigid estimate ~0.36).")
P(f"omega_r / omega_doublet = {wr/w1:.4f} (2:1 within {abs(wr/w1/2-1)*100:.1f}%); i.e. 2 x omega_doublet = {2*w1:.4f} vs omega_r = {wr:.4f}.")
rng = np.random.default_rng(2); d = rng.uniform(0.1, GAP, (200000, 2)); d.sort(1); qq = d[:, 1] / d[:, 0]
best = min(abs(wr / w1 / t - 1) for t in targets.values())
pr = np.mean([min(abs(q / t - 1) for t in targets.values()) <= best for q in qq[:20000]])
P(f"   look-elsewhere: two random bound frequencies in [0.1, gap]: P(ratio within {best*100:.1f}% of some target) = {pr:.3f}")
P(f"2 omega_r = {2*wr:.4f} > gap {GAP:.4f}: the rotor's second harmonic lies IN the magnon continuum (radiates), cf. PHY-109 2nd-harmonic flux; nearest listed mode {om[np.argmin(abs(om-2*wr))]:.4f} (box-dependent).")
P(f"2 omega_doublet = {2*w1:.4f} < gap: the doublet's 2nd harmonic is below the gap and lands {abs(2*w1/wr-1)*100:.1f}% from the rotor (possible parametric/2:1 internal resonance, symmetry permitting).")
P(f"Drive check: the PHY-87/109 drive frame rate Omega crosses omega_doublet={w1:.3f}, omega_r={wr:.3f}, gap={GAP:.3f} during the 0->0.8 ramp.")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "knot_mode_spectrum_results.txt"), "w").write("\n".join(L) + "\n")
