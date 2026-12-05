#!/usr/bin/env python3
"""PHY-80 (2026-12-05): iterated-dimension playground -- Python reference for the interactive Page.

Question (Dan): "does every dimension have dimensions?"  Play with iteration rules and watch the spectral
dimension d_s(s) = -2 dlnP/dlns (heat-kernel return probability P at diffusion time s) change with scale.

Two families of iteration rule, exactly as on the Page:
  STACK (Dan's "every point carries smaller spaces"): at level j = 1..n attach `copies` compact factors of one type
        (circle S^1, sphere S^2, Sierpinski gasket / carpet / sponge piece), size R_j = R_1 r^(j-1).
        Product space -> return probabilities multiply -> d_s ADDS:  d_s = D + sum_j copies * d_s^{layer}(s; R_j).
        EXACT (eigenvalue sums; fractal pieces from exact numerical spectra of their finite graphs).
  THIN  (sparse/holey rule that REMOVES dimension up close): at each of n levels, of the r^-D sub-blocks keep m
        (mass fraction q = m r^D per level) and the walk is slowed by time factor tau per level (c = tau r^2).
        MODEL (ASSUMED smooth mean-field form, not an exact geometry):
          P(s) ∝ ∫ dk k^(D-1) rho(k) exp(-s F(k)),
          rho = Π_j (1+q x_j^2)/(1+x_j^2),  F = k^2 Π_j (1+c x_j^2)/(1+x_j^2),  x_j = k L r^(j-1).
        Deep inside the iterated range this gives the exact self-similar exponents d_f = ln m/ln(1/r),
        d_w = ln tau/ln(1/r), d_s = 2 d_f/d_w = 2 ln m / ln tau (DERIVED from the form; the fractal relation
        d_s = 2 d_f/d_w is CITED: Rammal-Toulouse / Alexander-Orbach via arXiv 1804.06549, 1706.03410).
CITED (all fetched 2026-12-05):
  gasket d_s = 2 ln(d_E+1)/ln(d_E+3) = 2 ln3/ln5 (d_E=2)            arXiv:1804.06549 (Tamegai-Watabe-Nikuni)
  carpet d_s = 1.80525 (Barlow-Bass-Sherwood, quoted), sponge d_w = 2.02026, carpet d_w = 2.09675,
         H = ln(b^d - m)/ln b                                         arXiv:1706.03410 (Van Siclen)
  CDT fit D_S(sigma) = 4.02 - 119/(54+sigma): 4.02 +- 0.1 large, 1.80 +- 0.25 at sigma->0   hep-th/0505113
  Horava: d_s = 1 + D/z at a Lifshitz point; z=3, D=3 -> 2 in the UV            arXiv:0902.3657
  dispersion relation -> spectral dimension                                   arXiv:1105.6098 (Sotiriou-Visser-Weinfurtner)
  log-periodic heat-kernel oscillations from fractal complex dimensions      arXiv:0903.3681 (Akkermans-Dunne-Teplyaev)
  PHY-78 Z^3 x C_N table (this repo, commit 699c021).
Usage: python3 iterated_dimension.py [--json OUTDIR]   (NumPy only; deterministic, no random numbers)
"""
import numpy as np, json, sys, os, math

LN = np.log
CITED = dict(gasket_ds=2 * math.log(3) / math.log(5), carpet_ds=1.80525, carpet_dw=2.09675, sponge_dw=2.02026,
             sponge_H=math.log(20) / math.log(3), carpet_H=math.log(8) / math.log(3),
             CDT_large=4.02, CDT_small=1.80, CDT_small_err=0.25)
CITED["sponge_ds_derived"] = 2 * CITED["sponge_H"] / CITED["sponge_dw"]


def ds_from_spectrum(lam, s, mult=None):
    """exact d_s(s) = 2 s <lambda>_s for P(s) = sum mult exp(-lambda s) (compact factor or graph)."""
    lam = np.asarray(lam, float)
    w = np.ones_like(lam) if mult is None else np.asarray(mult, float)
    out = np.empty(len(s))
    for i, si in enumerate(s):
        e = -lam * si
        e -= e.max()
        p = w * np.exp(e)
        out[i] = 2 * si * (p * lam).sum() / p.sum()
    return out


SMALL = 1e-4   # below s = SMALL R^2 use the exact small-s limit (error < 1e-6): S^1 -> 1, S^2 -> 2 - 2s/(3R^2)


def compact_ds(kind, R, s):
    """exact eigenvalue sum for s >= SMALL R^2; Weyl small-s expansion below (DERIVED, error < 1e-6)."""
    s = np.asarray(s, float); out = np.empty(len(s)); big = s >= SMALL * R * R
    if big.any():
        lam, mu = (circle_spec if kind == "circle" else sphere_spec)(R, s[big].min())
        out[big] = ds_from_spectrum(lam, s[big], mu)
    sm = ~big
    out[sm] = 1.0 if kind == "circle" else 2 - 2 * s[sm] / (3 * R * R)
    return out


def circle_spec(R, smin):
    nmax = int(math.ceil(R * math.sqrt(60 / smin))) + 2
    n = np.arange(-nmax, nmax + 1)
    return n ** 2 / R ** 2, None


def sphere_spec(R, smin):
    lmax = int(math.ceil(R * math.sqrt(60 / smin))) + 2
    l = np.arange(0, lmax + 1)
    return l * (l + 1) / R ** 2, 2 * l + 1


# ---------- fractal graphs (exact finite pre-fractals) ----------
def laplacian_eigs(nv, edges):
    L = np.zeros((nv, nv))
    for a, b in edges:
        L[a, b] -= 1; L[b, a] -= 1; L[a, a] += 1; L[b, b] += 1
    ev = np.linalg.eigvalsh(L)
    ev[ev < 0] = 0.0
    return ev


def gasket_graph(n):
    tri = [(0, 0)]
    for k in range(n):
        h = 2 ** k
        tri = tri + [(a + h, b) for a, b in tri] + [(a, b + h) for a, b in tri]
    idx, edges = {}, set()
    def vid(p):
        if p not in idx: idx[p] = len(idx)
        return idx[p]
    for a, b in tri:
        v = [vid((a, b)), vid((a + 1, b)), vid((a, b + 1))]
        for i in range(3):
            for j in range(i + 1, 3):
                edges.add((min(v[i], v[j]), max(v[i], v[j])))
    return len(idx), sorted(edges), 2 ** n


def menger_graph(n, d):
    side = 3 ** n
    coords = np.array(np.meshgrid(*[np.arange(side)] * d, indexing="ij")).reshape(d, -1).T
    keep = np.ones(len(coords), bool)
    for k in range(n):
        dig = (coords // 3 ** k) % 3
        keep &= (dig == 1).sum(1) < 2   # carpet: not both 1; sponge: fewer than two 1s
    cells = coords[keep]
    idx = {tuple(c): i for i, c in enumerate(cells)}
    edges = []
    for i, c in enumerate(cells):
        for ax in range(d):
            nb = c.copy(); nb[ax] += 1
            j = idx.get(tuple(nb))
            if j is not None: edges.append((i, j))
    return len(cells), edges, side


def window_stats(logs, ds, lo, hi):
    m = (logs >= lo) & (logs <= hi)
    return float(ds[m].mean()), float(ds[m].max() - ds[m].min())


# ---------- THIN model ----------
def thin_ds(s, D, n, r, m, tau, L=1.0, nu=6000):
    q, c = m * r ** D, tau * r ** 2
    ell = L * r ** np.arange(n)
    smin, smax = s.min(), s.max()
    # k range: from well below 1/sqrt(smax) to where s_min F >> 1 (F grows at most like k^2 c^n)
    umin = -0.5 * math.log(smax) - 12
    umax = -0.5 * math.log(smin) + 12 + (0 if n == 0 else 0)
    u = np.linspace(umin, umax, nu); k = np.exp(u)
    lrho = np.zeros_like(u); lF = 2 * u
    for l in ell:
        x2 = (k * l) ** 2
        lrho += np.log1p(q * x2) - np.log1p(x2)
        lF += np.log1p(c * x2) - np.log1p(x2)
    F = np.exp(lF)
    out = np.empty(len(s))
    for i, si in enumerate(s):
        e = D * u + lrho - si * F
        e -= e.max(); w = np.exp(e)
        out[i] = 2 * si * (w * F).sum() / w.sum()
    return out


def main():
    outdir = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None
    R = {}
    print("PHY-80 iterated-dimension playground: validation + rule scan\n")

    # V1: plain R^d via the same k-integral with no levels -> d exactly
    s = np.logspace(-6, 6, 25)
    v1 = {D: float(np.abs(thin_ds(s, D, 0, 0.5, 1, 4) - D).max()) for D in (1, 2, 3, 4)}
    print("V1 plain R^d (k-integral, no iteration): max |d_s - d| =", v1)
    R["V1_plain_maxdev"] = v1

    # V2: PHY-78 KK table, lattice Z^3 x C_N (exact), and continuum R^3 x S^1
    q = np.linspace(0, 2 * np.pi, 4096, endpoint=False)
    zl = 2 - 2 * np.cos(q)
    S78 = np.array([1, 2, 4, 8, 16, 32, 64, 256.])
    phy78 = {16: [4.83, 4.37, 4.15, 4.05, 3.75, 3.16, 3.01, 3.00], 8: [4.83, 4.35, 3.87, 3.23, 3.03, 3.01, 3.01, 3.00]}
    v2 = {}
    for N in (16, 8):
        cl = 2 - 2 * np.cos(2 * np.pi * np.arange(N) / N)
        lat = 3 * ds_from_spectrum(zl, S78) + ds_from_spectrum(cl, S78)
        Rc = N / (2 * np.pi)
        lam, mu = circle_spec(Rc, 0.5)
        cont = 3 + ds_from_spectrum(lam, S78, mu)
        dev = float(np.abs(np.round(lat, 2) - np.array(phy78[N])).max())
        v2[N] = dict(lattice=np.round(lat, 3).tolist(), continuum=np.round(cont, 3).tolist(), phy78=phy78[N],
                     max_dev_vs_phy78_2dp=dev)
        print(f"V2 Z^3 x C_{N}: lattice {np.round(lat,2).tolist()}  PHY-78 {phy78[N]}  max dev {dev:.3f}")
        print(f"   continuum R^3 x S^1 (circumference {N}): {np.round(cont,2).tolist()}")
    R["V2_KK"] = v2

    # V3: exact fractal pieces (finite graphs)
    pieces = {}
    for name, (nv, edges, side), cited, dw_guess in [
            ("gasket", gasket_graph(7), CITED["gasket_ds"], math.log(5) / math.log(2)),
            ("carpet", menger_graph(4, 2), CITED["carpet_ds"], CITED["carpet_dw"]),
            ("sponge", menger_graph(3, 3), CITED["sponge_ds_derived"], CITED["sponge_dw"])]:
        ev = laplacian_eigs(nv, edges)
        lo, hi = -2.0, math.log10(side ** dw_guess) + 2.5
        logs = np.linspace(lo, hi, int(round((hi - lo) * 16)) + 1)
        ds = ds_from_spectrum(ev, 10 ** logs)
        # fractal window: from ~ 2 log-periods above one hop to ~1 decade below the whole-piece time
        tau_lvl = 3 ** dw_guess if name != "gasket" else 5.0
        wlo, whi = math.log10(tau_lvl ** 1.0), math.log10(side ** dw_guess) - 1.0
        mean, p2p = window_stats(logs, ds, wlo, whi)
        pieces[name] = dict(nv=nv, side=side, logs_lo=lo, logs_step=1 / 16, ds=np.round(ds, 4).tolist(),
                            window=[wlo, whi], window_mean=mean, window_p2p=p2p, cited=cited)
        print(f"V3 {name}: N={nv} side={side}  mean d_s on log10 s in [{wlo:.2f},{whi:.2f}] = {mean:.4f}"
              f"  (cited {cited:.5f}, diff {mean-cited:+.4f}); ripple peak-to-peak {p2p:.3f}")
    # level-ratio estimator (standard finite-size method): smallest nonzero eigenvalue lambda_1 shrinks by the time
    # factor per level, mass grows by m  ->  d_s(n) = 2 ln m / ln(lambda_1(n-1)/lambda_1(n))
    ratio = {}
    for name, builder, levels, mcount in (("gasket", lambda k: gasket_graph(k), range(2, 8), 3),
                                          ("carpet", lambda k: menger_graph(k, 2), range(1, 5), 8),
                                          ("sponge", lambda k: menger_graph(k, 3), range(1, 4), 20)):
        l1 = []
        for k in levels:
            nv, ed, side = builder(k); ev = laplacian_eigs(nv, ed); l1.append(float(np.sort(ev)[1]))
        est = [2 * math.log(mcount) / math.log(l1[i - 1] / l1[i]) for i in range(1, len(l1))]
        ratio[name] = dict(levels=list(levels), lambda1=l1, ds_estimates=est)
        print(f"   {name} level-ratio d_s estimates (levels {list(levels)[1:]}): {np.round(est,4).tolist()}")
    R["V3_level_ratio"] = ratio
    # gasket log-periodicity: detrend d_s(ln s) in the fractal window (quadratic) and fit one sinusoid; scan the period
    g = pieces["gasket"]; logs = g["logs_lo"] + np.arange(len(g["ds"])) * g["logs_step"]
    m = (logs > 0.5) & (logs < 3.6); X = logs[m] * math.log(10); Y = np.array(g["ds"])[m]
    Y = Y - np.polyval(np.polyfit(X, Y, 2), X); best = None
    for Pd in np.linspace(0.8, 3.0, 441):
        A = np.c_[np.sin(2 * np.pi * X / Pd), np.cos(2 * np.pi * X / Pd)]
        cc = np.linalg.lstsq(A, Y, rcond=None)[0]; res = float(((A @ cc - Y) ** 2).sum())
        if best is None or res < best[0]: best = (res, float(Pd), float(np.hypot(*cc)))
    print(f"   gasket ripple: best-fit period in ln s = {best[1]:.3f} (ln 5 = {math.log(5):.3f}), amplitude {best[2]:.3f}")
    pieces["gasket"]["ripple_period_ln_s"] = best[1]; pieces["gasket"]["ripple_amp"] = best[2]
    R["V3_pieces"] = {k: {kk: vv for kk, vv in v.items() if kk != "ds"} for k, v in pieces.items()}

    # V4: THIN model reproduces the self-similar exponents deep inside the iterated range
    v4 = {}
    for lab, (D, r, mm, tau) in {"gasket-like D=2 r=1/2 m=3 tau=5": (2, .5, 3, 5),
                                  "carpet-like D=2 r=1/3 m=8 tau=3^2.09675": (2, 1 / 3, 8, 3 ** CITED["carpet_dw"]),
                                  "sponge-like D=3 r=1/3 m=20 tau=3^2.02026": (3, 1 / 3, 20, 3 ** CITED["sponge_dw"]),
                                  "Lifshitz z=2 D=4 r=1/2 m=16 tau=16": (4, .5, 16, 16)}.items():
        n = 10
        logs = np.linspace(math.log10(tau ** -(n + 2)), 5, 400)
        d = thin_ds(10 ** logs, D, n, r, mm, tau)
        mean, p2p = window_stats(logs, d, math.log10(tau ** -(n - 2)), math.log10(tau ** -3))
        pred = 2 * math.log(mm) / math.log(tau)
        v4[lab] = dict(plateau_mean=mean, predicted=pred, ripple_p2p=p2p, large=float(d[-1]), small=float(d[0]))
        print(f"V4 THIN {lab}: plateau {mean:.4f} vs 2 ln m/ln tau = {pred:.4f}; ripple {p2p:.3f};"
              f" large-s {d[-1]:.3f}, below finest level {d[0]:.3f}")
    R["V4_thin"] = v4

    # SCAN A: STACK rules never lower d_s (theorem: d_s of a factor = 2 s <lambda>_s >= 0)
    worst, best = 1e9, -1e9
    s = np.logspace(-12, 4, 161)
    for typ in ("circle", "sphere", "gasket", "carpet", "sponge"):
        for copies in (1, 2, 3, 6):
            for r in (0.5, 1 / 3, 0.1):
                for n in (1, 4, 8):
                    tot = np.full(len(s), 4.0)
                    for j in range(n):
                        Rj = r ** j
                        if typ in ("circle", "sphere"):
                            tot += copies * compact_ds(typ, Rj, s)
                        else:
                            P = pieces[typ]; a = Rj / P["side"]
                            lg = np.log10(s / a ** 2)
                            grid = P["logs_lo"] + np.arange(len(P["ds"])) * P["logs_step"]
                            tot += copies * np.interp(lg, grid, P["ds"], left=0.0, right=0.0)
                    worst = min(worst, float((tot - 4).min())); best = max(best, float(tot.max()))
    print(f"\nSCAN A (STACK, D=4, 5 types x copies 1-6 x r x n): min(d_s - 4) = {worst:.2e}  (never below 4); max d_s = {best:.2f}")
    R["scanA_stack"] = dict(min_ds_minus_D=worst, max_ds=best)

    # SCAN B: THIN rules at D=4, n=8. Analytic plateau = 2 ln m / ln tau, so 4 -> 2 needs tau = m (DERIVED),
    # with b^2 <= m <= b^4 (holes can only remove mass; slowing only lengthens times).  Verify numerically on a grid
    # of (b, m, tau) including off-diagonal tau != m controls.
    n = 8; rows = []
    for b in (2, 3, 4, 5, 10):
        r = 1 / b
        for e in (2.0, 2.5, 3.0, 3.5, 4.0):
            mm = int(round(b ** e))
            for tau in sorted({mm, int(round(mm * 1.5)), max(b * b, int(round(mm / 1.5)))}):
                if tau < b * b: continue
                logs = np.linspace(math.log10(tau ** -(n + 2)), 5, 320)
                d = thin_ds(10 ** logs, 4, n, r, mm, tau)
                mean, p2p = window_stats(logs, d, math.log10(tau ** -(n - 2)), math.log10(tau ** -2))
                pred = 2 * math.log(mm) / math.log(tau)
                rows.append(dict(b=b, m=mm, tau=tau, d_f=round(math.log(mm) / math.log(b), 3),
                                 d_w=round(math.log(tau) / math.log(b), 3), predicted=round(pred, 4),
                                 plateau=round(mean, 4), ripple_p2p=round(p2p, 4), large=round(float(d[-1]), 4),
                                 is_4_to_2=bool(abs(mean - 2) <= 0.1 and d[-1] > 3.97)))
    hits = [x for x in rows if x["is_4_to_2"]]
    print(f"SCAN B (THIN, D=4, n=8): {len(hits)} of {len(rows)} tested rules give 4 -> 2 (plateau 2 +- 0.1):")
    for x in rows:
        print("   ", x)
    print("   max |plateau - predicted| =", max(abs(x["plateau"] - x["predicted"]) for x in rows))
    R["scanB_thin"] = rows

    # ripple amplitude vs shrink ratio for the exact 4->2 family tau = m
    rip = {}
    for b, mm in ((2, 16), (2, 8), (2, 4), (3, 81), (3, 27), (3, 9), (5, 25), (10, 100)):
        logs = np.linspace(math.log10(mm ** -(n + 2)), 5, 600)
        d = thin_ds(10 ** logs, 4, n, 1 / b, mm, mm)
        mean, p2p = window_stats(logs, d, math.log10(mm ** -(n - 2)), math.log10(mm ** -2))
        rip[f"b={b} m=tau={mm}"] = dict(plateau=round(mean, 4), ripple_p2p=round(p2p, 4))
    print("ripples on the 4->2 family (tau = m):", rip)
    R["ripples_tau_eq_m"] = rip

    # MIXED: 4->2 thin base + one KK circle at the finest thin level -> small scales go back up
    s = np.logspace(math.log10(16.0 ** -10), 3, 400)
    d = thin_ds(s, 4, 8, .5, 16, 16)
    d2 = d + compact_ds("circle", 0.5 ** 7, s)
    R["mixed"] = dict(thin_only_min=float(d.min()), with_circle_smallest=float(d2[0]))
    print(f"MIXED: thin 4->2 alone min {d.min():.3f}; plus a circle of radius 2^-7: smallest-scale d_s {d2[0]:.3f}")

    if outdir:
        os.makedirs(outdir, exist_ok=True)
        json.dump(R, open(os.path.join(outdir, "iterated_dimension_results.json"), "w"), indent=1)
        json.dump({k: dict(side=v["side"], lo=v["logs_lo"], step=v["logs_step"],
                        ds=[x for i, x in enumerate(v["ds"]) if i < 8 or max(v["ds"][i - 8:i + 1]) > 1e-4])
                   for k, v in pieces.items()},
                  open(os.path.join(outdir, "iterated_dimension_fractal_tables.json"), "w"))
    return R


if __name__ == "__main__":
    main()
