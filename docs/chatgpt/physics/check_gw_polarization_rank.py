#!/usr/bin/env python3
"""Response-matrix rank and conditioning for the six metric-theory GW polarizations.

Companion to docs/chatgpt/chronon-graviton-polarization-proposal.md.
NumPy only, fixed seed, runs in a few seconds.  Prints a summary and exits
non-zero if any assertion fails.

Conventions (CITED: Isi & Weinstein, arXiv:1710.03794, Eqs. (2)-(10)):
  e+ = wx wx - wy wy, ex = wx wy + wy wx, e^x = wx wz + wz wx,
  e^y = wy wz + wz wy, e^b = wx wx + wy wy, e^l = wz wz,
  differential-arm detector tensor D = (dx dx - dy dy)/2,
  response F_A = D_ab e^A_ab.
Single-arm (one-way / clock-referenced) readout is modelled as D = u u
(ASSUMED idealisation, long-wavelength limit).

Detector geometry: LALSuite detector constants (LAL_*_DETECTOR_* macros,
lalsuite dev docs "Detector Constants" page, fetched 2026-11-30), azimuth
measured clockwise from local North.  Cross-checked against Bilby
H1/L1/V1/K1.interferometer files (azimuth measured from East toward North).
"""
import sys
import numpy as np

RNG = np.random.default_rng(20261130)
NSKY = 20000
MODES = ["+", "x", "vx", "vy", "b", "l"]

# --- CITED: LAL detector constants (rad) ------------------------------------
LAL = {
    "H1": dict(lat=0.81079526383, lon=-2.08405676917, azx=5.65487724844,
               azy=4.08408092164, altx=-0.00061950000, alty=0.00001250000),
    "L1": dict(lat=0.53342313506, lon=-1.58430937078, azx=4.40317772346,
               azy=2.83238139666, altx=-0.00031210000, alty=-0.00061070000),
    "V1": dict(lat=0.76151183984, lon=0.18333805213, azx=0.33916285222,
               azy=5.05155183261, altx=0.0, alty=0.0),
    "K1": dict(lat=0.6355068497, lon=2.396441015, azx=1.054113,
               azy=-0.5166798, altx=0.0031414, alty=-0.0036270),
}
# --- CITED: Bilby detector files (deg; azimuth from East toward North) ------
BILBY = {
    "H1": dict(lat=46 + 27/60 + 18.528/3600, lon=-(119 + 24/60 + 27.5657/3600),
               azx=125.9994, azy=215.9994, altx=-6.195e-4, alty=1.25e-5),
    "L1": dict(lat=30 + 33/60 + 46.4196/3600, lon=-(90 + 46/60 + 27.2654/3600),
               azx=197.7165, azy=287.7165, altx=-3.121e-4, alty=-6.107e-4),
    "V1": dict(lat=43 + 37/60 + 53.0921/3600, lon=10 + 30/60 + 16.1878/3600,
               azx=70.5674, azy=160.5674, altx=0.0, alty=0.0),
    "K1": dict(lat=36 + 24/60 + 42.69722/3600, lon=137 + 18/60 + 21.44171/3600,
               azx=90 - 60.39623489157727, azy=90 + 29.60357629670688,
               altx=0.0031414, alty=-0.0036270),
}


def enu(lat, lon):
    e = np.array([-np.sin(lon), np.cos(lon), 0.0])
    n = np.array([-np.sin(lat)*np.cos(lon), -np.sin(lat)*np.sin(lon), np.cos(lat)])
    u = np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)])
    return e, n, u


def arm_lal(lat, lon, az, alt):   # az clockwise from North
    e, n, u = enu(lat, lon)
    return np.cos(alt)*(np.sin(az)*e + np.cos(az)*n) + np.sin(alt)*u


def arm_bilby(lat, lon, az, alt):  # az from East toward North (deg)
    e, n, u = enu(np.radians(lat), np.radians(lon))
    a = np.radians(az)
    return np.cos(alt)*(np.cos(a)*e + np.sin(a)*n) + np.sin(alt)*u


def dtensor(x, y):
    return 0.5*(np.outer(x, x) - np.outer(y, y))


def network(arm_fn, table):
    return {k: dtensor(arm_fn(v["lat"], v["lon"], v["azx"], v["altx"]),
                       arm_fn(v["lat"], v["lon"], v["azy"], v["alty"]))
            for k, v in table.items()}


def pol_tensors(omega, psi):
    """Six polarization tensors, shape (Nsky, 6, 3, 3), for propagation directions omega."""
    wz = omega/np.linalg.norm(omega, axis=1)[:, None]
    a = np.where((np.abs(wz[:, 2]) < 0.9)[:, None], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
    wx = np.cross(a, wz); wx /= np.linalg.norm(wx, axis=1)[:, None]
    wy = np.cross(wz, wx)
    c, s = np.cos(psi)[:, None], np.sin(psi)[:, None]
    wx, wy = c*wx + s*wy, -s*wx + c*wy
    o = lambda u, v: np.einsum("ni,nj->nij", u, v)
    return np.stack([o(wx, wx) - o(wy, wy), o(wx, wy) + o(wy, wx), o(wx, wz) + o(wz, wx),
                     o(wy, wz) + o(wz, wy), o(wx, wx) + o(wy, wy), o(wz, wz)], axis=1)


def response(Ds, omega, psi):
    """Response matrices F[n, I, A] = D_I : e_A(n)."""
    return np.einsum("dij,naij->nda", np.array(Ds), pol_tensors(omega, psi))


def sky():
    v = RNG.normal(size=(NSKY, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
    return v, RNG.uniform(0, np.pi, NSKY)


def rank(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol*max(s[0], 1e-300)).sum())


def batch_rank_cond(F, tol=1e-9):
    """Rank and condition number per sky point; cond = inf unless full column rank."""
    s = np.linalg.svd(F, compute_uv=False)
    r = (s > tol*s[:, :1]).sum(axis=1)
    full = r == F.shape[2]
    c = np.full(F.shape[0], np.inf)
    c[full] = s[full, 0]/s[full, -1]
    return r, c


def tensor_span_rank(Ds):
    return rank(np.array([D.ravel() for D in Ds]))


def summarize(Ds, label, cols_sets, dirs, psis):
    out = {"label": label, "n_readouts": len(Ds), "tensor_span_rank": tensor_span_rank(Ds)}
    F = response(Ds, dirs, psis)
    r, _ = batch_rank_cond(F)
    out["rank6_min"], out["rank6_max"] = int(r.min()), int(r.max())
    for name, cols in cols_sets.items():
        _, cs = batch_rank_cond(F[:, :, cols])
        fin = cs[np.isfinite(cs)]
        out[name] = dict(frac_resolvable=float(np.isfinite(cs).mean()),
                         cond_p10=float(np.percentile(fin, 10)) if fin.size else np.inf,
                         cond_median=float(np.median(fin)) if fin.size else np.inf,
                         cond_p90=float(np.percentile(fin, 90)) if fin.size else np.inf)
    return out


def main():
    fails = []
    def check(ok, msg):
        print(("PASS " if ok else "FAIL ") + msg)
        if not ok: fails.append(msg)

    # 1. Geometry cross-check (two independent published tables)
    netL, netB = network(arm_lal, LAL), network(arm_bilby, BILBY)
    dmax = max(np.abs(netL[k] - netB[k]).max() for k in netL)
    check(dmax < 1e-5, f"LAL vs Bilby detector tensors agree (max |dD| = {dmax:.1e})")
    for k, D in netL.items():
        check(abs(np.trace(D)) < 1e-12, f"{k} differential tensor traceless (tr = {np.trace(D):.1e})")
    nrm = {k: np.sqrt(np.tensordot(D, D)) for k, D in netL.items()}
    ov = np.tensordot(netL["H1"], netL["L1"])/(nrm["H1"]*nrm["L1"])
    print(f"INFO H1-L1 normalized tensor overlap D_H:D_L/(|D_H||D_L|) = {ov:+.4f}")

    dirs, psis = sky()
    # 2. Breathing/longitudinal degeneracy for ANY differential-arm detector
    F = response(list(netL.values()), dirs, psis)
    worst = np.abs(F[:, :, 4] + F[:, :, 5]).max()
    check(worst < 1e-12, f"F_b + F_l = tr(D) = 0 for every differential detector (max {worst:.1e})")

    T, TS, TV, TVS = [0, 1], [0, 1, 4], [0, 1, 2, 3], [0, 1, 2, 3, 4]
    sets = {"T(+,x)": T, "T+b": TS, "T+V": TV, "T+V+b": TVS}
    allsets = dict(sets, **{"all6": [0, 1, 2, 3, 4, 5]})
    results = []
    for lab, keys in [("HL", ["H1", "L1"]), ("HLV", ["H1", "L1", "V1"]),
                      ("HLVK", ["H1", "L1", "V1", "K1"])]:
        r = summarize([netL[k] for k in keys], lab, sets, dirs, psis); results.append(r)
    check(results[2]["rank6_max"] == 4 and results[2]["tensor_span_rank"] == 4,
          "HLVK: response rank 4 at every sky point; 5 interferometer-visible modes cannot be separated")
    check(results[0]["T+b"]["frac_resolvable"] == 0.0, "HL alone cannot separate tensor from breathing")

    # 3. Single site, coplanar arms: number of arms does not help
    zhat = np.array([0, 0, 1.0])
    ang = np.radians(np.arange(9)*20.0)
    plan = [np.array([np.cos(a), np.sin(a), 0.0]) for a in ang]
    pl_single = [np.outer(u, u) for u in plan]
    pl_diff = [dtensor(plan[i], plan[j]) for i in range(9) for j in range(i+1, 9)]
    tri = [dtensor(np.array([np.cos(a), np.sin(a), 0]), np.array([np.cos(a+np.pi/3), np.sin(a+np.pi/3), 0]))
           for a in (0, 2*np.pi/3, 4*np.pi/3)]
    r_pls = summarize(pl_single, "9 coplanar single arms", allsets, dirs, psis)
    r_pld = summarize(pl_diff, "36 coplanar L-pairs from 9 arms", sets, dirs, psis)
    r_tri = summarize(tri, "ET-like triangle (3 coplanar 60deg L)", sets, dirs, psis)
    results += [r_pls, r_pld, r_tri]
    check(r_pls["tensor_span_rank"] == 3 and r_pld["tensor_span_rank"] == 2 and r_tri["tensor_span_rank"] == 2,
          "coplanar arrays: single-arm span 3, differential span 2, ET-like triangle span 2")

    # 4. 'Tic-tac-toe' 3D arms: directions to the 3x3 grid points (i, j, 1)
    grid = [np.array([i, j, 1.0])/np.linalg.norm([i, j, 1.0]) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    ttt_single = [np.outer(u, u) for u in grid]
    ttt_diff = [dtensor(grid[i], grid[j]) for i in range(9) for j in range(i+1, 9)]
    r_ts = summarize(ttt_single, "tic-tac-toe 9 single arms (3D)", allsets, dirs, psis)
    r_td = summarize(ttt_diff, "tic-tac-toe 36 differential pairs (3D)", sets, dirs, psis)
    results += [r_ts, r_td]
    check(r_ts["tensor_span_rank"] == 6 and r_ts["rank6_min"] == 6,
          "tic-tac-toe single arms: full rank 6 at every sky point (b and l separated)")
    check(r_td["tensor_span_rank"] == 5 and r_td["rank6_max"] == 5,
          "tic-tac-toe differential pairs: rank 5 (traceless), b-l degeneracy persists")
    # exact algebra: monomials (x^2, y^2, 1, xy, x, y) independent on {-1,0,1}^2
    M = np.array([[i*i, j*j, 1, i*j, i, j] for i in (-1, 0, 1) for j in (-1, 0, 1)], float)
    check(np.linalg.matrix_rank(M) == 6, "3x3-grid monomial matrix has rank 6 (exact reason for full span)")

    # 5. Global 3x3 lat/lon grid of nine L-shaped sites (curvature supplies orientations)
    sites = []
    rg = np.random.default_rng(7)
    for la in (-50, 0, 50):
        for lo in (-120, 0, 120):
            az = rg.uniform(0, 2*np.pi)
            sites.append(dtensor(arm_lal(np.radians(la), np.radians(lo), az, 0),
                                 arm_lal(np.radians(la), np.radians(lo), az + np.pi/2, 0)))
    r_gs = summarize(sites, "nine L-shaped sites on a 3x3 lat/lon grid", sets, dirs, psis)
    results.append(r_gs)
    check(r_gs["tensor_span_rank"] == 5 and r_gs["T+V+b"]["frac_resolvable"] == 1.0,
          "nine global L sites: rank 5, all five interferometer-visible modes resolvable; b-l still degenerate")

    print()
    hdr = f"{'configuration':44s} {'span':>4s} {'rk6':>5s} | " + " | ".join(f"{n:>22s}" for n in list(allsets))
    print(hdr)
    for r in results:
        cells = []
        for n in allsets:
            if n in r:
                d = r[n]
                cells.append(f"{d['frac_resolvable']*100:5.1f}% med {d['cond_median']:9.3g}" if np.isfinite(d['cond_median']) else f"{0:5.1f}%       --   ")
            else:
                cells.append(f"{'n/a':>22s}")
        print(f"{r['label']:44s} {r['tensor_span_rank']:4d} {r['rank6_min']}-{r['rank6_max']} | " + " | ".join(cells))
    print("\n'span' = rank of the readout tensors in 6-dim symmetric-tensor space; 'rk6' = min-max rank of the"
          "\nN x 6 response matrix over sampled sky points; cells = % of sky where the mode subset is resolvable"
          "\n(full column rank) and the median condition number there.")
    print("\nsummary:", "FAIL" if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
