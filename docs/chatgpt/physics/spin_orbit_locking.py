#!/usr/bin/env python3
"""PHY-87: spin-orbit-type (Dzyaloshinskii-Moriya / Lifshitz) coupling as a locking mechanism for the
Q=1 Skyrme-Faddeev hopfion.  Continues PHY-83/84/85 (code reused from hopfion_unlocking_3d.py and
hopfion_internal_crystal.py on branch hyperfield-stages, commits c8d5dd7 / 3e28ab9).

Energy (unnormalised; reported energies multiplied by NORM = 1/(32 sqrt2 pi^2), CITED Sutcliffe 0705.1468):
   E = int [ d_i n.d_i n + 1/2 |d_i n x d_j n|^2 + kappa * n.(curl n) + M * (1 - n3)/2 ] d^3x,  n -> e3.
 * kappa n.(curl n) = kappa eps_ijk n_i d_j n_k : isotropic (bulk, Bloch-type) DMI, internal index i tied to
   spatial index j by eps (CITED form: Moriya 1960 via Wikipedia 'Dzyaloshinskii-Moriya interaction', fetched
   2026-12-06; Sutcliffe arXiv:1806.06458 uses DMI + Zeeman for magnetic hopfions, fetched 2026-12-06).
 * M (1-n3)/2 : Zeeman-like vacuum stabiliser (ASSUMED M = 1).  Needed: DERIVED linear spectrum about e3 is
   k^2 -/+ kappa k + M/4 (per transverse amplitude^2), so the uniform vacuum is stable iff kappa^2 < M
   (kappa_max = 1 for M = 1).  KAPPAS = 0.25, 0.5, 0.75 of kappa_max fixed BEFORE any run (not tuned).
Discretisation (DERIVED): central-difference curl; E_DMI = h^3 sum n.curl_c n, density gradient 2 kappa curl_c n.
Orientation coordinate (from PHY-85 phase_c): c = arg sum (n1 + i n2) e^{-i phi}.  Internal rotation about e3 by a
 shifts c by +a, spatial rotation about z by b shifts c by -b; the axial A_{1,1} hopfion is invariant under a = b.
 For kappa = 0, c is an exact zero mode; DMI breaks it (only the diagonal rotation survives).
Constrained relaxation: arrested heavy-ball flow in the G = 1 - l^2 Lap metric (as PHY-83/85) with the step
 G-orthogonally projected off grad c (Lagrange multiplier), plus an exact internal rotation to remove the O(dt^2)
 drift of c.  At convergence the multiplier mu = dE/dc (torque), recorded.
Stages: check | base <kappa> | scan <kappa> | ramp <kappa> <T> | report
Labels: DERIVED, ASSUMED, CITED, FITTED, UNVERIFIED.
"""
import sys, os, math, json, time, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
OUT = os.environ.get("SOL_OUT", "/workspace/uft-work/runs")
os.environ.setdefault("OUTDIR", OUT + "/h3d")
os.makedirs(OUT, exist_ok=True)
import hopfion_unlocking_3d as H

NORM = H.NORM
HERE = os.path.dirname(os.path.abspath(__file__))
GRIDS = {"A": (51, 0.20), "B": (63, 0.16), "C": (77, 0.13)}   # C as PHY-85 (box +-4.94)
DT = {"A": 0.02, "B": 0.0128, "C": 0.0085}
GRID = os.environ.get("GRID", "A")
MZ = 1.0                                   # ASSUMED Zeeman stabiliser
KAPPAS = [0.0, 0.25, 0.5, 0.75]            # ASSUMED fractions of DERIVED bound sqrt(M); 0 = control
SCAN_DEG = [0, 60, 120, 180, 240, 300]     # ASSUMED offsets from c0 (committed run reached 0, 60, 120 before being stopped)
TAG = os.environ.get("TAG", "cOnly")      # committed results: c-only constraint
PIN_AXIS = os.environ.get("PIN_AXIS", "0") == "1"   # pin knot axis to z (Tx=Ty=0) as well as c


def lattice(grid=GRID):
    N, h = GRIDS[grid]
    return H.Lattice(N, h, U0=0.0, w=1.0, ell2=0.25, xd=3.0)


def curl(n, h):
    d = lambda f, ax: (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * h)
    return np.stack([d(n[2], 1) - d(n[1], 2), d(n[0], 2) - d(n[2], 0), d(n[1], 0) - d(n[0], 1)])


class Model:
    def __init__(self, lat, kappa, M=MZ):
        self.lat, self.k, self.M = lat, kappa, M
        self.extra = np.full((lat.N,) * 3, M)
        N, h = lat.N, lat.h
        x = (np.arange(N) - (N - 1) / 2) * h
        X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
        self.X, self.Y, self.Z = X, Y, Z
        self.eph = np.exp(-1j * np.arctan2(Y, X))

    def eg(self, n):
        lat = self.lat
        E, E2n, E4n, Ep, _, g = lat.grad(n, 0.0, self.extra)
        dv = lat.h ** 3
        if self.k != 0:
            cu = curl(n, lat.h)
            ED = self.k * (n * cu).sum() * dv
            g = g + 2 * self.k * cu
        else:
            ED = 0.0
        return E + ED, dict(E2=E2n, E4=E4n, EZ=NORM * Ep, ED=NORM * ED), g

    def S(self, n):
        return ((n[0] + 1j * n[1]) * self.eph).sum()

    def cons_grads(self, n):
        """Gradients of the 3 orientation constraints: c, Tx = sum s x z, Ty = sum s y z (axis pinned to z)."""
        gT = []
        for X in (self.X, self.Y):
            g = np.zeros_like(n); g[2] = -0.5 * X * self.Z; gT.append(g)
        return [self.gradc(n)] + gT

    def T(self, n):
        s = 0.5 * (1 - n[2])
        return float((s * self.X * self.Z).sum()), float((s * self.Y * self.Z).sum())

    def c(self, n):
        return float(np.angle(self.S(n)))

    def gradc(self, n):
        w = self.eph / self.S(n)
        gc = np.zeros_like(n); gc[0] = w.imag; gc[1] = w.real
        return gc


def rot_int(n, a, lat):
    c, s = math.cos(a), math.sin(a)
    m = n.copy(); m[0] = c * n[0] - s * n[1]; m[1] = s * n[0] + c * n[1]
    return H.normalize(m, lat)


def wrap(x):
    return (x + math.pi) % (2 * math.pi) - math.pi


def relax(n, mod, cstar=None, tol=2e-5, maxit=30000, dt=None, log=0, torque=0.0):
    """cstar None: free relaxation. Otherwise c is held at cstar. torque: adds -torque*c to E (free runs)."""
    lat = mod.lat; dt = dt or DT[GRID]
    v = np.zeros_like(n); it = 0; res = np.inf; mu = None
    if cstar is not None:
        n = rot_int(n, wrap(cstar - mod.c(n)), lat)
    while it < maxit:
        E, parts, g = mod.eg(n)
        if torque:
            g = g - torque * mod.gradc(n) / lat.h ** 3
        gt = H.tang(g, n); gt[:, lat.mask] = 0
        u = H.tang(lat.Ginv(-gt), n); u[:, lat.mask] = 0
        if cstar is not None:
            Cs = [H.tang(q, n) for q in (mod.cons_grads(n) if PIN_AXIS else [mod.gradc(n)])]
            for q in Cs:
                q[:, lat.mask] = 0
            Ws = [H.tang(lat.Ginv(q), n) for q in Cs]
            for w in Ws:
                w[:, lat.mask] = 0
            Gm = np.array([[(a * b).sum() for b in Ws] for a in Cs])
            lamv = np.linalg.solve(Gm, np.array([(a * u).sum() for a in Cs]))
            for l, w in zip(lamv, Ws):
                u = u - l * w
            mus = np.linalg.solve(Gm, np.array([(a * lat.Ginv(gt)).sum() for a in Cs]))
            mu = float(NORM * lat.h ** 3 * mus[0] / 1.0)
            res = float(np.abs(u).max())
        else:
            res = float(np.abs(gt).max())
        if res < tol:
            break
        v = H.tang(v, n)
        if (v * u).sum() < 0:
            v[:] = 0
        if cstar is not None:
            lv = np.linalg.solve(Gm, np.array([(a * v).sum() for a in Cs]))
            for l, w in zip(lv, Ws):
                v = v - l * w
        v = 0.995 * v + dt * u
        n = H.normalize(n + dt * v, lat)
        if cstar is not None and it % 20 == 0:
            n = rot_int(n, wrap(cstar - mod.c(n)), lat)
        it += 1
        if log and it % log == 0:
            print(f"   it {it} E={NORM*E:.6f} res={res:.2e} c={math.degrees(mod.c(n)):.2f} mu={mu}", flush=True)
    E, parts, _ = mod.eg(n)
    return n, dict(it=it, res=res, E=NORM * E, mu=mu, **parts)


def axis_tilt(n, lat):
    N, h = lat.N, lat.h
    x = (np.arange(N) - (N - 1) / 2) * h
    X = np.stack(np.meshgrid(x, x, x, indexing="ij"))
    s = 0.5 * (1 - n[2])
    Mm = np.einsum("iabc,jabc,abc->ij", X, X, s) / s.sum()
    w, V = np.linalg.eigh(Mm)
    gaps = [abs(w[0] - w[1]) + abs(w[0] - w[2]), abs(w[2] - w[0]) + abs(w[2] - w[1])]
    ax = V[:, 0] if gaps[0] > gaps[1] else V[:, 2]
    return float(math.degrees(math.acos(min(1, abs(ax[2])))))


def size_R(n, lat):
    N, h = lat.N, lat.h
    x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    s = 0.5 * (1 - n[2])
    return float(math.sqrt(((X ** 2 + Y ** 2 + Z ** 2) * s).sum() / s.sum()))


def diag(n, mod):
    lat = mod.lat
    Tx, Ty = mod.T(n)
    return dict(Tx=Tx, Ty=Ty, Q=H.hopf_charge(n, lat.h), R=size_R(n, lat), tilt=axis_tilt(n, lat),
                min_n3=float(n[2].min()), c_deg=math.degrees(mod.c(n)), absS=float(abs(mod.S(n))))


def save(name, obj):
    json.dump(obj, open(os.path.join(OUT, name), "w"), indent=1)


def ld(name):
    return json.load(open(os.path.join(OUT, name)))


def stage_check():
    lat = H.Lattice(21, 0.3, U0=0.0, ell2=0.25)
    rng = np.random.default_rng(3)
    n = H.normalize(H.hopfion_ansatz(21, 0.3, L=2.0) + 0.05 * rng.normal(size=(3, 21, 21, 21)), lat)
    mod = Model(lat, 0.6)
    E0, _, g = mod.eg(n)
    dn = np.zeros_like(n); dn[:, 4:-4, 4:-4, 4:-4] = rng.normal(size=(3, 13, 13, 13)) * 1e-6
    E1, _, _ = mod.eg(n + dn)
    print("FD check total E (unnormalised): dE =", E1 - E0, " g.dn*h^3 =", (g * dn).sum() * lat.h ** 3)
    gc = mod.gradc(n); c0 = mod.c(n); print("FD check c: dc =", mod.c(n + dn) - c0, " gradc.dn =", (gc * dn).sum())
    m = rot_int(n, 0.3, lat); print("internal rotation 0.3 rad shifts c by", wrap(mod.c(m) - c0))
    # linear stability of the uniform vacuum: helix e3 + eps(cos kz, sin kz) energy density
    for k in (0.3, 0.5):
        print(f" bound check kappa={k}: min_q (q^2 - k q + M/4) = {MZ/4 - k*k/4:+.4f}")


def stage_base(kappa):
    lat = lattice(); mod = Model(lat, kappa)
    p = os.path.join(OUT, f"base_{GRID}_k{kappa}.npy")
    src = os.path.join(OUT, f"base_{GRID}_k0.0.npy")
    if kappa != 0 and os.path.exists(src):
        n = np.load(src)
    else:
        n = H.normalize(H.hopfion_ansatz(lat.N, lat.h), lat)
    t = time.time()
    n, info = relax(n, mod, None, log=1000, maxit=int(os.environ.get("BASE_MAXIT", "30000")))
    d = diag(n, mod); info.update(d); info["sec"] = time.time() - t
    np.save(p, n); save(f"base_{GRID}_k{kappa}.json", info); print(info, flush=True)


def stage_scan(kappa):
    lat = lattice(); mod = Model(lat, kappa)
    n0 = np.load(os.path.join(OUT, f"base_{GRID}_k{kappa}.npy"))
    b = ld(f"base_{GRID}_k{kappa}.json"); c0 = math.radians(b["c_deg"]); E0 = b["E"]
    rigid = []
    for a in range(0, 360, 15):
        m = rot_int(n0, math.radians(a), lat)
        E, parts, _ = mod.eg(m)
        rigid.append([a, NORM * E - E0, parts["ED"]])
    degs = SCAN_DEG
    out = dict(kappa=kappa, grid=GRID, c0_deg=b["c_deg"], E0=E0, rigid=rigid, relaxed=[])
    if os.environ.get("SCAN_ADD"):            # append extra offsets (same settings) to an existing scan
        degs = [int(x) for x in os.environ["SCAN_ADD"].split(",")]
        out = ld(f"scan{TAG}_{GRID}_k{kappa}.json")
    save(f"scan{TAG}_{GRID}_k{kappa}.json", out)
    n = n0.copy()
    for d in degs:
        t = time.time()
        cs = wrap(c0 + math.radians(d))
        n = rot_int(n, wrap(cs - mod.c(n)), lat)
        n, info = relax(n, mod, cs, maxit=int(os.environ.get("SCAN_MAXIT", "3000")), log=2000)
        dd = diag(n, mod)
        row = dict(offset=d, dE=info["E"] - E0, mu=info["mu"], res=info["res"], it=info["it"],
                   ED=info["ED"], sec=time.time() - t, **dd)
        out["relaxed"].append(row); out["relaxed"].sort(key=lambda r: r["offset"]); save(f"scan{TAG}_{GRID}_k{kappa}.json", out)
        np.save(os.path.join(OUT, f"scan{TAG}_{GRID}_k{kappa}_{d}.npy"), n)
        print(row, flush=True)


def stage_ramp(kappa, T, tauf=1.5):
    """Overdamped (G-metric gradient flow, as PHY-83) with a torque -tau(t) c, tau ramped 0 -> tauf*tau_c -> 0
    linearly over total time T.  tau reference = rigid threshold |E_DMI(c0)| (DERIVED, fixed before relaxation)."""
    lat = lattice(); mod = Model(lat, kappa)
    tauc = abs(ld(f"base_{GRID}_k{kappa}.json")["ED"])   # rigid max dE/dc = |E_DMI| (pure 1st harmonic, DERIVED)
    n = np.load(os.path.join(OUT, f"base_{GRID}_k{kappa}.npy"))
    dt = DT[GRID]; steps = int(T / dt); hist = []; cun = 0.0; cprev = mod.c(n)
    for s in range(steps + 1):
        t = s * dt
        tau = tauf * tauc * (2 * t / T if t < T / 2 else 2 * (T - t) / T)
        E, parts, g = mod.eg(n)
        g = g - (tau / NORM) * mod.gradc(n) / lat.h ** 3
        gt = H.tang(g, n); gt[:, lat.mask] = 0
        u = H.tang(lat.Ginv(-gt), n); u[:, lat.mask] = 0
        n = H.normalize(n + dt * u, lat)
        if s % 25 == 0:
            cnow = mod.c(n); cun += wrap(cnow - cprev); cprev = cnow
            hist.append([t, tau, math.degrees(cun), NORM * E, float(abs(mod.S(n)))])
        if s % 2000 == 0:
            print(f" t={t:.1f} tau/tauc={tau/tauc:.3f} c_unwrapped={math.degrees(cun):.1f}", flush=True)
            save(f"ramp_{GRID}_k{kappa}_T{T:g}.json", dict(kappa=kappa, T=T, tauc=tauc, tauf=tauf, hist=hist))
    Q = H.hopf_charge(n, lat.h)
    save(f"ramp_{GRID}_k{kappa}_T{T:g}.json", dict(kappa=kappa, T=T, tauc=tauc, tauf=tauf, hist=hist, Q_end=Q))
    print("Q_end", Q)


def stage_report():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    L = ["PHY-87 spin-orbit (isotropic DMI) locking -- results (generated by spin_orbit_locking.py report)",
         f"grid {GRID} {GRIDS[GRID]}, M={MZ} (ASSUMED), energies in Sutcliffe units (NORM), labels: see doc"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for f in sorted(glob.glob(os.path.join(OUT, "base_*_k*.json"))):
        b = ld(os.path.basename(f)); k = os.path.basename(f)[:-5]
        L.append(f"[{k}] free min: E={b['E']:.6f} E2={b['E2']:.5f} E4={b['E4']:.5f} ED={b['ED']:+.5f} EZ={b['EZ']:.5f} "
                 f"Q={b['Q']:.4f} R={b['R']:.4f} tilt={b['tilt']:.2f} c0={b['c_deg']:.2f}deg min n3={b['min_n3']:.4f} "
                 f"it={b['it']} res={b['res']:.1e}  virial (E4-E2-2ED-3EZ)/E={(b['E4']-b['E2']-2*b['ED']-3*b['EZ'])/b['E']:+.3f}")
    for f in sorted(glob.glob(os.path.join(OUT, "scan*_k*.json"))):
        o = ld(os.path.basename(f)); k = o["kappa"]
        r = np.array(o["rigid"])
        tg = os.path.basename(f).split("_")[0]
        L.append(f"[{tg} {o['grid']} kappa={k}] rigid internal rotation (deg: dE): " +
                 ", ".join(f"{a:.0f}:{e:+.3e}" for a, e, _ in r))
        ln = ax[0].plot(r[:, 0], r[:, 1], "-", label=f"rigid k={k}")[0]
        rel = o["relaxed"]
        if rel:
            d = [x["offset"] for x in rel]; e = [x["dE"] for x in rel]
            ax[0].plot(d, e, "o", color=ln.get_color(), ms=7, label=f"relaxed k={k}")
            ax[1].plot(d, [x["Q"] for x in rel], "o-", color=ln.get_color(), label=f"k={k}")
            for x in rel:
                L.append(f"   relaxed c0+{x['offset']:3d}: dE={x['dE']:+.4e} dE/dc(mu)={x['mu']:+.4e} Q={x['Q']:.4f} "
                         f"R={x['R']:.3f} tilt={x['tilt']:.2f} min_n3={x['min_n3']:.3f} c={x['c_deg']:.2f} "
                         f"|S|={x['absS']:.0f} it={x['it']} res={x['res']:.1e} rigid={np.interp(x['offset'], r[:,0], r[:,1]):+.4e}")
            emax = max(e); L.append(f"   relaxed barrier (max dE over scan) = {emax:+.4e}; rigid barrier = {r[:,1].max():+.4e}; "
                                    f"ratio relaxed/rigid = {emax / r[:,1].max() if r[:,1].max() > 0 else float('nan'):.3f}")
    ax[0].set_xlabel("phase c - c0 (deg)"); ax[0].set_ylabel("E - E(c0)  [Sutcliffe units]")
    ax[0].set_title("rigid (lines) vs relaxed (dots), grid " + GRID); ax[0].legend(fontsize=7)
    ax[1].set_xlabel("phase c - c0 (deg)"); ax[1].set_ylabel("Hopf charge Q"); ax[1].set_ylim(0.9, 1.05)
    ax[1].set_title("Q along the relaxed scan"); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "spin_orbit_locking_scan.png"), dpi=110)
    rf = sorted(glob.glob(os.path.join(OUT, "ramp_*.json")))
    if rf:
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for f in rf:
            o = ld(os.path.basename(f)); h = np.array(o["hist"]); T = o["T"]
            up = h[:, 0] <= T / 2
            ax[0].plot(h[:, 1] / o["tauc"], h[:, 2], label=f"k={o['kappa']} T={T:g}")
            ax[1].plot(h[:, 0] / T, h[:, 2], label=f"k={o['kappa']} T={T:g}")
            L.append(f"[ramp k={o['kappa']} T={T:g}] tau_c={o['tauc']:.4e} tau_max/tau_c={o['tauf']} Q_end={o.get('Q_end')} "
                     f"total phase turned={h[-1,2]:.1f}deg  min|S|/|S0|={h[:,4].min()/h[0,4]:.3f}")
            # first slip: c passes c0+180 on the up-ramp
            sl = np.where(h[:, 2] > 180)[0]
            if len(sl):
                i = sl[0]; L.append(f"   first time unwrapped c-c0 > 180deg (unreliable once |S| collapses) at t={h[i,0]:.1f} tau/tau_c={h[i,1]/o['tauc']:.4f} "
                                    f"(up-ramp={h[i,0] <= T/2})")
            tt = h[:, 0]; rate = np.abs(np.gradient(h[:, 2], tt)); Sr = h[:, 4] / h[0, 4]
            run = (rate > 60) | (Sr < 0.6)      # ASSUMED 'running/deformed' criterion
            iu = np.where(run & up)[0]; idn = np.where(run & ~up)[0]
            L.append(f"   running criterion (|dc/dt|>60deg/t or |S|<0.6|S0|): onset tau/tau_ref (up) = "
                     f"{h[iu[0],1]/o['tauc'] if len(iu) else float('nan'):.3f}, last running tau/tau_ref (down) = "
                     f"{h[idn[-1],1]/o['tauc'] if len(idn) else float('nan'):.3f}, final |S|/|S0| = {Sr[-1]:.3f}, final c mod 360 = {h[-1,2]%360:.1f}")
            for lev in (0.5, 0.25):
                iu = np.argmin(abs(h[up, 1] / o["tauc"] - lev)); idn = np.argmin(abs(h[~up, 1] / o["tauc"] - lev))
                cu = h[up][iu, 2]; cd = h[~up][idn, 2]
                L.append(f"   tau/tau_c={lev}: c up-ramp={cu:.1f}deg, c down-ramp={cd:.1f}deg (mod 360: {cu%360:.1f} / {cd%360:.1f})")
        ax[0].set_xlabel("torque / tau_c"); ax[0].set_ylabel("unwrapped c - c0 (deg)"); ax[0].legend(fontsize=7)
        ax[0].set_title("torque ramp up and down (overdamped)")
        ax[1].set_xlabel("t / T"); ax[1].set_ylabel("unwrapped c - c0 (deg)"); ax[1].legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(HERE, "spin_orbit_locking_ramp.png"), dpi=110)
    open(os.path.join(HERE, "spin_orbit_locking_results.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "check":
        stage_check()
    elif st == "base":
        stage_base(float(sys.argv[2]))
    elif st == "scan":
        stage_scan(float(sys.argv[2]))
    elif st == "report":
        stage_report()
    elif st == "ramp":
        stage_ramp(float(sys.argv[2]), float(sys.argv[3]))
