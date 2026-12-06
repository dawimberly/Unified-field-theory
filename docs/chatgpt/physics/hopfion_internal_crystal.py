#!/usr/bin/env python3
"""PHY-85: Q=1 hopfion with a CRYSTAL IN TARGET SPACE (the field's internal S^2), space kept smooth.

Question (Dan's idea, after PHY-84): if the crystal lives in the field's internal sphere instead of in
physical space, does the knot acquire discrete favoured orientations with barriers and stepwise,
hysteretic reorientation -- and do those barriers SURVIVE grid refinement (the PHY-84 failure)?

Base model (CITED Sutcliffe arXiv:0705.1468 eq. 2.1, fetched 2026-12-05; lattice code reused from
hopfion_unlocking_3d.py, PHY-83, grid A 51^3 h=0.2 gives E=1.2076 vs Sutcliffe 1.204):
   E = NORM * int [ d_i n.d_i n + 1/2 |d_i n x d_j n|^2 + lam * v(n) ] d^3x ,  n -> e3 at infinity.
Target-space crystal v(n) >= 0, v = 0 exactly on the favoured vertices (ASSUMED sign: vertices favoured,
vacuum e3 placed on a vertex):
  cubic/octahedral (CITED Wikipedia 'Magnetocrystalline anisotropy', fetched 2026-12-05: lowest cubic
     term K1(a^2b^2+b^2c^2+c^2a^2), K1>0 -> easy axes <100>):
        v_oct = 2*(n1^2 n2^2 + n2^2 n3^2 + n3^2 n1^2) = 1 - sum n_i^4  ; 6 minima (+-e_i), max 2/3 at <111>
  icosahedral (CITED Dunkl arXiv:1210.3010 sec 2.9 / arXiv:2302.10740: icosahedron vertices
     (0,+-tau,+-1) & cyclic perms, fundamental invariant degrees 2,6,10 -> lowest non-trivial invariant on
     S^2 is degree 6, unique mod |x|^2): v_ico = c0 - sum_{k=1..6} (a_k.n)^6 over the 6 vertex axes
     (rotated so one vertex = e3), c0 chosen so min v = 0; normalised so max v = 2/3 (same span as v_oct).
lam is a dimensionless ratio (potential coefficient / sigma-term coefficient in Skyrme length units^-2);
scanned on a fixed log grid, never tuned.
Derrick scaling (CITED Wikipedia "Derrick's theorem"; DERIVED here for this energy): n(x)->n(mu x) gives
  E2/mu + mu E4 + EV/mu^3, so a stationary soliton obeys  E4 = E2 + 3 EV  and E(mu) -> inf at both ends:
  in the CONTINUUM the potential can only shrink the knot, never collapse/unwind it.
Symmetry argument (DERIVED): v depends on n only, so the energy is invariant under the full spatial
  rotation group SO(3) for every lam. Spatial orientation of the knot therefore stays an exact zero mode;
  and for the axial A_{1,1} hopfion an internal rotation about the vacuum axis equals a spatial rotation
  about the knot axis. So a target-space crystal can NOT give barriers between knot orientations in the
  continuum; any barrier seen numerically must be a grid (cubic lattice) artefact that shrinks with h.
  The numerics below test exactly this.
Stages: scan <grid> <crystal> | orient <grid> <crystal> <lam> | rotate <grid> <crystal> <lam> | report
Checkpoints: /tmp/hyper_int . Labels: DERIVED, ASSUMED, CITED, FITTED, UNVERIFIED.
"""
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("OUTDIR", "/tmp/hopf_unlock")
import hopfion_unlocking_3d as H

OUT = "/tmp/hyper_int"; os.makedirs(OUT, exist_ok=True)
NORM = H.NORM
GRIDS = {"A": (51, 0.20), "B": (63, 0.16), "C": (77, 0.13)}   # same box +-5 (C: +-4.94)
DT = {"A": 0.02, "B": 0.0128, "C": 0.0085}
LAMS = [0.0, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]                      # ASSUMED fixed log scan
if os.environ.get("LAMS"):
    LAMS = [float(x) for x in os.environ["LAMS"].split(",")]   # subset (same values) for the fine grid
TAU = (1 + 5 ** 0.5) / 2


def rot_to_z(a):
    a = a / np.linalg.norm(a); z = np.array([0, 0, 1.0])
    v = np.cross(a, z); s = np.linalg.norm(v); c = a @ z
    if s < 1e-14:
        return np.eye(3)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]]) / s
    th = math.atan2(s, c)
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * K @ K


def ico_axes():
    V = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            V += [(0, s1 * TAU, s2), (s2, 0, s1 * TAU), (s1 * TAU, s2, 0)]
    V = np.array(V, float); V /= np.linalg.norm(V, axis=1)[:, None]
    R = rot_to_z(V[0])
    V = V @ R.T
    axes = []
    for v in V:
        if not any(abs(abs(v @ a) - 1) < 1e-9 for a in axes):
            axes.append(v)
    return np.array(axes), V


AX, VICO = ico_axes()
_t = np.random.default_rng(0).normal(size=(200000, 3)); _t /= np.linalg.norm(_t, axis=1)[:, None]
_raw = -((_t @ AX.T) ** 6).sum(1)
_rawv = -((VICO @ AX.T) ** 6).sum(1)
ICO_C0 = -_rawv.min(); ICO_S = (2 / 3) / (_raw.max() + ICO_C0)       # DERIVED normalisation


class Crystal:
    def __init__(self, kind, lam, R=None):
        self.kind, self.lam = kind, lam
        self.R = np.eye(3) if R is None else R     # crystal rotation (target space); e3 must stay fixed

    def vg(self, n):
        """v(n) and dv/dn for crystal rotated by R: v(n) = v0(R^T n)."""
        m = np.einsum("ji,j...->i...", self.R, n)          # R^T n
        if self.kind == "oct":
            v = 1 - (m ** 4).sum(0); dm = -4 * m ** 3
        else:
            p = np.einsum("ki,i...->k...", AX, m)
            v = ICO_S * (ICO_C0 - (p ** 6).sum(0)); dm = -ICO_S * 6 * np.einsum("ki,k...->i...", AX, p ** 5)
        dn = np.einsum("ij,j...->i...", self.R, dm)
        return v, dn


def Rz(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


def energy_grad(n, lat, cr):
    E, E2n, E4n, _, _, g = lat.grad(n, 0.0)
    dv = lat.h ** 3
    if cr is not None and cr.lam > 0:
        v, dvn = cr.vg(n)
        EV = cr.lam * v.sum() * dv
        g = g + cr.lam * dvn
    else:
        EV = 0.0
    return E + EV, E2n, E4n, NORM * EV, g


def relax(n, lat, cr, tol=2e-5, maxit=40000, dt=0.02, log=0, heavy=True):
    v = np.zeros_like(n); it = 0; res = np.inf
    while it < maxit:
        E, E2n, E4n, EVn, g = energy_grad(n, lat, cr)
        gt = H.tang(g, n); gt[:, lat.mask] = 0
        res = float(np.abs(gt).max())
        if res < tol:
            break
        u = H.tang(lat.Ginv(-gt), n); u[:, lat.mask] = 0
        if heavy:
            v = H.tang(v, n)
            if (v * (-gt)).sum() < 0:
                v[:] = 0
            v = 0.995 * v + dt * u
            n = H.normalize(n + dt * v, lat)
        else:
            n = H.normalize(n + dt * u, lat)
        it += 1
        if log and it % log == 0:
            print(f"   it {it} E={NORM*E:.6f} res={res:.2e}", flush=True)
    return n, dict(it=it, res=res, E=NORM * E, E2=E2n, E4=E4n, EV=EVn)


def lattice(grid):
    N, h = GRIDS[grid]
    return H.Lattice(N, h, U0=0.0, w=1.0, ell2=0.25, xd=3.0)


def phase_c(n, lat):
    """Internal-vs-spatial phase c = arg sum (n1+i n2) e^{-i phi_x}: internal rot by a -> c+a,
    spatial rot about z by b -> c-b (DERIVED). The knot's only orientation coordinate about its axis."""
    N, h = lat.N, lat.h
    x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, _ = np.meshgrid(x, x, x, indexing="ij")
    ph = np.exp(-1j * np.arctan2(Y, X))
    return float(np.angle(((n[0] + 1j * n[1]) * ph).sum()))


def axis_tilt(n, lat):
    """Knot axis = smallest-variance... use eigvec of the 2nd moment of s=(1-n3)/2 with the unique eigenvalue."""
    N, h = lat.N, lat.h
    x = (np.arange(N) - (N - 1) / 2) * h
    X = np.stack(np.meshgrid(x, x, x, indexing="ij"))
    s = 0.5 * (1 - n[2])
    M = np.einsum("iabc,jabc,abc->ij", X, X, s) / s.sum()
    w, V = np.linalg.eigh(M)
    gaps = [abs(w[0] - w[1]) + abs(w[0] - w[2]), abs(w[2] - w[0]) + abs(w[2] - w[1])]
    ax = V[:, 0] if gaps[0] > gaps[1] else V[:, 2]
    return float(math.degrees(math.acos(min(1, abs(ax[2]))))), w.tolist()


def size_R(n, lat):
    """rms radius of the s=(1-n3)/2 density (ASSUMED size measure)."""
    N, h = lat.N, lat.h
    x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    s = 0.5 * (1 - n[2])
    return float(math.sqrt(((X ** 2 + Y ** 2 + Z ** 2) * s).sum() / s.sum()))


def save(name, obj):
    with open(os.path.join(OUT, name), "w") as f:
        json.dump(obj, f, indent=1)


def start_field(grid, lat):
    p = f"/tmp/hopf_unlock/free_{grid}.npy"
    if os.path.exists(p):
        return np.load(p)
    n = H.normalize(H.hopfion_ansatz(lat.N, lat.h), lat)
    n, _ = relax(n, lat, None, dt=DT[grid])
    return n


def stage_scan(grid, kind):
    lat = lattice(grid)
    n = start_field(grid, lat)
    rows = []
    for lam in LAMS:
        cr = Crystal(kind, lam)
        t = time.time()
        n, info = relax(n, lat, cr, dt=DT[grid], maxit=30000)
        Q = H.hopf_charge(n, lat.h)
        vir = (info["E4"] - info["E2"] - 3 * info["EV"]) / info["E"]
        row = dict(lam=lam, Q=Q, R=size_R(n, lat), c_deg=math.degrees(phase_c(n, lat)),
                   tilt_deg=axis_tilt(n, lat)[0], virial=vir, wall=time.time() - t,
                   min_n3=float(n[2].min()), **info)
        rows.append(row); print(grid, kind, row, flush=True)
        np.save(f"{OUT}/scan_{grid}_{kind}_{lam}.npy", n)
        save(f"scan_{grid}_{kind}.json", rows)
        if Q < 0.5:
            print("  Q lost -> stop scan", flush=True); break


def stage_orient(grid, kind, lam):
    """(i) rigid internal-rotation landscape E[R_a n_lam] (unrelaxed; what a 'locking' picture assumes);
    (ii) relax from internal rotations a: does the knot snap back to a crystal-favoured phase (locking)
    or stay where it is with the same energy (spatial rotation absorbs it = zero mode)?"""
    lat = lattice(grid)
    n0 = np.load(f"{OUT}/scan_{grid}_{kind}_{lam}.npy")
    cr = Crystal(kind, lam)
    E0 = energy_grad(n0, lat, cr)[0] * NORM
    c0 = phase_c(n0, lat)
    per = 90.0 if kind == "oct" else 72.0
    rigid = []
    for a in np.linspace(0, per, 13):
        rigid.append([float(a), energy_grad(np.einsum("ij,j...->i...", Rz(math.radians(a)), n0), lat, cr)[0] * NORM - E0])
    print("rigid", rigid, flush=True)
    rel = []
    NIT = int(os.environ.get("NIT", "3000"))
    angs = [float(x) for x in os.environ["ANGLES"].split(",")] if os.environ.get("ANGLES") else [0.0, per / 3, per / 2 * 0.9]
    for a in angs:  # a=0 is the CONTROL: same relaxation budget from the unrotated state
        n = H.normalize(np.einsum("ij,j...->i...", Rz(math.radians(a)), n0), lat)
        traj = []
        for blk in range(NIT // 200):
            n, info = relax(n, lat, cr, dt=DT[grid], maxit=200, tol=float(os.environ.get("TOL", "2e-5")))
            dc = math.degrees(phase_c(n, lat) - c0); dc = (dc + 180) % 360 - 180
            traj.append([(blk + 1) * 200, info["E"] - E0, dc, info["res"]])
            print(f"  a={a:.1f} it={(blk+1)*200} dE={info['E']-E0:+.3e} dc={dc:+.3f} res={info['res']:.2e}", flush=True)
            if info["res"] < 2e-5:
                break
        rel.append(dict(a=a, dE=traj[-1][1], dc_deg=traj[-1][2], Q=H.hopf_charge(n, lat.h),
                        tilt=axis_tilt(n, lat)[0], it=traj[-1][0], res=traj[-1][3], traj=traj))
        save(f"orient_{grid}_{kind}_{lam}{os.environ.get('TAG','')}.json", dict(grid=grid, kind=kind, lam=lam, E0=E0, rigid=rigid, relaxed=rel))
    out = dict(grid=grid, kind=kind, lam=lam, E0=E0, rigid=rigid, relaxed=rel)
    save(f"orient_{grid}_{kind}_{lam}{os.environ.get('TAG','')}.json", out)


def stage_rotate(grid, kind, lam, Omax=0.02, T=600.0):
    """Ramped internal torque: crystal rotated about the vacuum axis e3 by angle th(t) with angular speed
    ramped 0 -> Omax -> 0 (triangle), overdamped flow in the PHY-83 metric. Track knot phase c(t) and lag
    = c - th. Locking + steps would show as stick-slip of c (jumps of period 90/72 deg) and hysteresis."""
    lat = lattice(grid)
    n = np.load(f"{OUT}/scan_{grid}_{kind}_{lam}.npy")
    dt = float(os.environ.get("RDT", DT[grid])); steps = int(T / dt)   # RDT: explicit-step override
    th = 0.0; c_prev = phase_c(n, lat); c_un = 0.0; hist = []
    for s in range(steps):
        t = s * dt
        Om = Omax * (t / (T / 2) if t < T / 2 else (T - t) / (T / 2))
        th += Om * dt
        cr = Crystal(kind, lam, R=Rz(th))
        E, _, _, _, g = energy_grad(n, lat, cr)
        gt = H.tang(g, n); gt[:, lat.mask] = 0
        u = H.tang(lat.Ginv(-gt), n); u[:, lat.mask] = 0
        n = H.normalize(n + dt * u, lat)
        if s % 50 == 0:
            c = phase_c(n, lat); d = (c - c_prev + math.pi) % (2 * math.pi) - math.pi
            c_un += d; c_prev = c
            hist.append([t, Om, math.degrees(th), math.degrees(c_un), NORM * E])
        if s % 500 == 0:
            print(f"  t={t:.1f} Om={Om:.4f} th={math.degrees(th):.2f} c={math.degrees(c_un):.2f}", flush=True)
            save(f"rotate_{grid}_{kind}_{lam}.json", dict(hist=hist, Omax=Omax, T=T, Q=None))
    save(f"rotate_{grid}_{kind}_{lam}.json", dict(hist=hist, Omax=Omax, T=T, Q=H.hopf_charge(n, lat.h)))


def stage_report():
    import glob
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    def ld(f):
        return json.load(open(f)) if os.path.exists(f) else None
    lines = []
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for g, ls in (("A", "-"), ("B", "--"), ("C", ":")):
        for k, col in (("oct", "C0"), ("ico", "C3")):
            r = ld(f"{OUT}/scan_{g}_{k}.json") or []
            p1 = ld(f"{OUT}/scan_{g}_{k}_part1.json") or []     # earlier (interrupted) continuation run
            r = sorted({x["lam"]: x for x in p1 + r}.values(), key=lambda x: x["lam"])
            if not r:
                continue
            L = [max(x["lam"], 0.01) for x in r]
            ax[0].semilogx(L, [x["E"] for x in r], ls, color=col, marker="o", label=f"{k} grid {g}")
            ax[1].semilogx(L, [x["Q"] for x in r], ls, color=col, marker="o")
            ax[2].loglog(L, [x["R"] for x in r], ls, color=col, marker="o")
            lines.append(f"[scan grid {g} crystal {k}] (h={GRIDS[g][1]})")
            for x in r:
                lines.append(f"   lam={x['lam']:<6} E={x['E']:.5f} E2={x['E2']:.4f} E4={x['E4']:.4f} EV={x['EV']:.5f} "
                             f"Q={x['Q']:.4f} R_rms={x['R']:.3f} virial(E4-E2-3EV)/E={x['virial']:+.4f} "
                             f"tilt={x['tilt_deg']:.2f}deg min_n3={x['min_n3']:.3f} it={x['it']} res={x['res']:.1e}")
    ax[0].set_xlabel("lambda (0 plotted at 0.01)"); ax[0].set_ylabel("E (Sutcliffe units)"); ax[0].legend(fontsize=7)
    ax[1].set_xlabel("lambda"); ax[1].set_ylabel("Hopf charge Q"); ax[1].set_ylim(0, 1.1)
    ax[2].set_xlabel("lambda"); ax[2].set_ylabel("rms size R")
    fig.suptitle("PHY-85: Q=1 hopfion vs target-space crystal strength (solid A h=0.20, dashed B h=0.16)")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "hopfion_internal_crystal_scan.png"), dpi=110)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    for f in sorted(glob.glob(f"{OUT}/orient_*.json")):
        o = ld(f); g, k, lam = o["grid"], o["kind"], o["lam"]
        a = [x[0] for x in o["rigid"]]; e = [x[1] for x in o["rigid"]]
        ax[0].plot(a, e, "-o" if g == "A" else "--s", label=f"rigid {k} lam={lam} grid {g}")
        for x in o["relaxed"]:
            ax[0].plot([x["a"]], [x["dE"]], "k*" if g == "A" else "kx", ms=9)
        lines.append(f"[orient grid {g} crystal {k} lam={lam}] E0={o['E0']:.6f}")
        lines.append("   rigid internal rotation a (deg), dE: " + ", ".join(f"{x[0]:.0f}:{x[1]:+.2e}" for x in o["rigid"]))
        for x in o["relaxed"]:
            lines.append(f"   relaxed from a={x['a']:.1f}: dE={x['dE']:+.2e} final phase shift dc={x['dc_deg']:+.2f}deg "
                         f"Q={x['Q'] if x['Q'] is None else round(x['Q'], 4)} axis tilt={x['tilt'] if x['tilt'] is None else round(x['tilt'], 2)}deg "
                         f"it={x['it']} res={x['res']:.1e}  rigid(a)={np.interp(x['a'], a, e):.2e}")
    ax[0].set_xlabel("internal rotation about vacuum axis (deg)"); ax[0].set_ylabel("E - E_min")
    ax[0].set_title("rigid (lines) vs relaxed (stars A, x B)"); ax[0].legend(fontsize=7)
    for f in sorted(glob.glob(f"{OUT}/rotate_*.json")):
        o = ld(f); hst = np.array(o["hist"])
        if len(hst) == 0:
            continue
        nm = os.path.basename(f)[7:-5]
        ax[1].plot(hst[:, 2], hst[:, 3] - hst[:, 2], label=nm)
        lines.append(f"   max |E(t)-E(0)| = {np.abs(hst[:,4]-hst[0,4]).max():.2e}  (rigid barrier for comparison in orient)")
        lines.append(f"[rotate {nm}] Omax={o['Omax']} T={o['T']} final crystal angle={hst[-1,2]:.1f}deg "
                     f"knot phase={hst[-1,3]:.1f}deg final lag={hst[-1,3]-hst[-1,2]:+.2f}deg Q_end={o['Q']} "
                     f"max|lag|={np.abs(hst[:,3]-hst[:,2]).max():.2f}deg")
        up = hst[hst[:, 0] < o["T"] / 2]; dn = hst[hst[:, 0] >= o["T"] / 2]
        for Om in ((0.25, 0.5, 0.75) if len(dn) else ()):
            Oq = Om * o["Omax"]
            iu = np.argmin(abs(up[:, 1] - Oq)); idn = np.argmin(abs(dn[:, 1] - Oq))
            lines.append(f"   Omega={Oq:.4f}: lag up-ramp={up[iu,3]-up[iu,2]:+.3f}deg  down-ramp={dn[idn,3]-dn[idn,2]:+.3f}deg")
    ax[1].set_xlabel("crystal angle (deg)"); ax[1].set_ylabel("knot phase - crystal angle (deg)")
    ax[1].set_title("rotating internal crystal (ramp up/down)"); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "hopfion_internal_crystal_orient.png"), dpi=110)
    open(os.path.join(HERE, "hopfion_internal_crystal_results.txt"), "w").write(
        "PHY-85 hopfion with target-space crystal -- results (generated by hopfion_internal_crystal.py report)\n"
        + "\n".join(lines) + "\n")
    print("\n".join(lines))


HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    st = sys.argv[1]
    if st == "scan":
        stage_scan(sys.argv[2], sys.argv[3])
    elif st == "orient":
        stage_orient(sys.argv[2], sys.argv[3], float(sys.argv[4]))
    elif st == "rotate":
        stage_rotate(sys.argv[2], sys.argv[3], float(sys.argv[4]), *[float(x) for x in sys.argv[5:7]])
    elif st == "report":
        stage_report()
    elif st == "check":
        print("ico axes", AX.round(4)); print("ico vertex v", (ICO_S * (ICO_C0 - ((VICO @ AX.T) ** 6).sum(1))).round(6))
        print("ico v range", ICO_S * (ICO_C0 + _raw.min()), ICO_S * (ICO_C0 + _raw.max()))
        n = np.array([0, 0, 1.0])[:, None]
        for k in ("oct", "ico"):
            cr = Crystal(k, 1.0); v, d = cr.vg(n); print(k, "v(e3)", v, "grad", d.ravel())
            # finite-difference check of gradient
            m = np.random.default_rng(1).normal(size=(3, 1)); m /= np.linalg.norm(m)
            e = np.random.default_rng(2).normal(size=(3, 1)) * 1e-6
            v1, d1 = cr.vg(m); v2, _ = cr.vg(m + e); print(k, "fd", (v2 - v1).item(), (d1 * e).sum().item())
