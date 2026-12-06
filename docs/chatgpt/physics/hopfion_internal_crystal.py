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
    for a in (per / 3, per / 2 * 0.9, per / 2):
        n = np.einsum("ij,j...->i...", Rz(math.radians(a)), n0)
        n = H.normalize(n, lat)
        n, info = relax(n, lat, cr, dt=DT[grid], maxit=30000)
        dc = math.degrees(phase_c(n, lat) - c0)
        rel.append(dict(a=a, dE=info["E"] - E0, dc_deg=(dc + 180) % 360 - 180, Q=H.hopf_charge(n, lat.h),
                        tilt=axis_tilt(n, lat)[0], it=info["it"], res=info["res"]))
        print(grid, kind, lam, rel[-1], flush=True)
    out = dict(grid=grid, kind=kind, lam=lam, E0=E0, rigid=rigid, relaxed=rel)
    save(f"orient_{grid}_{kind}_{lam}.json", out)


def stage_rotate(grid, kind, lam, Omax=0.02, T=600.0):
    """Ramped internal torque: crystal rotated about the vacuum axis e3 by angle th(t) with angular speed
    ramped 0 -> Omax -> 0 (triangle), overdamped flow in the PHY-83 metric. Track knot phase c(t) and lag
    = c - th. Locking + steps would show as stick-slip of c (jumps of period 90/72 deg) and hysteresis."""
    lat = lattice(grid)
    n = np.load(f"{OUT}/scan_{grid}_{kind}_{lam}.npy")
    dt = DT[grid]; steps = int(T / dt)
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
        if s % 2000 == 0:
            print(f"  t={t:.1f} Om={Om:.4f} th={math.degrees(th):.2f} c={math.degrees(c_un):.2f}", flush=True)
            save(f"rotate_{grid}_{kind}_{lam}.json", dict(hist=hist, Omax=Omax, T=T, Q=None))
    save(f"rotate_{grid}_{kind}_{lam}.json", dict(hist=hist, Omax=Omax, T=T, Q=H.hopf_charge(n, lat.h)))


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "scan":
        stage_scan(sys.argv[2], sys.argv[3])
    elif st == "orient":
        stage_orient(sys.argv[2], sys.argv[3], float(sys.argv[4]))
    elif st == "rotate":
        stage_rotate(sys.argv[2], sys.argv[3], float(sys.argv[4]))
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
