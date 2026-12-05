#!/usr/bin/env python3
"""PHY-83: 3D hopfion unlocking (depinning) simulation in the Skyrme-Faddeev (Faddeev-Niemi) model.

Question: is 'release' of a locked hopfion a fold (saddle-node) bifurcation, and does a linearly ramped
drive give a post-threshold delay D ~ T_r^p with p = 1/3 (overdamped) as paper v5.9 Sec. 8 assumes (P1)?

Model (CITED Sutcliffe arXiv:0705.1468 eq. 2.1, fetched 2026-12-05):
  E = NORM * int [ d_i n.d_i n + 1/2 |d_i n x d_j n|^2 ] d^3x,  NORM = 1/(32 pi^2 sqrt2),  n -> e3,
  Q=1 (A_{1,1}) soliton E = 1.204 at dx=0.1 on 151^3 with Dirichlet n=e3 (Table 1); true value ~1.21.
Lock and release (ASSUMED, chosen here, fixed before production runs):
  pinning   V_pin  = -U0 exp(-r^2 / 2 w^2) (1 - n3)/2     (local reversed Zeeman-like well / impurity)
  drive     V_drv  = -F clip(x,-xd,xd) (1 - n3)/2            (Zeeman field gradient along x, saturating
                                                             at |x| = xd = 3 so the vacuum stays stable)
  Both couple only to n3, so the internal U(1) (rotation about e3) stays exact. The drive energy is
  exactly -F * P with P = int clip(x) (1-n3)/2 d^3x, so constrained minima at fixed P give the full static
  landscape E_F(P) = E_0(P) - F P (DERIVED: Lagrange multiplier = F).
  Energies of pin/drive are in UNNORMALIZED density units (density e2 + e4 + V), i.e. NORM is not applied
  to them; time is in units where the overdamped flow is dn/dt = -P_T dE_dens/dn (ASSUMED units).
Numerics (ASSUMED): forward-difference sigma term, four-corner averaged Skyrme term (same stencil as the
  repo's validated hopfion_nucleation_3d.py, commit history 2026-12-02), Dirichlet n=e3 on the 2 outer layers.
Dynamics:
  overdamped  : gradient flow with friction metric G = 1 - l^2 Laplacian (Dirichlet, DST-I), explicit Euler
                in that metric (ASSUMED metric; any positive-definite metric is a gradient flow, which is
                all the fold slow-passage law needs). l^2 = 0.25 default; identity-metric check runs too.
  underdamped : n_tt = -P_T g - eta n_t (sigma-model kinetic term only, as in Sutcliffe's relaxation),
                symplectic Euler on the sphere.
Stages: validate | statics | hessian | barrier | ramp <regime> <N> <h> <Tr...> | report
Checkpoints in $OUTDIR (default /tmp/hopf_unlock). Labels: DERIVED, ASSUMED, CITED, FITTED, UNVERIFIED.
"""
import sys, os, math, json, time
import numpy as np
import numba as nb
from scipy import fft as sfft

NORM = 1.0 / (32 * math.pi ** 2 * math.sqrt(2))
E1_SUTCLIFFE = 1.204          # CITED 0705.1468 Table 1
OUT = os.environ.get("OUTDIR", "/tmp/hopf_unlock")
os.makedirs(OUT, exist_ok=True)
WCLAMP = 2

# ---------------- kernels ----------------
@nb.njit(parallel=True, fastmath=False, cache=True)
def _pass1(n, h, Wp, Wm, e2, e4):
    N = n.shape[1]
    for i in nb.prange(N):
        Dp = np.empty((3, 3)); Dm = np.empty((3, 3))
        for j in range(N):
            for k in range(N):
                ip = (i + 1) % N; im = (i - 1) % N
                jp = (j + 1) % N; jm = (j - 1) % N
                kp = (k + 1) % N; km = (k - 1) % N
                for c in range(3):
                    v = n[c, i, j, k]
                    Dp[0, c] = (n[c, ip, j, k] - v) / h; Dm[0, c] = (v - n[c, im, j, k]) / h
                    Dp[1, c] = (n[c, i, jp, k] - v) / h; Dm[1, c] = (v - n[c, i, jm, k]) / h
                    Dp[2, c] = (n[c, i, j, kp] - v) / h; Dm[2, c] = (v - n[c, i, j, km]) / h
                s2 = 0.0
                for a in range(3):
                    for c in range(3):
                        s2 += Dp[a, c] * Dp[a, c]
                        Wp[a, c, i, j, k] = 2.0 * Dp[a, c]
                        Wm[a, c, i, j, k] = 0.0
                e2[i, j, k] = s2
                s4 = 0.0
                for a in range(3):
                    for b in range(a + 1, 3):
                        for sa in range(2):
                            for sb in range(2):
                                AA = 0.0; BB = 0.0; AB = 0.0
                                for c in range(3):
                                    A = Dp[a, c] if sa == 0 else Dm[a, c]
                                    B = Dp[b, c] if sb == 0 else Dm[b, c]
                                    AA += A * A; BB += B * B; AB += A * B
                                s4 += 0.25 * (AA * BB - AB * AB)
                                for c in range(3):
                                    A = Dp[a, c] if sa == 0 else Dm[a, c]
                                    B = Dp[b, c] if sb == 0 else Dm[b, c]
                                    GA = 0.5 * (BB * A - AB * B)
                                    GB = 0.5 * (AA * B - AB * A)
                                    if sa == 0:
                                        Wp[a, c, i, j, k] += GA
                                    else:
                                        Wm[a, c, i, j, k] += GA
                                    if sb == 0:
                                        Wp[b, c, i, j, k] += GB
                                    else:
                                        Wm[b, c, i, j, k] += GB
                e4[i, j, k] = s4


@nb.njit(parallel=True, cache=True)
def _pass2(Wp, Wm, h, coef, g):
    N = g.shape[1]
    for i in nb.prange(N):
        for j in range(N):
            for k in range(N):
                ip = (i + 1) % N; im = (i - 1) % N
                jp = (j + 1) % N; jm = (j - 1) % N
                kp = (k + 1) % N; km = (k - 1) % N
                for c in range(3):
                    s = (Wp[0, c, im, j, k] - Wp[0, c, i, j, k] + Wm[0, c, i, j, k] - Wm[0, c, ip, j, k])
                    s += (Wp[1, c, i, jm, k] - Wp[1, c, i, j, k] + Wm[1, c, i, j, k] - Wm[1, c, i, jp, k])
                    s += (Wp[2, c, i, j, km] - Wp[2, c, i, j, k] + Wm[2, c, i, j, k] - Wm[2, c, i, j, kp])
                    g[c, i, j, k] = s / h
                g[2, i, j, k] += -0.5 * coef[i, j, k]


class Lattice:
    def __init__(self, N, h, U0=0.0, w=1.0, ell2=0.25, xd=3.0):
        self.N, self.h, self.U0, self.w, self.ell2, self.xd = N, h, U0, w, ell2, xd
        x = (np.arange(N) - (N - 1) / 2) * h
        self.x = x
        X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
        self.X = X
        self.Xd = np.clip(X, -xd, xd)     # drive saturates beyond |x| = xd (keeps the vacuum stable)
        self.pin = -U0 * np.exp(-(X ** 2 + Y ** 2 + Z ** 2) / (2 * w ** 2))
        m = np.zeros((N, N, N), bool); W = WCLAMP
        m[:W] = m[-W:] = True; m[:, :W] = m[:, -W:] = True; m[:, :, :W] = m[:, :, -W:] = True
        self.mask = m
        self.Wp = np.zeros((3, 3, N, N, N)); self.Wm = np.zeros((3, 3, N, N, N))
        self.e2 = np.zeros((N, N, N)); self.e4 = np.zeros((N, N, N))
        self.g = np.zeros((3, N, N, N))
        M = N - 2 * WCLAMP
        kk = np.arange(1, M + 1)
        lam1 = (4 / h ** 2) * np.sin(np.pi * kk / (2 * (M + 1))) ** 2
        L3 = lam1[:, None, None] + lam1[None, :, None] + lam1[None, None, :]
        self.Gdiag = 1.0 + ell2 * L3      # eigenvalues of G = 1 - l^2 Lap on interior (Dirichlet)
        self.sl = slice(WCLAMP, N - WCLAMP)

    def coef(self, F, extra=None):
        c = self.pin - F * self.Xd
        if extra is not None:
            c = c + extra
        return c

    def grad(self, n, F, extra=None):
        """Returns (Etot_unnorm, E2n, E4n, Epot_unnorm, P, g). g is the density gradient (copy)."""
        h = self.h
        _pass1(n, h, self.Wp, self.Wm, self.e2, self.e4)
        c = self.coef(F, extra)
        _pass2(self.Wp, self.Wm, h, c, self.g)
        dv = h ** 3
        s = 0.5 * (1 - n[2])
        E2 = self.e2.sum() * dv; E4 = self.e4.sum() * dv
        Epot = (c * s).sum() * dv
        P = (self.Xd * s).sum() * dv      # drive energy is exactly -F * P
        return E2 + E4 + Epot, NORM * E2, NORM * E4, Epot, P, self.g.copy()

    def Ginv(self, r):
        """Apply G^{-1} = (1 - l^2 Lap)^{-1} on the interior with Dirichlet zeros (DST-I)."""
        if self.ell2 == 0:
            return r.copy()
        out = np.zeros_like(r); sl = self.sl
        for c in range(3):
            a = sfft.dstn(r[c, sl, sl, sl], type=1, norm="ortho", workers=8)
            out[c, sl, sl, sl] = sfft.idstn(a / self.Gdiag, type=1, norm="ortho", workers=8)
        return out

    def G(self, r):
        out = np.zeros_like(r); sl = self.sl
        for c in range(3):
            a = sfft.dstn(r[c, sl, sl, sl], type=1, norm="ortho", workers=8)
            out[c, sl, sl, sl] = sfft.idstn(a * self.Gdiag, type=1, norm="ortho", workers=8)
        return out


def dot(a, b):
    return (a * b).sum(0)


def tang(v, n):
    return v - dot(v, n) * n


def normalize(n, lat):
    n /= np.sqrt(dot(n, n))
    n[:, lat.mask] = 0; n[2][lat.mask] = 1.0
    return n


def centroid(n, lat):
    s = 0.5 * (1 - n[2]); dv = lat.h ** 3
    M = s.sum() * dv
    return (lat.X * s).sum() * dv / M, M


# ---------------- Hopf charge (spectral, from repo hopfion_nucleation_3d.py) ----------------
def cross(a, b):
    return np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


def hopf_charge(n, h):
    N = n.shape[1]
    k1 = 2 * np.pi * np.fft.fftfreq(N, d=h)
    nh = np.fft.fftn(n, axes=(1, 2, 3))
    a = []
    for i in range(3):
        sh = [1, 1, 1]; sh[i] = N
        a.append(np.real(np.fft.ifftn(1j * k1.reshape(sh) * nh, axes=(1, 2, 3))))
    b = np.stack([dot(n, cross(a[1], a[2])), dot(n, cross(a[2], a[0])), dot(n, cross(a[0], a[1]))])
    K = np.meshgrid(k1, k1, k1, indexing="ij")
    k2 = K[0] ** 2 + K[1] ** 2 + K[2] ** 2; k2[0, 0, 0] = 1.0
    bh = np.stack([np.fft.fftn(b[i]) for i in range(3)]); bh[:, 0, 0, 0] = 0
    ah = 1j * cross(np.stack(K), bh) / k2
    av = np.stack([np.real(np.fft.ifftn(ah[i])) for i in range(3)])
    return float(-(av * b).sum() * h ** 3 / (16 * math.pi ** 2))


def hopfion_ansatz(N, h, L=2.3):
    """CITED Sutcliffe 0705.1468 rational map A_{1,1} with linear profile f = pi (L-r)/L."""
    x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    r = np.sqrt(X ** 2 + Y ** 2 + Z ** 2) + 1e-12
    f = np.where(r < L, np.pi * (L - r) / L, 0.0)
    Z1 = (X + 1j * Y) * np.sin(f) / r
    Z2 = np.cos(f) + 1j * Z * np.sin(f) / r
    W = Z1 / np.where(np.abs(Z2) < 1e-14, 1e-14, Z2)
    den = 1 + np.abs(W) ** 2
    return np.stack([2 * W.real / den, 2 * W.imag / den, (1 - np.abs(W) ** 2) / den])


# ---------------- relaxation (static) ----------------
def relax(n, lat, F, tol=1e-5, maxit=200000, dt=None, extra=None, escape_dX=None, X0=None, log=0):
    """Gradient flow in metric G until max|P_T g| < tol. Returns (n, info). Stops early on escape."""
    if dt is None:
        dt = 0.04 if lat.ell2 > 0 else 0.1 * lat.h ** 2
    it = 0; res = np.inf
    while it < maxit:
        E, E2, E4, Ep, P, g = lat.grad(n, F, extra)
        gt = tang(g, n); gt[:, lat.mask] = 0
        res = float(np.abs(gt).max())
        if res < tol:
            break
        u = tang(lat.Ginv(-gt), n); u[:, lat.mask] = 0
        n = normalize(n + dt * u, lat)
        it += 1
        if escape_dX is not None and it % 50 == 0:
            X, _ = centroid(n, lat)
            if X - X0 > escape_dX:
                return n, dict(it=it, res=res, escaped=True, E=E, P=P)
        if log and it % log == 0:
            X, _ = centroid(n, lat)
            print(f"    it {it} E={E:.5f} res={res:.2e} X={X:.4f}", flush=True)
    return n, dict(it=it, res=res, escaped=False, E=E, P=P, E2n=E2, E4n=E4, Epot=Ep)


def relax_fast(n, lat, F, tol=2e-5, maxit=100000, dt=0.02, extra=None, escape_dX=None, X0=None, log=0):
    """Static minimiser only (never used for dynamics): arrested heavy-ball flow in the G metric (CITED idea:
    Sutcliffe/Battye-Sutcliffe remove kinetic energy when it stops helping). Velocity is zeroed whenever the
    power P_T(-g).v becomes negative; friction 0.005 per step."""
    v = np.zeros_like(n); it = 0
    while it < maxit:
        E, E2, E4, Ep, P, g = lat.grad(n, F, extra)
        gt = tang(g, n); gt[:, lat.mask] = 0
        res = float(np.abs(gt).max())
        if res < tol:
            break
        u = tang(lat.Ginv(-gt), n); u[:, lat.mask] = 0
        v = tang(v, n)
        if (v * (-gt)).sum() < 0:
            v[:] = 0
        v = 0.995 * v + dt * u
        n = normalize(n + dt * v, lat)
        it += 1
        if escape_dX is not None and it % 50 == 0:
            X, _ = centroid(n, lat)
            if X - X0 > escape_dX:
                return n, dict(it=it, res=res, escaped=True, E=E, P=P)
        if log and it % log == 0:
            X, _ = centroid(n, lat)
            print(f"    it {it} E={E:.6f} res={res:.2e} X={X:.4f}", flush=True)
    return n, dict(it=it, res=res, escaped=False, E=E, P=P, E2n=E2, E4n=E4, Epot=Ep)


def save(name, obj):
    with open(os.path.join(OUT, name), "w") as f:
        json.dump(obj, f, indent=1)


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


# ---------------- configuration (ASSUMED, fixed before production) ----------------
U0, WPIN, XD, ELL2 = 3.0, 1.0, 3.0, 0.25
GRIDS = {"A": (51, 0.20), "B": (63, 0.16)}     # same box (+-5.0); B is the finer resolution
DT_OD = {"A": 0.02, "B": 0.0128}               # overdamped step ~ h^2 (stability, checked in validate)


def make(grid):
    N, h = GRIDS[grid]
    return Lattice(N, h, U0=U0, w=WPIN, ell2=ELL2, xd=XD)


def Pof(n, lat):
    return float((lat.Xd * 0.5 * (1 - n[2])).sum() * lat.h ** 3)


def stage_validate(grid):
    N, h = GRIDS[grid]
    out = {}
    for name, u0 in (("free", 0.0), ("pinned", U0)):
        lat = Lattice(N, h, U0=u0, w=WPIN, ell2=ELL2, xd=XD)
        n = normalize(hopfion_ansatz(N, h), lat) if name == "free" else np.load(f"{OUT}/free_{grid}.npy")
        t = time.time()
        n, info = relax(n, lat, 0.0, tol=2e-5, maxit=60000, dt=DT_OD[grid])
        X, M = centroid(n, lat)
        Q = hopf_charge(n, h)
        np.save(f"{OUT}/{name}_{grid}.npy", n)
        out[name] = dict(it=info["it"], res=info["res"], E_norm=info["E2n"] + info["E4n"], E2n=info["E2n"],
                         E4n=info["E4n"], Epot_unnorm=info["Epot"], E_unnorm=info["E"], Q=Q, X=X, M=M, wall=time.time() - t)
        print(grid, name, out[name], flush=True)
    out["E_free_over_sutcliffe"] = out["free"]["E_norm"] / E1_SUTCLIFFE
    out["binding_unnorm"] = out["free"]["E_unnorm"] - out["pinned"]["E_unnorm"]
    save(f"validate_{grid}.json", out)


def relax_constrained(n, lat, Pstar, K, tol=3e-5, maxit=60000, dt=0.02):
    """Minimise E_0 + K/2 (P - P*)^2. The penalty acts as a drive F_eff = K (P* - P); at convergence
    F_eff = dE_0/dP (Lagrange multiplier, DERIVED), i.e. the state is a stationary point of E_{F_eff}."""
    v = np.zeros_like(n); it = 0
    while it < maxit:
        P = Pof(n, lat); Feff = K * (Pstar - P)
        E, E2, E4, Ep, _, g = lat.grad(n, Feff)
        gt = tang(g, n); gt[:, lat.mask] = 0
        res = float(np.abs(gt).max())
        if res < tol:
            break
        u = tang(lat.Ginv(-gt), n); u[:, lat.mask] = 0
        v = tang(v, n)
        if (v * (-gt)).sum() < 0:
            v[:] = 0
        v = 0.995 * v + dt * u
        n = normalize(n + dt * v, lat)
        it += 1
    E0 = E + Feff * P                 # remove the -F_eff P drive energy -> E_0(P) (pin + Faddeev, unnorm)
    return n, dict(it=it, res=res, P=P, Feff=Feff, E0=E0, E2n=E2, E4n=E4)


def stage_barrier(grid, Pmax=80.0, dP=2.0, K=0.2):
    lat = make(grid)
    n = np.load(f"{OUT}/pinned_{grid}.npy")
    rows = []; Pstar = 0.0
    if os.path.exists(f"{OUT}/barrier_{grid}.json"):          # resume
        rows = load(f"barrier_{grid}.json")["rows"]
        if rows:
            n = np.load(f"{OUT}/cpath_{grid}_{len(rows)-1:03d}.npy"); Pstar = rows[-1]["Pstar"] + dP
    while Pstar <= Pmax + 1e-9:
        if len(rows) > 5:
            Fs = [r["Feff"] for r in rows]
            if max(Fs) > 0 and Fs[-1] < 0.6 * max(Fs) and int(np.argmax(Fs)) < len(Fs) - 4:
                break                                          # well past the fold on the saddle branch
        t = time.time()
        n, info = relax_constrained(n, lat, Pstar, K, dt=DT_OD[grid])
        X, M = centroid(n, lat)
        info.update(Pstar=Pstar, X=X, M=M, Q=hopf_charge(n, lat.h), wall=time.time() - t)
        rows.append(info)
        np.save(f"{OUT}/cpath_{grid}_{len(rows)-1:03d}.npy", n)
        print(f"  P*={Pstar:5.1f} P={info['P']:.3f} Feff={info['Feff']:.5f} E0={info['E0']:.5f} X={X:.4f} "
              f"M={M:.3f} Q={info['Q']:.3f} it={info['it']} res={info['res']:.1e} {info['wall']:.0f}s", flush=True)
        save(f"barrier_{grid}.json", dict(K=K, rows=rows))
        Pstar += dP



# ---------------- static analysis of the constrained path ----------------
def path_analysis(grid, nfit=3):
    """Fold analysis of F(P) = dE_0/dP along the constrained path. Returns dict with F_c, P_c, alpha
    (F ~ F_c - alpha (P - P_c)^2 near the maximum, FITTED quadratic on the points around the max), the
    barrier Delta E(F) = E_F(saddle) - E_F(min) evaluated on the path itself, and the collective-coordinate
    friction Gamma_P = <xi, G xi> and mass m_P = <xi, xi> with xi = dn/dP (finite differences, DERIVED)."""
    B = load(f"barrier_{grid}.json"); rows = B["rows"]
    P = np.array([r["P"] for r in rows]); F = np.array([r["Feff"] for r in rows]); E0 = np.array([r["E0"] for r in rows])
    i = int(np.argmax(F))
    sel = slice(max(i - nfit, 0), min(i + nfit + 1, len(P)))
    c2, c1, c0 = np.polyfit(P[sel], F[sel], 2)
    Pc = -c1 / (2 * c2); Fc = c0 - c1 ** 2 / (4 * c2); alpha = -c2
    # cubic check (asymmetry) on a wider window
    sel3 = slice(max(i - 2 * nfit, 0), min(i + 2 * nfit + 1, len(P)))
    cub = np.polyfit(P[sel3], F[sel3], 3).tolist()
    # collective-coordinate metric at the path point nearest P_c
    lat = make(grid)
    j = int(np.argmin(np.abs(P - Pc))); j0, j1 = max(j - 1, 0), min(j + 1, len(P) - 1)
    na = np.load(f"{OUT}/cpath_{grid}_{j0:03d}.npy"); nb_ = np.load(f"{OUT}/cpath_{grid}_{j1:03d}.npy")
    nm = np.load(f"{OUT}/cpath_{grid}_{j:03d}.npy")
    xi = tang((nb_ - na) / (P[j1] - P[j0]), nm); xi[:, lat.mask] = 0
    dv = lat.h ** 3
    GamP = float((xi * lat.G(xi)).sum() * dv); mP = float((xi * xi).sum() * dv)
    GamP_id = mP
    # barrier on the path: for each F below F_c, E_F(P) = E_0(P) - F P; min on P<P_c side, max on P>P_c side
    bar = []
    Pf = np.linspace(P.min(), P.max(), 4001)
    E0f = np.interp(Pf, P, E0)  # coarse; use cumulative integral of F instead (smoother, DERIVED dE0/dP = F)
    Fi = np.interp(Pf, P, F)
    E0i = E0[0] + np.concatenate([[0], np.cumsum(0.5 * (Fi[1:] + Fi[:-1]) * np.diff(Pf))])
    for frac in (0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.93, 0.95, 0.97, 0.98, 0.99):
        Fv = frac * Fc
        EF = E0i - Fv * Pf
        k = int(np.argmin(np.abs(Pf - Pc)))
        imin = int(np.argmin(EF[:k + 1])); imax = k + int(np.argmax(EF[k:]))
        bar.append((float(Fc - Fv), float(EF[imax] - EF[imin])))
    return dict(Fc=float(Fc), Pc=float(Pc), alpha=float(alpha), cubic=cub, imax=i, GamP_G=GamP, mP=mP,
                Xc=float(np.interp(Pc, P, [r["X"] for r in rows])), barrier=bar,
                E0_consistency=float(np.max(np.abs(np.interp(P, Pf, E0i) - E0))))


# ---------------- Hessian (lowest eigenvalues) ----------------
def hessian_lowest(n, lat, F, k=4, maxiter=400, tol=1e-5, seed=0):
    """Lowest eigenvalues of the Riemannian Hessian of E_F (density units = relaxation rates of the
    identity-metric gradient flow), tangent basis, interior sites only, internal-U(1) zero mode deflated."""
    from scipy.sparse.linalg import LinearOperator, lobpcg
    m = ~lat.mask; ns = int(m.sum())
    ax = np.zeros_like(n); ax[0] = 1.0
    alt = np.zeros_like(n); alt[1] = 1.0
    use = (np.abs(n[0]) > 0.9)[None]
    a = np.where(use, alt, ax)
    e1 = tang(a, n); e1 /= np.sqrt(dot(e1, e1)); e2 = cross(n, e1)
    _, _, _, _, _, g0 = lat.grad(n, F)
    ng = dot(n, g0)
    z = cross(np.stack([np.zeros_like(n[0]), np.zeros_like(n[0]), np.ones_like(n[0])]), n)
    zc = np.concatenate([dot(z, e1)[m], dot(z, e2)[m]]); zc /= np.linalg.norm(zc)

    def to3(u):
        v = np.zeros_like(n)
        v += u[:ns][None, :] * 0 if False else 0
        f1 = np.zeros(n.shape[1:]); f2 = np.zeros(n.shape[1:])
        f1[m] = u[:ns]; f2[m] = u[ns:]
        return f1[None] * e1 + f2[None] * e2

    def to2(v):
        return np.concatenate([dot(v, e1)[m], dot(v, e2)[m]])

    def mv(U):
        U = np.atleast_2d(U.T).T if U.ndim == 1 else U
        out = np.empty_like(U)
        for c in range(U.shape[1]):
            u = U[:, c]; v = to3(u)
            eps = 1e-4 / max(np.abs(v).max(), 1e-30)
            gp = lat.grad(n + eps * v, F)[5]; gm = lat.grad(n - eps * v, F)[5]
            Hv = (gp - gm) / (2 * eps) - ng[None] * v
            out[:, c] = to2(Hv) + 1.0 * zc * (zc @ u)
        return out

    def prec(U):
        U = np.atleast_2d(U.T).T if U.ndim == 1 else U
        out = np.empty_like(U)
        for c in range(U.shape[1]):
            v = to3(U[:, c])
            out[:, c] = to2(lat.Ginv(v)) / 4.0
        return out

    A = LinearOperator((2 * ns, 2 * ns), matvec=mv, matmat=mv, dtype=float)
    Mp = LinearOperator((2 * ns, 2 * ns), matvec=prec, matmat=prec, dtype=float)
    rng = np.random.default_rng(seed)
    X0 = rng.normal(size=(2 * ns, k))
    # seed one column with the x-translation mode d_x n
    dxn = (np.roll(n, -1, 1) - np.roll(n, 1, 1)) / (2 * lat.h)
    X0[:, 0] = to2(tang(dxn, n))
    w, V = lobpcg(A, X0, M=Mp, largest=False, tol=tol, maxiter=maxiter)
    o = np.argsort(w); w = w[o]; V = V[:, o]
    tx = to2(tang(dxn, n)); tx /= np.linalg.norm(tx)
    ov = [float(abs(tx @ (V[:, i] / np.linalg.norm(V[:, i])))) for i in range(k)]
    return w.tolist(), ov


def stage_hessian(grid):
    pa = path_analysis(grid)
    B = load(f"barrier_{grid}.json"); rows = B["rows"]
    lat = make(grid)
    Fc = pa["Fc"]; out = []
    # all path states with F_eff >= 0.6 F_c (both branches)
    for j, r in enumerate(rows):
        if r["Feff"] < 0.6 * Fc:
            continue
        n = np.load(f"{OUT}/cpath_{grid}_{j:03d}.npy")
        t = time.time()
        w, ov = hessian_lowest(n, lat, r["Feff"])
        branch = "min" if r["P"] < pa["Pc"] else "saddle"
        out.append(dict(j=j, P=r["P"], F=r["Feff"], branch=branch, eig=w, overlap_dxn=ov, wall=time.time() - t))
        print(f"  j={j} P={r['P']:.2f} F={r['Feff']:.5f} {branch}: eig={np.round(w,6)} ov={np.round(ov,3)} {time.time()-t:.0f}s", flush=True)
        save(f"hessian_{grid}.json", dict(path=pa, rows=out))


# ---------------- ramped dynamics ----------------
FMAX_OVER_FC = 1.5            # ASSUMED ramp end point (drive keeps rising 50% past threshold)
LEVELS = (0.3, 0.6)           # ASSUMED escape levels: X - X_c (hopfion ring radius ~1)
ETA = 0.01                    # ASSUMED underdamped friction (Q ~ omega0/eta >> 1 away from the fold)
DT_UD = {"A": 0.03, "B": 0.024}


def stage_ramp(regime, grid, Trs, start_mult=8.0, tag=""):
    pa = path_analysis(grid)
    B = load(f"barrier_{grid}.json"); rows = B["rows"]
    Fc, Xc = pa["Fc"], pa["Xc"]
    Fmax = FMAX_OVER_FC * Fc
    lat = make(grid)
    Fpath = np.array([r["Feff"] for r in rows]); Ppath = np.array([r["P"] for r in rows])
    for Tr in Trs:
        v = Fmax / Tr
        if regime == "od":
            mu = (pa["GamP_G"] ** 2 / (pa["alpha"] * v)) ** (1 / 3)      # Airy time, collective coordinate
            dt = DT_OD[grid]
        else:
            mu = (pa["mP"] ** 2 / (pa["alpha"] * v)) ** (1 / 5) * 3     # inertial time scale (rough)
            dt = DT_UD[grid]
        Fs = Fc - start_mult * v * mu
        cand = [j for j in range(len(rows)) if Ppath[j] < pa["Pc"] and Fpath[j] <= Fs]
        if Fs <= 0 or not cand:
            j0 = 0
        else:
            j0 = max(cand, key=lambda j: Fpath[j])
        n = np.load(f"{OUT}/cpath_{grid}_{j0:03d}.npy")
        F0 = max(Fpath[j0], 0.0)
        t = F0 / v                     # start time on the ramp clock (F(t) = v t)
        tth = Fc / v
        vel = np.zeros_like(n)
        hit = {L: None for L in LEVELS}
        ts = []; step = 0; wall = time.time()
        Xprev = None
        tmax = tth + 60 * mu + 4 * Tr * 0 + 2000
        while t < tmax:
            F = min(v * t, Fmax)
            E, E2, E4, Ep, P, g = lat.grad(n, F)
            gt = tang(g, n); gt[:, lat.mask] = 0
            if regime == "od":
                u = tang(lat.Ginv(-gt), n); u[:, lat.mask] = 0
                n = normalize(n + dt * u, lat)
            else:
                vel = vel + dt * (-gt - ETA * vel)
                vel[:, lat.mask] = 0
                n = normalize(n + dt * vel, lat)
                vel = tang(vel, n)
            t += dt; step += 1
            if step % 25 == 0:
                X, M = centroid(n, lat)
                ts.append((t - tth, F, X, M, E))
                for L in LEVELS:
                    if hit[L] is None and X - Xc >= L:
                        # linear interpolation between samples
                        if len(ts) > 1:
                            (t1, _, x1, _, _), (t2, _, x2, _, _) = ts[-2], ts[-1]
                            hit[L] = t1 + (Xc + L - x1) * (t2 - t1) / (x2 - x1)
                        else:
                            hit[L] = t - tth
                if all(hit[L] is not None for L in LEVELS):
                    break
        Q = hopf_charge(n, lat.h)
        rec = dict(regime=regime, grid=grid, Tr=Tr, v=v, Fc=Fc, Xc=Xc, Fmax=Fmax, F_start=F0, j0=j0, mu_est=mu,
                   start_mult=start_mult, dt=dt, eta=ETA if regime == "ud" else None,
                   D={str(L): hit[L] for L in LEVELS}, Q_end=Q, steps=step, wall=time.time() - wall,
                   series=ts[::max(1, len(ts) // 400)])
        fn = f"ramp_{regime}_{grid}_{Tr:g}{tag}.json"
        save(fn, rec)
        print(f"{regime} {grid} Tr={Tr:g} F0={F0:.4f} (Fc={Fc:.4f}) mu~{mu:.1f} D={rec['D']} Q={Q:.3f} "
              f"steps={step} wall={rec['wall']:.0f}s", flush=True)


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "validate":
        stage_validate(sys.argv[2])
    elif st == "barrier":
        stage_barrier(sys.argv[2])
    elif st == "hessian":
        stage_hessian(sys.argv[2])
    elif st == "path":
        print(json.dumps(path_analysis(sys.argv[2]), indent=1))
    elif st == "ramp":
        tag = os.environ.get("TAG", ""); sm = float(os.environ.get("START_MULT", "8"))
        stage_ramp(sys.argv[2], sys.argv[3], [float(x) for x in sys.argv[4:]], start_mult=sm, tag=tag)
