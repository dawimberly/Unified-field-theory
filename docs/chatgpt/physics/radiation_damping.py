#!/usr/bin/env python3
"""PHY-105 (PRELIMINARY): radiation damping of the knot's rotor (internal-phase libration) mode in full
second-order Skyrme-Faddeev dynamics with the Lorentz-invariant kinetic term (Krusch-Speight hep-th/0503067 eq 5.1 form,
CITED as used in rotor_spectrum.py / PHY-100), DMI kappa = 0.5, Zeeman M = 1 (both ASSUMED, as PHY-87).

Lagrangian (unnormalised density, c = 1):  L = t(n, v) - e(n),  v = n_t
  t = |v|^2 (1 + sum_i |d_i n|^2) - sum_i (v.d_i n)^2         (= |v|^2 + sum_i |v x d_i n|^2 for v perp n)
  e = |grad n|^2 + 1/2 |d_i n x d_j n|^2 + kappa n.curl n + M (1-n3)/2     (spin_orbit_locking.Model, DERIVED there)
Hamiltonian form (DERIVED): p = dt/dv = 2 M(n) v,  dp/dt = (dT/dn)|_v - de/dn - sigma(x) p,  projected on T_n S^2.
 (dT/dn)|_v = -sum_i D_i W_i,  W_i = 2|v|^2 D_i n - 2 (v.D_i n) v   (central differences, D^T = -D).
QUART=0 drops the quartic kinetic piece (sigma-model kinetic only) as a control.
Sponge sigma(x) = S0 * ((d - (Lin - W))/W)^2 for distance d (max-norm) beyond Lin - W, Lin = interior half-width (ASSUMED shape).
Linear waves about e3 (DERIVED, PHY-87 note): omega^2 = k^2 -/+ kappa k_z + M/4  ->  gap omega_g = sqrt(M - kappa^2)/2.
Kick: v0 = Om0 * (e3 x n0) (internal rotation rate Om0); observable c(t) = arg sum (n1+i n2) e^{-i phi} (as PHY-87).
usage: radiation_damping.py run <tag> <N> <h> <S0> <W> <Om0> <tmax> [QUART=1]   |  report
"""
import sys, os, math, json, time, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
H = S.H
OUT = "/workspace/uft-work/runs/rad"; os.makedirs(OUT, exist_ok=True)
KAPPA, MZ = 0.5, 1.0
OMG = math.sqrt(MZ - KAPPA ** 2) / 2


def Dn(f, h):
    return [(np.roll(f, -1, ax + 1) - np.roll(f, 1, ax + 1)) / (2 * h) for ax in range(3)]


def Dsc(f, h, ax):
    return (np.roll(f, -1, ax + 1) - np.roll(f, 1, ax + 1)) / (2 * h)


def get_base(N, h):
    """Base minimiser on an N,h lattice: grid A file directly, otherwise resample from A and relax (free)."""
    lat = H.Lattice(N, h, U0=0.0, w=1.0, ell2=0.25, xd=3.0); mod = S.Model(lat, KAPPA)
    n0 = np.load(os.path.join(S.OUT, "base_A_k0.5.npy"))
    if (N, h) == (51, 0.20):
        return lat, mod, n0
    f = os.path.join(OUT, f"base_{N}_{h:g}.npy")
    if os.path.exists(f):
        return lat, mod, np.load(f)
    from scipy.ndimage import map_coordinates
    xd = (np.arange(N) - (N - 1) / 2) * h; idx = xd / 0.20 + 25
    I, J, K = np.meshgrid(idx, idx, idx, indexing="ij")
    out = np.stack([map_coordinates(n0[c], [I, J, K], order=1, mode="nearest") for c in range(3)])
    out = H.normalize(out, lat)
    out, *_ = S.relax(out, mod, None, tol=2e-5, maxit=int(os.environ.get("RELAX_IT", "3000")), dt=0.02 * (h / 0.2) ** 2, log=500)
    np.save(f, out); return lat, mod, out


def run(tag, N, h, S0, W, Om0, tmax, quart=True, dt=None):
    lat, mod, n = get_base(N, h)
    n = n.copy(); dv = h ** 3; dt = dt or 0.4 * h * 0.25 / 0.2 * 0.4  # ~0.02 at h=0.2 (ASSUMED, energy-checked)
    x = (np.arange(N) - (N - 1) / 2) * h; X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    Lin = x[-1 - H.WCLAMP]; d = np.maximum(np.maximum(abs(X), abs(Y)), abs(Z))
    sig = np.where(d > Lin - W, S0 * ((d - (Lin - W)) / W) ** 2, 0.0) if W > 0 else np.zeros_like(X)
    r = np.sqrt(X ** 2 + Y ** 2 + Z ** 2); core = r < 2.5
    c0 = mod.c(n)
    v = np.zeros_like(n); v[0] = -Om0 * n[1]; v[1] = Om0 * n[0]; v[:, lat.mask] = 0

    def Mmul(n, v, dn):
        if not quart:
            return v.copy()
        S2 = sum((a * a).sum(0) for a in dn)
        out = (1 + S2) * v
        for a in dn:
            out -= (v * a).sum(0) * a
        return out

    def solveM(n, p2, dn):
        if not quart:
            return H.tang(p2, n)
        S2 = sum((a * a).sum(0) for a in dn)
        A = np.zeros(n.shape[1:] + (3, 3))
        for i in range(3):
            A[..., i, i] = 1 + S2
        for a in dn:
            A -= np.einsum("i...,j...->...ij", a, a)
        nn = np.einsum("i...,j...->...ij", n, n)
        P = np.eye(3) - nn
        A = P @ A @ P + nn
        sol = np.linalg.solve(A, np.moveaxis(H.tang(p2, n), 0, -1)[..., None])[..., 0]
        return np.moveaxis(sol, -1, 0)

    def dTdn(n, v, dn):
        if not quart:
            return np.zeros_like(n)
        v2 = (v * v).sum(0); out = np.zeros_like(n)
        for ax, a in enumerate(dn):
            Wi = 2 * v2 * a - 2 * (v * a).sum(0) * v
            out -= Dsc(Wi, h, ax)
        return out

    dn = Dn(n, h); p = 2 * Mmul(n, v, dn)
    hist = []; t0 = time.time(); steps = int(round(tmax / dt)); cprev = c0; cun = 0.0
    for s in range(steps + 1):
        if s % 10 == 0:
            E, parts, g = mod.eg(n)
            tk = (v * Mmul(n, v, dn)).sum(0)
            cn = mod.c(n); cun += S.wrap(cn - cprev); cprev = cn
            Ek = tk.sum() * dv; Ec = (tk[core].sum()) * dv
            hist.append([s * dt, cun, S.NORM * (E + Ek), S.NORM * Ek, S.NORM * Ec])
        else:
            E, parts, g = mod.eg(n)
        F = dTdn(n, v, dn) - g - sig * p
        p = H.tang(p + dt * F, n); p[:, lat.mask] = 0
        v = solveM(n, p / 2, dn); v[:, lat.mask] = 0
        n = H.normalize(n + dt * v, lat); p = H.tang(p, n); dn = Dn(n, h)
        v = solveM(n, p / 2, dn); v[:, lat.mask] = 0
        if s % 2000 == 0 or s == steps:
            json.dump(dict(tag=tag, N=N, h=h, S0=S0, W=W, Om0=Om0, quart=quart, dt=dt, Lin=Lin, omega_gap=OMG,
                           hist=hist, done=(s == steps)), open(os.path.join(OUT, f"{tag}.json"), "w"))
            print(f"{tag} t={s*dt:.1f} c={math.degrees(cun):.2f} H={hist[-1][2]:.6f} ({time.time()-t0:.0f}s)", flush=True)


def analyse(o):
    h = np.array(o["hist"]); t, c, Ht = h[:, 0], h[:, 1], h[:, 2]
    # drop first period-ish transient? keep all; detrend with running mean over the fit window
    y = c - np.mean(c[len(c) // 4:])
    # zero crossings -> frequency
    zc = np.where(np.diff(np.sign(y)) != 0)[0]
    tz = t[zc] - y[zc] * (t[zc + 1] - t[zc]) / (y[zc + 1] - y[zc])
    om = math.pi / np.median(np.diff(tz)) if len(tz) > 3 else float("nan")
    # peak amplitudes between crossings
    pk_t, pk_a = [], []
    for a, b in zip(zc[:-1], zc[1:]):
        seg = slice(a + 1, b + 1); j = a + 1 + int(np.argmax(abs(y[seg])))
        pk_t.append(t[j]); pk_a.append(abs(y[j]))
    pk_t, pk_a = np.array(pk_t), np.array(pk_a)
    gam = float("nan"); gam_lo = gam_hi = float("nan")
    if len(pk_a) >= 4:
        A = np.vstack([np.ones_like(pk_t), pk_t]).T
        coef, res, *_ = np.linalg.lstsq(A, np.log(pk_a), rcond=None)
        gam = -coef[1]
        # first half vs second half (amplitude dependence / systematic)
        m = len(pk_a) // 2
        if m >= 2:
            gam_lo = -np.polyfit(pk_t[:m], np.log(pk_a[:m]), 1)[0]
            gam_hi = -np.polyfit(pk_t[m:], np.log(pk_a[m:]), 1)[0]
    Edec = (Ht[0] - Ht[-1]) / Ht[0] if Ht[0] else float("nan")
    return dict(omega=om, gamma=gam, gamma_first=gam_lo, gamma_second=gam_hi, n_peaks=len(pk_a),
                amp0=float(pk_a[0]) if len(pk_a) else float("nan"), amp_end=float(pk_a[-1]) if len(pk_a) else float("nan"),
                H0=float(Ht[0]), Hend=float(Ht[-1]), tmax=float(t[-1]))


def report():
    L = ["PHY-105 radiation damping of the rotor mode -- PRELIMINARY (coarse grids only)",
         f"DERIVED linear gap omega_g = sqrt(M - kappa^2)/2 = {OMG:.4f} (M=1, kappa=0.5)",
         "eta_eff := 2 gamma (amplitude ~ exp(-gamma t)); Q := omega/(2 gamma) = omega/eta_eff. PHY-87 ASSUMED eta = 0.2 at omega0 ~ 0.6 (Q ~ 3).",
         "FITTED: omega from zero crossings, gamma from log peak amplitudes (all peaks; first/second half separately).", ""]
    rows = []
    for f in sorted(glob.glob(os.path.join(OUT, "*.json"))):
        o = json.load(open(f))
        if "hist" not in o:
            continue
        a = analyse(o); a.update({k: o[k] for k in ("tag", "N", "h", "S0", "W", "Om0", "quart", "Lin")}); a["done"] = o["done"]
        rows.append(a)
        Q = a["omega"] / (2 * a["gamma"]) if a["gamma"] > 0 else float("inf")
        L.append(f"{a['tag']:>14s} N={a['N']} h={a['h']} box+-{a['Lin']:.2f} S0={a['S0']} W={a['W']} Om0={a['Om0']} quart={int(a['quart'])} "
                 f"done={a['done']} tmax={a['tmax']:.0f}: omega={a['omega']:.4f} (omega/omega_g={a['omega']/OMG:.3f}) "
                 f"gamma={a['gamma']:.2e} [1st {a['gamma_first']:.2e}, 2nd {a['gamma_second']:.2e}] eta_eff={2*a['gamma']:.2e} Q={Q:.3g} "
                 f"amp {math.degrees(a['amp0']):.2f}->{math.degrees(a['amp_end']):.2f} deg, H {a['H0']:.6f}->{a['Hend']:.6f}")
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "radiation_damping_results.txt"), "w").write("\n".join(L) + "\n")
    json.dump(rows, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "radiation_damping_results.json"), "w"), indent=1)
    print("\n".join(L))


if __name__ == "__main__":
    if sys.argv[1] == "run":
        tag, N, h, S0, W, Om0, tmax = sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7]), float(sys.argv[8])
        quart = os.environ.get("QUART", "1") == "1"
        run(tag, N, h, S0, W, Om0, tmax, quart, dt=float(os.environ["DT"]) if "DT" in os.environ else None)
    else:
        report()
