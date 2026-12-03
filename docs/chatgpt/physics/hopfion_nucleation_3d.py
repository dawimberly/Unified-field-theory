#!/usr/bin/env python3
"""3D hopfion nucleation test in the Skyrme-Faddeev model (2026-12-02).

Question (Dan): can random fluctuation pile-ups tie into hopfion knots (Hopf charge
Q != 0), and does the angle-cone gate change how often?

Model (CITED Sutcliffe arXiv:0705.1468 eq. 2.1):
  E = 1/(32 pi^2 sqrt2) * int [ d_i n . d_i n + 1/2 (d_i n x d_j n).(d_i n x d_j n) ] d^3x,  |n| = 1,
  n -> e3 at infinity; Q=1 soliton energy 1.204 (Table 1; dx=0.1 on 151^3, Dirichlet).
Hopf charge (CITED Battye-Sutcliffe hep-th/9808129 eq. 2): Q = (1/4pi^2) int F ^ A, F = n^* omega.
  Vector form used here (DERIVED): b_i = 1/2 eps_ijk n.(d_j n x d_k n) (area form of total 4pi), curl a = b
  (Coulomb gauge via FFT). Whitehead's integral with the NORMALIZED area form F/4pi gives Q = (1/16pi^2) int a.b;
  B-S's 1/(4pi^2) corresponds to a differently normalized omega. Checked on the A_{1,1} ansatz (exact Q = 1):
  overall sign chosen so A_{1,1} gives +1.
Numerics (ASSUMED choices, fixed before the production runs): forward differences for the sigma term;
Skyrme term is a four-corner (forward/backward) average of |a_i x a_j|^2 — central and forward-only
stencils let the Q=1 soliton unwind through grid-scale modes those stencils do not see (lattice E4
fell while spectral E4 rose). Hopf density b uses spectral (FFT) derivatives; the Coulomb-gauge
potential is also solved by FFT. Dirichlet n = e3 on the outer two layers. Arrested Newton flow
(CITED Battye-Sutcliffe: kinetic energy removed when the potential energy rises), with rejected
uphill steps and an adaptive dt. numpy only, fixed seeds.
Labels: DERIVED, ASSUMED, CITED, FITTED, UNVERIFIED.
Usage:
  python3 hopfion_nucleation_3d.py validate | nucleation | inject | cone | all
JSON checkpoints are written to $OUTDIR (default /tmp/hopf).
"""
import sys, time, math, json
import numpy as np

NORM = 1.0 / (32 * math.pi ** 2 * math.sqrt(2))
E1_PUBLISHED = 1.204          # CITED Sutcliffe 0705.1468 Table 1, Q=1 (A_{1,1})
VK_C = (3 / 16) ** (3 / 8)    # CITED proven bound constant c ~ 0.534 (E >= c Q^{3/4}); Ward conjecture c = 1


def roll(a, s, ax):
    return np.roll(a, s, axis=ax)


def cross(a, b):
    return np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


def dot(a, b):
    return (a * b).sum(0)


def energy_grad(n, h):
    """Return (E normalized, functional gradient dE/dn (unnormalized density units), energy density)."""
    # sigma term, forward differences
    g = np.zeros_like(n)
    e2 = np.zeros(n.shape[1:])
    for i in range(3):
        d = (roll(n, -1, i + 1) - n) / h
        e2 += dot(d, d)
        g += -2 * (roll(n, -1, i + 1) - 2 * n + roll(n, 1, i + 1)) / h ** 2
    # Skyrme term: sum_{i<j} |a_i x a_j|^2, averaged over the 4 plaquette corners (forward/backward
    # differences in each direction). History (see doc): central differences, and forward-only
    # differences, both let the flow unwind the Q=1 soliton through grid-scale modes that those
    # stencils do not see (the lattice E4 fell while the spectral E4 rose ~5x). The corner average
    # closes that loophole.
    Dp = [(roll(n, -1, i + 1) - n) / h for i in range(3)]
    Dm = [(n - roll(n, 1, i + 1)) / h for i in range(3)]
    e4 = np.zeros(n.shape[1:])
    for i in range(3):
        for j in range(i + 1, 3):
            for si, A in ((1, Dp[i]), (-1, Dm[i])):
                for sj, B in ((1, Dp[j]), (-1, Dm[j])):
                    AA, BB, AB = dot(A, A), dot(B, B), dot(A, B)
                    e4 += 0.25 * (AA * BB - AB ** 2)
                    GA = 0.5 * (BB * A - AB * B)     # d(0.25|AxB|^2)/dA
                    GB = 0.5 * (AA * B - AB * A)
                    for s_, G, ax in ((si, GA, i), (sj, GB, j)):
                        if s_ == 1:
                            g += (roll(G, 1, ax + 1) - G) / h
                        else:
                            g += (G - roll(G, -1, ax + 1)) / h
    dens = e2 + e4
    energy_grad.parts = (NORM * e2.sum() * h ** 3, NORM * e4.sum() * h ** 3)
    return NORM * dens.sum() * h ** 3, g, dens * NORM


def hopf_charge(n, h):
    """Spectral (FFT) derivatives for b; central differences converge slowly (Q=0.85/0.91/0.96 on the
    A_{1,1} ansatz at dx=0.2/0.15/0.1) while the spectral version gives 1.000 at all three."""
    N = n.shape[1]
    kk1 = 2 * np.pi * np.fft.fftfreq(N, d=h)
    nh = np.fft.fftn(n, axes=(1, 2, 3))
    a = []
    for i in range(3):
        sh = [1, 1, 1]; sh[i] = N
        a.append(np.real(np.fft.ifftn(1j * kk1.reshape(sh) * nh, axes=(1, 2, 3))))
    # b_i = 1/2 eps_ijk n.(a_j x a_k) = n.(a_j x a_k) for cyclic (i,j,k)
    b = np.stack([dot(n, cross(a[1], a[2])), dot(n, cross(a[2], a[0])), dot(n, cross(a[0], a[1]))])
    N = n.shape[1]
    k = 2 * np.pi * np.fft.fftfreq(N, d=h)
    K = np.meshgrid(k, k, k, indexing="ij")
    k2 = K[0] ** 2 + K[1] ** 2 + K[2] ** 2
    k2[0, 0, 0] = 1.0
    bh = np.stack([np.fft.fftn(b[i]) for i in range(3)])
    meanb = [float(b[i].mean()) for i in range(3)]
    bh[:, 0, 0, 0] = 0
    # a_hat = i k x b_hat / k^2
    ah = 1j * cross(np.stack(K), bh) / k2
    av = np.stack([np.real(np.fft.ifftn(ah[i])) for i in range(3)])
    Q = -(av * b).sum() * h ** 3 / (16 * math.pi ** 2)   # Whitehead, normalized area form; sign: A_{1,1} -> +1
    return float(Q), meanb


def clamp_boundary(n, w=2):
    n[:, :w] = 0; n[:, -w:] = 0; n[:, :, :w] = 0; n[:, :, -w:] = 0; n[:, :, :, :w] = 0; n[:, :, :, -w:] = 0
    for sl in ((slice(None), slice(0, w)), (slice(None), slice(-w, None))):
        pass
    mask = np.zeros(n.shape[1:], bool)
    mask[:w] = mask[-w:] = True; mask[:, :w] = mask[:, -w:] = True; mask[:, :, :w] = mask[:, :, -w:] = True
    n[2][mask] = 1.0
    return n, mask


def relax(n, h, steps, dt, mask, log_every=0, label=""):
    """Arrested Newton flow on S^2 with Dirichlet mask. Returns n and history."""
    v = np.zeros_like(n)
    dtmax = dt
    E, g, _ = energy_grad(n, h)
    hist = []
    for s in range(steps):
        gt = g - dot(g, n) * n          # tangent projection
        gt[:, mask] = 0
        v = v - dt * gt
        v = v - dot(v, n) * n
        m = n + dt * v
        m /= np.sqrt(dot(m, m))
        m[:, mask] = 0; m[2][mask] = 1.0
        En, gn, _ = energy_grad(m, h)
        if En > E:
            # arrest: remove kinetic energy, reject the step, shrink the step (strictly monotone descent)
            v[:] = 0
            dt *= 0.7
        else:
            n, E, g = m, En, gn
            dt = min(dt * 1.02, dtmax)
        if log_every and (s + 1) % log_every == 0:
            Q, _ = hopf_charge(n, h)
            hist.append((s + 1, E, Q))
            if label:
                print(f"    {label} step {s+1}: E={E:.4f} Q={Q:+.3f}", flush=True)
    return n, hist


def hopfion_ansatz(N, h, R=1.5, profile="linear"):
    """CITED Sutcliffe/B-S rational-map construction for A_{1,1}: Z1=(x1+ix2) sin f/r, Z2=cos f + i x3 sin f/r, W=Z1/Z2.
    Profile: CITED Sutcliffe 0705.1468 uses the linear f = pi (L - r)/L for r<=L (L = half box), else 0.
    profile="exp" gives f = pi exp(-r/R) (ASSUMED; too sharp at the core on our grids, see doc)."""
    x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    r = np.sqrt(X ** 2 + Y ** 2 + Z ** 2) + 1e-12
    if profile == "exp":
        f = np.pi * np.exp(-r / R)
    else:
        L = R
        f = np.where(r < L, np.pi * (L - r) / L, 0.0)
    Z1 = (X + 1j * Y) * np.sin(f) / r
    Z2 = np.cos(f) + 1j * Z * np.sin(f) / r
    W = Z1 / np.where(np.abs(Z2) < 1e-14, 1e-14, Z2)
    den = 1 + np.abs(W) ** 2
    n = np.stack([2 * W.real / den, 2 * W.imag / den, (1 - np.abs(W) ** 2) / den])
    return n


def energy_spectral(n, h):
    """Independent check: E2, E4 with FFT (spectral) derivatives. Grid-scale artefacts show up as a mismatch."""
    N = n.shape[1]
    k = 2 * np.pi * np.fft.fftfreq(N, d=h)
    a = []
    nh = np.fft.fftn(n, axes=(1, 2, 3))
    for i in range(3):
        sh = [1, 1, 1]; sh[i] = N
        a.append(np.real(np.fft.ifftn(1j * k.reshape(sh) * nh, axes=(1, 2, 3))))
    e2 = sum(dot(x, x) for x in a)
    e4 = 0
    for i in range(3):
        for j in range(i + 1, 3):
            c = cross(a[i], a[j]); e4 = e4 + dot(c, c)
    return NORM * e2.sum() * h ** 3, NORM * e4.sum() * h ** 3


def validate(cases=((48, 0.2), (64, 0.15), (80, 0.15), (96, 0.125)), steps=700, L0=2.3):
    print("=== 1. Validation: relax A_{1,1} (Q=1) ansatz, compare with Sutcliffe E_1 = 1.204 ===")
    out = []
    for N, h in cases:
        n = hopfion_ansatz(N, h, L0, "linear")
        n, mask = clamp_boundary(n)
        E0, _, _ = energy_grad(n, h)
        Q0, _ = hopf_charge(n, h)
        t = time.time()
        n, hist = relax(n, h, steps, dt=0.1 * h, mask=mask, log_every=100)
        E, _, _ = energy_grad(n, h)
        E2, E4 = energy_grad.parts
        Q, mb = hopf_charge(n, h)
        S2, S4 = energy_spectral(n, h)
        print(f"  N={N}^3 dx={h} box=+-{N*h/2:.1f}: initial E={E0:.3f} Q={Q0:+.3f} -> relaxed E={E:.4f} "
              f"(E2={E2:.3f}, E4={E4:.3f}; spectral E={S2+S4:.4f}) Q={Q:+.3f}  E/E1_pub={E/E1_PUBLISHED:.3f}  "
              f"[{time.time()-t:.0f}s] hist={[(a, round(b,4), round(c,3)) for a,b,c in hist]}", flush=True)
        out.append(dict(N=N, h=h, E=E, E2=E2, E4=E4, Es=S2 + S4, Q=Q, Q0=Q0, hist=hist))
    return out


def grf_vec(N, h, spec, k0, rng, cone_deg=90.0):
    k = 2 * np.pi * np.fft.fftfreq(N, d=h)
    K = np.meshgrid(k, k, k, indexing="ij")
    kk = np.sqrt(K[0] ** 2 + K[1] ** 2 + K[2] ** 2)
    if spec == "gaussian":
        P = np.exp(-kk ** 2 / (2 * k0 ** 2))
    else:  # narrowband shell
        P = np.exp(-(kk - k0) ** 2 / (2 * (0.15 * k0) ** 2))
    P[0, 0, 0] = 0
    if cone_deg < 90:
        cosang = np.abs(K[2]) / np.where(kk == 0, 1, kk)
        P = P * (cosang >= math.cos(math.radians(cone_deg)))
    v = []
    for c in range(3):
        w = rng.standard_normal((N, N, N))
        f = np.real(np.fft.ifftn(np.fft.fftn(w) * np.sqrt(P)))
        v.append(f)
    v = np.stack(v)
    return v, P


def seed_field(N, h, sigma, spec, k0, rng, cone_deg=90.0, renorm=True):
    """renorm=True: noise rescaled to unit rms after the cone (pure geometry test).
    renorm=False: the cone removes power, rms^2 = f (fraction of spectral power kept) - this is the Task-2
    'gate' reading where the gate cuts the incoming fluctuation power."""
    v, P = grf_vec(N, h, spec, k0, rng, cone_deg)
    f = 1.0
    if cone_deg < 90:
        k = 2 * np.pi * np.fft.fftfreq(N, d=h)
        K = np.meshgrid(k, k, k, indexing="ij")
        kk = np.sqrt(K[0] ** 2 + K[1] ** 2 + K[2] ** 2)
        Pfull = np.exp(-kk ** 2 / (2 * k0 ** 2)) if spec == "gaussian" else np.exp(-(kk - k0) ** 2 / (2 * (0.15 * k0) ** 2))
        Pfull[0, 0, 0] = 0
        f = float(P.sum() / Pfull.sum())
    v /= v.std()
    if not renorm:
        v *= math.sqrt(f)
    x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    L = N * h / 2
    taper = np.prod([np.clip((L - np.abs(c)) / 1.5, 0, 1) for c in (X, Y, Z)], axis=0)  # ASSUMED 1.5-unit taper
    n = np.stack([np.zeros_like(X), np.zeros_like(X), np.ones_like(X)]) + sigma * taper * v
    n /= np.sqrt(dot(n, n))
    seed_field.f = f
    return n


def count_lumps(dens, thr):
    """Connected components of dens > thr (6-neighbour, periodic wrap ignored: boundary is vacuum)."""
    m = dens > thr
    lab = np.where(m, np.arange(m.size).reshape(m.shape), -1).astype(np.int64)
    big = np.iinfo(np.int64).max
    cur = np.where(m, lab, big)
    while True:
        new = cur.copy()
        for ax in range(3):
            for s in (1, -1):
                nb = np.roll(cur, s, axis=ax)
                new = np.where(m, np.minimum(new, nb), big)
        if np.array_equal(new, cur):
            break
        cur = new
    labs = np.unique(cur[m])
    lumps = []
    for l in labs:
        sel = cur == l
        lumps.append(int(sel.sum()))
    return lumps, cur


def run_one(N, h, sigma, spec, k0, seed, cone_deg, steps, dt, renorm=True):
    rng = np.random.default_rng(seed)
    n = seed_field(N, h, sigma, spec, k0, rng, cone_deg, renorm)
    f = seed_field.f
    n, mask = clamp_boundary(n)
    E0, _, _ = energy_grad(n, h)
    Q0, mb0 = hopf_charge(n, h)
    a = [(roll(n, -1, i + 1) - roll(n, 1, i + 1)) / (2 * h) for i in range(3)]
    b2 = float(np.mean(dot(n, cross(a[1], a[2])) ** 2 + dot(n, cross(a[2], a[0])) ** 2 + dot(n, cross(a[0], a[1])) ** 2))
    south = float(np.mean(n[2] < -0.9))       # fraction of volume near the south pole (needed to cover S^2)
    n, hist = relax(n, h, steps, dt, mask, log_every=steps // 6)
    E, _, dens = energy_grad(n, h)
    Q, mb = hopf_charge(n, h)
    lumps, _ = count_lumps(dens, 0.05 * dens.max() if dens.max() > 1e-6 else 1.0)
    # lifetime proxy: first logged flow time at which |Q| < 0.5 (gradient-flow time, not physical time)
    life = None
    for st, e_, q_ in hist:
        if abs(q_) < 0.5:
            life = st * dt; break
    return dict(sigma=sigma, spec=spec, k0=k0, seed=seed, cone=cone_deg, renorm=renorm, f=f, E0=E0, Q0=Q0,
                b2=b2, south=south, E=E, Q=Q, hist=hist, lumps=len(lumps), life=life)


def _job(args):
    import os
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    return run_one(*args)


def nucleation(N=48, h=0.2, steps=600, seeds=tuple(range(1, 9)), procs=6):
    """Step 2: random noise around the vacuum, damped (arrested-Newton) flow, count what survives."""
    import multiprocessing as mp
    jobs = []
    for spec, k0 in (("gaussian", 2.0), ("gaussian", 1.0), ("shell", 2.0)):
        for sigma in (0.5, 1.0, 2.0, 4.0):
            for sd in seeds:
                jobs.append((N, h, sigma, spec, k0, 1000 * int(10 * sigma) + 10 * int(k0) + sd, 90.0, steps, 0.1 * h))
    with mp.get_context("fork").Pool(procs) as pool:
        res = pool.map(_job, jobs)
    return res


def cone_gate(N=48, h=0.2, steps=600, seeds=tuple(range(1, 9)), sigma=2.0, procs=6):
    """Step 3: restrict k to a double cone about z (half-angles 15/30/60/90 deg), both readings of the gate."""
    import multiprocessing as mp
    jobs = []
    for renorm in (True, False):
        for cone in (15.0, 30.0, 60.0, 90.0):
            for sd in seeds:
                jobs.append((N, h, sigma, "gaussian", 2.0, 7000 + sd, cone, steps, 0.1 * h, renorm))
    with mp.get_context("fork").Pool(procs) as pool:
        res = pool.map(_job, jobs)
    return res


def _inject(args):
    N, h, sigma, k0, seed, steps = args
    rng = np.random.default_rng(seed)
    v, P = grf_vec(N, h, "gaussian", k0, rng)
    v /= v.std()
    x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    L = N * h / 2
    taper = np.prod([np.clip((L - np.abs(c)) / 1.5, 0, 1) for c in (X, Y, Z)], axis=0)
    n = hopfion_ansatz(N, h, 2.3, "linear") + sigma * taper * v
    n /= np.sqrt(dot(n, n))
    n, mask = clamp_boundary(n)
    Q0, _ = hopf_charge(n, h)
    E0, _, _ = energy_grad(n, h)
    n, hist = relax(n, h, steps, 0.1 * h, mask, log_every=steps // 6)
    E, _, _ = energy_grad(n, h)
    Q, _ = hopf_charge(n, h)
    return dict(sigma=sigma, k0=k0, seed=seed, Q0=Q0, E0=E0, Q=Q, E=E, hist=hist)


def injection_control(N=48, h=0.2, steps=600, procs=3):
    """Control: put the validated Q=1 hopfion INTO the same noise. If the flow keeps it, the null result in
    step 2 is about nucleation, not about the code destroying knots."""
    import multiprocessing as mp
    jobs = [(N, h, s, k0, 9000 + sd, steps) for k0 in (1.0, 2.0) for s in (0.5, 1.0, 2.0) for sd in (1, 2)]
    with mp.get_context("fork").Pool(procs) as pool:
        res = pool.map(_inject, jobs)
    for r in res:
        print(f"   k0={r['k0']} sigma={r['sigma']} seed={r['seed']}: Q0={r['Q0']:+.3f} E0={r['E0']:.2f} -> "
              f"Q={r['Q']:+.3f} E={r['E']:.4f}", flush=True)
    return res


def summarize(res, keys):
    import collections
    groups = collections.OrderedDict()
    for r in res:
        groups.setdefault(tuple(r[k] for k in keys), []).append(r)
    rows = []
    for g, rs in groups.items():
        Q0 = np.array([abs(r["Q0"]) for r in rs]); Qf = np.array([r["Q"] for r in rs])
        surv = [r for r in rs if abs(r["Q"]) > 0.5]
        rows.append(dict(key=g, n=len(rs), b2=np.mean([r["b2"] for r in rs]), south=np.mean([r["south"] for r in rs]),
                         Q0abs=Q0.mean(), E0=np.mean([r["E0"] for r in rs]), Qf=[round(float(q), 2) for q in Qf],
                         Ef=[round(float(r["E"]), 3) for r in rs], surv=len(surv),
                         lumps=[r["lumps"] for r in rs], life=[r["life"] for r in rs], f=rs[0]["f"]))
        print("  ", g, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in rows[-1].items() if k != "key"}, flush=True)
    return rows


def _jsonable(o):
    if isinstance(o, dict):
        return {k: _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o


def checkpoint(name, obj):
    """Write stage results as JSON (OUTDIR env var, default /tmp/hopf) so a stage is never lost."""
    import json, os
    d = os.environ.get("OUTDIR", "/tmp/hopf")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, name + ".json"), "w") as fh:
        json.dump(_jsonable(obj), fh, indent=1)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("validate", "all"):
        checkpoint("validation", validate())
    if mode in ("nucleation", "all"):
        print("=== 2. Nucleation from random noise (48^3, dx=0.2, box +-4.8) ===", flush=True)
        t = time.time()
        res = nucleation()
        print(f"  [{time.time()-t:.0f}s]")
        summarize(res, ("spec", "k0", "sigma"))
        checkpoint("nucleation", res)
    if mode in ("inject", "all"):
        print("=== 2b. Injection control (Q=1 hopfion + noise) ===", flush=True)
        checkpoint("injection", injection_control())
    if mode in ("cone", "all"):
        print("=== 3. Angle-cone gate (gaussian k0=2, sigma=2) ===", flush=True)
        t = time.time()
        res = cone_gate()
        print(f"  [{time.time()-t:.0f}s]")
        summarize(res, ("renorm", "cone"))
        checkpoint("cone", res)
