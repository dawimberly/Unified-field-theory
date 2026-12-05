#!/usr/bin/env python3
"""Stage 2 of the emergent-EM test (2026-12-04, PHY-69): compact U(1) lattice gauge theory in 3+1D
as the stand-in for a 'condensed vortex-string' (string-net) phase of Dan's medium.

Model (ASSUMED): Wilson action S = beta * sum_P (1 - cos theta_P), theta on links of an L^4 periodic
lattice (Euclidean Monte Carlo), and the corresponding classical Hamiltonian lattice theory in 3+1D
real time, H = sum_l E_l^2/2 + sum_p (1 - cos B_p) (g = 1).
 (1) photon:   linearised spectrum (diagonalise lattice curl-curl) + real-time classical simulation
 (2) force:    Wilson loops W(R,T) -> V(R), Creutz ratios; Coulomb (beta > beta_c) vs linear (beta < beta_c)
 (3) coupling: alpha_R from V(R) = A - alpha_R * 4 pi G_L(R) + sigma R (G_L = periodic lattice Green fn)
               vs bare 1/(4 pi beta); DeGrand-Toussaint monopole density
Labels: DERIVED / ASSUMED / CITED (fetched 2026-12-04, see doc) / FITTED (none tuned) / UNVERIFIED.
Usage: string_net_photon_test.py mc --L 8 --beta 1.3 [--nmeas N] | linear | realtime --N 16 --amp A | report
Checkpoints: /tmp/em2
"""
import numpy as np, json, os, sys, time, argparse

OUT = os.environ.get("EM2_OUT", "/tmp/em2")
TP = 2 * np.pi


def save(name, obj):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, name)
    with open(p + ".tmp", "w") as f:
        json.dump(obj, f, default=float)
    os.replace(p + ".tmp", p)


def wrap(a):
    return (a + np.pi) % TP - np.pi


# ------------------------------------------------------------------ 4D Monte Carlo
def sh(a, mu, n=1):
    """a(x + n mu) (periodic)."""
    return np.roll(a, -n, axis=mu)


def plaq(th, mu, nu):
    return th[mu] + sh(th[nu], mu) - sh(th[mu], nu) - th[nu]


def staple(th, mu):
    Z = np.zeros(th.shape[1:], complex)
    for nu in range(4):
        if nu == mu: continue
        a = sh(th[nu], mu) - sh(th[mu], nu) - th[nu]                  # forward plaquette = th_mu + a
        tb = sh(th[mu], nu, -1); b = sh(th[nu], nu, -1); c = sh(sh(th[nu], nu, -1), mu)
        bb = tb + c - b                                                 # backward plaquette = -th_mu + bb
        Z += np.exp(1j * a) + np.exp(-1j * bb)
    return Z


def sweep(th, beta, rng, masks, delta=1.6, n_or=1):
    # ERRATUM 2026-12-04 (external audit): the reflection t -> -t - 2 phi is an involution, so n_or must be ODD.
    # The original default n_or=2 applied it twice = identity (the run was effectively Metropolis only). Default is now 1.
    acc = 0.0
    for mu in range(4):
        for m in masks:
            Z = staple(th, mu); phi = np.angle(Z); k = beta * np.abs(Z)
            t = th[mu]
            prop = t + rng.uniform(-delta, delta, t.shape)
            dS = k * (np.cos(prop + phi) - np.cos(t + phi))           # -Delta S
            ok = m & (np.log(rng.random(t.shape)) < dS)
            t[ok] = prop[ok]; acc += ok.sum() / m.sum()
            for _ in range(n_or):                                        # microcanonical over-relaxation
                t[m] = (-t - 2 * phi)[m]
            th[mu] = wrap(t)
    return acc / 8


def wilson_loops(th, Rmax):
    W = np.zeros((Rmax + 1, Rmax + 1)); n = 0
    for mu in range(4):
        Lmu = [np.zeros_like(th[0])]
        for r in range(Rmax): Lmu.append(Lmu[-1] + sh(th[mu], mu, r))
        for nu in range(4):
            if nu == mu: continue
            Lnu = [np.zeros_like(th[0])]
            for t in range(Rmax): Lnu.append(Lnu[-1] + sh(th[nu], nu, t))
            for R in range(1, Rmax + 1):
                for T in range(1, Rmax + 1):
                    ang = Lmu[R] + sh(Lnu[T], mu, R) - sh(Lmu[R], nu, T) - Lnu[T]
                    W[R, T] += np.cos(ang).mean()
            n += 1
    return W / n


def monopole_density(th):
    P = {}
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P[(mu, nu)] = wrap(plaq(th, mu, nu))
    def p(a, b): return P[(a, b)] if a < b else -P[(b, a)]
    tot = 0.0; n = 0
    for (mu, nu, rho) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
        flux = (sh(p(nu, rho), mu) - p(nu, rho)) - (sh(p(mu, rho), nu) - p(mu, rho)) + (sh(p(mu, nu), rho) - p(mu, nu))
        M = np.rint(flux / TP)
        tot += np.abs(M).mean(); n += 1
    return tot / n


def run_mc(L, beta, ntherm, nmeas, every, seed, start, n_or=1):
    rng = np.random.default_rng(seed)
    th = np.zeros((4, L, L, L, L)) if start == "cold" else rng.uniform(-np.pi, np.pi, (4, L, L, L, L))
    X = np.indices((L,) * 4).sum(0) % 2
    masks = [X == 0, X == 1]
    Rmax = L // 2
    name = f"mc_L{L}_b{beta}.json"
    res = {"L": L, "beta": beta, "n_or": n_or, "start": start, "ntherm": ntherm, "every": every, "plaq": [], "mono": [], "W": [], "acc": []}
    t0 = time.time()
    for i in range(ntherm):
        a = sweep(th, beta, rng, masks, n_or=n_or)
        if i % 50 == 0:
            res["acc"].append(a); res.setdefault("therm_plaq", []).append(float(np.mean([np.cos(plaq(th, m, n)).mean() for m in range(4) for n in range(m + 1, 4)])))
    for i in range(nmeas):
        for _ in range(every): sweep(th, beta, rng, masks, n_or=n_or)
        res["plaq"].append(float(np.mean([np.cos(plaq(th, m, n)).mean() for m in range(4) for n in range(m + 1, 4)])))
        res["mono"].append(float(monopole_density(th)))
        res["W"].append(wilson_loops(th, Rmax).tolist())
        if i % 100 == 99:
            res["time_s"] = time.time() - t0; save(name, res)
    res["done"] = True; res["time_s"] = time.time() - t0
    save(name, res)


# ------------------------------------------------------------------ (1a) linearised spectrum
def linear_spectrum(N=16):
    """Temporal gauge, small fields: omega^2 are eigenvalues of the lattice curl^T curl (3x3 per k). DERIVED."""
    out = []
    ks = TP * np.arange(N) / N
    for kx in ks[:N // 2 + 1]:
        for ky in ks[:3]:
            for kz in ks[:2]:
                if kx == ky == kz == 0: continue
                d = np.array([np.exp(1j * k) - 1 for k in (kx, ky, kz)])  # forward difference symbol
                C = np.zeros((3, 3), complex)                               # curl matrix: (curl A)_i = eps_ijk d_j A_k
                eps = np.zeros((3, 3, 3)); eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1; eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
                for i in range(3):
                    for k in range(3):
                        C[i, k] = sum(eps[i, j, k] * d[j] for j in range(3))
                ev = np.sort(np.linalg.eigvalsh(C.conj().T @ C).real)
                w2 = float(np.sum(4 * np.sin(np.array([kx, ky, kz]) / 2) ** 2))
                out.append({"k": [kx, ky, kz], "eig": ev.tolist(), "omega2_lat": w2})
    nzero = sum(1 for o in out if o["eig"][0] < 1e-10)
    deg = max(max(abs(o["eig"][1] - o["omega2_lat"]), abs(o["eig"][2] - o["omega2_lat"])) for o in out)
    save("linear.json", {"N": N, "n_k": len(out), "n_with_one_zero_mode": nzero, "max_dev_two_modes_from_omega2": deg, "modes": out[:10]})


# ------------------------------------------------------------------ (1b) real-time classical lattice simulation
def realtime(N, amp, T=200.0, dt=0.05, seed=3):
    rng = np.random.default_rng(seed)
    k1 = TP * np.fft.fftfreq(N)
    K = np.meshgrid(k1, k1, k1, indexing="ij")
    dsym = [np.exp(1j * k) - 1 for k in K]                    # forward difference
    # random transverse E (lattice divergence = backward difference, so transverse wrt conj(dsym))
    E = []
    Ek = [np.fft.fftn(rng.standard_normal((N, N, N))) for _ in range(3)]
    dn = sum(np.abs(d) ** 2 for d in dsym); dn[0, 0, 0] = 1
    proj = sum(np.conj(-np.conj(d)) * e for d, e in zip(dsym, Ek))  # backward diff symbol = -(conj d)... use b = 1 - e^{-ik}
    b = [1 - np.exp(-1j * k) for k in K]
    divk = sum(bi * e for bi, e in zip(b, Ek))
    Ek = [e - np.conj(bi) * divk / dn for bi, e in zip(b, Ek)]
    E = [np.real(np.fft.ifftn(e)) for e in Ek]
    s = amp / np.sqrt(np.mean(sum(e ** 2 for e in E)))
    E = [e * s for e in E]
    A = [np.zeros((N, N, N)) for _ in range(3)]
    def S(a, i, n=1): return np.roll(a, -n, axis=i)
    def force(A):
        F = [np.zeros((N, N, N)) for _ in range(3)]
        for i in range(3):
            for j in range(3):
                if i == j: continue
                Bp = A[i] + S(A[j], i) - S(A[i], j) - A[j]
                sB = np.sin(Bp)
                F[i] -= sB - S(sB, j, -1)       # -dH/dA_i(x) from plaquettes (i,j) at x and x-j
        return F
    def gauss(E): return sum(E[i] - S(E[i], i, -1) for i in range(3))
    g0 = float(np.abs(gauss(E)).max())
    ms = list(range(1, N // 2))
    rec = []; mono = []
    nsteps = int(T / dt)
    F = force(A)
    for it in range(nsteps):
        Ah = [np.fft.fftn(a) for a in A]
        rec.append([[complex(Ah[c][m, 0, 0]) for c in range(3)] for m in ms])
        if it % 200 == 0:
            # DeGrand-Toussaint monopoles on the spatial lattice
            P = {}
            for (i, j) in [(0, 1), (0, 2), (1, 2)]:
                P[(i, j)] = wrap(A[i] + S(A[j], i) - S(A[i], j) - A[j])
            fl = (S(P[(1, 2)], 0) - P[(1, 2)]) - (S(P[(0, 2)], 1) - P[(0, 2)]) + (S(P[(0, 1)], 2) - P[(0, 1)])
            mono.append(float(np.abs(np.rint(fl / TP)).mean()))
        E = [e + 0.5 * dt * f for e, f in zip(E, F)]
        A = [a + dt * e for a, e in zip(A, E)]
        F = force(A)
        E = [e + 0.5 * dt * f for e, f in zip(E, F)]
    g1 = float(np.abs(gauss(E)).max())
    ser = np.array(rec)  # t, m, comp
    w = TP * np.fft.fftfreq(nsteps, d=dt)
    win = np.hanning(nsteps)[:, None, None]
    sp = np.abs(np.fft.fft((ser - ser.mean(0)) * win, axis=0)) ** 2
    pos = w > 0
    out = {"N": N, "amp": amp, "T": T, "dt": dt, "gauss_max_start": g0, "gauss_max_end": g1, "dw": TP / T, "monopole_density_t": mono, "modes": []}
    for im, m in enumerate(ms):
        k = TP * m / N
        row = {"k": k, "omega_lat": 2 * np.sin(k / 2)}
        for c, lab in zip(range(3), ["long_x", "trans_y", "trans_z"]):
            s_ = sp[pos, im, c]; ww = w[pos]
            row[lab + "_peak"] = float(ww[np.argmax(s_)])
            row[lab + "_power"] = float(s_.sum())
        rec_static = ser[:, im, 0]
        row["long_x_static_var"] = float(np.var(rec_static))
        out["modes"].append(row)
    save(f"realtime_N{N}_amp{amp}.json", out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage"); ap.add_argument("--L", type=int, default=8); ap.add_argument("--beta", type=float, default=1.3)
    ap.add_argument("--ntherm", type=int, default=400); ap.add_argument("--nmeas", type=int, default=1500)
    ap.add_argument("--every", type=int, default=2); ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--start", default=None); ap.add_argument("--nor", type=int, default=1); ap.add_argument("--N", type=int, default=16); ap.add_argument("--amp", type=float, default=0.05)
    a = ap.parse_args()
    if a.stage == "mc":
        start = a.start or ("cold" if a.beta > 1.01 else "hot")
        run_mc(a.L, a.beta, a.ntherm, a.nmeas, a.every, a.seed, start, a.nor)
    elif a.stage == "linear": linear_spectrum()
    elif a.stage == "realtime": realtime(a.N, a.amp)
