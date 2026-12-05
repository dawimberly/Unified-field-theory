#!/usr/bin/env python3
"""Stage 3 (2026-12-04, PHY-70): one combined medium = defocusing GP condensate psi (sites) +
compact U(1) gauge sector (links A, E) in its Coulomb phase, coupled minimally and locally.

H = sum_x [ 1/2 sum_i |exp(-i q A_i(x)) psi(x+i) - psi(x)|^2 + g/2 (|psi|^2 - n0)^2 ]
  + sum_l E_l^2 / (2 eps0) + sum_p kappa0 * n(x_p)^p * (1 - cos B_p)          (ASSUMED model)
 * p = 0: decoupled; p = 1: condensate density sets the gauge stiffness (permeability^-1), with
   feedback kappa0 * p * n^(p-1) * e_B(x) on the condensate.  q = 0: neutral condensate;
   q != 0: charged condensate (Anderson-Higgs control).
 * lattice spacing 1, hbar = m = 1.  Sound: c_s = sqrt(g n0); photon: c_gamma = sqrt(kappa0 n0^p / eps0).
Stages:  cones  (mode spectra in one coupled 3D simulation, optional background flow)
         slab   (quasi-1D pulse delays through a condensate density dip, photon vs phonon)
         defects (static monopole pair energies; pinning to a vortex core; Higgs control; hedgehog)
Labels: DERIVED / ASSUMED / CITED / FITTED (none tuned) / UNVERIFIED.  Checkpoints /tmp/em3.
"""
import numpy as np, json, os, sys, time, argparse
OUT = os.environ.get("EM3_OUT", "/tmp/em3")
TP = 2 * np.pi


def save(name, obj):
    os.makedirs(OUT, exist_ok=True); p = os.path.join(OUT, name)
    with open(p + ".tmp", "w") as f: json.dump(obj, f, default=float)
    os.replace(p + ".tmp", p)


def wrap(a): return (a + np.pi) % TP - np.pi
def S(a, i, n=1): return np.roll(a, -n, axis=i)


class Medium:
    def __init__(s, shape, g=1.0, kappa0=1.0, eps0=1.0, p=1, q=0.0, n0=1.0, V=None):
        s.shape = shape; s.g = g; s.k0 = kappa0; s.eps0 = eps0; s.p = p; s.q = q; s.n0 = n0
        s.V = np.zeros(shape) if V is None else V

    def kap(s, n):
        return s.k0 * (n ** s.p if s.p != 0 else np.ones_like(n))

    def plaqs(s, A):
        P = {}
        for i in range(3):
            for j in range(i + 1, 3):
                P[(i, j)] = A[i] + S(A[j], i) - S(A[i], j) - A[j]
        return P

    def eB(s, A):
        return sum(1 - np.cos(b) for b in s.plaqs(A).values())

    def dpsi(s, psi, A):
        n = np.abs(psi) ** 2
        lap = np.zeros_like(psi)
        for i in range(3):
            if s.q != 0:
                lap += np.exp(-1j * s.q * A[i]) * S(psi, i) + S(np.exp(1j * s.q * A[i]) * psi, i, -1) - 2 * psi
            else:
                lap += S(psi, i) + S(psi, i, -1) - 2 * psi
        U = s.g * (n - s.n0) + s.V
        if s.p != 0:
            U = U + s.k0 * s.p * n ** (s.p - 1) * s.eB(A)
        return -1j * (-0.5 * lap + U * psi)

    def forceA(s, A, psi):
        n = np.abs(psi) ** 2; k = s.kap(n)
        F = [np.zeros(s.shape) for _ in range(3)]
        for i in range(3):
            for j in range(3):
                if i == j: continue
                Bp = A[i] + S(A[j], i) - S(A[i], j) - A[j]
                sB = k * np.sin(Bp)           # plaquette (i,j) based at x, stiffness from n(x)
                F[i] -= sB - S(sB, j, -1)
            if s.q != 0:
                F[i] += s.q * np.imag(np.conj(psi) * np.exp(-1j * s.q * A[i]) * S(psi, i))
        return F

    def step(s, psi, A, E, dt, F=None):
        if F is None: F = s.forceA(A, psi)
        E = [e + 0.5 * dt * f for e, f in zip(E, F)]
        A = [a + dt * e / s.eps0 for a, e in zip(A, E)]
        k1 = s.dpsi(psi, A); k2 = s.dpsi(psi + 0.5 * dt * k1, A); k3 = s.dpsi(psi + 0.5 * dt * k2, A); k4 = s.dpsi(psi + dt * k3, A)
        psi = psi + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        F = s.forceA(A, psi)
        E = [e + 0.5 * dt * f for e, f in zip(E, F)]
        return psi, A, E, F

    def gauss(s, E, psi):
        div = sum(e - S(e, i, -1) for i, e in enumerate(E))
        return div + (s.q * (np.abs(psi) ** 2) if s.q != 0 else 0)   # Noether: d/dt (div E + q n) = 0


def transverse_noise(shape, rng, amp):
    N = shape[0]
    k1 = TP * np.fft.fftfreq(N); K = np.meshgrid(k1, k1, k1, indexing="ij")
    b = [1 - np.exp(-1j * k) for k in K]
    Ek = [np.fft.fftn(rng.standard_normal(shape)) for _ in range(3)]
    dn = sum(np.abs(x) ** 2 for x in b); dn[0, 0, 0] = 1
    div = sum(bi * e for bi, e in zip(b, Ek))
    Ek = [e - np.conj(bi) * div / dn for bi, e in zip(b, Ek)]
    E = [np.real(np.fft.ifftn(e)) for e in Ek]
    sc = amp / np.sqrt(np.mean(sum(e ** 2 for e in E)))
    return [e * sc for e in E]


# ------------------------------------------------------------------ cones
def peak(w, s_, mask):
    """parabolic interpolation (in log power) of the strongest FFT bin within mask"""
    idx = np.where(mask)[0]; j = idx[np.argmax(s_[idx])]
    if j - 1 < 0 or j + 1 >= len(w) or not (mask[j - 1] and mask[j + 1]): return float(w[j])
    a, b, c_ = np.log(s_[j - 1] + 1e-300), np.log(s_[j] + 1e-300), np.log(s_[j + 1] + 1e-300)
    den = a - 2 * b + c_
    off = 0.5 * (a - c_) / den if den != 0 else 0.0
    return float(w[j] + off * (w[1] - w[0]))

def stage_cones(N, g, kappa0, eps0, p, q, flow_m, T=240.0, dt=0.05, seed=5, tag="", project=True):
    rng = np.random.default_rng(seed)
    shape = (N, N, N); M = Medium(shape, g, kappa0, eps0, p, q)
    x = np.arange(N)
    kb = TP * flow_m / N
    psi = np.sqrt(M.n0) * np.exp(1j * kb * x)[:, None, None] * np.ones(shape)
    psi = psi * (1 + 1e-3 * (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)))
    E = transverse_noise(shape, rng, 1e-3) if q == 0 else [1e-3 * rng.standard_normal(shape) * 0 for _ in range(3)]
    if q != 0:
        # with a charged condensate start from transverse E as well (Gauss law sources ~ q n handled by uniform background)
        E = transverse_noise(shape, rng, 1e-3)
    A = [np.zeros(shape) for _ in range(3)]
    if q != 0:
        # make the uniform charge neutral: subtract background so Gauss law div E = q(n - n0); implement via V?  (Gauss-law
        # drift is reported).  Uniform background is the standard jellium assumption (ASSUMED).
        pass
    if q != 0 and project:
        # ERRATUM 2026-12-04 (external audit): transverse E alone leaves G = div E + q n = q*(delta n) != 0 at t = 0.
        # Add the longitudinal field that makes G(x) = q * n0 (uniform neutralising jellium) exactly.
        b = [1 - np.exp(-1j * k) for k in np.meshgrid(*[TP * np.fft.fftfreq(N)] * 3, indexing="ij")]
        dn_ = sum(np.abs(x) ** 2 for x in b); dn_[0, 0, 0] = 1
        X = np.fft.fftn(q * (np.abs(psi) ** 2)); X[0, 0, 0] = 0
        E = [e - np.real(np.fft.ifftn(np.conj(bi) * X / dn_)) for e, bi in zip(E, b)]
    ms = list(range(1, 5)); recn = []; recA = []
    nsteps = int(T / dt); F = None
    g0 = float(np.abs(M.gauss(E, psi) - (M.gauss(E, psi).mean())).max())
    for it in range(nsteps):
        n = np.abs(psi) ** 2
        nk = np.fft.fft(n.mean(axis=(1, 2)))
        Ayk = np.fft.fft(A[1].mean(axis=(1, 2)))
        recn.append([complex(nk[m]) for m in ms]); recA.append([complex(Ayk[m]) for m in ms])
        psi, A, E, F = M.step(psi, A, E, dt, F)
    g1 = float(np.abs(M.gauss(E, psi) - (M.gauss(E, psi).mean())).max())
    w = TP * np.fft.fftfreq(nsteps, d=dt); win = np.hanning(nsteps)[:, None]
    out = {"N": N, "g": g, "kappa0": kappa0, "eps0": eps0, "p": p, "q": q, "flow_m": flow_m, "v_flow_lattice": float(np.sin(kb)),
           "projected": bool(project and q != 0), "dw": TP / T, "gauss_dev_start": g0, "gauss_dev_end": g1, "modes": []}
    for name, rec in (("sound", np.array(recn)), ("photon", np.array(recA))):
        sp = np.abs(np.fft.fft((rec - rec.mean(0)) * win, axis=0)) ** 2
        for im, m in enumerate(ms):
            k = TP * m / N; s_ = sp[:, im]
            pos = w > 0; neg = w < 0
            out["modes"].append({"field": name, "m": m, "k": k, "w_plus": peak(w, s_, pos),
                                 "w_minus": -peak(w, s_, neg),
                                 "P_plus": float(s_[pos].max()), "P_minus": float(s_[neg].max())})
    eps_k = lambda k: 2 * np.sin(k / 2) ** 2  # lattice kinetic 1/2 * 4 sin^2(k/2)
    out["pred"] = {"c_s": float(np.sqrt(g * M.n0)), "c_gamma": float(np.sqrt(kappa0 * M.n0 ** p / eps0)),
                   "m_gamma": float(np.sqrt(q * q * M.n0 / eps0)) if q else 0.0}
    save(f"cones_N{N}_{tag}.json", out)


# ------------------------------------------------------------------ slab (density dip, quasi-1D)
def _slab_run(Nx, g, kappa0, eps0, p, V0, pulse, T, dt=0.05, wd=12.0):
    shape = (Nx, 2, 2); x = np.arange(Nx) - Nx / 2
    V = (V0 * np.exp(-(x / wd) ** 2))[:, None, None] * np.ones(shape)
    M = Medium(shape, g, kappa0, eps0, p, 0.0, V=V)
    psi = np.ones(shape, complex); A0 = [np.zeros(shape) for _ in range(3)]
    for it in range(8000):                      # imaginary-time ground state at fixed chemical potential g*n0
        psi = np.abs(psi - 0.05 * (1j * M.dpsi(psi, A0))) + 0j
    nbg = np.abs(psi[:, 0, 0]) ** 2
    x0 = -Nx / 4; w0 = wd / 2; prof = pulse * np.exp(-((x - x0) / w0) ** 2)
    cs0 = np.sqrt(g); cg0 = np.sqrt(kappa0 / eps0)
    dn = 0.01 * prof; phase = np.cumsum(cs0 * dn)            # right-moving long-wave phonon (delta v = c dn / n0)
    phase = phase - phase[-1] * (np.arange(Nx) + 1) / Nx    # remove the 2 pi-periodic seam (uniform drift ~1e-4, cancels in delays)
    psi = np.sqrt(nbg + dn)[:, None, None] * np.exp(1j * phase)[:, None, None] * np.ones(shape)
    A = [np.zeros(shape) for _ in range(3)]; Ay = 0.01 * prof; A[1] = Ay[:, None, None] * np.ones(shape)
    E = [np.zeros(shape) for _ in range(3)]; E[1] = (-eps0 * cg0 * np.gradient(Ay))[:, None, None] * np.ones(shape)
    idet = int(Nx / 4 + Nx / 2); F = None; ts, sn, sA = [], [], []
    for it in range(int(T / dt)):
        if it % 2 == 0:
            ts.append(it * dt); sn.append(float(np.abs(psi[idet, 0, 0]) ** 2)); sA.append(float(A[1][idet, 0, 0]))
        psi, A, E, F = M.step(psi, A, E, dt, F)
    return np.array(ts), np.array(sn), np.array(sA), nbg


def _tpeak(ts, y, tmin=0.0):
    y = np.where(ts >= tmin, y, -np.inf); j = int(np.argmax(y))
    if 0 < j < len(y) - 1:
        a, b, c_ = y[j - 1], y[j], y[j + 1]; den = a - 2 * b + c_
        return float(ts[j] + (0.5 * (a - c_) / den if den else 0) * (ts[1] - ts[0]))
    return float(ts[j])


def stage_slab(Nx, g, kappa0, eps0, p, V0, dt=0.05, wd=12.0):
    cs0 = np.sqrt(g); cg0 = np.sqrt(kappa0 / eps0); L = Nx / 2
    T = 1.35 * L / min(cs0, cg0)
    res = {}
    for lab, VV in (("dip", V0), ("flat", 0.0)):
        ts, sn1, sA1, nbg = _slab_run(Nx, g, kappa0, eps0, p, VV, 1.0, T, dt, wd)
        _, sn0, sA0, _ = _slab_run(Nx, g, kappa0, eps0, p, VV, 0.0, T, dt, wd)
        # gate: ignore signals earlier than 0.75 L / c (the 2 pi-periodic phase seam at the box edge launches a
        # disturbance that reaches the detector at ~ 0.5 L / c_s)
        res[lab] = {"t_sound": _tpeak(ts, sn1 - sn0, 0.75 * L / cs0), "t_photon": _tpeak(ts, sA1 - sA0, 0.75 * L / cg0), "nbg": nbg}
    x = np.arange(Nx) - Nx / 2; sel = (x >= -Nx / 4) & (x < Nx / 4); nb = res["dip"]["nbg"]
    wkb_s = float(np.sum(1 / np.sqrt(g * nb[sel])) - np.sum(sel) / cs0)
    wkb_g = float(np.sum(1 / np.sqrt(kappa0 * nb[sel] ** p / eps0)) - np.sum(sel) / cg0)
    out = {"Nx": Nx, "g": g, "kappa0": kappa0, "eps0": eps0, "p": p, "V0": V0, "wd": wd, "n_min": float(nb.min()),
           "delay_sound": res["dip"]["t_sound"] - res["flat"]["t_sound"], "delay_photon": res["dip"]["t_photon"] - res["flat"]["t_photon"],
           "wkb_delay_sound": wkb_s, "wkb_delay_photon": wkb_g,
           "t_flat_sound": res["flat"]["t_sound"], "t_flat_photon": res["flat"]["t_photon"], "L": L}
    save(f"slab_Nx{Nx}_p{p}_V{V0}_g{g}_k{kappa0}_w{wd:g}.json", out)


# ------------------------------------------------------------------ defects (statics)
def G_lat3(N):
    k = TP * np.arange(N) / N; KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij")
    den = 4 * (np.sin(KX / 2) ** 2 + np.sin(KY / 2) ** 2 + np.sin(KZ / 2) ** 2); den[0, 0, 0] = np.inf
    return np.real(np.fft.ifftn(1 / den))


def monopole_pair_A(N, c0, d):
    """A whose plaquette angles equal the lattice Coulomb field of a +/- monopole pair (cubes at c0 and c0+d x)
    minus a 2 pi Dirac string between them (so compact B = Coulomb field).  DERIVED construction."""
    G = G_lat3(N)
    rho = np.zeros((N, N, N)); rho[c0] += TP; c1 = (c0[0] + d, c0[1], c0[2]); rho[c1] -= TP
    phi = np.real(np.fft.ifftn(np.fft.fftn(rho) * np.fft.fftn(G)))   # lattice: -lap phi = rho (cube lattice)
    # flux through face between cube c and cube c+i  = phi(c) - phi(c+i); site-plaquette (j,k) normal i at site x
    # is the face between cubes x - i and x (cube c has center c + 1/2).
    T = {}
    for (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        flux = S(phi, i, -1) - phi           # phi(x - i) - phi(x): flux in +i through face at x
        T[(j, k) if j < k else (k, j)] = flux * (1 if j < k else -1), i
    # Dirac string: faces normal x at x = c0x+1 .. c0x+d with (y,z) = c0
    B = {}
    for key, (fl, i) in T.items():
        B[key] = fl.copy()
    s = np.zeros((N, N, N)); s[c0[0] + 1:c0[0] + d + 1, c0[1], c0[2]] = TP
    B[(1, 2)] = B[(1, 2)] - s
    # solve curl A = B (divergence-free target) by least squares gradient descent on 1/2 sum (curl A - B)^2
    A = [np.zeros((N, N, N)) for _ in range(3)]
    for it in range(4000):
        R = {}
        for (i, j) in [(0, 1), (0, 2), (1, 2)]:
            R[(i, j)] = A[i] + S(A[j], i) - S(A[i], j) - A[j] - B[(i, j)]
        grad = [np.zeros((N, N, N)) for _ in range(3)]
        for (i, j), r in R.items():
            grad[i] += r - S(r, j, -1); grad[j] += -(r - S(r, i, -1))
        A = [a - 0.08 * gg for a, gg in zip(A, grad)]
        if it % 500 == 0 and max(np.abs(r).max() for r in R.values()) < 1e-8: break
    return A, c1


def monopole_count(A):
    P = {}
    N = A[0].shape[0]
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        P[(i, j)] = wrap(A[i] + S(A[j], i) - S(A[i], j) - A[j])
    fl = (S(P[(1, 2)], 0) - P[(1, 2)]) - (S(P[(0, 2)], 1) - P[(0, 2)]) + (S(P[(0, 1)], 2) - P[(0, 1)])
    return np.rint(fl / TP)


def relax_compact(A, kap, iters=3000, step=0.15, theta=None, J=0.0, q=0.0):
    """Gradient descent on E = sum_p kap (1 - cos B_p) [+ sum_l J (1 - cos(theta(x+i) - theta(x) - q A_i))]."""
    N = A[0].shape[0]
    def energy(A, theta):
        e = 0.0
        for i in range(3):
            for j in range(i + 1, 3):
                Bp = A[i] + S(A[j], i) - S(A[i], j) - A[j]; e += float(np.sum(kap * (1 - np.cos(Bp))))
        if J:
            for i in range(3): e += float(np.sum(J * (1 - np.cos(S(theta, i) - theta - q * A[i]))))
        return e
    for it in range(iters):
        F = [np.zeros((N, N, N)) for _ in range(3)]
        for i in range(3):
            for j in range(3):
                if i == j: continue
                sB = kap * np.sin(A[i] + S(A[j], i) - S(A[i], j) - A[j]); F[i] -= sB - S(sB, j, -1)
        if J:
            Ft = np.zeros((N, N, N))
            for i in range(3):
                sl = J * np.sin(S(theta, i) - theta - q * A[i])
                F[i] += q * sl
                Ft += sl - S(sl, i, -1)
            theta = theta + step * Ft
        A = [a + step * f for a, f in zip(A, F)]
    return A, theta, energy(A, theta)


def dirac_string(N, c0, d):
    """plaquette integers n_p (2 pi units): yz-plaquettes at x = c0x+1 .. c0x+d, (y,z) = c0 -> +/- monopole pair"""
    b = {k: np.zeros((N, N, N)) for k in [(0, 1), (0, 2), (1, 2)]}
    b[(1, 2)][c0[0] + 1:c0[0] + d + 1, c0[1], c0[2]] = TP
    return b


def quad_energy(N, b, kappa=1.0, m2=0.0):
    """exact minimum over A of 1/2 kappa sum_p (curl A - b)_p^2 + 1/2 m2 sum_l A_l^2 (Fourier space; Villain /
    London-limit quadratic model, monopoles = fixed external sources).  m2 = q^2 J is the Higgs (Meissner) term."""
    k1 = TP * np.fft.fftfreq(N); K = np.meshgrid(k1, k1, k1, indexing="ij")
    f = [np.exp(1j * k) - 1 for k in K]                  # forward difference symbol
    pl = [(0, 1), (0, 2), (1, 2)]
    C = np.zeros((N, N, N, 3, 3), complex)               # B_(ij) = f_i A_j - f_j A_i
    for r, (i, j) in enumerate(pl):
        C[..., r, j] += f[i]; C[..., r, i] -= f[j]
    bk = np.stack([np.fft.fftn(b[p]) for p in pl], -1)
    CH = np.conj(np.swapaxes(C, -1, -2))
    Mx = kappa * CH @ C + (m2 + 1e-12) * np.eye(3)
    rhs = kappa * (CH @ bk[..., None])
    Ak = np.linalg.solve(Mx, rhs)
    Bk = (C @ Ak)[..., 0] - bk
    e = 0.5 * kappa * np.sum(np.abs(Bk) ** 2) + 0.5 * m2 * np.sum(np.abs(Ak) ** 2)
    return float(e / N ** 3)


def stage_defects(N):
    res = {"N": N, "coulomb": {}, "pin": {}, "higgs": {}, "hedgehog": {}}
    c = N // 2; G = G_lat3(N)
    ds = list(range(2, N // 2 + 1))
    # (a) monopole pair energy vs separation, uniform kappa = 1 (decoupled / uniform condensate)
    for d in ds:
        A, c1 = monopole_pair_A(N, (c - d // 2, c, c), d)
        A, _, Eu = relax_compact(A, np.ones((N, N, N)), iters=1500)
        M = monopole_count(A)
        res["coulomb"][str(d)] = {"E": Eu, "n_mono": int(np.abs(M).sum()), "M_at_ends": [float(M[(c - d // 2, c, c)]), float(M[c1])],
                                  "G0_minus_Gd": float(G[0, 0, 0] - G[d % N, 0, 0])}
        save(f"defects_N{N}.json", res)
    # (b) pinning: condensate vortex along z through (c+.5, c+.5) -> kappa = n(rho) (p = 1); density profile (ASSUMED
    # frozen, g = 1 healing profile n = r^2/(r^2+2)).  Monopole pair separated along x by d0, (i) one monopole in the
    # cube on the vortex core, (ii) pair shifted far from the vortex.
    xs = np.arange(N); X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
    r2 = (X - c) ** 2 + (Y - c) ** 2   # vortex axis through site column (c, c): the cube (c-1/2..) touches it
    r2c = (X + 0.5 - (c + 0.5)) ** 2 + (Y + 0.5 - (c + 0.5)) ** 2
    nvort = r2c / (r2c + 2.0)
    d0 = 4
    for lab, start in (("on_core", (c, c, c)), ("far", (c - d0 // 2 - N // 4, c + N // 4, c)) ):
        A, c1 = monopole_pair_A(N, start, d0)
        A, _, Ev = relax_compact(A, nvort, iters=1500)
        A2, _, Eu = relax_compact(monopole_pair_A(N, start, d0)[0], np.ones((N, N, N)), iters=1500)
        res["pin"][lab] = {"E_with_vortex": Ev, "E_uniform": Eu, "n_mono": int(np.abs(monopole_count(A)).sum())}
        save(f"defects_N{N}.json", res)
    # (c) Higgs control.  (c1) quadratic model, fixed monopole sources: m2 = q^2 J n0 (J = n0 = 1); q = 0 is the
    # Coulomb control.  (c2) compact model with a charged London condensate (q = 1): does the pair survive relaxation?
    for q in (0.0, 0.3, 0.6, 1.0):
        res["higgs"]["quad_q" + str(q)] = {str(d): quad_energy(N, dirac_string(N, (c - d // 2, c, c), d), 1.0, q * q) for d in ds}
        save(f"defects_N{N}.json", res)
    res["higgs"]["compact_q1"] = {}
    for d in ds:
        A, c1 = monopole_pair_A(N, (c - d // 2, c, c), d)
        A, theta, Eh = relax_compact(A, np.ones((N, N, N)), iters=2500, theta=np.zeros((N, N, N)), J=1.0, q=1.0)
        res["higgs"]["compact_q1"][str(d)] = {"E": Eh, "n_mono": int(np.abs(monopole_count(A)).sum())}
        save(f"defects_N{N}.json", res)
    # (d) hedgehog in a 3-component (O(3)) order parameter: lattice gradient energy of n = r_hat inside radius R
    for R in range(3, N // 2 - 1):
        Xc = X - c + 0.5; Yc = Y - c + 0.5; Zc = Z - c + 0.5
        r = np.sqrt(Xc ** 2 + Yc ** 2 + Zc ** 2); nv = np.stack([Xc / r, Yc / r, Zc / r])
        e = 0.0; m = r < R
        for i in range(3):
            dn = S(nv, i + 1) - nv
            e += 0.5 * float(np.sum((dn ** 2).sum(0)[m & S(m, i)]))
        res["hedgehog"][str(R)] = {"E": e, "E_over_R": e / R, "continuum_4piR": 4 * np.pi * R}
    res["done"] = True
    save(f"defects_N{N}.json", res)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("stage")
    ap.add_argument("--N", type=int, default=24); ap.add_argument("--g", type=float, default=1.0)
    ap.add_argument("--kappa0", type=float, default=1.0); ap.add_argument("--eps0", type=float, default=1.0)
    ap.add_argument("--p", type=int, default=1); ap.add_argument("--q", type=float, default=0.0)
    ap.add_argument("--flow", type=int, default=0); ap.add_argument("--V0", type=float, default=0.5)
    ap.add_argument("--tag", default=""); ap.add_argument("--project", type=int, default=1); ap.add_argument("--T", type=float, default=240.0); ap.add_argument("--wd", type=float, default=12.0)
    a = ap.parse_args()
    if a.stage == "cones": stage_cones(a.N, a.g, a.kappa0, a.eps0, a.p, a.q, a.flow, T=a.T, tag=a.tag, project=bool(a.project))
    elif a.stage == "slab": stage_slab(a.N, a.g, a.kappa0, a.eps0, a.p, a.V0, wd=a.wd)
    elif a.stage == "defects": stage_defects(a.N)
