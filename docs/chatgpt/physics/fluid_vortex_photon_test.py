#!/usr/bin/env python3
"""Stage 4A (2026-12-04, PHY-71): "keep the fluid" -- can the condensate's OWN vortex-string network be the photon?
Part 1 (stueckelberg): exact linear spectrum of the 3+1D dual of a superfluid (Kalb-Ramond 2-form b, Franz
  cond-mat/0607310) coupled to a condensate of its own vortex strings (Stueckelberg 1-form A whose electric field E is
  the vortex-line density).  H = 1/2 alpha |pi|^2 + 1/2 beta (div b)^2 + 1/2 M^2 |b - curl A|^2 + 1/2 U |E|^2
  (alpha ~ n_s/m, beta ~ g, M^2 = string-condensate stiffness, U = vortex-line energy / inertia).  ASSUMED quadratic model.
Part 2 (vlattice): real-time 2D GP vortex lattice (rotating frame = uniform synthetic field on a torus, Peierls phases);
  measure the collective modes (inertial/sound gap ~ 2 Omega, Tkachenko soft mode) and compare with Baym
  cond-mat/0305294 (CITED formulas).  Checkpoints /tmp/em4.
"""
import numpy as np, json, os, argparse, time
OUT = os.environ.get("EM4_OUT", "/tmp/em4"); TP = 2 * np.pi


def save(name, obj):
    os.makedirs(OUT, exist_ok=True); p = os.path.join(OUT, name)
    with open(p + ".tmp", "w") as f: json.dump(obj, f, default=float)
    os.replace(p + ".tmp", p)


# ------------------------------------------------------------------ Part 1: dual 2-form + string condensate
def cross_mat(K):
    return np.array([[0, -K[2], K[1]], [K[2], 0, -K[0]], [-K[1], K[0], 0]], complex)


def stueck_modes(k, alpha, beta, M2, U):
    """Coordinates q = (b(3), A(3)); H = 1/2 p^T T p + 1/2 q^dag V q.  Lattice symbol K = 2 sin(k/2) (real, staggered).
    Returns physical omega's (gauge zero modes removed) and gauge-null check."""
    K = 2 * np.sin(np.asarray(k) / 2); C = cross_mat(K)           # curl symbol (i dropped: Hermitian form below)
    Kc = K[:, None]
    # V: beta (K.b)^2 + M2 |b - i C A|^2  -> use iC for curl so that V is Hermitian PSD
    D = np.hstack([np.eye(3), -1j * C])                             # b - curl A
    V = beta * np.vstack([np.hstack([Kc @ Kc.T, np.zeros((3, 3))]), np.zeros((3, 6))]) + M2 * D.conj().T @ D
    T = np.diag([alpha] * 3 + [U] * 3).astype(complex)
    # gauge directions: b -> b + i C lam, A -> A + lam  (lam 3-vector, includes A -> A + i K phi via lam = i K phi)
    G = np.vstack([1j * C, np.eye(3)])
    null = float(np.abs(V @ G).max())
    # dynamical matrix omega^2 = eig(T^(1/2) V T^(1/2)) on the physical (gauge-orthogonal) subspace
    Th = np.sqrt(T)
    W = Th @ V @ Th
    ev = np.sort(np.linalg.eigvalsh((W + W.conj().T) / 2).real)
    return np.sqrt(np.clip(ev, 0, None)), null


def stage_stueckelberg(N):
    res = {"N": N, "scans": []}
    ks = [TP * m / N for m in range(1, N // 2 + 1)]
    for (alpha, beta, M2, U) in [(1, 1, 0, 1), (1, 1, 0.25, 1), (1, 1, 1, 1), (0.25, 1, 1, 1), (0.01, 1, 1, 1),
                                 (0, 1, 1, 1), (1, 2, 1, 0.5), (1, 1, 0.25, 4)]:
        rows = []
        for kd in ([1, 0, 0], [1, 1, 0], [1, 1, 1]):
            kd = np.array(kd, float) / np.linalg.norm(kd)
            for k in ks[:6]:
                w, null = stueck_modes(k * kd, alpha, beta, M2, U)
                rows.append({"dir": kd.tolist(), "k": k, "omega": w.tolist(), "gauge_null": null})
        w0 = np.array([r["omega"] for r in rows if r["dir"][1] == 0])
        res["scans"].append({"alpha": alpha, "beta": beta, "M2": M2, "U": U, "rows": rows,
                             "n_zero_kmin": int(np.sum(w0[0] < 1e-9)), "gaps_kmin": w0[0].tolist(),
                             "pred_cs": float(np.sqrt(alpha * beta)), "pred_gap_T": float(np.sqrt(alpha * M2)),
                             "pred_cgamma_if_alpha0": float(np.sqrt(U * M2))})
    save(f"stueck_N{N}.json", res)


# ------------------------------------------------------------------ Part 2: 2D GP vortex lattice
class VL:
    def __init__(s, nc, a, g=1.0):
        s.Lx = nc * a; s.Ly = int(round(nc * a * np.sqrt(3) / 2)); s.Nv = nc * nc
        s.phi = TP * s.Nv / (s.Lx * s.Ly)                 # flux per plaquette = 2 Omega (m = hbar = 1)
        s.Omega = s.phi / 2; s.g = g
        x = np.arange(s.Lx)[:, None] * np.ones((1, s.Ly)); y = np.ones((s.Lx, 1)) * np.arange(s.Ly)[None, :]
        s.ty = s.phi * x                                   # y-link phases (Landau gauge A_y = B x)
        s.tx = np.zeros((s.Lx, s.Ly)); s.tx[-1, :] = -s.phi * s.Lx * y[-1, :]   # seam x-links
        s.uy = np.exp(-1j * s.ty); s.ux = np.exp(-1j * s.tx)

    def plaq(s):
        P = s.tx + np.roll(s.ty, -1, 0) - np.roll(s.tx, -1, 1) - s.ty
        return (P + np.pi) % TP - np.pi

    def H(s, psi):
        hop = (s.ux * np.roll(psi, -1, 0) + np.roll(np.conj(s.ux) * psi, 1, 0)
               + s.uy * np.roll(psi, -1, 1) + np.roll(np.conj(s.uy) * psi, 1, 1) - 4 * psi)
        return -0.5 * hop + s.g * (np.abs(psi) ** 2 - 1) * psi

    def current(s, psi):
        jx = np.imag(np.conj(psi) * s.ux * np.roll(psi, -1, 0)); jy = np.imag(np.conj(psi) * s.uy * np.roll(psi, -1, 1))
        return jx, jy

    def vort_count(s, psi):
        ph = np.angle(psi)
        def d(a, b, t): return (b - a - t + np.pi) % TP - np.pi
        dx = d(ph, np.roll(ph, -1, 0), s.tx); dy = d(ph, np.roll(ph, -1, 1), s.ty)
        w = dx + np.roll(dy, -1, 0) - np.roll(dx, -1, 1) - dy + s.plaq()   # gauge-invariant winding per plaquette
        return np.rint(w / TP)


def stage_vlattice(nc, a, T, dt=0.1, seed=3, prep=30000, g=1.0):
    s = VL(nc, a, g); tag = f"nc{nc}_a{a}" + (f"_g{g:g}" if g != 1.0 else "")
    rng = np.random.default_rng(seed)
    ck = os.path.join(OUT, f"vl_{tag}_ground.npy")
    if os.path.exists(ck):
        psi = np.load(ck)
    else:
        psi = (1 + 0.1 * (rng.standard_normal((s.Lx, s.Ly)) + 1j * rng.standard_normal((s.Lx, s.Ly)))).astype(complex)
        # anneal into a triangular lattice with a weak pinning potential of the commensurate reciprocal vectors
        # (maxima at the lattice sites), ramped to zero; the final state is relaxed with NO potential (ASSUMED protocol)
        X = np.arange(s.Lx)[:, None] * np.ones((1, s.Ly)); Y = np.ones((s.Lx, 1)) * np.arange(s.Ly)[None, :]
        G1 = (TP * nc / s.Lx, -TP * round(s.Ly / (a * np.sqrt(3))) / s.Ly); G2 = (0.0, TP * round(2 * s.Ly / (a * np.sqrt(3))) / s.Ly)
        G3 = (G1[0] + G2[0], G1[1] + G2[1])
        Vp = sum(np.cos(gx * X + gy * Y) for gx, gy in (G1, G2, G3))
        for it in range(prep):
            V0 = 0.3 * min(1.0, max(0.0, 1.0 - (it - prep / 4) / (prep / 2)))
            psi = psi - 0.1 * (s.H(psi) + V0 * Vp * psi)
        np.save(ck, psi)
    n = np.abs(psi) ** 2; V = s.vort_count(psi)
    nk = np.abs(np.fft.fft2(n - n.mean())) ** 2
    order = float(np.sort(nk.ravel())[-6:].sum() / nk.sum())     # weight in the 6 strongest Bragg peaks
    info = {"Lx": s.Lx, "Ly": s.Ly, "Nv": s.Nv, "Omega": s.Omega, "plaq_flux_dev": float(np.abs(s.plaq() - s.phi).max()),
            "n_mean": float(n.mean()), "n_vort_plus": int((V > 0).sum()), "n_vort_minus": int((V < 0).sum()),
            "bragg6_fraction": order, "E_res": float(np.abs(s.H(psi)).max())}
    save(f"vl_{tag}_info.json", info)
    # real time: add small noise, record low-k Fourier components of n, jx, jy along x and y
    psi = psi * (1 + 1e-3 * (rng.standard_normal(psi.shape) + 1j * rng.standard_normal(psi.shape)))
    nsteps = int(T / dt); ms = [1, 2, 3, 4]
    rec = {key: [] for key in ("nx", "jxx", "jyx", "ny", "jxy", "jyy")}
    def rhs(p): return -1j * s.H(p)
    t0 = time.time()
    for it in range(nsteps):
        if it % 5 == 0:
            n = np.abs(psi) ** 2; jx, jy = s.current(psi)
            fx = lambda f: np.fft.fft(f.mean(axis=1))      # k along x
            fy = lambda f: np.fft.fft(f.mean(axis=0))      # k along y
            Fn, Fjx, Fjy = fx(n), fx(jx), fx(jy); Gn, Gjx, Gjy = fy(n), fy(jx), fy(jy)
            rec["nx"].append([complex(Fn[m]) for m in ms]); rec["jxx"].append([complex(Fjx[m]) for m in ms]); rec["jyx"].append([complex(Fjy[m]) for m in ms])
            rec["ny"].append([complex(Gn[m]) for m in ms]); rec["jxy"].append([complex(Gjx[m]) for m in ms]); rec["jyy"].append([complex(Gjy[m]) for m in ms])
        k1 = rhs(psi); k2 = rhs(psi + 0.5 * dt * k1); k3 = rhs(psi + 0.5 * dt * k2); k4 = rhs(psi + dt * k3)
        psi = psi + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if it % 20000 == 0 and it:
            np.save(os.path.join(OUT, f"vl_{tag}_rec.npy"), {k: np.array(v) for k, v in rec.items()}, allow_pickle=True)
            save(f"vl_{tag}_progress.json", {"it": it, "nsteps": nsteps, "sec": time.time() - t0})
    np.save(os.path.join(OUT, f"vl_{tag}_rec.npy"), {k: np.array(v) for k, v in rec.items()}, allow_pickle=True)
    info["T"] = T; info["dt_rec"] = 5 * dt; info["done"] = True
    save(f"vl_{tag}_info.json", info)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("stage"); ap.add_argument("--N", type=int, default=16)
    ap.add_argument("--nc", type=int, default=16); ap.add_argument("--a", type=int, default=6)
    ap.add_argument("--T", type=float, default=16000.0); ap.add_argument("--prep", type=int, default=30000)
    ap.add_argument("--g", type=float, default=1.0); ap.add_argument("--dt", type=float, default=0.1)
    a = ap.parse_args()
    if a.stage == "stueckelberg": stage_stueckelberg(a.N)
    elif a.stage == "vlattice": stage_vlattice(a.nc, a.a, a.T, dt=a.dt, prep=a.prep, g=a.g)
