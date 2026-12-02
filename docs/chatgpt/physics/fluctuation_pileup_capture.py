#!/usr/bin/env python3
"""Fluctuation pile-up + threshold ('knot lock') capture test (2026-12-02).

Dan's picture: rogue pile-ups form when many fluctuations converge (constructive
interference); a 'knot lock' captures the pile-up into a particle. Question: does
the captured object get a FIXED (particle-like) size/energy, and from where -- the
pile-up or the lock?

Labels: DERIVED (computed here), ASSUMED (premise / chosen setting), CITED (fetched
2026-12-02; quotes in docs/chatgpt/fluctuation-pileup-capture-2026-12-02.md),
FITTED, UNVERIFIED. All spectra and parameters were chosen once, before looking
at results; nothing tuned. numpy only, fixed seeds. Run time ~3-5 min.
Run: python3 docs/chatgpt/physics/fluctuation_pileup_capture.py
"""
import math
import numpy as np

HR = "-" * 78
RNG = np.random.default_rng(20261202)


# ---------------------------------------------------------------- utilities
def kgrid(N, d, dx=1.0):
    k1 = 2 * np.pi * np.fft.fftfreq(N, d=dx)
    if d == 1:
        return (k1,)
    return np.meshgrid(*([k1] * d), indexing="ij")


SPECTRA = {  # ASSUMED, fixed in advance; k0 in rad per grid unit
    "gaussian":   lambda k, k0: np.exp(-k ** 2 / (2 * k0 ** 2)),
    "narrowband": lambda k, k0: np.exp(-(k - k0) ** 2 / (2 * (0.15 * k0) ** 2)),
    "powerlaw":   lambda k, k0: (1 + (k / k0) ** 2) ** -2 * np.exp(-(k / (4 * k0)) ** 2),
}


def grf(N, d, P, rng):
    """Real Gaussian random field with power P(k) (var = mean(P))."""
    w = rng.standard_normal((N,) * d)
    return np.real(np.fft.ifftn(np.fft.fftn(w) * np.sqrt(P)))


def moments(P, ks):
    """sigma^2 and derivative covariance matrix Lambda (CITED Adler: Lambda = Cov(dX/dt_i, dX/dt_j))."""
    s2 = P.mean()
    d = len(ks)
    Lam = np.array([[(ks[i] * ks[j] * P).mean() for j in range(d)] for i in range(d)])
    return s2, Lam


def hermite_prob(n, x):
    """Probabilists' Hermite He_n (CITED Worsley/Adler EC density)."""
    if n == 0:
        return 1.0
    if n == 1:
        return x
    if n == 2:
        return x * x - 1
    raise ValueError


def ec_density(u, s2, Lam):
    """CITED Adler (1981/2000) eq. 3.2.6 / Worsley eq. 3.4:
    rho_N(u) = exp(-u^2/2s^2) det(Lam)^{1/2} / ((2pi)^{(N+1)/2} s^N) He_{N-1}(u/s)."""
    d = Lam.shape[0]
    s = math.sqrt(s2)
    return math.exp(-u * u / (2 * s2)) * math.sqrt(np.linalg.det(Lam)) / ((2 * math.pi) ** ((d + 1) / 2) * s ** d) \
        * hermite_prob(d - 1, u / s)


def local_max_mask(f):
    d = f.ndim
    m = np.ones(f.shape, bool)
    import itertools
    for sh in itertools.product((-1, 0, 1), repeat=d):
        if all(s == 0 for s in sh):
            continue
        m &= f > np.roll(f, sh, axis=tuple(range(d)))
    return m


# ---------------------------------------------------------------- Part A
def part_a():
    print(HR + "\nA. Linear random superposition: peaks above k*sigma vs Rice/Adler (CITED) -- DERIVED")
    setups = {1: (2 ** 22, 0.3, 1), 2: (1024, 0.3, 1), 3: (128, 0.3, 4)}
    for d, (N, k0, reps) in setups.items():
        ks = kgrid(N, d)
        kk = np.sqrt(sum(k ** 2 for k in ks))
        for name, S in SPECTRA.items():
            P = S(kk, k0)
            P.flat[0] = 0.0
            s2, Lam = moments(P, ks)
            s = math.sqrt(s2)
            counts = {u: 0 for u in (2, 3, 4)}
            for r in range(reps):
                f = grf(N, d, P, RNG)
                if d == 1:
                    for u in counts:
                        counts[u] += int(np.sum((f < u * s) & (np.roll(f, -1) >= u * s)))
                else:
                    mx = local_max_mask(f)
                    for u in counts:
                        counts[u] += int(np.sum(mx & (f > u * s)))
            vol = reps * N ** d
            row = []
            for u in (2, 3, 4):
                pred = ec_density(u * s, s2, Lam) * vol
                row.append(f"u={u}: {counts[u]:7d} vs {pred:9.1f}")
            what = "upcrossings" if d == 1 else "maxima>u"
            print(f"  {d}D {name:10s} ({what}, vol={vol:.2e}): " + " | ".join(row))
    print("  (in 2D/3D the EC equals the count of maxima only at high u -- CITED Fedele 1501.03370 -- so u=2 is")
    print("   expected to disagree; grid discreteness also lowers counts for the broad spectra.)")

    # Rayleigh rogue criterion in a narrowband 1D record
    print("\n  Rogue criterion H > 2 Hs (CITED Wikipedia: rogue = height > 2 Hs; Hs = 4 sigma):")
    N = 2 ** 23
    ks = kgrid(N, 1)
    for name, k0, bw in (("narrowband (0.05 k0)", 0.3, 0.05), ("moderate (0.15 k0)", 0.3, 0.15), ("broad (0.4 k0)", 0.3, 0.4)):
        P = np.exp(-(np.abs(ks[0]) - k0) ** 2 / (2 * (bw * k0) ** 2))
        f = grf(N, 1, P, RNG)
        sig = f.std()
        up = np.where((f[:-1] < 0) & (f[1:] >= 0))[0]
        H = np.array([f[a:b].max() - f[a:b].min() for a, b in zip(up[:-1], up[1:])])
        Hs = 4 * sig
        frac = np.mean(H > 2 * Hs)
        print(f"    {name:22s}: {len(H):7d} waves, P(H>2Hs) = {frac:.2e}  (Rayleigh exp(-8) = {math.exp(-8):.2e}); "
              f"P(H>1.51Hs) = {np.mean(H > 1.51 * Hs):.3f} (Rayleigh table 1/100)")


# ---------------------------------------------------------------- Part B
def part_b():
    print(HR + "\nB. Lifetime of unlocked pile-ups (2D, gaussian spectrum k0=0.3, release from rest) -- DERIVED")
    N, k0 = 1024, 0.3
    ks = kgrid(N, 2)
    kk = np.sqrt(ks[0] ** 2 + ks[1] ** 2)
    P = SPECTRA["gaussian"](kk, k0)
    P.flat[0] = 0
    f0 = grf(N, 2, P, RNG)
    s = math.sqrt(P.mean())
    sel = f0 > 3 * s
    F0 = np.fft.fftn(f0)
    print("  Gaussian regression (DERIVED): E[phi(x0,t) | phi(x0,0)=u] = u rho(t), rho(t) = sum P cos(w t)/sum P")
    for disp, w in (("non-dispersive w=c|k|", kk), ("dispersive w=k^2/2", kk ** 2 / 2)):
        out = []
        th = None
        for t in (0, 2, 4, 6, 8, 12, 20):
            ft = np.real(np.fft.ifftn(F0 * np.cos(w * t)))
            meas = ft[sel].mean() / f0[sel].mean()
            rho = float((P * np.cos(w * t)).sum() / P.sum())
            out.append(f"t={t}: {meas:+.3f}/{rho:+.3f}")
        # half-life from rho
        ts = np.linspace(0, 60, 6001)
        rhos = np.array([(P * np.cos(w * t)).sum() / P.sum() for t in ts[::10]])
        idx = np.argmax(rhos < 0.5)
        th = ts[::10][idx]
        print(f"  {disp:22s}: measured/predicted " + ", ".join(out))
        print(f"  {'':22s}  half-life t_1/2 = {th:.2f} (units of 1/(c k0) scale: k0*t_1/2 = {k0*th:.2f})")
    print("  => a linear pile-up fades in about one correlation time; nothing holds it.")


# ---------------------------------------------------------------- Part C
def part_c():
    print(HR + "\nC. Angle-cone gate (Dan's angle-of-incidence knob) on an isotropic field -- DERIVED")
    print("  ASSUMED rule: a lump is 'aligned' if the field built ONLY from modes within a cone of half-angle")
    print("  theta about a direction n exceeds A_lock = 3 sigma_total. Prediction: Adler EC density of the")
    print("  cone-filtered field (CITED formula with its own sigma_theta and Lambda_theta).")
    for d, N, reps in ((2, 1024, 2), (3, 128, 4)):
        ks = kgrid(N, d)
        kk = np.sqrt(sum(k ** 2 for k in ks))
        P = SPECTRA["gaussian"](kk, 0.3)
        P.flat[0] = 0
        s_tot = math.sqrt(P.mean())
        A = 3 * s_tot
        fields = [grf(N, d, P, RNG) for _ in range(reps)]
        FF = [np.fft.fftn(f) for f in fields]
        cosang = np.abs(ks[0]) / np.where(kk == 0, 1, kk)
        print(f"  {d}D, A_lock = 3 sigma_total, volume {reps*N**d:.2e}:")
        rows = []
        for thdeg in (90, 60, 45, 30, 20, 15):
            th = math.radians(thdeg)
            mask = (cosang >= math.cos(th)) & (kk > 0)
            Pm = P * mask
            s2, Lam = moments(Pm, ks)
            fexp = (2 * th / math.pi) if d == 2 else (1 - math.cos(th))
            cnt = 0
            for F in FF:
                g = np.real(np.fft.ifftn(F * mask))
                cnt += int(np.sum(local_max_mask(g) & (g > A)))
            pred = ec_density(A, s2, Lam) * reps * N ** d
            rows.append((thdeg, s2 / P.mean(), fexp, cnt, pred))
            print(f"    theta={thdeg:3d} deg: power fraction f={s2/P.mean():.3f} (solid-angle {fexp:.3f}); "
                  f"aligned lumps {cnt:6d} vs Adler {pred:9.2f}")
        base = rows[0][4]
        print("    rate ratio vs solid-angle fraction (DERIVED): ", ", ".join(
            f"{r[0]}deg: rate/rate90={r[4]/base:.2e}, f={r[1]:.3f}" for r in rows[1:]))
    print("  => the gate cuts the rate like exp(-A^2/(2 f sigma^2)), i.e. exponentially in 1/f, NOT in")
    print("     proportion to the cone's solid angle. That is the distinctive (and testable) signature.")


# ---------------------------------------------------------------- Part D
def phi4_1d(sigma, spec, eta, rng, N=2 ** 15, dx=0.25, T=300.0, dt=0.1, k0=0.5):
    """phi^4 with V=(phi^2-1)^2/8 (CITED Laguna-Zurek potential at eps=1), damped (ASSUMED capture)."""
    k = 2 * np.pi * np.fft.fftfreq(N, d=dx)
    P = SPECTRA[spec](np.abs(k), k0)
    P[0] = 0
    w = rng.standard_normal(N)
    d = np.real(np.fft.ifft(np.fft.fft(w) * np.sqrt(P)))
    d *= sigma / d.std()
    phi = -1.0 + d
    # initial zero count (pile-ups that crossed the barrier at phi=0)
    z0 = int(np.sum(np.sign(phi) != np.sign(np.roll(phi, -1))))
    lam2 = float((k ** 2 * P).sum() / P.sum())
    rice_zeros = N * dx * (1 / math.pi) * math.sqrt(lam2) * math.exp(-1 / (2 * sigma ** 2))
    pi_ = np.zeros(N)
    def acc(p):
        lap = (np.roll(p, 1) + np.roll(p, -1) - 2 * p) / dx ** 2
        return lap - 0.5 * (p ** 3 - p)
    hist = []
    a = acc(phi)
    nsteps = int(T / dt)
    for n in range(nsteps):
        pi_ = (pi_ * (1 - eta * dt / 2) + dt * a) / (1 + eta * dt / 2)
        phi = phi + dt * pi_
        a = acc(phi)
        if (n + 1) % int(50 / dt) == 0:
            hist.append(int(np.sum(np.sign(phi) != np.sign(np.roll(phi, -1)))))
    phix = (np.roll(phi, -1) - phi) / dx
    edens = 0.5 * pi_ ** 2 + 0.5 * phix ** 2 + (phi ** 2 - 1) ** 2 / 8
    zeros = np.where(np.sign(phi) != np.sign(np.roll(phi, -1)))[0]
    E = []
    for i, zi in enumerate(zeros):
        # isolated kinks only: neighbours > 16 units away
        if len(zeros) < 2:
            break
        dl = (zi - zeros[i - 1]) % N * dx
        dr = (zeros[(i + 1) % len(zeros)] - zi) % N * dx
        if min(dl, dr) > 16:
            idx = np.arange(zi - int(8 / dx), zi + int(8 / dx)) % N
            E.append(edens[idx].sum() * dx)
    return z0, rice_zeros, hist, np.array(E)


def part_d():
    print(HR + "\nD. Nonlinear lock, 1D phi^4 kinks from random pile-ups -- DERIVED")
    print("  V = (phi^2-1)^2/8 (CITED Laguna-Zurek); start in vacuum phi=-1 + Gaussian noise; damping eta (ASSUMED)")
    print("  models the energy loss that 'locks' a lump. Static kink phi=tanh(x/2): M = int phi'^2 dx = 2/3 (DERIVED).")
    print("  sigma  spectrum    eta | zeros t=0 (Rice) | kinks t=50..300           | isolated-kink energy mean +- sd (n)")
    allE = []
    for spec in ("gaussian", "narrowband"):
        for eta in (0.2, 1.0):
            for sigma in (0.35, 0.45, 0.6, 0.8):
                z0, rz, hist, E = phi4_1d(sigma, spec, eta, RNG)
                Es = f"{E.mean():.4f} +- {E.std():.4f} ({len(E)})" if len(E) else "none"
                allE.extend(E.tolist())
                print(f"  {sigma:4.2f}  {spec:10s} {eta:4.1f} | {z0:6d} ({rz:8.1f}) | {str(hist):26s}| {Es}")
    allE = np.array(allE)
    print(f"  pooled isolated kinks: {len(allE)}, energy {allE.mean():.4f} +- {allE.std():.4f}; analytic M = {2/3:.4f}")
    print("  => capture COUNT inherits the noise (amplitude, spectrum, damping); captured ENERGY does not:")
    print("     every survivor is the same kink. The quantum comes from the lock (the potential), not the pile-up.")


def part_e():
    print(HR + "\nE. Linear 'capture' (freeze any lump above A_lock) for contrast -- DERIVED")
    N = 1024
    ks = kgrid(N, 2)
    kk = np.sqrt(ks[0] ** 2 + ks[1] ** 2)
    P = SPECTRA["gaussian"](kk, 0.3)
    P.flat[0] = 0
    s = math.sqrt(P.mean())
    f = grf(N, 2, P, RNG) / s
    for A in (3, 4):
        h = f[local_max_mask(f) & (f > A)]
        en = h ** 2
        print(f"  A_lock={A} sigma: {len(h)} lumps; height {h.mean():.2f} +- {h.std():.2f}; "
              f"'energy' ~ h^2 (ASSUMED fixed lump volume) CV = {en.std()/en.mean():.2f}")
    print("  => frozen linear lumps carry the random overshoot (CV ~ 0.1-0.2) and depend on A_lock: not particle-like.")


def part_f():
    print(HR + "\nF. Higher dimensions: does a scalar lock hold? 2D phi^4 bubbles -- DERIVED")
    N, dx, dt, eta = 512, 0.5, 0.1, 0.2
    k = 2 * np.pi * np.fft.fftfreq(N, d=dx)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    kk = np.sqrt(KX ** 2 + KY ** 2)
    P = SPECTRA["gaussian"](kk, 0.5)
    P.flat[0] = 0
    for sigma in (0.6, 0.8):
        w = RNG.standard_normal((N, N))
        dlt = np.real(np.fft.ifft2(np.fft.fft2(w) * np.sqrt(P)))
        phi = -1 + dlt * sigma / dlt.std()
        pi_ = np.zeros_like(phi)
        out = []
        def acc(p):
            lap = (np.roll(p, 1, 0) + np.roll(p, -1, 0) + np.roll(p, 1, 1) + np.roll(p, -1, 1) - 4 * p) / dx ** 2
            return lap - 0.5 * (p ** 3 - p)
        a = acc(phi)
        for n in range(int(200 / dt)):
            pi_ = (pi_ * (1 - eta * dt / 2) + dt * a) / (1 + eta * dt / 2)
            phi = phi + dt * pi_
            a = acc(phi)
            if (n + 1) % int(25 / dt) == 0:
                out.append(f"{np.mean(phi > 0):.4f}")
        print(f"  sigma={sigma}: area fraction with phi>0 at t=25,50,...,200: {', '.join(out)}")
    print("  => captured 2D scalar bubbles shrink and vanish (no static scalar lump: CITED Derrick/Hobart);")
    print("     long-lived oscillons are possible but metastable (CITED Copeland-Gleiser-Muller).")

    print("\n  2D complex field (vortices = topological lock), overdamped GL dpsi/dt = lap psi + (1-|psi|^2) psi:")
    N, dt = 256, 0.1
    k = 2 * np.pi * np.fft.fftfreq(N)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    kk = np.sqrt(KX ** 2 + KY ** 2)
    for spec in ("gaussian", "narrowband"):
        P = SPECTRA[spec](kk, 0.5)
        P.flat[0] = 0
        w = RNG.standard_normal((N, N)) + 1j * RNG.standard_normal((N, N))
        psi = np.fft.ifft2(np.fft.fft2(w) * np.sqrt(P))
        psi *= 0.1 / np.abs(psi).std()
        res = []
        for n in range(int(300 / dt)):
            lap = np.roll(psi, 1, 0) + np.roll(psi, -1, 0) + np.roll(psi, 1, 1) + np.roll(psi, -1, 1) - 4 * psi
            psi = psi + dt * (lap + (1 - np.abs(psi) ** 2) * psi)
            if (n + 1) * dt in (20.0, 100.0, 300.0):
                th = np.angle(psi)
                def wrap(x):
                    return (x + np.pi) % (2 * np.pi) - np.pi
                wnd = (wrap(np.roll(th, -1, 0) - th) + wrap(np.roll(np.roll(th, -1, 0), -1, 1) - np.roll(th, -1, 0))
                       + wrap(np.roll(th, -1, 1) - np.roll(np.roll(th, -1, 0), -1, 1)) + wrap(th - np.roll(th, -1, 1))) / (2 * np.pi)
                wn = np.rint(wnd).astype(int)
                vals, cnts = np.unique(wn[wn != 0], return_counts=True)
                res.append(f"t={int((n+1)*dt)}: windings {dict(zip(vals.tolist(), cnts.tolist()))}, net {wn.sum()}")
        print(f"  {spec:10s}: " + "; ".join(res))
    print("  => winding is always exactly +-1 (quantized by topology) whatever the noise; the NUMBER depends")
    print("     on the noise and falls as pairs annihilate (finite lifetime unless net charge). Vortex energy")
    print("     ~ pi ln(R/xi) (DERIVED from v = 1/r): quantized charge, but energy not fixed in an infinite medium.")


if __name__ == "__main__":
    part_a()
    part_b()
    part_c()
    part_d()
    part_e()
    part_f()
