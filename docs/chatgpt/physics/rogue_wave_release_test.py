#!/usr/bin/env python3
"""Rogue-wave release test (2026-12-02).

Question: could Dan's hopfion "knot lock/release" be a rogue-wave (Peregrine /
Akhmediev-breather) event in the superfluid-spacetime picture, and what would
that require and predict?

Labels: DERIVED (computed here from stated inputs), ASSUMED (model premise),
CITED (fetched 2026-12-02, quotes in docs/chatgpt/rogue-wave-release-test-2026-12-02.md,
or CITED in the repo where noted), FITTED (a number set to reproduce tau_c),
UNVERIFIED. Nothing is tuned to get a wanted answer.

Equation used throughout (normalized cubic NLS / GP):
    i psi_t + (1/2) psi_xx + sigma |psi|^2 psi = 0,
sigma = +1 focusing (attractive), sigma = -1 defocusing (repulsive, the repo's GP).
Numerics: symmetric split-step Fourier, periodic box, numpy only, fixed seed.
Run:  python3 docs/chatgpt/physics/rogue_wave_release_test.py   (~1-2 min)
"""
import math
import numpy as np

RNG = np.random.default_rng(20261202)
HR = "-" * 78

# ---------------- constants ----------------
h = 6.62607015e-34            # J s, exact (2019 SI)
e = 1.602176634e-19           # C, exact
c = 299792458.0               # m/s, exact
hbar = h / (2 * math.pi)
hbar_eVs = hbar / e
MEC2_eV = 0.51099895069e6     # CITED NIST CODATA (fetched 2026-12-02): 0.510 998 950 69(16) MeV
TAU_C = (0.35e-18, 0.9e-18)   # s, ASSUMED hypothesis window (paper v5.8)
XI_MAX = 2.3e-32              # m, CITED in repo (superfluid-superconducting-spacetime.md, LHAASO)
T_UNKNOT_COEF = 0.6           # repo hopfion_knot_tests.py: t_unknot ~ 0.6 (r0/xi)^2 xi/c_s (DERIVED there)
LAMBDA_IR = 800e-9            # m, ASSUMED typical Ti:sapphire RABBITT/streaking driver


def ssf(psi, k, dt, nsteps, sigma, record=None, every=1):
    """Symmetric split-step Fourier for i psi_t + 1/2 psi_xx + sigma|psi|^2 psi = 0 (1D or 2D)."""
    half_lin = np.exp(-0.5j * k * dt / 2)  # k is |k|^2 array
    out = []
    for n in range(nsteps):
        psi = np.fft.ifftn(np.fft.fftn(psi) * half_lin)
        psi = psi * np.exp(1j * sigma * np.abs(psi) ** 2 * dt)
        psi = np.fft.ifftn(np.fft.fftn(psi) * half_lin)
        if record is not None and (n + 1) % every == 0:
            out.append(record(psi, (n + 1) * dt))
    return psi, out


def peregrine(x, t):
    """CITED (Wikipedia 'Peregrine soliton', Peregrine 1983): normalized Peregrine breather."""
    return (1 - 4 * (1 + 2j * t) / (1 + 4 * x ** 2 + 4 * t ** 2)) * np.exp(1j * t)


def akhmediev(x, t, a):
    """CITED (Chin, Ashour, Belic arXiv:1607.04504 Eq. 1): first-order Akhmediev breather."""
    lam = math.sqrt(8 * a * (1 - 2 * a))
    Om = 2 * math.sqrt(1 - 2 * a)
    num = 2 * (1 - 2 * a) * np.cosh(lam * t) + 1j * lam * np.sinh(lam * t)
    den = math.sqrt(2 * a) * np.cos(Om * x) - np.cosh(lam * t)
    return (1 + num / den) * np.exp(1j * t), lam, Om


def mi_theory(kk):
    """CITED (Chin et al. 1510.08586 Eq. 8; Bogoliubov): focusing gain lam(k) = k sqrt(1 - k^2/4), |k|<2, U=1."""
    kk = np.abs(kk)
    return np.where(kk < 2, kk * np.sqrt(np.clip(1 - kk ** 2 / 4, 0, None)), 0.0)


def part_a():
    print(HR + "\nA. Modulational instability: defocusing vs focusing (plane wave + noise) -- DERIVED numerics")
    N, L = 1024, 40 * math.pi
    x = np.arange(N) * L / N
    kx = 2 * math.pi * np.fft.fftfreq(N, d=L / N)
    eps = 1e-6
    noise = eps * (RNG.standard_normal(N) + 1j * RNG.standard_normal(N))
    dt, T = 2e-3, 12.0
    res = {}
    for sigma, name in ((-1, "defocusing"), (+1, "focusing")):
        psi0 = np.ones(N, complex) + noise
        p0 = np.linalg.norm(psi0 - psi0.mean())
        snaps = []
        def rec(p, t):
            return t, np.abs(np.fft.fft(p)) / N, np.linalg.norm(p - p.mean()) / p0, np.abs(p).max()
        _, snaps = ssf(psi0.copy(), kx ** 2, dt, int(T / dt), sigma, rec, every=250)
        growth = max(s[2] for s in snaps)
        peak = max(s[3] for s in snaps)
        res[name] = (snaps, growth, peak)
        print(f"  {name:11s}: max perturbation-norm growth over t<= {T:.0f}: x{growth:9.3g};  max |psi| = {peak:.3f}")
    # growth-rate fit for focusing, linear stage t in [3, 9]
    snaps = res["focusing"][0]
    ts = np.array([s[0] for s in snaps])
    sel = (ts >= 3) & (ts <= 9)
    spec = np.array([s[1] for s in snaps])[sel]
    errs = []
    print("   k      fitted rate   theory k*sqrt(1-k^2/4)")
    for kv in (0.4, 0.8, 1.2, 1.414, 1.6, 1.8):
        idx = [np.argmin(np.abs(kx - kv)), np.argmin(np.abs(kx + kv))]
        amp = spec[:, idx].mean(axis=1)
        slope = np.polyfit(ts[sel], np.log(amp), 1)[0]
        th = float(mi_theory(kx[idx[0]]))
        errs.append(abs(slope - th))
        print(f"  {kx[idx[0]]:.3f}   {slope:8.4f}      {th:8.4f}")
    print(f"  max |fit - theory| over the band = {max(errs):.3f} (FITTED rates from simulation vs CITED formula)")
    print("  => defocusing plane wave is MI-stable (perturbation stays O(1)); focusing grows by orders of magnitude.")
    return res


def part_b():
    print(HR + "\nB. Peregrine and Akhmediev breathers vs numerical evolution -- DERIVED")
    N, L = 8192, 400.0
    x = (np.arange(N) - N // 2) * L / N
    kx = 2 * math.pi * np.fft.fftfreq(N, d=L / N)
    t0, dt = -4.0, 5e-4
    psi = peregrine(x, t0)
    psi_mid, _ = ssf(psi.copy(), kx ** 2, dt, int(-t0 / dt), +1)
    exact0 = peregrine(x, 0.0)
    err = np.abs(psi_mid - exact0).max()
    print(f"  Peregrine evolved t=-4 -> 0: numerical peak |psi| = {np.abs(psi_mid).max():.5f} "
          f"(exact 3, CITED 'three times the background'); max|num-exact| = {err:.2e}")
    psi_end, _ = ssf(psi_mid.copy(), kx ** 2, dt, int(-t0 / dt), +1)
    sym = np.abs(np.abs(psi_end) - np.abs(psi)).max()
    print(f"  time symmetry: max | |psi(x,+4)| - |psi(x,-4)| | = {sym:.2e}  (exact: psi(x,-t) = conj psi(x,t), DERIVED)")
    # Akhmediev breather a = 0.4
    a = 0.4
    lam_ab, Om = math.sqrt(8 * a * (1 - 2 * a)), 2 * math.sqrt(1 - 2 * a)
    nper = 8
    L2 = nper * 2 * math.pi / Om
    N2 = 1024
    x2 = (np.arange(N2) - N2 // 2) * L2 / N2
    k2 = 2 * math.pi * np.fft.fftfreq(N2, d=L2 / N2)
    ab0, _, _ = akhmediev(x2, -6.0, a)
    ab_num, _ = ssf(ab0, k2 ** 2, 5e-4, int(6.0 / 5e-4), +1)
    print(f"  Akhmediev a={a}: Omega={Om:.4f}, growth lam={lam_ab:.4f}; numerical peak at t=0 = {np.abs(ab_num).max():.4f}, "
          f"CITED 1+2 sqrt(2a) = {1 + 2 * math.sqrt(2 * a):.4f}")
    # first-formation time vs seed strength (maps Dan's 'strength' knob)
    print("  first-peak time vs seed amplitude (single mode at k_max = sqrt2, period box):")
    Lk = 4 * 2 * math.pi / math.sqrt(2)
    N3 = 512
    x3 = np.arange(N3) * Lk / N3
    k3 = 2 * math.pi * np.fft.fftfreq(N3, d=Lk / N3)
    tp = []
    for eps in (1e-2, 1e-4, 1e-6):
        p = 1 + eps * np.cos(math.sqrt(2) * x3)
        _, rr = ssf(p.astype(complex), k3 ** 2, 2e-3, int(30 / 2e-3), +1,
                    lambda q, t: (t, np.abs(q).max()), every=5)
        arr = np.array(rr)
        i = int(np.argmax(arr[:, 1] > 2.0))
        tp.append(arr[i, 0])
        print(f"    eps={eps:.0e}: |psi| first exceeds 2 at t = {arr[i,0]:.2f}")
    d1, d2 = tp[1] - tp[0], tp[2] - tp[1]
    print(f"    increments per x100 weaker seed: {d1:.2f}, {d2:.2f}; DERIVED expectation ln(100)/lam_max = {math.log(100):.2f}")
    print("  => release onset is gradual and logarithmic in trigger strength; the event itself is time-symmetric.")


def part_c_2d():
    print(HR + "\nC. 2D cubic NLS: focusing collapse vs defocusing spreading (Gaussian) -- DERIVED numerics")
    N, L = 256, 16.0
    g = (np.arange(N) - N // 2) * L / N
    X, Y = np.meshgrid(g, g, indexing="ij")
    k = 2 * math.pi * np.fft.fftfreq(N, d=L / N)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    K2 = KX ** 2 + KY ** 2
    for sigma, A in ((+1, 1.0), (+1, 3.0), (-1, 3.0)):
        psi = A * np.exp(-(X ** 2 + Y ** 2)).astype(complex)
        norm = float((np.abs(psi) ** 2).sum() * (L / N) ** 2)
        dt, t, peak, status = 1e-3, 0.0, A, "spread"
        while t < 3.0:
            psi, _ = ssf(psi, K2, dt, 10, sigma)
            t += 10 * dt
            peak = np.abs(psi).max()
            if not np.isfinite(peak) or peak > 8 * A:
                status = f"peak > 8x initial at t = {t:.2f} (resolution-limited: grid cannot follow the singularity)"
                break
        if status == "spread":
            status = f"peak at t=3: {peak:.3f} ({peak/A:.2f}x initial)"
        print(f"  {'focusing ' if sigma>0 else 'defocusing'} A={A}: norm={norm:6.2f} -> {status}")
    print("  => above a norm threshold the focusing 2D field collapses (CITED Malomed 1603.04097: critical collapse")
    print("     in 2D, supercritical in 3D); the defocusing field just spreads (repo: GP global well-posedness).")


def part_d():
    print(HR + "\nD. Scales: what nonlinearity would put a Peregrine/MI time at tau_c? -- DERIVED / FITTED")
    print("  Dimensional NLS: i hbar psi_t = -(hbar^2/2m) psi_xx + g|psi|^2 psi, U = |g| n0.")
    print("  Max MI rate = U/hbar; Peregrine duration ~ hbar/U (normalized units: lam_max = 1 at U=1).")
    for t in TAU_C:
        U = hbar_eVs / t
        l_e = hbar * c / e / math.sqrt(2 * MEC2_eV * U)   # hbar/sqrt(2 m U) with m = m_e
        print(f"  tau={t*1e18:.2f} as -> U = hbar/tau = {U:7.1f} eV (FITTED: one number in, one out); "
              f"U/m_e c^2 = {U/MEC2_eV:.2e}; MI length for m=m_e: {l_e:.2e} m; c*tau = {c*t:.2e} m")
    print("  Dimensionally sensible (keV energy, 0.1-0.3 nm length) but empty: any focusing NLS gives tau = hbar/U,")
    print("  so it restates tau_c as an energy. No prediction unless U is fixed independently.")
    print("  Vacuum-sector test: if the photon is the fluid's phonon, c_s^2 = g n/m < 0 for focusing, so")
    for t in TAU_C:
        print(f"    long-wavelength light would grow e-fold every {t*1e18:.2f} as, i.e. every {c*t*1e9:.2f} nm of travel -> EXCLUDED")
    print("  => a focusing region cannot be the vacuum's photon sector; it must be confined to matter (ASSUMED new).")
    # Hasimoto vortex-filament route
    print("\n  Vortex-filament route (no attractive interaction needed):")
    print("  LIA + Hasimoto map a vortex line in a REPULSIVE superfluid onto FOCUSING NLS (CITED Salman 1307.7531):")
    print("    beta^-1 i phi_t = -phi_ss - (1/2)|phi|^2 phi, phi = curvature*exp(i int torsion), beta = (Gamma/4pi) ln(R/a0).")
    print("  Rescaling to the normalized form (DERIVED): max MI rate = beta*kappa0^2/2.")
    print("  With Gamma = h/m (repo, CITED) and hbar/m = sqrt2 xi c_s: t_MI = 2 sqrt2 (r0/xi)^2/ln(r0/xi) * xi/c_s (kappa0 ~ 1/r0, ASSUMED).")
    for t in TAU_C:
        # solve 2sqrt2 q^2/ln q * xi/c = t with xi = XI_MAX, c_s = c
        lo, hi = 1.0001, 1e40
        target = t * c / XI_MAX
        for _ in range(300):
            mid = math.sqrt(lo * hi)
            if 2 * math.sqrt(2) * mid ** 2 / math.log(mid) < target:
                lo = mid
            else:
                hi = mid
        q = math.sqrt(lo * hi)
        print(f"    tau={t*1e18:.2f} as, xi = {XI_MAX:.1e} m (upper bound), c_s=c -> r0/xi = {q:.2e}, "
              f"r0 = {q*XI_MAX:.2e} m (FITTED by hand)")
    print(f"  Ratio to the repo's GP unknotting time 0.6 (r0/xi)^2 xi/c_s: t_MI/t_unknot = {2*math.sqrt(2)/T_UNKNOT_COEF:.2f}/ln(r0/xi)")
    print("  => same r0^2 scaling as untying: the breather time IS the knot's own dynamical time, so it inherits")
    print("     the same 'r0 chosen by hand' problem (repo commit 0eedd10 / hopfion tests). No new prediction.")


def part_e():
    print(HR + "\nE. Observability: a stochastic (rogue-triggered) release time -- DERIVED with ASSUMED shape")
    w = 2 * math.pi * c / LAMBDA_IR
    print(f"  ASSUMED 800 nm driver: omega = {w:.3e} rad/s; RABBITT sideband beats at 2 omega.")
    print("  If release times are exponential with mean tau (ASSUMED first-passage shape), the sideband contrast")
    print("  is multiplied by |<exp(i 2 omega t)>| = 1/sqrt(1 + (2 omega tau)^2):")
    for t in TAU_C:
        f = 1 / math.sqrt(1 + (2 * w * t) ** 2)
        print(f"    tau={t*1e18:.2f} as: contrast loss = {1-f:.1e}; mean delay shift = tau (same as a fixed delay)")
    print("  Each event is a pure time shift (|H| = 1), so total yield is unchanged: the paper's minimum-phase")
    print("  suppression/diversion bounds do not bite unless some events never release (that is diversion, |H|<1).")
    print("  The mean must still sit in the 0.35-0.9 as window; a heavy tail that pushed the mean above it is")
    print("  constrained by the same all-pass tests as a fixed delay. Heavy tails are visible only in single-event timing.")


def part_f_knobs():
    print(HR + "\nF. Dan's knobs -> NLS parameters (DERIVED mapping; 'none' = no counterpart)")
    rows = [
        ("amplitude", "background density n0 (U = |g| n0)", "sets MI rate U/hbar and Peregrine width"),
        ("strength", "seed size eps, or |g|", "onset time ~ ln(1/eps)/lam (Part B)"),
        ("frequency", "modulation wavenumber k", "only |k| < 2 sqrt(m U)/hbar grows: a real frequency gate"),
        ("angle of incidence", "2D wavevector (kx, ky)", "isotropic NLS: none (gain depends on |k| only); needs anisotropic dispersion (new)"),
        ("  (vortex route)", "helix torsion tau0", "Galilean shift only (CITED invariance): changes speed 2 tau0, not growth"),
        ("tension gate (carabiner)", "threshold", "1D MI has a k cutoff but no amplitude threshold; 2D/3D collapse has a norm threshold (Part C) but it is runaway, not a gate; vortex route: reconnection when strands come within ~xi"),
        ("spread", "noise bandwidth / initial width", "noise outside the MI band does not grow (Part A)"),
        ("gradual release / finite time", "MI growth + rational Peregrine rise", "yes: gradual, not instant"),
        ("lock/unlock hysteresis", "none in integrable 1D NLS", "breathers return to background (CITED Fermi-Pasta-Ulam recurrence, 1510.08586); needs dissipation or a topology change (reconnection)"),
    ]
    for a, b, cc in rows:
        print(f"  {a:26s} -> {b:38s} | {cc}")


if __name__ == "__main__":
    part_a()
    part_b()
    part_c_2d()
    part_d()
    part_e()
    part_f_knobs()
    print(HR + "\nVERDICT (summary): scalar focusing NLS in the vacuum is EXCLUDED; a rogue-wave release is viable only")
    print("with a new assumption (focusing confined to matter, or the Hasimoto vortex-filament route), and then")
    print("its time scale is fitted, not predicted. See the .md for details.")
