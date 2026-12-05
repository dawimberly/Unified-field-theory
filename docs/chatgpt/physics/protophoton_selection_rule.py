#!/usr/bin/env python3
"""PHY-72: Dan's 'protophoton' hypothesis vs the dipole selection rule.

Parts
  fdtd   : 3D Yee (Maxwell-limit of compact U(1)) lattice, driven sources with
           defined angular structure; radiated power per multipole (l,m,E/M)
           and angular momentum flux per unit energy (photon units m = Lz*w/P).
  knot   : 'released knot' = linked / unlinked magnetic flux rings with E=0,
           free (spectral) Maxwell release; helicity content N+ - N-,
           total photon number, Jz, vs Moffatt linking 2*Lk*Phi^2.
Numpy only. Units: lattice h=1, c=1, Heaviside-Lorentz, hbar=1 where quoted.
Checkpoints -> /tmp/proto/*.json
"""
import sys, json, math, time, os
import numpy as np

OUT = os.environ.get("PROTO_OUT", "/tmp/proto")
os.makedirs(OUT, exist_ok=True)

def save(name, obj):
    with open(os.path.join(OUT, name), "w") as f:
        json.dump(obj, f, indent=1, default=float)

# ---------------------------------------------------------------- special fns
def sph_hankel1(l, x):
    """spherical Hankel h_l^(1)(x) by upward recursion (fine for x > l-ish)."""
    h0 = -1j * np.exp(1j * x) / x
    if l == 0:
        return h0
    h1 = (-1j / x - 1) * np.exp(1j * x) / x
    for n in range(1, l):
        h0, h1 = h1, (2 * n + 1) / x * h1 - h0
    return h1

def ylm_table(lmax, theta, phi):
    """orthonormal complex Y_lm(theta, phi) for 0<=l<=lmax, -l<=m<=l."""
    x = np.cos(theta)
    Y = {}
    # associated Legendre P_l^m (Condon-Shortley) via standard recursion
    P = {}
    sx = np.sqrt(1 - x * x)
    for m in range(lmax + 1):
        pmm = np.ones_like(x)
        if m > 0:
            pmm = (-1) ** m * np.prod(np.arange(1, 2 * m, 2)) * sx ** m
        P[(m, m)] = pmm
        if m < lmax:
            P[(m + 1, m)] = x * (2 * m + 1) * pmm
        for l in range(m + 2, lmax + 1):
            P[(l, m)] = ((2 * l - 1) * x * P[(l - 1, m)] - (l + m - 1) * P[(l - 2, m)]) / (l - m)
    for l in range(lmax + 1):
        for m in range(0, l + 1):
            nrm = math.sqrt((2 * l + 1) / (4 * math.pi) * math.factorial(l - m) / math.factorial(l + m))
            Y[(l, m)] = nrm * P[(l, m)] * np.exp(1j * m * phi)
            if m > 0:
                Y[(l, -m)] = (-1) ** m * np.conj(Y[(l, m)])
    return Y

def trilinear(a, pts):
    """periodic trilinear interpolation of grid array a at float index pts (n,3)."""
    N = a.shape
    i0 = np.floor(pts).astype(int)
    f = pts - i0
    out = 0.0
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                w = (f[:, 0] if dx else 1 - f[:, 0]) * (f[:, 1] if dy else 1 - f[:, 1]) * (f[:, 2] if dz else 1 - f[:, 2])
                out = out + w * a[(i0[:, 0] + dx) % N[0], (i0[:, 1] + dy) % N[1], (i0[:, 2] + dz) % N[2]]
    return out

# ---------------------------------------------------------------- FDTD
def fdtd_run(src, N=128, lam=16.0, a=0.0, s=1.5, R=20.0, W=24, dt=0.5,
             nperiods_meas=3, t_end=None, lmax=6, ntheta=24, nphi=48, label=""):
    """Drive J(x,t)=Re[j(x) e^{-iwt}]*ramp; return multipole powers & Lz flux."""
    t0 = time.time()
    w = 2 * math.pi / lam
    # Yee 1D numerical dispersion for k (axis-aligned): sin(w dt/2)/dt = sin(k/2)
    k = 2 * math.asin(math.sin(w * dt / 2) / dt)
    T = lam  # period (c=1)
    ramp_T = 2 * T
    if t_end is None:
        t_end = ramp_T + R + 3 * T + nperiods_meas * T
    nsteps = int(round(t_end / dt))
    meas_start = t_end - nperiods_meas * T
    c0 = N / 2.0
    idx = np.arange(N, dtype=np.float32)
    # staggered coordinates (relative to centre): E_x at (i+1/2, j, k) etc.
    def coords(off):
        X = idx[:, None, None] + off[0] - c0
        Y = idx[None, :, None] + off[1] - c0
        Z = idx[None, None, :] + off[2] - c0
        return X, Y, Z
    Eoff = [(0.5, 0, 0), (0, 0.5, 0), (0, 0, 0.5)]
    Boff = [(0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)]
    # source current profile j(x) (complex) on E positions
    jre, jim = [], []
    for comp in range(3):
        X, Y, Z = coords(Eoff[comp])
        jc = src(X, Y, Z, comp, s, a)
        jc = np.broadcast_to(jc, (N, N, N))
        jre.append(np.ascontiguousarray(jc.real, dtype=np.float32))
        jim.append(np.ascontiguousarray(jc.imag, dtype=np.float32))
    # sponge (graded, quadratic)
    d = np.minimum(idx, N - 1 - idx)
    sig1 = np.where(d < W, 0.35 * ((W - d) / W) ** 2, 0.0).astype(np.float32)
    damp = np.exp(-dt * (sig1[:, None, None] + sig1[None, :, None] + sig1[None, None, :])).astype(np.float32)
    E = [np.zeros((N, N, N), np.float32) for _ in range(3)]
    B = [np.zeros((N, N, N), np.float32) for _ in range(3)]
    # measurement sphere (Gauss-Legendre in cos theta)
    xg, wg = np.polynomial.legendre.leggauss(ntheta)
    th = np.arccos(xg)
    ph = (np.arange(nphi) + 0.5) * 2 * math.pi / nphi
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    wq = (wg[:, None] * np.ones(nphi)[None, :] * 2 * math.pi / nphi).ravel()
    nhat = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)], -1).reshape(-1, 3)
    pts = nhat * R + c0
    Et = np.zeros((3, len(wq)), complex)
    Bt = np.zeros((3, len(wq)), complex)
    roll = np.roll
    for n in range(nsteps):
        t = n * dt
        # B half-step: B -= dt curl E (forward differences); B at t+dt/2
        dEz_dy = roll(E[2], -1, 1) - E[2]; dEy_dz = roll(E[1], -1, 2) - E[1]
        dEx_dz = roll(E[0], -1, 2) - E[0]; dEz_dx = roll(E[2], -1, 0) - E[2]
        dEy_dx = roll(E[1], -1, 0) - E[1]; dEx_dy = roll(E[0], -1, 1) - E[0]
        B[0] -= dt * (dEz_dy - dEy_dz); B[1] -= dt * (dEx_dz - dEz_dx); B[2] -= dt * (dEy_dx - dEx_dy)
        for c in range(3): B[c] *= damp
        th_ = t + dt / 2
        rp = 1.0 if th_ >= ramp_T else math.sin(0.5 * math.pi * th_ / ramp_T) ** 2
        cs, sn = math.cos(w * th_), math.sin(w * th_)
        dBz_dy = B[2] - roll(B[2], 1, 1); dBy_dz = B[1] - roll(B[1], 1, 2)
        dBx_dz = B[0] - roll(B[0], 1, 2); dBz_dx = B[2] - roll(B[2], 1, 0)
        dBy_dx = B[1] - roll(B[1], 1, 0); dBx_dy = B[0] - roll(B[0], 1, 1)
        curl = (dBz_dy - dBy_dz, dBx_dz - dBz_dx, dBy_dx - dBx_dy)
        for c in range(3):
            # Re[j e^{-iwt}] = jre cos + jim sin
            E[c] += dt * (curl[c] - rp * (jre[c] * cs + jim[c] * sn))
            E[c] *= damp
        tE = t + dt
        if tE >= meas_start:
            phE = np.exp(1j * w * tE) * dt * 2 / (nperiods_meas * T)
            phB = np.exp(1j * w * (t + dt / 2)) * dt * 2 / (nperiods_meas * T)
            for c in range(3):
                Et[c] += phE * trilinear(E[c], pts - np.array(Eoff[c]))
                Bt[c] += phB * trilinear(B[c], pts - np.array(Boff[c]))
    # complex amplitudes: F(t) = Re[Ft e^{-iwt}]
    Er = np.einsum("in,ni->n", Et, nhat)
    Br = np.einsum("in,ni->n", Bt, nhat)
    Y = ylm_table(lmax, TH.ravel(), PH.ravel())
    res = {"label": label, "N": N, "lam": lam, "k": k, "w": w, "a": a, "s": s, "R": R,
           "ka": k * a, "ks": k * s, "multipoles": {}}
    PE = PM = 0.0
    Ptot_mp = 0.0; Lz_mp = 0.0
    for (l, m), Ylm in Y.items():
        cE = np.sum(wq * Er * np.conj(Ylm)); cM = np.sum(wq * Br * np.conj(Ylm))
        if l == 0:
            res["c00_E"] = abs(cE); res["c00_M"] = abs(cM)
            continue
        hl = abs(sph_hankel1(l, k * R))
        fac = 1.0 / (l * (l + 1) * hl ** 2)
        pE = abs(cE) ** 2 * fac; pM = abs(cM) ** 2 * fac
        res["multipoles"][f"{l},{m}"] = {"PE": pE, "PM": pM}
        Ptot_mp += pE + pM; Lz_mp += m * (pE + pM)
    # direct Poynting power and angular momentum flux (time averaged)
    S = 0.5 * np.real(np.cross(Et.T, np.conj(Bt.T)))
    P_direct = R ** 2 * np.sum(wq * np.einsum("ni,ni->n", S, nhat))
    nxE = np.cross(nhat, Et.T); nxB = np.cross(nhat, Bt.T)
    Lflux = -R ** 3 * 0.5 * np.real(np.conj(Er)[:, None] * nxE + np.conj(Br)[:, None] * nxB)
    Lz_direct = np.sum(wq * Lflux[:, 2])
    # normalise multipole powers to fractions
    fr = {}
    for key, v in res["multipoles"].items():
        v["fE"] = v["PE"] / Ptot_mp; v["fM"] = v["PM"] / Ptot_mp
    byl = {}
    for key, v in res["multipoles"].items():
        l = int(key.split(",")[0])
        byl.setdefault(l, [0.0, 0.0]); byl[l][0] += v["fE"]; byl[l][1] += v["fM"]
    res["by_l"] = {str(l): {"E": e, "M": mm} for l, (e, mm) in sorted(byl.items())}
    res["P_direct"] = P_direct
    res["P_mp_unnormalised"] = Ptot_mp
    res["photon_m_from_multipoles"] = Lz_mp / Ptot_mp           # <m> per photon
    res["photon_m_direct"] = Lz_direct * w / P_direct if P_direct != 0 else None  # Lz*w/P
    res["Er_rms"] = float(np.sqrt(np.mean(abs(Er) ** 2)))
    res["Etan_rms"] = float(np.sqrt(np.mean(np.sum(abs(Et) ** 2, 0)) ))
    # source strength int |j|^2 dV (for absolute comparisons between sources)
    res["j2"] = float(sum(np.sum(jre[c].astype(float) ** 2 + jim[c].astype(float) ** 2) for c in range(3)))
    res["seconds"] = time.time() - t0
    return res

def g(X, Y, Z, s):
    return np.exp(-(X * X + Y * Y + Z * Z) / (2 * s * s))

def src_dipole_z(X, Y, Z, comp, s, a):        # E1, m=0
    return (g(X - a, Y, Z, s) if comp == 2 else 0 * X) + 0j
def src_rot(X, Y, Z, comp, s, a):              # E1, m=+1 : (x + i y) e^{-iwt}
    if comp == 0: return g(X, Y, Z, s) + 0j
    if comp == 1: return 1j * g(X, Y, Z, s)
    return 0 * X + 0j
def src_breathing(X, Y, Z, comp, s, a):        # radial current: Delta L = 0 'monopole'
    r = (X, Y, Z)[comp]
    return r * g(X, Y, Z, s) + 0j
def src_linquad(X, Y, Z, comp, s, a):          # +z dipole at z=+a, -z dipole at z=-a : E2 m=0
    return ((g(X, Y, Z - a, s) - g(X, Y, Z + a, s)) if comp == 2 else 0 * X) + 0j
def src_loop(X, Y, Z, comp, s, a):             # azimuthal current loop: M1 m=0
    if comp == 0: return -Y * g(X, Y, Z, s) + 0j
    if comp == 1: return X * g(X, Y, Z, s) + 0j
    return 0 * X + 0j
SRC = {"dipole_z": src_dipole_z, "rotating_dipole": src_rot, "breathing": src_breathing,
       "linear_quadrupole": src_linquad, "current_loop": src_loop}

def fdtd_main(which):
    jobs = []
    if which in ("all", "basic"):
        jobs += [("dipole_z", 0.0), ("rotating_dipole", 0.0), ("breathing", 0.0),
                 ("linear_quadrupole", 2.0), ("current_loop", 0.0)]
    if which in ("all", "sweep"):
        jobs += [("dipole_z", a) for a in (0.5, 1.0, 2.0, 3.0, 4.0, 6.0)]
    jobs = [(n, a, 16.0) for n, a in jobs]
    if which in ("all", "lattice"):   # lattice-artefact check: finer sampling of the wavelength
        jobs += [("breathing", 0.0, 24.0), ("breathing", 0.0, 32.0), ("rotating_dipole", 0.0, 24.0),
                 ("dipole_z", 0.0, 24.0)]
    for name, a, lam in jobs:
        tag = "" if lam == 16.0 else f"_lam{lam:g}"
        fn = os.path.join(OUT, f"fdtd_{name}_a{a:g}{tag}.json")
        if os.path.exists(fn):
            print("skip", fn); continue
        r = fdtd_run(SRC[name], a=a, lam=lam, label=name)
        save(os.path.basename(fn), r)
        bl = r["by_l"]
        print(f"{name:18s} lam={lam:g} a={a:g} ka={r['ka']:.3f} " + " ".join(f"l{l}:E{v['E']:.2e}/M{v['M']:.2e}" for l, v in list(bl.items())[:3]) +
              f" <m>mp={r['photon_m_from_multipoles']:+.4f} <m>dir={r['photon_m_direct']:+.4f} P={r['P_direct']:.3e} c00E={r['c00_E']:.2e} ({r['seconds']:.0f}s)", flush=True)

# ---------------------------------------------------------------- knot release
def ring_field(G, centre, normal, R0, w, Phi):
    """Gaussian flux tube along a circle; returns B (3,N,N,N)."""
    X, Y, Z = G
    n = np.asarray(normal, float); n /= np.linalg.norm(n)
    rel = np.stack([X - centre[0], Y - centre[1], Z - centre[2]])
    zc = np.tensordot(n, rel, 1)
    inplane = rel - zc[None] * n[:, None, None, None]
    rho = np.sqrt(np.sum(inplane ** 2, 0)) + 1e-12
    d2 = (rho - R0) ** 2 + zc ** 2
    tang = np.cross(n[None, :], (inplane / rho).reshape(3, -1).T).T.reshape(rel.shape)
    return Phi / (math.pi * w * w) * np.exp(-d2 / (w * w)) * tang

def knot_main():
    N, L = 128, 12.0
    h = L / N
    x = (np.arange(N) - N / 2) * h
    G = np.meshgrid(x, x, x, indexing="ij")
    kx = 2 * np.pi * np.fft.fftfreq(N, d=h)
    K = np.meshgrid(kx, kx, kx, indexing="ij")
    k2 = K[0] ** 2 + K[1] ** 2 + K[2] ** 2
    kk = np.sqrt(k2); kk[0, 0, 0] = 1.0
    R0, w, Phi = 2.0, 0.35, 1.0
    cases = {
        "hopf_link_Lk+1": [((0, 0, 0), (0, 0, 1)), ((R0, 0, 0), (0, 1, 0))],
        "hopf_link_Lk-1": [((0, 0, 0), (0, 0, 1)), ((R0, 0, 0), (0, -1, 0))],
        "unlinked_Lk0":   [((0, 0, 0), (0, 0, 1)), ((3.2 * R0, 0, 0), (0, 1, 0))],
        "single_ring":    [((0, 0, 0), (0, 0, 1))],
    }
    # helicity basis via projection: for each k, P_lambda = (1/2)(P_T + i*lambda*khat x)
    res = {}
    dV = h ** 3
    for name, rings in cases.items():
        Bx = sum(ring_field(G, c, nrm, R0, w, Phi) for c, nrm in rings)
        Bk = np.stack([np.fft.fftn(Bx[i]) for i in range(3)])
        # transverse projection (divergence cleaning)
        kd = (K[0] * Bk[0] + K[1] * Bk[1] + K[2] * Bk[2]) / np.where(k2 == 0, 1, k2)
        Bk = Bk - np.stack(K) * kd
        Bk[:, 0, 0, 0] = 0
        # Coulomb-gauge A_k = i k x B_k / k^2
        kxB = np.stack([K[1] * Bk[2] - K[2] * Bk[1], K[2] * Bk[0] - K[0] * Bk[2], K[0] * Bk[1] - K[1] * Bk[0]])
        Ak = 1j * kxB / np.where(k2 == 0, 1, k2)
        # Parseval: sum_x f g = (1/N^3) sum_k f_k conj(g_k)
        Hm = np.real(np.sum(Ak * np.conj(Bk))) / N ** 3 * dV        # int A.B
        U = 0.5 * np.sum(np.abs(Bk) ** 2) / N ** 3 * dV               # energy (E=0)
        # helicity components: B_lambda = (1/2)(B + i*lambda*khat x B)  (i khat x eps_l = l eps_l)
        khxB = kxB / kk
        Np = Nm = 0.0; Up = Um = 0.0
        for lam_ in (+1, -1):
            Bl = 0.5 * (Bk + 1j * lam_ * khxB)
            el = np.sum(np.abs(Bl) ** 2, 0) / N ** 3 * dV
            Ul = 0.5 * np.sum(el)                 # energy in helicity lam (E=0 snapshot; time-avg identical)
            Nl = 0.5 * np.sum(el / kk)            # photons: U_l(k)/k   (hbar=c=1)
            if lam_ > 0: Np, Up = Nl, Ul
            else: Nm, Um = Nl, Ul
        Hem = 0.5 * Hm                            # EM helicity (1/2)int(A.B + C.E), E=C=0
        # total angular momentum and momentum vanish identically for E=0 (S = E x B = 0)
        r = {"Phi": Phi, "R0": R0, "w": w, "h": h, "Hm_intAB": Hm, "Hm_over_2Phi2": Hm / (2 * Phi ** 2),
             "H_EM": Hem, "N_plus": Np, "N_minus": Nm, "N_plus_minus_N_minus": Np - Nm,
             "check_H_EM_equals_Nplus_minus_Nminus": (Np - Nm) / Hem if abs(Hem) > 1e-9 else None,
             "N_total": Np + Nm, "U": U, "U_split": [Up, Um], "mean_k": U / (Np + Nm),
             "net_helicity_fraction": (Np - Nm) / (Np + Nm), "Jz": 0.0, "P": 0.0}
        res[name] = r
        print(name, {kk_: (round(v, 5) if isinstance(v, float) else v) for kk_, v in r.items()}, flush=True)
    # convert to quantised compact-U(1) flux: Phi0 = 2 pi / e, e^2 = 4 pi alpha (HL, hbar=c=1)
    alpha = 7.2973525643e-3     # CITED CODATA 2022 (NIST, fetched 2026-12-04)
    Phi0_sq = 4 * math.pi ** 2 / (4 * math.pi * alpha)
    hl = res["hopf_link_Lk+1"]
    res["quantised"] = {
        "alpha": alpha, "Phi0_sq=pi/alpha": Phi0_sq,
        "net_helicity_units_per_link": hl["N_plus_minus_N_minus"] * Phi0_sq / hl["Phi"] ** 2,
        "total_photons_per_link_this_geometry": hl["N_total"] * Phi0_sq / hl["Phi"] ** 2,
        "alpha_needed_for_one_unit": math.pi,
        "note": "H_EM = Lk*Phi^2 (E=0 start); H_EM = N+ - N- in hbar units; one net unit per link needs Phi^2=1 i.e. e^2 = 4 pi^2, alpha = pi",
    }
    print(res["quantised"])
    save("knot_release.json", res)

if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    if part == "knot":
        knot_main()
    elif part.startswith("fdtd"):
        fdtd_main(part.split(":")[1] if ":" in part else "all")
    else:
        knot_main(); fdtd_main("all")
