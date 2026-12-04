#!/usr/bin/env python3
"""Emergent-electromagnetism test in a defocusing Gross-Pitaevskii superfluid (2026-12-04).

Question (Dan / PHY-68): does the fluid's OWN motion produce electromagnetism?  Four parts:
 1. 2D vortex-charge duality: pair interaction (log = 2D Coulomb, charge ~ circulation quanta),
    Magnus <-> Lorentz (E x B drift: vortex carried by background flow), like vs opposite sign,
    annihilation -> phonon ("radiation") emission.
 2. 3D: vortex LINES (rings): self-velocity vs Roberts-Grant / Biot-Savart, ring-ring (leapfrog)
    vs Biot-Savart filament model, far field on axis (dipole 1/z^3?).
 3. Photon test: Bogoliubov spectrum and polarisation count; transverse current at linear order.
 4. Coupling: is the analog fine-structure constant a pure number fixed by the model?
Model (ASSUMED): i psi_t = -1/2 lap psi + g(|psi|^2 - 1) psi, hbar = m = n0 = 1, g = 1/2
 => healing length xi = hbar/sqrt(2 m g n0) = 1 (Roberts-Grant / Zuccher-Caliari normalisation),
 c_s = sqrt(g) = 0.7071, circulation quantum kappa = 2*pi.  Periodic boxes, split-step Fourier.
Labels: DERIVED (computed here), ASSUMED (model/definition), CITED (fetched 2026-12-04, see doc),
FITTED (none used as tuning; slopes are fits to simulation output and labelled DERIVED-fit), UNVERIFIED.
Usage: emergent_em_test.py pair2d|dyn2d|ring3d|leap3d|spec3d|report [--h H] ...  (checkpoints /tmp/em)
"""
import numpy as np, json, sys, os, time, argparse

OUT = os.environ.get("EM_OUT", "/tmp/em")
G = 0.5
TWO_PI = 2 * np.pi


def save(name, obj):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, name)
    with open(p + ".tmp", "w") as f:
        json.dump(obj, f, indent=1, default=float)
    os.replace(p + ".tmp", p)


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ---------------------------------------------------------------- 1a static pair energies (2D)
def pair_energy(h, Rb, vort, iters_T=40.0, tol=1e-9):
    """Constrained minimum of GP energy with the phase held at the point-vortex phase (ASSUMED
    constraint: pins the vortices; amplitude relaxed by gradient flow, a=1 outside r>Rb)."""
    N = int(round(2 * (Rb + 4) / h)); N += N % 2
    x = (np.arange(N) - N / 2 + 0.5) * h
    X, Y = np.meshgrid(x, x, indexing="ij")
    gs2 = np.zeros_like(X); gx = np.zeros_like(X); gy = np.zeros_like(X)
    a = np.ones_like(X)
    for (s, xv, yv) in vort:
        dx = X - xv; dy = Y - yv; r2 = dx * dx + dy * dy
        gx += -s * dy / r2; gy += s * dx / r2
        a *= np.sqrt(r2 / (r2 + 2.0))
    gs2 = gx * gx + gy * gy
    inside = (X * X + Y * Y) < Rb * Rb
    a[~inside] = 1.0
    dt = 0.2 * h * h
    nit = int(iters_T / dt)

    def energy(a):
        ax = (np.roll(a, -1, 0) - np.roll(a, 1, 0)) / (2 * h)
        ay = (np.roll(a, -1, 1) - np.roll(a, 1, 1)) / (2 * h)
        e = 0.5 * (ax * ax + ay * ay) + 0.5 * a * a * gs2 + 0.5 * G * (a * a - 1) ** 2
        return float(np.sum(e[inside]) * h * h)
    Eold = energy(a)
    for it in range(nit):
        lap = (np.roll(a, 1, 0) + np.roll(a, -1, 0) + np.roll(a, 1, 1) + np.roll(a, -1, 1) - 4 * a) / (h * h)
        a = a - dt * (-0.5 * lap + 0.5 * gs2 * a + G * (a * a - 1) * a)
        a[~inside] = 1.0
        if it % 400 == 399:
            E = energy(a)
            if abs(E - Eold) < tol * max(1.0, abs(E)):
                break
            Eold = E
    return energy(a)


def stage_pair2d(h):
    Rb = 64.0
    ds = [4, 6, 8, 12, 16, 24]
    res = {"h": h, "Rb": Rb, "ds": ds, "configs": {}}
    E0 = pair_energy(h, Rb, [])  # control: no vortex -> 0
    res["E_novortex"] = E0
    # single-vortex energy vs box radius (control: slope pi s^2 n0 per ln R)
    single = {}
    for s in (1, 2):
        single[s] = [pair_energy(h, R, [(s, 0.0, 0.0)]) for R in (24.0, 32.0, 48.0, 64.0)]
    res["single"] = {"R": [24, 32, 48, 64], "E1": single[1], "E2": single[2]}
    for (s1, s2) in [(1, -1), (1, 1), (2, -1), (2, 1)]:
        Es = []
        for d in ds:
            Es.append(pair_energy(h, Rb, [(s1, -d / 2, 0.0), (s2, d / 2, 0.0)]))
            log("pair", h, s1, s2, d, Es[-1])
        res["configs"][f"{s1},{s2}"] = Es
        save(f"pair2d_h{h}.json", res)
    res["done"] = True
    save(f"pair2d_h{h}.json", res)


# ---------------------------------------------------------------- 2D dynamics helpers
def kgrid(N, h):
    return TWO_PI * np.fft.fftfreq(N, d=h)


def imprint2d(X, Y, L, vort, M=3):
    """Periodic phase: sum_j s_j sum_n arg sin(pi (z - z_j - i n L)/L) (exactly periodic in x;
    periodic in y when sum_j s_j x_j = 0, which all configurations here satisfy)."""
    Z = X + 1j * Y
    ph = np.zeros(X.shape); amp = np.ones(X.shape)
    for (s, xv, yv) in vort:
        zj = xv + 1j * yv
        for n in range(-M, M + 1):
            ph += s * np.angle(np.sin(np.pi * (Z - zj - 1j * n * L) / L))
        # amplitude from nearest periodic image
        dx = (X - xv + L / 2) % L - L / 2; dy = (Y - yv + L / 2) % L - L / 2
        r2 = dx * dx + dy * dy
        amp *= np.sqrt(r2 / (r2 + 2.0)) ** abs(s) if s != 0 else 1.0
    return amp * np.exp(1j * ph)


def pv_velocity(pos, sgn, L, M=3):
    """Point-vortex velocity on the periodic box, same convention as imprint2d (DERIVED)."""
    v = np.zeros((len(pos), 2))
    for i in range(len(pos)):
        w = 0j
        zi = pos[i][0] + 1j * pos[i][1]
        for j in range(len(pos)):
            zj = pos[j][0] + 1j * pos[j][1]
            for n in range(-M, M + 1):
                if i == j and n == 0:
                    continue
                w += -1j * sgn[j] * (np.pi / L) / np.tan(np.pi * (zi - zj - 1j * n * L) / L)
        v[i] = [w.real, -w.imag]
    return v


def find_vortices(psi, x, h):
    """Plaquette winding; sub-cell position from bilinear zero of psi (DERIVED)."""
    ph = np.angle(psi)
    def wrap(a): return (a + np.pi) % TWO_PI - np.pi
    p00 = ph; p10 = np.roll(ph, -1, 0); p11 = np.roll(p10, -1, 1); p01 = np.roll(ph, -1, 1)
    w = wrap(p10 - p00) + wrap(p11 - p10) + wrap(p01 - p11) + wrap(p00 - p01)
    W = np.rint(w / TWO_PI).astype(int)
    idx = np.argwhere(W != 0)
    out = []
    N = psi.shape[0]
    for (i, j) in idx:
        a = psi[i, j]; b = psi[(i + 1) % N, j] - a; c = psi[i, (j + 1) % psi.shape[1]] - a
        d = psi[(i + 1) % N, (j + 1) % psi.shape[1]] - psi[(i + 1) % N, j] - psi[i, (j + 1) % psi.shape[1]] + a
        u, v = 0.5, 0.5
        for _ in range(8):
            f = a + b * u + c * v + d * u * v
            fu = b + d * v; fv = c + d * u
            J = np.array([[fu.real, fv.real], [fu.imag, fv.imag]])
            try:
                du = np.linalg.solve(J, [-f.real, -f.imag])
            except np.linalg.LinAlgError:
                break
            u += du[0]; v += du[1]
        u = min(max(u, -0.5), 1.5); v = min(max(v, -0.5), 1.5)
        out.append((x[i] + u * h, x[j] + v * h, int(W[i, j])))
    return out


def energies2d(psi, KX, KY, h):
    """Incompressible / compressible kinetic, quantum-pressure and interaction energy (Nore-type
    Helmholtz split of sqrt(n) v; DERIVED)."""
    pk = np.fft.fft2(psi)
    px = np.fft.ifft2(1j * KX * pk); py = np.fft.ifft2(1j * KY * pk)
    n = np.abs(psi) ** 2; a = np.sqrt(n) + 1e-12
    wx = np.imag(np.conj(psi) * px) / a; wy = np.imag(np.conj(psi) * py) / a
    wxk = np.fft.fft2(wx); wyk = np.fft.fft2(wy)
    K2 = KX ** 2 + KY ** 2; K2[0, 0] = 1.0
    dot = (KX * wxk + KY * wyk) / K2
    cxk = KX * dot; cyk = KY * dot
    norm = h * h / wx.size
    Ec = 0.5 * norm * float(np.sum(np.abs(cxk) ** 2 + np.abs(cyk) ** 2))
    Etot_k = 0.5 * norm * float(np.sum(np.abs(wxk) ** 2 + np.abs(wyk) ** 2))
    ak = np.fft.fft2(np.sqrt(n))
    Eq = 0.5 * norm * float(np.sum(K2 * np.abs(ak) ** 2) - 0)  # K2[0,0]=1 times |a_0|^2 removed below
    Eq -= 0.5 * norm * float(np.abs(ak[0, 0]) ** 2)
    Ei = 0.5 * G * float(np.sum((n - 1) ** 2)) * h * h
    return {"Einc": Etot_k - Ec, "Ecomp": Ec, "Eq": Eq, "Eint": Ei}


def run2d(name, h, L, vort, vb=(0.0, 0.0), T=40.0, dt=0.02, every=1.0, track=True):
    N = int(round(L / h)); N += N % 2; L = N * h
    x = (np.arange(N) - N / 2) * h + 0.25 * h  # vortices placed off grid nodes
    X, Y = np.meshgrid(x, x, indexing="ij")
    psi = imprint2d(X, Y, L, vort).astype(np.complex128)
    mx = int(round(vb[0] * L / TWO_PI)); my = int(round(vb[1] * L / TWO_PI))
    kb = (TWO_PI * mx / L, TWO_PI * my / L)
    psi *= np.exp(1j * (kb[0] * X + kb[1] * Y))
    k = kgrid(N, h); KX, KY = np.meshgrid(k, k, indexing="ij")
    kin = np.exp(-0.5j * dt * (KX ** 2 + KY ** 2))
    rec = []
    nsteps = int(round(T / dt)); nev = int(round(every / dt))
    for it in range(nsteps + 1):
        if it % nev == 0:
            t = it * dt
            r = {"t": t}
            vs = find_vortices(psi, x, h)
            r["vort"] = vs
            r.update(energies2d(psi, KX, KY, h))
            rec.append(r)
        if it == nsteps:
            break
        psi *= np.exp(-0.5j * dt * G * (np.abs(psi) ** 2 - 1))
        psi = np.fft.ifft2(kin * np.fft.fft2(psi))
        psi *= np.exp(-0.5j * dt * G * (np.abs(psi) ** 2 - 1))
    return {"name": name, "h": h, "L": L, "vort0": vort, "vb": list(kb), "rec": rec}


def stage_dyn2d(h):
    L = 160.0
    p = os.path.join(OUT, f"dyn2d_h{h}.json")
    res = json.load(open(p)) if os.path.exists(p) else {"h": h, "runs": {}}
    vb = TWO_PI * 2 / L
    cases = {
        "dipole_d8": dict(vort=[(1, 0.0, -4.0), (-1, 0.0, 4.0)]),
        "dipole_d8_vb_par": dict(vort=[(1, 0.0, -4.0), (-1, 0.0, 4.0)], vb=(vb, 0.0)),
        "dipole_d8_vb_perp": dict(vort=[(1, 0.0, -4.0), (-1, 0.0, 4.0)], vb=(0.0, vb)),
        "dipole_d12": dict(vort=[(1, 0.0, -6.0), (-1, 0.0, 6.0)]),
        "like_d8": dict(vort=[(1, -4.0, 0.0), (1, 4.0, 0.0), (-1, -4.0, L / 2), (-1, 4.0, L / 2)], T=60.0),
        "like_d12": dict(vort=[(1, -6.0, 0.0), (1, 6.0, 0.0), (-1, -6.0, L / 2), (-1, 6.0, L / 2)], T=80.0),
        "like_d16": dict(vort=[(1, -8.0, 0.0), (1, 8.0, 0.0), (-1, -8.0, L / 2), (-1, 8.0, L / 2)], T=100.0),
        "annih_d1.6": dict(vort=[(1, 0.0, -0.8), (-1, 0.0, 0.8)], T=60.0),
        "annih_d2.4": dict(vort=[(1, 0.0, -1.2), (-1, 0.0, 1.2)], T=60.0),
        "control_novortex": dict(vort=[], T=20.0),
    }
    for nm, c in cases.items():
        if nm in res["runs"]:
            continue
        log("dyn2d", h, nm)
        res["runs"][nm] = run2d(nm, h, L, c["vort"], vb=c.get("vb", (0.0, 0.0)), T=c.get("T", 40.0))
        save(f"dyn2d_h{h}.json", res)
    res["done"] = True
    save(f"dyn2d_h{h}.json", res)


# ---------------------------------------------------------------- 3D rings
def disk_solid_angle(s, z, R, nphi=720):
    """Signed solid angle of a disk (radius R, plane z=0) seen from (s, z); line-integral form."""
    phi = (np.arange(nphi) + 0.5) * TWO_PI / nphi
    s = s[..., None]; zz = z[..., None]
    sn2 = (s * np.sin(phi)) ** 2
    disc = R * R - sn2
    ok = disc > 0
    sq = np.sqrt(np.where(ok, disc, 0.0))
    rp = -s * np.cos(phi) + sq
    rm = -s * np.cos(phi) - sq
    az = np.abs(zz) + 1e-12
    inside = s < R
    term_in = 1 - az / np.sqrt(az ** 2 + rp ** 2)
    term_out = np.where(ok & (rm > 0), az / np.sqrt(az ** 2 + rm ** 2) - az / np.sqrt(az ** 2 + rp ** 2), 0.0)
    val = np.where(inside, term_in, term_out).sum(-1) * (TWO_PI / nphi)
    return np.sign(z) * val


def ring_phase_table(R, L, hm=0.125):
    smax = L * 0.75
    sm = np.arange(0, smax + hm, hm)
    zm = np.arange(-L, L + hm, hm)
    S, Zm = np.meshgrid(sm, zm, indexing="ij")
    tab = np.zeros_like(S)
    for i0 in range(0, len(sm), 4):
        tab[i0:i0 + 4] = 0.5 * disk_solid_angle(S[i0:i0 + 4], Zm[i0:i0 + 4], R)
    return sm, zm, tab


def interp2(sm, zm, tab, s, z):
    hm = sm[1] - sm[0]
    fi = np.clip(s / hm, 0, len(sm) - 1.001); fj = np.clip((z - zm[0]) / hm, 0, len(zm) - 1.001)
    i = fi.astype(int); j = fj.astype(int); u = fi - i; v = fj - j
    return (tab[i, j] * (1 - u) * (1 - v) + tab[i + 1, j] * u * (1 - v) + tab[i, j + 1] * (1 - u) * v + tab[i + 1, j + 1] * u * v)


def ring_psi(X, Y, Z, L, rings, M=3):
    S = np.sqrt(X * X + Y * Y)
    psi = np.ones(X.shape, np.complex64)
    for (R, z0) in rings:
        sm, zm, tab = ring_phase_table(R, L)
        ph = np.zeros(X.shape, np.float32)
        for n in range(-M, M + 1):
            zz = Z - z0 - n * L
            m = np.abs(zz) < L - 1e-9
            ph += np.where(m, interp2(sm, zm, tab, S, np.clip(zz, -L + 1e-6, L - 1e-6)), 0.0).astype(np.float32)
        dz = (Z - z0 + L / 2) % L - L / 2
        d2 = (S - R) ** 2 + dz ** 2
        psi *= (np.sqrt(d2 / (d2 + 2.0)) * np.exp(1j * ph)).astype(np.complex64)
    return psi


def run3d(name, h, L, rings, T, dt=0.025, every=0.5, axis_profile=False):
    N = int(round(L / h)); N += N % 2; L = N * h
    x = ((np.arange(N) - N / 2) * h).astype(np.float32)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    psi = ring_psi(X, Y, Z, L, rings)
    del X, Y, Z
    k = kgrid(N, h).astype(np.float32)
    K2 = (k[:, None, None] ** 2 + k[None, :, None] ** 2 + k[None, None, :] ** 2)
    kin = np.exp(-0.5j * dt * K2).astype(np.complex64)
    del K2
    j0 = N // 2  # y = 0 plane
    rec = []
    nsteps = int(round(T / dt)); nev = int(round(every / dt))
    ckp = os.path.join(OUT, name + ".json")
    for it in range(nsteps + 1):
        if it % nev == 0:
            sl = psi[:, j0, :].astype(np.complex128)
            vs = find_vortices(sl, x.astype(float), h)
            r = {"t": it * dt, "vort": vs}
            if axis_profile and abs((it * dt) / 4.0 - round((it * dt) / 4.0)) < 1e-9 and it > 0:
                # transverse (divergence-free) part of the current j = Im(psi* grad psi) on the axis
                # x=y=0: sound is longitudinal, so this removes the imprint's sound (DERIVED)
                pk = np.fft.fftn(psi)
                kk = [k[:, None, None], k[None, :, None], k[None, None, :]]
                jk = []
                for KK in kk:
                    dd = np.fft.ifftn(1j * KK * pk).astype(np.complex64)
                    jk.append(np.fft.fftn(np.imag(np.conj(psi) * dd).astype(np.float32)).astype(np.complex64))
                    del dd
                K2 = (kk[0] ** 2 + kk[1] ** 2 + kk[2] ** 2); K2[0, 0, 0] = 1.0
                div = (kk[0] * jk[0] + kk[1] * jk[1] + kk[2] * jk[2]) / K2
                jTz = jk[2] - kk[2] * div
                jLz = kk[2] * div
                del jk, div, K2
                # grid index N/2 is x = y = 0, so the inverse transform there carries (-1)^(mx+my)
                sg = ((-1.0) ** np.arange(N)).astype(np.float32)
                sgxy = sg[:, None, None] * sg[None, :, None]
                colT = np.fft.ifft((jTz * sgxy).sum(axis=(0, 1))) / (N * N)
                colL = np.fft.ifft((jLz * sgxy).sum(axis=(0, 1))) / (N * N)
                col = psi[N // 2, N // 2, :].astype(np.complex128)
                r["axis_jTz"] = np.real(colT).tolist(); r["axis_jLz"] = np.real(colL).tolist()
                r["axis_n"] = (np.abs(col) ** 2).tolist()
            rec.append(r)
            if len(rec) % 8 == 0:
                save(name + ".json", {"name": name, "h": h, "L": L, "rings": rings, "rec": rec, "x": x.tolist()})
        if it == nsteps:
            break
        nl = np.exp((-0.5j * dt * G) * (np.abs(psi) ** 2 - 1)).astype(np.complex64)
        psi *= nl
        psi = np.fft.ifftn(kin * np.fft.fftn(psi)).astype(np.complex64)
        psi *= np.exp((-0.5j * dt * G) * (np.abs(psi) ** 2 - 1)).astype(np.complex64)
    save(name + ".json", {"name": name, "h": h, "L": L, "rings": rings, "rec": rec, "x": x.tolist(), "done": True})


def stage_ring3d(h, R):
    run3d(f"ring3d_h{h}_R{R}", h, 64.0, [(R, -8.1)], T=16.0, axis_profile=True)


def stage_leap3d(h):
    run3d(f"leap3d_h{h}", h, 64.0, [(5.0, -12.1), (5.0, -8.1)], T=60.0)


# ---------------------------------------------------------------- 3 Bogoliubov / polarisation
def stage_spec3d(eps, h=0.5, L=32.0, T=200.0, dt=0.05, seed=1):
    N = int(round(L / h)); L = N * h
    rng = np.random.default_rng(seed)
    psi = (1 + eps * (rng.standard_normal((N, N, N)) + 1j * rng.standard_normal((N, N, N)))).astype(np.complex64)
    k = kgrid(N, h).astype(np.float32)
    KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij")
    K2 = KX ** 2 + KY ** 2 + KZ ** 2
    kin = np.exp(-0.5j * dt * K2).astype(np.complex64)
    ms = list(range(1, 15))
    series = []  # psi_k for k = m dk along x, y, z
    PL = []; PT = []
    nsteps = int(round(T / dt))
    for it in range(nsteps):
        pk = np.fft.fftn(psi)
        series.append([[complex(pk[m, 0, 0]), complex(pk[0, m, 0]), complex(pk[0, 0, m])] for m in ms])
        if it % 200 == 0:
            j = []
            for KK in (KX, KY, KZ):
                d = np.fft.ifftn(1j * KK * pk)
                j.append(np.fft.fftn(np.imag(np.conj(psi) * d)))
            K2s = np.where(K2 == 0, 1, K2)
            dot = (KX * j[0] + KY * j[1] + KZ * j[2]) / K2s
            tot = sum(np.abs(jj) ** 2 for jj in j)
            lon = np.abs(dot) ** 2 * K2
            msk = (K2 > 0) & (K2 < 1.0)
            PL.append(float(lon[msk].sum())); PT.append(float((tot - lon)[msk].sum()))
        psi *= np.exp((-0.5j * dt * G) * (np.abs(psi) ** 2 - 1)).astype(np.complex64)
        psi = np.fft.ifftn(kin * np.fft.fftn(psi)).astype(np.complex64)
        psi *= np.exp((-0.5j * dt * G) * (np.abs(psi) ** 2 - 1)).astype(np.complex64)
    ser = np.array(series)  # (t, m, axis)
    dk = TWO_PI / L
    w = TWO_PI * np.fft.fftfreq(nsteps, d=dt)
    win = np.hanning(nsteps)[:, None, None]
    spec = (np.abs(np.fft.fft(ser * win, axis=0)) ** 2).mean(axis=2)  # (w, m)
    out = {"eps": eps, "h": h, "L": L, "T": T, "dt": dt, "k": [], "w_meas": [], "w_bog": [], "w_minus_meas": [],
           "n_peaks_pos": [], "PL": PL, "PT": PT}
    for im, m in enumerate(ms):
        kk = m * dk
        sp = spec[:, im]
        pos = w > 0; neg = w < 0
        wp = w[pos][np.argmax(sp[pos])]; wn = w[neg][np.argmax(sp[neg])]
        # count distinct positive-frequency peaks above 5% of max
        s = sp[pos]; ww = w[pos]; o = np.argsort(ww); s = s[o]
        pk_ = [i for i in range(1, len(s) - 1) if s[i] > s[i - 1] and s[i] >= s[i + 1] and s[i] > 0.05 * s.max()]
        out["k"].append(kk); out["w_meas"].append(float(wp)); out["w_minus_meas"].append(float(wn))
        out["w_bog"].append(float(np.sqrt(0.5 * kk * kk * (0.5 * kk * kk + 2 * G))))
        out["n_peaks_pos"].append(len(pk_))
    out["dw"] = float(TWO_PI / T)
    save(f"spec3d_eps{eps}.json", out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage"); ap.add_argument("--h", type=float, default=0.5)
    ap.add_argument("--R", type=float, default=8.0); ap.add_argument("--eps", type=float, default=1e-3)
    a = ap.parse_args()
    if a.stage == "pair2d": stage_pair2d(a.h)
    elif a.stage == "dyn2d": stage_dyn2d(a.h)
    elif a.stage == "ring3d": stage_ring3d(a.h, a.R)
    elif a.stage == "leap3d": stage_leap3d(a.h)
    elif a.stage == "spec3d": stage_spec3d(a.eps)
    elif a.stage == "report":
        import emergent_em_report; emergent_em_report.main()
