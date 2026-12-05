#!/usr/bin/env python3
"""PHY-76 (2026-12-05): ONE medium, knobs fixed once, every test run against it.

Medium (ASSUMED): two-component Bose condensate psi = (psi1, psi2), defocusing GP,
    i hbar d_t psi_a = [ -hbar^2/(2m) lap + g_ab |psi_b|^2 - mu ] psi_a ,   g11 = g22 = g12 = g  (SU(2)/T-symmetric point)
CP1 / Hopf map: n = psi^dag sigma psi / |psi|^2 (S^2 internal direction), emergent U(1) a = Im(psihat^dag grad psihat)
(Babaev-Faddeev-Niemi cond-mat/0106152; Motrunich-Vishwanath cond-mat/0311222).

Knobs fixed ONCE (see stage 'consts'); inputs c, hbar, alpha, m_e, e from NIST CODATA 2022 pages fetched 2026-12-05.
  m      = m_e                         ASSUMED identification
  c_s    = c                           ASSUMED (emergent light cone = c)
  xi     = hbar/(m c_s) = reduced Compton length     DERIVED
  mu     = g rho = m c_s^2 = m_e c^2   DERIVED
  g12/g  = 1                           ASSUMED (only point where n is a full isotropic S^2)
  gamma  = 0                           ASSUMED (conservative medium: no added damping knob; noise term 2 gamma T vanishes)
  R      = a0 = xi/alpha               THE ONE GLOBAL FIT (declared up front): release-region size = Bohr radius
Units in the code: hbar = m = c_s = 1  =>  xi = 1, time unit xi/c_s = hbar/(m_e c^2).

Stages:
  consts : constants and derived scales
  mc     : (a) 3D classical O(3) lattice with hard hedgehog suppression (MV proxy for the CP1 medium): Coulomb vs ordered
  hopf   : (b) Hopf charge / hedgehog charge of the medium's hopfion, gradient-flow stability at the fixed knobs (Derrick)
  tau    : (c) PHY-71 phase-switch quench (2nd-order GP potential, gamma = 0) in 3D radial geometry at R = a0
  bogo   : (d) linear spectrum of the fixed medium: mode count, dispersions, helicity content
  report : writes single_medium_battery_results.txt
NumPy only. Fixed seeds. Checkpoints in $SMB_OUT (default /workspace/phy76/runs). Nothing is tuned to any target.
"""
import numpy as np, json, os, sys, time, argparse

OUT = os.environ.get("SMB_OUT", "/workspace/phy76/runs")
HERE = os.path.dirname(os.path.abspath(__file__))


def save(name, obj):
    os.makedirs(OUT, exist_ok=True); p = os.path.join(OUT, name)
    with open(p + ".tmp", "w") as f: json.dump(obj, f, default=float, indent=1)
    os.replace(p + ".tmp", p)


def load(name):
    p = os.path.join(OUT, name)
    return json.load(open(p)) if os.path.exists(p) else None


# ---------------- constants: NIST CODATA 2022, pages fetched 2026-12-05 (CITED) ----------------
C = dict(c=299792458.0,                 # m/s exact            physics.nist.gov/cgi-bin/cuu/Value?c
         hbar=1.054571817e-34,          # J s exact            Value?hbar
         alpha=7.2973525643e-3,         # (11)                 Value?alph
         me=9.1093837139e-31,           # kg (28)              Value?me
         e=1.602176634e-19,             # C exact              Value?e
         a0_nist=5.29177210544e-11,     # m (82)  cross-check  Value?bohrrada0
         mec2_MeV_nist=0.51099895069)   # MeV (16) cross-check Value?mec2mev
WINDOW_AS = (0.35, 0.9)                 # target window for tau_c (REPO, PHY-71)


def stage_consts():
    xi = C['hbar'] / (C['me'] * C['c'])               # reduced Compton length (DERIVED)
    t_unit = xi / C['c']                               # hbar/(m_e c^2)
    mu_eV = C['me'] * C['c'] ** 2 / C['e']
    a0 = xi / C['alpha']
    d = dict(xi_m=xi, t_unit_s=t_unit, t_unit_as=t_unit * 1e18, mu_eV=mu_eV,
             a0_m=a0, a0_over_xi=1 / C['alpha'], a0_rel_dev_vs_nist=a0 / C['a0_nist'] - 1,
             mec2_rel_dev_vs_nist=mu_eV / 1e6 / C['mec2_MeV_nist'] - 1,
             a0_over_c_as=a0 / C['c'] * 1e18,
             F_needed_for_window_in_hbar_over_mu=[w * 1e-18 / t_unit for w in WINDOW_AS],
             Fprime_needed_R_a0=[w * 1e-18 / (a0 / C['c']) for w in WINDOW_AS])
    save("consts.json", d)
    for k, v in d.items(): print("%-36s %s" % (k, v))
    return d


# ---------------- (a) 3D classical O(3) model with hard hedgehog suppression ----------------
def solid(n1, n2, n3):
    """oriented solid angle of the spherical triangle (Berg-Luscher / van Oosterom-Strackee)."""
    num = np.einsum('...i,...i', n1, np.cross(n2, n3))
    den = 1 + np.einsum('...i,...i', n1, n2) + np.einsum('...i,...i', n2, n3) + np.einsum('...i,...i', n3, n1)
    return 2 * np.arctan2(num, den)


def fluxes(n):
    """skyrmion flux B_mu(x) through the plaquette with normal mu at corner x, in units of 4pi (hedgehog = 1)."""
    B = []
    for mu in range(3):
        nu, la = (mu + 1) % 3, (mu + 2) % 3
        a = n; b = np.roll(n, -1, nu); cc = np.roll(np.roll(n, -1, nu), -1, la); d = np.roll(n, -1, la)
        B.append((solid(a, b, cc) + solid(a, cc, d)) / (4 * np.pi))
    return np.stack(B)


def hedgehogs(B):
    """charge in the cube with lowest corner x: outward flux = sum_mu B_mu(x+mu) - B_mu(x)."""
    return sum(np.roll(B[mu], -1, mu) - B[mu] for mu in range(3))


def rand_unit(shape, rng):
    v = rng.standard_normal(shape + (3,)); return v / np.linalg.norm(v, axis=-1, keepdims=True)


def mc_run(L, K, sweeps, therm, suppress=True, seed=1, step=0.6, meas_every=5):
    rng = np.random.default_rng(seed)
    n = np.zeros((L, L, L, 3)); n[..., 2] = 1.0                  # ordered, hedgehog-free start
    idx = np.indices((L, L, L)); par = (idx[0] % 2) * 4 + (idx[1] % 2) * 2 + (idx[2] % 2)
    masks = [par == s for s in range(8)]
    acc = 0; tried = 0; meas = []
    kx = [2 * np.pi * j / L for j in (1, 2)]
    for sw in range(sweeps):
        for s in range(8):
            m = masks[s]
            new = n.copy()
            prop = n[m] + step * rng.standard_normal((m.sum(), 3)); prop /= np.linalg.norm(prop, axis=-1, keepdims=True)
            new[m] = prop
            h = sum(np.roll(n, sh, ax) for ax in range(3) for sh in (1, -1))   # neighbour sum (other sublattices)
            dE = -K * np.einsum('ij,ij->i', prop - n[m], h[m])
            ok = rng.random(m.sum()) < np.exp(np.minimum(0, -dE))
            if suppress:
                Q = np.abs(np.rint(hedgehogs(fluxes(new))))
                # the 8 cubes containing site x have lowest corners x - {0,1}^3
                bad = np.zeros((L, L, L), bool)
                for dx in (0, 1):
                    for dy in (0, 1):
                        for dz in (0, 1):
                            bad |= np.roll(np.roll(np.roll(Q > 0.5, dx, 0), dy, 1), dz, 2)
                ok &= ~bad[m]
            cur = n[m]; cur[ok] = prop[ok]; n[m] = cur
            acc += ok.sum(); tried += ok.size
        if sw >= therm and (sw - therm) % meas_every == 0:
            B = fluxes(n); Bk = np.fft.fftn(B, axes=(1, 2, 3)) / np.sqrt(L ** 3)
            mag = np.linalg.norm(n.reshape(-1, 3).mean(0))
            nh = int(np.abs(np.rint(hedgehogs(B))).sum())
            row = dict(m=mag, nh=nh)
            for j, k in zip((1, 2), kx):
                # k along axis a: longitudinal component B_a, transverse the other two (average over 3 axes)
                T, Lg = [], []
                for a in range(3):
                    ii = [0, 0, 0]; ii[a] = j
                    v = Bk[:, ii[0], ii[1], ii[2]]
                    Lg.append(abs(v[a]) ** 2); T += [abs(v[b]) ** 2 for b in range(3) if b != a]
                row['AT%d' % j] = float(np.mean(T)); row['AL%d' % j] = float(np.mean(Lg))
            meas.append(row)
    keys = meas[0].keys()
    out = dict(L=L, K=K, suppress=suppress, sweeps=sweeps, therm=therm, acc=acc / tried, nmeas=len(meas))
    for k in keys:
        a = np.array([r[k] for r in meas], float)
        nb = 10; bl = np.array_split(a, nb)
        out[k] = float(a.mean()); out[k + '_err'] = float(np.std([b.mean() for b in bl]) / np.sqrt(nb - 1))
    # emergent coupling in lattice units: <b b>_T = e^2 with b = 2 pi B  (3D Euclidean proxy, see note)
    ma = np.array([r['m'] for r in meas]); h = len(ma) // 2
    out['m_first_half'] = float(ma[:h].mean()); out['m_second_half'] = float(ma[h:].mean())
    out['e2_eff_kmin'] = (2 * np.pi) ** 2 * out['AT1']
    out['ratio_AT2_AT1'] = out['AT2'] / out['AT1'] if out['AT1'] > 0 else None
    return out


def stage_mc(Ls=(8, 12, 16), Ks=(0.05, 0.2, 0.4, 0.6, 0.8, 1.0, 1.3, 1.6), sweeps=12000, therm=4000):
    path = "mc.json"; done = load(path) or []
    have = {(d['L'], d['K'], d['suppress']) for d in done}
    jobs = [(L, K, True) for L in Ls[:2] for K in Ks] + [(12, 0.2, False), (12, 1.0, False)] + [(L, K, True) for L in Ls[2:] for K in (0.05, 0.4, 0.8, 1.6)]
    for L, K, sup in jobs:
        if (L, K, sup) in have: continue
        t0 = time.time(); r = mc_run(L, K, sweeps, therm, suppress=sup, seed=int(1000 * K) + L)
        r['sec'] = time.time() - t0; done.append(r); save(path, done)
        print("L=%2d K=%.2f supp=%d acc=%.2f m=%.3f (halves %.3f/%.3f) nh=%.1f AT1=%.4f AT2=%.4f AL1=%.2e ratio=%.2f e2=%.3f (%.0fs)" % (
            L, K, sup, r['acc'], r['m'], r['m_first_half'], r['m_second_half'], r['nh'], r['AT1'], r['AT2'], r['AL1'], r['ratio_AT2_AT1'] or -1, r['e2_eff_kmin'], r['sec']), flush=True)
    return done


# ---------------- (b) hopfion in the fixed medium ----------------
def grid3(N, dx):
    x = (np.arange(N) - N / 2) * dx
    X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
    k = 2 * np.pi * np.fft.fftfreq(N, d=dx)
    KX, KY, KZ = np.meshgrid(k, k, k, indexing='ij')
    return X, Y, Z, (KX, KY, KZ)


def hopfion_ansatz(X, Y, Z, R0, Q=1):
    """unit spinor of S^3-degree Q: (cos f + i (z/r) sin f, sin f (x+iy)^Q/r^Q)  (rational-map style), f(0)=pi, f(inf)=0."""
    r = np.sqrt(X ** 2 + Y ** 2 + Z ** 2) + 1e-12
    f = np.pi * np.exp(-(r / R0) ** 2)
    z1 = np.cos(f) + 1j * Z / r * np.sin(f)
    w = (X + 1j * Y) / r
    z2 = np.sin(f) * w ** Q
    nrm = np.sqrt(abs(z1) ** 2 + abs(z2) ** 2)
    return np.stack([z1 / nrm, z2 / nrm])


def dspec(f, K, i):
    return np.fft.ifftn(1j * K[i] * np.fft.fftn(f))


def hopf_charge(psi, K, dx):
    rho = (abs(psi) ** 2).sum(0)
    a = [np.real((np.conj(psi) * np.stack([dspec(p, K, i) for p in psi])).sum(0) / 1j) / (rho + 1e-8) for i in range(3)]
    ak = [np.fft.fftn(ai) for ai in a]
    curl = [np.real(np.fft.ifftn(1j * (K[(i + 1) % 3] * ak[(i + 2) % 3] - K[(i + 2) % 3] * ak[(i + 1) % 3]))) for i in range(3)]
    return float(sum((a[i] * curl[i]).sum() for i in range(3)) * dx ** 3 / (4 * np.pi ** 2))


def nfield(psi):
    p1, p2 = psi; rho = abs(p1) ** 2 + abs(p2) ** 2 + 1e-30
    return np.stack([2 * np.real(np.conj(p1) * p2), 2 * np.imag(np.conj(p1) * p2), abs(p1) ** 2 - abs(p2) ** 2], -1) / rho[..., None]


def stage_hopf(N=80, dx=0.5, R0=4.0, R0s=(2.0, 4.0, 8.0), dt=0.02, tmax=60.0):
    X, Y, Z, K = grid3(N, dx)
    res = {}
    # checks of the two charge counters
    for Q in (1, 2):
        ps = hopfion_ansatz(X, Y, Z, R0, Q)
        n = nfield(ps); nh = np.abs(np.rint(hedgehogs(fluxes(n)))).sum()
        res['ansatz_Q%d' % Q] = dict(hopf=hopf_charge(ps, K, dx), hedgehog_abs_sum=float(nh),
                                     hedgehog_net=float(np.rint(hedgehogs(fluxes(n))).sum()))
    r = np.sqrt(X ** 2 + Y ** 2 + Z ** 2) + 1e-12
    hh = np.stack([X / r, Y / r, Z / r], -1)                       # control: a single hedgehog of n
    Qh = np.rint(hedgehogs(fluxes(hh)))
    res['hedgehog_control'] = dict(net_inside=float(Qh[np.abs(Qh) > 0].sum()), cubes=int((np.abs(Qh) > 0).sum()))
    # lift of the hedgehog to C^2: psihat = (cos th/2, e^{i phi} sin th/2) -> |psi1| = 0 on the -z axis with winding
    th = np.arccos(np.clip(Z / r, -1, 1)); ph = np.arctan2(Y, X)
    lift = np.stack([np.cos(th / 2) + 0j, np.exp(1j * ph) * np.sin(th / 2)])
    # winding of psi2 phase around the -z axis (string) and +z axis (none since |psi2|->0 there)
    def wind_xy(field, zsel):
        i0 = N // 2; ring = [(i0 + 3, i0), (i0, i0 + 3), (i0 - 3, i0), (i0, i0 - 3), (i0 + 3, i0)]
        phs = [np.angle(field[a, b, zsel]) for a, b in ring]
        return float(np.sum([(np.angle(np.exp(1j * (phs[j + 1] - phs[j])))) for j in range(4)]) / (2 * np.pi))
    S = np.sqrt(X ** 2 + Y ** 2)
    ekin = sum(0.5 * abs(np.gradient(c, dx, axis=i)) ** 2 for c in lift for i in range(3))
    tube_lo = (S < 3) & (Z < -4) & (Z > -12); tube_hi = (S < 3) & (Z > 4) & (Z < 12)
    res['hedgehog_lift_string'] = dict(psi2_winding_below=wind_xy(lift[1], N // 4),
                                       psi1_abs_on_negative_z_axis=float(abs(lift[0][N // 2, N // 2, 2])),
                                       psi2_abs_on_negative_z_axis=float(abs(lift[1][N // 2 + 1, N // 2, 2])),
                                       kin_per_length_tube_below=float(ekin[tube_lo].sum() * dx ** 3 / 8.0),
                                       kin_per_length_tube_above=float(ekin[tube_hi].sum() * dx ** 3 / 8.0))
    # gradient flow of the full two-component GP energy at the fixed knobs (units hbar=m=c_s=1, rho0=1, g11=g22=g12=1)
    #   E = int 1/2 |grad psi|^2 + 1/2 (|psi|^2 - 1)^2 ;  d psi/dtau = -dE/dpsi*  (split step, exact kinetic factor)
    K2 = K[0] ** 2 + K[1] ** 2 + K[2] ** 2
    Lh = np.exp(-0.5 * K2 * dt)

    def energy(psi):
        kin = sum(0.5 * (abs(dspec(p, K, i)) ** 2).sum() for p in psi for i in range(3))
        rho = (abs(psi) ** 2).sum(0)
        return float(kin * dx ** 3), float((0.5 * (rho - 1) ** 2).sum() * dx ** 3)

    res['flows'] = {}
    for R0 in R0s:
        psi = hopfion_ansatz(X, Y, Z, R0, 1).astype(complex)
        hist = []; zero_count = 0
        steps = int(round(tmax / dt)); every = int(round(0.5 / dt))
        for it in range(steps + 1):
            if it % every == 0:
                rho = (abs(psi) ** 2).sum(0); n = nfield(psi)
                w = (1 - n[..., 2]) * rho
                rad = float(np.sqrt((w * (X ** 2 + Y ** 2 + Z ** 2)).sum() / max(w.sum(), 1e-30)))
                Ek, Ep = energy(psi)
                hist.append(dict(t=it * dt, Q=hopf_charge(psi, K, dx), rho_min=float(rho.min()), radius=rad, E_kin=Ek, E_pot=Ep,
                                 texture_weight=float(w.sum() * dx ** 3)))
                h = hist[-1]
                print("R0=%g t=%5.1f Q=%+.4f rho_min=%.4f radius=%.3f E_kin=%.2f E_pot=%.3f texture=%.3f" % (
                    R0, h['t'], h['Q'], h['rho_min'], h['radius'], h['E_kin'], h['E_pot'], h['texture_weight']), flush=True)
                zero_count = zero_count + 1 if abs(h['Q']) < 0.05 else 0
                if zero_count >= 4: break
            if it == steps: break
            psi = np.stack([np.fft.ifftn(Lh * np.fft.fftn(p)) for p in psi])
            rho = (abs(psi) ** 2).sum(0)
            psi = psi * np.exp(-(rho - 1) * dt)
        unw = [h['t'] for h in hist if abs(h['Q']) < 0.5]
        res['flows'][str(R0)] = dict(hist=hist, t_unwind=unw[0] if unw else None,
                                     rho_min_before=min([h['rho_min'] for h in hist if not unw or h['t'] < unw[0]]))
    res['params'] = dict(N=N, dx=dx, R0s=list(R0s), dt=dt, tmax=tmax)
    save("hopf.json", res)
    for k in ('ansatz_Q1', 'ansatz_Q2', 'hedgehog_control', 'hedgehog_lift_string'): print(k, res[k])
    for R0, f in res['flows'].items(): print("R0=%s unwinds at t=%s, rho_min before unwinding %.4f" % (R0, f['t_unwind'], f['rho_min_before']))
    return res


def stage_mh(N=64, dx=0.5, R0=4.0):
    """Mermin-Ho check on the hopfion texture: curl of the emergent gauge field a = Im(psihat^dag grad psihat)
    vs the skyrmion density of n. In the condensate v_s = grad chi + a, so curl v_s = curl a: the 'magnetic field'
    of the emergent U(1) is the vorticity of the superflow carried by the n texture, not an independent field."""
    X, Y, Z, K = grid3(N, dx)
    ps = hopfion_ansatz(X, Y, Z, R0, 1)
    a = [np.real((np.conj(ps) * np.stack([dspec(p, K, i) for p in ps])).sum(0) / 1j) for i in range(3)]
    ak = [np.fft.fftn(ai) for ai in a]
    curl = [np.real(np.fft.ifftn(1j * (K[(i + 1) % 3] * ak[(i + 2) % 3] - K[(i + 2) % 3] * ak[(i + 1) % 3]))) for i in range(3)]
    n = np.moveaxis(nfield(ps), -1, 0)
    dn = [np.stack([np.real(dspec(n[c], K, i)) for c in range(3)]) for i in range(3)]
    sk = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        sk.append(np.einsum('c...,c...->...', n, np.cross(dn[j], dn[k], axis=0)))
    num = sum((curl[i] * sk[i]).sum() for i in range(3)); den = sum((sk[i] ** 2).sum() for i in range(3))
    coef = num / den
    resid = np.sqrt(sum(((curl[i] - coef * sk[i]) ** 2).sum() for i in range(3)) / sum((curl[i] ** 2).sum() for i in range(3)))
    out = dict(coefficient_curl_a_over_skyrmion_density=float(coef), relative_residual=float(resid), N=N, dx=dx, R0=R0)
    save("mh.json", out); print(out); return out


# ---------------- (c) release delay with the fixed knobs ----------------
def radial_quench(R, d=3, drive_in=-1.0, drive_out=1.0, dr=0.25, rmax_extra=None, t_hold=None, dt=0.01, edge=0.5, sample=0.1):
    """PHY-71 2nd-order switch, gamma = 0 (conservative GP), spherically (d=3) or circularly (d=2) symmetric.
    i psi_t = -1/2 (psi'' + (d-1)/r psi') + (|psi|^2 - eps(r,t)) psi ; eps = drive_out outside, drive_in inside after t=0.
    Returns the time for the mean density in r < 0.8 R to fall to 50% / 10% of its locked value (units xi/c_s)."""
    if rmax_extra is None: rmax_extra = max(60.0, 1.5 * R)
    rmax = R + rmax_extra
    M = int(round(rmax / dr)); r = (np.arange(M) + 0.5) * dr
    disk = 0.5 * (1 - np.tanh((r - R) / edge))
    eps = drive_out + disk * (drive_in - drive_out)
    inner = r < 0.8 * R; wvol = r ** (d - 1) * inner
    psi = np.ones(M, complex)
    def rhs(p):
        pe = np.concatenate([[p[0]], p, [p[-1]]])                 # Neumann at r=0 (ghost mirror) and at the far end
        lap = (pe[2:] - 2 * pe[1:-1] + pe[:-2]) / dr ** 2 + (d - 1) / r * (pe[2:] - pe[:-2]) / (2 * dr)
        return -1j * (-0.5 * lap + (abs(p) ** 2 - eps) * p)
    tmax = t_hold if t_hold else 3.0 * R + 40
    ts, ns = [], []; every = int(round(sample / dt))
    for it in range(int(round(tmax / dt)) + 1):
        if it % every == 0:
            ts.append(it * dt); ns.append(float((abs(psi) ** 2 * wvol).sum() / wvol.sum()))
            if ns[-1] < 0.05: break
        k1 = rhs(psi); k2 = rhs(psi + 0.5 * dt * k1); k3 = rhs(psi + 0.5 * dt * k2); k4 = rhs(psi + dt * k3)
        psi = psi + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if not np.isfinite(psi).all(): raise FloatingPointError
    ts, ns = np.array(ts), np.array(ns)
    def cross(level):
        h = np.where(ns <= level)[0]
        if len(h) == 0: return None
        i = h[0]; f = (level - ns[i - 1]) / (ns[i] - ns[i - 1]); return float(ts[i - 1] + f * (ts[i] - ts[i - 1]))
    return dict(R=R, d=d, drive_in=drive_in, t50=cross(0.5), t10=cross(0.1), n_end=float(ns[-1]))


def stage_tau():
    cs = load("consts.json") or stage_consts()
    tu = cs['t_unit_as']; Ra0 = cs['a0_over_xi']
    rows = []
    # validation against PHY-71's 2D periodic gamma=0 runs (unlock50 = 2.81, 8.40, 13.21 at R = 4, 8, 12)
    for R in (4, 8, 12):
        r = radial_quench(R, d=2); r['phy71_2d_unlock50'] = {4: 2.81, 8: 8.40, 12: 13.21}[R]; rows.append(r)
        print("check d=2 R=%g: t50=%.2f (PHY-71 2D periodic: %.2f)" % (R, r['t50'], r['phy71_2d_unlock50']), flush=True)
    # the fixed medium: d=3, R = a0 = xi/alpha, symmetric quench drive_in=-1 (ASSUMED, PHY-71 default)
    for R in (8, 16, 32, 64, Ra0):
        for dv in (-1.0,) if R != Ra0 else (-0.5, -1.0, -2.0):
            r = radial_quench(R, d=3, drive_in=dv)
            r['t50_as'] = r['t50'] * tu if r['t50'] else None; r['t10_as'] = r['t10'] * tu if r['t10'] else None
            r['Fprime50'] = r['t50'] / R if r['t50'] else None
            r['in_window50'] = bool(r['t50_as'] and WINDOW_AS[0] <= r['t50_as'] <= WINDOW_AS[1])
            rows.append(r)
            print("d=3 R=%7.3f drive=%+.1f: t50=%.2f t10=%s  -> t50 = %.4f as  F'=t50/R=%.3f  in window: %s" % (
                R, dv, r['t50'], r['t10'], r['t50_as'], r['Fprime50'], r['in_window50']), flush=True)
    # no-region case: R = xi (the medium's own scale)
    r = radial_quench(1.0, d=3); r['t50_as'] = r['t50'] * tu if r['t50'] else None; r['label'] = 'R = xi'; rows.append(r)
    print("d=3 R=xi: t50=%s -> %s as" % (r['t50'], r['t50_as']))
    save("tau.json", rows)
    return rows


# ---------------- (d) linear spectrum of the fixed medium ----------------
def bdg(k, g11=1.0, g22=1.0, g12=1.0, rho=(1.0, 0.0)):
    """Bogoliubov-de Gennes frequencies for two-component GP around uniform real amplitudes sqrt(rho_a) (hbar=m=1).
    mu_a = sum_b g_ab rho_b, so A = diag(k^2/2) + G o (s s^T), B = G o (s s^T); omega = |eig([[A,B],[-B,-A]])|."""
    s = np.sqrt(np.array(rho, float)); G = np.array([[g11, g12], [g12, g22]])
    GS = G * np.outer(s, s)
    A = np.diag([0.5 * k * k] * 2) + GS
    w = np.abs(np.linalg.eigvals(np.block([[A, GS], [-GS, -A]])))
    return sorted(set(np.round(w, 12)))


def stage_bogo():
    ks = np.array([0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0])
    out = {}
    for tag, rho in (("polarized (Eisenberg-Lieb ground state)", (1.0, 0.0)), ("unpolarized (1/2,1/2)", (0.5, 0.5))):
        rows = []
        for k in ks:
            w = bdg(k, rho=rho)
            rows.append(dict(k=float(k), omegas=[float(x) for x in w],
                             density_sound_closed=float(np.sqrt(0.5 * k * k * (0.5 * k * k + 2.0))), magnon_closed=float(0.5 * k * k)))
        out[tag] = rows
    # what an easy-plane choice g12 < g would give instead (for the record, not used): c_- = sqrt(rho (g - g12)) with rho = 1
    out['easy_plane_example_g12=0.5'] = dict(c_plus=float(np.sqrt(1.5)), c_minus=float(np.sqrt(0.5)),
                                              note='two different sound cones; n then lives on S^1 at low energy, not S^2')
    save("bogo.json", out)
    for tag in list(out)[:2]:
        print(tag)
        for r in out[tag]: print("  k=%.2f omegas=%s  closed: sound=%.5f magnon=%.5f" % (r['k'], ["%.5f" % x for x in r['omegas']], r['density_sound_closed'], r['magnon_closed']))
    return out


# ---------------- report ----------------
def stage_report():
    cs, mc, hp, tau, bo, mh = (load(x) for x in ("consts.json", "mc.json", "hopf.json", "tau.json", "bogo.json", "mh.json"))
    L = []; p = L.append
    p("PHY-76 single-medium battery — results (generated by single_medium_battery.py report)")
    p("Medium: two-component GP, g11=g22=g12 (SU(2)/T-symmetric), m=m_e, c_s=c, gamma=0, R=a0 (one global FIT).")
    p("")
    p("## constants and fixed knobs (NIST CODATA 2022, fetched 2026-12-05)")
    for k, v in cs.items(): p("%-36s %s" % (k, v))
    p("")
    p("## (a) photon: 3D O(3) lattice, hard hedgehog suppression (MV proxy). k1=2pi/L, k2=4pi/L")
    p("A_T = transverse skyrmion-flux correlator, A_L = longitudinal; Coulomb phase: A_T(k->0) finite & flat (ratio~1), A_L=0;")
    p("ordered (Higgs) phase: A_T ~ k^2 (ratio ~4); hedgehogs allowed: A_L != 0.")
    p("%3s %5s %4s %5s %7s %7s %9s %9s %9s %6s %7s" % ("L", "K", "supp", "acc", "m", "nh", "A_T(k1)", "A_T(k2)", "A_L(k1)", "ratio", "e2_eff"))
    for r in sorted(mc, key=lambda r: (not r['suppress'], r['L'], r['K'])):
        p("%3d %5.2f %4d %5.2f %7.3f %7.1f %9.5f %9.5f %9.2e %6.2f %7.3f" % (r['L'], r['K'], r['suppress'], r['acc'], r['m'], r['nh'],
          r['AT1'], r['AT2'], r['AL1'], r['ratio_AT2_AT1'] or -1, r['e2_eff_kmin']))
    p("")
    p("Mermin-Ho check (curl a vs n.(dn x dn)) on the hopfion texture: %s" % mh)
    p("")
    p("## (b) hopfion in the fixed medium")
    for k in ('ansatz_Q1', 'ansatz_Q2', 'hedgehog_control', 'hedgehog_lift_string', 'params'): p("%s: %s" % (k, hp[k]))
    p("gradient flow (tau in units hbar/mu):")
    for R0, f in hp['flows'].items():
        p(" R0=%s xi: unwinds (|Q|<0.5) at tau=%s; min density before unwinding %.4f" % (R0, f['t_unwind'], f['rho_min_before']))
        for h in f['hist']:
            p("  tau=%5.1f Q=%+.4f rho_min=%.4f radius=%.3f E_kin=%.2f E_pot=%.3f texture=%.3f" % (h['t'], h['Q'], h['rho_min'], h['radius'], h['E_kin'], h['E_pot'], h['texture_weight']))
    p("")
    p("## (c) release delay, PHY-71 2nd-order switch, gamma=0, radial")
    for r in tau:
        p("  " + ", ".join("%s=%s" % (k, ("%.4g" % v) if isinstance(v, float) else v) for k, v in r.items()))
    p("")
    p("## (d) linear spectrum (hbar=m=c_s=1)")
    for tag, rows in bo.items():
        if isinstance(rows, list):
            p(tag)
            for r in rows: p("  k=%.2f omegas=%s  closed: sound=%.5f magnon=%.5f" % (r['k'], ["%.5f" % x for x in r['omegas']], r['density_sound_closed'], r['magnon_closed']))
        else: p("%s: %s" % (tag, rows))
    txt = "\n".join(L) + "\n"
    open(os.path.join(HERE, "single_medium_battery_results.txt"), "w").write(txt)
    print(txt)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("stage", choices=["consts", "mc", "hopf", "mh", "tau", "bogo", "report", "all"])
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    if a.stage in ("consts", "all"): stage_consts()
    if a.stage in ("bogo", "all"): stage_bogo()
    if a.stage in ("tau", "all"): stage_tau()
    if a.stage in ("hopf", "all"): stage_hopf()
    if a.stage in ("mh", "all"): stage_mh()
    if a.stage in ("mc", "all"):
        stage_mc(Ls=(6,), Ks=(0.3, 1.2), sweeps=200, therm=50) if a.quick else stage_mc()
    if a.stage in ("report", "all"): stage_report()
