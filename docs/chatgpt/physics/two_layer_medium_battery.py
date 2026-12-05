#!/usr/bin/env python3
"""PHY-81 (2026-12-05): two-layer (three-sector) medium, same four checks as PHY-76, no retuning.

Sectors (ASSUMED construction; couplings from standard physics, sources fetched 2026-12-05):
  (A) knot layer: ordered CP1/O(3) field n (two-component condensate in the sigma-model limit) with an ASSUMED
      Faddeev-Skyrme term kappa_S (Faddeev-Niemi hep-th/9610193) so hopfions are stable textures (PHY-75 style).
  (B) gauge layer: an independent compact U(1) (Wilson action, coupling beta) held in its Coulomb phase
      (beta > beta_c = 1.0111331(21), Arnold-Bunk-Lippert-Schilling hep-lat/0210010).
  (C) metric layer: a symmetric-tensor (linearized-diffeomorphism) gauge field h_ij, Gu-Wen type (gr-qc/0606100).
Couplings between layers:
  A-B: gauge-invariant kinetic mixing of the photon field strength with the CP1 field strength f = n.(dn x dn)/2
       (Holdom, PLB 166, 196 (1986) form), lattice: S_mix = -eps * sum_p sin(theta_p) * Omega_p(n)
       (Omega_p = Berg-Luscher solid angle of n around the plaquette). The knot layer is NEUTRAL (no minimal charge).
  Leak control: minimal charge coupling of the CP1 spinor z to the photon link, S = -J sum 2 Re(z_x^+ U z_{x+mu}).
  A,B-C: h_ij T^ij with one strength sqrt(8 pi G) per layer (ASSUMED universal; Section d shows it is not forced).

Stages:
  consts : NIST CODATA 2022 constants (fetched 2026-12-05) and derived scales; G-coupling size
  mc     : 4D Euclidean lattice Monte Carlo (compact U(1) + O(3) or CP1 or fixed hopfion), photon diagnostics
  knot   : hopfion in layer A: charge, dipole and toroidal (anapole) moment it shows to the photon; Skyrme shift
  grav   : k-space polarisation/helicity count and stiffness of tensor-layer variants (Fierz-Pauli check)
  tau    : PHY-76 release-time machinery at R = a0 (the one global FIT), re-run unchanged
  report : writes two_layer_medium_battery_results.txt
NumPy only, fixed seeds, nothing tuned to a target.
"""
import numpy as np, json, os, sys, time, argparse
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("TLM_OUT", "/workspace/phy81/runs")
sys.path.insert(0, HERE)

def save(name, obj):
    os.makedirs(OUT, exist_ok=True); p = os.path.join(OUT, name)
    with open(p + ".tmp", "w") as f: json.dump(obj, f, default=float, indent=1)
    os.replace(p + ".tmp", p)
def load(name):
    p = os.path.join(OUT, name); return json.load(open(p)) if os.path.exists(p) else None

# ---------------- constants: NIST CODATA 2022, fetched 2026-12-05 (CITED) ----------------
C = dict(c=299792458.0, hbar=1.054571817e-34, alpha=7.2973525643e-3, me=9.1093837139e-31,
         e=1.602176634e-19, G=6.67430e-11, a0_nist=5.29177210544e-11)
WINDOW_AS = (0.35, 0.9)                       # REPO (PHY-71)
BETA_C = 1.0111331                            # CITED hep-lat/0210010 Eq. (3), beta_T = 1.0111331(21)
GW_BOUND = (-3e-15, 7e-16)                    # CITED arXiv:1710.05834 abstract
CASSINI_GAMMA_M1 = (2.1e-5, 2.3e-5)           # CITED Bertotti-Iess-Tortora, Nature 425, 374 (2003): gamma-1 = (2.1 +- 2.3)e-5

def stage_consts():
    xi = C['hbar'] / (C['me'] * C['c']); tu = xi / C['c']; a0 = xi / C['alpha']
    d = dict(xi_m=xi, t_unit_as=tu * 1e18, a0_m=a0, a0_over_xi=a0 / xi, a0_rel_dev=a0 / C['a0_nist'] - 1,
             alpha_G_e=C['G'] * C['me'] ** 2 / (C['hbar'] * C['c']), beta_c=BETA_C)
    save("consts.json", d); return d

# ---------------- lattice machinery ----------------
def wrap(a): return (a + np.pi) % (2 * np.pi) - np.pi
def sh(a, mu, s=1): return np.roll(a, -s, axis=mu)
def solid(n1, n2, n3):
    num = np.einsum('...i,...i', n1, np.cross(n2, n3))
    den = 1 + np.einsum('...i,...i', n1, n2) + np.einsum('...i,...i', n2, n3) + np.einsum('...i,...i', n3, n1)
    return 2 * np.arctan2(num, den)
def plaq(th, mu, nu): return th[mu] + sh(th[nu], mu) - sh(th[mu], nu) - th[nu]
def omega(n, mu, nu):
    b = sh(n, mu); c = sh(b, nu); d = sh(n, nu)
    return solid(n, b, c) + solid(n, c, d)
PL = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]

def hopfion_n(shape, R0, Q=1):
    """static Q-hopfion (PHY-76 ansatz, spinor -> n = z^+ sigma z) on the spatial axes 0..2, constant along axis 3."""
    Ls = shape[0]; x = np.arange(Ls) - (Ls - 1) / 2
    X, Y, Z = np.meshgrid(x, x, x, indexing='ij'); r = np.sqrt(X**2 + Y**2 + Z**2) + 1e-12
    f = np.pi * np.exp(-(r / R0) ** 2)
    z1 = np.cos(f) + 1j * Z / r * np.sin(f); z2 = np.sin(f) * ((X + 1j * Y) / r) ** Q
    nr = np.sqrt(abs(z1)**2 + abs(z2)**2); z1 /= nr; z2 /= nr
    n3 = np.stack([2*np.real(np.conj(z1)*z2), 2*np.imag(np.conj(z1)*z2), abs(z1)**2 - abs(z2)**2], -1)
    return np.repeat(n3[:, :, :, None, :], shape[3], axis=3)

def mc_run(shape, beta, sweeps, therm, eps=0.0, J=0.0, matter='none', R0=3.0, seed=1, step=0.7, nstep=0.5, meas=2, kS=0.0):
    rng = np.random.default_rng(seed); D = 4; V = int(np.prod(shape))
    th = rng.uniform(-0.3, 0.3, (D,) + shape)
    grids = np.indices(shape); par = grids.sum(0) % 2
    sub = sum((grids[i] % 2) << i for i in range(D))
    n = z = None
    if matter == 'o3': n = np.zeros(shape + (3,)); n[..., 2] = 1.0
    if matter == 'fixed': n = hopfion_n(shape, R0)
    if matter == 'cp1': z = np.zeros((2,) + shape, complex); z[0] = 1.0
    Om = {}
    def omegas():
        for ab in PL: Om[ab] = omega(n, *ab)
    if n is not None: omegas()
    Om_of = lambda mu, nu: Om[(mu, nu)] if (mu, nu) in Om else -Om[(nu, mu)]
    acc = []; ms = []
    for sw in range(sweeps + therm):
        a_l = 0
        for mu in range(D):
            for p in (0, 1):
                mask = par == p; old = th[mu]; new = old + rng.uniform(-step, step, shape); dS = np.zeros(shape)
                for nu in range(D):
                    if nu == mu: continue
                    s1 = sh(th[nu], mu) - sh(th[mu], nu) - th[nu]
                    s2 = sh(th[mu], nu, -1) + sh(sh(th[nu], nu, -1), mu) - sh(th[nu], nu, -1)
                    po, pn, qo, qn = old + s1, new + s1, s2 - old, s2 - new
                    dS += beta * (np.cos(po) - np.cos(pn) + np.cos(qo) - np.cos(qn))
                    if eps and n is not None:
                        O1 = Om_of(mu, nu); O2 = sh(O1, nu, -1)
                        dS += -eps * ((np.sin(pn) - np.sin(po)) * O1 + (np.sin(qn) - np.sin(qo)) * O2)
                if z is not None:
                    c = (np.conj(z) * sh(z, mu + 1)).sum(0)
                    dS += -2 * J * (np.real(np.exp(1j * new) * c) - np.real(np.exp(1j * old) * c))
                ok = mask & (rng.random(shape) < np.exp(-np.minimum(dS, 50)))
                th[mu] = np.where(ok, new, old); a_l += ok.sum()
        if matter == 'o3':
            sP = {ab: np.sin(plaq(th, *ab)) for ab in PL} if eps else None
            for s in range(16):
                m_s = sub == s
                prop = n + nstep * rng.normal(size=n.shape); prop /= np.linalg.norm(prop, axis=-1, keepdims=True)
                nn = np.where(m_s[..., None], prop, n)
                h = sum(sh(n, mu) + sh(n, mu, -1) for mu in range(D))
                dS = -J * np.einsum('...i,...i', nn - n, h)
                if eps or kS:
                    for (a, b) in PL:
                        On = omega(nn, a, b)
                        dSp = kS * (On ** 2 - Om[(a, b)] ** 2)
                        if eps: dSp = dSp - eps * sP[(a, b)] * (On - Om[(a, b)])
                        dS = dS + dSp + sh(dSp, a, -1) + sh(dSp, b, -1) + sh(sh(dSp, a, -1), b, -1)
                ok = m_s & (rng.random(shape) < np.exp(-np.minimum(dS, 50)))
                n = np.where(ok[..., None], nn, n)
                if eps or kS: omegas()
        if z is not None:
            for p in (0, 1):
                mask = par == p; h = 0
                for mu in range(D):
                    h = h + np.exp(1j * th[mu]) * sh(z, mu + 1) + np.conj(sh(np.exp(1j * th[mu]), mu, -1)) * sh(z, mu + 1, -1)
                prop = z + nstep * (rng.normal(size=z.shape) + 1j * rng.normal(size=z.shape)); prop /= np.sqrt((abs(prop)**2).sum(0))
                dS = -2 * J * np.real((np.conj(prop) * h).sum(0) - (np.conj(z) * h).sum(0))
                ok = mask & (rng.random(shape) < np.exp(-np.minimum(dS, 50)))
                z = np.where(ok, prop, z)
        if sw >= therm and (sw - therm) % meas == 0:
            ms.append(measure(th, shape, n, z, Om if matter == 'fixed' else None))
        acc.append(a_l / (D * V))
    return ms, float(np.mean(acc[therm:]))

def measure(th, shape, n=None, z=None, Om=None):
    D = 4; V = np.prod(shape)
    F = {ab: plaq(th, *ab) for ab in PL}; Fw = {k: wrap(v) for k, v in F.items()}
    P = lambda a, b: Fw[(a, b)] if a < b else -Fw[(b, a)]
    Pr = lambda a, b: F[(a, b)] if a < b else -F[(b, a)]
    mono = 0; resid = 0
    for (a, b, c) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
        div = (sh(P(b, c), a) - P(b, c)) + (sh(P(c, a), b) - P(c, a)) + (sh(P(a, b), c) - P(a, b))
        draw = (sh(Pr(b, c), a) - Pr(b, c)) + (sh(Pr(c, a), b) - Pr(c, a)) + (sh(Pr(a, b), c) - Pr(a, b))
        resid = max(resid, float(abs(draw).max())); mono += np.abs(np.rint(div / (2 * np.pi))).sum()
    out = dict(plaq=float(np.mean([np.cos(v).mean() for v in F.values()])), rho_mono=float(mono / (4 * V)), raw_resid=resid)
    FT = {}
    for mu in range(3):
        L = shape[mu]
        for kk in (1, 2):
            ph = np.exp(-2j * np.pi * kk * np.arange(L) / L).reshape([L if i == mu else 1 for i in range(D)])
            for ab in PL: FT[(mu, kk) + ab] = complex((Fw[ab] * ph).sum())
    out['FT'] = FT
    if n is not None:
        out['m'] = float(np.linalg.norm(n.reshape(-1, 3).mean(0)))
        # hedgehogs of n in spatial 3-cubes (axes 0,1,2), Berg-Luscher flux / 4pi
        Bn = [omega(n, 1, 2), omega(n, 2, 0), omega(n, 0, 1)]
        hh = sum(sh(Bn[i], i) - Bn[i] for i in range(3)) / (4 * np.pi)
        out['rho_hedgehog'] = float(np.abs(np.rint(hh)).mean())
    if z is not None:
        nz = np.stack([2*np.real(np.conj(z[0])*z[1]), 2*np.imag(np.conj(z[0])*z[1]), abs(z[0])**2 - abs(z[1])**2], -1)
        out['m'] = float(np.linalg.norm(nz.reshape(-1, 3).mean(0)))
    if Om is not None:   # induced field vs knot flux on spatial planes: slope <F_p> ~ s * Omega_p
        num = sum((Fw[ab] * Om[ab]).sum() for ab in [(0, 1), (0, 2), (1, 2)])
        den = sum((Om[ab] ** 2).sum() for ab in [(0, 1), (0, 2), (1, 2)])
        out['slope'] = float(num / den)
    return out

def analyse(ms, shape, nblk=10):
    V = np.prod(shape)
    def blk(x):
        x = np.asarray(x, float); b = np.array_split(x, nblk); mb = np.array([bb.mean() for bb in b])
        return [float(x.mean()), float(mb.std(ddof=1) / np.sqrt(nblk))]
    res = {k: blk([m[k] for m in ms]) for k in ('plaq', 'rho_mono', 'm', 'slope', 'rho_hedgehog') if k in ms[0]}
    res['raw_resid'] = max(m['raw_resid'] for m in ms); res['n_meas'] = len(ms)
    def corr(sel, kk):
        keys = [(mu, kk) + ab for mu in range(3) for ab in PL if sel(mu, *ab)]
        mean = {k: np.mean([m['FT'][k] for m in ms]) for k in keys}   # connected: subtract static (knot-induced) part
        return blk([np.mean([abs(m['FT'][k] - mean[k]) ** 2 for k in keys]) / V for m in ms])
    T = lambda mu, a, b: mu in (a, b)
    res['A_T1'] = corr(T, 1); res['A_T2'] = corr(T, 2); res['A_L1'] = corr(lambda mu, a, b: mu not in (a, b), 1)
    r = res['A_T2'][0] / res['A_T1'][0]
    res['ratio'] = [r, r * np.hypot(res['A_T1'][1] / res['A_T1'][0], res['A_T2'][1] / res['A_T2'][0])]
    kh = lambda k: (2 * np.sin(np.pi * k / shape[0])) ** 2
    res['higgs_ratio_limit'] = kh(2) / kh(1); res['beta_R'] = 1 / res['A_T1'][0]
    return res

RUNS = [  # (tag, shape, beta, eps, J, matter, sweeps, therm, step)
    ('U1_confined_b0.8', (6, 6, 6, 6), 0.8, 0.0, 0.0, 'none', 3000, 500, 1.2),
    ('U1_coulomb_b1.3', (6, 6, 6, 6), 1.3, 0.0, 0.0, 'none', 3000, 500, 1.0),
    ('U1_coulomb_b1.3_L8', (8, 8, 8, 8), 1.3, 0.0, 0.0, 'none', 3000, 500, 1.0),
    ('two_layer_O3_J1_eps0', (6, 6, 6, 6), 1.3, 0.0, 1.0, 'o3', 3000, 500, 1.0),
    ('two_layer_O3_J1_eps0.5', (6, 6, 6, 6), 1.3, 0.5, 1.0, 'o3', 3000, 500, 1.0),
    ('two_layer_O3_J1_eps1.0', (6, 6, 6, 6), 1.3, 1.0, 1.0, 'o3', 3000, 500, 1.0),
    ('two_layer_O3_J1_eps0.5_L8', (8, 8, 8, 8), 1.3, 0.5, 1.0, 'o3', 1500, 300, 1.0),
    ('knot_fixed_eps0', (12, 12, 12, 4), 1.3, 0.0, 0.0, 'fixed', 2000, 300, 1.0),
    ('knot_fixed_eps0.5', (12, 12, 12, 4), 1.3, 0.5, 0.0, 'fixed', 2000, 300, 1.0),
    ('knot_fixed_eps1.0', (12, 12, 12, 4), 1.3, 1.0, 0.0, 'fixed', 2000, 300, 1.0),
    ('leak_CP1_charged_J1', (6, 6, 6, 6), 1.3, 0.0, 1.0, 'cp1', 3000, 500, 1.0),
    ('leak_CP1_charged_J1_L8', (8, 8, 8, 8), 1.3, 0.0, 1.0, 'cp1', 3000, 500, 1.0),
    ('gapped_CP1_charged_J0.15', (6, 6, 6, 6), 1.3, 0.0, 0.15, 'cp1', 3000, 500, 1.0),
    # follow-up (added after the eps=0.5 run disordered): eps scan, and a bare lattice Skyrme term kS * sum_p Omega_p^2
    ('two_layer_O3_J1_eps0.1', (6, 6, 6, 6), 1.3, 0.1, 1.0, 'o3', 3000, 500, 1.0),
    ('two_layer_O3_J1_eps0.2', (6, 6, 6, 6), 1.3, 0.2, 1.0, 'o3', 3000, 500, 1.0),
    ('two_layer_O3_J1_eps0.3', (6, 6, 6, 6), 1.3, 0.3, 1.0, 'o3', 3000, 500, 1.0),
    ('two_layer_O3_J1_eps0.5_kS0.05', (6, 6, 6, 6), 1.3, 0.5, 1.0, 'o3', 3000, 500, 1.0, 0.05),
    ('two_layer_O3_J1_eps0.5_kS0.2', (6, 6, 6, 6), 1.3, 0.5, 1.0, 'o3', 3000, 500, 1.0, 0.2),
    ('two_layer_O3_J1_eps0_kS0.2', (6, 6, 6, 6), 1.3, 0.0, 1.0, 'o3', 3000, 500, 1.0, 0.2),
    ('two_layer_O3_J1_eps0.5_kS0.2_L8', (8, 8, 8, 8), 1.3, 0.5, 1.0, 'o3', 1500, 300, 1.0, 0.2),
]

def one_run(spec):
    tag, shape, beta, eps, J, matter, sw, th_, step = spec[:9]; kS = spec[9] if len(spec) > 9 else 0.0
    if load("mc_%s.json" % tag): return tag
    seed = int.from_bytes(tag.encode()[-4:], 'little')
    t = time.time(); ms, acc = mc_run(shape, beta, sw, th_, eps=eps, J=J, matter=matter, step=step, seed=seed, kS=kS)
    r = analyse(ms, shape); r.update(tag=tag, shape=shape, beta=beta, eps=eps, J=J, kS=kS, matter=matter, sweeps=sw, therm=th_, acc=acc, secs=time.time() - t, seed=seed)
    save("mc_%s.json" % tag, r); print("done", tag, "%.0fs" % r['secs'], flush=True); return tag

def stage_mc(procs=6):
    from multiprocessing import Pool
    with Pool(procs) as p: list(p.imap_unordered(one_run, RUNS))

# ---------------- knot layer: what the photon sees of a hopfion ----------------
def stage_knot(N=64, dx=0.25, R0s=(2.0, 3.0, 4.0)):
    out = []
    for Q in (1, -1, 2):
        for R0 in R0s:
            x = (np.arange(N) - N / 2) * dx; X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
            r = np.sqrt(X**2 + Y**2 + Z**2) + 1e-12; f = np.pi * np.exp(-(r / R0) ** 2)
            z1 = np.cos(f) + 1j * Z / r * np.sin(f); w = (X + 1j * Y) / r
            z2 = np.sin(f) * (w ** abs(Q) if Q > 0 else np.conj(w) ** abs(Q))
            nr = np.sqrt(abs(z1)**2 + abs(z2)**2); z1 /= nr; z2 /= nr
            n = np.stack([2*np.real(np.conj(z1)*z2), 2*np.imag(np.conj(z1)*z2), abs(z1)**2 - abs(z2)**2])
            K = np.fft.fftfreq(N, d=dx) * 2 * np.pi; KX, KY, KZ = np.meshgrid(K, K, K, indexing='ij'); KK = (KX, KY, KZ)
            d = [np.real(np.fft.ifftn(1j * KK[i] * np.fft.fftn(n, axes=(1, 2, 3)), axes=(1, 2, 3))) for i in range(3)]
            # B_f,i = (1/2) eps_ijk n.(d_j n x d_k n)  (skyrmion/CP1 field strength; Mermin-Ho: curl a = B_f / 2 in PHY-76 norm.)
            B = [0.5 * 2 * np.einsum('i...,i...', n, np.cross(d[(i+1) % 3], d[(i+2) % 3], axis=0)) for i in range(3)]
            dV = dx ** 3; R = (X, Y, Z)
            Btot = [float(b.sum() * dV) for b in B]
            divB = sum(np.real(np.fft.ifftn(1j * KK[i] * np.fft.fftn(B[i]))) for i in range(3))
            tor = [0.5 * float(((R[(i+1) % 3] * B[(i+2) % 3] - R[(i+2) % 3] * B[(i+1) % 3]).sum()) * dV) for i in range(3)]
            Bsq = float(sum((b**2).sum() for b in B) * dV)          # Skyrme-type integral int B_f^2
            grad2 = float(sum((di**2).sum() for di in d) * dV)       # int (dn)^2
            # Hopf charge via a = A with curl A = B/ (4pi) normalisation: H = (1/(4pi)^2) int A.B, Coulomb gauge
            Bk = [np.fft.fftn(b) for b in B]; K2 = KX**2 + KY**2 + KZ**2; K2[0, 0, 0] = 1
            Ak = [1j * (KK[(i+1) % 3] * Bk[(i+2) % 3] - KK[(i+2) % 3] * Bk[(i+1) % 3]) / K2 for i in range(3)]
            A = [np.real(np.fft.ifftn(a)) for a in Ak]
            H = float(sum((A[i] * B[i]).sum() for i in range(3)) * dV / (4 * np.pi) ** 2)
            out.append(dict(Q=Q, R0=R0, hopf=H, net_flux=Btot, max_divB=float(abs(divB).max()), toroidal=tor,
                            tor_over_R0sq=tor[2] / R0 ** 2, intB2=Bsq, intGrad2=grad2,
                            derrick_size_ratio_sq=Bsq / grad2))
            print(out[-1], flush=True)
    save("knot.json", out); return out

# ---------------- metric layer: polarisations and stiffness ----------------
def sym_basis():
    E = []
    for i in range(3):
        for j in range(i, 3):
            m = np.zeros((3, 3)); m[i, j] = m[j, i] = 1.0
            E.append(m / np.linalg.norm(m))
    return E
def helicities(vecs):
    """helicity content of a subspace of symmetric 3x3 tensors under rotation about k = z."""
    th = 0.3; Rz = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    E = sym_basis(); M = np.array([[np.sum(Ea * (Rz @ Eb @ Rz.T)) for Eb in E] for Ea in E])
    Bm = np.array(vecs).T; Pm = Bm @ np.linalg.pinv(Bm)
    ev = np.linalg.eigvals(np.linalg.pinv(Bm) @ M @ Bm)
    return sorted([int(round(np.angle(e) / th)) for e in ev])
def stage_grav():
    E = sym_basis(); k = np.array([0, 0, 1.0])
    vec = lambda T: np.array([np.sum(Ea * T) for Ea in E])
    gauge_diffeo = [vec(np.outer(k, x) + np.outer(x, k)) for x in np.eye(3)]
    gauge_scalar = [vec(np.outer(k, k))]                       # Pretko scalar-charge: A_ij -> A_ij + d_i d_j lambda
    ricci_scalar = vec(np.eye(3) - np.outer(k, k))             # linearised scalar constraint (delta k^2 - k k).h = 0
    def physical(gauges, constraints):
        G = np.array(gauges).T if gauges else np.zeros((6, 0))
        Cn = np.array(constraints) if constraints else np.zeros((0, 6))
        # physical = (constraint surface) / (gauge orbit), represented by the orthogonal complement of gauges in constraint surface
        A = np.vstack([Cn, G.T]) if G.size else Cn
        if A.size == 0: return list(np.eye(6))
        u, s, vt = np.linalg.svd(A); rank = int((s > 1e-9).sum())
        return list(vt[rank:])
    def FP(h, kv=k):   # Fierz-Pauli / linearised Einstein static potential, momentum space (real h)
        T = sum(c * Ea for c, Ea in zip(h, E)); tr = np.trace(T); kh = T @ kv
        return 0.5 * np.dot(kv, kv) * np.sum(T * T) - kh @ kh + (kv @ T @ kv) * tr - 0.5 * np.dot(kv, kv) * tr ** 2
    out = {}
    models = {
        'elastic_solid_vector_u': None,
        'symmetric_tensor_no_gauge': ([], []),
        'scalar_charge_rank2 (Pretko)': (gauge_scalar, []),
        'vector_charge_rank2 / lin. diffeo, no scalar constraint': (gauge_diffeo, []),
        'lin. diffeo + scalar constraint (Gu-Wen type)': (gauge_diffeo, [ricci_scalar]),
    }
    for name, spec in models.items():
        if spec is None:
            th = 0.3; Rz = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
            ev = np.linalg.eigvals(Rz); out[name] = dict(n_modes=3, helicities=sorted(int(round(np.angle(e) / th)) for e in ev)); continue
        ph = physical(*spec)
        d = dict(n_modes=len(ph), helicities=helicities(ph) if ph else [])
        if 'diffeo' in name:
            Mfp = np.array([[0.5 * (FP(a + b) - FP(a) - FP(b)) for b in ph] for a in ph])
            d['FP_stiffness_eigs_per_k2'] = sorted(np.linalg.eigvalsh(Mfp).round(6).tolist())
            d['FP_gauge_invariance_check'] = float(max(abs(FP(g)) for g in gauge_diffeo))
        out[name] = d
    tt = vec(np.diag([1, -1, 0]) / np.sqrt(2)); trm = vec((np.eye(3) - np.outer(k, k)) / np.sqrt(2))
    out['FP_TT_mode_per_k2'] = FP(tt); out['FP_transverse_trace_mode_per_k2'] = FP(trm)
    print(json.dumps(out, indent=1)); save("grav.json", out); return out

# ---------------- release delay: PHY-76 machinery, unchanged ----------------
def stage_tau():
    import single_medium_battery as smb
    cs = load("consts.json") or stage_consts(); tu = cs['t_unit_as']; Ra0 = cs['a0_over_xi']
    rows = []
    for dv in (-1.0,):
        r = smb.radial_quench(Ra0, d=3, drive_in=dv); r['t50_as'] = r['t50'] * tu; r['Fprime50'] = r['t50'] / Ra0
        r['in_window'] = bool(WINDOW_AS[0] <= r['t50_as'] <= WINDOW_AS[1]); rows.append(r); print(r, flush=True)
    d = dict(rows=rows, gravity_correction_scale=cs['alpha_G_e'],
             note="uniform-n quench: f = n.(dn x dn) = 0 identically, so the kappa_S and eps terms vanish exactly; metric coupling enters at alpha_G")
    save("tau.json", d); return d

# ---------------- report ----------------
def stage_report():
    L = []; p = L.append
    cs = load("consts.json"); kn = load("knot.json"); gr = load("grav.json"); ta = load("tau.json")
    p("PHY-81 two-layer medium battery — results (generated by two_layer_medium_battery.py report)")
    p("Sectors: (A) ordered O(3)/CP1 knot layer, (B) compact U(1) gauge layer (Wilson, beta=1.3 > beta_c=%.7f), (C) tensor layer." % BETA_C)
    p(""); p("## constants (NIST CODATA 2022, fetched 2026-12-05)")
    for k, v in cs.items(): p("%-22s %s" % (k, v))
    p(""); p("## (a) 4D lattice MC. A_T = connected transverse field-strength correlator <|F_{mu nu}(k)|^2>/V, k along mu; k1=2pi/L, k2=4pi/L")
    p("Coulomb: ratio A_T(k2)/A_T(k1) = 1 (free value A_T = 1/beta_R); Higgs (massive): ratio -> khat2^2/khat1^2 (3.00 at L=6, 3.41 at L=8)")
    p("%-30s %-14s %5s %5s %5s %6s %-17s %-17s %-17s %-15s %-15s %-15s %s" % ('tag', 'shape', 'beta', 'eps', 'J', 'acc', 'plaq', 'rho_mono', 'm', 'A_T(k1)', 'A_T(k2)', 'ratio', 'extra'))
    for spec in RUNS:
        r = load("mc_%s.json" % spec[0])
        if not r: p("%-30s MISSING" % spec[0]); continue
        f = lambda x: "%.4f(%.0f)" % (x[0], x[1] * 1e4) if x else "-"
        extra = "A_L(k1)=%.2e higgs_lim=%.2f" % (r['A_L1'][0], r['higgs_ratio_limit'])
        k1 = (2 * np.sin(np.pi / r['shape'][0])) ** 2; k2 = (2 * np.sin(2 * np.pi / r['shape'][0])) ** 2; rr = r['ratio'][0]
        M2 = k1 * k2 * (rr - 1) / (k2 - rr * k1)
        extra += " M^2(from ratio)=%.3f" % M2
        if 'rho_hedgehog' in r: extra += " rho_hh=%.4f(%.0f)" % (r['rho_hedgehog'][0], 1e4 * r['rho_hedgehog'][1])
        if r.get('kS'): extra += " kS=%.2f" % r['kS']
        if 'slope' in r: extra += " induced <F_p>/Omega_p=%.4f(%.0f) vs eps/beta=%.4f" % (r['slope'][0], r['slope'][1] * 1e4, r['eps'] / r['beta'])
        p("%-30s %-14s %5.2f %5.2f %5.2f %6.3f %-17s %-17s %-17s %-15s %-15s %-15s %s" % (r['tag'], 'x'.join(map(str, r['shape'])), r['beta'], r['eps'], r['J'], r['acc'],
          f(r['plaq']), f(r['rho_mono']), f(r.get('m')), "%.4f(%.0f)" % (r['A_T1'][0], 1e4 * r['A_T1'][1]), "%.4f(%.0f)" % (r['A_T2'][0], 1e4 * r['A_T2'][1]),
          "%.3f(%.0f)" % (r['ratio'][0], 1e3 * r['ratio'][1]), extra))
    p("max |sum of raw plaquettes over a cube| (must be ~1e-14): %s" % max((load("mc_%s.json" % s[0]) or {}).get('raw_resid', 0) for s in RUNS))
    p(""); p("## (b) hopfion as seen by the photon (continuum grid; B_f = (1/2) eps n.(dn x dn))")
    for k in kn or []: p("  " + json.dumps(k))
    p(""); p("## (d) tensor layer polarisations (k along z) and Fierz-Pauli stiffness")
    p(json.dumps(gr, indent=1))
    p(""); p("## (c) release delay (PHY-76 machinery, unchanged)")
    p(json.dumps(ta, indent=1, default=float))
    txt = "\n".join(L) + "\n"; open(os.path.join(HERE, "two_layer_medium_battery_results.txt"), "w").write(txt); print(txt)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("stage", choices=["consts", "mc", "knot", "grav", "tau", "report", "all"])
    a = ap.parse_args()
    if a.stage in ("consts", "all"): stage_consts()
    if a.stage in ("grav", "all"): stage_grav()
    if a.stage in ("knot", "all"): stage_knot()
    if a.stage in ("tau", "all"): stage_tau()
    if a.stage in ("mc", "all"): stage_mc()
    if a.stage in ("report", "all"): stage_report()
