#!/usr/bin/env python3
"""PHY-103: where does the 2-3x gap between our Q=1 inertias and Krusch-Speight (KS) Table 2 come from?
Library + stages.  Inertia convention (KS eq 5.1, lambda=1, a = 2 T(omega=1)):
   a_un = ∫ [ |n_t|^2 + Σ_i |n_t × ∂_i n|^2 ]  d^3x   (n_t = generator applied to n, unit angular velocity)
   Sutcliffe-unit inertia I = 2*NORM*(that integral)... so a_un = I/(2 NORM) is directly comparable to KS a*, b* (their lambda=1, V=∫½|∂n|²+¼Σ|∂n×∂n|²)
   KS energy M_KS = E_un/2 with E_un = ∫[∂n·∂n + ½|∂_i n×∂_j n|²] (our unnormalised energy).
Stages: norm | ks | relax <M> | spher (re-evaluate saved κ=0.5,M=1) ."""
import os, sys, math, json, time
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
os.environ.setdefault("OMP_NUM_THREADS", "2"); os.environ.setdefault("NUMBA_NUM_THREADS", "2")
import hopfion_unlocking_3d as H
NORM = H.NORM
RUNS = "/workspace/uft-work/runs"
OUT = os.path.join(D, "inertia_check_results.txt")
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True)
    with open(OUT, "a") as f: f.write(s + "\n")

def cr(a, b): return np.stack([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])
def dgrad(n, h):
    d = lambda f, ax: (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * h)
    return [np.stack([d(n[c], ax) for c in range(3)]) for ax in range(3)]
def grid(N, h):
    x = (np.arange(N) - (N - 1) / 2) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); return X, Y, Z, np.sqrt(X**2 + Y**2 + Z**2)

def inertias(n, h, rmask=None, dn=None):
    """returns dict of un-normalised KS-convention integrals with optional spherical mask r<rmask.
    a = (Ixx+Iyy)/2 from spatial rotations about x,y ; b = Izz spatial ; bI = isospin about e3 ; mix = <Sz,Iz> ; M_tr = mean translation mass ; E_un."""
    N = n.shape[1]; X, Y, Z, r = grid(N, h); dv = h ** 3
    dn = dn or dgrad(n, h)
    m = np.ones((N, N, N), bool) if rmask is None else (r < rmask)
    Pos = (X, Y, Z)
    def spatial(a):
        e = np.zeros(3); e[a] = 1
        v = np.array([e[1]*Pos[2]-e[2]*Pos[1], e[2]*Pos[0]-e[0]*Pos[2], e[0]*Pos[1]-e[1]*Pos[0]])
        return -sum(v[i] * dn[i] for i in range(3))
    zh = np.zeros_like(n); zh[2] = 1.0
    Gs = [spatial(0), spatial(1), spatial(2), cr(zh, n)]
    T = [-dn[0], -dn[1], -dn[2]]   # translations
    def B(u, w):
        dens = (u * w).sum(0) + sum((cr(u, dn[i]) * cr(w, dn[i])).sum(0) for i in range(3))
        return float(dens[m].sum() * dv)
    I = np.array([[B(Gs[i], Gs[j]) for j in range(4)] for i in range(4)])
    Mt = np.mean([B(T[i], T[i]) for i in range(3)])
    # energy (unnormalised) incl. mask
    e2 = sum((dn[i] ** 2).sum(0) for i in range(3))
    e4 = 0.5 * sum((cr(dn[i], dn[j]) ** 2).sum(0) for i in range(3) for j in range(3))
    return dict(a=0.5 * (I[0, 0] + I[1, 1]), b=I[2, 2], bI=I[3, 3], mix=I[2, 3], Mtr=Mt, E2=float(e2[m].sum() * dv), E4=float(e4[m].sum() * dv), I=I)


def ks_ansatz(N, h, fr, Rmax):
    """Hedgehog Q=1 Skyrme config U=cos f + i sin f r_hat.tau Hopf-mapped (KS eq 5.16-5.17 with R(z)=z; Sutcliffe A_{1,1}), profile f(r)=fr(r), f=0 beyond Rmax."""
    X, Y, Z, r = grid(N, h); r = r + 1e-12
    f = np.where(r < Rmax, fr(r), 0.0)
    Z1 = (X + 1j * Y) * np.sin(f) / r; Z2 = np.cos(f) + 1j * Z * np.sin(f) / r
    W = Z1 / np.where(np.abs(Z2) < 1e-14, 1e-14, Z2); den = 1 + np.abs(W) ** 2
    n = np.stack([2 * W.real / den, 2 * W.imag / den, (1 - np.abs(W) ** 2) / den])
    return n / np.sqrt((n ** 2).sum(0, keepdims=True))

def stage_ks(N=81, h=0.25):
    from scipy.interpolate import PchipInterpolator
    from scipy.optimize import minimize
    lat = H.Lattice(N, h, U0=0.0, w=1.0, ell2=0.25, xd=3.0); ex = np.zeros((N, N, N))
    Rmax = N * h / 2 - 0.8; knots = np.linspace(0, Rmax, 10)
    def prof(theta):
        w = np.exp(theta - theta.max()); w = w / w.sum(); g = 1 - np.concatenate([[0], np.cumsum(w)]); g[-1] = 0.0
        return PchipInterpolator(knots, math.pi * g)
    def Efun(theta):
        n = ks_ansatz(N, h, prof(theta), Rmax); E = lat.grad(n, 0.0, ex)[0]; return E * NORM
    th0 = np.log(np.diff(knots) * 0 + 1.0); th0 = np.log(np.array([0.5, 1, 1.2, 1.2, 1, 0.8, 0.5, 0.3, 0.15]))
    t = time.time()
    res = minimize(Efun, th0, method="Nelder-Mead", options=dict(maxfev=900, xatol=1e-3, fatol=1e-6))
    P(f"\n== (ii-a) KS rational-map ansatz, M=0, κ=0, f(r) optimised on the lattice (N={N}, h={h}, box ±{N*h/2:.1f}, {res.nfev} evals, {time.time()-t:.0f}s): E_norm={res.fun:.4f} (true minimum ≈1.204 CITED Sutcliffe)")
    f = prof(res.x); n = ks_ansatz(N, h, f, Rmax)
    np.save(os.path.join(RUNS, f"ks_ansatz_N{N}_h{h}.npy"), n)
    X, Y, Z, r = grid(N, h); dn = dgrad(n, h)
    for rm in (None, 8.0, 6.0, 4.5, 3.5):
        R = inertias(n, h, rm, dn)
        P(f"  mask r<{rm}: M_KS=(E2+E4)/2={(R['E2']+R['E4'])/2:.1f}  a={R['a']:.1f}  b={R['b']:.1f}  b/a={R['b']/R['a']:.3f}")
    P(f"  profile f(r): " + ", ".join(f"{float(f(x)):.2f}@{x:.1f}" for x in (0.5, 1, 1.5, 2, 3, 4, 6)))
    P("  KS Table 2 Q=1: M*=275.0, a*=418.8, b*=369.7 (b/a = 0.883)")
    return n

def stage_relax(Ms, N=61, h=0.30, Rb=8.0, chunk=1500, nchunk=4, dt=0.035, start=None, kappa=0.0, tag=""):
    """kappa=0 (or given) free relaxation at several M in a larger box with a SPHERICAL Dirichlet boundary r>=Rb (n=e3 there)."""
    import spin_orbit_locking as S
    lat = H.Lattice(N, h, U0=0.0, w=1.0, ell2=0.25, xd=3.0)
    X, Y, Z, r = grid(N, h)
    lat.mask = lat.mask | (r >= Rb)
    n = np.load(start) if start else H.normalize(H.hopfion_ansatz(N, h, L=2.3), lat)
    n[:, lat.mask] = 0; n[2][lat.mask] = 1.0; n = H.normalize(n, lat)
    P(f"\n== (ii-b) relax κ={kappa}, N={N}, h={h}, box ±{N*h/2:.1f}, spherical Dirichlet r>={Rb}, dt={dt}, chunks {nchunk}x{chunk} it")
    for M in Ms:
        mod = S.Model(lat, kappa, M=M); hist = []
        t = time.time()
        for c in range(nchunk):
            n, info = S.relax(n, mod, tol=2e-5, maxit=chunk, dt=dt)
            hist.append((info['E'], info['res']))
            if info['res'] < 2e-5: break
        np.save(os.path.join(RUNS, f"relax{tag}_k{kappa}_M{M}_N{N}_h{h}.npy"), n)
        dn = dgrad(n, h)
        Eg = [x[0] for x in hist]
        P(f"  M={M}: it/chunk-hist E_norm(total)={['%.5f'%e for e in Eg]} res={['%.1e'%x[1] for x in hist]} ({time.time()-t:.0f}s)")
        for rm in (None, 6.0, 4.5, 3.5, 2.5):
            R = inertias(n, h, rm, dn); EZ = M * float(((1 - n[2]) / 2)[(r < (99 if rm is None else rm))].sum() * h**3)
            P(f"     mask r<{rm}: E_grad_KS=(E2+E4)/2={(R['E2']+R['E4'])/2:.1f}  a={R['a']:.1f}  b={R['b']:.1f}  b/a={R['b']/R['a']:.3f}  E2/E4={R['E2']/R['E4']:.3f}")
        # radial extent
        s = (1 - n[2]) / 2; rms = math.sqrt(float((s * r**2).sum() / s.sum()))
        P(f"     <r^2>^1/2 of (1-n3)/2 = {rms:.2f}; E_grad_KS/M_ratio vs KS M*=275.0: {(R['E2']+R['E4'])/2/275.0:.3f}")
    return n

def stage_ks2d(hh=0.04, Lr=12.0, Lz=12.0, far=False):
    """Continuum-quality check of KS's own ansatz (same Hopf image of the hedgehog) using axial symmetry: evaluate on the phi=0 half plane
    (rho,z) with d_x=d_rho, d_y=(e_z x n)/rho, d_z, integrate 2*pi*rho drho dz.  Profile f(r) optimised for M_KS (KS Table 2: M*=275.0, a*=418.8, b*=369.7)."""
    from scipy.interpolate import PchipInterpolator
    from scipy.optimize import minimize
    rho = (np.arange(int(Lr / hh)) + 0.5) * hh; z = (np.arange(-int(Lz / hh), int(Lz / hh)) + 0.5) * hh
    RHO, ZZ = np.meshgrid(rho, z, indexing="ij"); r = np.sqrt(RHO**2 + ZZ**2); w2 = 2 * math.pi * RHO * hh * hh
    knots = np.array([0, .5, 1, 1.5, 2, 2.5, 3, 4, 5, 6.5, 8, 10, 14.0] + ([20.0, 28.0, 40.0] if far else []))
    def prof(theta):
        w = np.exp(theta - theta.max()); w /= w.sum(); g = 1 - np.concatenate([[0], np.cumsum(w)]); g[-1] = 0.0
        return PchipInterpolator(knots, math.pi * g)
    def field(f):
        ff = f(r); Z1 = RHO * np.sin(ff) / r; Z2 = np.cos(ff) + 1j * ZZ * np.sin(ff) / r
        W = Z1 / Z2; d = 1 + abs(W)**2
        n = np.stack([2 * W.real / d, 2 * W.imag / d, (1 - abs(W)**2) / d]); return n / np.sqrt((n**2).sum(0))
    ez = np.array([0, 0, 1.0])[:, None, None]
    def dens(n):
        dr = np.gradient(n, hh, axis=1); dz = np.gradient(n, hh, axis=2); dy = cr(np.broadcast_to(ez, n.shape), n) / RHO
        dn = [dr, dy, dz]
        e2 = sum((q**2).sum(0) for q in dn); e4 = 0.5 * sum((cr(dn[i], dn[j])**2).sum(0) for i in range(3) for j in range(3))
        def B(u, v): return ((u * v).sum(0) + sum((cr(u, dn[i]) * cr(v, dn[i])).sum(0) for i in range(3)))
        Sz = -cr(np.broadcast_to(ez, n.shape), n) ; Sx = ZZ * dy ; Sy = -ZZ * dr + RHO * dz
        # NOTE signs: n_t = -v.grad n ; Sx: v=(0,-z,y)->(0,-z,0) => n_t = z d_y n ; Sy: v=(z,0,-x)->(z,0,-rho) => n_t = -z d_x n + rho d_z n
        return e2, e4, B(Sz, Sz), 0.5 * (B(Sx, Sx) + B(Sy, Sy)), dn
    def Mks(theta):
        n = field(prof(theta)); e2, e4, *_ = dens(n); return float(((e2 + e4) * w2).sum() / 2)
    th0 = np.log(np.diff(knots) * np.exp(-(knots[1:] - 0.25 * np.diff(knots)) / 3.0))
    t = time.time(); res = minimize(Mks, th0, method="Nelder-Mead", options=dict(maxfev=1500, xatol=1e-3, fatol=1e-5))
    f = prof(res.x); n = field(f); e2, e4, bb, aa, _ = dens(n)
    P(f"\n== (i)/(ii-a) KS ansatz in the continuum (axial 2D quadrature, hh={hh}, rho<{Lr}, |z|<{Lz}; {res.nfev} evals, {time.time()-t:.0f}s)")
    P(f"  optimised f(r) in the KS ansatz: M_KS={res.fun:.1f}  -> E_norm={res.fun*2*NORM:.4f}  (KS M*=275.0; Sutcliffe true minimum 1.204 -> M_KS 269)")
    for rm in ((None, 30.0, 20.0, 12.0, 8.0, 6.0, 4.5, 3.5) if far else (None, 8.0, 6.0, 4.5, 3.5)):
        m = (r < (99 if rm is None else rm))
        P(f"  mask r<{rm}: M_KS={float(((e2+e4)*w2)[m].sum()/2):.1f}  a={float((aa*w2)[m].sum()):.1f}  b={float((bb*w2)[m].sum()):.1f}")
    P("  profile f(r): " + ", ".join(f"{float(f(x)):.2f}@{x:g}" for x in (0.5, 1, 1.5, 2, 3, 4, 6, 8)))
    P("  KS Table 2 Q=1: M*=275.0, a*=418.8, b*=369.7")

def stage_spher():
    """Re-evaluate saved kappa=0.5, M=1 minimisers (grids A,B,C) with a spherical radial mask; feed masked a,b (and masked DMI tensor) to the PHY-100 rotor solver."""
    import rotor_spectrum_solve as RSS
    out = {}
    P("\n== (ii-c) kappa=0.5, M=1 saved minimisers: inertias with spherical mask r<R (KS-convention integrals; normalised a_n = 2*NORM*a_un is the PHY-100 'a')")
    for g, (N, h) in (("A", (51, 0.2)), ("B", (63, 0.16)), ("C", (77, 0.13))):
        n = np.load(f"{RUNS}/base_{g}_k0.5.npy"); X, Y, Z, r = grid(N, h); dn = dgrad(n, h)
        eps = np.zeros((3, 3, 3))
        for i, j, k in ((0,1,2),(1,2,0),(2,0,1)): eps[i,j,k] = 1; eps[i,k,j] = -1
        for rm in (2.5, 3.0, 3.5, 4.0, None):
            m = np.ones_like(r, bool) if rm is None else (r < rm)
            R = inertias(n, h, rm, dn)
            Mt = np.array([[sum(eps[i, j, k] * (n[i] * dn[l][k])[m].sum() for i in range(3) for k in range(3)) * h**3 for l in range(3)] for j in range(3)])
            Pm = 0.5 * NORM * Mt
            an, bn = 2 * NORM * R['a'], 2 * NORM * R['b']
            out[(g, rm)] = (an, bn, Pm)
            P(f"  grid {g} (h={h}) mask {str(rm):>4}: a_un={R['a']:.1f} b_un={R['b']:.1f} | normalised a={an:.4f} b={bn:.4f} | Pm_perp={Pm[0,0]:+.5f} Pm_zz={Pm[2,2]:+.5f} | E_grad_KS={(R['E2']+R['E4'])/2:.1f}")
    P("\n== effect on PHY-100 J=1/2 weight / splitting / gap (hbar_t = 0.25, 0.5, 1.0; PHY-100 used full-box values)")
    for g in ("A", "C"):
        for rm in (None, 3.5, 2.5):
            an, bn, Pm = out[(g, rm)]
            for hb in (0.25, 0.5, 1.0):
                r_ = RSS.analyse(an, bn, Pm, hb, 15 if hb >= 0.5 else 21, g); o, e = r_["odd"], r_["even"]
                P(f"  grid {g} mask {str(rm):>4} hbar={hb}: split={o['E0']-e['E0']:+.4f} gap_odd={o['gap']:.4f} w(J=1/2)={o['wt'].get(0.5,0):.4f} w(3/2)={o['wt'].get(1.5,0):.4f}")

def stage_conv(grid="A", kappa=0.5, maxit=3000):
    """(iii) is the saved minimiser converged?  Continue the free relaxation (tol 2e-5) from the saved field in its own cube box; compare inertias and E."""
    import spin_orbit_locking as S
    N, h = S.GRIDS[grid]; lat = S.lattice(grid); mod = S.Model(lat, kappa, M=1.0)
    n = np.load(f"{RUNS}/base_{grid}_k{kappa}.npy"); E0, p0, g0 = mod.eg(n)
    gt = H.tang(g0, n); gt[:, lat.mask] = 0
    R0 = inertias(n, h)
    P(f"\n== (iii) convergence of saved grid {grid} κ={kappa} M=1 minimiser: initial max|tangential grad|={np.abs(gt).max():.2e}, E_total={NORM*E0:.6f}; a={R0['a']:.2f}, b={R0['b']:.2f}")
    t = time.time(); n2, info = S.relax(n, mod, tol=2e-5, maxit=maxit, dt=S.DT[grid]); R1 = inertias(n2, h)
    P(f"  after {info['it']} more iterations ({time.time()-t:.0f}s): res={info['res']:.2e}, E_total={info['E']:.6f} (change {info['E']-NORM*E0:+.2e}); a={R1['a']:.2f} ({100*(R1['a']/R0['a']-1):+.2f}%), b={R1['b']:.2f} ({100*(R1['b']/R0['b']-1):+.2f}%)")

if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else "ks"
    if st == "ks":
        stage_ks(int(sys.argv[2]) if len(sys.argv) > 2 else 81, float(sys.argv[3]) if len(sys.argv) > 3 else 0.25)
    elif st == "conv":
        stage_conv(sys.argv[2] if len(sys.argv) > 2 else "A")
    elif st == "spher":
        stage_spher()
    elif st == "ks2d":
        stage_ks2d(*( (0.08, 40.0, 40.0, True) if len(sys.argv) > 2 and sys.argv[2] == "far" else ()))
    elif st == "relax":
        stage_relax([float(x) for x in sys.argv[2].split(",")], N=71, h=0.20, Rb=6.5, dt=0.02, chunk=1200, nchunk=4, start=(sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "none" else None))
