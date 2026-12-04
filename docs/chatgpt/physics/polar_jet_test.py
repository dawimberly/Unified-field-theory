#!/usr/bin/env python3
"""Polar-jet / rotating-sink test in a defocusing Gross-Pitaevskii superfluid (2026-12-04).

Question (Dan): does his repulsive superfluid ("4th dimension") with a spinning sink (analog of a
spinning black hole) send flow / sound out along the spin axis (poles), as Blandford-Znajek jets do?

Model (ASSUMED): i dpsi/dt = [-1/2 lap + |psi|^2 - mu - i Gamma(r) - i sigma(r)] psi + i sigma psi_bg,
units hbar = m = g = n0 = 1  =>  c_s = 1, healing length xi = 1, mu = 1.
 * Gamma(r) = G0 exp(-(r/Rs)^4): absorbing spherical sink at the origin (imaginary potential).
 * A singly (ell=1) or multiply quantized vortex line along z through the sink: psi = f(rho,z,t) e^{i ell phi}.
   Exact reduction of 3D GP for axisymmetric states (axisymmetric ansatz: forbids non-axisymmetric
   instabilities; limitation).  Control: ell = 0 (no rotation) and G0 = 0 (no sink).
 * sigma(r): sponge/reservoir for r > Rsp that relaxes psi to the static background psi_bg.
Linear stage (phonon scattering): psi = psi0 + eps e^{i ell phi}[alpha e^{i m phi} + beta e^{-i m phi}],
 i d alpha/dt = [T_{ell+m} + 2|f|^2 - mu - i(G+s)] alpha + f^2 conj(beta)
 i d beta /dt = [T_{ell-m} + 2|f|^2 - mu - i(G+s)] beta  + f^2 conj(alpha)
 conserved Bogoliubov norm N = int(|alpha|^2 - |beta|^2) dV (Gamma = sigma = 0), current
 j_N = Im(alpha* grad alpha) - Im(beta* grad beta)  (DERIVED here).  Energy of a narrowband pulse = omega N.
Labels: DERIVED (computed here), ASSUMED (model/definition), CITED (fetched this session; see doc), FITTED (none), UNVERIFIED.
Usage: polar_jet_test.py bg|scatter|checks|report ...   (checkpoints in /tmp/polar)
"""
import numpy as np, json, sys, time, argparse, os

MU = 1.0
OUT = os.environ.get("POLAR_OUT", "/tmp/polar")
NTH = 36


class Grid:
    def __init__(s, h, R):
        s.h = h; s.R = R
        s.nr = int(round(R / h)); s.nz = int(round(2 * R / h))
        s.rho = (np.arange(s.nr) + 0.5) * h
        s.z = (np.arange(s.nz) + 0.5) * h - R
        s.RHO, s.Z = np.meshgrid(s.rho, s.z, indexing="ij")
        s.r = np.hypot(s.RHO, s.Z)
        s.rp = s.rho + 0.5 * h; s.rm = s.rho - 0.5 * h
        s.vol = 2 * np.pi * s.RHO * h * h
        s.inv_rho2 = (1.0 / s.rho ** 2)[:, None]


def lap(g, f):
    h = g.h
    fp = np.empty_like(f); fm = np.empty_like(f)
    fp[:-1] = f[1:]; fp[-1] = f[-1]
    fm[1:] = f[:-1]; fm[0] = f[0]
    a = (g.rp[:, None] * (fp - f) - g.rm[:, None] * (f - fm)) / (g.rho[:, None] * h * h)
    if f.shape[1] > 1:
        zp = np.empty_like(f); zm = np.empty_like(f)
        zp[:, :-1] = f[:, 1:]; zp[:, -1] = f[:, -1]
        zm[:, 1:] = f[:, :-1]; zm[:, 0] = f[:, 0]
        a = a + (zp - 2 * f + zm) / (h * h)
    return a


def grad(g, f):
    h = g.h
    dr = np.empty_like(f); dz = np.zeros_like(f)
    dr[1:-1] = (f[2:] - f[:-2]) / (2 * h); dr[0] = (f[1] - f[0]) / h; dr[-1] = (f[-1] - f[-2]) / h
    if f.shape[1] > 1:
        dz[:, 1:-1] = (f[:, 2:] - f[:, :-2]) / (2 * h); dz[:, 0] = (f[:, 1] - f[:, 0]) / h; dz[:, -1] = (f[:, -1] - f[:, -2]) / h
    return dr, dz


def dt_stable(h, Lmax, extra=3.0):
    wmax = (4 + 2 * Lmax ** 2) / h ** 2 + extra
    return 1.8 / wmax


def relax_vortex(ell, h, R, tol=1e-10):
    """Stationary vortex profile (T_ell + f^2 - mu) f = 0 by fixed-mu imaginary-time relaxation (1D in rho)."""
    g = Grid(h, R)
    f = np.tanh(g.rho)[:, None] ** max(ell, 0) if ell > 0 else np.ones((g.nr, 1))
    f = f.astype(float)
    cen = (ell ** 2 / (2 * g.rho ** 2))[:, None]
    dt = 0.9 * 2.0 / ((2 + 2 * ell ** 2) / h ** 2 + 3.0) * 0.5
    for it in range(400000):
        d = -(-0.5 * lap(g, f) + (cen + f ** 2 - MU) * f)
        f = f + dt * d
        if it % 500 == 0 and np.max(np.abs(d)) < tol:
            break
    res = float(np.max(np.abs(d)))
    return f[:, 0], res


class Shell:
    """Bilinear sampling of (rho,z) grid fields on a sphere of radius r at NTH polar-angle bins."""
    def __init__(s, g, r):
        s.r = r
        edges = np.linspace(0, np.pi, NTH + 1)
        s.th = 0.5 * (edges[1:] + edges[:-1])
        s.w = 2 * np.pi * (np.cos(edges[:-1]) - np.cos(edges[1:]))     # solid angle of each bin
        rho = r * np.sin(s.th); z = r * np.cos(s.th)
        xi = np.clip(rho / g.h - 0.5, 0, g.nr - 1.001); xj = np.clip((z + g.R) / g.h - 0.5, 0, g.nz - 1.001)
        s.i = xi.astype(int); s.j = xj.astype(int); s.fi = xi - s.i; s.fj = xj - s.j
        s.st = np.sin(s.th); s.ct = np.cos(s.th)

    def __call__(s, A):
        i, j, a, b = s.i, s.j, s.fi, s.fj
        return ((1 - a) * (1 - b) * A[i, j] + a * (1 - b) * A[i + 1, j] + (1 - a) * b * A[i, j + 1] + a * b * A[i + 1, j + 1])


def cone_avg(shell, x):
    """Solid-angle average of per-bin density x over polar caps (theta<30 or >150) and equatorial band (60..120 deg)."""
    th = np.degrees(shell.th)
    pol = (th < 30) | (th > 150); eq = (th > 60) & (th < 120)
    w = shell.w
    return float((x[pol] * w[pol]).sum() / w[pol].sum()), float((x[eq] * w[eq]).sum() / w[eq].sum())


def bg_setup(g, ell, G0, Rs, Rsp, smax, fv):
    Gam = G0 * np.exp(-(g.r / Rs) ** 4)
    x = np.clip((g.r - Rsp) / (g.R - Rsp), 0, 1)
    sig = smax * np.sin(0.5 * np.pi * x) ** 2
    fbg = np.repeat(fv[:, None], g.nz, axis=1).astype(complex)
    cen = ell ** 2 * 0.5 * g.inv_rho2
    return Gam, sig, fbg, cen


def rhs_bg(g, f, Gam, sig, fbg, cen):
    n = f.real ** 2 + f.imag ** 2
    return -1j * (-0.5 * lap(g, f) + (cen + n - MU) * f) - (Gam + sig) * f + sig * fbg


TRAMP = 20.0   # ASSUMED: sink switched on smoothly (smoothstep) over t in [0, TRAMP] to limit the switch-on shock


def ramp(t):
    x = min(max(t / TRAMP, 0.0), 1.0)
    return x * x * (3 - 2 * x)


def rk4(rhs, y, dt):
    k1 = rhs(y); k2 = rhs(y + 0.5 * dt * k1); k3 = rhs(y + 0.5 * dt * k2); k4 = rhs(y + dt * k3)
    return y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


def bg_diag(g, f, ell, shells, Gam, sig, fbg, cen, ft=None):
    n = np.abs(f) ** 2
    dr, dz = grad(g, f)
    jr_ = (np.conj(f) * dr).imag; jz_ = (np.conj(f) * dz).imag
    if ft is None:
        ft = rhs_bg(g, f, Gam, sig, fbg, cen)
    # energy flux J_E = -Re(dpsi/dt grad psi*)
    Er = -(ft * np.conj(dr)).real; Ez = -(ft * np.conj(dz)).real
    res = {}
    for r, sh in shells.items():
        jrad = sh(jr_) * sh.st + sh(jz_) * sh.ct
        Erad = sh(Er) * sh.st + sh(Ez) * sh.ct
        nn = sh(n)
        res[r] = dict(mass_in=float(-(jrad * r * r * sh.w).sum()),            # inflow rate through sphere
                      Eout=float((Erad * r * r * sh.w).sum()),
                      mflux_dens=(r * r * jrad), eflux_dens=(r * r * Erad), n=nn,
                      pi_kin=(jrad ** 2 / np.maximum(nn, 1e-12)) * r * r)
    return res


def run_bg(a):
    g = Grid(a.h, a.R)
    ell, G0 = a.ell, a.G0
    tag = a.tag or f"bg_l{ell}_G{G0:g}_Rs{a.Rs:g}_h{a.h:g}"
    fv, res0 = relax_vortex(ell, a.h, a.R)
    Gam, sig, fbg, cen = bg_setup(g, ell, G0, a.Rs, a.Rsp, a.smax, fv)
    f = fbg.copy()
    dt = dt_stable(a.h, abs(ell))
    nsteps = int(np.ceil(a.T / dt)); dt = a.T / nsteps
    shells = {r: Shell(g, r) for r in (5.0, 8.0, 11.0, 14.0)}
    hist = []; Mcum_drain = 0.0; Mcum_sp = 0.0
    N0 = float((np.abs(f) ** 2 * g.vol).sum())
    rec_every = max(1, int(round(1.0 / dt)))
    t0 = time.time()
    last_d = None
    for it in range(nsteps + 1):
        if it % rec_every == 0:
            n = np.abs(f) ** 2
            drain = float((2 * Gam * ramp(it * dt) * n * g.vol).sum()); spl = float((2 * sig * (n - (np.conj(f) * fbg).real) * g.vol).sum())
            d = bg_diag(g, f, ell, shells, Gam * ramp(it * dt), sig, fbg, cen)
            ft = rhs_bg(g, f, Gam * ramp(it * dt), sig, fbg, cen)
            mask = (g.r > 2 * a.Rs) & (g.r < 14)
            dd = float(np.max(np.abs(ft)[mask]))
            hist.append(dict(t=it * dt, N=float((n * g.vol).sum()), drain=drain, spl=spl, ft_max=dd,
                             Q={r: d[r]["mass_in"] for r in shells}, Eout={r: d[r]["Eout"] for r in shells},
                             cones={r: dict(m=cone_avg(shells[r], d[r]["mflux_dens"]), e=cone_avg(shells[r], d[r]["eflux_dens"]),
                                            n=cone_avg(shells[r], d[r]["n"]), pk=cone_avg(shells[r], d[r]["pi_kin"])) for r in shells}))
            if last_d is not None:
                dtt = hist[-1]["t"] - hist[-2]["t"]
                Mcum_drain += 0.5 * (hist[-1]["drain"] + hist[-2]["drain"]) * dtt
                Mcum_sp += 0.5 * (hist[-1]["spl"] + hist[-2]["spl"]) * dtt
            last_d = d
            if it % (rec_every * 10) == 0:
                print(f"{tag} t={it*dt:7.2f} N={hist[-1]['N']:.4f} Q8={d[8.0]["mass_in"]:.4f} ft={dd:.2e} wall={time.time()-t0:.0f}s", flush=True)
                np.savez(f"{OUT}/{tag}.ckpt.npz", f=f, t=it * dt)
        if it < nsteps:
            Gt = Gam * ramp((it + 0.5) * dt)   # ramp evaluated at mid-step (2nd-order in time for the ramp)
            f = rk4(lambda y: rhs_bg(g, y, Gt, sig, fbg, cen), f, dt)
    d = bg_diag(g, f, ell, shells, Gam, sig, fbg, cen)
    # maps
    n = np.abs(f) ** 2
    dr, dz = grad(g, f)
    jr_ = (np.conj(f) * dr).imag; jz_ = (np.conj(f) * dz).imag; jph = ell * n / g.RHO
    jrad_g = (g.RHO * jr_ + g.Z * jz_) / g.r
    sup_r = jrad_g ** 2 > n ** 3                     # radial inflow supersonic (|v_r|>c_s)   [ASSUMED def.]
    sup_t = (jr_ ** 2 + jz_ ** 2 + jph ** 2) > n ** 3   # total flow supersonic = ergo-region (Visser)
    edges = np.linspace(0, np.pi, NTH + 1); thm = 0.5 * (edges[1:] + edges[:-1])
    ext = lambda mask: [float(np.max(np.where(mask & (np.abs(np.arctan2(g.RHO, g.Z) - th) < 0.5 * np.pi / NTH) & (g.r < 14), g.r, 0))) for th in thm]
    out = dict(tag=tag, ell=ell, G0=G0, Rs=a.Rs, h=a.h, R=a.R, Rsp=a.Rsp, smax=a.smax, T=a.T, dt=dt, vortex_relax_residual=res0,
               N0=N0, hist=hist, Mcum_drain=Mcum_drain, Mcum_sp=Mcum_sp,
               horizon_extent_theta=ext(sup_r), ergo_extent_theta=ext(sup_t), theta_deg=list(np.degrees(thm)),
               final={str(r): dict(mass_in=d[r]["mass_in"], Eout=d[r]["Eout"], mflux_dens=list(map(float, d[r]["mflux_dens"])),
                                   eflux_dens=list(map(float, d[r]["eflux_dens"])), n=list(map(float, d[r]["n"])),
                                   cones_m=cone_avg(shells[r], d[r]["mflux_dens"]), cones_n=cone_avg(shells[r], d[r]["n"]),
                                   cones_e=cone_avg(shells[r], d[r]["eflux_dens"])) for r in shells})
    # axial-jet check: outward j_z along the axis region (rho<3), 2Rs<|z|<20
    mk = (g.RHO < 3) & (np.abs(g.Z) > 2 * a.Rs) & (np.abs(g.Z) < 14)
    out["axial_outflow_max"] = float(np.max(np.where(mk, jz_ * np.sign(g.Z), -1e9)))
    out["axial_outflow_min"] = float(np.min(np.where(mk, jz_ * np.sign(g.Z), 1e9)))
    jr_out = np.where((g.r > 2 * a.Rs) & (g.r < 14), jrad_g, -1e9)
    out["max_outward_jr_anywhere"] = float(np.max(jr_out))
    out["zsym_dev"] = float(np.max(np.abs(n - n[:, ::-1])))
    out["min_n_nonaxis"] = float(np.min(n[g.RHO > 3]))
    # steady-state flux budget: mass N(T)-N(0) + drain + sponge
    out["mass_budget_resid"] = float(hist[-1]["N"] - N0 + Mcum_drain + Mcum_sp)
    json.dump(out, open(f"{OUT}/{tag}.json", "w"))
    np.savez(f"{OUT}/{tag}.npz", f=f, fbg=fbg, fv=fv)
    print("done", tag, f"wall={time.time()-t0:.0f}s", flush=True)


def omega_b(k):
    return k * np.sqrt(k * k / 4 + 1)


def cg_b(k, e=1e-5):
    return (omega_b(k + e) - omega_b(k - e)) / (2 * e)


def run_scatter(a):
    bgtag = a.bg
    z = np.load(f"{OUT}/{bgtag}.npz"); meta = json.load(open(f"{OUT}/{bgtag}.json"))
    g = Grid(meta["h"], meta["R"]); ell = meta["ell"]; Rs = meta["Rs"]
    f = z["f"]; fbg = z["fbg"]
    Gam, sig, _, _ = bg_setup(g, ell, meta["G0"], Rs, meta["Rsp"], meta["smax"], z["fv"])
    if a.closed:
        Gam = 0 * Gam; sig = 0 * sig
    m, k0 = a.m, a.k0
    n = np.abs(f) ** 2; f2 = f * f
    W = 2 * n - MU
    cA = ((ell + m) ** 2 * 0.5) * g.inv_rho2; cB = ((ell - m) ** 2 * 0.5) * g.inv_rho2
    r = g.r
    env = np.exp(-0.5 * ((r - a.R0) / a.w) ** 2) * np.exp(-1j * k0 * (r - a.R0)) / np.maximum(r, 1e-9)
    ang = (g.RHO / np.maximum(r, 1e-9)) ** abs(m)
    al = (env * ang).astype(complex) * a.eps
    om = omega_b(k0); c = om - k0 * k0 / 2 - 1.0
    be = c * np.conj(al)
    def rhs(y):
        A, B = y
        dA = -1j * (-0.5 * lap(g, A) + (cA + W) * A + f2 * np.conj(B)) - (Gam + sig) * A
        dB = -1j * (-0.5 * lap(g, B) + (cB + W) * B + f2 * np.conj(A)) - (Gam + sig) * B
        return np.stack([dA, dB])
    y = np.stack([al, be])
    dt = dt_stable(g.h, abs(ell) + abs(m))
    nsteps = int(np.ceil(a.Ts / dt)); dt = a.Ts / nsteps
    sh = Shell(g, a.rp)
    N = lambda y: float(((np.abs(y[0]) ** 2 - np.abs(y[1]) ** 2) * g.vol).sum())
    def flux(y):
        A, B = y
        dAr, dAz = grad(g, A); dBr, dBz = grad(g, B)
        jr_ = (np.conj(A) * dAr).imag - (np.conj(B) * dBr).imag
        jz_ = (np.conj(A) * dAz).imag - (np.conj(B) * dBz).imag
        jrad = sh(jr_) * sh.st + sh(jz_) * sh.ct
        return jrad * a.rp ** 2          # per-solid-angle norm flux density (outward +)
    rec_every = max(1, int(round(0.1 / dt)))
    ts = []; Fs = []; Ns = []; drain = []
    N0 = N(y); t0 = time.time(); cum_sink = 0.0; prev = None
    for it in range(nsteps + 1):
        if it % rec_every == 0:
            ts.append(it * dt); Fs.append(flux(y)); Ns.append(N(y))
            dr_ = float((2 * (Gam + sig) * (np.abs(y[0]) ** 2 - np.abs(y[1]) ** 2) * g.vol).sum())
            drain.append(dr_)
        if it < nsteps:
            y = rk4(rhs, y, dt)
    ts = np.array(ts); Fs = np.array(Fs); Ns = np.array(Ns); drain = np.array(drain)
    tsplit = a.R0 / cg_b(k0)
    dtr = ts[1] - ts[0]
    inm = ts < tsplit; outm = ts >= tsplit
    Fb_in = -np.trapezoid(Fs[inm] * sh.w[None, :], ts[inm], axis=0)      # norm entering through sphere, per bin
    Fb_out = np.trapezoid(Fs[outm] * sh.w[None, :], ts[outm], axis=0)
    Nin = float(Fb_in.sum()); Nout = float(Fb_out.sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio_bin = np.where(Fb_in > 1e-14 * max(Nin, 1e-300), Fb_out / np.where(Fb_in == 0, 1, Fb_in), np.nan)
    dens_in = Fb_in / sh.w; dens_out = Fb_out / sh.w
    th = np.degrees(sh.th)
    pol = (th < 30) | (th > 150); eq = (th > 60) & (th < 120)
    out = dict(bg=bgtag, ell=ell, G0=meta["G0"], h=meta["h"], m=m, k0=k0, omega=float(om), cg=float(cg_b(k0)), R0=a.R0, w=a.w, Ts=a.Ts, rp=a.rp,
               eps=a.eps, N0=N0, Nfinal=float(Ns[-1]), N_in_cross=Nin, N_out_cross=Nout, ratio=Nout / Nin if Nin != 0 else None,
               in_pole_over_eq=float(dens_in[pol].sum() / max(dens_in[eq].sum(), 1e-300) * eq.sum() / pol.sum()) if Nin else None,
               out_pole_over_eq=float(dens_out[pol].sum() / max(dens_out[eq].sum(), 1e-300) * eq.sum() / pol.sum()) if Nin else None,
               ratio_pol=float(Fb_out[pol].sum() / Fb_in[pol].sum()) if Fb_in[pol].sum() > 0 else None,
               ratio_eq=float(Fb_out[eq].sum() / Fb_in[eq].sum()) if Fb_in[eq].sum() > 0 else None,
               sink_norm=float(np.trapezoid(drain, ts)), tsplit=float(tsplit),
               Fb_in=list(map(float, Fb_in)), Fb_out=list(map(float, Fb_out)), wall=time.time() - t0, closed=bool(a.closed))
    # budget: N0 - N(T) = absorbed (sink+sponge) + (norm outside box: none); report residual
    out["norm_budget_resid"] = float(Ns[-1] - N0 + out["sink_norm"])
    tag = a.tag or f"sc_{bgtag}_m{m}_k{k0:g}" + ("_closed" if a.closed else "")
    json.dump(out, open(f"{OUT}/{tag}.json", "w"))
    print("done", tag, f"ratio={out['ratio']:.4f} Nin={Nin:.3e} wall={time.time()-t0:.0f}s", flush=True)


def run_checks(a):
    """(1) closed-system mass/energy conservation of the nonlinear solver, (2) norm conservation of linear solver,
    (3) linear vs nonlinear (m=0) agreement, (4) vortex/stationary-state residual.  h = a.h."""
    h = a.h; R = 20.0
    g = Grid(h, R); res = {}
    for ell in (0, 1):
        fv, r0 = relax_vortex(ell, h, R)
        Gam, sig, fbg, cen = bg_setup(g, ell, 0.0, 1.5, 15.0, 0.0, fv)
        f = fbg * (1 + 0.3 * np.exp(-(g.r / 4) ** 2))
        dt = dt_stable(h, ell); T = 15.0; ns = int(np.ceil(T / dt)); dt = T / ns
        E = lambda f: float(((0.5 * (np.abs(grad(g, f)[0]) ** 2 + np.abs(grad(g, f)[1]) ** 2) + ell ** 2 * 0.5 * g.inv_rho2 * np.abs(f) ** 2
                              + 0.5 * np.abs(f) ** 4 - MU * np.abs(f) ** 2) * g.vol).sum())
        N0 = float((np.abs(f) ** 2 * g.vol).sum()); E0 = E(f)
        for it in range(ns):
            f = rk4(lambda y: rhs_bg(g, y, Gam, sig, fbg, cen), f, dt)
        N1 = float((np.abs(f) ** 2 * g.vol).sum()); E1 = E(f)
        res[f"closed_ell{ell}"] = dict(dN_rel=(N1 - N0) / N0, dE_rel=(E1 - E0) / abs(E0), vortex_relax_resid=r0, h=h, T=T)
        # stationary vortex stays stationary
        f = fbg.copy()
        for it in range(int(2.0 / dt)):
            f = rk4(lambda y: rhs_bg(g, y, Gam, sig, fbg, cen), f, dt)
        res[f"closed_ell{ell}"]["stationary_drift_max"] = float(np.max(np.abs(f - fbg)))
    # linear vs nonlinear (m=0), ell=1 vortex background, no sink
    ell = 1; fv, _ = relax_vortex(ell, h, R)
    Gam, sig, fbg, cen = bg_setup(g, ell, 0.0, 1.5, 15.0, 0.0, fv)
    eps = 1e-4; env = np.exp(-0.5 * ((g.r - 8) / 2.5) ** 2) * np.exp(-1j * 0.6 * (g.r - 8)) / np.maximum(g.r, 1e-9)
    d0 = (env * eps).astype(complex)
    fnl = fbg + d0
    n = np.abs(fbg) ** 2; f2 = fbg * fbg; W = 2 * n - MU; cc = 0.5 * ell ** 2 * g.inv_rho2
    def rl(y):
        A, B = y
        return np.stack([-1j * (-0.5 * lap(g, A) + (cc + W) * A + f2 * np.conj(B)),
                         -1j * (-0.5 * lap(g, B) + (cc + W) * B + f2 * np.conj(A))])
    y = np.stack([d0, 0 * d0]); dt = dt_stable(h, 1); T = 8.0; ns = int(np.ceil(T / dt)); dt = T / ns
    N = lambda y: float(((np.abs(y[0]) ** 2 - np.abs(y[1]) ** 2) * g.vol).sum()); Na = N(y)
    for it in range(ns):
        y = rk4(rl, y, dt); fnl = rk4(lambda q: rhs_bg(g, q, Gam, sig, fbg, cen), fnl, dt)
    lin = y[0] + y[1]; nl = fnl - fbg
    res["lin_vs_nonlin_m0"] = dict(rel_L2=float(np.sqrt((np.abs(lin - nl) ** 2 * g.vol).sum() / (np.abs(nl) ** 2 * g.vol).sum())),
                                   norm_drift_rel=(N(y) - Na) / Na, eps=eps, T=T)
    json.dump(res, open(f"{OUT}/checks_h{h:g}.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


def run_report(a):
    """Print the tables used in docs/chatgpt/polar-jet-test-2026-12-04.md from the JSON checkpoints in OUT."""
    import glob
    print("== Background states (last 20 time units; mean +- std of inflow Q through spheres) ==")
    for fn in sorted(glob.glob(f"{OUT}/bg_*.json")):
        d = json.load(open(fn)); H = d["hist"]; last = [x for x in H if x["t"] >= H[-1]["t"] - 20]
        q = lambda r: (np.mean([x["Q"][r] for x in last]), np.std([x["Q"][r] for x in last]))
        fin = d["final"]["8.0"]; mp, me = fin["cones_m"]; npl, neq = fin["cones_n"]
        he = np.array(d["horizon_extent_theta"]); ee = np.array(d["ergo_extent_theta"])
        print(f"{d['tag']}: Q5={q('5.0')[0]:.3f}+-{q('5.0')[1]:.3f} Q8={q('8.0')[0]:.3f}+-{q('8.0')[1]:.3f} drain={last[-1]['drain']:.3f} "
              f"| polar/eq inflow per sr (r=8)={mp/me if me else float('nan'):.3f} n_pol={npl:.3f} n_eq={neq:.3f} "
              f"| horizon r_eq={he[16:20].max():.2f} r_pole={he[:2].max():.2f} ergo r_eq={ee[16:20].max():.2f} r_pole={ee[:2].max():.2f} "
              f"| max outward j_r={d['max_outward_jr_anywhere']:.2e} max axial outflow j_z={d['axial_outflow_max']:.2e} "
              f"| |dpsi/dt|max={H[-1]['ft_max']:.1e} mass-budget resid={d['mass_budget_resid']:.3f}")
    print("== Phonon pulse scattering (ratio = norm out / norm in through r=rp) ==")
    for fn in sorted(glob.glob(f"{OUT}/sc_*.json")):
        d = json.load(open(fn))
        print(f"{d['bg']} m={d['m']:+d} k0={d['k0']} omega={d['omega']:.3f}: R={d['ratio']:.4f} R_pol={d['ratio_pol']} R_eq={d['ratio_eq']} "
              f"Nin={d['N_in_cross']:.3e} budget_resid={d['norm_budget_resid']:.1e}")


def main():
    p = argparse.ArgumentParser(); sp = p.add_subparsers(dest="cmd")
    b = sp.add_parser("bg"); b.add_argument("--ell", type=int, default=1); b.add_argument("--G0", type=float, default=1.0)
    b.add_argument("--Rs", type=float, default=1.5); b.add_argument("--h", type=float, default=0.25); b.add_argument("--R", type=float, default=40.0)
    b.add_argument("--Rsp", type=float, default=18.0); b.add_argument("--smax", type=float, default=0.5); b.add_argument("--T", type=float, default=200.0)
    b.add_argument("--tag", default="")
    s = sp.add_parser("scatter"); s.add_argument("--bg", required=True); s.add_argument("--m", type=int, default=1); s.add_argument("--k0", type=float, default=0.6)
    s.add_argument("--R0", type=float, default=15.0); s.add_argument("--w", type=float, default=2.5); s.add_argument("--Ts", type=float, default=32.0)
    s.add_argument("--rp", type=float, default=7.0); s.add_argument("--eps", type=float, default=1e-3); s.add_argument("--closed", action="store_true"); s.add_argument("--tag", default="")
    sp.add_parser("report")
    c = sp.add_parser("checks"); c.add_argument("--h", type=float, default=0.25)
    a = p.parse_args()
    os.makedirs(OUT, exist_ok=True)
    {"bg": run_bg, "scatter": run_scatter, "checks": run_checks, "report": run_report}[a.cmd](a)


if __name__ == "__main__":
    main()
