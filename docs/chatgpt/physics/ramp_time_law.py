#!/usr/bin/env python3
"""PHY-79 (2026-12-05): ramp-time law for the PHY-71 barrier (first-order) phase switch.

Question: how does the release delay scale with the ramp time T_r of a drive swept through the switch threshold?
Model (REPO 2600518, ASSUMED there): uniform mode of the damped GP/TDGL switch, n' = -2 gamma n mu(n; r),
mu = r - 2n + n^2 (first-order variant; ordered spinodal = saddle-node at r = 1, n* = 1), plus the 2D field
(Field class imported unchanged from phase_switch_tau_c.py).  Units hbar = m = mu_bulk = 1 (time unit hbar/mu).

Delay definition used throughout (ASSUMED, see doc section 3): D = t(n crosses level * n_lock) - t(drive crosses r = 1).
i.e. measured from the moment the drive crosses threshold, NOT from ramp start (ramp start adds a trivial
linear term (r_c - r_out)/(r_in - r_out) * T_r).

Stages: analytic | uniform | robust | noise | field | exp | report.   NumPy only; fixed seeds; nothing tuned.
Checkpoints: $RAMP_OUT (default /tmp/ramp).
"""
import numpy as np, json, os, sys, math, time, argparse
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
OUT = os.environ.get("RAMP_OUT", "/tmp/ramp")

Y_STAR_CITED = 2.338107410459767   # -(first zero of Ai); Bergeot, Berglund & Zogheib arXiv:2512.10460 eq.(2.7); fetched 2026-12-05
HBAR_EVS = 6.582119569e-16         # NIST CODATA hbar in eV s, fetched 2026-12-05
TAU_WIN_AS = (0.35, 0.90)          # REPO motivating range (do-si-do-deep-dive; T5 ee733ec)
SIGMA_DIFF_AS = 0.20               # REPO PHY-77 (d7e6d2d) proposed precision on per-setting delay difference
PULSE_AS = (200.0, 600.0)          # REPO PHY-77 example settings (~200 as vs >= 600 as, factor >= 3)


def save(name, obj):
    os.makedirs(OUT, exist_ok=True); p = os.path.join(OUT, name)
    with open(p + ".tmp", "w") as f: json.dump(obj, f, default=float, indent=1)
    os.replace(p + ".tmp", p)


def load(name):
    return json.load(open(os.path.join(OUT, name)))


# ---------------------------------------------------------------- generic adaptive RK45 (Dormand-Prince), scalar/vector
def dopri(f, t0, y0, t_end, stop=None, rtol=1e-9, atol=1e-12, h0=1e-3, hmax=1.0):
    c = [0, 1/5, 3/10, 4/5, 8/9, 1, 1]
    A = [[], [1/5], [3/40, 9/40], [44/45, -56/15, 32/9], [19372/6561, -25360/2187, 64448/6561, -212/729],
         [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656], [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84]]
    b5 = [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0]
    b4 = [5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40]
    t, y, h = t0, np.array(y0, float), h0
    while t < t_end:
        h = min(h, t_end - t, hmax)
        k = []
        for i in range(7):
            yi = y + h * sum(A[i][j] * k[j] for j in range(i)) if i else y
            k.append(np.asarray(f(t + c[i] * h, yi), float))
        y5 = y + h * sum(b5[i] * k[i] for i in range(7)); y4 = y + h * sum(b4[i] * k[i] for i in range(7))
        err = np.max(np.abs(y5 - y4) / (atol + rtol * np.maximum(np.abs(y), np.abs(y5))))
        if err <= 1 or h < 1e-12:
            if stop is not None:
                s0, s1 = stop(t, y), stop(t + h, y5)
                if s0 > 0 >= s1:   # event: refine by bisection with RK4 substeps from (t, y)
                    lo, hi = 0.0, h
                    for _ in range(60):
                        mid = 0.5 * (lo + hi); ym = rk4(f, t, y, mid, 64)
                        if stop(t + mid, ym) > 0: lo = mid
                        else: hi = mid
                    return t + 0.5 * (lo + hi), rk4(f, t, y, 0.5 * (lo + hi), 64)
            t, y = t + h, y5
        h = h * min(5.0, max(0.2, 0.9 * (1.0 / max(err, 1e-16)) ** 0.2))
    return None, y


def rk4(f, t, y, H, n):
    h = H / n; y = np.array(y, float)
    for i in range(n):
        k1 = np.asarray(f(t, y)); k2 = np.asarray(f(t + h/2, y + h/2*k1)); k3 = np.asarray(f(t + h/2, y + h/2*k2)); k4 = np.asarray(f(t + h, y + h*k3))
        y = y + h/6*(k1 + 2*k2 + 2*k3 + k4); t += h
    return y


# ---------------------------------------------------------------- stage analytic
def airy_zero():
    """DERIVED check of y*: integrate w'' = -u w (w(u) = Ai(-u) up to normalisation) from u = -12 using the
    leading WKB form of Ai(z), z = -u, and locate the first zero of w."""
    z0 = 12.0
    w0 = math.exp(-2/3 * z0**1.5) * z0**-0.25
    dwdz = w0 * (-math.sqrt(z0) - 1/(4*z0))        # d/dz of the WKB form
    y = np.array([w0, -dwdz])                      # dw/du = -dw/dz
    f = lambda u, Y: np.array([Y[1], -u * Y[0]])
    tz, _ = dopri(f, -z0, y, 5.0, stop=lambda u, Y: Y[0] / w0, rtol=1e-12, atol=1e-30, hmax=0.01)
    return tz


def stage_analytic():
    yz = airy_zero()
    out = dict(y_star_cited=Y_STAR_CITED, y_star_derived=yz, rel_diff=(yz - Y_STAR_CITED) / Y_STAR_CITED)
    # law for the PHY-71 uniform first-order mode: near n*=1, x = n-1, delta = r-1:  x' = -2 gamma n (x^2 + delta)
    # with n ~ 1:  a = 2 gamma ; linear ramp r_out -> r_in over T_r:  v = (r_in - r_out)/T_r
    # D_slow = y* (a^2 v)^(-1/3) = y* (2 gamma)^(-2/3) ((r_in - r_out)/T_r)^(-1/3)        (DERIVED, Riccati -> Airy)
    out['law'] = "D_slow = y* * (a^2 v)^(-1/3),  a = 2*gamma*n_star (n_star=1),  v = (r_in-r_out)/T_r  =>  D ~ T_r^(1/3)"
    out['crossover'] = "T_c = (r_in-r_out) * y*^(3/2) / (a * delta_1^(3/2)),  delta_1 = r_in - 1"
    save("analytic.json", out); print(json.dumps(out, indent=1)); return out


# ---------------------------------------------------------------- uniform first-order mode
def mu1(n, r): return r - 2*n + n*n


def uniform_delay(T_r, gamma=0.3, r_out=-1.0, r_in=2.0, level=0.1, shape='linear', sigma_g=None, late_start=False):
    """Deterministic uniform-mode delay past threshold. shape: 'linear' | 'smooth' (sin^2 ramp) | 'gauss' (pulse
    r_out + (r_in - r_out) exp(-t^2/(2 sigma^2)), t from -6 sigma).  Returns (D, t_threshold, switched?)."""
    n_lock = 1 + math.sqrt(1 - r_out)
    a_frac = (1.0 - r_out) / (r_in - r_out)     # fraction of ramp at which r = 1
    if shape == 'gauss':
        s = sigma_g; t0 = -6 * s
        def r(t): return r_out + (r_in - r_out) * math.exp(-t*t / (2*s*s))
        t_th = -s * math.sqrt(2 * math.log(1 / a_frac)) if r_in > 1 else None
        t_end = 6 * s + 200
    else:
        t0 = 0.0
        if T_r <= 0:
            def r(t): return r_in
            t_th = 0.0
        elif shape == 'linear':
            def r(t): return r_out + (r_in - r_out) * min(t / T_r, 1.0)
            t_th = a_frac * T_r
            if late_start:   # start on the stable branch 60 slow-times before threshold (pullback attractor; checked vs full run)
                v = (r_in - r_out) / T_r; tau = ((2 * gamma) ** 2 * v) ** (-1/3)
                t0 = max(0.0, t_th - 60 * tau); n_lock = 1 + math.sqrt(1 - r(t0))
        else:
            def r(t): return r_out + (r_in - r_out) * (math.sin(0.5 * math.pi * min(t / T_r, 1.0)) ** 2)
            t_th = 2 * T_r / math.pi * math.asin(math.sqrt(a_frac))
        t_end = max(T_r, 0) + 500
    f = lambda t, y: np.array([-2 * gamma * y[0] * mu1(y[0], r(t))])
    hmax = 0.5 if T_r <= 0 else max(0.05, min(0.5, (T_r if T_r > 0 else 1) / 50))
    if shape == 'gauss': hmax = max(0.05, min(0.5, sigma_g / 50))
    n_ref = 1 + math.sqrt(1 - r_out)
    tc, y = dopri(f, t0, [n_lock], t_end, stop=lambda t, y: y[0] - level * n_ref, hmax=hmax)
    if tc is None: return None, t_th, False
    return tc - t_th, t_th, True


def slow_pred(T_r, gamma=0.3, dr=3.0):
    return Y_STAR_CITED * (2 * gamma) ** (-2/3) * (dr / T_r) ** (-1/3)


def fit_power_offset(T, D, w=None, pgrid=None):
    """D = A T^p + C ; grid over p, weighted linear LS for (A, C). Returns p, A, C, chi2 curve."""
    T, D = np.asarray(T, float), np.asarray(D, float); w = np.ones_like(D) if w is None else np.asarray(w, float)
    pgrid = np.linspace(0.05, 0.8, 1501) if pgrid is None else pgrid
    best = None; chis = []
    for p in pgrid:
        M = np.vstack([T**p, np.ones_like(T)]).T * np.sqrt(w)[:, None]
        coef, *_ = np.linalg.lstsq(M, D * np.sqrt(w), rcond=None)
        chi = float(np.sum((M @ coef - D * np.sqrt(w))**2)); chis.append(chi)
        if best is None or chi < best[3]: best = (p, coef[0], coef[1], chi)
    return dict(p=best[0], A=best[1], C=best[2], chi2=best[3]), np.array(chis), pgrid


def local_slopes(T, D):
    lT, lD = np.log(T), np.log(D)
    return [(float(np.exp(0.5*(lT[i]+lT[i+1]))), float((lD[i+1]-lD[i])/(lT[i+1]-lT[i]))) for i in range(len(T)-1)]


def fit_power_offset_corr(T, D, pgrid=None):
    """D = A T^p + C + E T^(-1/3)  (leading correction from n = 1 + O(v^(1/3)) near the saddle; DERIVED form)."""
    T, D = np.asarray(T, float), np.asarray(D, float)
    pgrid = np.linspace(0.2, 0.5, 3001) if pgrid is None else pgrid
    best = None
    for p in pgrid:
        M = np.vstack([T**p, np.ones_like(T), T**(-1/3)]).T
        coef, *_ = np.linalg.lstsq(M, D, rcond=None); chi = float(np.sum((M @ coef - D)**2))
        if best is None or chi < best[-1]: best = (p, *coef, chi)
    return dict(p=best[0], A=best[1], C=best[2], E=best[3], chi2=best[4])


def stage_uniform():
    out = {}
    Ts = np.unique(np.round(np.logspace(-1, 9, 41), 6))
    gamma, dr, d1 = 0.3, 3.0, 1.0
    Tc = dr * Y_STAR_CITED**1.5 / (2*gamma * d1**1.5)
    out['T_c_formula'] = Tc
    A_pred = Y_STAR_CITED * (2*gamma)**(-2/3) * dr**(-1/3)
    out['A_pred'] = A_pred
    for lev in [0.1, 0.3]:
        rows = []
        for T in [0.0] + list(Ts):
            D, tth, ok = uniform_delay(T, level=lev, late_start=T > 1e3)
            rows.append(dict(T_r=T, D=D, t_th=tth, pred_slow=(slow_pred(T) if T > 0 else None)))
        out['level_%g' % lev] = rows
        rr = [x for x in rows if x['T_r'] >= 10 * Tc]
        T = np.array([x['T_r'] for x in rr]); D = np.array([x['D'] for x in rr])
        f1 = fit_power_offset(T, D)[0]; f2 = fit_power_offset_corr(T, D)
        subs = {}
        for lo, hi in [(10*Tc, 1e5), (1e3, 1e7), (1e5, 1e9)]:
            m = (T >= lo) & (T <= hi)
            subs['%g-%g' % (lo, hi)] = dict(p_offset=fit_power_offset(T[m], D[m])[0]['p'], p_offset_corr=fit_power_offset_corr(T[m], D[m])['p'])
        Mf = np.vstack([T**(1/3), np.ones_like(T), T**(-1/3)]).T
        cf, *_ = np.linalg.lstsq(Mf, D, rcond=None)
        out['fit_level_%g' % lev] = dict(fit_offset=f1, fit_offset_corr=f2, subwindows=subs,
                                        fixed_third=dict(A=cf[0], C=cf[1], E=cf[2], A_over_A_pred=cf[0] / A_pred),
                                        D_over_pred_at_1e9=rows[-1]['D'] / rows[-1]['pred_slow'],
                                        local_slopes_raw=local_slopes(T, D))
        print("level", lev, "offset fit", f1, "\n   offset+corr fit", f2, "\n   subwindows", subs,
              "\n   fixed p=1/3: A/A_pred=%.5f" % (cf[0] / A_pred), " D/pred(1e9)=%.5f" % out['fit_level_%g' % lev]['D_over_pred_at_1e9'])
    save("uniform.json", out)
    return out


# ---------------------------------------------------------------- robustness: gamma, drive shape, inertia
def inertial_delay(v, eta, xstop=-30.0):
    """Normal form with inertia: x'' + eta x' = -(x^2 + v t). Start adiabatically on the stable branch at
    u = t v^{1/3}... far before threshold; return blow-up proxy time (x < xstop) after t = 0."""
    # time scale estimate: max(overdamped eta^{2/3} v^{-1/3}, inertial v^{-1/5}); start 40 of those before t = 0
    ts = max((eta**(2/3) if eta > 0 else 0) * v**(-1/3), v**(-1/5))
    t0 = -40 * ts; x0 = math.sqrt(-v * t0); xd0 = -v / (2 * x0)
    f = lambda t, Y: np.array([Y[1], -eta * Y[1] - (Y[0]**2 + v * t)])
    tc, _ = dopri(f, t0, [x0, xd0], 60 * ts, stop=lambda t, Y: Y[0] - xstop, rtol=1e-10, hmax=ts / 20)
    return tc


def stage_robust():
    out = {}
    Ts = np.logspace(1.5, 5, 15)
    # (a) damping gamma
    for g in [0.1, 0.3, 1.0, 3.0]:
        Tc = 3.0 * Y_STAR_CITED**1.5 / (2*g)
        T = np.array([t for t in np.logspace(1, 8, 22) if t >= 10 * Tc])
        D = np.array([uniform_delay(t, gamma=g, late_start=t > 1e3)[0] for t in T])
        fp = fit_power_offset(T, D)[0]
        out['gamma_%g' % g] = dict(T=T.tolist(), D=D.tolist(), fit=fp, A_pred=Y_STAR_CITED*(2*g)**(-2/3)*3**(-1/3), T_c=Tc)
        print("gamma", g, fp, "A_pred", out['gamma_%g' % g]['A_pred'])
    # (b) drive shape: smooth sin^2 ramp and Gaussian pulse envelope (sigma as the ramp scale)
    T = np.array([t for t in Ts if t >= 300])
    Ds = np.array([uniform_delay(t, shape='smooth')[0] for t in T])
    out['smooth'] = dict(T=T.tolist(), D=Ds.tolist(), fit=fit_power_offset(T, Ds)[0])
    sig = np.logspace(2, 4, 9)
    Dg = []; okg = []
    for s in sig:
        D, tth, ok = uniform_delay(1.0, shape='gauss', sigma_g=s); Dg.append(D); okg.append(ok)
    out['gauss_rpk2'] = dict(sigma=sig.tolist(), D=Dg, switched=okg,
                             fit=fit_power_offset(sig, np.array(Dg, float))[0] if all(okg) else None)
    # Gaussian pulse barely over threshold: r_pk = 1.02 -> near-tangent crossing
    Dt = []; okt = []
    for s in [10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0]:
        D, tth, ok = uniform_delay(1.0, shape='gauss', sigma_g=s, r_in=1.02); Dt.append(D); okt.append(ok)
    out['gauss_rpk1.02'] = dict(sigma=[10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0], D=Dt, switched=okt)
    print("smooth", out['smooth']['fit']); print("gauss", out['gauss_rpk2']['fit'], okg); print("near-tangent", Dt, okt)
    # (c) inertia: x'' + eta x' = -(x^2 + v t)
    vs = np.logspace(-10, 0, 21)
    for eta in [0.0, 0.1, 1.0, 10.0]:
        D = []
        for v in vs:
            D.append(inertial_delay(v, eta))
        D = np.array(D, float); T = 1 / vs
        out['inertia_eta_%g' % eta] = dict(v=vs.tolist(), D=D.tolist(), local_slope_vs_T=local_slopes(T, D))
        sl = [s for _, s in local_slopes(T, D)]
        print("eta", eta, "local dlnD/dlnT (fast->slow):", np.round(sl, 3).tolist())
    save("robust.json", out); return out


# ---------------------------------------------------------------- noise on the fast variable (scaled normal form)
def stage_noise(n_ens=4000, seed=7):
    """dy = -(y^2 + u) du + s dW in Airy-scaled units (a = 1):  s = sigma v^{-1/2}  (DERIVED scaling). Escape = y < -20."""
    rng = np.random.default_rng(seed); out = {}
    for s in [0.0, 0.03, 0.1, 0.3, 1.0, 2.0, 4.0]:
        du = 2e-3; u0 = -8.0
        y = np.full(n_ens, math.sqrt(-u0)); tesc = np.full(n_ens, np.nan); u = u0
        alive = np.ones(n_ens, bool)
        while u < 8.0 and alive.any():
            yy = y[alive]
            yy = yy - (yy*yy + u) * du + (s * math.sqrt(du) * rng.standard_normal(yy.size) if s > 0 else 0)
            y[alive] = yy; u += du
            hit = alive & (y < -20)
            tesc[hit] = u; alive &= ~hit
        out['s_%g' % s] = dict(mean=float(np.nanmean(tesc)), sd=float(np.nanstd(tesc)), frac_before_threshold=float(np.mean(tesc < 0)),
                               frac_escaped=float(np.mean(np.isfinite(tesc))))
        print("noise s=%.2f  mean escape u=%.3f sd=%.3f  frac(u<0)=%.3f" % (s, out['s_%g' % s]['mean'], out['s_%g' % s]['sd'], out['s_%g' % s]['frac_before_threshold']))
    # deterministic Riccati blow-up at y*; with y<-20 cutoff the offset is ~ +1/20
    out['note'] = "deterministic mean should be y* - 1/20 = 2.288 (escape cutoff y=-20 reached ~1/20 before blow-up; Euler du=2e-3 adds ~+0.008); physical D = (a^2 v)^(-1/3) * u_esc(sigma (a v)^(-1/2)...)"
    save("noise.json", out); return out


# ---------------------------------------------------------------- 2D field (PHY-71 Field, unchanged integrator)
def field_delay(T_r, gamma=0.3, T=1e-3, seed=1, R=8.0, r_out=-1.0, r_in=2.0, shape='linear', N=96, dx=0.5, dt=0.02,
                levels=(0.1, 0.3), t_pre=5.0):
    from phase_switch_tau_c import Field
    F = Field(N=N, dx=dx, gamma=gamma, T=T if gamma > 0 else 0.0, order='1st', seed=seed)
    rr = np.hypot(F.X, F.Y); disk = 0.5 * (1 - np.tanh((rr - R) / 0.5)); inner = rr < 0.8 * R
    n_bulk = 1 + np.sqrt(1 - r_out)
    psi = np.sqrt(n_bulk) * np.ones((N, N), complex)
    Lh = np.exp(-(1j + gamma) * 0.5 * F.K2 * dt / 2); g1 = 1j + gamma
    namp = np.sqrt(2 * gamma * F.T * dt) / dx
    afrac = (1 - r_out) / (r_in - r_out)
    if T_r <= 0: t_th = t_pre
    elif shape == 'linear': t_th = t_pre + afrac * T_r
    else: t_th = t_pre + 2 * T_r / math.pi * math.asin(math.sqrt(afrac))

    def sw(t):
        if T_r <= 0: return 1.0 if t >= t_pre else 0.0
        x = min(max((t - t_pre) / T_r, 0.0), 1.0)
        return x if shape == 'linear' else math.sin(0.5 * math.pi * x) ** 2
    ref = []; prev = None; res = {}; t = 0.0; it = 0
    t_max = t_pre + max(T_r, 0) + 400
    while t < t_max:
        n = np.abs(psi) ** 2; m = float(n[inner].mean())
        if t < t_pre: ref.append(m)
        else:
            nref = np.mean(ref)
            for L in levels:
                key = 'D_%g' % L
                if key not in res and m <= L * nref:
                    f = (L * nref - prev[1]) / (m - prev[1]); tc = prev[0] + f * (t - prev[0])
                    res[key] = tc - t_th
            if len(res) == len(levels): break
        prev = (t, m)
        par = r_out + disk * (r_in - r_out) * sw(t + dt / 2)
        psi = np.fft.ifft2(Lh * np.fft.fft2(psi))
        k1 = -g1 * F.mu(np.abs(psi) ** 2, par) * psi; p2 = psi + 0.5 * dt * k1
        k2 = -g1 * F.mu(np.abs(p2) ** 2, par) * p2; psi = psi + dt * k2
        if namp > 0: psi += namp * (F.rng.standard_normal(psi.shape) + 1j * F.rng.standard_normal(psi.shape)) / np.sqrt(2)
        psi = np.fft.ifft2(Lh * np.fft.fft2(psi))
        if not np.isfinite(psi).all(): raise FloatingPointError("blow-up")
        t += dt; it += 1
    res.update(T_r=T_r, gamma=gamma, T=T, seed=seed, shape=shape, t_th=t_th, R=R, N=N)
    return res


FIELD_SERIES = {
    'g0.3_T1e-3': dict(gamma=0.3, T=1e-3, seeds=[1, 2, 3, 4, 5], Ts=[0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192]),
    'g0.3_T0': dict(gamma=0.3, T=0.0, seeds=[1], Ts=[0, 4, 16, 64, 256, 1024, 4096, 8192]),
    'g0.3_T1e-2': dict(gamma=0.3, T=1e-2, seeds=[1, 2, 3], Ts=[16, 64, 256, 1024, 4096, 8192]),
    'g0.3_T1e-1': dict(gamma=0.3, T=1e-1, seeds=[1, 2, 3], Ts=[16, 64, 256, 1024, 4096, 8192]),
    'g0.1_T1e-3': dict(gamma=0.1, T=1e-3, seeds=[1, 2, 3], Ts=[64, 256, 1024, 4096, 8192]),
    'g1.0_T1e-3': dict(gamma=1.0, T=1e-3, seeds=[1, 2, 3], Ts=[16, 64, 256, 1024, 4096, 8192]),
    'g0.3_smooth': dict(gamma=0.3, T=1e-3, seeds=[1, 2, 3], Ts=[64, 256, 1024, 4096, 8192], shape='smooth'),
    # edge test: drive the whole periodic box (no ordered surround) and a bigger disk
    'g0.3_nodisk': dict(gamma=0.3, T=1e-3, seeds=[1, 2], Ts=[16, 64, 256, 1024, 4096, 8192], R=1e4),
    'g0.3_R16': dict(gamma=0.3, T=1e-3, seeds=[1, 2], Ts=[16, 64, 256, 1024, 4096, 8192], R=16.0, N=128),
    'g0.3_nodisk_T0': dict(gamma=0.3, T=0.0, seeds=[1], Ts=[64, 256, 1024, 4096, 8192], R=1e4),
    'g0.3_R16_T0': dict(gamma=0.3, T=0.0, seeds=[1], Ts=[64, 256, 1024, 4096, 8192], R=16.0, N=128),
    'g0.3_nodisk_T1e-4': dict(gamma=0.3, T=1e-4, seeds=[1, 2], Ts=[64, 256, 1024, 4096, 8192], R=1e4),
}


def stage_field(series):
    for name in series.split(","):
        S = FIELD_SERIES[name]; path = "field_%s.json" % name
        done = load(path) if os.path.exists(os.path.join(OUT, path)) else []
        keys = {(d['T_r'], d['seed']) for d in done}
        for T_r in S['Ts']:
            for sd in S['seeds']:
                if (T_r, sd) in keys: continue
                t0 = time.time()
                r = field_delay(T_r, gamma=S['gamma'], T=S['T'], seed=sd, shape=S.get('shape', 'linear'),
                                R=S.get('R', 8.0), N=S.get('N', 96))
                r['wall'] = time.time() - t0; done.append(r); save(path, done)
                print(name, "T_r=%g seed=%d D10=%s D30=%s (%.0fs)" % (T_r, sd, r.get('D_0.1'), r.get('D_0.3'), r['wall']), flush=True)


# ---------------------------------------------------------------- experiment translation
def stage_exp():
    out = {}
    ratio = 3.0
    for name, p in [('overdamped_saddle_node', 1/3), ('inertial_saddle_node', 1/5)]:
        k = ratio ** p
        e = dict(p=p, ratio=k)
        # case A: window value applies to the SHORT pulse; case B: to the LONG pulse
        e['dD_if_short_in_window_as'] = [(k - 1) * w for w in TAU_WIN_AS]
        e['dD_if_long_in_window_as'] = [(1 - 1 / k) * w for w in TAU_WIN_AS]
        lo = min(e['dD_if_long_in_window_as'][0], e['dD_if_short_in_window_as'][0]); hi = max(e['dD_if_short_in_window_as'][1], e['dD_if_long_in_window_as'][1])
        e['dD_span_as'] = [lo, hi]
        e['significance_at_0.2as'] = [lo / SIGMA_DIFF_AS, hi / SIGMA_DIFF_AS]
        e['sigma_needed_3sig_as'] = [lo / 3, hi / 3]; e['sigma_needed_5sig_as'] = [lo / 5, hi / 5]
        out[name] = e
    # larger lever arms (overdamped law)
    out['lever_arms'] = {str(q): dict(ratio=q ** (1/3), dD_short_in_window=[(q ** (1/3) - 1) * w for w in TAU_WIN_AS],
                                      sig_at_0p2as=[(q ** (1/3) - 1) * w / SIGMA_DIFF_AS for w in TAU_WIN_AS]) for q in [3, 5, 10]}
    # ramp-start (no threshold referencing) mapping: linear term fraction*kappa*(T2-T1)
    afrac = 2 / 3
    out['time_zero_ramp_start_linear_term_as'] = dict(fraction=afrac, kappa_1=afrac * (PULSE_AS[1] - PULSE_AS[0]))
    # FITTED scale implied if D(200 as) is in the window with PHY-71 gamma=0.3, dr=3 (shows regime self-consistency)
    g, dr = 0.3, 3.0
    pref = Y_STAR_CITED * (2*g)**(-2/3) * dr**(-1/3)
    fit = []
    for D in TAU_WIN_AS:
        tu = (D / (pref * PULSE_AS[0] ** (1/3))) ** 1.5         # hbar/mu in as (FITTED)
        mu_eV = HBAR_EVS / (tu * 1e-18)
        Tc_as = dr * Y_STAR_CITED**1.5 / (2*g) * tu
        fit.append(dict(D_as=D, hbar_over_mu_as=tu, mu_eV=mu_eV, T_c_as=Tc_as, T_r_over_T_c=PULSE_AS[0] / Tc_as))
    out['fitted_scale_if_window_at_200as'] = fit
    # (B) if the 0.35-0.9 as window is the STATIC (T_r=0) delay, evaluate the uniform curve at 200 and 600 as
    # (DERIVED from the uniform table + the window; the scale ħ/μ is then FITTED to D(0))
    U = load("uniform.json")
    Tm = np.array([r['T_r'] for r in U['level_0.1'] if r['T_r'] > 0])
    Dm = np.array([r['D'] for r in U['level_0.1'] if r['T_r'] > 0])
    D0 = float(U['level_0.1'][0]['D'])
    def D_at(Tq):
        return float(np.exp(np.interp(np.log(Tq), np.log(Tm), np.log(Dm))))
    sw = []
    for w in TAU_WIN_AS:
        tu = w / D0
        row = dict(window_as=w, D0_model=D0, hbar_over_mu_as=tu, mu_eV=HBAR_EVS/(tu*1e-18), T_c_as=U['T_c_formula']*tu)
        for p1, p2 in [(200, 600), (200, 1000)]:
            d1, d2 = D_at(p1/tu)*tu, D_at(p2/tu)*tu
            row['D_%das_as' % p1] = d1; row['D_%das_as' % p2] = d2
            row['ratio_%d_%d' % (p2, p1)] = d2/d1; row['dD_%d_minus_%d_as' % (p2, p1)] = d2-d1
        sw.append(row)
    out['static_window_vs_XUV'] = sw
    # actual-curve ratio in the slow-window (A) reading, for comparison with 3**(1/3)
    act = []
    for f in fit:
        tu = f['hbar_over_mu_as']
        d1, d2 = D_at(PULSE_AS[0]/tu)*tu, D_at(PULSE_AS[1]/tu)*tu
        act.append(dict(D_target_200as=f['D_as'], D_curve_200as=d1, D_curve_600as=d2, ratio=d2/d1, dD_as=d2-d1))
    out['slow_window_actual_curve'] = act
    save("exp.json", out); print(json.dumps(out, indent=1)); return out



# ---------------------------------------------------------------- report: field fits + results text
def field_summary(name, lev='0.1', Tmin=64, nboot=2000, seed=11):
    d = load("field_%s.json" % name); key = 'D_%s' % lev
    Ts = sorted({x['T_r'] for x in d})
    tab = []
    for T in Ts:
        v = np.array([x[key] for x in d if x['T_r'] == T and x.get(key) is not None], float)
        tab.append(dict(T_r=T, n=len(v), mean=float(v.mean()), sem=float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else None, vals=v.tolist()))
    sel = [r for r in tab if r['T_r'] >= Tmin]
    out = dict(table=tab)
    if len(sel) >= 3 and all(r['mean'] > 0 for r in sel):
        T = np.array([r['T_r'] for r in sel], float); D = np.array([r['mean'] for r in sel])
        out['fit_offset'] = fit_power_offset(T, D)[0]
        out['local_slopes'] = local_slopes(T, D)
        Mf = np.vstack([T**(1/3), np.ones_like(T)]).T; cf, *_ = np.linalg.lstsq(Mf, D, rcond=None)
        out['fixed_third'] = dict(A=cf[0], C=cf[1], rms_resid=float(np.sqrt(np.mean((Mf @ cf - D)**2))))
        # pure power law on the slow window (no offset) for comparison
        out['pure_power_p'] = float(np.polyfit(np.log(T), np.log(D), 1)[0])
        rng = np.random.default_rng(seed); ps = []; pp = []
        groups = [np.array(r['vals']) for r in sel]
        if all(len(g) > 1 for g in groups):
            for _ in range(nboot):
                Db = np.array([rng.choice(g, len(g)).mean() for g in groups])
                ps.append(fit_power_offset(T, Db, pgrid=np.linspace(0.05, 0.8, 301))[0]['p'])
                pp.append(np.polyfit(np.log(T), np.log(Db), 1)[0])
            out['p_boot'] = dict(mean=float(np.mean(ps)), sd=float(np.std(ps)), q16=float(np.quantile(ps, .16)), q84=float(np.quantile(ps, .84)))
            out['pure_power_boot'] = dict(mean=float(np.mean(pp)), sd=float(np.std(pp)))
    return out


PHY71_RAMP = [(0.0, 0.67), (2.0, 1.70), (8.0, 3.81)]   # REPO 2600518: 2nd-order, gamma=0.3, eps 1 -> -1, unlock50 from ramp start


def stage_report():
    L = []; P = L.append
    P("# ramp_time_law.py results (PHY-79, 2026-12-05, America/Chicago). Units hbar = m = mu = 1 (time unit hbar/mu).")
    P("# Delay D measured from the moment the drive crosses threshold r = 1 to the disk/uniform density crossing 10% (or 30%) of n_lock.")
    A = load("analytic.json")
    P("\n## analytic (DERIVED + CITED)")
    P("y* cited (Bergeot-Berglund-Zogheib arXiv:2512.10460) = %.15f ; derived here (Airy ODE) = %.15f ; rel diff %.1e" % (A['y_star_cited'], A['y_star_derived'], A['rel_diff']))
    P("law: " + A['law']); P("crossover: " + A['crossover'])
    U = load("uniform.json")
    P("\n## uniform first-order mode, gamma = 0.3, r: -1 -> 2 linear over T_r (deterministic, DERIVED)")
    P("T_c (formula) = %.3f ; A_pred = y* (2 gamma)^(-2/3) 3^(-1/3) = %.5f" % (U['T_c_formula'], U['A_pred']))
    P("%12s %12s %12s %12s %10s" % ("T_r", "D(10%)", "D(30%)", "slow pred", "D10/pred"))
    for r1, r3 in zip(U['level_0.1'], U['level_0.3']):
        pr = r1['pred_slow']
        P("%12.4g %12.5f %12.5f %12s %10s" % (r1['T_r'], r1['D'], r3['D'], "%.5f" % pr if pr else "-", "%.4f" % (r1['D'] / pr) if pr else "-"))
    for lev in ['0.1', '0.3']:
        F = U['fit_level_%s' % lev]
        P("level %s: fit D = A T^p + C (T >= 10 T_c): p = %.4f ; with T^(-1/3) correction: p = %.4f ; fixed p = 1/3: A/A_pred = %.5f ; D/pred at T = 1e9: %.5f" % (
            lev, F['fit_offset']['p'], F['fit_offset_corr']['p'], F['fixed_third']['A_over_A_pred'], F['D_over_pred_at_1e9']))
        P("   sub-window p (offset / offset+corr): " + "; ".join("%s: %.4f / %.4f" % (k, v['p_offset'], v['p_offset_corr']) for k, v in F['subwindows'].items()))
        P("   local dlnD/dlnT (raw, slow branch): " + ", ".join("%.3g:%.4f" % (t, s) for t, s in F['local_slopes_raw'][::4]))
    P("\n## PHY-71 'ramp dependence' re-read (REPO 2600518 numbers, 2nd-order switch, threshold at half the ramp)")
    for T, t50 in PHY71_RAMP:
        P("ramp %.0f: unlock50 from ramp start %.2f ; threshold at %.2f ; delay past threshold %.2f" % (T, t50, T / 2, t50 - T / 2))
    if os.path.exists(os.path.join(OUT, "robust.json")):
        R = load("robust.json")
        P("\n## robustness (uniform / normal forms, DERIVED)")
        for g in ['0.1', '0.3', '1', '3']:
            k = 'gamma_%s' % g
            if k in R: P("gamma %s: p = %.4f (offset fit) ; A = %.4f vs A_pred %.4f ; T_c = %.2f" % (g, R[k]['fit']['p'], R[k]['fit']['A'], R[k]['A_pred'], R[k]['T_c']))
        P("smooth sin^2 ramp: p = %.4f" % R['smooth']['fit']['p'])
        if R['gauss_rpk2']['fit']: P("Gaussian pulse envelope (r_pk = 2), delay vs sigma: p = %.4f ; all switched: %s" % (R['gauss_rpk2']['fit']['p'], all(R['gauss_rpk2']['switched'])))
        P("Gaussian pulse r_pk = 1.02 (near-tangent): sigma %s -> D %s switched %s" % (R['gauss_rpk1.02']['sigma'], ["%.2f" % x if x is not None else None for x in R['gauss_rpk1.02']['D']], R['gauss_rpk1.02']['switched']))
        for eta in ['0', '0.1', '1', '10']:
            k = 'inertia_eta_%s' % eta
            if k in R: P("inertia eta=%s: local dlnD/dlnT from slow (T=1e10) to fast (T=1), every 2nd interval: %s" % (eta, ", ".join("%.3f" % s for _, s in R[k]['local_slope_vs_T'][::2])))
    N = load("noise.json")
    P("\n## noise on the fast variable (Airy-scaled normal form, s = sigma (a v)^(-1/2) scaled; 4000 paths, DERIVED)")
    for k, v in N.items():
        if k.startswith('s_'): P("%s: mean escape u = %.3f +- %.3f (sd) ; fraction escaping before threshold %.3f" % (k, v['mean'], v['sd'], v['frac_before_threshold']))
    P(N['note'])
    P("\n## 2D field (PHY-71 Field, order='1st', R = 8 unless noted, level 10%)")
    for name in FIELD_SERIES:
        if not os.path.exists(os.path.join(OUT, "field_%s.json" % name)): continue
        S = field_summary(name)
        P("### " + name)
        P("   " + "; ".join("T=%g: %.3f%s (n=%d)" % (r['T_r'], r['mean'], (" +- %.3f" % r['sem']) if r['sem'] else "", r['n']) for r in S['table']))
        if 'fit_offset' in S:
            P("   slow window T >= 64: p(offset fit) = %.4f%s ; pure power p = %.4f%s ; fixed 1/3: A = %.4f C = %.3f rms %.3f" % (
                S['fit_offset']['p'], (" (boot %.4f +- %.4f)" % (S['p_boot']['mean'], S['p_boot']['sd'])) if 'p_boot' in S else "",
                S['pure_power_p'], (" (boot +- %.4f)" % S['pure_power_boot']['sd']) if 'pure_power_boot' in S else "",
                S['fixed_third']['A'], S['fixed_third']['C'], S['fixed_third']['rms_resid']))
            P("   local slopes: " + ", ".join("%.0f:%.3f" % (t, s) for t, s in S['local_slopes']))
        else:
            P("   (no power-law fit: delays non-positive or too few points -> noise-dominated / premature switching)")
    E = load("exp.json")
    P("\n## experiment translation (mapping ASSUMED; window and precision REPO)")
    for k in ['overdamped_saddle_node', 'inertial_saddle_node']:
        e = E[k]
        P("%s: ratio D(3T)/D(T) = %.4f ; dD if short pulse in window %.3f-%.3f as ; if long pulse in window %.3f-%.3f as ; span %.3f-%.3f as ; at sigma_diff = 0.2 as: %.2f-%.2f sigma ; sigma needed for 3 sigma: %.3f-%.3f as, 5 sigma: %.3f-%.3f as" % (
            k, e['ratio'], *e['dD_if_short_in_window_as'], *e['dD_if_long_in_window_as'], *e['dD_span_as'], *e['significance_at_0.2as'], *e['sigma_needed_3sig_as'], *e['sigma_needed_5sig_as']))
    for q, v in E['lever_arms'].items():
        P("lever arm x%s: ratio %.3f ; dD (short in window) %.3f-%.3f as ; at 0.2 as: %.2f-%.2f sigma" % (q, v['ratio'], *v['dD_short_in_window'], *v['sig_at_0p2as']))
    P("time zero = ramp start instead of threshold: extra linear term (2/3) kappa (600-200) as = %.0f kappa as" % E['time_zero_ramp_start_linear_term_as']['kappa_1'])
    for f in E['fitted_scale_if_window_at_200as']:
        P("FITTED (slow-window reading): D(200 as) = %.2f as -> hbar/mu = %.4f as (mu = %.3g eV), T_c = %.3f as, T_r/T_c = %.0f (slow regime)" % (f['D_as'], f['hbar_over_mu_as'], f['mu_eV'], f['T_c_as'], f['T_r_over_T_c']))
    for a in E.get('slow_window_actual_curve', []):
        P("  actual uniform curve at that scale: D(200)=%.4f as, D(600)=%.4f as, ratio=%.4f, dD=%.4f as" % (a['D_curve_200as'], a['D_curve_600as'], a['ratio'], a['dD_as']))
    for r in E.get('static_window_vs_XUV', []):
        P("FITTED (static-window reading): D(0)=%.2f as -> hbar/mu=%.3f as (mu=%.3g eV), T_c=%.2f as; D(200)=%.2f as, D(600)=%.2f as, ratio=%.3f, dD=%.2f as; D(1000)=%.2f as" % (
            r['window_as'], r['hbar_over_mu_as'], r['mu_eV'], r['T_c_as'], r['D_200as_as'], r['D_600as_as'], r['ratio_600_200'], r['dD_600_minus_200_as'], r['D_1000as_as']))
    txt = "\n".join(L) + "\n"
    open(os.path.join(HERE, "ramp_time_law_results.txt"), "w").write(txt); print(txt)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("stage"); ap.add_argument("--series", default="g0.3_T1e-3")
    a = ap.parse_args()
    dict(analytic=stage_analytic, uniform=stage_uniform, robust=stage_robust, noise=stage_noise, exp=stage_exp, report=stage_report).get(
        a.stage, lambda: stage_field(a.series))()
