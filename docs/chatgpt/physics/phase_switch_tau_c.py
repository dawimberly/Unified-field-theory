#!/usr/bin/env python3
"""PHY-71 (2026-12-04): Dan's lock/release as a LOCAL PHASE SWITCH of one medium.

Model (ASSUMED): stochastic damped Gross-Pitaevskii / time-dependent Ginzburg-Landau field psi in 2D,
    d psi/dt = -(i + gamma) [ -1/2 lap psi + mu_loc(|psi|^2; r(x,t)) psi ] + noise,
    <noise noise*> = 2 gamma T delta(x-x') delta(t-t')   (classical-field fluctuation-dissipation form, ASSUMED)
units hbar = m = 1, bulk mu = m c_s^2 = 1  =>  c_s = 1, xi := hbar/(m c_s) = 1, time unit xi/c_s = hbar/mu.
  order='2nd' : mu_loc = |psi|^2 - eps        (continuous transition at eps = 0; eps = 1 outside the disk)
  order='1st' : mu_loc = r - 2|psi|^2 + |psi|^4 (f = r n - n^2 + n^3/3; bistable 0 < r < 1, coexistence r = 3/4;
                 r = -1 outside the disk so the bulk is ordered with n = 1 + sqrt(2))
'Locked' = ordered (superfluid) phase inside a disk of radius R; 'released' = disordered phase, which in the
2D particle-vortex dual is the vortex-condensed phase (vortex density counted directly).  Unlock: drive the
disk across the transition; lock: drive it back.  Times measured in xi/c_s from the disk-mean density.
Stages: uniform (ODE vs closed form), quench (2D scan), hyst (1st-order sweep + spinodal scaling).
NumPy only.  Checkpoints in $PHASE_OUT (default /tmp/phase).  Fixed seeds.  Nothing tuned to tau_c.
"""
import numpy as np, json, os, sys, time, argparse
OUT = os.environ.get("PHASE_OUT", "/tmp/phase")


def save(name, obj):
    os.makedirs(OUT, exist_ok=True); p = os.path.join(OUT, name)
    with open(p + ".tmp", "w") as f: json.dump(obj, f, default=float, indent=1)
    os.replace(p + ".tmp", p)


# ---------------- uniform mode: closed forms (DERIVED) ----------------
def t_unlock_2nd(gamma, eps_d, frac=0.5):
    """n' = -2 gamma n (n + eps_d), n(0) = 1: time to reach n = frac."""
    e = eps_d
    return np.log((frac + e) / (frac * (1 + e))) / (2 * gamma * e)


def t_lock_2nd(gamma, n0, frac=0.5):
    """n' = 2 gamma n (1 - n) from seed n0 (logistic): time to reach n = frac."""
    return (np.log(frac / (1 - frac)) - np.log(n0 / (1 - n0))) / (2 * gamma)


def stage_uniform():
    res = []
    for gamma in [0.1, 0.3, 1.0]:
        for eps_d in [0.25, 1.0, 4.0]:
            # integrate the ODEs to check the closed forms
            dt = 1e-4; n = 1.0; t = 0.0
            while n > 0.5: n += -2 * gamma * n * (n + eps_d) * dt; t += dt
            tu = t
            n = 1e-3; t = 0.0
            while n < 0.5: n += 2 * gamma * n * (1 - n) * dt; t += dt
            tl = t
            res.append(dict(gamma=gamma, eps_d=eps_d, t_unlock_ode=tu, t_unlock_formula=t_unlock_2nd(gamma, eps_d),
                            t_lock_ode=tl, t_lock_formula=t_lock_2nd(gamma, 1e-3),
                            asym=tl / tu))
    save("uniform.json", res)
    for r in res:
        print("gamma=%.2f eps_d=%.2f  unlock %.4f (formula %.4f)  lock(n0=1e-3) %.4f (formula %.4f)  lock/unlock %.2f" % (
            r['gamma'], r['eps_d'], r['t_unlock_ode'], r['t_unlock_formula'], r['t_lock_ode'], r['t_lock_formula'], r['asym']))
    return res


# ---------------- 2D field ----------------
class Field:
    def __init__(s, N=96, dx=0.5, gamma=0.3, T=1e-3, order='2nd', seed=1):
        s.N, s.dx, s.gamma, s.T, s.order = N, dx, gamma, T, order
        k = 2 * np.pi * np.fft.fftfreq(N, d=dx)
        s.K2 = k[:, None] ** 2 + k[None, :] ** 2
        x = (np.arange(N) - N / 2) * dx
        s.X, s.Y = np.meshgrid(x, x, indexing='ij')
        s.rng = np.random.default_rng(seed)

    def mu(s, n, par):
        if s.order == '2nd': return n - par
        return par - 2 * n + n * n

    def run(s, R, drive_in, drive_out, t_unlock_on, t_lock_on, t_end, dt=0.02, ramp=0.0, sample=0.2, drive_back=None):
        """drive parameter (eps for 2nd order, r for 1st) = drive_out outside; inside the disk it is drive_out,
        switched (linear ramp of length `ramp`) to drive_in at t_unlock_on and back at t_lock_on."""
        rr = np.hypot(s.X, s.Y)
        disk = 0.5 * (1 - np.tanh((rr - R) / 0.5))       # smooth disk edge, width ~ xi/2 (ASSUMED)
        inner = rr < 0.8 * R
        n_bulk = 1.0 if s.order == '2nd' else 1 + np.sqrt(1 - drive_out)
        psi = np.sqrt(n_bulk) * np.ones((s.N, s.N), complex)
        Lh = np.exp(-(1j + s.gamma) * 0.5 * s.K2 * dt / 2)
        g1 = 1j + s.gamma
        namp = np.sqrt(2 * s.gamma * s.T * dt) / s.dx
        steps = int(round(t_end / dt)); every = max(1, int(round(sample / dt)))
        ts, ns, vs = [], [], []

        def drive(t):
            def sw(t0):
                if ramp <= 0: return 1.0 if t >= t0 else 0.0
                return float(np.clip((t - t0) / ramp, 0, 1))
            db = drive_out if drive_back is None else drive_back
            return drive_out + disk * ((drive_in - drive_out) * sw(t_unlock_on) + (db - drive_in) * sw(t_lock_on))

        for it in range(steps + 1):
            t = it * dt
            if it % every == 0:
                n = np.abs(psi) ** 2
                ts.append(t); ns.append(float(n[inner].mean() / n_bulk)); vs.append(s.vortices(psi, inner))
            if it == steps: break
            par = drive(t + dt / 2)
            psi = np.fft.ifft2(Lh * np.fft.fft2(psi))
            k1 = -g1 * s.mu(np.abs(psi) ** 2, par) * psi
            p2 = psi + 0.5 * dt * k1
            k2 = -g1 * s.mu(np.abs(p2) ** 2, par) * p2
            psi = psi + dt * k2
            if namp > 0:
                psi += namp * (s.rng.standard_normal(psi.shape) + 1j * s.rng.standard_normal(psi.shape)) / np.sqrt(2)
            psi = np.fft.ifft2(Lh * np.fft.fft2(psi))
            if not np.isfinite(psi).all(): raise FloatingPointError("blow-up")
        return np.array(ts), np.array(ns), np.array(vs), n_bulk

    @staticmethod
    def vortices(psi, mask):
        ph = np.angle(psi)
        def w(a): return (a + np.pi) % (2 * np.pi) - np.pi
        d1 = w(np.roll(ph, -1, 0) - ph); d2 = w(np.roll(np.roll(ph, -1, 0), -1, 1) - np.roll(ph, -1, 0))
        d3 = w(np.roll(ph, -1, 1) - np.roll(np.roll(ph, -1, 0), -1, 1)); d4 = w(ph - np.roll(ph, -1, 1))
        wind = np.rint((d1 + d2 + d3 + d4) / (2 * np.pi))
        return int(np.abs(wind[mask]).sum())


def crossing(ts, ns, t0, level, down):
    sel = ts >= t0
    t, n = ts[sel], ns[sel]
    hit = np.where(n <= level)[0] if down else np.where(n >= level)[0]
    if len(hit) == 0: return None
    i = hit[0]
    if i == 0: return float(t[0] - t0)
    # linear interpolation
    f = (level - n[i - 1]) / (n[i] - n[i - 1])
    return float(t[i - 1] + f * (t[i] - t[i - 1]) - t0)


def one(order, gamma, drive_in, R, ramp=0.0, T=1e-3, t_hold=30.0, t_after=120.0, N=96, dx=0.5, seed=1, drive_back=None):
    drive_out = 1.0 if order == '2nd' else -1.0
    F = Field(N=N, dx=dx, gamma=gamma, T=T if gamma > 0 else 0.0, order=order, seed=seed)
    tu0 = 5.0; tl0 = tu0 + t_hold
    ts, ns, vs, nb = F.run(R, drive_in, drive_out, tu0, tl0, tl0 + t_after, ramp=ramp, drive_back=drive_back)
    n_lock_ref = ns[ts < tu0].mean()
    n_min = ns[(ts >= tu0) & (ts < tl0)].min()
    out = dict(order=order, gamma=gamma, drive_in=drive_in, R=R, ramp=ramp, T=T, seed=seed, drive_back=drive_back,
               t_unlock50=crossing(ts, ns, tu0, 0.5 * n_lock_ref, True),
               t_unlock10=crossing(ts, ns, tu0, 0.1 * n_lock_ref, True),
               n_min_released=float(n_min),
               t_lock50=crossing(ts, ns, tl0, 0.5 * n_lock_ref, False),
               t_lock90=crossing(ts, ns, tl0, 0.9 * n_lock_ref, False),
               vort_released_mean=float(np.mean(vs[(ts > tl0 - 10) & (ts < tl0)])),
               vort_end=int(vs[-1]), n_end=float(ns[-1]),
               series=dict(t=ts[::5].tolist(), n=ns[::5].tolist(), v=vs[::5].tolist()))
    return out


def stage_quench(tag, grid):
    path = os.path.join(OUT, "quench_%s.json" % tag)
    done = json.load(open(path)) if os.path.exists(path) else []
    keys = {json.dumps([d['order'], d['gamma'], d['drive_in'], d['R'], d['ramp'], d['T'], d['seed'], d.get('drive_back')]) for d in done}
    for g in grid:
        kk = json.dumps([g['order'], g['gamma'], g['drive_in'], g['R'], g.get('ramp', 0.0), g.get('T', 1e-3), g.get('seed', 1), g.get('drive_back')])
        if kk in keys: continue
        t0 = time.time(); r = one(**g); r['wall'] = time.time() - t0
        done.append(r); save("quench_%s.json" % tag, done)
        print("%s g=%.2f drive=%.2f R=%g ramp=%g T=%g: unlock50=%s lock50=%s lock90=%s nmin=%.3f vrel=%.1f vend=%d (%.0fs)" % (
            r['order'], r['gamma'], r['drive_in'], r['R'], r['ramp'], r['T'], fmt(r['t_unlock50']), fmt(r['t_lock50']),
            fmt(r['t_lock90']), r['n_min_released'], r['vort_released_mean'], r['vort_end'], r['wall']), flush=True)
    return done


def fmt(x): return "None" if x is None else "%.2f" % x


GRIDS = {
    # second-order (continuous) switch: drive strength, damping, size, ramp, noise
    'A': [dict(order='2nd', gamma=g, drive_in=-e, R=8.0) for g in [0.1, 0.3, 1.0] for e in [0.25, 1.0, 4.0]],
    'B': [dict(order='2nd', gamma=0.3, drive_in=-1.0, R=R) for R in [4.0, 12.0]] +
         [dict(order='2nd', gamma=0.3, drive_in=-1.0, R=8.0, ramp=rp) for rp in [2.0, 8.0]] +
         [dict(order='2nd', gamma=0.3, drive_in=-1.0, R=8.0, T=T) for T in [1e-5, 1e-2]],
    # conservative GP (gamma = 0): no local relaxation channel
    'C': [dict(order='2nd', gamma=0.0, drive_in=-1.0, R=R, t_after=60.0) for R in [4.0, 8.0, 12.0]],
    # first-order (barrier) switch: unlock past the ordered spinodal r=1; relock into the bistable window
    'D': [dict(order='1st', gamma=0.3, drive_in=ri, R=8.0) for ri in [1.25, 2.0, 4.0]] +
         [dict(order='1st', gamma=0.3, drive_in=2.0, R=R) for R in [4.0, 12.0]],
    # first-order memory test: relock only part-way, into the bistable window 0 < r < 1 (coexistence r = 3/4)
    'E': [dict(order='1st', gamma=0.3, drive_in=2.0, R=8.0, drive_back=rb) for rb in [0.0, 0.5, 0.7, 0.8, 0.9]],
    # seed spread at the reference point
    'F': [dict(order='2nd', gamma=0.3, drive_in=-1.0, R=8.0, seed=sd) for sd in [2, 3]] +
         [dict(order='1st', gamma=0.3, drive_in=2.0, R=8.0, seed=sd) for sd in [2, 3]],
}


# ---------------- first-order hysteresis (uniform mean field, DERIVED) ----------------
def stage_hyst():
    """Uniform first-order mode: n' = -2 gamma n mu(n; r).  (a) quasi-static sweep up/down -> loop; (b) switching
    time just past the ordered spinodal r = 1 + delta scales as delta^(-1/2) (saddle-node bottleneck; leading order pi/(4 gamma sqrt(delta)) from the start at n*=1)."""
    gamma = 0.3; dt = 2e-3; out = {}
    def mu(n, r): return r - 2 * n + n * n
    for rate in [1e-3, 1e-2]:
        n = 1 + np.sqrt(2.0); r = -1.0; up_sw = None
        while r < 3.0:
            n = max(n - 2 * gamma * n * mu(n, r) * dt, 0) + 1e-9 * dt   # tiny floor = noise seed (ASSUMED)
            r += rate * dt
            if up_sw is None and n < 0.3: up_sw = r
        dn_sw = None
        while r > -1.0:
            n = max(n - 2 * gamma * n * mu(n, r) * dt, 0) + 1e-9 * dt
            r -= rate * dt
            if dn_sw is None and n > 0.3: dn_sw = r
        out['sweep_rate_%g' % rate] = dict(r_switch_up=up_sw, r_switch_down=dn_sw, width=up_sw - dn_sw)
    sc = []
    for delta in [0.01, 0.03, 0.1, 0.3, 1.0]:
        n = 1.0 + 1e-6; r = 1.0 + delta; t = 0.0  # start at the spinodal state n* = 1
        while n > 0.1: n -= 2 * gamma * n * mu(n, r) * dt; t += dt
        sc.append(dict(delta=delta, t_switch=t, pred_half_bottleneck=np.pi / (4 * gamma * np.sqrt(delta))))
    lg = np.polyfit(np.log([d['delta'] for d in sc[:3]]), np.log([d['t_switch'] for d in sc[:3]]), 1)
    out['spinodal_scaling'] = sc; out['exponent_fit_small_delta'] = lg[0]
    save("hyst.json", out); print(json.dumps(out, indent=1, default=float))
    return out


# ---------------- physical-scale map (inputs CITED, fetched 2026-12-04) ----------------
CODATA = dict(hbar_eVs=6.582119569e-16, c=299792458.0, a0=5.29177210544e-11, alpha=7.2973525643e-3,
              mec2_eV=0.51099895069e6, Ry_eV=13.605693122990, lambda_C=2.42631023538e-12)
# electron binding energies (eV), X-ray Data Booklet Table 1-1 (xdb.lbl.gov), fetched 2026-12-04
K_EDGE = {'H 1s': 13.6, 'C 1s': 284.2, 'N 1s': 409.9, 'O 1s': 543.1, 'F 1s': 696.7, 'Ne 1s': 870.2,
          'Na 1s': 1070.8, 'Mg 1s': 1303.0, 'Al 1s': 1559.6, 'Si 1s': 1839.0}
TAU_WIN = (0.35e-18, 0.90e-18)   # REPO motivating range (T5 H2 bound; fork A visibility ceiling)


def stage_scales():
    C = CODATA; h = C['hbar_eVs']; c = C['c']
    E = [h / t for t in TAU_WIN]; L = [c * t for t in TAU_WIN]
    rows = {'E_window_eV(hbar/tau)': [E[1], E[0]], 'L_window_m(c tau)': L, 'L_window_in_a0': [l / C['a0'] for l in L]}
    cand = {'Compton time hbar/(m c^2)': h / C['mec2_eV'], 'a0/c': C['a0'] / c, '2 a0/c': 2 * C['a0'] / c,
            'hbar/Ry (H 1s)': h / C['Ry_eV'], 'lambda_C/c (non-reduced)': C['lambda_C'] / c}
    for k, v in K_EDGE.items(): cand['hbar/E_K(%s)' % k] = h / v
    out = {}
    for k, v in cand.items():
        lo, hi = TAU_WIN
        where = 'IN' if lo <= v <= hi else ('below x%.3g' % (lo / v) if v < lo else 'above x%.3g' % (v / hi))
        out[k] = dict(tau_s=v, tau_as=v * 1e18, verdict=where)
    # what a TDGL switch needs: tau = C_switch * hbar/(gamma mu)  => gamma mu = C_switch hbar / tau
    rows['candidates'] = out
    save("scales.json", rows)
    print(json.dumps(rows, indent=1, default=float))
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("stage"); ap.add_argument("--grid", default="A")
    a = ap.parse_args()
    if a.stage == "uniform": stage_uniform()
    elif a.stage == "hyst": stage_hyst()
    elif a.stage == "scales": stage_scales()
    elif a.stage == "quench":
        for gname in a.grid.split(","): stage_quench(gname, GRIDS[gname])
    elif a.stage == "timing":
        t0 = time.time(); r = one('2nd', 0.3, -1.0, 8.0, t_hold=5, t_after=5); print("wall", time.time() - t0, fmt(r['t_unlock50']))
