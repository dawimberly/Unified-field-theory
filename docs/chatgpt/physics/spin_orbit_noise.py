#!/usr/bin/env python3
"""PHY-87 Sec. 8.2 thermal-noise variant of spin_orbit_inertia.py (rotor-only Langevin noise; env KTF = kT/barrier). Original docstring: PHY-87 lean inertia test: underdamped (second-order) knot dynamics under the rotating-DMI-frame drive (grid A, kappa=0.5, M=1).
Lab-frame dynamics (DERIVED from E_alpha[n] = E0[R_alpha n]): n_tt = -P grad E_alpha - ETA n_t (mass density 1, plain gradient, as PHY-83
underdamped); semi-implicit Euler, dt = 0.02.  Lag := phase c of R_alpha n (knot phase in the DMI frame), unwrapped.
ETA = 0.2 (ASSUMED): collective rotor has I0 = int|e3 x n0|^2 = 71.2, torque stiffness ~ F_c/NORM = 25.9 -> omega0 ~ 0.6, so ETA = omega0/3
gives Q ~ 3: clearly underdamped (Stewart-McCumber hysteresis expected if present) but not ringing indefinitely. One value, not scanned.
Drive scale (a priori, ASSUMED): Omega ramps 0 -> 1.5 Om_ud -> 0 over T, Om_ud = (F_c/NORM)/(ETA I0) = rigid-friction estimate of the
inertial depinning rate (DERIVED estimate, true value unknown). Rates T = 50, 100, 200, 400.
Release = first time lag >= 180 deg on up-ramp; recapture = Omega at the last odd-multiple-of-180 crossing of the lag (as spin_orbit_drive_report.py).
usage: spin_orbit_inertia.py run <T> | report"""
import sys, os, math, json, time, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spin_orbit_locking as S
H = S.H; OUT = S.OUT
ETA = 0.2; DT = 0.02; FC = 0.0820; KAPPA = 0.5


def rotz(n, a):
    c, s = math.cos(a), math.sin(a); m = n.copy(); m[0] = c * n[0] - s * n[1]; m[1] = s * n[0] + c * n[1]; return m


def run(T, seed=0):
    KTF = float(os.environ.get("KTF", "0"))     # kT as a fraction of the grid-A rigid barrier 0.18386 (ASSUMED); 0 = noise-free
    rng = np.random.default_rng(1000 + seed)
    lat = S.lattice("A"); mod = S.Model(lat, KAPPA)
    n = np.load(os.path.join(OUT, "base_A_k0.5.npy")); c0 = mod.c(n); S0 = abs(mod.S(n))
    E0 = S.NORM * mod.eg(n)[0]
    v0 = np.zeros_like(n); v0[0] = -n[1]; v0[1] = n[0]; v0[:, lat.mask] = 0
    I0 = lat.h ** 3 * (v0 * v0).sum(); Om_ud = (FC / S.NORM) / (ETA * I0)
    if seed:   # tiny independent perturbation (ASSUMED amplitude 1e-4, fixed seed) of the initial field
        n = H.normalize(n + float(os.environ.get("AMP", "1e-4")) * np.random.default_rng(seed).normal(size=n.shape), lat)
    vel = np.zeros_like(n); al = 0.0; hist = []; Qs = []; cprev = c0; cun = 0.0; t0 = time.time()
    steps = int(round(T / DT)); name = f"inertia_A_k0.5_T{T:g}.json" if not seed else (f"inertia_A_k0.5_T{T:g}_s{seed}.json" if not KTF else f"noise_A_k0.5_kT{KTF}_T{T:g}_s{seed}.json")
    for s in range(steps + 1):
        t = s * DT; Om = 1.5 * Om_ud * (2 * t / T if t < T / 2 else 2 * (T - t) / T)
        m = rotz(n, al)
        E, parts, g0 = mod.eg(m)
        g = rotz(g0, -al)
        gt = H.tang(g, n); gt[:, lat.mask] = 0
        vel = vel + DT * (-gt - ETA * vel)
        if KTF > 0:   # Langevin kick on the collective rotor only (FDT, mass I0, friction ETA): d(omega) = sqrt(2 ETA kT dt / I0) xi
            rot = np.zeros_like(n); rot[0] = -n[1]; rot[1] = n[0]
            vel = vel + math.sqrt(2 * ETA * (KTF * 0.18386 / S.NORM) * DT / I0) * rng.normal() * rot
        vel = H.tang(vel, n); vel[:, lat.mask] = 0
        n = H.normalize(n + DT * vel, lat); vel = H.tang(vel, n)
        al += DT * Om
        if s % 10 == 0:
            mm = rotz(n, al); cn = mod.c(mm); cun += S.wrap(cn - cprev); cprev = cn
            hist.append([t, Om / Om_ud, math.degrees(cun), S.NORM * E - E0, float(abs(mod.S(mm)) / S0)])
        if s % 2500 == 0 or s == steps:
            Qs.append([t, H.hopf_charge(n, lat.h)])
            json.dump(dict(T=T, eta=ETA, Om_ud=Om_ud, I0=I0, hist=hist, Q=Qs, done=(s == steps)), open(os.path.join(OUT, name), "w"))
            print(f"t={t:.1f} Om/Omud={Om/Om_ud:.3f} lag={math.degrees(cun):.1f} dE={S.NORM*E-E0:.4f} Q={Qs[-1][1]:.5f} ({time.time()-t0:.0f}s)", flush=True)


def report():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    L = ["PHY-87 inertia test (underdamped rotating-DMI drive), grid A, kappa=0.5, ETA=0.2 ASSUMED -- PRELIMINARY"]
    rows = []; fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for f in sorted(glob.glob(os.path.join(OUT, "inertia_A_k0.5_T*.json")), key=lambda x: json.load(open(x))["T"]):
        o = json.load(open(f)); h = np.array(o["hist"]); T = o["T"]
        if not o["done"]:
            L.append(f"T={T:g}: PARTIAL, excluded"); continue
        t, Om, lag = h[:, 0], h[:, 1], h[:, 2]; up = t <= T / 2
        i = np.where(lag >= 180)[0]; k = np.floor((lag + 180) / 360); ch = np.where(np.diff(k) != 0)[0]
        r = dict(T=T, rate=3.0 / T, Qmin=min(q for _, q in o["Q"]), Qmax=max(q for _, q in o["Q"]), maxlag=lag.max(), nslip=int(k[-1]), maxE=h[:, 3].max())
        if len(i) and len(ch):
            r.update(rel=Om[i[0]], rel_up=bool(up[i[0]]), rec=Om[ch[-1] + 1], rec_down=bool(not up[ch[-1] + 1]))
            r["gap"] = r["rel"] - r["rec"]
        rows.append(r)
        ax[0].plot(Om[up], lag[up], label=f"T={T:g} up"); ax[0].plot(Om[~up], lag[~up], "--", label=f"T={T:g} down")
        L.append(f"T={T:g} r={r['rate']:.4f}: " + (f"release={r['rel']:.3f} (up={r['rel_up']}) recapture={r['rec']:.3f} (down={r['rec_down']}) gap={r['gap']:.3f} " if 'gap' in r else "no release ")
                 + f"slips={r['nslip']} maxlag={r['maxlag']:.0f} maxdE={r['maxE']:.3f} Q {r['Qmin']:.5f}..{r['Qmax']:.5f}")
    g = [r for r in rows if "gap" in r and r["rel_up"] and r["rec_down"]]
    if len(g) >= 3:
        x = np.array([r["rate"] for r in g]); y = np.array([r["gap"] for r in g])
        p, cv = np.polyfit(x, y, 1, cov=True); e = math.sqrt(cv[0, 0]) if cv.shape[0] > 1 else float("nan")
        g0e = math.sqrt(cv[1, 1])
        L.append(f"FITTED linear extrapolation gap(r->0) over {len(g)} clean rates (up-release & down-recapture): {p[1]:.3f} +- {g0e:.3f} Om_ud units "
                 f"(slope {p[0]:.2f}); gap values {np.round(y,3).tolist()}")
        ax[1].errorbar(x, y, fmt="o"); xr = np.linspace(0, x.max(), 20); ax[1].plot(xr, np.polyval(p, xr), "-")
    else:
        L.append(f"only {len(g)} clean up/down pairs: no extrapolation (inconclusive)")
    ax[0].set_xlabel("Omega / Om_ud"); ax[0].set_ylabel("lag (deg)"); ax[0].legend(fontsize=6); ax[0].set_title("underdamped drive ramps (preliminary)")
    ax[1].set_xlabel("rate (Om_ud per time)"); ax[1].set_ylabel("release - recapture"); ax[1].axhline(0, c="k", lw=.5)
    fig.tight_layout(); fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "spin_orbit_inertia.png"), dpi=110)
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "spin_orbit_inertia_results.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    run(float(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 0) if sys.argv[1] == "run" else report()
