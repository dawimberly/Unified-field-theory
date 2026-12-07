#!/usr/bin/env python3
"""PHY-110 report: ringdown fits vs DERIVED eta_eff, drive release/recapture, energy flow."""
import json, glob, os, math, numpy as np
import medium_damping as M
D = os.path.dirname(os.path.abspath(__file__)); L = []
def P(s): print(s); L.append(s)
P("PHY-110 medium damping (PRELIMINARY). Coupling L_int = +G rho phi_t, rho = kappa m.curl m (DMI density in the DMI frame), phi massless, CS = 0.25; grid A for n (no damping on n), phi on 101^3 (h=0.2, box ±10) with sponge r>8.")
P("DERIVED: eta_eff(omega) = G^2 omega^2 A(omega/CS) / (16 pi^2 CS^3 I), I = 2<u,M u> h^3 = rotor inertia (unnormalised).")
cache = {}
def coef(w):
    if w not in cache: cache[w] = M.eta_pred(0.25, omega=w, ndir=200)["coef"] * w * w
    return cache[w]
for w in (0.1, 0.2, 0.3, 0.36, 0.45, 0.5, 0.72):
    P(f"  eta_eff/G^2 at omega={w}: {coef(w):.3e}")
for f in sorted(glob.glob("/workspace/uft-work/runs/med/ring_*.json")):
    o = json.load(open(f)); h = np.array(o["hist"]); t, lag = h[:, 0], np.radians(h[:, 2])
    y = lag - lag[len(lag) // 3:].mean(); zc = np.where(np.diff(np.sign(y)) != 0)[0]
    tz = t[zc] - y[zc] * (t[zc + 1] - t[zc]) / (y[zc + 1] - y[zc]); om = math.pi / np.median(np.diff(tz)) if len(tz) > 2 else float("nan")
    pk_t, pk_a = [], []
    for a, b in zip(zc[:-1], zc[1:]):
        j = a + 1 + int(np.argmax(abs(y[a + 1:b + 1]))); pk_t.append(t[j]); pk_a.append(abs(y[j]))
    gam = -np.polyfit(pk_t, np.log(pk_a), 1)[0] if len(pk_a) >= 3 else float("nan")
    G = o["G"]; cs = o["CS"]; pred = G * G * M.eta_pred(cs, omega=0.36, ndir=200)["coef"] * 0.36 ** 2; predw = G * G * M.eta_pred(cs, omega=float(om), ndir=200)["coef"] * om * om if om == om else float("nan")
    Etot = h[:, 3] + h[:, 4] + h[:, 6]
    from scipy.optimize import curve_fit
    try:
        f_ = lambda tt, A, g, w, p, c: A * np.exp(-g * tt) * np.cos(w * tt + p) + c
        pp, _ = curve_fit(f_, t, lag, p0=[abs(lag).max(), 0.01, 0.36, -1.57, 0.0], maxfev=20000); gls = pp[1]; wls = abs(pp[2])
    except Exception: gls = wls = float("nan")
    P(f"\n  [least-squares damped-cosine fit on full lag(t): omega={wls:.4f}, FITTED eta_eff = 2 gamma = {2*gls:.4f}]")
    P(f"\nring G={G} CS={cs}: done={o['done']} t_end={t[-1]:.0f}; omega_fit={om:.4f}; peaks {len(pk_a)} amps {[round(math.degrees(a),2) for a in pk_a]} deg; "
      f"FITTED eta_eff = 2 gamma = {2*gam:.4f}; DERIVED eta_eff at 0.36: {pred:.4f}, at omega_fit: {predw:.4f}; energy Hn+Ephi+Dphi drift {Etot[-1]-Etot[0]:+.2e}; phi absorbed {h[-1,6]:.2e}, Ephi(end) {h[-1,4]:.2e}")
for f in sorted(glob.glob("/workspace/uft-work/runs/med/drv*.json")):
    o = json.load(open(f)); h = np.array(o["hist"]); t, Om, lag = h[:, 0], h[:, 1], h[:, 2]; T = o["T"]
    rel = np.where(np.abs(lag) >= 180)[0]; up = t <= T / 2
    s = f"\ndrive G={o['G']} T={T} OMAX={o['par']} done={o['done']} t_end={t[-1]:.0f}: max|lag|={np.abs(lag).max():.1f} deg"
    if len(rel):
        i = rel[0]; k = np.floor((np.abs(lag) - 180) / 360); ch = np.where(np.diff(k) != 0)[0]
        s += f"; RELEASE t={t[i]:.1f} Ω={Om[i]:.3f} ({'up' if up[i] else 'down'}); slips {int(np.abs(lag).max()//360)}; last odd-180 crossing t={t[ch[-1]]:.1f} Ω={Om[ch[-1]]:.3f}" if len(ch) else ""
        tail = lag[-int(5 / (t[1] - t[0])):]
        s += f"; lag over last 5 units: {tail.min():.0f}..{tail.max():.0f} deg ({'RELOCKED' if tail.max() - tail.min() < 90 else 'still slipping'})"
    else:
        s += "; NO RELEASE"
    imax = int(np.argmax(Om))
    s += f"\n   at peak Ω={Om[imax]:.2f}: lag {lag[imax]:.1f}; W={h[imax,7]:.4f}, ΔHn={h[imax,3]-h[0,3]:+.4f}, Ephi={h[imax,4]:.4f}, absorbed {h[imax,6]:.2e} | end: W={h[-1,7]:.4f}, ΔHn={h[-1,3]-h[0,3]:+.4f}, Ephi={h[-1,4]:.4f}, absorbed {h[-1,6]:.2e}"
    P(s)
open(os.path.join(D, "medium_damping_results.txt"), "w").write("\n".join(L) + "\n")
