#!/usr/bin/env python3
"""PHY-104: reduced rotor model = driven damped pendulum (RCSJ), scan of damping eta.
DERIVED reduction: rotor angle phi, lag theta = alpha - phi, drive alpha_dot = Omega(t) (imposed).  Rotor eq (PHY-87 Sec. 8): phi_tt = w0^2 sin(theta) - eta phi_t
  =>  theta_tt + eta theta_t + w0^2 sin(theta) = eta Omega + Omega_dot   (exact RCSJ with bias i = eta Omega / w0^2 = Omega/Om_ud, Om_ud = w0^2/eta).
w0^2 = (F_c/NORM)/I0 taken from the PHY-87 PDE output (Om_ud*eta).  Sine potential ASSUMED (the rigid-rotor torque of the real knot is not exactly sinusoidal).
Mapping to Stewart-McCumber (CITED arXiv:2609.19260 Eq.4: i = sin(phi) + alpha phi_tau + phi_tautau, alpha = 1/sqrt(beta_C), tau = w_J t):
  tau = w0 t, alpha = eta/w0, beta_C = (w0/eta)^2 = Q^2.  Asymptote I_r/I_c = 4/(pi sqrt(beta_C)) = 4 alpha/pi (CITED, same paper, beta_C>>1).
Ramp, release and recapture definitions identical to spin_orbit_inertia.py (ramp 0 -> 1.5 -> 0 in i over T; release = first theta>=180 deg on the up-ramp;
recapture = i at last odd-multiple-of-180 crossing on the down-ramp; gap = release - recapture).
usage: pendulum_ode.py   (writes pendulum_ode_results.txt, pendulum_ode.png)"""
import json, math, os, sys
import numpy as np
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get("SOL_OUT", "/workspace/uft-work/runs")
j = json.load(open(os.path.join(RUNS, "inertia_A_k0.5_T200.json")))
W02 = j["Om_ud"] * j["eta"]          # = (FC/NORM)/I0 = w0^2 (DERIVED from PHY-87 output)
W0 = math.sqrt(W02)

def ramp(eta, T, w02=W02, imax=1.5, s=1.0):
    """s = restoring-torque scale (s w0^2 sin th) at fixed drive Omega = i w0^2/eta (nominal Om_ud); s=1 nominal.  returns release, recapture, gap (in units i = Omega/Om_ud), slips; model: th'' + eta th' + w02 sin th = w02 i(t) + w02 i'(t)/eta ... see below"""
    # bias torque = eta*Omega + Omega_dot = w02*i + (w02/eta) i_dot  (Omega = i w02/eta)
    def i_of(t):
        return imax * (2 * t / T if t < T / 2 else 2 * (T - t) / T)
    def idot(t):
        return imax * (2 / T if t < T / 2 else -2 / T)
    f = lambda t, y: [y[1], w02 * i_of(t) + (w02 / eta) * idot(t) - eta * y[1] - s * w02 * math.sin(y[0])]
    # start at rest on the locked state of zero bias, but consistent with PDE: theta(0)=0, theta'(0)=Omega-phi_dot = 0
    ts = np.arange(0, T + 1e-9, 0.2)
    sol = solve_ivp(f, (0, T), [0.0, 0.0], t_eval=ts, rtol=1e-8, atol=1e-9, method="DOP853", max_step=0.2)
    th = np.degrees(sol.y[0]); t = sol.t; i = np.array([i_of(x) for x in t]); up = t <= T / 2
    k = np.floor((th + 180) / 360); ch = np.where(np.diff(k) != 0)[0]; ix = np.where(th >= 180)[0]
    if not len(ix) or not len(ch): return None
    rel = i[ix[0]]; rec = i[ch[-1] + 1]
    return dict(rel=rel, rec=rec, gap=rel - rec, rel_up=bool(up[ix[0]]), rec_down=bool(not up[ch[-1] + 1]), slips=int(k[-1]))

if __name__ == "__main__":
    etas = [0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 3.0]
    L = [f"PHY-104 reduced-rotor (RCSJ pendulum) damping scan -- PRELIMINARY. w0^2={W02:.4f} (DERIVED from PHY-87 Om_ud*eta), w0={W0:.4f}; sine potential ASSUMED",
         "eta   Q=w0/eta  beta_C=Q^2  T   release  recapture  gap   asym 4/(pi Q)  slips"]
    rows = []
    for T in (200.0, 2000.0):
        for eta in etas:
            r = ramp(eta, T)
            Q = W0 / eta
            if r is None: L.append(f"{eta:5.2f} {Q:7.2f} {Q*Q:8.2f} {T:6g}  no release/recapture"); rows.append((T, eta, Q, None)); continue
            rows.append((T, eta, Q, r))
            L.append(f"{eta:5.2f} {Q:7.2f} {Q*Q:8.2f} {T:6g}  {r['rel']:.3f}  {r['rec']:.3f}  {r['gap']:.3f}   {4/(math.pi*Q):.3f}   {r['slips']}")
        print("\n".join(L[-len(etas):]), flush=True)
    json.dump([(T, e, q, r) for T, e, q, r in rows], open(os.path.join(HERE, "pendulum_ode_rows.json"), "w"))
    open(os.path.join(HERE, "pendulum_ode_results.txt"), "w").write("\n".join(L) + "\n")
