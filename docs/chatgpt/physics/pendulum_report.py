#!/usr/bin/env python3
"""PHY-104 report: full-PDE damping scan vs the reduced pendulum (RCSJ) at the identical protocol (T=200, ramp 0->1.5->0 in i=Omega/Om_ud).
Inputs: PDE json from pendulum_pde.py (+ the PHY-87 eta=0.2 run), pendulum_ode.ramp, pendulum_static rows.  Writes pendulum_pde_results.txt, pendulum_scan.png."""
import json, glob, os, math, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pendulum_ode as P
HERE = P.HERE; RUNS = P.RUNS
def analyse(f):
    o = json.load(open(f)); h = np.array(o["hist"]); T = o["T"]
    if not o["done"]: return None
    t, i, lag = h[:, 0], h[:, 1], h[:, 2]; up = t <= T / 2
    ix = np.where(lag >= 180)[0]; k = np.floor((lag + 180) / 360); ch = np.where(np.diff(k) != 0)[0]
    if not len(ix) or not len(ch): return dict(eta=o["eta"], none=True, Qmin=min(q for _, q in o["Q"]))
    return dict(eta=o["eta"], rel=i[ix[0]], rec=i[ch[-1] + 1], gap=i[ix[0]] - i[ch[-1] + 1], rel_up=bool(up[ix[0]]), rec_down=bool(not up[ch[-1] + 1]),
                slips=int(k[-1]), Qmin=min(q for _, q in o["Q"]), maxdE=h[:, 3].max())
rows = []
for f in sorted(glob.glob(os.path.join(RUNS, "pend_A_eta*_T200.json"))) + [os.path.join(RUNS, "inertia_A_k0.5_T200.json")]:
    r = analyse(f)
    if r: rows.append(r)
rows.sort(key=lambda r: r["eta"])
st = json.load(open(os.path.join(HERE, "pendulum_static_rows.json")))
L = [f"PHY-104 full-PDE damping scan (grid A, kappa=0.5, T=200, deterministic) vs reduced pendulum at the same protocol -- PRELIMINARY",
     f"pendulum w0^2={P.W02:.4f}, w0={P.W0:.4f} (DERIVED from PHY-87 Om_ud*eta; note PHY-87 text quoted w0~0.6 from F_c/NORM=25.9, the code constants give 0.717)",
     "eta  Q=w0/eta | PDE: release recapture gap slips Qmin | ODE(T=200, nominal w0): release recapture gap | static i_r (sine pendulum, interp)"]
ae = np.array([a for a, _ in st]); ar = np.array([r for _, r in st])
for r in rows:
    e = r["eta"]; Q = P.W0 / e; o = P.ramp(e, 200.0); sr = float(np.interp(e / P.W0, ae, ar))
    if r.get("none"): L.append(f"{e:5.2f} {Q:5.2f} | PDE no release/recapture"); continue
    r["ode"] = o; r["ir_static"] = sr
    L.append(f"{e:5.2f} {Q:5.2f} | {r['rel']:.3f} {r['rec']:.3f} {r['gap']:.3f} {r['slips']:3d} {r['Qmin']:.5f} | " +
             (f"{o['rel']:.3f} {o['rec']:.3f} {o['gap']:.3f}" if o else "none") + f" | {sr:.3f}")
good = [r for r in rows if "ode" in r and r["ode"]]
# one-parameter FIT: scale s of the torque (w0^2 -> s w0^2) in the ODE to match PDE release & recapture (same protocol)
best = None
for s in np.arange(0.2, 1.31, 0.02):
    err = 0
    for r in good:
        o = P.ramp(r["eta"], 200.0, s=s)
        if not o: err += 4; continue
        err += (o["rel"] - r["rel"]) ** 2 + (o["rec"] - r["rec"]) ** 2
    if best is None or err < best[0]: best = (err, s)
L.append(f"FITTED one-parameter torque scale s (restoring torque s*w0^2 sin(theta), drive fixed) minimising release+recapture mismatch over the scan: s={best[1]:.2f}, rms mismatch per number = {math.sqrt(best[0]/(2*len(good))):.3f}")
L.append("  residuals with fitted s (PDE minus ODE): " + "; ".join(
    f"eta {r['eta']:g}: rel {r['rel'] - (P.ramp(r['eta'], 200.0, s=best[1]) or {'rel':np.nan})['rel']:+.3f} rec {r['rec'] - (P.ramp(r['eta'], 200.0, s=best[1]) or {'rec':np.nan})['rec']:+.3f}" for r in good))
open(os.path.join(HERE, "pendulum_pde_results.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
e = [r["eta"] for r in good]
ax[0].plot(e, [r["gap"] for r in good], "o-", label="full PDE (T=200)"); ax[0].plot(e, [r["ode"]["gap"] for r in good], "s--", label="pendulum ODE, same protocol")
ax[0].plot(ae * P.W0, 1 - ar, "k:", label="static 1 - i_r (sine pendulum)"); ax[0].set_xscale("log"); ax[0].set_xlabel("eta (ASSUMED in PHY-87: 0.2)"); ax[0].set_ylabel("gap (units of Om_ud)"); ax[0].legend(fontsize=7)
ax[1].plot(e, [r["rel"] for r in good], "o-", label="PDE release"); ax[1].plot(e, [r["rec"] for r in good], "o-", label="PDE recapture")
ax[1].plot(e, [r["ode"]["rel"] for r in good], "s--", label="ODE release"); ax[1].plot(e, [r["ode"]["rec"] for r in good], "s--", label="ODE recapture")
ax[1].plot(ae * P.W0, ar, "k:", label="static i_r"); ax[1].set_xscale("log"); ax[1].set_xlabel("eta"); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "pendulum_scan.png"), dpi=110)
