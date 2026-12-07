#!/usr/bin/env python3
"""PHY-87 Sec. 8.3: gap vs rate under rotor-only Langevin noise, kT = 0.05 x barrier (ASSUMED). Combines Sec. 8.2 (rate 0.015) with slower runs."""
import os, json, glob, math, re
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = "/workspace/uft-work/runs"; HERE = os.path.dirname(os.path.abspath(__file__))
L = ["PHY-87 Sec. 8.3 gap vs rate under rotor Langevin noise kT=0.05 x barrier (grid A, kappa=0.5, eta=0.2) -- PRELIMINARY"]
det = {0.015: 0.228, 0.0075: 0.257, 0.00375: 0.199}; tab = []
for T in (200, 400, 800):
    G = []; rel = []; rec = []; Qm = 1.0; part = 0
    for f in sorted(glob.glob(os.path.join(OUT, f"noise_A_k0.5_kT0.05_T{T}_s*.json"))):
        o = json.load(open(f))
        if not o["done"]: part += 1; continue
        h = np.array(o["hist"]); t, Om, lag = h[:, 0], h[:, 1], h[:, 2]; up = t <= T / 2
        i = np.where(lag >= 180)[0]; k = np.floor((lag + 180) / 360); ch = np.where(np.diff(k) != 0)[0]
        if not (len(i) and len(ch)) or not up[i[0]] or up[ch[-1] + 1]: continue
        rel.append(Om[i[0]]); rec.append(Om[ch[-1] + 1]); G.append(rel[-1] - rec[-1]); Qm = min(Qm, min(q for _, q in o["Q"]))
        L.append(f"  T={T} {os.path.basename(f)}: release={rel[-1]:.3f} recapture={rec[-1]:.3f} gap={G[-1]:.3f} slips={int(k[-1])}")
    if G:
        n = len(G); sd = lambda v: np.std(v, ddof=1) if n > 1 else float("nan"); r = 3.0 / T
        tab.append((r, n, np.mean(rel), sd(rel), np.mean(rec), sd(rec), np.mean(G), sd(G)))
        L.append(f"rate {r:.5f} n={n}{' (+%d partial excluded)' % part if part else ''}: release {np.mean(rel):.3f}+-{sd(rel):.3f} recapture {np.mean(rec):.3f}+-{sd(rec):.3f} "
                 f"gap {np.mean(G):.3f}+-{sd(G):.3f}  (deterministic gap {det.get(round(r,5), float('nan'))})  Q min {Qm:.5f}")
tab = np.array(tab); x, y = tab[:, 0], tab[:, 6]
if len(x) >= 3:
    pp, cv = np.polyfit(x, y, 1, cov=True)
    L.append(f"FITTED unweighted linear gap(rate->0) over {len(x)} rates: {pp[1]:.3f} +- {math.sqrt(cv[1,1]):.3f} (residual-scaled, dof={len(x)-2}), slope {pp[0]:.1f} +- {math.sqrt(cv[0,0]):.1f}; "
             "meaningful only as a trend (1 degree of freedom)")
L.append("trend: gaps (fast->slow) " + ", ".join(f"{v:.3f}" for v in y))
fig, ax = plt.subplots(figsize=(5.8, 4.2))
ax.errorbar(x, y, tab[:, 7], fmt="o-", label="noise kT=0.05 barrier (mean +- std)")
ax.plot(list(det), list(det.values()), "s--", label="deterministic (Sec. 8/8.1)")
ax.set_xscale("log"); ax.set_ylim(0, 0.4); ax.set_xlabel("ramp rate (Om_ud per time)"); ax.set_ylabel("gap"); ax.legend(fontsize=7); ax.set_title("gap vs rate under noise (preliminary)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "spin_orbit_noise_slow.png"), dpi=110)
open(os.path.join(HERE, "spin_orbit_noise_slow_results.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
