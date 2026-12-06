#!/usr/bin/env python3
"""PHY-87 Sec. 8.2: thermal-noise runs (spin_orbit_noise.py) -> mean +- std of release, recapture, gap; same definitions as Sec. 8."""
import os, json, glob, math, re
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = "/workspace/uft-work/runs"; HERE = os.path.dirname(os.path.abspath(__file__))
L = ["PHY-87 Sec. 8.2 thermal noise (rotor-only Langevin, eta=0.2, grid A, kappa=0.5, rate 0.015 = T 200) -- PRELIMINARY",
     "kT = f x 0.18386 (grid-A rigid barrier, ASSUMED fractions); noise-free reference: release 0.675, recapture 0.447, gap 0.228 (Sec. 8)"]
res = {}
def analyse(f):
    o = json.load(open(f))
    if not o["done"]: return None
    h = np.array(o["hist"]); T = o["T"]; t, Om, lag = h[:, 0], h[:, 1], h[:, 2]; up = t <= T / 2
    i = np.where(lag >= 180)[0]; k = np.floor((lag + 180) / 360); ch = np.where(np.diff(k) != 0)[0]
    if not (len(i) and len(ch)): return dict(rel=None)
    return dict(rel=Om[i[0]], rel_up=bool(up[i[0]]), rec=Om[ch[-1] + 1], rec_down=bool(not up[ch[-1] + 1]),
                Qmin=min(q for _, q in o["Q"]), Qmax=max(q for _, q in o["Q"]), nslip=int(k[-1]))
for f in sorted(glob.glob(os.path.join(OUT, "noise_A_k0.5_kT*_T200_s*.json"))):
    kt = re.search(r"kT([0-9.]+)_T", f).group(1); a = analyse(f)
    if a: res.setdefault(kt, []).append((os.path.basename(f), a))
tab = []
for kt in sorted(res):
    R = [a for _, a in res[kt] if a.get("rel") is not None]
    for nm, a in res[kt]:
        L.append(f"  {nm}: " + (f"release={a['rel']:.3f}(up={a['rel_up']}) recapture={a['rec']:.3f}(down={a['rec_down']}) slips={a['nslip']} Q {a['Qmin']:.5f}..{a['Qmax']:.5f}" if a.get("rel") is not None else "no release"))
    rel = np.array([a["rel"] for a in R]); rec = np.array([a["rec"] for a in R]); g = rel - rec; n = len(R)
    sd = lambda v: v.std(ddof=1) if n > 1 else float("nan")
    tab.append((float(kt), n, rel.mean(), sd(rel), rec.mean(), sd(rec), g.mean(), sd(g)))
    L.append(f"kT/barrier={kt} n={n}: release {rel.mean():.3f}+-{sd(rel):.3f}  recapture {rec.mean():.3f}+-{sd(rec):.3f}  gap {g.mean():.3f}+-{sd(g):.3f} "
             f"(standard error {sd(g)/math.sqrt(n):.3f})  Q min {min(a['Qmin'] for a in R):.5f}")
tab = np.array(tab)
fig, ax = plt.subplots(figsize=(5.5, 4))
if len(tab):
    xs = np.concatenate([[0], tab[:, 0]]); ax.errorbar(xs, np.concatenate([[0.675], tab[:, 2]]), np.concatenate([[0], tab[:, 3]]), fmt="s-", label="release")
    ax.errorbar(xs, np.concatenate([[0.447], tab[:, 4]]), np.concatenate([[0], tab[:, 5]]), fmt="^-", label="recapture")
    ax.errorbar(xs, np.concatenate([[0.228], tab[:, 6]]), np.concatenate([[0], tab[:, 7]]), fmt="o-", label="gap")
ax.set_xlabel("kT / barrier"); ax.set_ylabel("Omega / Om_ud"); ax.legend(fontsize=7); ax.set_title("thermal noise, rate 0.015 (preliminary)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "spin_orbit_noise.png"), dpi=110)
open(os.path.join(HERE, "spin_orbit_noise_results.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
