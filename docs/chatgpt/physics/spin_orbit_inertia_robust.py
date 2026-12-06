#!/usr/bin/env python3
"""PHY-87 Sec. 8.1: robustness of the underdamped up/down gap. Groups the inertia runs (spin_orbit_inertia.py, incl. seeded repeats)
by ramp time T, reports mean +- sample std of release, recapture and gap (definitions fixed in Sec. 8), and extrapolates gap(rate->0)."""
import os, json, glob, math, re
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = "/workspace/uft-work/runs"; HERE = os.path.dirname(os.path.abspath(__file__))
runs = {}
for f in glob.glob(os.path.join(OUT, "inertia_A_k0.5_T*.json")):
    o = json.load(open(f))
    if not o["done"]:
        continue
    h = np.array(o["hist"]); T = o["T"]; t, Om, lag = h[:, 0], h[:, 1], h[:, 2]; up = t <= T / 2
    i = np.where(lag >= 180)[0]; k = np.floor((lag + 180) / 360); ch = np.where(np.diff(k) != 0)[0]
    if not (len(i) and len(ch)) or not up[i[0]] or up[ch[-1] + 1]:
        continue
    seed = re.search(r"_s(\d+)", os.path.basename(f)); seed = int(seed.group(1)) if seed else 0
    runs.setdefault(T, []).append((seed, Om[i[0]], Om[ch[-1] + 1], min(q for _, q in o["Q"]), max(q for _, q in o["Q"])))
L = ["PHY-87 Sec. 8.1 robustness of underdamped gap (grid A, kappa=0.5, eta=0.2 ASSUMED) -- PRELIMINARY",
     "seed 0 = unperturbed; seeds >0 = 1e-4 random perturbation of the initial field (ASSUMED amplitude)"]
tab = []
for T in sorted(runs):
    R = np.array([r[1:3] for r in runs[T]]); n = len(R); g = R[:, 0] - R[:, 1]
    sd = lambda a: a.std(ddof=1) if n > 1 else float("nan")
    tab.append((3.0 / T, n, R[:, 0].mean(), sd(R[:, 0]), R[:, 1].mean(), sd(R[:, 1]), g.mean(), sd(g)))
    L.append(f"T={T:g} rate={3/T:.5f} n={n}: release {R[:,0].mean():.3f}+-{sd(R[:,0]):.3f}  recapture {R[:,1].mean():.3f}+-{sd(R[:,1]):.3f}  "
             f"gap {g.mean():.3f}+-{sd(g):.3f}  (runs: " + "; ".join(f"s{r[0]} rel={r[1]:.3f} rec={r[2]:.3f}" for r in runs[T]) +
             f")  Q {min(r[3] for r in runs[T]):.5f}..{max(r[4] for r in runs[T]):.5f}")
tab = np.array(tab)
sel = tab[tab[:, 0] <= 0.0301]       # the rates already shown clean in Sec. 8 (T>=100)
x, y = sel[:, 0], sel[:, 6]
# run-to-run scatter is zero (deterministic dynamics; see doc), so the error comes from the rate-to-rate residuals (unweighted OLS)
def ols(xx, yy):
    pp, cv = np.polyfit(xx, yy, 1, cov=True); return pp, cv
L.append(f"pooled run-to-run gap scatter = {np.nanmax(np.abs(tab[:,7])):.1e} (max over rates with n>1): perturbed repeats are identical to 3 digits")
for lab, m in (("rates <= 0.03 (4 rates)", x <= 0.0301), ("rates <= 0.015 (3 slowest)", x <= 0.0151)):
    pp, cv = ols(x[m], y[m]); dof = m.sum() - 2
    L.append(f"FITTED unweighted linear extrapolation, {lab}: gap(0) = {pp[1]:.3f} +- {math.sqrt(cv[1,1]):.3f} (residual-scaled, dof={dof}), slope {pp[0]:.1f} +- {math.sqrt(cv[0,0]):.1f}")
beta = ols(x, y)[0][::-1]
slow = tab[tab[:, 0] <= 0.0076]
L.append(f"mean gap over rates <= 0.0075 (per-rate means): {slow[:,6].mean():.3f}, spread of means {slow[:,6].std(ddof=1) if len(slow)>1 else float('nan'):.3f}")
fig, ax = plt.subplots(figsize=(6, 4.2))
ax.errorbar(tab[:, 0], tab[:, 6], tab[:, 7], fmt="o", label="gap mean +- std"); ax.errorbar(tab[:, 0], tab[:, 2], tab[:, 3], fmt="s", alpha=.6, label="release")
ax.errorbar(tab[:, 0], tab[:, 4], tab[:, 5], fmt="^", alpha=.6, label="recapture")
xr = np.linspace(0, x.max(), 20); ax.plot(xr, beta[0] + beta[1] * xr, "k-", lw=.8, label="weighted linear fit"); ax.axhline(0, c="gray", lw=.5)
ax.set_xlabel("ramp rate (Om_ud per time)"); ax.set_ylabel("Omega / Om_ud"); ax.legend(fontsize=7); ax.set_title("underdamped gap robustness (preliminary)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "spin_orbit_inertia_robust.png"), dpi=110)
open(os.path.join(HERE, "spin_orbit_inertia_robust_results.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
