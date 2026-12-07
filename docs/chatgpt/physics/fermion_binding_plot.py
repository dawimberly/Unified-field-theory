#!/usr/bin/env python3
"""PHY-95 plot: lowest |E|/g and localisation vs g, knot vs vacuum control, h = 0.4 (26^3) and h = 0.6 (17^3).  Reads fermion_binding_h0{4,6}.json."""
import os, json
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = os.path.dirname(os.path.abspath(__file__))
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for tag, mk in (("h04", "o-"), ("h06", "s--")):
    R = json.load(open(os.path.join(D, f"fermion_binding_{tag}.json")))
    g = [r["g"] for r in R]
    for lev, col in ((0, "C0"), (2, "C1")):
        ax[0].plot(g, [abs(r["knot"][lev]["E"]) / r["g"] for r in R], mk, color=col, label=f"knot level {lev//2+1}, h={tag[1]}.{tag[2]}")
    ax[0].plot(g, [abs(r["vac"][0]["E"]) / r["g"] for r in R], mk, color="k", label=f"vacuum control, h={tag[1]}.{tag[2]}")
    ax[1].plot(g, [r["knot"][0]["frac"] for r in R], mk, color="C0", label=f"knot lowest, h={tag[1]}.{tag[2]}")
    ax[1].plot(g, [r["vac"][0]["frac"] for r in R], mk, color="k", label=f"vacuum lowest, h={tag[1]}.{tag[2]}")
ax[0].axhline(0, color="gray", lw=0.5); ax[0].set_xlabel("g (1/L0)"); ax[0].set_ylabel("|E| / g  (gap edge = 1)"); ax[0].set_ylim(0, 1.1); ax[0].legend(fontsize=7)
ax[0].set_title("PRELIMINARY: in-gap levels, no zero crossing")
ax[1].set_xlabel("g (1/L0)"); ax[1].set_ylabel("norm fraction inside r < R_knot"); ax[1].set_ylim(0, 1.05); ax[1].legend(fontsize=7); ax[1].set_title("localisation (knot vs control)")
fig.tight_layout(); fig.savefig(os.path.join(D, "fermion_binding.png"), dpi=110); print("saved")
