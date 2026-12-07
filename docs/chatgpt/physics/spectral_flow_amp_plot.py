#!/usr/bin/env python3
"""PHY-97 plot + summary: signed lowest levels vs interpolation s (knot path vs Q=0 control), h = 0.6 and 0.4.  Writes spectral_flow_amp_results.txt and spectral_flow_amp.png."""
import os, json
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = os.path.dirname(os.path.abspath(__file__)); out = ["PHY-97 (PRELIMINARY) amplitude path m(s) = (1-s) e3 + s n_target, g = 2 (1/L0); target = knot (Q=1) or untwisted bump (control).", ""]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for col, kind in enumerate(("knot", "control")):
    for tag, mk, ls in (("0.6", "s", "--"), ("0.4", "o", "-")):
        f = os.path.join(D, f"spectral_flow_amp_data_h{tag}.json")
        if not os.path.exists(f): continue
        R = sorted([r for r in json.load(open(f)) if r["kind"] == kind], key=lambda r: r["s"])
        for lev in range(2):
            ss = [r["s"] for r in R if len(r["E"]) > 2 * lev + 1]
            for sign in (+1, -1):
                ys = []
                for r in R:
                    if len(r["E"]) <= 2 * lev + 1: continue
                    pos = sorted([e for e in r["E"] if e > 0]); neg = sorted([e for e in r["E"] if e < 0], reverse=True)
                    ys.append((pos[lev] if sign > 0 else neg[lev]))
                ax[col].plot(ss, ys, mk + ls, color=f"C{lev}", ms=3, lw=1, label=(f"level {lev+1}, h={tag}" if sign > 0 else None))
    ax[col].axhline(0, color="k", lw=0.6); ax[col].axhline(2, color="gray", ls=":", lw=0.8); ax[col].axhline(-2, color="gray", ls=":", lw=0.8)
    ax[col].set_title(f"{kind}: lowest levels E(s), g=2 (dotted = gap edge ±g)"); ax[col].set_xlabel("s (m = (1-s) e3 + s n_target)"); ax[col].legend(fontsize=7)
ax[0].set_ylabel("E (1/L0)"); fig.suptitle("PHY-97 PRELIMINARY: signed lowest levels on the straight-line amplitude path", y=1.0); fig.tight_layout(); fig.savefig(os.path.join(D, "spectral_flow_amp.png"), dpi=110)
for tag in ("0.6", "0.4"):
    f = os.path.join(D, f"spectral_flow_amp_data_h{tag}.json")
    if not os.path.exists(f): continue
    allr = json.load(open(f)); out.append(f"== h = {tag}")
    for kind in ("knot", "control"):
        R = sorted([r for r in allr if r["kind"] == kind], key=lambda r: r["s"])
        out.append(f" {kind}: s: lowest |E| (second distinct level |E|), converged levels")
        for r in R:
            ab = sorted(set(round(abs(e), 3) for e in r["E"]))
            out.append(f"   s={r['s']:<6} min|E| = {ab[0]:.4f}   next = {ab[1] if len(ab) > 1 else float('nan'):.4f}   ({r['nconv']} converged, signs of lowest pair: {[('+' if e > 0 else '-') for e in r['E'][:2]]})")
        mn = min(abs(r["E"][0]) for r in R); smn = [r["s"] for r in R if abs(r["E"][0]) == mn][0]
        sgn = all((sorted([e for e in r["E"] if e > 0])[0] > 0) and (sorted([e for e in r["E"] if e < 0])[-1] < 0) for r in R)
        out.append(f"   -> minimum of the lowest |E| over the path: {mn:.4f} at s = {smn}; lowest positive level always > 0 and lowest negative always < 0: {sgn}; sign changes of any level: {'none' if sgn else 'check'}")
open(os.path.join(D, "spectral_flow_amp_results.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out[:3]))
