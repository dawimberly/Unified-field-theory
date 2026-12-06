#!/usr/bin/env python3
"""PHY-87 physical-drive + grid-convergence report. Writes spin_orbit_drive_results.txt, spin_orbit_drive_ramp.png,
spin_orbit_barrier_grid.png. Criterion (ASSUMED, from the brief): release = lag passes 180 deg (string saddle position);
a genuine slip = lag passes 360 deg; coherence |S|/|S0| and E - E0 recorded at those moments."""
import os, json, glob, math
import numpy as np
from scipy.optimize import curve_fit
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = os.environ.get("SOL_OUT", "/workspace/uft-work/runs"); HERE = os.path.dirname(os.path.abspath(__file__))
SADDLE_A = 0.1692
L = ["PHY-87 physical drive (rotating DMI frame) and grid convergence -- results (spin_orbit_drive_report.py)",
     f"saddle (grid A string, a2aeeea) = {SADDLE_A}; Omega_c = F_c/(NORM I) DERIVED rigid-collective estimate"]
rows = []
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
for f in sorted(glob.glob(os.path.join(OUT, "drive_A_k0.5_T*.json")), key=lambda x: json.load(open(x))["T"]):
    o = json.load(open(f))
    if not o.get("done"):
        continue
    h = np.array(o["hist"]); T = o["T"]; t = h[:, 0]; Om = h[:, 1]; lag = h[:, 2]; dE = h[:, 3]; coh = h[:, 4]
    up = t <= T / 2
    r = dict(T=T, rate=3.0 / T, maxlag=lag.max(), Qmin=min(q for _, q in o["Q"]), Qmax=max(q for _, q in o["Q"]),
             nslip=int(math.floor((lag[-1] + 180) / 360)), maxE=dE.max(), mincoh=coh.min())
    i180 = np.where(lag >= 180)[0]
    if len(i180):
        i = i180[0]; r.update(rel_t=t[i], rel_Om=Om[i], rel_up=bool(up[i]), E_before=dE[:i + 1].max(), coh_rel=coh[:i + 1].min())
        i360 = np.where(lag >= 360)[0]
        if len(i360):
            j = i360[0]; r.update(slip_t=t[j], slip_Om=Om[j], coh_slip=coh[i:j + 1].min(), Emax_slip=dE[i180[0] - 50 if i180[0] > 50 else 0:j + 1].max())
        # relock: last crossing of an odd multiple of 180 deg
        k = np.floor((lag + 180) / 360); ch = np.where(np.diff(k) != 0)[0]
        if len(ch):
            r["relock_Om"] = Om[ch[-1] + 1]; r["relock_down"] = bool(not up[ch[-1] + 1])
    rows.append(r)
    ax[0].plot(Om[up], lag[up], label=f"T={T:g} up"); ax[0].plot(Om[~up], lag[~up], "--", label=f"T={T:g} down")
    ax[1].plot(t / T, dE, label=f"T={T:g}"); ax[2].plot(t / T, coh, label=f"T={T:g}")
ax[1].axhline(SADDLE_A, c="k", ls=":", label="string saddle")
ax[0].set_xlabel("Omega / Omega_c"); ax[0].set_ylabel("lag c' - c0 (deg)"); ax[0].set_title("rotating-DMI drive, kappa=0.5, grid A")
ax[1].set_xlabel("t/T"); ax[1].set_ylabel("E - E0"); ax[2].set_xlabel("t/T"); ax[2].set_ylabel("coherence |S|/|S0|")
for a in ax: a.legend(fontsize=6)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "spin_orbit_drive_ramp.png"), dpi=110)
L.append("drive ramps (Omega 0 -> 1.5 Omega_c -> 0 over T; overdamped):")
for r in rows:
    s = (f"   T={r['T']:g} r={r['rate']:.4f}/t  max lag={r['maxlag']:.1f}deg  max E-E0={r['maxE']:.4f}  min coh={r['mincoh']:.3f}  "
         f"slips={r['nslip']}  Q {r['Qmin']:.5f}..{r['Qmax']:.5f}")
    if "rel_Om" in r:
        s += (f"\n      release (lag 180) at Omega/Oc={r['rel_Om']:.3f} (up={r['rel_up']}) t={r['rel_t']:.1f}  E max before={r['E_before']:.4f} "
              f"min coh before={r['coh_rel']:.3f}")
    if "slip_Om" in r:
        s += f"\n      full 2pi (lag 360) at Omega/Oc={r['slip_Om']:.3f} t={r['slip_t']:.1f}  min coh during slip={r['coh_slip']:.3f}"
    if "relock_Om" in r:
        s += f"\n      last slip crossing at Omega/Oc={r['relock_Om']:.3f} (down-ramp={r['relock_down']})"
    L.append(s)
# ---- static threshold bracket from constant-drive runs ----
CB = []
for f in sorted(glob.glob(os.path.join(OUT, "driveconst_A_k0.5_O*.json"))):
    o = json.load(open(f))
    h = np.array(o["hist"]); lag = h[:, 2]; i = np.where(lag >= 180)[0]
    x = float(os.path.basename(f).split("_O")[1].split("_T")[0]); locked = (len(i) == 0) and o.get("done")
    if o.get("done") or len(i):
        CB.append((x, locked, lag[-1]))
    L.append(f"   constant drive {os.path.basename(f)[12:-5]} ({'done' if o.get('done') else 'PARTIAL t=%.0f' % h[-1,0]}): max lag={lag.max():.1f}deg, "
             f"final lag={lag[-1]:.1f}, " + (f"first passes 180 at t={h[i[0],0]:.1f}" if len(i) else "never passes 180")
             + f", Q={o['Q'][-1][1]:.5f}")
lk = [x for x, l, _ in CB if l]; sl = [x for x, l, _ in CB if not l]
if lk and sl and max(lk) < min(sl):
    OCT = 0.5 * (max(lk) + min(sl)); OCE = 0.5 * (min(sl) - max(lk))
    L.append(f"DERIVED static threshold bracket: locked up to {max(lk)}, slips from {min(sl)} -> Omega_c,true = {OCT:.3f} +- {OCE:.3f} Omega_c(est)")
else:
    OCT, OCE = None, None
    L.append(f"static threshold not bracketed: locked {lk}, slipping {sl}")
for x, l, lg in CB:
    if l:
        L.append(f"   Adler-form estimate from steady lag (ASSUMED sinusoidal well): Omega_c ~ {x}/sin({lg:.1f}) = {x/math.sin(math.radians(lg)):.3f}")
# delay from the moment the drive first reaches Omega_c (t_c = T/3) to release (lag 180), all releasing runs
dl = [r for r in rows if "rel_t" in r]
def delays(oc):
    return np.array([r["rel_t"] - oc * r["T"] / 3 for r in dl])
for r in dl:
    r["delay"] = r["rel_t"] - r["T"] / 3
if len(dl) >= 3:
    x = np.array([r["rate"] for r in dl]); d = np.array([r["delay"] for r in dl])
    p, cv = np.polyfit(np.log(x), np.log(d), 1, cov=True); be = -p[0]; sb = math.sqrt(cv[0, 0])
    L.append(f"FITTED delay t_rel - t_c = B r^(-beta) vs DERIVED Omega_c (all {len(dl)} releasing rates): beta = {be:.3f} +- {sb:.3f}; "
             f"fold 1/3 -> {(be-1/3)/sb:+.1f} sigma, pitchfork 1/2 -> {(be-0.5)/sb:+.1f} sigma")
    for r in dl:
        L.append(f"      T={r['T']:g}: delay={r['delay']:.2f} (release on {'up' if r['rel_up'] else 'down'}-ramp)")
    if OCT:
        for lab, oc in (("mid", OCT), ("low", OCT - OCE), ("high", OCT + OCE)):
            d2 = delays(oc); ok = d2 > 0
            if ok.sum() >= 3:
                p2, c2 = np.polyfit(np.log(x[ok]), np.log(d2[ok]), 1, cov=True)
                L.append(f"FITTED delay vs TRUE threshold ({lab}={oc:.3f}, {ok.sum()} rates): beta = {-p2[0]:.3f} +- {math.sqrt(c2[0,0]):.3f}; "
                         f"fold 1/3 -> {(-p2[0]-1/3)/math.sqrt(c2[0,0]):+.1f} sigma, pitchfork 1/2 -> {(-p2[0]-0.5)/math.sqrt(c2[0,0]):+.1f} sigma; delays " +
                         ", ".join(f"{v:.1f}" for v in d2))
    upd = [r for r in dl if r["rel_up"]]
    if len(upd) >= 3:
        x = np.array([r["rate"] for r in upd]); d = np.array([r["delay"] for r in upd])
        p, cv = np.polyfit(np.log(x), np.log(d), 1, cov=True)
        L.append(f"FITTED delay, up-ramp releases only ({len(upd)} rates): beta = {-p[0]:.3f} +- {math.sqrt(cv[0,0]):.3f}")
rel = [r for r in rows if "rel_Om" in r and r["rel_up"]]
if len(rel) >= 3:
    x = np.array([r["rate"] for r in rel]); y = np.array([r["rel_Om"] for r in rel])
    res = np.array([1.5 * 10 * 0.02 / (r["T"] / 2) for r in rel])   # Omega resolution of the sampled history
    ov = y - 1.0
    if np.all(ov > 0):
        p, cv = np.polyfit(np.log(x), np.log(ov), 1, cov=True)
        L.append(f"FITTED overshoot (Omega_rel/Omega_c - 1) = A r^p vs DERIVED Omega_c: p = {p[0]:.3f} +- {math.sqrt(cv[0,0]):.3f} "
                 f"(fold, overdamped: 2/3 -> delay T^(1/3); pitchfork: 1/2 -> delay T^(1/2)); delay exponent 1-p = {1-p[0]:.3f}")
    else:
        L.append(f"overshoot vs DERIVED Omega_c not all positive: {np.round(ov,3).tolist()}")
    if len(rel) >= 4:
        try:
            f3 = lambda xx, F, A, q: F + A * xx ** q
            pp, cc = curve_fit(f3, x, y, p0=(1.0, 1.0, 0.6), maxfev=20000); se = np.sqrt(np.diag(cc))
            L.append(f"FITTED free threshold Omega_rel = F + A r^q: F = {pp[0]:.3f} +- {se[0]:.3f} Omega_c, q = {pp[2]:.3f} +- {se[2]:.3f}; "
                     f"delay exponent 1-q = {1-pp[2]:.3f} +- {se[2]:.3f}; fold 2/3 -> {(pp[2]-2/3)/se[2]:+.1f} sigma, pitchfork 1/2 -> {(pp[2]-0.5)/se[2]:+.1f} sigma")
        except Exception as e:
            L.append(f"free-threshold fit failed: {e}")
else:
    L.append(f"release on the up-ramp at {len(rel)} rate(s): no exponent fit possible")
# ---- grid convergence ----
G = {"A": 0.20, "B": 0.16, "C": 0.13}; pts = []
for g in "ABC":
    rig = os.path.join(OUT, f"rigid_{g}_k0.5.json")
    rv = [e for a, e in json.load(open(rig))["rigid"] if a == 180][0] if os.path.exists(rig) else None
    if g == "A":
        rv = 0.18386
    best = None
    for f in glob.glob(os.path.join(OUT, f"string*_{g}_k0.5_K*.json")):
        o = json.load(open(f)); hh = o["hist"][-1]
        if hh["it"] >= 300:
            E = [p["dE"] for p in hh["prof"]]
            best = max(best or 0, max(E)) if o["K"] == 18 or best is None else best
            L.append(f"   [{os.path.basename(f)[:-5]}] it={hh['it']} top image={max(E):.5f} drift last3={max(r['dEmax'] for r in o['hist'][-3:])-min(r['dEmax'] for r in o['hist'][-3:]):.1e}")
    pin = os.path.join(OUT, f"pin180_{g}_k0.5.json")
    pv = json.load(open(pin)) if os.path.exists(pin) else None
    if pv:
        L.append(f"   [pin180 {g}] dE={pv['dE']:.5f} Q={pv['Q']:.5f} coh={pv['coh']:.3f} it={pv['it']} res={pv['res']:.1e}")
    bj = os.path.join(OUT, f"base_{g}_k0.5.json")
    if os.path.exists(bj):
        b = json.load(open(bj)); L.append(f"   [base {g}] E={b['E']:.5f} res={b['res']:.1e} it={b['it']} ED={b['ED']:.5f} Q={b['Q']:.5f}")
    pts.append((g, G[g], rv, best, pv["dE"] if pv else None))
    L.append(f"grid {g} h={G[g]}: rigid barrier={rv}, string saddle={best}, pinned-180 single point={pv['dE'] if pv else None}")
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for k, (lab, mk) in enumerate([("rigid", "s"), ("string saddle", "o"), ("pinned 180", "^")]):
    xs = [p[1] for p in pts if p[2 + k] is not None]; ys = [p[2 + k] for p in pts if p[2 + k] is not None]
    ax[0].plot(xs, ys, mk + "-", label=lab)
xs = [p[1] for p in pts if p[2] and p[3]]; ax[1].plot(xs, [p[3] / p[2] for p in pts if p[2] and p[3]], "o-", label="string/rigid")
xs2 = [p[1] for p in pts if p[2] and p[4]]; ax[1].plot(xs2, [p[4] / p[2] for p in pts if p[2] and p[4]], "^-", label="pinned/rigid")
ax[0].set_xlabel("grid spacing h"); ax[0].set_ylabel("barrier (Sutcliffe units)"); ax[0].legend(); ax[0].set_title("barrier vs grid, kappa=0.5")
ax[1].set_xlabel("h"); ax[1].set_ylabel("ratio to rigid"); ax[1].legend()
fig.tight_layout(); fig.savefig(os.path.join(HERE, "spin_orbit_barrier_grid.png"), dpi=110)
open(os.path.join(HERE, "spin_orbit_drive_results.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
