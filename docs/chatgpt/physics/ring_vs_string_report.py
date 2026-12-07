#!/usr/bin/env python3
"""PHY-118 part 2 report: ring+string vs string-only OOMMF ringdowns at 150 mT (out-of-plane pulse, 2 mT / 1 mT).
Window tests (Hann vs rectangular; 2.3 ns vs full length), linearity (amplitude ratio, frequency shift), ring-only lines.
usage: ring_vs_string_report.py <runs_root> <out_prefix>"""
import sys, os, json, math, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
root, pre = sys.argv[1], sys.argv[2]; L = []
def P(s): print(s); L.append(s)
COLS = {"mz_ring": 1, "mz_string": 2, "Rring": 3, "mphi_ring": 7}
def load(tag):
    f = os.path.join(root, tag, "signals.json")
    if not os.path.exists(f): return None
    o = json.load(open(f)); s = np.array(o["sig"]); return o, s
def spec(t, y, win="hann", pad=8):
    y = np.asarray(y) - np.mean(y); n = len(y); w = np.hanning(n) if win == "hann" else np.ones(n)
    F = np.fft.rfft(y * w, pad * n); f = np.fft.rfftfreq(pad * n, t[1] - t[0]) / 1e9
    return f, np.abs(F) / w.sum()          # amplitude normalised by window sum (comparable across windows/lengths)
def peaks(f, a, fmin=0.3, fmax=12, thr=0.08, sep=0.1, nmax=10):
    sel = (f > fmin) & (f < fmax); idx = np.where(sel)[0]
    loc = [i for i in idx if a[i] >= a[i - 1] and a[i] >= a[i + 1]]; out = []
    for i in sorted(loc, key=lambda i: -a[i]):
        if all(abs(f[i] - o[0]) > sep for o in out): out.append((float(f[i]), float(a[i])))
        if len(out) >= nmax: break
    amax = max([o[1] for o in out], default=1); return sorted([(fr, am, am / amax) for fr, am in out if am / amax > thr])
def seg(s, t0=0.2e-9, t1=None):
    m = s[:, 0] >= t0
    if t1: m &= s[:, 0] <= t1
    return s[m]
runs = {"rs_oop2": "ring+string, 2 mT", "rs_oop1": "ring+string, 1 mT", "so_oop2": "string only, 2 mT", "so_oop1": "string only, 1 mT", "rs352_oop2": "ring+string 352 nm, 2 mT"}
D = {k: load(k) for k in runs}; D = {k: v for k, v in D.items() if v is not None}
P("PHY-118 ring-vs-string control (PRELIMINARY). OOMMF 2.1a0, 150 mT, 5-nm cells, alpha 0.005, out-of-plane pulse 20 ps; first 0.2 ns dropped.")
P("Amplitudes are |rFFT| / sum(window) (window-normalised), zero-padded x8. Resolution ~ 1/T (rect) and ~2/T main-lobe (Hann).")
for k, (o, s) in D.items():
    ss = seg(s); t = ss[:, 0]; T = t[-1] - t[0]
    P(f"\n== {k} ({runs[k]}): T_used = {T*1e9:.2f} ns, dt = {(t[1]-t[0])*1e12:.0f} ps, mask R0 = {o['R0_nm']:.0f} nm, hp = {o.get('hp_mT')} mT, wall {o['wall_s']:.0f} s")
    for nm in ("mz_ring", "mz_string", "Rring"):
        y = ss[:, COLS[nm]]
        for win in ("hann", "rect"):
            f, a = spec(t, y, win); pk = peaks(f, a)
            P(f"  {nm:9s} {win:4s} full : " + ", ".join(f"{fr:.2f}({r:.2f})" for fr, am, r in pk))
        s2 = seg(s, 0.2e-9, 2.5e-9); f, a = spec(s2[:, 0], s2[:, COLS[nm]], "hann"); pk = peaks(f, a)
        P(f"  {nm:9s} hann 2.3ns: " + ", ".join(f"{fr:.2f}({r:.2f})" for fr, am, r in pk))
# linearity and ring-only lines
def amp_at(k, nm, f0, win="hann", bw=0.12):
    o, s = D[k]; ss = seg(s); f, a = spec(ss[:, 0], ss[:, COLS[nm]], win); m = (f > f0 - bw) & (f < f0 + bw)
    i = np.argmax(np.where(m, a, 0)); return float(f[i]), float(a[i])
if "rs_oop2" in D:
    o, s = D["rs_oop2"]; ss = seg(s); f, a = spec(ss[:, 0], ss[:, 1]); ref = peaks(f, a, thr=0.05)
    fs, a_s = spec(ss[:, 0], ss[:, 2]); ref_s = peaks(fs, a_s, thr=0.05)
    lines = sorted(set([round(x[0], 2) for x in ref] + [round(x[0], 2) for x in ref_s]))
    P("\n== Line table (ring+string 2 mT peaks in mz_ring or mz_string, Hann full window)")
    P("  f(GHz) | mz_ring amp rs2 | rs1 | ratio rs2/rs1 | df(GHz) | so2 mz_ring amp | mz_string amp rs2 | so2 | ring-only? ")
    for f0 in lines:
        fr2, ar2 = amp_at("rs_oop2", "mz_ring", f0); row = f"  {f0:5.2f} | {ar2:.2e}"
        if "rs_oop1" in D:
            fr1, ar1 = amp_at("rs_oop1", "mz_ring", f0); row += f" | {ar1:.2e} | {ar2/max(ar1,1e-30):.2f} | {fr2-fr1:+.2f}"
        else: row += " | - | - | -"
        fs2, as2 = amp_at("rs_oop2", "mz_string", f0)
        if "so_oop2" in D:
            fo, ao = amp_at("so_oop2", "mz_ring", f0); fso, aso = amp_at("so_oop2", "mz_string", f0)
            ringonly = (ar2 > 5 * ao) and (as2 > 3 * aso or ar2 > 10 * ao)
            row += f" | {ao:.2e} | {as2:.2e} | {aso:.2e} | {'YES' if ringonly else 'no'}"
        P(row)
# figure
fig, ax = plt.subplots(3, 1, figsize=(8, 9))
for k, c in (("rs_oop2", "C0"), ("rs_oop1", "C1"), ("so_oop2", "C2"), ("so_oop1", "C4"), ("rs352_oop2", "C3")):
    if k not in D: continue
    o, s = D[k]; ss = seg(s); sc = 2.0 if k.endswith("oop1") else 1.0
    for j, nm in enumerate(("mz_ring", "mz_string")):
        f, a = spec(ss[:, 0], ss[:, COLS[nm]]); m = f < 12
        ax[j].semilogy(f[m], a[m] * sc, c, lw=0.9, label=runs[k] + (" (x2)" if sc > 1 else ""))
for j, nm in enumerate(("mz_ring (torus mask R0=98 nm)", "mz_string (rho<25 nm)")):
    ax[j].set_ylabel(nm, fontsize=8); ax[j].legend(fontsize=7); ax[j].grid(alpha=0.3); ax[j].set_xlabel("f (GHz), Hann, full window")
if "rs_oop2" in D:
    o, s = D["rs_oop2"]
    for (t0, t1, win, c, lab) in ((0.2e-9, 2.5e-9, "hann", "k", "Hann 2.3 ns (PHY-116-like)"), (0.2e-9, None, "hann", "C0", "Hann full"), (0.2e-9, None, "rect", "C3", "rect full")):
        ss = seg(s, t0, t1); f, a = spec(ss[:, 0], ss[:, 1], win); m = f < 6
        ax[2].semilogy(f[m], a[m], c, lw=0.9, label=lab)
    for x in (1.14, 2.23, 3.32): ax[2].axvline(x, color="gray", ls=":", lw=0.8)
    ax[2].set_title("window test, ring+string 2 mT, mz_ring (dotted: PHY-116 1.14/2.23/3.32 GHz)", fontsize=8); ax[2].legend(fontsize=7); ax[2].grid(alpha=0.3); ax[2].set_xlabel("f (GHz)")
fig.suptitle("PHY-118 (PRELIMINARY): FeGe ring+string vs string-only, 150 mT, OOMMF, out-of-plane pulse", fontsize=9)
plt.tight_layout(); plt.savefig(pre + ".png", dpi=110); open(pre + ".txt", "w").write("\n".join(L) + "\n")
