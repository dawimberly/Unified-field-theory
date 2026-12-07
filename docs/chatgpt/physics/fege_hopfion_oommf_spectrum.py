#!/usr/bin/env python3
"""PHY-116 stage 2 report: FFT of OOMMF ringdown signals (Hann window, 8x zero padding), peak list, spectrum PNG.
usage: spectrum.py <out_prefix> <dyn_run_dir>..."""
import sys, os, json, math, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
pre = sys.argv[1]; runs = sys.argv[2:]; L = []
def P(s): print(s); L.append(s)
def spec(t, y):
    y = np.asarray(y) - np.mean(y); n = len(y); F = np.fft.fft(y * np.hanning(n), 8 * n); f = np.fft.fftfreq(8 * n, t[1] - t[0]) / 1e9
    o = np.argsort(f); return f[o], np.abs(F)[o]
def peaks(f, a, fmin=0.3, fmax=15, nmax=6, thr=0.08, sep=0.15):
    sel = (np.abs(f) > fmin) & (np.abs(f) < fmax); idx = np.where(sel)[0]; out = []
    loc = [i for i in idx if 0 < i < len(a) - 1 and a[i] >= a[i - 1] and a[i] >= a[i + 1]]
    for i in sorted(loc, key=lambda i: -a[i]):
        if all(abs(f[i] - o[0]) > sep for o in out): out.append((float(f[i]), float(a[i])))
        if len(out) >= nmax: break
    amax = max([o[1] for o in out], default=1); return [(fr, am / amax, am) for fr, am in out if am / amax > thr]
names = [("mz_ring", 1), ("mz_string", 2), ("Rring", 3), ("mphi_ring", 7), ("M+", None)]
fig, ax = plt.subplots(len(names), 1, figsize=(7.5, 2.0 * len(names)), sharex=True)
for rd in runs:
    o = json.load(open(os.path.join(rd, "signals.json"))); s = np.array(o["sig"]); TSKIP = float(os.environ.get("TSKIP", "0.2e-9")); s = s[s[:, 0] >= TSKIP]; t = s[:, 0]
    P(f"\n{os.path.basename(rd)}: B = {o['B_mT']:.0f} mT, kick {o['kick']}, alpha_sim {o['alpha']}, T = {t[-1]*1e9:.2f} ns, dt_snap {o['DTS']*1e12:.0f} ps, ring R0 {o['R0_nm']:.0f} nm, rk tol {o['rktol'] or 'default'}, wall {o['wall_s']:.0f} s")
    P(f"  first {TSKIP*1e9:.2f} ns (kick transient) dropped before FFT (ASSUMED analysis choice)")
    P(f"  frequency resolution ~ 1/T = {1/t[-1]/1e9:.2f} GHz (Hann main lobe ~2/T)")
    for k, (nm, c) in enumerate(names):
        y = s[:, 4] + 1j * s[:, 5] if c is None else s[:, c]
        f, a = spec(t, y); pk = peaks(f, a) if c is None else [p for p in peaks(f, a) if p[0] > 0]
        P(f"  {nm:9s} rms {np.std(y):.2e}: " + ", ".join(f"{fr:+.2f} GHz (rel {r:.2f}, abs {am:.2e})" for fr, r, am in pk))
        sel = (f > 0) & (f < 12) if c is not None else (np.abs(f) < 12)
        ax[k].plot(f[sel] if c is not None else f[sel], a[sel], lw=0.9, label=f"{o['kick']}"); ax[k].set_ylabel(nm, fontsize=8); ax[k].set_yscale("log")
for a_ in ax: a_.legend(fontsize=7); a_.grid(alpha=0.3)
ax[-1].set_xlabel("f (GHz)  [M+ panel: + = CCW about +z]")
fig.suptitle(f"PHY-116 stage 2 (PRELIMINARY): FeGe ring + skyrmion string, OOMMF ringdown spectra", fontsize=9)
plt.tight_layout(); plt.savefig(pre + ".png", dpi=110)
open(pre + ".txt", "w").write("\n".join(L) + "\n")
