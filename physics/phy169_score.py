#!/usr/bin/env python3
"""PHY-169 Stage A scoring: FeGe skyrmion-ring ringdowns vs the prereg at 5124f59.

Prereg: docs/chatgpt/fege-ring-prereg/prereg-2026-12-10.md (commit 5124f59).
Input : /workspace/uft-work/runs/fege169/{ring_axial,string_axial,ring_gradient}.csv
        columns time_ns, ring_mz, axis_mz (dt = 4 ps, 0-8 ns).
Channel identity: axis_mz = string-mask readout. Checked here by matching the
rms-about-zero of each CSV column to drive.json dynamics[*]['ring'|'string'].rms_mz.

Extraction (prereg Stage A):
 1. drop t < 0.2 ns; FFT with Hann and rectangular windows on the rest; zero-pad x8
    for peak location (parabolic interpolation on log amplitude). Amplitude =
    2|FFT| / sum(window) (coherent-gain corrected, one-sided).
    A peak is 'seen in both windows' if both spectra have a local maximum within
    one raw bin (125 MHz).
 2. ringdown fit: sum of up to 4 damped sinusoids, seeded at the FFT peaks,
    plus a quadratic polynomial baseline for slow drift (variable projection:
    linear amplitudes/phases, nonlinear f and decay rate). Q = pi f tau.
    Cross-check: decay of the band-passed Hilbert envelope.
 3. one mesh only -> mesh term 3.2%.
Normalisation: s = |mean of the same channel over the first 20 ps| (prereg fallback).
No static-coupling value for the ringdown pulse type is in the saved files.
"""
import json, os, sys
import numpy as np
from scipy.signal import find_peaks, butter, filtfilt, hilbert
from scipy.optimize import least_squares

DATA = sys.argv[1] if len(sys.argv) > 1 else "/workspace/uft-work/runs/fege169"
RUNS = ["ring_axial", "string_axial", "ring_gradient"]
CHANS = ["ring_mz", "axis_mz"]
DROP_NS = 0.2
BIN = 0.125          # GHz, 1/8 ns
DF_THR = 0.250       # GHz
MESH = 0.032


def spec(y, w, n):
    return 2 * np.abs(np.fft.rfft(y * w, 8 * n)) / w.sum()


def refine(F, fr, i):
    a, b, c = np.log(F[i - 1]), np.log(F[i]), np.log(F[i + 1])
    p = 0.5 * (a - c) / (a - 2 * b + c)
    return fr[i] + p * (fr[1] - fr[0])


def load(run):
    return np.genfromtxt(os.path.join(DATA, run + ".csv"), delimiter=",", names=True)


def analyse(t, y, s):
    m = t >= DROP_NS - 1e-9
    yy = y[m]
    n = len(yy)
    fr = np.fft.rfftfreq(8 * n, 0.004)
    A, LM = {}, {}
    for nm, w in [("hann", np.hanning(n)), ("rect", np.ones(n))]:
        A[nm] = spec(yy, w, n) / s
        idx, _ = find_peaks(A[nm])
        LM[nm] = [(refine(A[nm], fr, i), A[nm][i]) for i in idx if 0.0 < fr[i] < 10.5]
    both = []
    for fh, ah in LM["hann"]:
        near = [(fq, aq) for fq, aq in LM["rect"] if abs(fq - fh) <= BIN]
        if near:
            fq, aq = min(near, key=lambda z: abs(z[0] - fh))
            both.append(dict(f_hann=fh, At_hann=ah, f_rect=fq, At_rect=aq))
    band = (fr >= 0.5) & (fr <= 10)
    excl = np.zeros_like(band)
    for p in both:
        excl |= np.abs(fr - p["f_hann"]) <= DF_THR
    noise = {nm: float(np.median(A[nm][band & ~excl])) for nm in A}
    for p in both:
        p["ratio_hann"] = p["At_hann"] / noise["hann"]
        p["ratio_rect"] = p["At_rect"] / noise["rect"]
        p["present"] = bool(p["f_hann"] >= 0.5 and p["ratio_hann"] >= 5 and p["ratio_rect"] >= 5)
    return fr, A, noise, both


def vp_fit(t, y, seeds, trend=2):
    tt = t - t[0]

    def basis(nl):
        cols = [tt ** k for k in range(trend + 1)]
        for f, g in nl:
            e = np.exp(-g * tt)
            cols += [e * np.cos(2 * np.pi * f * tt), e * np.sin(2 * np.pi * f * tt)]
        return np.array(cols).T

    def res(x):
        B = basis(x.reshape(-1, 2))
        c = np.linalg.lstsq(B, y, rcond=None)[0]
        return y - B @ c

    x0 = np.array([(f, 0.3) for f in seeds], dtype=float).ravel()
    lb, ub = [], []
    for f in seeds:
        lb += [max(f - 0.2, 0.01), -3]
        ub += [f + 0.2, 30]
    r = least_squares(res, x0, bounds=(lb, ub))
    nl = r.x.reshape(-1, 2)
    B = basis(nl)
    c = np.linalg.lstsq(B, y, rcond=None)[0]
    out = []
    for k, (f, g) in enumerate(nl):
        a, b = c[trend + 1 + 2 * k: trend + 3 + 2 * k]
        out.append(dict(f=float(f), gamma=float(g), A=float(np.hypot(a, b)),
                        Q=float(np.pi * f / g) if g > 0 else None))
    rel = float(np.sqrt(np.mean((y - B @ c) ** 2)) / np.std(y))
    return out, rel


def envelope_Q(t, y, f0, bws=(0.25, 0.35, 0.5)):
    fs = 250.0
    mm = t >= DROP_NS
    yy = y - np.polyval(np.polyfit(t[mm], y[mm], 3), t)
    qs = []
    for bw in bws:
        b, a = butter(3, [(f0 - bw) / (fs / 2), (f0 + bw) / (fs / 2)], btype="band")
        e = np.abs(hilbert(filtfilt(b, a, yy)))
        m = (t > 0.6) & (t < 7.4)
        g = -np.polyfit(t[m], np.log(e[m]), 1)[0]
        qs.append(float(np.pi * f0 / g) if g > 0 else None)
    return qs


def window_max(fr, A, f0, half):
    m = np.abs(fr - f0) <= half + 1e-9
    if not m.any():
        m = np.zeros_like(fr, dtype=bool); m[np.argmin(np.abs(fr - f0))] = True
    return float(A[m].max())


def main():
    drive = json.load(open(os.path.join(DATA, "drive.json")))
    print("PHY-169 Stage A scoring (PRELIMINARY). Prereg 5124f59.")
    print("\n== Channel identity (rms about zero of CSV column vs drive.json dynamics rms_mz) ==")
    D = {}
    for run in RUNS:
        d = load(run)
        t = d["time_ns"]
        for c in CHANS:
            rms0 = float(np.sqrt(np.mean(d[c] ** 2)))
            s = float(np.abs(d[c][t < 0.02 - 1e-9]).mean())
            D[(run, c)] = (t, d[c], s)
            dj = drive["dynamics"][run]
            lab = min(dj, key=lambda k: abs(dj[k]["rms_mz"] - rms0))
            print(f"  {run:14s} {c:8s} rms0={rms0:.4e}  drive.json '{lab}' rms={dj[lab]['rms_mz']:.4e}"
                  f"  reported peak {dj[lab]['peak_GHz']:.3f} GHz   s(first 20 ps |mean|)={s:.4e}")
    print("  -> ring_mz = 'ring' (ring/torus mask), axis_mz = 'string' (string mask). DERIVED by rms match.")

    print("\n== Normalisation s (stated before spectra are scored) ==")
    print("  No saved static-coupling value for the ringdown pulse type is labelled as such in drive.json")
    print("  ('overlaps' axial exchange_free_20ps_projection ~0.013 rad = 13 mrad, not the prereg's 0.13-0.25 mrad).")
    print("  Using the prereg fallback: s = |mean of the same channel over t < 20 ps| (5 samples). ASSUMED stand-in.")

    R = {}
    print("\n== Peaks seen in both windows (Hann / rect), normalised amplitude and noise ratio ==")
    for run in RUNS:
        for c in CHANS:
            t, y, s = D[(run, c)]
            fr, A, noise, both = analyse(t, y, s)
            R[(run, c)] = (fr, A, noise, both, s)
            print(f"\n  {run} / {c}: noise floor (normalised) hann={noise['hann']:.3e} rect={noise['rect']:.3e}")
            for p in sorted(both, key=lambda p: p["f_hann"]):
                if p["f_hann"] < 0.5 or max(p["ratio_hann"], p["ratio_rect"]) < 3:
                    continue
                tag = "PRESENT (>=5x both)" if p["present"] else "not present"
                print(f"    f_hann={p['f_hann']:.3f}  f_rect={p['f_rect']:.3f} GHz  At_hann={p['At_hann']:.3e} ({p['ratio_hann']:.1f}x)"
                      f"  At_rect={p['At_rect']:.3e} ({p['ratio_rect']:.1f}x)  {tag}")

    present = {k: [p for p in v[3] if p["present"]] for k, v in R.items()}

    print("\n== Criteria (a)/(b): partners of each present ring-run (ring_axial, ring_mz) peak in the string-only run ==")
    ring_peaks = sorted(present[("ring_axial", "ring_mz")], key=lambda p: p["f_hann"])
    string_peaks = [(c, p) for c in CHANS for p in present[("string_axial", c)]]
    for rp in ring_peaks:
        f0 = rp["f_hann"]
        thr = max(DF_THR, 2 * MESH * f0)
        nearest = min(string_peaks, key=lambda cp: abs(cp[1]["f_hann"] - f0))
        dfn = abs(nearest[1]["f_hann"] - f0)
        exc = {}
        for nm in ["hann", "rect"]:
            i0 = np.argmin(np.abs(R[("ring_axial", "ring_mz")][0] - f0))
            Ar = float(R[("ring_axial", "ring_mz")][1][nm][max(i0-8,0):i0+9].max())  # peak within +-1 padded bin
            for c in CHANS:
                As = window_max(R[("string_axial", c)][0], R[("string_axial", c)][1][nm], f0, thr)
                exc[(c, nm)] = Ar / As
        print(f"  ring peak {f0:.3f} GHz (hann {rp['ratio_hann']:.1f}x, rect {rp['ratio_rect']:.1f}x); thr={thr*1000:.0f} MHz; "
              f"nearest present string-only peak {nearest[1]['f_hann']:.3f} GHz ({nearest[0]}), |df|={dfn*1000:.0f} MHz"
              f" -> {'NO partner within thr' if dfn > thr else 'partner within thr'}")
        print("     ring/string-only At ratio in +-%d MHz window: " % (thr * 1000) +
              ", ".join(f"{c}/{nm}={v:.2f}" for (c, nm), v in exc.items()))

    print("\n== Ringdown fits (quadratic baseline + damped sinusoids seeded at present FFT peaks) ==")
    fitseeds = {
        ("ring_axial", "ring_mz"): [p["f_hann"] for p in present[("ring_axial", "ring_mz")]],
        ("string_axial", "ring_mz"): [p["f_hann"] for p in present[("string_axial", "ring_mz")]],
        ("string_axial", "axis_mz"): [p["f_hann"] for p in present[("string_axial", "axis_mz")]],
        ("ring_gradient", "ring_mz"): [2.516, 0.612],
        ("ring_gradient", "axis_mz"): [0.635],
        ("ring_axial", "axis_mz"): [1.992],
    }
    for key, seeds in fitseeds.items():
        t, y, s = D[key]
        m = t >= DROP_NS - 1e-9
        out, rel = vp_fit(t[m], y[m], seeds)
        print(f"  {key[0]} / {key[1]} (rel. residual rms {rel:.3f}):")
        for o in out:
            q = f"{o['Q']:.1f}" if o["Q"] else f"growing (gamma={o['gamma']:+.2f}/ns)"
            print(f"     f={o['f']:.3f} GHz  A={o['A']:.3e}  A/s={o['A']/s:.4f}  gamma={o['gamma']:+.3f}/ns  Q={q}")

    print("\n== Envelope-decay Q cross-check (band-pass Hilbert envelope, bandwidth 0.25/0.35/0.50 GHz) ==")
    for key, f0 in [(("ring_axial", "ring_mz"), 1.975), (("string_axial", "ring_mz"), 1.305),
                    (("string_axial", "ring_mz"), 1.610), (("string_axial", "axis_mz"), 1.294),
                    (("ring_gradient", "ring_mz"), 2.516)]:
        t, y, s = D[key]
        qs = envelope_Q(t, y, f0)
        print(f"  {key[0]} / {key[1]} f0={f0:.3f}: Q = " + ", ".join("%.1f" % q if q else "n/a" for q in qs))

    print("\n== Run 3 (ring_gradient) drive-geometry check vs run 1 ==")
    for c in CHANS:
        pp = present[("ring_gradient", c)]
        print(f"  ring_gradient / {c}: present peaks (>=5x both windows): " +
              (", ".join("%.3f" % p["f_hann"] for p in pp) if pp else "none"))
        marg = [p for p in R[("ring_gradient", c)][3] if p["f_hann"] >= 0.5 and not p["present"]
                and max(p["ratio_hann"], p["ratio_rect"]) >= 5]
        print("     >=5x in one window only: " + ", ".join(
            "%.3f (h %.1fx, r %.1fx)" % (p["f_hann"], p["ratio_hann"], p["ratio_rect"]) for p in marg))


if __name__ == "__main__":
    main()
