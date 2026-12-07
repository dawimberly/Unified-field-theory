#!/usr/bin/env python3
"""PHY-116 stage 2: spatial mode maps. FFT amplitude of mz per cell (xz cut at y=0 and mid-plane xy) at chosen frequencies,
from the saved OOMMF snapshots of one ringdown run. usage: modemap.py <dyn_run_dir> <out.png> f1_GHz f2_GHz ..."""
import sys, os, json, math, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
rd, out = sys.argv[1], sys.argv[2]; fl = [float(v) for v in sys.argv[3:]]
o = json.load(open(os.path.join(rd, "signals.json"))); r = json.load(open(os.path.join(o["relaxed"], "result.json")))
nx, nz = r["nx"], r["nz"]; Ms = 384e3; DTS = o["DTS"]
files = sorted(f for f in os.listdir(rd) if f.startswith("out") and f.endswith(".omf"))
XZ, XY = [], []
for f in files:
    raw = open(os.path.join(rd, f), "rb").read(); i = raw.index(b"# Begin: Data Binary 4\n") + 23
    a = np.frombuffer(raw[i + 4:i + 4 + 12 * nx * nx * nz], dtype="<f4").reshape(nz, nx, nx, 3)  # [z,y,x,c]
    XZ.append(a[:, nx // 2, :, 2] / Ms); XY.append(a[nz // 2, :, :, 2] / Ms)
t = (np.arange(len(files)) + 1) * DTS; keep = t >= 0.2e-9
XZ, XY = np.array(XZ)[keep], np.array(XY)[keep]; t = t[keep]; n = len(t); w = np.hanning(n)[:, None, None]
fig, ax = plt.subplots(2, len(fl), figsize=(3.0 * len(fl), 5.2), squeeze=False)
for j, fq in enumerate(fl):
    ph = np.exp(-2j * math.pi * fq * 1e9 * t)[:, None, None]
    for k, (S, ext, lab) in enumerate(((XZ, [-r["Lx_nm"]/2, r["Lx_nm"]/2, -r["Lz_nm"]/2, r["Lz_nm"]/2], "xz (y=0)"), (XY, [-r["Lx_nm"]/2, r["Lx_nm"]/2]*2, "xy mid-plane"))):
        A = np.abs((((S - S.mean(0)) * w) * ph).sum(0))
        ax[k, j].imshow(A, origin="lower", extent=ext, cmap="magma"); ax[k, j].set_title(f"{fq:.2f} GHz |FFT mz| {lab}", fontsize=7)
plt.tight_layout(); plt.savefig(out, dpi=100)
