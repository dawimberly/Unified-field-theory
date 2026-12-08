#!/usr/bin/env python3
"""PHY-118 mode-map check: per-cell FFT of mz at ~2.2-2.3 GHz for ring+string (rs_oop2) vs string-only (so_oop2).
Same window as the control: drop first 0.2 ns, Hann over 0.2-9.98 ns. usage: modemap.py <runs_root> <out_prefix>"""
import sys, os, json, math, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
root, pre = sys.argv[1], sys.argv[2]; L = []
def P(s): print(s); L.append(s)
nx = nz = None
def load(tag):
    rd = os.path.join(root, tag); o = json.load(open(os.path.join(rd, "signals.json"))); r = json.load(open(os.path.join(o["relaxed"], "result.json")))
    nx, nz = r["nx"], r["nz"]; files = sorted(f for f in os.listdir(rd) if f.startswith("out") and f.endswith(".omf"))
    M = []
    for f in files:
        raw = open(os.path.join(rd, f), "rb").read(); i = raw.index(b"# Begin: Data Binary 4\n") + 23
        a = np.frombuffer(raw[i + 4:i + 4 + 12 * nx * nx * nz], dtype="<f4").reshape(nz, nx, nx, 3)
        M.append(a[..., 2].astype(np.float64) / 384e3)          # mz, [z,y,x]
    t = (np.arange(len(files)) + 1) * o["DTS"]; keep = t >= 0.2e-9
    M = np.array(M)[keep]; t = t[keep]; w = np.hanning(len(t))
    M = (M - M.mean(0)) * w[:, None, None, None]
    return M, t, r
def ft(M, t, fq):
    ph = np.exp(-2j * math.pi * fq * 1e9 * t)
    return np.tensordot(ph, M, axes=1)                            # complex [z,y,x]
data = {}
for tag in ("rs_oop2", "so_oop2"):
    data[tag] = load(tag)
M0, t, r = data["rs_oop2"]; nx = r["nx"]; nz = r["nz"]; Lx = r["Lx_nm"]; Lz = r["Lz_nm"]; dx = Lx / nx; dz = Lz / nz
x = (np.arange(nx) + 0.5) * dx - Lx / 2; zc = (np.arange(nz) + 0.5) * dz - Lz / 2
Z, Y, X = np.meshgrid(zc, x, x, indexing="ij")   # [z,y,x]
Xz, Yz = np.meshgrid(x, x, indexing="xy"); rho_xy = np.hypot(Yz, Xz)
rho = np.hypot(X, Y); Zt = Z
R0 = 98.0
torus = np.hypot(rho - R0, Zt) < 40.0; string = rho < 25.0
edge = (np.abs(X) > Lx / 2 - 30) | (np.abs(Y) > Lx / 2 - 30)
vol = {"torus": torus.mean(), "string": string.mean(), "edge strip (30 nm)": edge.mean()}
df = 1 / (t[-1] - t[0]) / 1e9
P(f"PHY-118 mode-map check (PRELIMINARY). Snapshots dt={ (t[1]-t[0])*1e12:.0f} ps, used {t[0]*1e9:.2f}-{t[-1]*1e9:.2f} ns, Hann; bin spacing {df:.3f} GHz; grid {nx}x{nx}x{nz}, cell {dx:.1f}/{dz:.1f} nm")
P("Mask volume fractions: " + ", ".join(f"{k} {v:.3f}" for k, v in vol.items()))
# spectra of global signals to pick bins
def peak_near(tag, c, lo, hi):
    o = json.load(open(os.path.join(root, tag, "signals.json"))); s = np.array(o["sig"]); s = s[s[:, 0] >= 0.2e-9]
    y = s[:, c] - s[:, c].mean(); n = len(y); F = np.abs(np.fft.rfft(y * np.hanning(n), 16 * n)); f = np.fft.rfftfreq(16 * n, s[1, 0] - s[0, 0]) / 1e9
    m = (f > lo) & (f < hi); return float(f[m][np.argmax(F[m])])
frs = peak_near("rs_oop2", 1, 2.0, 2.5); fso = peak_near("so_oop2", 2, 2.0, 2.5)
P(f"Line frequencies from signals (Hann, full window): ring+string mz_ring {frs:.2f} GHz; string-only mz_string {fso:.2f} GHz")
maps = {}
for tag, fq in (("rs_oop2", frs), ("so_oop2", fso)):
    M, t, _ = data[tag]; maps[tag] = {d: ft(M, t, fq + d * df) for d in (-1, 0, 1)}
def ov_amp(a, b):
    a = np.abs(a).ravel(); b = np.abs(b).ravel(); return float(a @ b / math.sqrt((a @ a) * (b @ b)))
def ov_cplx(a, b):
    a = a.ravel(); b = b.ravel(); return float(abs(np.vdot(a, b)) / math.sqrt((np.vdot(a, a).real) * (np.vdot(b, b).real)))
iz = nz // 2; iy = nx // 2
def slices(F): return {"3D volume": F, "xy mid-plane": F[iz], "xz cut y=0": F[:, iy, :]}
P("\nOverlap of normalized maps (1 = identical):")
for d in (-1, 0, 1):
    A = maps["rs_oop2"][d]; B = maps["so_oop2"][d]; sa, sb = slices(A), slices(B)
    P(f"  offset {d:+d} bin: " + "; ".join(f"{k}: amplitude {ov_amp(sa[k], sb[k]):.3f}, complex {ov_cplx(sa[k], sb[k]):.3f}" for k in sa))
# cross: rs at its line vs so at rs line
A = ft(data["rs_oop2"][0], t, frs); B = ft(data["so_oop2"][0], t, frs)
P(f"  both evaluated at {frs:.2f} GHz: " + "; ".join(f"{k}: amplitude {ov_amp(slices(A)[k], slices(B)[k]):.3f}, complex {ov_cplx(slices(A)[k], slices(B)[k]):.3f}" for k in slices(A)))
P("\nSpectral power fractions (sum |F_mz|^2, 3D) at each run's own line:")
for tag in ("rs_oop2", "so_oop2"):
    F = maps[tag][0]; P2 = np.abs(F) ** 2; tot = P2.sum()
    coh = abs(F.sum()) / np.abs(F).sum()
    # radial profile of power in mid-plane
    P(f"  {tag}: torus {P2[torus].sum()/tot:.3f}, string cyl {P2[string].sum()/tot:.3f}, edge strip {P2[edge].sum()/tot:.3f}; amplitude-weighted phase coherence |sum F|/sum|F| = {coh:.3f}")
# mid-plane radial power profile
P("\nMid-plane radial profile of mean |F|^2 vs rho (nm), normalized to own max:")
rb = np.arange(0, 160, 10)
for tag in ("rs_oop2", "so_oop2"):
    P2 = np.abs(maps[tag][0][iz]) ** 2
    prof = [P2[(rho_xy >= a) & (rho_xy < a + 10)].mean() for a in rb]; prof = np.array(prof) / max(prof)
    P(f"  {tag}: " + ", ".join(f"{a+5:.0f}:{v:.2f}" for a, v in zip(rb, prof)))
# figure
fig, ax = plt.subplots(3, 3, figsize=(12, 10))
ext_xy = [-Lx/2, Lx/2, -Lx/2, Lx/2]; ext_xz = [-Lx/2, Lx/2, -Lz/2, Lz/2]
th = np.linspace(0, 2 * np.pi, 200)
for j, tag in enumerate(("rs_oop2", "so_oop2")):
    F = maps[tag][0]; A = np.abs(F); Ph = np.angle(F)
    vmax = A[iz].max()
    im = ax[0, j].imshow(A[iz], origin="lower", extent=ext_xy, cmap="magma", vmin=0, vmax=A.max()); ax[0, j].set_title(f"{tag}: |FFT mz| xy mid-plane", fontsize=9)
    ax[0, j].plot((R0 + 40) * np.cos(th), (R0 + 40) * np.sin(th), "c--", lw=0.6); ax[0, j].plot((R0 - 40) * np.cos(th), (R0 - 40) * np.sin(th), "c--", lw=0.6)
    plt.colorbar(im, ax=ax[0, j], fraction=0.046)
    im = ax[1, j].imshow(Ph[iz], origin="lower", extent=ext_xy, cmap="twilight", vmin=-np.pi, vmax=np.pi); ax[1, j].set_title(f"{tag}: phase xy mid-plane", fontsize=9)
    plt.colorbar(im, ax=ax[1, j], fraction=0.046)
    im = ax[2, j].imshow(A[:, iy, :], origin="lower", extent=ext_xz, cmap="magma"); ax[2, j].set_title(f"{tag}: |FFT mz| xz cut (y=0)", fontsize=9)
    plt.colorbar(im, ax=ax[2, j], fraction=0.046)
    for k in range(3): ax[k, j].set_xlabel("x (nm)")
for k, (tag, base) in enumerate((("so_oop2", os.path.join(root, "so_B150")), ("rs_oop2", "/workspace/uft-work/runs/phy116/s4_B150_str1_64"))):
    m = np.load(os.path.join(base, "m_final.npy")); m = m / np.maximum(np.linalg.norm(m, axis=0), 1e-30)
    mz0 = m[2, :, :, nz // 2]                                  # [c,x,y,z]
    a = ax[k, 2]; a.set_visible(True); a.imshow(mz0.T, origin="lower", extent=ext_xy, cmap="RdBu", vmin=-1, vmax=1)
    a.plot((R0 + 40) * np.cos(th), (R0 + 40) * np.sin(th), "k--", lw=0.6); a.plot((R0 - 40) * np.cos(th), (R0 - 40) * np.sin(th), "k--", lw=0.6)
    a.set_title(f"relaxed mz mid-plane: {'string only' if tag == 'so_oop2' else 'ring + string'}", fontsize=9)
fig2_ax = ax[2, 2]
for tag, c in (("rs_oop2", "C0"), ("so_oop2", "C2")):
    P2 = np.abs(maps[tag][0][iz]) ** 2
    prof = np.array([P2[(rho_xy >= a) & (rho_xy < a + 10)].mean() for a in rb]); fig2_ax.plot(rb + 5, prof / prof.max(), c + "o-", ms=3, label=tag)
fig2_ax.axvspan(R0 - 40, R0 + 40, color="c", alpha=0.12); fig2_ax.set_xlabel("rho (nm), mid-plane"); fig2_ax.set_ylabel("mean |F|^2 / max", fontsize=8); fig2_ax.legend(fontsize=7); fig2_ax.set_title("radial profile (cyan: ring tube)", fontsize=8)
fig.suptitle(f"PHY-118 PRELIMINARY mode maps: ring+string at {frs:.2f} GHz, string-only at {fso:.2f} GHz (Hann, 0.2-9.98 ns); cyan dashed = ring tube R0=98+-40 nm", fontsize=10)
plt.savefig(pre + ".png", dpi=100); open(pre + ".txt", "w").write("\n".join(L) + "\n")
