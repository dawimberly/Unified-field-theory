#!/usr/bin/env python3
"""PHY-116 stage 1 post-analysis of OOMMF final states: surface contact of the reversed region, ring tube vertical extent,
azimuthal closure of the ring at mid-plane, and xy/xz slice figure. usage: analyze.py <out.png> <run_dir>..."""
import sys, os, json, math, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
dirs = sys.argv[2:]; fig, ax = plt.subplots(2, len(dirs), figsize=(2.8 * len(dirs), 5.2), squeeze=False); out = []
for i, d in enumerate(dirs):
    r = json.load(open(os.path.join(d, "result.json"))); m = np.load(os.path.join(d, "m_final.npy")).astype(float)
    nx, nz = m.shape[1], m.shape[3]; dx, dz = r["dx_nm"], r["dz_nm"]
    x = (np.arange(nx) + 0.5) * dx - r["Lx_nm"] / 2; X, Y = np.meshgrid(x, x, indexing="ij"); rho = np.hypot(X, Y)
    mz = m[2]; mid = mz[:, :, nz // 2]
    # ring radius from mid-plane: azimuthal average of mz minimum location
    rb = np.arange(0, r["Lx_nm"] / 2, dx); prof = np.array([mid[(rho >= a) & (rho < a + dx)].mean() if ((rho >= a) & (rho < a + dx)).any() else 1 for a in rb])
    sel = rb >= 40; Rmin = float(rb[sel][np.argmin(prof[sel])] + dx / 2)  # ring searched at rho >= 40 nm (strings sit on/near axis)
    # azimuthal closure: max over angle of min mz along the ring annulus (|rho-Rmin|<1.5dx), 36 sectors
    ph = np.arctan2(Y, X); ann = np.abs(rho - Rmin) < 1.5 * dx
    sect = [float(mid[ann & (ph >= a) & (ph < a + math.pi / 18)].min()) for a in np.linspace(-math.pi, math.pi, 37)[:-1] if (ann & (ph >= a) & (ph < a + math.pi / 18)).any()]
    # vertical extent of reversed region on the ring annulus and on axis; surface contact (top/bottom layer mz<0 inside rho<Rmin+60nm)
    zr = [k for k in range(nz) if (mz[:, :, k][ann] < 0).any()]
    inner = rho < Rmin + 60
    top = float((mz[:, :, -1][inner] < 0).mean()); bot = float((mz[:, :, 0][inner] < 0).mean())
    axis_rev = [k for k in range(nz) if mz[nx // 2, nx // 2, k] < 0]
    o = dict(run=os.path.basename(d), B_mT=r["B_mT"], Q_final=r["final"]["Q_mask157"], Q_init=r["init"]["Q_mask157"], ring_R_mid_nm=Rmin, ring_closed_mid=bool(max(sect) < 0), worst_sector_mz=max(sect),
             ring_rev_z_extent_nm=(len(zr) * dz), top_surface_rev_frac=top, bottom_surface_rev_frac=bot, axis_reversed_cells=len(axis_rev), mz_mean=r["final"]["mz_mean"])
    out.append(o); print(json.dumps(o))
    ax[0, i].imshow(mid.T, origin="lower", cmap="RdBu", vmin=-1, vmax=1, extent=[x[0], x[-1], x[0], x[-1]]); ax[0, i].set_title(f"{o['run']}\nmid-plane mz (red=-1)", fontsize=7)
    ax[1, i].imshow(mz[:, nx // 2, :].T, origin="lower", cmap="RdBu", vmin=-1, vmax=1, extent=[x[0], x[-1], -r["Lz_nm"] / 2, r["Lz_nm"] / 2]); ax[1, i].set_title("xz cut (y=0)", fontsize=7)
plt.tight_layout(); plt.savefig(sys.argv[1], dpi=110)
json.dump(out, open(os.path.splitext(sys.argv[1])[0] + ".json", "w"), indent=1)
