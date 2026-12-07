#!/usr/bin/env python3
"""PHY-116 stage 1: FeGe hopfion ring in a free-surface slab with demag, OOMMF 2.1a0 (conda-forge) + Oxs_DMI_T.
Generates the initial state (Zheng et al. 2023 Script-3 torus ansatz, CITED), writes a MIF, runs boxsi energy minimization,
then analyses the result (approximate Hopf charge, ring radius, core mz).
usage: fege_hopfion_oommf.py <B_mT> <bg: con|pol> <nx> <nz> <Lx_nm> <Lz_nm> [tag] ; env FLIPH=1 mirrors the tube twist, DMG=nm damaged (D=0) skin
"""
import sys, os, math, subprocess, time, json, numpy as np
B = float(sys.argv[1]) * 1e-3; BG = sys.argv[2]; nx, nz = int(sys.argv[3]), int(sys.argv[4]); Lx, Lz = float(sys.argv[5]) * 1e-9, float(sys.argv[6]) * 1e-9
TAG = sys.argv[7] if len(sys.argv) > 7 else f"B{int(B*1e3)}_{BG}_{nx}x{nz}"
OOMMF = "/workspace/uft-work/tools/oommf-env/bin/oommf"
RUN = os.path.join(os.environ.get("OUTROOT", "/workspace/uft-work/runs/phy116"), TAG); os.makedirs(RUN, exist_ok=True)
A, D, Ms = 4.75e-12, 0.853e-3, 384e3          # CITED Zheng 2023 (PMC10665190), re-fetched 2026-12-07
mu0 = 4e-7 * math.pi; LD = 4 * math.pi * A / D  # 70.0 nm (DERIVED)
BD = D**2 / (2 * Ms * A) + mu0 * Ms              # conical saturation incl. demag, as in Zheng Script 1 (CITED form)
dx, dz = Lx / nx, Lz / nz
x = (np.arange(nx) + 0.5) * dx - Lx / 2; z = (np.arange(nz) + 0.5) * dz - Lz / 2
X, Y, Zc = np.meshgrid(x, x, z, indexing="ij")
# background
if BG == "con":
    T = np.full(X.shape, math.acos(min(B / BD, 1.0))); F = 2 * math.pi * Zc / LD
else:
    T = np.zeros(X.shape); F = np.zeros(X.shape)
# Zheng Script 3 torus: tube radius R0 = LD/2, ring radius R1 = 1.5 LD, centred at z = 0
R0, R1 = 0.5 * LD, 1.5 * LD
rho = np.hypot(X, Y); r1 = np.hypot(R1 - rho, Zc); f1 = np.arctan2(Zc, R1 - rho)
s = -1.0 if os.environ.get("FLIPH") else 1.0
inside = (r1 < R0) & (not os.environ.get("NORING"))  # NORING=1: no ring (string-only control, PHY-118)
T = np.where(inside, math.pi * (1 - r1 / R0), T); F = np.where(inside, np.arctan2(Y, X) - math.pi / 2 - s * f1, F)
# optional skyrmion strings threading the ring (Zheng's observed motif): STR=1 (axis) or 3 (at radius LD, as Script 1); STRH=+-1 Bloch sense
nstr = int(os.environ.get("STR", "0")); sh = float(os.environ.get("STRH", "1"))
cen = [(0.0, 0.0)] if nstr == 1 else [(LD * math.cos(a), LD * math.sin(a)) for a in (0, 2 * math.pi / 3, 4 * math.pi / 3)] if nstr == 3 else []
for (cx, cy) in cen:
    rs = np.hypot(X - cx, Y - cy); ins = rs < R0
    T = np.where(ins, math.pi * (1 - rs / R0), T); F = np.where(ins, np.arctan2(Y - cy, X - cx) + sh * math.pi / 2, F)
m0 = np.stack([np.sin(T) * np.cos(F), np.sin(T) * np.sin(F), np.cos(T)])
def write_ovf(fn, m):
    with open(fn, "w") as f:
        f.write(f"# OOMMF OVF 2.0\n# Segment count: 1\n# Begin: Segment\n# Begin: Header\n# Title: m\n# meshtype: rectangular\n# meshunit: m\n"
                f"# xmin: 0\n# ymin: 0\n# zmin: 0\n# xmax: {Lx}\n# ymax: {Lx}\n# zmax: {Lz}\n# valuedim: 3\n# valuelabels: mx my mz\n# valueunits: 1 1 1\n"
                f"# xbase: {dx/2}\n# ybase: {dx/2}\n# zbase: {dz/2}\n# xnodes: {nx}\n# ynodes: {nx}\n# znodes: {nz}\n# xstepsize: {dx}\n# ystepsize: {dx}\n# zstepsize: {dz}\n"
                f"# End: Header\n# Begin: Data Text\n")
        arr = m.transpose(3, 2, 1, 0).reshape(-1, 3)  # x fastest
        np.savetxt(f, arr, fmt="%.7g")
        f.write("# End: Data Text\n# End: Segment\n")
def read_ovf(fn):
    rows = [l for l in open(fn) if not l.startswith("#") and l.strip()]
    a = np.loadtxt(rows).reshape(nz, nx, nx, 3)
    a = a.transpose(3, 2, 1, 0); return a / np.maximum(np.linalg.norm(a, axis=0), 1e-30)
write_ovf(os.path.join(RUN, "init.ovf"), m0)
dmg = float(os.environ.get("DMG", "0")) * 1e-9
dmi = f"Specify Oxs_DMI_T {{ default_D {D} atlas :atlas D {{ world world {D} }} }}"
if dmg > 0:
    dmi = f"""Specify Oxs_MultiAtlas:atlas2 {{ atlas {{ Oxs_BoxAtlas {{ xrange {{{dmg} {Lx-dmg}}} yrange {{{dmg} {Lx-dmg}}} zrange {{{dmg} {Lz-dmg}}} name core }} }} atlas {{ Oxs_BoxAtlas {{ xrange {{0 {Lx}}} yrange {{0 {Lx}}} zrange {{0 {Lz}}} name skin }} }} }}
Specify Oxs_DMI_T {{ default_D 0 atlas :atlas2 D {{ core core {D} }} }}"""
mif = f"""# MIF 2.1
Specify Oxs_BoxAtlas:atlas {{ xrange {{0 {Lx}}} yrange {{0 {Lx}}} zrange {{0 {Lz}}} name world }}
Specify Oxs_RectangularMesh:mesh {{ cellsize {{{dx} {dx} {dz}}} atlas :atlas }}
Specify Oxs_UniformExchange {{ A {A} }}
{dmi}
Specify Oxs_Demag {{}}
Specify Oxs_FixedZeeman {{ field {{0 0 {B/mu0}}} }}
Specify Oxs_CGEvolve:evolve {{}}
Specify Oxs_MinDriver {{ evolver :evolve stopping_mxHxm 1.0 mesh :mesh Ms {Ms} m0 {{ Oxs_FileVectorField {{ atlas :atlas norm 1 file {RUN}/init.ovf }} }} basename {RUN}/out vector_field_output_format {{text %.7g}} }}
Destination archive mmArchive
Schedule Oxs_MinDriver::Magnetization archive Stage 1
Schedule DataTable archive Stage 1
"""
open(os.path.join(RUN, "run.mif"), "w").write(mif)
t0 = time.time()
p = subprocess.run([OOMMF, "boxsi", "-threads", "1", "-kill", "all", os.path.join(RUN, "run.mif")], cwd=RUN, capture_output=True, text=True, timeout=float(os.environ.get("TMAX", "1500")))
open(os.path.join(RUN, "boxsi.log"), "w").write(p.stdout + p.stderr)
wall = time.time() - t0
outs = sorted(f for f in os.listdir(RUN) if f.startswith("out") and f.endswith(".omf"))
if not outs: print("no output; see", RUN, "boxsi.log"); print((p.stdout + p.stderr)[-1500:]); sys.exit(1)
m = read_ovf(os.path.join(RUN, outs[-1]))
np.save(os.path.join(RUN, "m_final.npy"), m.astype(np.float32))
# --- analysis ---
def hopf_Q(m, mask_r):
    g = [np.gradient(m, d, axis=a) for a, d in ((1, dx), (2, dx), (3, dz))]
    cr = lambda a, b: np.stack([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])
    Fv = np.stack([(m * cr(g[1], g[2])).sum(0), (m * cr(g[2], g[0])).sum(0), (m * cr(g[0], g[1])).sum(0)])
    Fv = Fv * (np.hypot(X, Y) < mask_r)
    P = [2 * nx, 2 * nx, 2 * nz]; Fp = np.zeros((3, *P)); Fp[:, :nx, :nx, :nz] = Fv
    k = [2 * math.pi * np.fft.fftfreq(n, d) for n, d in zip(P, (dx, dx, dz))]
    K = np.stack(np.meshgrid(*k, indexing="ij")); k2 = (K**2).sum(0); k2[0, 0, 0] = 1
    Fh = np.fft.fftn(Fp, axes=(1, 2, 3)); Fh[:, 0, 0, 0] = 0
    Ah = 1j * cr(K, Fh) / k2; Av = np.real(np.fft.ifftn(Ah, axes=(1, 2, 3)))
    return float(-(Av * Fp).sum() * dx * dx * dz / (16 * math.pi**2))
res = dict(tag=TAG, B_mT=B*1e3, bg=BG, nx=nx, nz=nz, Lx_nm=Lx*1e9, Lz_nm=Lz*1e9, dx_nm=dx*1e9, dz_nm=dz*1e9, flip=bool(s < 0), dmg_nm=dmg*1e9, nstr=nstr, strh=sh, wall_s=wall)
for lab, mm in (("init", m0), ("final", m)):
    Qs = {f"Q_mask{int(r*1e9)}": hopf_Q(mm, r) for r in (R1 + 1.5 * R0, 0.45 * Lx)}
    mid = mm[2][:, :, nz // 2]; ring = (np.abs(np.hypot(X, Y)[:, :, nz // 2] - R1) < 2 * R0)
    w = (1 - mm[2]) * (np.hypot(X, Y) < R1 + 2 * R0); Rr = float((w * np.hypot(X, Y)).sum() / max(w.sum(), 1e-9))
    res[lab] = dict(Qs, mz_min=float(mm[2].min()), mz_min_mid_ringzone=float(mid[ring].min()) if ring.any() else None, ring_radius_nm=Rr * 1e9, mz_mean=float(mm[2].mean()))
# radial profile of mz in mid-plane along +x
j0 = nx // 2; res["final"]["mz_mid_profile_x"] = [round(float(v), 3) for v in m[2][nx // 2:, j0, nz // 2]]
res["final"]["mz_center_column"] = [round(float(v), 3) for v in m[2][nx // 2, j0, :]]
tail = [l for l in (p.stdout + p.stderr).splitlines() if l.strip()][-3:]
res["boxsi_tail"] = tail
json.dump(res, open(os.path.join(RUN, "result.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "boxsi_tail"}, indent=1))
