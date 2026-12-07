#!/usr/bin/env python3
"""PHY-116 stage 2: OOMMF RK ringdown of a relaxed FeGe hopfion ring + skyrmion string (from fege_hopfion_oommf.py).
usage: fege_hopfion_oommf_dyn.py <relaxed_run_dir> <kick: rot|oop|ip> <T_ns> [alpha] [tag]
kicks (ASSUMED small-amplitude): rot = rotate in-plane m by 0.05 rad about z; oop = +2 mT z pulse for t < 20 ps; ip = tilt all m by 0.02 rad about y.
Snapshots every DTS (env, default 10 ps) in binary OVF; signals extracted afterwards (ring torus mask, string mask, ring radius, global M)."""
import sys, os, math, json, time, subprocess, numpy as np
RD, KICK, TNS = sys.argv[1], sys.argv[2], float(sys.argv[3]); ALPHA = float(sys.argv[4]) if len(sys.argv) > 4 else 0.005
TAG = sys.argv[5] if len(sys.argv) > 5 else f"dyn_{os.path.basename(RD.rstrip('/'))}_{KICK}"
OOMMF = "/workspace/uft-work/tools/oommf-env/bin/oommf"; RUN = os.path.join(os.environ.get("OUTROOT", "/workspace/uft-work/runs/phy116"), TAG); os.makedirs(RUN, exist_ok=True)
r = json.load(open(os.path.join(RD, "result.json"))); m = np.load(os.path.join(RD, "m_final.npy")).astype(float)
nx, nz = m.shape[1], m.shape[3]; Lx, Lz = r["Lx_nm"] * 1e-9, r["Lz_nm"] * 1e-9; dx, dz = Lx / nx, Lz / nz; B = r["B_mT"] * 1e-3
A, D, Ms = 4.75e-12, 0.853e-3, 384e3; mu0 = 4e-7 * math.pi; gammaG = mu0 * 1.76085962784e11  # CITED Zheng 2023; NIST gamma_e
DTS = float(os.environ.get("DTS", "10e-12")); TOL = os.environ.get("RKTOL", "")
if KICK == "rot":
    c, s = math.cos(0.05), math.sin(0.05); m = np.stack([c * m[0] - s * m[1], s * m[0] + c * m[1], m[2]])
elif KICK == "ip":
    c, s = math.cos(0.02), math.sin(0.02); m = np.stack([c * m[0] + s * m[2], m[1], -s * m[0] + c * m[2]])
def write_ovf(fn, mm):
    with open(fn, "w") as f:
        f.write(f"# OOMMF OVF 2.0\n# Segment count: 1\n# Begin: Segment\n# Begin: Header\n# Title: m\n# meshtype: rectangular\n# meshunit: m\n# xmin: 0\n# ymin: 0\n# zmin: 0\n# xmax: {Lx}\n# ymax: {Lx}\n# zmax: {Lz}\n# valuedim: 3\n# valuelabels: mx my mz\n# valueunits: 1 1 1\n# xbase: {dx/2}\n# ybase: {dx/2}\n# zbase: {dz/2}\n# xnodes: {nx}\n# ynodes: {nx}\n# znodes: {nz}\n# xstepsize: {dx}\n# ystepsize: {dx}\n# zstepsize: {dz}\n# End: Header\n# Begin: Data Text\n")
        np.savetxt(f, mm.transpose(3, 2, 1, 0).reshape(-1, 3), fmt="%.8g"); f.write("# End: Data Text\n# End: Segment\n")
write_ovf(os.path.join(RUN, "init.ovf"), m)
dmg = r.get("dmg_nm", 0) * 1e-9
dmi = f"Specify Oxs_DMI_T {{ default_D {D} atlas :atlas D {{ world world {D} }} }}"
if dmg > 0:
    dmi = f"""Specify Oxs_MultiAtlas:atlas2 {{ atlas {{ Oxs_BoxAtlas {{ xrange {{{dmg} {Lx-dmg}}} yrange {{{dmg} {Lx-dmg}}} zrange {{{dmg} {Lz-dmg}}} name core }} }} atlas {{ Oxs_BoxAtlas {{ xrange {{0 {Lx}}} yrange {{0 {Lx}}} zrange {{0 {Lz}}} name skin }} }} }}
Specify Oxs_DMI_T {{ default_D 0 atlas :atlas2 D {{ core core {D} }} }}"""
Hp = float(os.environ.get("HP_MT", "2")) * 1e-3 / mu0 if KICK == "oop" else 0.0  # pulse amplitude (mT), env HP_MT
tol = f"error_rate {TOL}" if TOL else ""
mif = f"""# MIF 2.1
Specify Oxs_BoxAtlas:atlas {{ xrange {{0 {Lx}}} yrange {{0 {Lx}}} zrange {{0 {Lz}}} name world }}
Specify Oxs_RectangularMesh:mesh {{ cellsize {{{dx} {dx} {dz}}} atlas :atlas }}
Specify Oxs_UniformExchange {{ A {A} }}
{dmi}
Specify Oxs_Demag {{}}
Specify Oxs_FixedZeeman {{ field {{0 0 {B/mu0}}} }}
proc Pulse {{ t }} {{ if {{$t < 20e-12}} {{ return [list 0 0 {Hp} 0 0 0] }} ; return [list 0 0 0 0 0 0] }}
Specify Oxs_ScriptUZeeman {{ script_args total_time script Pulse }}
Specify Oxs_RungeKuttaEvolve:evolve {{ alpha {ALPHA} gamma_G {gammaG} method rkf54 {tol} }}
Specify Oxs_TimeDriver {{ evolver :evolve stopping_time {DTS} stage_count {int(round(TNS*1e-9/DTS))} mesh :mesh Ms {Ms} m0 {{ Oxs_FileVectorField {{ atlas :atlas norm 1 file {RUN}/init.ovf }} }} basename {RUN}/out vector_field_output_format {{binary 4}} }}
Destination archive mmArchive
Schedule Oxs_TimeDriver::Magnetization archive Stage 1
Schedule DataTable archive Stage 1
"""
open(os.path.join(RUN, "run.mif"), "w").write(mif)
t0 = time.time()
if not os.environ.get("ANALYZE_ONLY"):
    p = subprocess.run([OOMMF, "boxsi", "-threads", "1", "-kill", "all", os.path.join(RUN, "run.mif")], cwd=RUN, capture_output=True, text=True)
    open(os.path.join(RUN, "boxsi.log"), "w").write(p.stdout + p.stderr)
wall = time.time() - t0
# ---- signals ----
x = (np.arange(nx) + 0.5) * dx - Lx / 2; zc = (np.arange(nz) + 0.5) * dz - Lz / 2
X, Y, Z = np.meshgrid(x, x, zc, indexing="ij"); rho = np.hypot(X, Y)
m0r = np.load(os.path.join(RD, "m_final.npy")).astype(float)
mid = m0r[2][:, :, nz // 2]; rb = np.arange(40e-9, Lx / 2, dx)
prof = np.array([mid[(rho[:, :, 0] >= a) & (rho[:, :, 0] < a + dx)].mean() for a in rb]); R0 = float(rb[np.argmin(prof)] + dx / 2)
if os.environ.get("R0_NM"): R0 = float(os.environ["R0_NM"]) * 1e-9  # fixed ring-mask radius (PHY-118 control)
ring = np.hypot(rho - R0, Z) < 40e-9; string = rho < 25e-9; zone = (rho > 50e-9) & (np.abs(Z) < 50e-9)
def read_bin(fn):
    raw = open(fn, "rb").read(); i = raw.index(b"# Begin: Data Binary 4\n") + len(b"# Begin: Data Binary 4\n")
    a = np.frombuffer(raw[i + 4:i + 4 + 12 * nx * nx * nz], dtype="<f4").reshape(nz, nx, nx, 3).transpose(3, 2, 1, 0) / Ms
    return a
files = sorted(f for f in os.listdir(RUN) if f.startswith("out") and f.endswith(".omf"))
sig = []
for k, f in enumerate(files):
    a = read_bin(os.path.join(RUN, f)); w = (1 - a[2]) * zone
    sig.append([(k + 1) * DTS, float(a[2][ring].mean()), float(a[2][string].mean()), float((w * rho).sum() / w.sum()), float(a[0].mean()), float(a[1].mean()), float(a[2].mean()),
                float((a[0] * (-Y) + a[1] * X)[ring].mean() / R0)])
json.dump(dict(relaxed=RD, kick=KICK, hp_mT=float(os.environ.get("HP_MT", "2")) if KICK == "oop" else 0.0, alpha=ALPHA, B_mT=B * 1e3, R0_nm=R0 * 1e9, DTS=DTS, rktol=TOL, wall_s=wall, nsnap=len(files),
               cols="t mz_ring mz_string Rring Mx My Mz mphi_ring", sig=sig), open(os.path.join(RUN, "signals.json"), "w"))
print(f"{TAG}: wall {wall:.0f}s, {len(files)} snapshots, R0={R0*1e9:.0f} nm")
