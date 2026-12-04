#!/usr/bin/env python3
"""Report for stage 4 (PHY-71): reads /tmp/em4/*.json|npy, prints tables, writes /tmp/em4/summary.json."""
import json, glob, os, numpy as np
D = os.environ.get("EM4_OUT", "/tmp/em4"); TP = 2 * np.pi; summ = {}
L = lambda f: json.load(open(f))

print("=== A1: dual 2-form + vortex-string condensate (Stueckelberg), lowest k along x ===")
for f in sorted(glob.glob(D + "/stueck_N*.json")):
    d = L(f); N = d["N"]
    for s in d["scans"]:
        r0 = [r for r in s["rows"] if r["dir"][1] == 0][0]; k = r0["k"]; K = 2 * np.sin(k / 2)
        w = np.array(r0["omega"]); phys = w[3:]       # 3 gauge directions (exact zeros, null check below)
        a, b, M2, U = s["alpha"], s["beta"], s["M2"], s["U"]
        predT = np.sqrt(M2 * (a + U * K * K)); predL = np.sqrt(a * (b * K * K + M2))
        gn = max(r["gauge_null"] for r in s["rows"])
        print(f"N={N} alpha={a} beta={b} M2={M2} U={U}: physical omega(k={k:.3f}) = {np.round(phys,4).tolist()}  "
              f"pred T={predT:.4f} (x2), L={predL:.4f}; gap_T=sqrt(alpha M2)={np.sqrt(a*M2):.4f}; c_s=sqrt(alpha beta)={np.sqrt(a*b):.4f}; "
              f"c_T(k>>gap)=sqrt(U M2)={np.sqrt(U*M2):.4f}; gauge-null {gn:.0e}")
        summ[f"stueck_N{N}_{a}_{b}_{M2}_{U}"] = {"phys": phys.tolist(), "predT": predT, "predL": predL}

print("\n=== A2: 2D GP vortex lattice modes (Baym cond-mat/0305294 formulas, C2 = n Omega/8, C1 = -C2) ===")
for f in sorted(glob.glob(D + "/vl_*_info.json")):
    info = L(f); tag = os.path.basename(f)[3:-10]
    if not os.path.exists(D + f"/vl_{tag}_rec.npy"): print(tag, "no record yet"); continue
    rec = np.load(D + f"/vl_{tag}_rec.npy", allow_pickle=True).item()
    dt = info.get("dt_rec", 5 * (0.2 if "_g" in tag else 0.1))
    info["T_analysed"] = len(rec["nx"]) * dt; info["partial"] = not info.get("done", False)
    Om = info["Omega"]; n = info["n_mean"]
    import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fluid_vortex_photon_test as fv
    parts = tag.split("_"); nc = int(parts[0][2:]); a = int(parts[1][1:]); gg = float(parts[2][1:]) if len(parts) > 2 else 1.0; vl = fv.VL(nc, a, gg); psi = np.load(D + f"/vl_{tag}_ground.npy")
    dens = np.abs(psi) ** 2; bfac = float(np.mean(dens ** 2) / np.mean(dens) ** 2); s2 = vl.g * n * bfac   # CITED Baym fn.24: m s^2 = g n b
    P = np.argwhere(vl.vort_count(psi) > 0) + 0.5
    G1 = np.array([TP * nc / vl.Lx, -TP * round(vl.Ly / (a * np.sqrt(3))) / vl.Ly]); G2 = np.array([0.0, TP * round(2 * vl.Ly / (a * np.sqrt(3))) / vl.Ly])
    info["SG_over_Nv"] = [round(float(abs(np.exp(1j * P @ q).sum()) ** 2 / len(P) ** 2), 3) for q in (G1, G2, G1 + G2)]
    info["b"] = bfac; info["s2"] = s2
    print(f"{tag}: Lx={info['Lx']} Ly={info['Ly']} Nv={info['Nv']} Omega={Om:.4f} n={n:.3f} vortices +{info['n_vort_plus']}/-{info['n_vort_minus']} "
          f"S(G)/Nv^2={info.get('SG_over_Nv')} b={info['b']:.3f} s2={s2:.4f} T_analysed={info['T_analysed']:.0f} partial={info['partial']}")
    out = []
    for ax, Lk in (("x", info["Lx"]), ("y", info["Ly"])):
        nn = rec["n" + ax]; jl = rec["jx" + ax] if ax == "x" else rec["jy" + ax]; jt = rec["jy" + ax] if ax == "x" else rec["jx" + ax]
        nt = len(nn); w = TP * np.fft.fftfreq(nt, d=dt); win = np.hanning(nt)[:, None]; pos = w > 0
        sp = {nm: np.abs(np.fft.fft((x - x.mean(0)) * win, axis=0)) ** 2 for nm, x in (("n", nn), ("jL", jl), ("jT", jt))}
        for im, m in enumerate([1, 2, 3, 4]):
            k = TP * m / Lk
            wI = np.sqrt(4 * Om ** 2 + s2 * k * k); wT = np.sqrt((Om / 4) * s2 * k ** 4 / (4 * Om ** 2 + s2 * k * k))
            row = {"ax": ax, "m": m, "k": k, "pred_inertial": wI, "pred_tkachenko": wT}
            for nm in ("n", "jL", "jT"):
                s_ = sp[nm][:, im]
                lo = pos & (w > 4 * w[1]) & (w < 0.6 * Om); hi = pos & (w > 1.5 * Om) & (w < 8 * Om)
                row[nm + "_low"] = float(w[lo][np.argmax(s_[lo])]); row[nm + "_high"] = float(w[hi][np.argmax(s_[hi])])
                row[nm + "_Plow_over_Phigh"] = float(s_[lo].max() / s_[hi].max())
            out.append(row)
            print(f"  k||{ax} m={m} k={k:.4f}: inertial pred {wI:.4f} | n {row['n_high']:.4f} jL {row['jL_high']:.4f} jT {row['jT_high']:.4f} ;"
                  f" Tkachenko pred {wT:.5f} | jT {row['jT_low']:.5f} n {row['n_low']:.5f} (P_low/P_high jT {row['jT_Plow_over_Phigh']:.2g})  dw={w[1]:.5f}")
    summ["vl_" + tag] = {"info": info, "rows": out}

print("\n=== B1: rank-2 U(1) lattice spectra (Pretko 1606.08857 table; Gu-Wen 0907.1203; Xu cond-mat/0602443) ===")
for f in sorted(glob.glob(D + "/rank2_N*.json")):
    d = L(f)
    for nm, t in d["theories"].items():
        k, w = t["disp_x"]["rows"][0]; K = 2 * np.sin(k / 2)
        print(f"N={d['N']} {nm:9s}: comps {t['dim']} physical {t['n_physical']} extra-zero {t['max_extra_zero_modes']} gauge-null {t['gauge_null_max']:.0e} "
              f"exponent {np.round(t['disp_x']['exponent'],4).tolist()} helicities(k||z) {[(round(g['omega']/K**round(t['disp_x']['exponent'][0]),4), [round(h,3) for h in g['h']]) for g in t['helicity_kz']]}")
    summ[f"rank2_N{d['N']}"] = d

print("\n=== B2: background-field test (compact U(1), equal energy density) ===")
for f in sorted(glob.glob(D + "/biref_N*.json")):
    d = L(f); v = d["runs"]["vacuum"]
    for lab in ("Bbg", "Ebg"):
        r = d["runs"][lab]
        print(f"N={d['N']} {lab}: B0={d['B0']:.4f} E0={d['E0']:.4f} u={d['u_B']:.4f}  c(A_y)/c0 = {np.round(np.array(r['Ay'])/np.array(v['Ay']),5).tolist()} "
              f"c(A_z)/c0 = {np.round(np.array(r['Az'])/np.array(v['Az']),5).tolist()}  (pred A_y in B: sqrt(cos B0) = {d['pred']['Ay_Bbg_factor']:.5f})")
    summ[f"biref_N{d['N']}"] = d

print("\n=== B3: inhomogeneous medium: self-energy shifts at the centre of a Gaussian profile (amp 0.3) ===")
for f in sorted(glob.glob(D + "/medium_N*.json")):
    d = L(f)
    for lab, v in d["cases"].items():
        print(f"N={d['N']} {lab:32s} charge {v['charge_shift']:+.4f}  monopole {v['monopole_shift']:+.4f}  photon index {v['index_shift']:+.4f}")
    summ[f"medium_N{d['N']}"] = d

print("\n=== B4: self-sourced index around a compact monopole: dkappa/kappa = <cos B> - 1 ===")
for f in sorted(glob.glob(D + "/monoindex_N*.json")):
    d = L(f)
    print(f"N={d['N']} power fit {d.get('power_fit'):.3f} (continuum -4); bins " + "; ".join(f"r={b['r_mid']:.2f}: {b['dkappa_over_kappa_mean']:.2e} (est {b['continuum_est']:.2e})" for b in d["bins"]))
    summ[f"monoindex_N{d['N']}"] = d
json.dump(summ, open(D + "/summary.json", "w"), default=float, indent=1)
