#!/usr/bin/env python3
"""Report for combined_medium_test.py (PHY-70). Reads /tmp/em3/*.json, prints tables, writes /tmp/em3/summary.json."""
import json, glob, os, numpy as np
D = os.environ.get("EM3_OUT", "/tmp/em3"); TP = 2 * np.pi
from combined_medium_test import G_lat3
summ = {}

def bog(k, g, n0=1.0, kb=0.0):
    e = 2 * np.sin(k / 2) ** 2 * np.cos(kb)
    return np.sqrt(e * (e + 2 * g * n0))

print("=== Q1/Q2 cones (lowest k modes) ===")
for f in sorted(glob.glob(D + "/cones_*.json")):
    d = json.load(open(f)); kb = TP * d["flow_m"] / d["N"]; v = np.sin(kb); rows = []
    for m in d["modes"]:
        k = m["k"]
        if m["field"] == "sound":
            p0 = bog(k, d["g"], 1.0, kb); dop = v * np.sin(k)
            p0 = np.sqrt(p0 ** 2 + d['q'] ** 2 / d['eps0'])   # charged: longitudinal plasmon (Anderson-Higgs)
            pred = (p0 + dop, p0 - dop)
        else:
            c2 = d["kappa0"] / d["eps0"]; w = np.sqrt(c2 * 4 * np.sin(k / 2) ** 2 + d["q"] ** 2 / d["eps0"])
            pred = (w, w)
        meas = sorted([m["w_plus"], m["w_minus"]], reverse=True)
        rows.append((m["field"], m["m"], k, meas[0], meas[1], max(pred), min(pred)))
    ks = [r for r in rows if r[1] == 1]
    ws = [r for r in ks if r[0] == "sound"][0]; wg = [r for r in ks if r[0] == "photon"][0]
    tag = os.path.basename(f)[6:-5]
    print(f"\n{tag}: g={d['g']} kappa0={d['kappa0']} p={d['p']} q={d['q']} v_flow={v:.4f} dw={d['dw']:.4f} gauss {d['gauss_dev_start']:.1e}->{d['gauss_dev_end']:.1e}")
    print("  field m  k      w_hi_meas w_lo_meas  w_hi_pred w_lo_pred")
    for r in rows: print(f"  {r[0]:6s} {r[1]} {r[2]:.4f} {r[3]:.4f} {r[4]:.4f}   {r[5]:.4f} {r[6]:.4f}")
    # phase velocities at lowest k
    s_split = (ws[3] - ws[4]) / ws[2]; g_split = (wg[3] - wg[4]) / wg[2]
    summ[tag] = {"N": d["N"], "g": d["g"], "kappa0": d["kappa0"], "p": d["p"], "q": d["q"], "v_flow": v,
                 "cs_meas_k1": (ws[3] + ws[4]) / 2 / ws[2], "cg_meas_k1": (wg[3] + wg[4]) / 2 / wg[2],
                 "sound_split_over_k": s_split, "photon_split_over_k": g_split,
                 "pred_sound_split": 2 * v * np.sin(ws[2]) / ws[2], "rows": rows,
                 "photon_w_k1_meas": (wg[3] + wg[4]) / 2, "photon_w_k1_pred": wg[5]}
    print(f"  lowest k: c_s(meas)={summ[tag]['cs_meas_k1']:.4f} c_g(meas)={summ[tag]['cg_meas_k1']:.4f} ratio={summ[tag]['cg_meas_k1']/summ[tag]['cs_meas_k1']:.4f}; "
          f"sound +/- split/k={s_split:.4f} (pred {summ[tag]['pred_sound_split']:.4f}); photon split/k={g_split:.4f}")

print("\n=== Q2 slab (density dip) ===")
for f in sorted(glob.glob(D + "/slab_*.json")):
    d = json.load(open(f)); tag = os.path.basename(f)[:-5]
    print(f"{tag}: n_min={d['n_min']:.3f}  delay_sound={d['delay_sound']:.3f} (WKB {d['wkb_delay_sound']:.3f}, ratio {d['delay_sound']/d['wkb_delay_sound']:.3f})  "
          f"delay_photon={d['delay_photon']:.3f} (WKB {d['wkb_delay_photon']:.3f})  t_flat s/g={d['t_flat_sound']:.2f}/{d['t_flat_photon']:.2f} L={d['L']}")
    summ[tag] = d

print("\n=== Q3 defects ===")
for f in sorted(glob.glob(D + "/defects_N*.json")):
    d = json.load(open(f)); N = d["N"]; G = G_lat3(N); out = {}
    ds = np.array([int(k) for k, v in d["coulomb"].items() if v["n_mono"] == 2])
    E = np.array([d["coulomb"][str(k)]["E"] for k in ds])
    X = np.stack([np.ones_like(ds, float), -(G[ds % N, 0, 0]) + ds ** 2 / (2 * N ** 3)], 1)
    cf, res_, *_ = np.linalg.lstsq(X, E, rcond=None); rmsC = np.sqrt(np.mean((X @ cf - E) ** 2))
    XL = np.stack([np.ones_like(ds, float), ds], 1); cl, *_ = np.linalg.lstsq(XL, E, rcond=None); rmsL = np.sqrt(np.mean((XL @ cl - E) ** 2))
    out["compact_coulomb_fit"] = {"E_inf_like": cf[0], "b": cf[1], "b_over_4pi2": cf[1] / (4 * np.pi ** 2), "rms": rmsC, "lin_slope": cl[1], "lin_rms": rmsL, "d": ds.tolist(), "E": E.tolist(),
                                  "annihilated_d": [int(k) for k, v in d["coulomb"].items() if v["n_mono"] != 2]}
    print(f"N={N} compact q=0: E(d) d={ds.tolist()} E={np.round(E,3).tolist()}")
    print(f"   Coulomb fit b={cf[1]:.3f} (b/4pi^2 = kappa_eff = {cf[1]/(4*np.pi**2):.4f}) rms={rmsC:.4f}; linear fit slope={cl[1]:.4f} rms={rmsL:.4f}; annihilated at d={out['compact_coulomb_fit']['annihilated_d']}")
    E_half = cf[0] - cf[1] * G[0, 0, 0]
    out["self_energy_per_monopole_est"] = float((cf[0]) / 2)
    for qk in [k for k in d["higgs"] if k.startswith("quad")]:
        hd = d["higgs"][qk]; dd = np.array([int(k) for k in hd]); EE = np.array([hd[str(k)] for k in dd])
        sel = dd >= 3
        sl, ic = np.polyfit(dd[sel], EE[sel], 1); rms = np.sqrt(np.mean((np.polyval([sl, ic], dd[sel]) - EE[sel]) ** 2))
        Xq = np.stack([np.ones_like(dd, float), -(G[dd % N, 0, 0]) + dd ** 2 / (2 * N ** 3)], 1); cq, *_ = np.linalg.lstsq(Xq, EE, rcond=None)
        rq = np.sqrt(np.mean((Xq @ cq - EE) ** 2))
        out[qk] = {"sigma_lin": sl, "lin_rms": rms, "coul_b": cq[1], "coul_rms": rq, "E": EE.tolist()}
        print(f"   {qk}: linear slope sigma={sl:.4f} rms={rms:.4f} | Coulomb-form b={cq[1]:.3f} rms={rq:.4f}")
    cq1 = d["higgs"].get("compact_q1", {})
    out["compact_q1_surviving"] = {k: v["n_mono"] for k, v in cq1.items()}
    print(f"   compact + charged London condensate q=1: monopoles surviving relaxation per d: {out['compact_q1_surviving']}")
    pin = d["pin"]; out["pin"] = {"E_on_core": pin["on_core"]["E_with_vortex"], "E_far": pin["far"]["E_with_vortex"], "E_uniform": pin["on_core"]["E_uniform"],
                                  "binding": pin["far"]["E_with_vortex"] - pin["on_core"]["E_with_vortex"]}
    print(f"   pinning (kappa = kappa0 n_vortex): E(on core)={out['pin']['E_on_core']:.3f} E(far)={out['pin']['E_far']:.3f} uniform={out['pin']['E_uniform']:.3f} binding={out['pin']['binding']:.3f}")
    hh = d.get("hedgehog", {})
    if not hh: summ[f"defects_N{N}"] = out; continue
    R = np.array([int(k) for k in hh]); EH = np.array([hh[str(k)]["E"] for k in R]); sh, ih = np.polyfit(R, EH, 1)
    out["hedgehog"] = {"R": R.tolist(), "E": EH.tolist(), "slope": sh, "continuum_slope_4pi": 4 * np.pi}
    print(f"   hedgehog O(3): E(R) R={R.tolist()} E={np.round(EH,2).tolist()} slope={sh:.3f} (continuum 4pi={4*np.pi:.3f}) -> linearly divergent")
    summ[f"defects_N{N}"] = out
json.dump(summ, open(D + "/summary.json", "w"), default=float, indent=1)
