#!/usr/bin/env python3
"""Aggregate /tmp/em checkpoints of emergent_em_test.py into /tmp/em/summary.json (DERIVED)."""
import json, os, glob, numpy as np
import emergent_em_test as E

OUT = E.OUT
TP = 2 * np.pi


def ld(p):
    p = os.path.join(OUT, p)
    return json.load(open(p)) if os.path.exists(p) else None


def fit(x, y):
    A = np.vstack([x, np.ones_like(x)]).T
    c, res, *_ = np.linalg.lstsq(A, y, rcond=None)
    return float(c[0]), float(c[1])


def pair_summary(h):
    d = ld(f"pair2d_h{h}.json")
    if not d: return None
    ds = np.array(d["ds"], float); out = {"done": d.get("done", False), "E_novortex": d["E_novortex"]}
    R = np.array(d["single"]["R"], float)
    out["single_slope_s1"] = fit(np.log(R), np.array(d["single"]["E1"]))[0]
    out["single_slope_s2"] = fit(np.log(R), np.array(d["single"]["E2"]))[0]
    out["single_expected"] = [np.pi, 4 * np.pi]
    for key, Es in d["configs"].items():
        s1, s2 = map(int, key.split(","))
        n = len(Es); m = (ds[:n] >= 6) & (ds[:n] <= 16)
        if m.sum() < 2: continue
        sl = fit(np.log(ds[:n][m]), np.array(Es)[m])[0]
        q2 = -TP * sl / (s1 * s2)
        m2 = (ds[:n] >= 8)
        sl2 = fit(np.log(ds[:n][m2]), np.array(Es)[m2])[0] if m2.sum() >= 2 else None
        out[key] = {"E": Es, "slope_6_16": sl, "slope_8_24": sl2, "slope_expected": -TP * s1 * s2,
                    "q2_per_unit": q2, "q2_expected_4pi2n0": 4 * np.pi ** 2}
    return out


def tracks(rec, tmin=0.0):
    """Link vortices frame to frame by nearest neighbour (same sign)."""
    first = [r for r in rec if r["t"] >= tmin]
    if not first or not first[0]["vort"]: return []
    tr = [[(first[0]["t"], v[0], v[1], v[2])] for v in first[0]["vort"]]
    for r in first[1:]:
        for T in tr:
            last = T[-1]
            c = [v for v in r["vort"] if v[2] == last[3]]
            if not c: continue
            dd = [np.hypot(v[0] - last[1], v[1] - last[2]) for v in c]
            i = int(np.argmin(dd))
            if dd[i] < 3.0:
                T.append((r["t"], c[i][0], c[i][1], c[i][2]))
    return tr


def dyn_summary(h):
    d = ld(f"dyn2d_h{h}.json")
    if not d: return None
    out = {"done": d.get("done", False)}
    for nm, run in d["runs"].items():
        rec = run["rec"]; L = run["L"]; o = {}
        o["nvort_t"] = [[r["t"], len(r["vort"])] for r in rec[::5]]
        o["E_start"] = {k: rec[0][k] for k in ("Einc", "Ecomp", "Eq", "Eint")}
        o["E_end"] = {k: rec[-1][k] for k in ("Einc", "Ecomp", "Eq", "Eint")}
        tr = tracks(rec, 5.0)
        if nm.startswith("dipole") and len(tr) == 2:
            vel = []; pos = []
            for T in tr:
                a = np.array(T); m = a[:, 0] <= rec[-1]["t"]
                vel.append([fit(a[m, 0], a[m, 1])[0], fit(a[m, 0], a[m, 2])[0]])
                pos.append([a[:, 1].mean(), a[:, 2].mean()])
            sg = [T[0][3] for T in tr]
            vp = E.pv_velocity(pos, sg, L) + np.array(run["vb"])
            sep = [np.hypot(tr[0][i][1] - tr[1][i][1], tr[0][i][2] - tr[1][i][2]) for i in range(min(len(tr[0]), len(tr[1])))]
            o.update(vel_meas=np.array(vel).mean(0).tolist(), vel_pointvortex=vp.mean(0).tolist(),
                     speed_ratio=float(np.linalg.norm(np.array(vel).mean(0)) / np.linalg.norm(vp.mean(0))),
                     sep_start=sep[0], sep_end=sep[-1], vb=run["vb"])
        if nm.startswith("like") and len(tr) >= 2:
            c = [T for T in tr if abs(T[0][2]) < L / 4]
            if len(c) == 2:
                n = min(len(c[0]), len(c[1]))
                t = np.array([c[0][i][0] for i in range(n)])
                dx = np.array([c[1][i][1] - c[0][i][1] for i in range(n)]); dy = np.array([c[1][i][2] - c[0][i][2] for i in range(n)])
                dx = (dx + L / 2) % L - L / 2; dy = (dy + L / 2) % L - L / 2
                ang = np.unwrap(np.arctan2(dy, dx)); sep = np.hypot(dx, dy)
                Om = fit(t, ang)[0]
                # point-vortex prediction from all 4 tracked vortices at each frame
                preds = []
                allv = tr
                for i in range(n):
                    try:
                        pos = [(T[i][1], T[i][2]) for T in allv]; sg = [T[i][3] for T in allv]
                    except IndexError:
                        break
                    v = E.pv_velocity(pos, sg, L)
                    ic = [allv.index(c[0]), allv.index(c[1])]
                    rel = v[ic[1]] - v[ic[0]]; rr = np.array([dx[i], dy[i]])
                    preds.append((rr[0] * rel[1] - rr[1] * rel[0]) / (rr @ rr))
                o.update(Omega_meas=Om, Omega_pointvortex=float(np.mean(preds)), Omega_ratio=Om / float(np.mean(preds)),
                         Omega_isolated_2_over_d2=2 / sep.mean() ** 2, sep_mean=float(sep.mean()), sep_drift=float(sep[-1] - sep[0]))
        out[nm] = o
    for base in ("par", "perp"):
        a = out.get("dipole_d8", {}); b = out.get(f"dipole_d8_vb_{base}", {})
        if "vel_meas" in a and "vel_meas" in b:
            dv = np.array(b["vel_meas"]) - np.array(a["vel_meas"]); vb = np.array(b["vb"])
            out[f"drift_{base}"] = {"dv": dv.tolist(), "vb": vb.tolist(), "ratio_along_vb": float(dv @ vb / (vb @ vb)),
                                    "perp_component": float(np.linalg.norm(dv - (dv @ vb / (vb @ vb)) * vb))}
    return out


def URG(R): return (np.log(8 * R) - 0.615) / (2 * R)


def ring_track(rec):
    t = []; R = []; z = []
    for r in rec:
        v = r["vort"]
        p = [q for q in v if q[0] > 0]; m = [q for q in v if q[0] < 0]
        if len(p) != 1 or len(m) != 1: continue
        t.append(r["t"]); R.append(0.5 * (p[0][0] - m[0][0])); z.append(0.5 * (p[0][1] + m[0][1]))
    return np.array(t), np.array(R), np.array(z)


def ring_summary():
    out = {}
    for f in sorted(glob.glob(os.path.join(OUT, "ring3d_h*_R*.json"))):
        d = json.load(open(f)); L = d["L"]
        t, R, z = ring_track(d["rec"])
        if len(t) < 6: continue
        z = np.unwrap(z * TP / L) * L / TP
        m = t >= 4.0
        if m.sum() < 4: continue
        U = fit(t[m], z[m])[0]; Rm = float(R[m].mean())
        v0 = TP * np.pi * Rm ** 2 / L ** 3
        o = {"done": d.get("done", False), "t_end": float(t[-1]), "R_mean": Rm, "R_drift": float(R[m][-1] - R[m][0]),
             "U_meas": U, "U_RG": URG(Rm), "ratio_RG": abs(U) / URG(Rm), "v0_counterflow": v0,
             "ratio_RG_minus_v0": abs(U) / (URG(Rm) - v0)}
        # axis far field at t=4
        ax = [r for r in d["rec"] if "axis_jTz" in r]
        if ax:
            r = ax[min(1, len(ax) - 1)]
            x = np.array(d["x"]); vz = np.array(r["axis_jTz"]) * np.sign(U)
            iz = np.argmin(np.abs(z - np.interp(r["t"], t, z))) if False else None
            zc = float(np.interp(r["t"], t, z)); zc = (zc + L / 2) % L - L / 2
            dz = (x - zc + L / 2) % L - L / 2
            G = TP
            pred = sum(G * Rm ** 2 / (2 * (Rm ** 2 + (dz + n * L) ** 2) ** 1.5) for n in range(-3, 4)) - v0
            sel = (np.abs(dz) >= 6) & (np.abs(dz) <= 20)
            pos = sel & (vz > 0)
            slope = fit(np.log(np.abs(dz[pos])), np.log(vz[pos]))[0] if pos.sum() > 4 else None
            sbs = fit(np.log(np.abs(dz[pos])), np.log(pred[pos]))[0] if pos.sum() > 4 else None
            far = (np.abs(dz) >= 12) & (np.abs(dz) <= 20)
            o["axis_far_rel_err_median_12_20"] = float(np.median(np.abs(vz[far] - pred[far]) / np.abs(pred[far])))
            o["axis"] = {"t": r["t"], "loglog_slope_BS_same_points": sbs, "dz": dz[sel].tolist(), "vz_meas": vz[sel].tolist(), "vz_BS": pred[sel].tolist(),
                         "loglog_slope_6_20": slope,
                         "rel_err_median": float(np.median(np.abs(vz[sel] - pred[sel]) / np.abs(pred[sel])))}
        out[os.path.basename(f)[:-5]] = o
    return out


def bs_ring(a, zj, r, z, Gam, n=2048):
    ph = (np.arange(n) + 0.5) * TP / n
    lx, ly = a * np.cos(ph), a * np.sin(ph)
    dlx, dly = -a * np.sin(ph) * TP / n, a * np.cos(ph) * TP / n
    Rx, Ry, Rz = r - lx, -ly, z - zj
    d3 = (Rx ** 2 + Ry ** 2 + Rz ** 2) ** 1.5
    cx = dly * Rz; cz = dlx * Ry - dly * Rx
    return Gam / (4 * np.pi) * np.sum(cx / d3), Gam / (4 * np.pi) * np.sum(cz / d3)


def filament(y0, T, sgn, dt=0.05):
    def f(y):
        R1, z1, R2, z2 = y
        u = []
        for (Ra, za, Rb, zb) in ((R1, z1, R2, z2), (R2, z2, R1, z1)):
            ur, uz = bs_ring(Rb, zb, Ra, za, sgn * TP)
            u += [ur, uz + sgn * URG(Ra)]
        return np.array(u)
    ys = [np.array(y0, float)]; ts = [0.0]
    for i in range(int(T / dt)):
        y = ys[-1]
        k1 = f(y); k2 = f(y + dt / 2 * k1); k3 = f(y + dt / 2 * k2); k4 = f(y + dt * k3)
        ys.append(y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)); ts.append(ts[-1] + dt)
    return np.array(ts), np.array(ys)


def leap_summary():
    out = {}
    for f in sorted(glob.glob(os.path.join(OUT, "leap3d_h*.json"))):
        d = json.load(open(f)); L = d["L"]; rec = d["rec"]
        rows = []
        for r in rec:
            p = sorted([q for q in r["vort"] if q[0] > 0], key=lambda q: q[1])
            if len(p) == 2: rows.append([r["t"], p[0][0], p[0][1], p[1][0], p[1][1]])
        if len(rows) < 10: continue
        a = np.array(rows)
        # label rings by continuity (nearest in (R,z) to previous)
        lab = [a[0, 1:3].copy(), a[0, 3:5].copy()]; traj = [[a[0, 0], *lab[0], *lab[1]]]
        for row in a[1:]:
            p1, p2 = row[1:3], row[3:5]
            if np.hypot(*(p1 - lab[0])) + np.hypot(*(p2 - lab[1])) > np.hypot(*(p2 - lab[0])) + np.hypot(*(p1 - lab[1])):
                p1, p2 = p2, p1
            lab = [p1.copy(), p2.copy()]; traj.append([row[0], *p1, *p2])
        tr = np.array(traj)
        for c in (2, 4):
            tr[:, c] = np.unwrap(tr[:, c] * TP / L) * L / TP
        sgn = np.sign(np.mean(np.diff(tr[:, 2] + tr[:, 4])))
        ts, ys = filament(tr[0, 1:], tr[-1, 0], sgn)
        Yi = np.array([np.interp(tr[:, 0], ts, ys[:, c]) for c in range(4)]).T
        early = tr[:, 0] <= 5.0
        # leading ring = the one further along the direction of motion; a "pass" = order change
        lead_gp = np.sign((tr[:, 2] - tr[:, 4]) * sgn); lead_bs = np.sign((ys[:, 1] - ys[:, 3]) * sgn)
        gp_flip = [(float(tr[i - 1, 0]), float(tr[i, 0])) for i in range(1, len(tr)) if lead_gp[i] != lead_gp[i - 1]]
        bs_flip = [float(ts[i]) for i in range(1, len(ts)) if lead_bs[i] != lead_bs[i - 1]]
        gaps = [(float(tr[i - 1, 0]), float(tr[i, 0])) for i in range(1, len(tr)) if tr[i, 0] - tr[i - 1, 0] > 1.01 * (rec[1]["t"] - rec[0]["t"])]
        out[os.path.basename(f)[:-5]] = {
            "done": d.get("done", False), "t_end": float(tr[-1, 0]), "frames_tracked": int(len(tr)), "frames_total": len(rec),
            "tracking_gaps": gaps,
            "early_t_le_5_max_abs_dR": float(np.max(np.abs(tr[early][:, [1, 3]] - Yi[early][:, [0, 2]]))),
            "early_t_le_5_max_abs_dz": float(np.max(np.abs(tr[early][:, [2, 4]] - Yi[early][:, [1, 3]]))),
            "GP_R_trailing_min": float(min(tr[:, 1].min(), tr[:, 3].min())), "BS_R_min": float(min(ys[:, 0].min(), ys[:, 2].min())),
            "GP_R_max": float(max(tr[:, 1].max(), tr[:, 3].max())), "BS_R_max": float(max(ys[:, 0].max(), ys[:, 2].max())),
            "GP_pass_brackets": gp_flip, "BS_pass_times": bs_flip,
            "GP_traj_every5": tr[::5].tolist(), "BS_at_GP_times_every5": Yi[::5].tolist()}
    return out


def spec_summary():
    out = {}
    for eps in (0.001, 0.01):
        d = ld(f"spec3d_eps{eps}.json")
        if not d: continue
        k = np.array(d["k"]); wm = np.array(d["w_meas"]); wb = np.array(d["w_bog"])
        out[str(eps)] = {"k": d["k"], "w_meas": d["w_meas"], "w_bog": d["w_bog"], "w_neg": d["w_minus_meas"],
                         "max_abs_err": float(np.max(np.abs(wm - wb))), "dw_resolution": d["dw"],
                         "n_peaks_pos": d["n_peaks_pos"], "PT_over_PL_mean": float(np.mean(np.array(d["PT"]) / np.array(d["PL"]))),
                         "PT_over_PL": (np.array(d["PT"]) / np.array(d["PL"])).tolist()}
    if "0.001" in out and "0.01" in out:
        out["ratio_scaling_eps10x"] = out["0.01"]["PT_over_PL_mean"] / out["0.001"]["PT_over_PL_mean"]
    return out


def coupling():
    # 2D: e^2 = 4 pi^2 K (Senthil et al. 1810.05174 eq.15), K = n0 hbar^2/m.  alpha_v,2D := (e^2/2pi)/(m c_s^2)
    #   = 2 pi hbar^2/(m g) = 2 pi / g~   (ASSUMED definition; g~ = m g/hbar^2 dimensionless 2D coupling)
    gt = [0.01, 0.1, 1.0]
    a2 = {str(g): TP / g for g in gt}
    # 3D: alpha_v,3D := (e^2/2pi) xi /(m c_s^2), xi = hbar/sqrt(2 m g n0) => = 4 pi n0 xi^3 = 4pi (8pi)^-1.5 (n0 a^3)^-0.5
    c3 = 4 * np.pi * (8 * np.pi) ** -1.5
    na3 = [1e-6, 1e-4, 1e-2]
    a3 = {str(x): c3 * x ** -0.5 for x in na3}
    return {"alpha2D_of_gtilde": a2, "gtilde_needed_for_1_over_137": TP * 137.035999, "alpha3D_coeff": c3,
            "alpha3D_of_na3": a3, "na3_needed_for_1_over_137": (c3 * 137.035999) ** 2,
            "note": "137.035999 used only to show where the dial would have to sit; not fitted"}


def main():
    s = {"pair2d": {str(h): pair_summary(h) for h in (0.5, 0.25)},
         "dyn2d": {str(h): dyn_summary(h) for h in (0.5, 0.25)},
         "ring3d": ring_summary(), "leap3d": leap_summary(), "spec3d": spec_summary(), "coupling": coupling()}
    E.save("summary.json", s)
    print(json.dumps(s, indent=1, default=float)[:20000])


if __name__ == "__main__":
    main()
