#!/usr/bin/env python3
"""Aggregate /tmp/em2 checkpoints of string_net_photon_test.py into /tmp/em2/summary.json (DERIVED)."""
import json, os, glob, numpy as np
OUT = os.environ.get("EM2_OUT", "/tmp/em2")
TP = 2 * np.pi
BETA_C = 1.0111331   # CITED Arnold-Bunk-Lippert-Schilling hep-lat/0210010, Wilson action, L -> inf
ALPHA_T = 0.19       # CITED same paper (quoting Jersak NPB 499 (1997) 371): alpha_R at the transition


def G_lat(L):
    k = TP * np.arange(L) / L
    KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij")
    den = 4 * (np.sin(KX / 2) ** 2 + np.sin(KY / 2) ** 2 + np.sin(KZ / 2) ** 2); den[0, 0, 0] = np.inf
    G = np.real(np.fft.ifftn(1.0 / den))
    return np.array([G[r, 0, 0] for r in range(L // 2 + 1)])


def jack(samples, f, nb=20):
    n = len(samples) // nb * nb; s = np.array(samples[:n]); bl = s.reshape(nb, -1, *s.shape[1:]).mean(1)
    full = f(s.mean(0)); js = np.array([f(np.delete(bl, i, 0).mean(0)) for i in range(nb)])
    return full, np.sqrt((nb - 1) * np.mean((js - js.mean(0)) ** 2, axis=0))


def lsq(X, y, w):
    Wm = np.diag(w); c = np.linalg.solve(X.T @ Wm @ X, X.T @ Wm @ y); r = y - X @ c
    return c, float(r @ Wm @ r)


def mc_summary(f):
    d = json.load(open(f)); L = d["L"]; beta = d["beta"]; Rm = L // 2
    W = np.array(d["W"])[:, 1:, 1:]          # (n, R, T), R,T = 1..Rm
    n = len(W)
    if n < 100: return None
    out = {"L": L, "beta": beta, "n_meas": n, "done": d.get("done", False), "start": d["start"]}
    out["plaq"], out["plaq_err"] = jack(np.array(d["plaq"])[:, None], lambda m: m[0])
    out["mono"], out["mono_err"] = jack(np.array(d["mono"])[:, None], lambda m: m[0])
    Wm, We = jack(W, lambda m: m)
    out["W"] = Wm.tolist(); out["W_err"] = We.tolist()
    # Creutz ratios chi(R) for R = 2..Rm
    def creutz(m):
        return np.array([-np.log(abs(m[R - 1, R - 1] * m[R - 2, R - 2] / (m[R - 1, R - 2] * m[R - 2, R - 1]))) for R in range(2, Rm + 1)])
    ok_c = [R for R in range(2, Rm + 1) if Wm[R - 1, R - 1] > 3 * We[R - 1, R - 1]]
    c, ce = jack(W, creutz)
    out["creutz"] = {str(R): [float(c[R - 2]), float(ce[R - 2]), R in ok_c] for R in range(2, Rm + 1)}
    # static potential V(R) from T-ratio at the largest T with signal (same T for all R where possible)
    Tuse = None
    for T in range(Rm, 1, -1):
        if all(Wm[R - 1, T - 1] > 4 * We[R - 1, T - 1] for R in range(1, Rm + 1)):
            Tuse = T; break
    Rok = list(range(1, Rm + 1))
    if Tuse is None:
        Tuse = 2; Rok = [R for R in range(1, Rm + 1) if Wm[R - 1, 1] > 4 * We[R - 1, 1]]
    def pot(m): return np.array([np.log(abs(m[R - 1, Tuse - 2] / m[R - 1, Tuse - 1])) for R in Rok])
    V, Ve = jack(W, pot)
    out["V_T"] = Tuse; out["V_R"] = Rok; out["V"] = V.tolist(); out["V_err"] = Ve.tolist()
    G = G_lat(L); g = np.array([4 * np.pi * G[R] for R in Rok]); R = np.array(Rok, float)
    w = 1 / np.maximum(Ve, 1e-6) ** 2
    fits = {}
    if len(Rok) >= 3:
        for nm, X in {"coulomb+linear": np.vstack([np.ones_like(R), -g, R]).T, "coulomb_only": np.vstack([np.ones_like(R), -g]).T,
                      "linear_only": np.vstack([np.ones_like(R), R]).T}.items():
            if X.shape[1] > len(R): continue
            cpar, chi2 = lsq(X, V, w)
            # jackknife errors of parameters
            def pf(m, X=X):
                return lsq(X, pot(m), w)[0]
            _, perr = jack(W, pf)
            fits[nm] = {"params": cpar.tolist(), "errs": perr.tolist(), "chi2": chi2, "dof": len(R) - X.shape[1]}
    # free-exponent test: V = A - c R^-p (R >= 2), scan p (DERIVED). Coulomb in 3+1D: p = 1 (force 1/R^2)
    sel = R >= 2
    if sel.sum() >= 3:
        best = None
        for p in np.arange(0.2, 3.01, 0.01):
            X = np.vstack([np.ones(sel.sum()), -R[sel] ** -p]).T
            cpar, chi2 = lsq(X, V[sel], w[sel])
            if best is None or chi2 < best[1]: best = (float(p), chi2, cpar.tolist())
        out["power_fit"] = {"p_best": best[0], "chi2": best[1], "params": best[2]}
    out["fits"] = fits
    out["alpha_bare"] = 1 / (4 * np.pi * beta)
    out["phase_expected"] = "coulomb" if beta > BETA_C else "confined"
    return out


def rt_summary(f):
    d = json.load(open(f)); m = d["modes"]
    rows = []
    for r in m:
        tp = r["trans_y_power"] + r["trans_z_power"]
        rows.append({"k": r["k"], "omega_lat": r["omega_lat"], "peak_y": r["trans_y_peak"], "peak_z": r["trans_z_peak"],
                     "long_power_frac": r["long_x_power"] / (tp + r["long_x_power"]),
                     "y_over_z_power": r["trans_y_power"] / r["trans_z_power"]})
    errs = [max(abs(x["peak_y"] - x["omega_lat"]), abs(x["peak_z"] - x["omega_lat"])) for x in rows]
    k = np.array([x["k"] for x in rows]); wy = np.array([0.5 * (x["peak_y"] + x["peak_z"]) for x in rows])
    small = k < 0.8
    slope = float(np.polyfit(k[small], wy[small], 1)[0]) if small.sum() >= 2 else None
    return {"N": d["N"], "amp": d["amp"], "dw": d["dw"], "gauss_start": d["gauss_max_start"], "gauss_end": d["gauss_max_end"],
            "max_peak_err": float(max(errs)), "max_long_power_frac": float(max(x["long_power_frac"] for x in rows)),
            "smallk_slope_c": slope, "monopole_density_t": d["monopole_density_t"], "rows": rows}


def main():
    s = {"mc": {}, "realtime": {}, "beta_c_cited": BETA_C, "alpha_T_cited": ALPHA_T}
    for f in sorted(glob.glob(os.path.join(OUT, "mc_L*_b*.json"))):
        r = mc_summary(f)
        if r: s["mc"][os.path.basename(f)[:-5]] = r
    for f in sorted(glob.glob(os.path.join(OUT, "realtime_*.json"))):
        s["realtime"][os.path.basename(f)[:-5]] = rt_summary(f)
    p = os.path.join(OUT, "linear.json")
    if os.path.exists(p): s["linear"] = {k: v for k, v in json.load(open(p)).items() if k != "modes"}
    json.dump(s, open(os.path.join(OUT, "summary.json"), "w"), default=float, indent=1)
    return s


if __name__ == "__main__":
    s = main()
    for k, r in s["mc"].items():
        fc = r["fits"].get("coulomb+linear", {}); fo = r["fits"].get("coulomb_only", {}); fl = r["fits"].get("linear_only", {})
        print(k, r["n_meas"], "plaq %.4f(%d)" % (r["plaq"], r["plaq_err"] * 1e4), "mono %.4f(%.4f)" % (r["mono"], r["mono_err"]),
              "T", r["V_T"], "creutz", {R: (round(v[0], 4), round(v[1], 4), v[2]) for R, v in r["creutz"].items()})
        for nm, ff in r["fits"].items():
            print("   ", nm, np.round(ff["params"], 4), np.round(ff["errs"], 4), "chi2/dof %.1f/%d" % (ff["chi2"], ff["dof"]))
        print("    alpha_bare %.4f" % r["alpha_bare"], "V", np.round(r["V"], 4), np.round(r["V_err"], 4))
    for k, r in s["realtime"].items():
        print(k, {kk: v for kk, v in r.items() if kk != "rows"})
    print(s.get("linear"))
