"""PHY-130: decoherence-diffusion window for postquantum classical gravity (PRELIMINARY).
All inputs CITED from sources fetched 2026-12-08 (see prereg) or DERIVED from them.
Run from docs/chatgpt/."""
import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
G, c = 6.674e-11, 2.998e8
DA = 1.66054e-27
# --- Floors ---
ossw = dict(M=1e-24, tau=0.1, s=1e-9, dx=1e-7)                            # OSSW23
p26 = dict(M=172e3*DA, tau=2*0.983/160, s=8e-9, dx=133e-9, N=172e3/22.99)  # P26
op25 = dict(M=1.15e-24, N=430, tau=0.1, d=2.7e-7)                          # OP25
def floorsA(e):
    V = e["s"]**2*e["dx"]; R = V**(1/3)
    return dict(A1=e["M"]**2*e["tau"]/V, A2=e["M"]*e["tau"], A3=e["M"]**2*e["tau"]/R)
def floorB(M, N, tau, d):
    return 2*G**2*N**(2/3)*M**2*tau/(c**3*d**3)
fA_ossw, fA_p26 = floorsA(ossw), floorsA(p26)
fB_op25_abs = floorB(op25["M"], op25["N"], op25["tau"], op25["d"])
fB_p26_abs = floorB(p26["M"], p26["N"], p26["tau"], p26["dx"])
ratio = fB_p26_abs/fB_op25_abs
fB_p26_anch = 1e-71*ratio
# --- Ceilings ---
FOM_cav = 1e14
FOM = {"Gisler22 (direct, primary)": 2.98e-1, "LISA PF Armano18 (differential)": 1.78e-5,
       "Asenbaum17 atom interf. (differential)": 2.41e-11}
baseA = dict(A1=1e-41, A2=1e-1, A3=1e-9)
ceilB = {"B1 scalar, full positivity (LVK)": 1.3e-66, "B2 scalar, transverse only (LPF)": 1.0e-55,
         "B3 tensor (LVK uniform)": 3.3e-67}
rows = []
def add(ver, ceil_name, ceil, fl_name, fl):
    m = np.log10(ceil/fl); rows.append(dict(version=ver, ceiling=ceil_name, ceil=ceil, floor=fl_name, flo=fl,
        margin=round(float(m),2), verdict="PASS" if m > 0 else "FAIL"))
for k in ["A1","A2","A3"]:
    add(k, "OSSW23 Cavendish (repro)", baseA[k], "OSSW23 fullerene", fA_ossw[k])
    for fn, f in FOM.items():
        ce = baseA[k]*f/FOM_cav
        add(k, fn, ce, "OSSW23 fullerene", fA_ossw[k]); add(k, fn, ce, "P26 Na cluster", fA_p26[k])
for cn, ce in ceilB.items():
    add(cn.split()[0], cn, ce, "OP25 (cited 1e-71)", 1e-71)
    add(cn.split()[0], cn, ce, "P26 anchored (primary)", fB_p26_anch)
    add(cn.split()[0], cn, ce, "P26 printed-formula abs", fB_p26_abs)
out = dict(floorsA_ossw=fA_ossw, floorsA_p26=fA_p26, fB_op25_abs=fB_op25_abs, fB_p26_abs=fB_p26_abs,
           ratio=ratio, fB_p26_anchored=fB_p26_anch, tau_p26=p26["tau"], N_p26=p26["N"], M_p26=p26["M"], rows=rows)
json.dump(out, open("/workspace/uft-work/runs/phy130/results.json","w"), indent=1, default=float)
for r in rows: print(f'{r["version"]:3s} {r["ceiling"][:40]:40s} {r["ceil"]:.2e} | {r["floor"][:26]:26s} {r["flo"]:.2e} | {r["margin"]:+6.2f} {r["verdict"]}')
print({k: (f"{v:.3e}" if isinstance(v,float) else v) for k,v in out.items() if k!="rows"})
# --- Plot ---
fig, axs = plt.subplots(1, 4, figsize=(16, 5.6))
panels = [("A2", "A2 ultra-local discrete\n(l_P^3/m_P) D2 [kg s]"), ("A3", "A3 non-local continuous (DP)\nl_P^2 D2 [kg^2 s m^-1]"),
          ("A1", "A1 ultra-local continuous\nD2 [kg^2 s m^-3]"), ("B", "B relativistic SVT (OS26)\ndimensionless D2")]
for ax, (k, title) in zip(axs, panels):
    if k == "B":
        ceils = list(ceilB.items())
        floors = [("OP25 floor (cited)", 1e-71), ("P26 floor, anchored (primary)", fB_p26_anch), ("P26 floor, printed formula", fB_p26_abs)]
        prim_c, prim_f = ceilB["B1 scalar, full positivity (LVK)"], fB_p26_anch
    else:
        ceils = [("Cavendish (OSSW23)", baseA[k])] + [(n, baseA[k]*f/FOM_cav) for n, f in FOM.items()]
        floors = [("fullerene floor (OSSW23)", fA_ossw[k]), ("Na-cluster floor (P26)", fA_p26[k])]
        prim_c, prim_f = baseA[k]*FOM["Gisler22 (direct, primary)"]/FOM_cav, fA_p26[k]
    allv = [np.log10(v) for _, v in ceils+floors]; lo, hi = min(allv)-3, max(allv)+3
    ax.axhspan(max(np.log10(prim_c), lo), hi, color="red", alpha=0.12)
    ax.axhspan(lo, np.log10(prim_f), color="blue", alpha=0.12)
    if prim_c > prim_f: ax.axhspan(np.log10(prim_f), np.log10(prim_c), color="green", alpha=0.35)
    for n, v in ceils: ax.axhline(np.log10(v), color="red", lw=1.2); ax.text(0.02, np.log10(v)+0.3, n, fontsize=7, color="darkred")
    for n, v in floors: ax.axhline(np.log10(v), color="blue", lw=1.2, ls="--"); ax.text(0.02, np.log10(v)-1.0, n, fontsize=7, color="navy")
    ax.set_ylim(lo, hi); ax.set_xticks([]); ax.set_title(title, fontsize=9); ax.set_ylabel("log10 D2 (theory's own units)")
fig.suptitle("PHY-130 (PRELIMINARY) postquantum classical gravity: red = excluded by force noise (primary ceiling), "
             "blue = excluded by coherence (P26 floor), green = surviving window", fontsize=9)
fig.tight_layout(); fig.savefig("physics/oppenheim_window_2026-12-08.png", dpi=130)
