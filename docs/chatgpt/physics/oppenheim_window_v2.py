"""PHY-130 v2 (PRELIMINARY): derived coherence-floor normalisation for B1 and Gerlich 2011 tau.
Run from docs/chatgpt/. Rule fixed in prereg v2 addendum (126aa64)."""
import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
G, c, DA = 6.674e-11, 2.998e8, 1.66054e-27
CEIL = 1.3e-66                                   # CITED OS26 table, scalar full positivity
# dimensional check: exponent vectors (m, kg, s)
dim = lambda m,kg,s: np.array([m,kg,s])
Gd, cd = dim(3,-1,-2), dim(1,0,-1)
num = 2*Gd + 2*dim(0,1,0) + dim(0,0,1); den = 3*cd + dim(3,0,0)
dimcheck = (num-den).tolist()                    # expect [0,0,0]
def derived(M, tau, V, N=1, Npow=0.0, fac=1.0):  # D_scalar >= (25/9)(4 pi G)^2 M^2 tau/(c^3 V)
    return fac*(25/9)*(4*np.pi*G)**2*N**Npow*M**2*tau/(c**3*V)
def printed(M, tau, V, N):                       # OP25/Grudka: 2 G^2 N^{2/3} M^2 tau/(c^3 V)
    return 2*G**2*N**(2/3)*M**2*tau/(c**3*V)
# inputs
op25 = dict(M=1.15e-24, N=430, d=2.7e-7); tau_op25 = 0.1
L_G, v_G = 2*0.105, 80.0                         # Gerlich: G1-G3 = 2*105 mm (CITED), v<80 m/s (CITED bound)
tau_G = L_G/v_G
p26 = dict(M=172e3*DA, N=172e3/22.99, d=133e-9, tau=2*0.983/160, r=4e-9)
Vd_op = op25["d"]**3; Vd_p = p26["d"]**3; Vp = 4/3*np.pi*p26["r"]**3
res = {"dimcheck_exponents_m_kg_s": dimcheck, "tau_gerlich_s": tau_G, "tau_gerlich_at63": L_G/63}
# --- decision rule on OP25 inputs (tau = 0.1 s as stated by OP25) ---
d_op = derived(op25["M"], tau_op25, Vd_op); pr_op = printed(op25["M"], tau_op25, Vd_op, op25["N"])
res.update(derived_op25=d_op, printed_op25=pr_op, quoted_op25=1e-71,
           orders_vs_printed=float(np.log10(d_op/pr_op)), orders_vs_quoted=float(np.log10(d_op/1e-71)),
           ratio_quoted_over_printed=1e-71/pr_op, eight_pi2=8*np.pi**2, ratio_derived_over_printed=d_op/pr_op,
           pred_ratio_8pi2_x_25over9=8*np.pi**2*25/9)
match = "printed" if abs(res["orders_vs_printed"])<=0.3 else ("quoted" if abs(res["orders_vs_quoted"])<=0.3 else "neither")
res["decision"] = match
# --- P26 floors ---
P = {}
P["PRIMARY derived (V=d^3, no N factor)"] = derived(p26["M"], p26["tau"], Vd_p)
P["sens: derived, N^{2/3} on"] = derived(p26["M"], p26["tau"], Vd_p, p26["N"], 2/3)
P["sens: derived, V=particle volume (r=4 nm)"] = derived(p26["M"], p26["tau"], Vp)
P["sens: derived, rate factor 2 (E14 half)"] = derived(p26["M"], p26["tau"], Vd_p, fac=2.0)
P["sens: derived, V=particle vol, N^{2/3} on"] = derived(p26["M"], p26["tau"], Vp, p26["N"], 2/3)
P["old: printed formula abs (v1)"] = printed(p26["M"], p26["tau"], Vd_p, p26["N"])
P["old: anchored to quoted 1e-71 (v1)"] = 1e-71*printed(p26["M"], p26["tau"], Vd_p, p26["N"])/pr_op
# Gerlich-tau propagation to the OP25-anchored variant and reproduction
pr_op_G = printed(op25["M"], tau_G, Vd_op, op25["N"])
# NB the anchored ratio method cancels tau_OP25, so Gerlich tau leaves the anchored P26 floor unchanged
res["printed_op25_gerlich_tau"] = pr_op_G; res["derived_op25_gerlich_tau"] = derived(op25["M"], tau_G, Vd_op)
res["op25_floor_8pi2_printed_at_gerlich_tau"] = 8*np.pi**2*pr_op_G
res["p26_floors"] = P
res["margins"] = {k: float(np.log10(CEIL/v)) for k, v in P.items()}
res["Vd_p26"], res["Vparticle_p26"] = Vd_p, Vp
json.dump(res, open("/workspace/uft-work/runs/phy130/results_v2.json","w"), indent=1)
print(json.dumps({k:v for k,v in res.items() if k not in("p26_floors","margins")}, indent=1))
for k,v in P.items(): print(f"{k:48s} floor {v:.3e}  margin {np.log10(CEIL/v):+.2f}  {'OPEN' if v<CEIL else 'CLOSED'}")
# --- plot ---
fig, ax = plt.subplots(figsize=(9,5))
names = list(P); vals = [np.log10(P[n]) for n in names]
cols = ["green" if n.startswith("PRIMARY") else ("grey" if n.startswith("old") else "tab:blue") for n in names]
ax.barh(range(len(names)), [v+80 for v in vals], left=-80, color=cols, alpha=0.7)
ax.axvline(np.log10(CEIL), color="red", lw=2); ax.text(np.log10(CEIL)+0.1, len(names)-0.5, "B1 ceiling 1.3e-66 (LVK, OS26)", color="red", fontsize=8)
ax.set_yticks(range(len(names))); ax.set_yticklabels(names, fontsize=7); ax.set_xlim(-72,-62)
ax.set_xlabel("log10 D2,scalar floor (left of red line = window open)")
ax.set_title("PHY-130 v2 (PRELIMINARY): B1 floor variants from Pedalino 2026 vs ceiling")
fig.tight_layout(); fig.savefig("physics/oppenheim_window_v2_2026-12-08.png", dpi=130)
