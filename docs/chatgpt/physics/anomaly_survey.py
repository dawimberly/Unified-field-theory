"""PHY-131 (PRELIMINARY): one-parameter tests of live fm-nm anomalies. Rule: prereg 2f9e510. Run from docs/chatgpt/."""
import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.integrate import quad
alpha = 1/137.035999; me, mmu = 0.51099895, 105.6583755   # MeV (standard constants)
def F(mX, ml):
    r = mX/ml
    return quad(lambda x: 2*x*(1-x)**2/((1-x)**2 + x*r*r), 0, 1, epsabs=0, epsrel=1e-10)[0]
def da(eps, mX, ml): return alpha/(2*np.pi)*eps**2*F(mX, ml)
def eps_for(dA, mX, ml): return np.sqrt(dA/(alpha/(2*np.pi)*F(mX, ml))) if dA > 0 else 0.0
mX = 16.88
res = {}
# --- model A constraints in eps ---
req = (2e-4, 1.3e-3)                                   # ATOMKI-preferred band
na64 = (1.2e-4, 6.8e-4)                                # excluded
padme_max = 1.9e-3
rb = (34-1.645*16, 34+1.645*16); cs = (-102-1.645*26, -102+1.645*26)   # 1e-14
amu_max = 38+1.645*63                                  # 1e-11
e_rb = (eps_for(rb[0]*1e-14, mX, me), eps_for(rb[1]*1e-14, mX, me))
e_cs = (eps_for(cs[0]*1e-14, mX, me), eps_for(cs[1]*1e-14, mX, me))   # both 0 -> no positive window
e_mu_max = eps_for(amu_max*1e-11, mX, mmu)
# consistency check against 2601.05288 central values
chk = dict(eps_e_Rb_central=eps_for(34e-14, 17.0, me), eps_e_absCs_central=eps_for(102e-14, 17.0, me),
           paper_values=dict(Rb=0.69e-3, Cs_abs=1.19e-3), eps_mu_WP25_central=eps_for(38.5e-11, 17.0, mmu), paper_eps_mu=7.03e-4)
# allowed in e-sector (Rb variant), excluding NA64 band
lo = max(req[0], na64[1], e_rb[0]); hi = min(req[1], padme_max, e_rb[1], e_mu_max)
A_rb = dict(window=(lo, hi) if hi > lo else None, margin_orders=float(np.log10(hi/lo)))
A_cs = dict(window=None, reason="alpha(Cs): required delta a_e < 0 at 90% CL; vector gives > 0")
megii = dict(p_ATOMKI=0.062, p_Feng=0.018, excluded_at_90=True, margin_sigma=1.645-1.5)
res["modelA"] = dict(mX=mX, F_e=F(mX, me), F_mu=F(mX, mmu), req=req, na64_excl=na64, padme_max=padme_max,
                     eps_Rb_window=e_rb, eps_Cs_window=e_cs, eps_mu_max=e_mu_max, esector_Rb=A_rb, esector_Cs=A_cs,
                     megii=megii, check=chk,
                     verdict="FAIL (MEG II excludes the fixed ATOMKI rate at 90% CL, p=0.062; e-sector window exists only with alpha(Rb))")
# bonus: a_e(Rb) residual explained at <=2sigma by same eps?  required delta a in [34-2*16, 34+2*16]
e_rb2 = (eps_for((34-32)*1e-14, mX, me), eps_for((34+32)*1e-14, mX, me))
res["bonus"] = dict(eps_ae_Rb_2sigma=e_rb2, overlap_with_X17_esector=(max(lo, e_rb2[0]), min(hi, e_rb2[1])))
# --- model B neutron dark decay ---
tb, stb = 877.82, np.hypot(0.22, 0.20); tbeam, sbeam = 887.7, 2.2
jp, sjp_up = 877.2, np.hypot(1.7, 4.0)
tau_beta_req = (tbeam-2*sbeam, tbeam+2*sbeam)
jp_max = jp+1.645*sjp_up
ov = (tau_beta_req[0], min(tau_beta_req[1], jp_max))
BR = lambda tbeta: 1-tb/tbeta
res["modelB"] = dict(tau_beta_required=tau_beta_req, jparc_90_max=jp_max, overlap_tau_beta=ov if ov[1] > ov[0] else None,
                     BR_window=(BR(ov[0]), BR(ov[1])) if ov[1] > ov[0] else None, BR_central=BR(tbeam),
                     jparc_tension_sigma_at_central=(tbeam-jp)/sjp_up,
                     neutron_star="fixed form (m_chi ~ m_n, no self-interaction) excluded: NS > 0.7 Msun observed (XTE J1814-338 1.2 Msun) [1802.08244, 2602.04477]",
                     verdict="FAIL (neutron-star bound); J-PARC alone leaves a marginal window")
json.dump(res, open("/workspace/uft-work/runs/phy131/results.json", "w"), indent=1, default=float)
print(json.dumps(res, indent=1, default=float))
# --- plot: eps vs mass ---
ms = np.linspace(15.5, 18.5, 61)
ee_rb_hi = [eps_for(rb[1]*1e-14, m, me) for m in ms]; ee_rb_lo = [eps_for(rb[0]*1e-14, m, me) for m in ms]
emu = [eps_for(amu_max*1e-11, m, mmu) for m in ms]
fig, ax = plt.subplots(figsize=(8, 5.5))
ax.fill_between(ms, na64[0], na64[1], color="grey", alpha=0.4, label="NA64 visible excl. (16.7 MeV value, applied flat)")
ax.fill_between(ms, padme_max, 1e-2, color="tab:purple", alpha=0.25, label="PADME 90% (near 16.9 MeV, flat)")
ax.fill_between(ms, emu, 1e-2, color="tab:red", alpha=0.25, label="muon g-2 WP25 90% (lepton-universal)")
ax.fill_between(ms, ee_rb_hi, 1e-2, color="tab:orange", alpha=0.25, label="electron g-2 alpha(Rb) 90% upper")
ax.fill_between(ms, 1e-5, ee_rb_lo, color="tab:orange", alpha=0.10, label="alpha(Rb): needs eps above this (90%)")
ax.axvspan(16.88-0.05, 16.88+0.05, color="green", alpha=0.25, label="X17 mass 16.88(5) MeV")
ax.plot([16.88, 16.88], req, "g-", lw=6, alpha=0.8, label="ATOMKI-preferred eps band")
ax.text(15.6, 3e-5, "alpha(Cs): entire vector plane excluded (needs delta a_e < 0)\nMEG II: ATOMKI rate excluded at 90% CL (p = 0.062)", fontsize=8)
ax.set_yscale("log"); ax.set_ylim(1e-5, 1e-2); ax.set_xlim(15.5, 18.5)
ax.set_xlabel("vector mass m_X [MeV]"); ax.set_ylabel("lepton coupling eps (= g/e)")
ax.set_title("PHY-131 (PRELIMINARY): X17 protophobic vector, required band vs 90% CL exclusions"); ax.legend(fontsize=6.5, loc="lower right")
fig.tight_layout(); fig.savefig("physics/anomaly_survey_2026-12-08.png", dpi=130)
