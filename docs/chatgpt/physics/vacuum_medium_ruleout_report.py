#!/usr/bin/env python3
"""PHY-112 report: (A) dt robustness of the PHY-111 rest-frame medium; (B) frame-free DBI medium vs the medium-free PHY-109 baseline."""
import json, os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); L = []
def P(s): print(s); L.append(s)
def relrec(t, Om, lag, T):
    up = t <= T / 2; rel = np.where(np.abs(lag) >= 180)[0]
    if not len(rel): return None, None, None
    i = rel[0]; k = np.floor((np.abs(lag) - 180) / 360); ch = np.where(np.diff(k) != 0)[0]; j = ch[-1] + 1
    return Om[i] * (1 if up[i] else -1), Om[j] * (1 if up[j] else -1), int(round((np.abs(lag).max() + 180) // 360))
P("PHY-112 vacuum-medium rule-out (PRELIMINARY).  Signed Omega: + = up-ramp, - = down-ramp.")
P("\n(A) PHY-111 rest-frame medium, dt robustness (T=100, Omega 0->0.8->0, G=8)")
for name in ("newt_nu1.0", "thick_nu0.3_sc0.3_p2"):
    for dt, f in ((0.04, f"/workspace/uft-work/runs/stm/{name}.json"), (0.02, f"/workspace/uft-work/runs/stm/dt002_{name}.json")):
        if not os.path.exists(f): P(f"  {name} dt={dt}: missing"); continue
        o = json.load(open(f)); h = np.array(o["hist"]); t, Om, lag, Hn, Ec, Dd, W = (h[:, i] for i in range(7))
        r, c, ns = relrec(t, Om, lag, o["T"]); clos = W - (Hn + Ec + Dd - Hn[0] - Ec[0])
        s = f"  {name} dt={dt}: done={o['done']} t_end={t[-1]:.0f}; "
        s += (f"release Ω={r:+.3f}, last slip Ω={c:+.3f}, slips {ns}, gap={abs(r)-abs(c):.3f}" if r is not None else f"no release (max|lag| {np.abs(lag).max():.0f}°)")
        s += f"; lag at Ω=0.4/0.8 up: {lag[np.argmin(np.abs(Om-0.4)+(t>o['T']/2)*9)]:.0f}/{lag[np.argmin(np.abs(Om-0.8))]:.0f}°; closure end {clos[-1]:+.4f} (max W {W.max():.3f}, rel {clos[-1]/W.max():+.1%})"
        P(s)
P("\n(B) frame-free DBI medium (c=1, K=(1-sqrt(1-2bX))/b, coupling -G chi (rho-rho0)), T=40 ramp, vs medium-free PHY-109 eta=0 T=40")
b = json.load(open("/workspace/uft-work/runs/zd/eta0_T40.json")); bh = b["hist"]; bt = np.array([q["t"] for q in bh]); bO = np.array([q["Om"] for q in bh]); bl = np.array([q["lag"] for q in bh])
r, c, ns = relrec(bt, bO, bl, 40.0); P(f"  baseline (no medium, no damping): " + (f"release Ω={r:+.3f}, last slip Ω={c:+.3f}, slips {ns}" if r is not None else "no release") + f"; max|lag| {np.abs(bl).max():.0f}°")
f = "/workspace/uft-work/runs/ffm/dbi_G0.25_b20_T40.json"
if os.path.exists(f):
    o = json.load(open(f)); h = np.array(o["hist"]); t, Om, lag, Hn, Eph, Eint, Dph, W = (h[:, i] for i in range(8))
    r, c, ns = relrec(t, Om, lag, 40.0)
    P(f"  DBI G={o['G']} b={o['BETA']}: done={o['done']} t_end={t[-1]:.0f}; " + (f"release Ω={r:+.3f}, last slip Ω={c:+.3f}, slips {ns}" if r is not None else "no release") + f"; max|lag| {np.abs(lag).max():.0f}°")
    for q in (0.2, 0.4, 0.6, 0.8):
        i = np.argmin(np.abs(Om - q) + (t > 20) * 9); j = np.argmin(np.abs(bt - t[i]))
        P(f"    up-ramp Ω={Om[i]:.2f}: lag DBI {lag[i]:6.1f}°  vs baseline {bl[j]:6.1f}°;  E_chi={Eph[i]:.2e}, E_int={Eint[i]:+.2e}, absorbed {Dph[i]:.2e}, W={W[i]:.4f}")
    P(f"    end: W={W[-1]:.4f}, dHn={Hn[-1]-Hn[0]:+.4f}, E_chi={Eph[-1]:.2e}, E_int={Eint[-1]:+.2e}, absorbed {Dph[-1]:.2e}")
open(os.path.join(D, "vacuum_medium_ruleout_results.txt"), "w").write("\n".join(L) + "\n")
