#!/usr/bin/env python3
"""PHY-111 report: release/recapture, gap, energy closure, tilt response for the shear-thickening medium runs."""
import json, glob, os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); L = []
def P(s): print(s); L.append(s)
P("PHY-111 shear-thickening medium (PRELIMINARY). n: grid A, kappa=0.5, M=1, full kinetic, no damping term on n. Medium: L_int=-(G/2)|n-psi|^2, nu(s) psi_t = G(n-psi), nu=nu0(1+(s/s_c)^p).")
P("Drive: rotating-DMI frame, Omega 0->0.8->0 linear, T=100 (slow ramp as PHY-109). Release = first |lag| >= 180 deg; recapture = last odd-180 crossing; gap = Omega_rel - Omega_rec.")
P("Newtonian rigid-rotor estimate (DERIVED, low-rate limit): drag torque = NORM <u,u> h^3 nu Omega = 0.1595 nu Omega; release when this reaches the max barrier torque ~ F_c = 0.082 -> Omega_rel ~ 0.51/nu.")
for f in sorted(glob.glob("/workspace/uft-work/runs/stm/*.json")):
    o = json.load(open(f)); h = np.array(o["hist"]); t, Om, lag, Hn, Ec, Dd, W, Omk, tl = h[:, 0], h[:, 1], h[:, 2], h[:, 3], h[:, 4], h[:, 5], h[:, 6], h[:, 7], h[:, 8]
    T = o["T"]; up = t <= T / 2; E0 = Hn[0] + Ec[0]; clos = W - (Hn + Ec + Dd - E0)
    s = f"\n{o['tag']}: G={o['G']} nu0={o['nu0']} s_c={o['sc']} p={o['p']} done={o['done']} t_end={t[-1]:.0f}"
    rel = np.where(np.abs(lag) >= 180)[0]
    if len(rel):
        i = rel[0]; k = np.floor((np.abs(lag) - 180) / 360); ch = np.where(np.diff(k) != 0)[0]; j = ch[-1] + 1
        nsl = int(round((np.abs(lag).max() + 180) // 360))
        s += f"\n   RELEASE at t={t[i]:.1f}, Omega={Om[i]:.3f} ({'up' if up[i] else 'down'}-ramp); slips ~{nsl}; last slip at t={t[j]:.1f}, Omega={Om[j]:.3f} ({'up' if up[j] else 'down'})"
        if o["done"] and not up[j]: s += f"; RECAPTURE Omega={Om[j]:.3f}; GAP = {Om[i]-Om[j]:.3f}"
        sl = (t > t[i]) & (t < t[j]); 
        if sl.any(): s += f"\n   while slipping: knot lab rate |Omk| mean {np.abs(Omk[sl]).mean():.3f} (frame {Om[sl].mean():.3f}); slip freq Omega-|Omk| range {np.min(Om[sl]-np.abs(Omk[sl])):.3f}..{np.max(Om[sl]-np.abs(Omk[sl])):.3f}"
    else:
        s += f"\n   NO RELEASE; max|lag| {np.abs(lag).max():.1f} deg"
    im = int(np.argmax(np.abs(lag[up]))) if up.any() else 0
    s += f"\n   lag at Omega=0.2/0.4/0.6/0.8 (up): " + "/".join(f"{lag[np.argmin(np.abs(Om - q) + (~up) * 9)]:.0f}" for q in (0.2, 0.4, 0.6, 0.8))
    s += f"\n   tilt: max {tl.max():.3f} at t={t[np.argmax(tl)]:.1f} (Omega={Om[np.argmax(tl)]:.3f}); median {np.median(tl):.4f}"
    s += f"\n   energy: W={W[-1]:.4f}, dHn={Hn[-1]-Hn[0]:+.4f}, Ec={Ec[-1]:.4f}, D={Dd[-1]:.4f}; closure W-(dH+D) end {clos[-1]:+.4f}, max |.| {np.abs(clos).max():.4f} (rel. to max W {np.abs(W).max():.3f})"
    P(s)
open(os.path.join(D, "shear_thickening_results.txt"), "w").write("\n".join(L) + "\n")
