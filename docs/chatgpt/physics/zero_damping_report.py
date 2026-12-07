#!/usr/bin/env python3
"""PHY-109 report: lock/release, energy budget fractions, probe spectra (fundamental vs 2nd harmonic)."""
import json, glob, os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); L = []
def P(s): print(s); L.append(s)
P("PHY-109 zero/tiny-damping drive, full kinetic term, grid A (PRELIMINARY). Energies normalised (Sutcliffe units, E_knot ≈ 1.19).")
P("budget: W = drive work = ΔH_lab + sponge loss + eta loss. rotor = whole-field rotor-mode kinetic energy (projection of v on e3×n) + lock potential U(φ)=A(1-cosφ);")
P("        radiated = cumulative sponge absorption (energy that has left; lower bound on radiation); non-rotor = ΔH_lab - rotor = internal modes + centrifugal deformation + radiation still in flight;")
P("        dE_out = change of energy outside r>3 (diagnostic only: includes the spinning knot's own tail).")
for f in sorted(glob.glob("/workspace/uft-work/runs/zd/*.json")):
    o = json.load(open(f)); h = o["hist"]
    if len(h) < 5: continue
    t = np.array([x["t"] for x in h]); lag = np.array([x["lag"] for x in h]); Om = np.array([x["Om"] for x in h])
    Eout0 = h[0]["Eout"]; int0 = h[0]["internal"]
    P(f"\n== {o['tag']}: eta={o['eta']} T={o['T']} OMAX={o['OMAX']} done={o['done']} t_end={t[-1]:.1f}; max|lag| = {np.abs(lag).max():.1f} deg; min coherence {min(x['coh'] for x in h):.3f}")
    up = t <= o["T"] / 2
    rel = np.where(np.abs(lag) >= 180)[0]
    if len(rel):
        i = rel[0]; P(f"  RELEASE at t={t[i]:.1f}, Omega={Om[i]:.3f} ({'up' if up[i] else 'down'}-ramp); 2pi slips: {int(np.abs(lag).max() // 360)}")
        k = np.floor((np.abs(lag) - 180) / 360); last = np.where(np.diff(k) != 0)[0]
        if len(last): j = last[-1]; P(f"  last odd-180 crossing (relock) at t={t[j]:.1f}, Omega={Om[j]:.3f}")
    else:
        P("  NO RELEASE (lag stays < 180 deg)")
    # rotor follow
    imax = int(np.argmax(Om)); P(f"  at drive peak t={t[imax]:.1f} Omega={Om[imax]:.3f}: knot rotor rate Omega_k={h[imax]['Omk']:+.3f} (follows frame if ≈ -Omega), lag={lag[imax]:.1f}")
    for lab, i in (("peak", imax), ("end", len(h) - 1)):
        x = h[i]; W = x["W"]; rad = x["Dsp"]; rot = x["Erk"] + x["U"]; inn = x["H"] - rot
        clos = W - (x["H"] + x["Dsp"] + x["Deta"])
        fr = (lambda y: f"{y:+.5f} ({100*y/W:+.1f}%)") if abs(W) > 1e-9 else (lambda y: f"{y:+.5f}")
        P(f"  [{lab} t={x['t']:.1f}] W={W:+.5f} | rotor {fr(rot)} | non-rotor in box {fr(inn)} | radiated (sponge) {fr(rad)} | dE_out(r>3) {x['Eout']-Eout0:+.5f} | eta-loss {fr(x['Deta'])} | closure W-(ΔH+D) = {clos:+.2e}")
    # max W during run and max radiation
    Ws = np.array([x["W"] for x in h]); ints = np.array([x["H"] - x["Erk"] - x["U"] for x in h])
    P(f"  max W {Ws.max():+.5f} at t={t[np.argmax(Ws)]:.1f}; max non-rotor {ints.max():+.5f} at t={t[np.argmax(ints)]:.1f}; cumulative sponge loss at end {h[-1]['Dsp']:.2e}")
    # sponge absorption rate vs drive rate (onset of radiation expected near omega_g = 0.433)
    Dsp = np.array([x["Dsp"] for x in h]); rate = np.gradient(Dsp, t)
    bins = [0.0, 0.2, 0.3, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8]
    cells = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = up & (Om >= lo) & (Om < hi)
        if m.any(): cells.append(f"Ω∈[{lo},{hi}): {rate[m].mean():.2e}")
    P("  sponge absorption rate dD_sp/dt on the up-ramp vs Ω (gap 0.433): " + "; ".join(cells))
    E = [x["H"] - x["Erk"] - x["U"] for x in h]
    cells = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = up & (Om >= lo) & (Om < hi)
        if m.any(): cells.append(f"[{lo},{hi}): {np.mean(np.array(E)[m]):+.4f}")
    P("  non-rotor energy in box vs Ω (up-ramp): " + "; ".join(cells))
    # probe spectra in windows
    pr = np.array([[complex(p[0], p[1]) for p in x["probes"]] for x in h])   # (time, probe)
    dts = t[1] - t[0]; win = int(round(16 / dts))
    rows = []
    for a in range(0, len(t) - win + 1, win):
        seg = pr[a:a + win] - pr[a:a + win].mean(0); w = np.hanning(win)[:, None]
        F = np.fft.fft(seg * w, axis=0); fr_ = 2 * math.pi * np.fft.fftfreq(win, dts); Pw = (np.abs(F) ** 2).sum(1)
        Omw = np.abs(Om[a:a + win]).mean(); af = np.abs(fr_)
        band = lambda c: Pw[(af > c - 0.2) & (af < c + 0.2)].sum() if c > 0.1 else 0.0
        tot = Pw.sum() + 1e-30; p1, p2 = band(Omw), band(2 * Omw); pg = Pw[(af > 0.433 - 0.1) & (af < 0.433 + 0.1)].sum()
        rows.append(f"t {t[a]:.0f}-{t[a+win-1]:.0f} <Ω>={Omw:.2f}: P(Ω±0.2)={p1/tot:.2f} P(2Ω±0.2)={p2/tot:.2f} P(ω_g±0.1)={pg/tot:.2f} peak ω={af[np.argmax(Pw)]:.2f} (probe r≈3.2, n1+i n2 lab frame; total power {tot:.2e})")
    P("  probe spectra (proxy: near field + radiation mixed):"); [P("    " + r) for r in rows]
open(os.path.join(D, "zero_damping_results.txt"), "w").write("\n".join(L) + "\n")
