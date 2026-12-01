#!/usr/bin/env python3
"""Do-si-do universal release-time prediction: slow vs fast photoelectron delay.

Companion to docs/chatgpt/release-delay-experiment-proposal.md.
Model (ASSUMED, transferred from docs/chatgpt/do-si-do-deep-dive.md l.21-28):
exponential release kernel K(t) = exp(-t/tau)/tau with a universal tau = tau_c.
A photoelectron of kinetic energy E (omega = E/hbar) acquires
  phase convention  delta_P(E) = arctan(omega tau)/omega         (deep dive l.27)
  group convention  delta_G(E) = tau / (1 + (omega tau)^2)       (d/d omega of arctan)
Observable: S(E_hi) = delta(E_lo) - delta(E_hi) > 0, i.e. the FAST electron
emerges EARLIER than the slow one by S, relative to conventional theory.
Writes docs/chatgpt/figures/release_delay_prediction.png and prints tables.
NumPy + matplotlib; < 5 s.
"""
import os
import sys
import numpy as np

HBAR = 6.582119569e-16          # eV s, NIST CODATA 2022
TAUS = {"425 zs": 425e-21, "489 zs": 489e-21, "0.76 as": 0.76e-18, "0.90 as": 0.90e-18}
E_LO = 10.0                     # eV, slow line (cdd9855 choice)
E_TABLE = [100, 300, 735, 1000, 1500, 3000, 5000]


def dP(E, t):
    w = E/HBAR
    return np.arctan(w*t)/w


def dG(E, t):
    w = E/HBAR
    return t/(1+(w*t)**2)


def S(E_hi, t, conv, E_lo=E_LO):
    return conv(E_lo, t) - conv(E_hi, t)


def tau_max_null(sigma, E_hi, conv, nsig=2.0):
    """Largest tau_c in [1e-22, 1e-15] s with S < nsig*sigma (scan)."""
    ts = np.logspace(-22, -15, 20001)
    s = S(E_hi, ts, conv)
    ok = s < nsig*sigma
    # first tau at which the signal reaches nsig*sigma
    idx = np.argmax(~ok)
    return ts[idx] if (~ok).any() else np.inf


def main():
    fails = []
    def check(c, m):
        print(("PASS " if c else "FAIL ") + m)
        if not c: fails.append(m)

    # consistency with cdd9855 numbers
    check(abs(S(735, 425e-21, dP)*1e21 - 28.2) < 0.2 and abs(S(735, 425e-21, dG)*1e21 - 78.1) < 0.2,
          "reproduces cdd9855: 425 zs at 735 eV -> 28.2 (phase) / 78.1 (group) zs")
    check(abs(S(1500, 0.9e-18, dG)*1e21 - 727.0) < 0.5, "reproduces cdd9855: 0.90 as at 1.5 keV group -> 727 zs")
    # E_lo insensitivity
    for k, t in TAUS.items():
        r = S(1500, t, dG, 60.0)/S(1500, t, dG, 10.0)
        check(abs(r-1) < 0.01, f"{k}: moving slow line 10 -> 60 eV changes the 1.5 keV group signal by {100*(r-1):+.2f}%")

    print("\nTable A: S = delta(10 eV) - delta(E_hi) in zs  [phase / group]")
    print("tau_c     " + "".join(f"{e:>14d}" for e in E_TABLE))
    for k, t in TAUS.items():
        print(f"{k:9s} " + "".join(f"{S(e, t, dP)*1e21:7.1f}/{S(e, t, dG)*1e21:6.1f}" for e in E_TABLE))

    print("\nSaturation: S -> tau_c as E_hi -> inf; half-saturation energy")
    for k, t in TAUS.items():
        Eg = HBAR/t                                   # group: x^2/(1+x^2)=1/2 at x=1
        xs = np.logspace(-2, 3, 200001); xp = xs[np.argmin(abs(np.arctan(xs)/xs - 0.5))]
        print(f"  {k}: group E_1/2 = hbar/tau_c = {Eg:7.1f} eV; phase E_1/2 = {xp:.3f} hbar/tau_c = {xp*Eg:7.1f} eV;"
              f" S(10 keV) = {S(1e4, t, dP)*1e21:.0f} / {S(1e4, t, dG)*1e21:.0f} zs")

    print("\nRequired total 1-sigma for a 3-sigma detection at E_hi (zs)  [phase / group]")
    for e in (1500, 3000, 5000):
        print(f"  E_hi={e} eV: " + "; ".join(f"{k} {S(e, t, dP)/3*1e21:.0f}/{S(e, t, dG)/3*1e21:.0f}" for k, t in TAUS.items()))

    print("\nNull outcome: tau_c excluded above (2-sigma), E_hi = 5 keV  [phase / group]")
    for sig in (10e-18, 5e-18, 1e-18, 0.3e-18, 0.1e-18, 0.03e-18):
        print(f"  sigma = {sig*1e18:5.2f} as -> tau_c < {tau_max_null(sig, 5000, dP)*1e18:7.3f} / {tau_max_null(sig, 5000, dG)*1e18:7.3f} as")
    check(tau_max_null(0.1e-18, 5000, dG) < 425e-21, "a 0.1 as measurement at 5 keV would exclude the whole window (group)")
    check(tau_max_null(1e-18, 5000, dP) > 0.9e-18, "a 1 as measurement cannot reach the window (phase)")

    # figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    E = np.logspace(np.log10(20), 4, 400)
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=150)
    cols = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a"]
    for (k, t), c in zip(TAUS.items(), cols):
        ax.plot(E, S(E, t, dG)*1e21, color=c, lw=2, label=f"τ_c = {k}, group")
        ax.plot(E, S(E, t, dP)*1e21, color=c, lw=1.5, ls="--", label=f"τ_c = {k}, phase")
    ax.axhline(1000, color="k", lw=0.8, ls=":")
    ax.text(25, 1040, "≈1 as: HHG He streaking s.e. (Ossiander 2017)", fontsize=7)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.5, 2e4)
    ax.axhspan(5000, 2e4, color="0.85", zorder=0)
    ax.text(25, 7000, "XFEL angular streaking: ≲10 as systematic, ≲5 as reference theory (Driver 2024)", fontsize=7)
    ax.set_xlabel("fast photoelectron kinetic energy E_hi (eV); slow line fixed at 10 eV")
    ax.set_ylabel("predicted extra advance of fast electron S (zs)")
    ax.set_title("Do-si-do universal release time: predicted slow−fast delay (HYPOTHESIS)", fontsize=9)
    ax.legend(fontsize=6.5, ncol=2, loc="lower right")
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures", "release_delay_prediction.png")
    fig.savefig(os.path.normpath(out))
    print("\nwrote", os.path.normpath(out))
    print("\nsummary:", "FAIL" if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
