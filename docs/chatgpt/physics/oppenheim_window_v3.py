"""PHY-130 v3 (PRELIMINARY): geometry settled by the decoherence functional. Run from docs/chatgpt/.
Rule fixed in prereg v3 addendum (7f1b85c). Kernel K_l has Fourier transform exp(-k^2 l^2)."""
import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.optimize import brentq
G, c, hbar, DA = 6.674e-11, 2.998e8, 1.0546e-34, 1.66054e-27
CEIL = 1.3e-66
M = 172e3*DA; R = 4e-9; s = 133e-9; tau = 2*0.983/160
Vp = 4/3*np.pi*R**3; Vd = s**3
K = (25/9)*(4*np.pi*G)**2*tau/c**3                # D = K * (I0 - Is);   I has units kg^2/m^3
def F(x):
    x = np.maximum(x, 1e-12); return 3*(np.sin(x)-x*np.cos(x))/x**3
def dI(l, sep=s):                                  # I(0)-I(s), exact uniform sphere, Fourier
    kmax = 9/l if l > 0 else 1e12
    kmax = min(kmax, 3e11)
    k = np.linspace(0, kmax, 2_000_001)[1:]
    w = k**2*F(k*R)**2*np.exp(-(k*l)**2)*(1-np.sinc(k*sep/np.pi))
    return M**2/(2*np.pi**2)*np.trapezoid(w, k)
def Veff(l): return M**2/dI(l)
def floor(l): return K*dI(l)
def margin(l): return np.log10(CEIL/floor(l))
# --- scan ---
ls = np.logspace(-10, -3, 57)
scan = [(l, Veff(l), floor(l), margin(l)) for l in ls]
# ell -> 0 limit: V_p (uniform sphere self term) analytic; use l = 1e-15 -> V_p, margin
floor_0 = K*M**2/Vp; margin_0 = np.log10(CEIL/floor_0)
# flip point (root of margin)
lstar = brentq(margin, 1e-9, 1e-7, xtol=1e-14)
# limit checks
l_pt = 1e-8
chk = dict(
  Vp=Vp, Vp_over_V0_numeric=Veff(2e-10)/Vp,
  mid_check_l_30nm=dict(Veff=Veff(3e-8), pred_gauss_8pi32_l3=8*np.pi**1.5*(3e-8)**3),
  l_for_d3=(Vd/(8*np.pi**1.5))**(1/3), Veff_at_l_for_d3=Veff((Vd/(8*np.pi**1.5))**(1/3)), Vd=Vd,
  large_l=[(l, Veff(l)/(8*np.pi**1.5*l**3)) for l in (3e-7, 1e-6, 1e-5, 1e-4)])
# --- dimensional + natural-unit check ---
lP2 = hbar*G/c**3; Mn = M*c/hbar
dI_nat = dI(2e-10)*(c/hbar)**2                       # I in natural units (m^-5) at small l
# natural: D = (25/9)(4 pi lP2)^2 * (c tau) * dI_nat   (rate per unit length 1/(c tau))
D_nat = (25/9)*(4*np.pi*lP2)**2*(c*tau)*dI_nat
D_si = floor(2e-10)
nat_check = dict(D_nat=D_nat, D_si=D_si, ratio=D_nat/D_si)
# --- nonlocal 1/k^4 secondary term at the ceiling D (x=1/2: alpha=10/(3D), A=17D/40) ---
def nonlocal_ratio(D, l):
    alpha = 10/(3*D); C = 5*alpha/12; A = 17*D/40
    loc = C*(4*np.pi*lP2)**2*2*dI(l)*(c/hbar)**2
    nl = A*Mn**2*s/(4*np.pi)
    return nl/loc
nl = dict(at_ceiling=[(l, nonlocal_ratio(CEIL, l)) for l in (1e-9, 1e-8, 1e-7)],
          at_floor_l10nm=nonlocal_ratio(floor(1e-8), 1e-8))
# --- alternative: OSSW23 E16 expectation densities (Gaussian-equivalent cluster) ---
rg = (Vp)**(1/3)/(2*np.sqrt(np.pi))                  # Gaussian blob with same self term as the sphere
def veff_E16(sx, sy, sz, l=0.0):
    ax, ay, az = (np.sqrt(rg**2+x**2+l**2) for x in (sx, sy, sz))
    den = np.sqrt(4*np.pi*ax**2)*np.sqrt(4*np.pi*ay**2)*np.sqrt(4*np.pi*az**2)
    return den/(1-np.exp(-s**2/(4*ax**2)))
alt = {}
for name, (sx, sy, sz) in {"sy=8nm (min)": (10e-9, 8e-9, 2.5e-13), "sy=0.5mm": (10e-9, 5e-4, 2.5e-13)}.items():
    V = veff_E16(sx, sy, sz); f = K*M**2/V; alt[name] = dict(Veff=V, floor=f, margin=float(np.log10(CEIL/f)))
# Gaussian-equivalent sanity: reproduces Vp-like limit for point packet
alt["gauss-equiv, no smearing, sx=sy=sz=0"] = dict(Veff=veff_E16(0,0,0))
out = dict(K=K, M=M, tau=tau, s=s, R=R, Vp=Vp, Vd=Vd, floor_l0=floor_0, margin_l0=float(margin_0),
           flip_l=lstar, flip_Veff=Veff(lstar), checks=chk, nat_check=nat_check, nonlocal_term=nl, alt_E16=alt,
           margin_1e3=float(margin(1e-3)), margin_1e9=float(margin(1e-9)),
           scan=[dict(l=a, Veff=b, floor=cc, margin=d) for a, b, cc, d in scan])
json.dump(out, open("/workspace/uft-work/runs/phy130/results_v3.json", "w"), indent=1, default=float)
print({k: v for k, v in out.items() if k != "scan"})
for a, b, cc, d in scan[::4]: print(f"l={a:.2e}  Veff={b:.3e}  floor={cc:.3e}  margin={d:+.2f}")
# --- plot ---
fig, ax = plt.subplots(figsize=(8.5, 5))
L = np.array([x[0] for x in scan]); Mg = np.array([x[3] for x in scan])
ax.semilogx(np.r_[1e-15, L], np.r_[margin_0, Mg], "k-", lw=2, label="margin(l), exact uniform sphere (l<1e-10: V_p limit)")
ax.axhline(0, color="red"); ax.axvline(lstar, color="green", ls="--", label=f"flip l* = {lstar*1e9:.1f} nm")
ax.axvspan(1e-15, lstar, color="red", alpha=0.1); ax.axvspan(lstar, 1e-3, color="green", alpha=0.12)
ax.axhline(1.62, color="tab:blue", ls=":", label="v2 d^3 case (+1.62)"); ax.axhline(-2.32, color="tab:orange", ls=":", label="v2 particle-volume case (-2.32)")
ax.set_xlabel("kernel smearing length l [m] (allowed range 1e-15 to 1e-3 m)"); ax.set_ylabel("B1 margin = log10(1.3e-66 / floor)")
ax.set_title("PHY-130 v3 (PRELIMINARY): B1 closed below l*, open above"); ax.legend(fontsize=7); ax.set_xlim(1e-15, 1e-3)
fig.tight_layout(); fig.savefig("physics/oppenheim_window_v3_2026-12-08.png", dpi=130)
