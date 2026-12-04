#!/usr/bin/env python3
"""Polar-jet test, stage 2 (2026-12-04): a rotating draining GP sink plus (a) a poloidal magnetic-style field,
(b) a Kerr-like frame-dragging profile instead of the vortex line.

Same fluid as stage 1 (polar_jet_test.py): defocusing GP, hbar=m=g=n0=1 (c_s=1, xi=1, mu=1), absorbing sink
Gamma=G0 exp(-(r/Rs)^4), sponge/reservoir for r>Rsp, axisymmetric psi = f(rho,z) e^{i ell phi}.
Generalized Hamiltonian (exact axisymmetric reduction of 1/2(-i grad - A)^2 with A = A_phi(rho,z) phi_hat):
    U(rho,z) = (ell - Psi_c)^2 / (2 rho^2) + Vx,     v_phi = (ell - Psi_c)/rho,    Psi_c = rho*A_phi
 mode 'uniform'  : charged fluid (charge q) in a frozen uniform poloidal field B0 z_hat: Psi_c = b rho^2/2, b = q B0.
 mode 'monopole' : frozen split monopole B = Phi sign(z) r_hat / r^2 (BZ's conical case): Psi_c = b (1-|cos th|), b = q Phi.
 mode 'lt'       : Lense-Thirring dragging H = p^2/2 + omega(r) L_z, omega = 2J/(r^2+rc^2)^{3/2}
                   (= 1/2(p-A)^2 - 1/2 omega^2 rho^2 with Psi_c = -omega rho^2, Vx = -omega^2 rho^2/2).
 mode 'drag'     : imposed kinetic drag v_d = V0 sin^p(th) rc^2/(r^2+rc^2) via a synthetic gauge field, Psi_c = -rho v_d, Vx = 0.
Electromagnetic diagnostics for 'uniform'/'monopole' (ASSUMED weak coupling / test-field regime, mu0 = 1):
 * self toroidal field from the fluid's poloidal charge current (Ampere, steady, axisymmetric):
       B_phi = q K,  K(rho,z) = (1/rho) int_0^rho j_z(rho',z) rho' drho'   (j = mass current)
 * ideal force-free/ideal-MHD closure E = -v x B (ASSUMED; BZ use a force-free degenerate magnetosphere).
 * Poynting S = E x B.  Its BZ-like rotational part  S_rot = -v_phi B_phi B_p  is reported per unit b
   (s_rot = -v_phi K Bhat_p, so S_rot = b * s_rot, with B_p = B0*Bhat_p or Phi*Bhat_p and B_phi = qK);
   the advective part S_adv = v_p B_p^2 - B_p (v_p.B_p) is reported per unit B0^2 (or Phi^2).
Labels: DERIVED / ASSUMED / CITED (fetched this session, see doc) / FITTED (none) / UNVERIFIED.
Usage: polar_jet_field_test.py run --mode M --ell L --b B ... | report        (checkpoints in /tmp/polar2)
"""
import numpy as np, json, os, sys, time, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import polar_jet_test as P

OUT = os.environ.get("POLAR2_OUT", "/tmp/polar2")
MU = 1.0


def statics(g, a):
    rho, z, r = g.RHO, g.Z, np.maximum(g.r, 1e-12)
    ct = z / r
    Psi = np.zeros_like(rho); Vx = np.zeros_like(rho)
    Bhr = np.zeros_like(rho); Bhz = np.zeros_like(rho)
    if a.mode == "uniform":
        Psi = a.b * 0.5 * rho ** 2; Bhz = np.ones_like(rho)
    elif a.mode == "monopole":
        Psi = a.b * (1 - np.abs(ct)); s = np.sign(z)
        Bhr = s * rho / r ** 3; Bhz = s * z / r ** 3
    elif a.mode == "lt":
        om = 2 * a.J / (r ** 2 + a.rc ** 2) ** 1.5
        Psi = -om * rho ** 2; Vx = -0.5 * om ** 2 * rho ** 2
    elif a.mode == "drag":
        st = rho / r
        vd = a.V0 * st ** a.p * a.rc ** 2 / (r ** 2 + a.rc ** 2)
        Psi = -rho * vd
    elif a.mode != "none":
        raise SystemExit("unknown mode")
    U = (a.ell - Psi) ** 2 * 0.5 / rho ** 2 + Vx
    return Psi, U, Bhr, Bhz


def relax2d(g, U, f0, tol=1e-8, Tmax=60.0):
    """Fixed-mu imaginary-time relaxation of the sink-free static state in the full 2D potential U."""
    f = f0.astype(float).copy()
    dt = 0.9 / ((4.0) / g.h ** 2 + float(np.max(U)) + 3.0)
    n = int(Tmax / dt); res = None
    for it in range(n):
        d = -(-0.5 * P.lap(g, f) + (U + f * f - MU) * f)
        f += dt * d
        if it % 200 == 0:
            res = float(np.max(np.abs(d)))
            if res < tol:
                break
    return f, res, it * dt


def Kfield(g, jz):
    """K = (1/rho) int_0^rho j_z rho' drho' at cell centres (B_phi = q K, mu0 = 1)."""
    w = jz * g.RHO * g.h
    return (np.cumsum(w, axis=0) - 0.5 * w) / g.RHO


def diag(g, f, a, Psi, Bhr, Bhz, shells):
    n = np.abs(f) ** 2
    dr, dz = P.grad(g, f)
    jr = (np.conj(f) * dr).imag; jz = (np.conj(f) * dz).imag
    vphi = (a.ell - Psi) / g.RHO
    K = Kfield(g, jz)
    s_rot_r_ = -vphi * K * Bhr; s_rot_z_ = -vphi * K * Bhz          # per unit b
    nn = np.maximum(n, 1e-8)
    vr, vz = jr / nn, jz / nn
    B2 = Bhr ** 2 + Bhz ** 2; vB = vr * Bhr + vz * Bhz
    s_adv_r_ = vr * B2 - Bhr * vB; s_adv_z_ = vz * B2 - Bhz * vB   # per unit B0^2
    out = {}
    for rr, sh in shells.items():
        rad = lambda X, Z: sh(X) * sh.st + sh(Z) * sh.ct
        m = rad(jr, jz) * rr * rr; sr = rad(s_rot_r_, s_rot_z_) * rr * rr; sa = rad(s_adv_r_, s_adv_z_) * rr * rr
        out[rr] = dict(Q=float(-(m * sh.w).sum()), m=P.cone_avg(sh, m), n=P.cone_avg(sh, sh(n)),
                       Prot=float((sr * sh.w).sum()), rot=P.cone_avg(sh, sr), Padv=float((sa * sh.w).sum()), adv=P.cone_avg(sh, sa),
                       vphi=P.cone_avg(sh, sh(vphi * nn / nn)))
        th = np.degrees(sh.th); pol = (th < 30) | (th > 150)
        out[rr]["Prot_caps"] = float((sr * sh.w)[pol].sum()); out[rr]["Padv_caps"] = float((sa * sh.w)[pol].sum())
    return out, dict(n=n, jr=jr, jz=jz, vphi=vphi, K=K)


def run(a):
    g = P.Grid(a.h, a.R)
    tag = a.tag or f"{a.mode}_l{a.ell}_b{a.b:g}_J{a.J:g}_V{a.V0:g}_p{a.p:g}_G{a.G0:g}_h{a.h:g}"
    Psi, U, Bhr, Bhz = statics(g, a)
    fv, _ = P.relax_vortex(a.ell, a.h, a.R)
    f0 = np.repeat(fv[:, None], g.nz, axis=1)
    fbg_r, res, tr = relax2d(g, U, f0)
    fbg = fbg_r.astype(complex)
    Gam = a.G0 * np.exp(-(g.r / a.Rs) ** 4)
    x = np.clip((g.r - a.Rsp) / (g.R - a.Rsp), 0, 1); sig = a.smax * np.sin(0.5 * np.pi * x) ** 2
    def rhs(f, Gt):
        nn = f.real ** 2 + f.imag ** 2
        return -1j * (-0.5 * P.lap(g, f) + (U + nn - MU) * f) - (Gt + sig) * f + sig * fbg
    Lmax = abs(a.ell) + float(np.max(np.abs(Psi[:2, :])))
    dt = 1.8 / ((4 + 2 * Lmax ** 2) / a.h ** 2 + float(np.max(U[2:, :])) + 3.0)
    ns = int(np.ceil(a.T / dt)); dt = a.T / ns
    shells = {rr: P.Shell(g, rr) for rr in (5.0, 8.0, 11.0, 14.0)}
    rec = max(1, int(round(1.0 / dt))); hist = []; t0 = time.time(); f = fbg.copy()
    for it in range(ns + 1):
        if it % rec == 0:
            d, _ = diag(g, f, a, Psi, Bhr, Bhz, shells)
            hist.append(dict(t=it * dt, d={str(k): v for k, v in d.items()}))
            if it % (rec * 10) == 0:
                print(f"{tag} t={it*dt:7.2f} Q8={d[8.0]['Q']:.4f} Prot8={d[8.0]['Prot']:.4e} wall={time.time()-t0:.0f}s", flush=True)
        if it < ns:
            Gt = Gam * P.ramp((it + 0.5) * dt)
            f = P.rk4(lambda y: rhs(y, Gt), f, dt)
    d, F = diag(g, f, a, Psi, Bhr, Bhz, shells)
    n = F["n"]; jrad = (g.RHO * F["jr"] + g.Z * F["jz"]) / g.r
    vtot2 = F["jr"] ** 2 + F["jz"] ** 2 + (F["vphi"] * n) ** 2
    sup_r = jrad ** 2 > n ** 3; sup_t = vtot2 > n ** 3
    thg = np.degrees(np.arctan2(g.RHO, g.Z))
    def ext(mask, lo, hi):
        mm = mask & (thg > lo) & (thg < hi) & (g.r < 14)
        return float(np.max(np.where(mm, g.r, 0)))
    rh_eq = ext(sup_r, 80, 100); re_eq = ext(sup_t, 80, 100); rh_pol = ext(sup_r, 0, 5)
    # equatorial horizon angular velocity Omega_H = v_phi/rho at r_h (DERIVED)
    if rh_eq > 0:
        jj = int(np.argmin(np.abs(g.rho - rh_eq))); kk = int(np.argmin(np.abs(g.z)))
        OmH = float(F["vphi"][jj, kk] / g.rho[jj])
    else:
        OmH = None
    mk = (g.RHO < 3) & (np.abs(g.Z) > 2 * a.Rs) & (np.abs(g.Z) < 14)
    out = dict(tag=tag, args=vars(a), relax_res=res, relax_T=tr, dt=dt, hist=hist,
               final={str(k): v for k, v in d.items()}, rh_eq=rh_eq, re_eq=re_eq, rh_pole=rh_pol, OmegaH=OmH,
               axial_outflow_max=float(np.max(np.where(mk, F["jz"] * np.sign(g.Z), -1e9))),
               max_outward_jr=float(np.max(np.where((g.r > 2 * a.Rs) & (g.r < 14), jrad, -1e9))),
               zsym=float(np.max(np.abs(n - n[:, ::-1]))), wall=time.time() - t0)
    json.dump(out, open(f"{OUT}/{tag}.json", "w"))
    print("done", tag, f"wall={time.time()-t0:.0f}s", flush=True)


def lastavg(d, key, r="8.0", sub=None, T=20):
    H = d["hist"]; L = [x for x in H if x["t"] >= H[-1]["t"] - T]
    v = [x["d"][r][key] if sub is None else x["d"][r][key][sub] for x in L]
    return float(np.mean(v)), float(np.std(v))


def report(a):
    import glob
    rows = []
    for fn in sorted(glob.glob(f"{OUT}/*.json")):
        d = json.load(open(fn)); A = d["args"]
        Q = lastavg(d, "Q"); mp = lastavg(d, "m", sub=0); me = lastavg(d, "m", sub=1)
        Pr = lastavg(d, "Prot"); Prc = lastavg(d, "Prot_caps"); Pa = lastavg(d, "Padv"); Pac = lastavg(d, "Padv_caps")
        rp = lastavg(d, "rot", sub=0); re_ = lastavg(d, "rot", sub=1)
        print(f"{d['tag']}: Q8={Q[0]:.4f}+-{Q[1]:.4f} pol/eq={mp[0]/me[0] if me[0] else float('nan'):.5f} "
              f"P_rot8={Pr[0]:.4e}+-{Pr[1]:.1e} caps={Prc[0]:.4e} s_rot/sr pol={rp[0]:.4e} eq={re_[0]:.4e} "
              f"P_adv8={Pa[0]:.4e} caps={Pac[0]:.4e} | rh_eq={d['rh_eq']:.3f} re_eq={d['re_eq']:.3f} OmegaH={d['OmegaH']} "
              f"| max out j_r={d['max_outward_jr']:.2e} axial={d['axial_outflow_max']:.2e} relax_res={d['relax_res']:.1e}")


def main():
    p = argparse.ArgumentParser(); sp = p.add_subparsers(dest="cmd")
    r = sp.add_parser("run")
    r.add_argument("--mode", default="none"); r.add_argument("--ell", type=int, default=1); r.add_argument("--b", type=float, default=0.0)
    r.add_argument("--J", type=float, default=0.0); r.add_argument("--V0", type=float, default=0.0); r.add_argument("--p", type=float, default=2.0)
    r.add_argument("--rc", type=float, default=1.5); r.add_argument("--G0", type=float, default=4.0); r.add_argument("--Rs", type=float, default=1.5)
    r.add_argument("--h", type=float, default=0.25); r.add_argument("--R", type=float, default=40.0); r.add_argument("--Rsp", type=float, default=18.0)
    r.add_argument("--smax", type=float, default=0.5); r.add_argument("--T", type=float, default=150.0); r.add_argument("--tag", default="")
    sp.add_parser("report")
    a = p.parse_args(); os.makedirs(OUT, exist_ok=True)
    {"run": run, "report": report}[a.cmd](a)


if __name__ == "__main__":
    main()
