"""PHY-73: can knots in Dan's medium carry spin 1/2?  (2026-12-04)

Part A (DERIVED, numerical): Wilczek-Zee / Finkelstein-Rubinstein mechanism made concrete.
  A 2+1D baby-skyrmion history that closes in time is a map from a solid torus to S^2.  We embed the
  (x, y, t) slab as a torus in 3D (time = toroidal angle) and compute the Hopf invariant H of that
  history with the repo's spectral Whitehead integral (hopf_charge from hopfion_nucleation_3d.py,
  already validated on A_{1,1} -> 1.000).  With a Hopf term theta*H in the action, the history picks up
  phase exp(i theta H) (CITED Wilczek-Zee PRL 51, 2250).  So:
    - single degree-n skyrmion rotated by 2*pi*k  -> H = ?   (expect n^2 k)
    - two degree-1 skyrmions exchanged once (half orbit, lab-fixed orientation) -> H = ?   (expect 1)
    - full orbit, lab-fixed (two exchanges) -> 2 ; full orbit co-rotating (rigid 2pi rotation of the pair) -> 4
    - controls: untwisted ring, two untwisted unlinked rings -> 0
  Spin-statistics check: exchange phase (H_exch * theta) must equal single-object 2pi-rotation phase.
  The Hopf charge of these tori is also literally the Faddeev-Skyrme hopfion charge Q of a twisted
  skyrmion tube -- the same object as Dan's 3D knots.

Part B (DERIVED, numerical): angular momentum stored in the field of a point charge e and a point
  monopole g (Heaviside-Lorentz, hbar=c=1): J = int r x (E x B) d^3x.  Expect e g / 4 pi independent of
  separation.  On the compact-U(1) lattice the monopole carries 2*pi flux for unit charge (eg = 2 pi),
  so J = 1/2.

Outputs -> /tmp/spin/*.json  (checkpoint per case)
"""
import json, math, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hopfion_nucleation_3d import hopf_charge  # spectral Whitehead; sign: A_{1,1} -> +1

OUT = "/tmp/spin"; os.makedirs(OUT, exist_ok=True)


def disk_field(xl, yl, cx, cy, L, n, alpha):
    """degree-n compact skyrmion centred at (cx,cy), radius L, orientation rotated by alpha (spatial)."""
    dx, dy = xl - cx, yl - cy
    r = np.sqrt(dx ** 2 + dy ** 2)
    phi = np.arctan2(dy, dx)
    f = np.where(r < L, np.pi * (1 - r / L), 0.0)   # f=pi centre (n=-e3), f=0 edge (vacuum +e3); CITED-style linear profile (Sutcliffe 0705.1468)
    psi = n * (phi - alpha)
    return np.stack([np.sin(f) * np.cos(psi), np.sin(f) * np.sin(psi), np.cos(f)]), r < L


def torus_history(N, box, R, objects):
    """objects: list of callables t -> (cx, cy, L, n, alpha). Time t in [0, 2pi) = toroidal angle."""
    h = 2 * box / N
    x = (np.arange(N) - N / 2 + 0.5) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    rho = np.sqrt(X ** 2 + Y ** 2)
    t = np.mod(np.arctan2(Y, X), 2 * np.pi)
    xl, yl = rho - R, Z
    nfield = np.zeros((3,) + X.shape); nfield[2] = 1.0
    occupied = np.zeros(X.shape, bool)
    for ob in objects:
        cx, cy, L, n, alpha = ob(t)
        nf, inside = disk_field(xl, yl, cx, cy, L, n, alpha)
        if (inside & occupied).any():
            raise RuntimeError("disks overlap")
        nfield = np.where(inside, nf, nfield)
        occupied |= inside
    return nfield, h


def run_A(N=128):
    box, R = 4.4, 2.6
    cases = {}
    def single(n, k, L=1.1):
        return [lambda t: (0.0, 0.0, L, n, k * t)]
    def pair(m, corot, d=0.75, L=0.62):
        # m = fraction of full orbit (0.5 = one exchange); positions swap at t=2pi for m=0.5
        def ob(sign):
            def f(t):
                ang = m * t + (0 if sign > 0 else np.pi)
                return (d * np.cos(ang), d * np.sin(ang), L, 1, (m * t if corot else 0.0))
            return f
        return [ob(+1), ob(-1)]
    specs = [
        ("control: untwisted n=1 ring", single(1, 0), 0),
        ("n=1 rotated 2pi", single(1, 1), 1),
        ("n=1 rotated 4pi", single(1, 2), 2),
        ("n=1 rotated -2pi", single(1, -1), -1),
        ("n=2 rotated 2pi", single(2, 1), 4),
        ("n=3 rotated 2pi", single(3, 1), 9),
        ("control: two untwisted unlinked rings (static pair)", pair(0.0, False), 0),
        ("one exchange of two n=1 (half orbit, lab-fixed orientation)", pair(0.5, False), 1),
        ("two exchanges (full orbit, lab-fixed)", pair(1.0, False), 2),
        ("rigid 2pi rotation of the n=1+1 pair (full orbit, co-rotating)", pair(1.0, True), 4),
    ]
    for name, obs, expect in specs:
        t0 = time.time()
        n, h = torus_history(N, box, R, obs)
        Q, meanb = hopf_charge(n, h)
        cases[name] = dict(H=Q, expected_if_n2k_rule=expect, N=N, h=h, secs=round(time.time() - t0, 1))
        print(f"{name:70s} H = {Q:+.4f}  (rule {expect:+d})", flush=True)
        json.dump(cases, open(f"{OUT}/partA_N{N}.json", "w"), indent=1)
    return cases


def run_B(nq=400):
    """J_z of charge e at origin, monopole g at (0,0,d).  Prolate spheroidal coordinates with foci at the
    two poles (removes both point singularities); Gauss-Legendre in (s, eta), xi = 1 + s/(1-s).
    E = e r/(4pi r^3), B = g (r-d)/(4pi |r-d|^3); integrand (r x (E x B))_z; result in units e g/(4pi)."""
    out = {}
    for d in (0.5, 1.0, 2.0):
        for nqq in (nq // 2, nq):
            a = d / 2
            xs, ws = np.polynomial.legendre.leggauss(nqq)
            s = 0.5 * (xs + 1) * (1 - 1e-12); wsn = 0.5 * ws
            eta, we = np.polynomial.legendre.leggauss(nqq)
            S, ETA = np.meshgrid(s, eta, indexing="ij"); W = np.outer(wsn, we)
            XI = 1 + S / (1 - S); dxi = 1 / (1 - S) ** 2
            rho = a * np.sqrt((XI ** 2 - 1) * (1 - ETA ** 2)); z = a + a * XI * ETA
            vol = 2 * np.pi * a ** 3 * (XI ** 2 - ETA ** 2) * dxi
            r1 = np.stack([rho, 0 * rho, z]); r2 = np.stack([rho, 0 * rho, z - d])
            E = r1 / (4 * np.pi * np.linalg.norm(r1, axis=0) ** 3)
            B = r2 / (4 * np.pi * np.linalg.norm(r2, axis=0) ** 3)
            P = np.cross(E, B, axis=0); J = np.cross(r1, P, axis=0)[2]
            val = float((J * vol * W).sum())
            out[f"d={d},nq={nqq}"] = val * 4 * np.pi
            print(f"d={d} nq={nqq}: J_z / (e g/4pi) = {val*4*np.pi:.6f}", flush=True)
    json.dump(out, open(f"{OUT}/partB.json", "w"), indent=1)
    return out


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("B", "all"):
        run_B()
    if which in ("A", "all"):
        run_A(int(sys.argv[2]) if len(sys.argv) > 2 else 128)
