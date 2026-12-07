#!/usr/bin/env python3
"""PHY-99: quick lattice-exact symmetry check on the saved relaxed Q=1 minimisers (base_A_k{0,0.5}.npy, base_C_k0.5.npy).
 (1) residual symmetry: is n invariant under spatial rotation about z by 90/180 deg combined with internal rotation beta?
 (2) orientation modes: energy of rigid spatial-only rotations about x by 90/180 deg (lattice-exact). A zero change = still a zero mode; nonzero = the DMI lifts it.
Labels: DERIVED numerical results on the saved fields; the fields are not fully converged (residual ~1e-3)."""
import os, sys, math, json
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
os.environ.setdefault("SOL_OUT", "/workspace/uft-work/runs")
import spin_orbit_locking as S
RUNS = "/workspace/uft-work/runs"
out = []
def Rz(b): c, s = math.cos(b), math.sin(b); return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])
def Rx(b): c, s = math.cos(b), math.sin(b); return np.array([[1.0, 0, 0], [0, c, -s], [0, s, c]])
def act(n, k, ax_pair, Rint):
    """spatial rotation by k*90deg in plane ax_pair (lattice-exact), then internal matrix Rint on the vector index"""
    m = np.rot90(n, k=k, axes=ax_pair)          # axes are spatial axes of the (3,N,N,N) array -> offset by 1
    return np.einsum("ab,bxyz->axyz", Rint, m)
def rel(a, b): return float(np.linalg.norm(a - b) / np.linalg.norm(b - np.array([0, 0, 1.0])[:, None, None, None]))
for grid, kap in (("A", 0.0), ("A", 0.5), ("C", 0.5)):
    n = np.load(f"{RUNS}/base_{grid}_k{kap}.npy"); S.GRID = grid
    lat = S.lattice(grid); mod = S.Model(lat, kap)
    E0 = mod.eg(n)[0]
    out.append(f"== grid {grid}, kappa={kap}, E0={E0:.5f}, hopf Q={S.H.hopf_charge(n, lat.h):.4f}")
    # (1) symmetry under z-rotation by theta (spatial) with internal rotation beta
    for k, name in ((1, "90deg"), (2, "180deg")):
        th = k * math.pi / 2
        row = []
        for bname, b in (("beta=0", 0.0), ("beta=+theta", th), ("beta=-theta", -th)):
            row.append(f"{bname}: {rel(act(n, k, (1, 2), Rz(b)), n):.3e}")
        out.append(f"  invariance under spatial z-rotation {name}: " + "; ".join(row) + "   (relative L2 distance; 0 = exact symmetry)")
    # (2) orientation modes: rigid spatial rotation about x (axes y,z -> array axes 2,3)
    for k, name in ((1, "90deg"), (2, "180deg")):
        th = k * math.pi / 2
        # (a matching internal rotation about x is NOT allowed: it moves the vacuum e3 away from the boundary value)
        m = S.H.normalize(act(n, k, (2, 3), np.eye(3)), lat)
        dE = mod.eg(m)[0] - E0
        out.append(f"  rigid spatial-only rotation about x by {name} (axis tilt): E - E0 = {dE:+.4f} unnormalised = {dE*S.NORM:+.5f} in Sutcliffe units (Q={S.H.hopf_charge(m, lat.h):+.3f})")
print("\n".join(out)); open(os.path.join(D, "fermionic_symmetry_check_results.txt"), "w").write("\n".join(out) + "\n")
