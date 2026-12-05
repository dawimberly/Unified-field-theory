# 3D hopfion unlocking (depinning) simulation (PHY-83, 2026-12-05) — WORK IN PROGRESS

Partial-progress checkpoint. Script: [physics/hopfion_unlocking_3d.py](physics/hopfion_unlocking_3d.py).
Validation so far (grid A, 51^3, dx = 0.2, box +-5.0): free Q=1 hopfion E = 1.2076 (Sutcliffe 0705.1468 Table 1: 1.204, CITED; +0.3%), Q = 1.000.
Pinned (U0 = 3, w = 1, ASSUMED) E_unnorm 518.68 vs free 539.39 (binding 20.7 unnormalized units), Q = 1.000.
Constrained-path (fold) statics, Hessian, and ramp runs are in progress; final results will replace this file.

## Interim finding (checkpoint 2)
- Constrained path (fixed P, grid A) on the untilted branch (ring normal along z): F = dE0/dP rises monotonically to 0.611 at P = 62.9 (X = 1.47) with **no maximum** — no translational fold on this branch up to there.
- Between P* = 66 and 68 the constrained state jumps to a **tilted** branch (ring normal rotates to ~(-0.90, 0, 0.43), centroid moves off-plane z = +0.39) with lower E0 (533.04 vs 534.60) and much lower F (0.417). This is a symmetry-breaking reorientation, not translation. At F ≈ 0.42 the tilted state is lower in E_F by ~1.4 (unnormalized), so the untilted pinned state is only metastable under drive.
- Tilted branch now being continued forward (to find its depinning maximum) and backward. Raw JSON in physics/data/hopfion_unlocking_3d/.
