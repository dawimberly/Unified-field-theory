# Does a fermion level cross E = 0 as the texture goes trivial → Hopf knot? (PHY-96, 2026-12-06), PRELIMINARY

Script [`physics/spectral_flow.py`](physics/spectral_flow.py) + [`physics/spectral_flow_plot.py`](physics/spectral_flow_plot.py), results [`physics/spectral_flow_results.txt`](physics/spectral_flow_results.txt),
plot [`physics/spectral_flow.png`](physics/spectral_flow.png), data `physics/spectral_flow_data_h0.{4,6}.json`. Reuses the PHY-95 operator and solver (smallest E² by ARPACK + Rayleigh–Ritz for signed E). Repo notes only; no paper edit.

**Verdict: FAIL (preliminary): no level crosses E = 0 along the path at g = 2, so the Ran–Hosur–Vishwanath exactly-one-pair crossing is not reproduced.** The lowest ± pair falls smoothly from the gap edge (|E| = 2) to |E| = 0.87 (h = 0.6) or 0.66 (h = 0.4) at s = 1 and stays bound; the Q = 0 control shows no in-gap state.

## Path (ASSUMED)
H = α·p + g n·(βτ) + Γ₇ Wilson term, g = 2 (1/L₀), 17³ (h = 0.6, all 12 s values) and 26³ (h = 0.4, all 12 s values, 190 s on 8 cores), box ±4.8–5.
With n₃ = cosΘ and φ = atan2(n₂, n₁) of the committed κ = 0.5 knot: **n(s) = (sin(sΘ)cosφ, sin(sΘ)sinφ, cos(sΘ))**, s = 0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.9, 0.94, 0.97, 0.99, 0.995, 1. |n| = 1 throughout.
- **Q(s) (DERIVED):** 0 for s < 1 (the polar angle stays below its maximum Θ_max < π, so the image misses the south pole, a non-surjective map has degree 0); Q = 1 at s = 1 (committed value 1.0000). So the Hopf charge jumps at the end point, where the n₃ = −1 ring appears; it is not smooth.
- **Control (Q = 0 for every s):** same Θ and s, azimuth set to φ = 0 (n = (sin sΘ, 0, cos sΘ), a non-twisted bump).

## Results (h = 0.4; h = 0.6 in brackets; signed, lowest pair |E|)
| s | knot min \|E\| | knot 2nd level | control min \|E\| |
|---|---|---|---|
| 0 | 2.000 | – | 2.000 |
| 0.6 | 1.033 [1.242] | 1.034 | 1.924 [1.926] |
| 0.9 | 0.666 [0.895] | 1.267 | 1.812 [1.817] |
| 0.99 | 0.656 [0.870] | 1.298 | 1.774 [1.780] |
| 1.0 | 0.656 [0.868] | 1.301 | 1.769 [1.776] |
- Every level sits at ± symmetric positions on all s; the lowest positive level stays > 0 and the lowest negative < 0 for all 12 s on both grids. **Sign changes: none; the minimum |E| over the path is 0.656 (h = 0.4), 0.868 (h = 0.6), reached at s = 1.** Finer resolution lowers the endpoint |E| (0.87 → 0.66) but does not drive it to zero. A trend continuing to h → 0 cannot be ruled out (two resolutions only), so this is a coarse-grid statement.
- The knot's lowest level and its ~4-fold partner enter the gap smoothly from s ≈ 0.2 and flatten for s ≳ 0.85. The control's lowest level only drifts from 2.00 to 1.77 (no bound state).
- **Why no crossing is not surprising:** |n| = 1 fixes the vacuum gap at g everywhere, so nothing forces the gap to close when Q changes; the Hopf charge changes only at s = 1 by a singular step. In Ran et al. (CITED, arXiv:1003.1964) the order parameter's magnitude can vanish, so the gap must close; the setups differ. Their result is therefore not directly the test here.

## Pass/fail
Fail by the stated criterion (a count of zero, not one). Preliminary: coarse grids, one g, ASSUMED path, Wilson term ASSUMED (PHY-95), multiplicities UNVERIFIED, Q only deduced (not computed) along the path. Unresolved: a different path (e.g. a texture whose |n| can pass through zero, or a path through Q = 1 knots of varying size) might show the crossing; this one does not.
Consistency with PHY-95: the s = 1 endpoint reproduces its g = 2 level (0.656 and 0.868 on h = 0.4, 0.6).

**Labels:** CITED: Ran, Hosur & Vishwanath (arXiv:1003.1964, fetched in PHY-95). DERIVED: Q(s) for s < 1 by non-surjectivity; the level table. ASSUMED: the path and control, g = 2, Wilson term, fixed background. UNVERIFIED: h → 0 behaviour, multiplicities. No paper edit; no outreach.
