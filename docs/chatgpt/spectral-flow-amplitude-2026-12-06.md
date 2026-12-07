# Spectral flow with a varying order-parameter amplitude (PHY-97, 2026-12-06), PRELIMINARY

Script [`physics/spectral_flow_amp.py`](physics/spectral_flow_amp.py) + [`physics/spectral_flow_amp_plot.py`](physics/spectral_flow_amp_plot.py), results [`physics/spectral_flow_amp_results.txt`](physics/spectral_flow_amp_results.txt),
plot [`physics/spectral_flow_amp.png`](physics/spectral_flow_amp.png), data `physics/spectral_flow_amp_data_h0.{4,6}.json`. Reuses the PHY-95/96 operator and solver. Repo notes only; no paper edit.

**Verdict: FAIL (preliminary): no ± pair crosses E = 0 along the straight-line amplitude path, and none comes close.** The path does pass (nearly) through |m| = 0 at s = 1/2, but the lowest levels there are still at |E| = 1.07 (h = 0.4) and 1.13 (h = 0.6), i.e. far from 0. So the Ran–Hosur–Vishwanath exactly-one-pair crossing is not reproduced in this setup. The control also shows none (Q = 0, as expected).

## Setup (ASSUMED path)
H = α·p + g β Σₐ mₐ τₐ + Γ₇ Wilson term (PHY-95), g = 2 (1/L₀), **m(s) = (1 − s) e₃ + s n_target, not normalized**, s = 0, 0.2, 0.35, 0.42, 0.46, 0.48, 0.5, 0.52, 0.54, 0.58, 0.65, 0.8, 0.9, 1 (denser near 0.5); 17³ (h = 0.6) and 26³ (h = 0.4), the lowest 16 levels (signed, Rayleigh–Ritz residuals < 10⁻⁴).
- **Knot target:** the committed relaxed κ = 0.5 knot (Q = 1). m vanishes where n_target = −e₃ at s = 1/2. Where m is uniform H² = p² + g²|m|² (DERIVED), so the local gap is g|m| and can close only where |m| → 0.
- **Resolved zero?** Only partly: the minimum of |m| over the lattice at s = 0.5 is 0.22 (h = 0.6) and 0.08 (h = 0.4), because the n = −e₃ ring is sampled coarsely (min n₃ = −0.90 and −0.99). The zero set is a thin ring that exists exactly at s = 1/2 only (for other s the minimum |m| = |1 − 2s|).
- **Control:** the same straight line toward the untwisted bump n_c = (sinΘ, 0, cosΘ) (Q = 0). It also reaches −e₃ where Θ = π, so it ALSO passes through |m| ≈ 0.08–0.22 at s = 1/2 (stated, not avoided).
- **Second path:** not run (kept within the cap).

## Results (lowest pair |E|; the second level in brackets)
| s | knot h = 0.4 | knot h = 0.6 | control h = 0.4 |
|---|---|---|---|
| 0 | 2.000 | 2.000 | 2.000 |
| 0.35 | 1.425 | 1.451 | 1.672 |
| 0.5 | 1.069 (1.330) | 1.129 (1.374) | 1.549 |
| 0.65 | 0.754 | 0.872 | 1.524 |
| 0.8 | **0.572** (1.115) | **0.757** (1.210) | 1.595 |
| 1.0 | 0.656 | 0.868 | 1.769 |
- **Crossings: 0 for the knot path (both grids), 0 for the control.** The lowest positive level stays > 0 and the lowest negative < 0 at all 14 s on both grids. The spectrum is ± symmetric throughout.
- The knot's lowest pair falls from the gap edge to a minimum of 0.57 (h = 0.4) or 0.76 (h = 0.6) near s ≈ 0.8, then rises to the s = 1 values of PHY-96. The minimum is not near zero and moves down by ~25 % with resolution; a continued trend to h → 0 cannot be excluded (two grids).
- **Why the dip at |m| ≈ 0 does not close the gap (interpretation, UNVERIFIED):** a zero of m confined to a ring of vanishing width at one value of s is too small to host an in-gap state, since the Dirac operator is continuous in m and the localized region has no volume. The lattice cannot resolve it either.
- The control stays at |E| ≥ 1.52, so there is no bound state or flow, consistent with Q = 0 (and with the result that a bump alone does not bind).

## Link to Dan's vacuum-phase-switch idea (one line, no overclaiming)
A path through ρ = 0 is how Q can change smoothly in this class of models, and a local dip of the amplitude is the model-language analogue of a local change of vacuum phase; this run shows that such a dip alone, here on a thin ring, does not bind or pump a fermion level.

## Pass/fail
Fail by the stated criterion (zero crossings, not one). Preliminary: coarse grids, one g, one straight-line path (ASSUMED), Wilson term ASSUMED, multiplicities UNVERIFIED, the ring zero not well resolved. What could still show a crossing: a path with an extended or point zero of m (e.g. a hedgehog-type zero), a larger g, or finer lattices; none tried.

**Labels:** CITED: Ran, Hosur & Vishwanath, arXiv:1003.1964 (fetched in PHY-95). DERIVED: H² = p² + g²|m|² for uniform m; the level table. ASSUMED: the path, control, g = 2, Wilson term, fixed background. UNVERIFIED: the interpretation of the null result, h → 0 behaviour. No paper edit; no outreach.
