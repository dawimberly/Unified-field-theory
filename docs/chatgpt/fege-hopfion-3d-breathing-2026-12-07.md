# PHY-115 — FeGe 3D hopfion ring: where does the m=0 breathing line land? (PRELIMINARY)

**One question:** in a full 3D FeGe hopfion (closed twisted skyrmion tube), where does PHY-114's m=0 helicity–breathing line land, and does curvature/twist split it?

**Short answer (PRELIMINARY, coarse grid, one stabilization):** a relaxed Q = +1.000 hopfion was obtained only in a thin anchored slab at low field (h = B/B_D ≤ 0.2; it unwinds at h = 0.35, and at h = 0.4–0.5 in a thinner slab), so the PHY-114 field points (100/200 mT) could **not** be reproduced in 3D with this stabilization. At h = 0.2 (40 mT) the rotor kick and the out-of-plane pulse give **the same spectrum** (rotor = breathing survives in 3D). The dominant breathing line is **ω' = 0.468 → 2.62 GHz**, accompanied by a second m=0 line at **ω' = 0.556 → 3.11 GHz** (a split partner, Δf ≈ 0.49 GHz, ratio 1.19) plus helicity-weighted lines at 0.751/0.817 (4.20/4.57 GHz) and 1.046 (5.85 GHz). The 3D line sits **well above** both the bulk gap at that field (ω' = h = 0.2 → 1.12 GHz) and the 2D-proxy extrapolation (0.84 h → 0.94 GHz): in the slab the ring's breathing is set by confinement/curvature, not by the field. So: **yes, it shifts strongly (×2.8 vs the proxy scaling) and it splits into at least two m=0 lines** — but the comparison is not at matched conditions (see caveats).

## Setup
- LLG reduced units as PHY-114 (DERIVED): ℓ = A/D = 5.57 nm, B_D = D²/(2MsA) = 199.5 mT, f unit γB_D/2π = 5.590 GHz; b = 4∇²m − 4∇×m + h ẑ; no demag (ASSUMED).
- Constants CITED, re-fetched 2026-12-07 11:39 CST: A = 4.75 pJ/m, D = 0.853 mJ/m², Ms = 384 kA/m — Zheng et al., Nature 623, 718 (2023), https://pmc.ncbi.nlm.nih.gov/articles/PMC10665190/ ; γ_e = 1.76085962784e11 s⁻¹T⁻¹ — NIST, https://physics.nist.gov/cgi-bin/cuu/Value?gammae
- Stabilization (ASSUMED, Tai–Smalyukh-type): slab with m = +ẑ fixed on top/bottom planes (perpendicular anchoring), periodic in x,y. Grid 40×40×20, dx = 0.7ℓ (28ℓ × 28ℓ × 13.3ℓ = 156 × 156 × 74 nm). Initial state: Hopf map (a0 = 4ℓ), mirrored (FLIP) with helicity π — the only one of 8 (sign × helicity) trials that kept Q ≈ ±1 at h = 0.
- Relax: projected gradient flow, DT = dx²/30 (the first attempt with DT = 0.2dx² was unstable and gave Q ≈ −127, discarded). Hopf charge by FFT Whitehead integral on a cube-padded copy.
- Ringdown: RK4, dt = 0.02, α = 0.001, T' = 250. Kicks: rigid isorotation by 0.05 rad (rot), +0.02 B_D field pulse for t' < 1 (oop), uniform 0.02-rad tilt about y (ip). Signals: reversed volume N, helicity-weighted moment, ring radius ⟨ρ⟩, ⟨|z|⟩, M+ = Mx + iMy. Hann window, 8× zero-pad.

## Results (h = 0.2, 40 mT; Q = +1.000 after relax; ring radius ⟨ρ⟩ = 8.32ℓ = 46 nm)
| line | ω' | f (GHz) | seen in | id |
|---|---|---|---|---|
| B1 | 0.468 | 2.62 | N, ⟨ρ⟩, ⟨|z|⟩ (dominant), rot = oop | m=0 breathing (3D) |
| B2 | 0.556 | 3.11 | ⟨ρ⟩ (≈ equal to B1), helicity, N weak | m=0 split partner (radial vs tube breathing — UNVERIFIED id) |
| H1/H2 | 0.751 / 0.817 | 4.20 / 4.57 | helicity (dominant) | twist/helicity modes |
| C | 1.046 | 5.85 | N, ⟨|z|⟩ | possibly B1+B2 combination (1.024) or separate mode — UNVERIFIED |
| low | 0.104 | 0.58 | ⟨ρ⟩ only | likely residual relaxation drift (N drifted ~2% during ringdown) — UNVERIFIED |

- Reference values at h = 0.2: bulk magnon gap ω' = h → 1.12 GHz (DERIVED); 2D-proxy extrapolation 0.84h → 0.94 GHz (ASSUMED: PHY-114 ratio measured only at h = 0.5, 1.0). Shift of B1 vs proxy scaling: ×2.8; vs PHY-114's h=0.5 2D line (2.37 GHz): +0.25 GHz at 1/2.5 the field.
- Selection rule: Mx = My = 0 to machine precision under rot and oop kicks (the C4-symmetric ring has ∫m_⊥ = 0, DERIVED as PHY-113), so breathing lines need **out-of-plane** rf; uniform in-plane rf couples only to m = ±1 / uniform-precession content (ip results below). Consistent with Bo et al. APL 119, 212408 (2021): "breathing and rotating modes could hybridize in hopfions under z-direction excitations" (CITED, abstract via https://scispace.com/papers/spin-excitation-spectrum-of-a-magnetic-hopfion-2y8vll7me1 ; no numbers taken; their hybridized (b,r) modes plausibly correspond to B1/B2/H1/H2 here, not verified).
- Q factor (ASSUMED Q ≈ 1/(2α), circular-mode estimate): α = 0.003 → Q ≈ 170 (linewidth ≈ 16 MHz at 2.62 GHz); α = 0.066 → Q ≈ 7.6 (≈ 0.35 GHz, comparable to the B1–B2 splitting of 0.49 GHz, so the split would be barely resolvable at high damping).

- In-plane kick (ip, uniform 0.02-rad tilt): M+ rings at CCW lines ω' = 0.405, 0.594, 0.666, 0.795 (2.27, 3.32, 3.72, 4.44 GHz; all counter-clockwise viewed from +z), i.e. m = ±1-type/uniform content. The breathing line B1 appears in N at only **1/80** of its rot-kick amplitude (|FFT| 577 vs 4.64e4; oop pulse 1.94e4) — second-order leakage, consistent with the linear selection rule. The ip kick's N and helicity are dominated by the 0.104 (0.58 GHz) feature, supporting the reading that it belongs to the slow background/relaxation sector (caveat 2) rather than to the ring. |M_⊥| decayed 307 → 24 over T' = 250 (no conical runaway within the run).

## Caveats
1. **Not matched to PHY-114 field.** Hopfion only stays Q = 1 at h ≤ 0.2 in this slab; at h = 0.35 (NZ = 20) and h = 0.4–0.5 (NZ = 12) it unwinds (Q → ~0.06–0.09). The "same internal field" comparison therefore relies on extrapolating the 2D proxy (ASSUMED).
2. **Background is metastable.** DERIVED for the pinned slab: lowest xy-uniform mode ω' = h − 1 + 4π²/L_z² = −0.58 at h = 0.2 (L_z = 13.3ℓ), i.e. the uniform state is linearly unstable to a conical twist; it survives only because the symmetric ring has zero k_xy = 0 transverse component. The in-plane kick seeds exactly that sector. Real FeGe plates (Zheng: 180 nm, rings ~200 mT) are thicker and include demag — this slab is a toy.
3. Coarse grid (2–3 cells across the tube core), no refinement, no dt check, single run, relaxation not fully converged (N creeping ~2%). Mode IDs for B2, C, low are UNVERIFIED. No demag. No tuning done.
4. Low-α (0.001) ringdown, T' = 250 → resolution Δω' ≈ 0.025 (0.14 GHz); B1/B2 are 3.5 bins apart.

## Files
- `physics/fege_hopfion_3d.py` (relax + ringdown), `physics/fege_hopfion_3d_report.py` (FFT/GHz), `physics/fege_hopfion_3d_results.txt`.
- Run: `FLIP=1 HEL0=3.1416 fege_hopfion_3d.py 0.2 40 20 0.7 4.0 200 250 rot,oop,ip` (~8 min, 1 core).
