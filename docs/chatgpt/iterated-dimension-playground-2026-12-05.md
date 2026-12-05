# Iterated dimension playground: does "every dimension have dimensions" give 4 → 2? (PHY-80, 2026-12-05)

- **Page (interactive):** [Iterated dimension playground](https://cursor.com/canvas/store-54e99075-67b7-43bc-8590-c2cd7456fd75/a4310954-f02b-47c3-9679-d1f272bfe381). You set the iteration rule and the knobs, and the d_s-versus-scale curve updates live.
- **Script:** [physics/iterated_dimension.py](physics/iterated_dimension.py) (NumPy only, deterministic). Output: [results](physics/iterated_dimension_results.txt), [json](physics/iterated_dimension_results.json), [fractal-piece tables used by the Page](physics/iterated_dimension_fractal_tables.json).
- **Motivation:** Dan's intuition is that dimensions are layered or fractal ("every dimension has dimensions"), and the goal is to play with the iteration rules. PHY-78 (commit 699c021) measured spectral dimension and found that a Kaluza–Klein circle gives 4 → 3. Quantum gravity reports 4 at large scales flowing to about 2 at small scales.

## 0. Bottom line (plain words)

1. **Stacking spaces on every point only ever adds dimensions up close (DERIVED, exact).** For a product space, return probabilities multiply, so d_s adds. Each compact factor contributes d_s = 2s⟨λ⟩_s ≥ 0. Circles, spheres, fractal pieces, any number of copies, any shrink ratio, any number of levels: d_s never drops below the large-space D. The scan covered 5 layer types × 1–6 copies × 3 ratios × up to 8 levels, and min(d_s − D) = 0.
2. **4 → 2 needs the opposite iteration (DERIVED within an ASSUMED model).** The rule has to *thin out* or *slow down* space at each finer level: keep m of the b^D sub-blocks and slow the walk by τ per level. Inside the iterated range this gives d_s = 2 ln m / ln τ, so **4 → 2 requires τ = m** with b² ≤ m ≤ b⁴. All 25 tested τ = m rules give 4 far away and 2 ± 0.1 up close (D = 4, 8 levels). Two simple members of this family:
   - **No holes, pure slow-down:** m = b⁴ and τ = b⁴, i.e. d_w = 4. This is the isotropic analogue of Hořava's anisotropic scaling.
   - **Holey sheets:** m = b², τ = b². At small scale space is "2D-sheet-like" with ordinary diffusion.
   Everything in between works too, because only the ratio ln m / ln τ matters.
3. **Mixed rules:** a 4 → 2 thinning rule with any stacked layer on top (e.g. one circle at the finest level) goes back *up* at the smallest scales (to 4.998 with one circle). Thinning and stacking pull in opposite directions.
4. **Finite iteration:** with n levels the thinned band spans about n·log₁₀τ decades of diffusion time. Below the finest level the curve returns to D. A *permanent* 2 at the very smallest scales would need infinitely many levels or a genuinely fractal bottom layer.
5. **Log-periodic ripples (fractal fingerprint):**
   - **Real fractals have them (DERIVED + CITED).** On the exact level-7 Sierpinski gasket the ripple period in ln s is 1.595 against ln 5 = 1.609 (amplitude 0.038 after detrending), matching the discrete-scale-invariance picture (Akkermans–Dunne–Teplyaev).
   - **In the thin model only the period is robust.** The period is ln τ. The *size* of the ripple (0.0012–0.19 across the 4 → 2 family, not monotonic in b) depends on the smooth per-level step shape, which is a modeling choice. So the model **does not predict** the ripple amplitude (UNVERIFIED).
6. **What it means for Dan's picture.** The intuition that dimension is scale-dependent and iterated is sound. But the literal "each dimension carries extra dimensions" rule runs the wrong way for quantum gravity: it gives 4 → 5, 6, … up close (KK, string-like). The quantum-gravity flow corresponds to an iteration that makes space *sparser or stickier* at each finer level, so it is "forgiving" in the sense of absorbing the walker rather than giving it more room.

## 1. Definitions and method

- **CITED (1105.6098, eq. 1.1):** spectral dimension d_s(s) = −2 d ln P(s) / d ln s, with P the heat-kernel return probability at diffusion time s.
- **Product rule (DERIVED, exact):** P_{A×B} = P_A·P_B, so d_s(A×B) = d_s(A) + d_s(B). For a compact factor with spectrum {λ}, d_s = 2s Σλe^{−λs}/Σe^{−λs} ≥ 0.
- **STACK rule (exact):** level j = 1..n carries `copies` factors of one type, with size R_j = r^{j−1} (ASSUMED convention: largest level has size 1).
  - Circle: λ = n²/R².
  - Sphere S²: λ = l(l+1)/R² with degeneracy 2l+1.
  - Below s = 10⁻⁴R², the Weyl limits are used (S¹ → 1, S² → 2 − 2s/(3R²)), with error < 10⁻⁶.
  - Fractal pieces: exact graph-Laplacian spectra (NumPy `eigvalsh`) of the level-7 gasket (3,282 vertices), level-4 carpet (4,096 cells) and level-3 sponge (8,000 cells). Each is tabulated as d_s(log₁₀ s_graph) on a 1/16-decade grid, with a piece of side R using hop length R/side (ASSUMED convention).
- **THIN rule (MODEL, ASSUMED form):**
  P(s) ∝ ∫dk k^{D−1} ρ(k) e^{−sF(k)},
  ρ = Π_j (1+q x_j²)/(1+x_j²),
  F = k² Π_j (1+c x_j²)/(1+x_j²),
  x_j = k r^{j−1}, q = m r^D, c = τ r².
  - Deep in the iterated range ρ ∝ k^{d_f−1} and F ∝ k^{d_w}, with d_f = ln m / ln b and d_w = ln τ / ln b, so P ∝ s^{−d_f/d_w} and **d_s = 2 d_f/d_w = 2 ln m / ln τ** (DERIVED from the form).
  - d_s = 2 d_f/d_w is the standard fractal relation (CITED: 1804.06549 quotes the gasket case; 1706.03410 uses d_w = 2H/d_s).
  - This dispersion-to-d_s route is the method of Sotiriou–Visser–Weinfurtner (CITED 1105.6098). With m = τ = b^{2z} (no holes) it is the isotropic analogue of a Lifshitz dispersion k^{2z}. Hořava's anisotropic version gives d_s = 1 + D/z (CITED 0902.3657).
- **The Page uses the same formulas in JavaScript.** Spot checks agree with the Python reference: at the CDT-like preset, d_s(10⁻⁴) is 2.0085 (JS) vs 2.0085 (Py); the KK circle at s = 1 is 3.9980 in both; S² at s = 1 is 1.25051 in both.

## 2. Validation (all DERIVED unless marked)

| Check | Result |
|---|---|
| V1 plain R^d through the THIN integral with zero levels | d = 1, 2, 3, 4 recovered; max error 6.9×10⁻⁶ (d=1), ≤ 10⁻¹⁰ (d ≥ 2) |
| V2 Z³ × C₁₆ lattice vs PHY-78 table (s = 1…256) | 4.84, 4.37, 4.14, 4.05, 3.75, 3.16, 3.01, 3.00 vs PHY-78 4.83, 4.37, 4.15, 4.05, 3.75, 3.16, 3.01, 3.00; max diff 0.010 (last-digit rounding) |
| V2 Z³ × C₈ lattice vs PHY-78 | 4.84, 4.35, 3.87, 3.22, 3.03, 3.01, 3.01, 3.00 vs 4.83, 4.35, 3.87, 3.23, 3.03, 3.01, 3.01, 3.00; max diff 0.010 |
| V2 continuum R³ × S¹ (circumference 16 / 8) | 4.00 → 3.72 (s=16) → 3.14 (s=32) → 3.00 / 3.99 (s=2) → 3.72 (s=4) → 3.14 (s=8) → 3.00: the same 4 → 3 crossover without lattice artefacts |
| V3 gasket, level-ratio estimator 2 ln 3 / ln(λ₁(n−1)/λ₁(n)) | 1.5213, 1.4085, 1.3784, 1.3694, **1.3666** (levels 3–7) vs **CITED 2 ln 3/ln 5 = 1.36521** |
| V3 gasket ripple | best-fit period 1.595 in ln s vs ln 5 = 1.609; amplitude 0.038 |
| V3 carpet, level ratio (m = 8) | 1.9011, 1.8174, **1.8069** (levels 2–4) vs **CITED 1.80525** (Barlow–Bass–Sherwood, quoted in 1706.03410) |
| V3 sponge, level ratio (m = 20) | 2.6256, **2.5324** (levels 2–3) vs 2H/d_w = 2(ln 20/ln 3)/2.02026 = **2.6995** (d_w CITED 1706.03410). **UNVERIFIED**: three levels are not converged, and the trend moves away from 2.70. A level-4 sponge (160,000 cells) needs a sparse solver; not run. |
| V3 raw window means on the finite pieces | gasket 1.24, carpet 1.54, sponge 2.15, biased low by the finite-size roll-off (zero mode). This is why the level-ratio estimator is used for the comparison; the Page shows the raw finite-piece curves as they are. |
| V4 THIN model reproduces exact exponents | gasket-like (D=2, b=2, m=3, τ=5) plateau 1.3775 vs 1.3652; carpet-like (b=3, m=8, τ=3^2.09675) 1.8062 vs 1.8055; sponge-like (D=3, b=3, m=20, τ=3^2.02026) 2.7006 vs 2.6995; Lifshitz-like (D=4, b=2, m=τ=16) 2.0255 vs 2.0000 |

## 3. Which iteration rules give 4 → 2

| Rule family | 4 far away? | Small-scale value | 4 → 2? | Label |
|---|---|---|---|---|
| Stack circles / spheres / fractal pieces (any copies, ratio, levels) | yes | D + Σ copies·(layer dims), e.g. 5, 10, 100 | **never** (min d_s − D = 0) | DERIVED, exact |
| Thin with τ = m (25 rules tested: b = 2, 3, 4, 5, 10; m = b², b^2.5, b³, b^3.5, b⁴) | yes (≥ 3.98 at s = 10⁵) | 2.000–2.080 | **yes, all 25** | DERIVED (MODEL) |
| Thin with τ ≠ m (45 rules) | yes | 2 ln m / ln τ (max offset from formula 0.082) | only if 2 ln m/ln τ is within 0.1 of 2 (3 rules) | DERIVED (MODEL) |
| Thin 4 → 2 plus a stacked circle at the finest level | yes | 4.998 | no, goes back up | DERIVED |
| CDT (measured) | 4.02 ± 0.1 | 1.80 ± 0.25 | reference | CITED hep-th/0505113 |
| Hořava z = 3, 3+1 | 4 | 2 | reference | CITED 0902.3657 |

**Ripples on the τ = m family (peak-to-peak in the plateau; MODEL, amplitude UNVERIFIED):**

| Shrink ratio | Values |
|---|---|
| b = 2 | 0.12–0.19 |
| b = 3 | 0.03–0.07 |
| b = 4 | 0.015–0.031 |
| b = 5 | 0.010–0.023 |
| b = 10 | 0.0012–0.105 |

The period is ln τ (robust). The amplitude depends on the assumed smooth per-level step, so it is not a prediction. The exact gasket (V3) is the trustworthy statement that real self-similar structures ripple with period ln(time factor).

## 4. Presets on the Page

| Preset | Setting | Result |
|---|---|---|
| Plain 3D | flat | 3 |
| Kaluza–Klein one circle | D=3, one circle | 4 → 3 |
| String-like 6 small dims | D=4, six circles | 10 → 4 |
| Layers within layers | D=3, circles at 4 levels | 7 up close → 3 |
| Fractal sponge | D=3, keep 20/27, τ = 3^2.02026 (CITED d_w) | 3 → 2.70 up close |
| CDT-like 4 → 2 attempt | D=4, b=2, m=τ=16, 8 levels | 4 → 2 over ~8 decades, then back to 4 |
| Mixed | CDT-like + circle at level 8 | 4 → 2 → 5 |

## 5. Labels

- **DERIVED:** product rule; d_s ≥ 0 per compact factor; stacking never lowers d_s; THIN-model plateau 2 ln m/ln τ; τ = m condition; KK 4 → 3 reproduction; level-ratio estimates; gasket ripple period.
- **ASSUMED:** level sizes r^{j−1}; fractal-piece hop length = side/size; the smooth mean-field THIN form (per-level factors (1+qx²)/(1+x²), (1+cx²)/(1+x²)); D = 4 as the "large-scale" target dimension.
- **CITED (fetched 2026-12-05):**
  - hep-th/0505113: CDT D_S(σ) = 4.02 − 119/(54+σ); 4.02 ± 0.1 large, 1.80 ± 0.25 small.
  - 0902.3657: d_s = 1 + D/z; z = 3 gives 4 → 2.
  - 1105.6098: dispersion → spectral dimension; definition eq. 1.1.
  - 0903.3681: log-periodic heat-kernel oscillations from complex dimensions.
  - 1804.06549: gasket d_s = 2 ln(d_E+1)/ln(d_E+3).
  - 1706.03410: carpet d_s = 1.80525 (quoting Barlow–Bass–Sherwood); d_w = 2.09675 (carpet), 2.02026 (sponge); H = ln(b^d − m)/ln b.
- **FITTED:** gasket ripple period and amplitude (sinusoid fit after quadratic detrend).
- **UNVERIFIED:** sponge d_s convergence; THIN-model ripple amplitudes; any physical identification of "blocks kept" or "slow-down" with Dan's medium.

## 6. Open questions

- What physical mechanism in the medium would make each finer level *slower* by exactly as much as it has blocks (τ = m)? CDT and asymptotic safety get it from fluctuating geometry, which is the same metric/elastic sector PHY-73, PHY-76 and PHY-78 found missing.
- Can a rule be found that is 4 → 2 *and* hangs gauge layers (KK circles) at the scale where they are needed, without the circle pushing d_s back up? On the Page, only if the circle sits below the finest thinned level, or above the thinning band.
- Sponge level 4 with a sparse eigen-solver, to settle the 2.53 vs 2.70 question.
