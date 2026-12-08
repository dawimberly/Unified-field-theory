# Knot-size collapse check: does setting the Diósi–Penrose R0 to Dan's knot size close Claude's loophole? (2026-12-07, PRELIMINARY)

Run under [METHODS.md](METHODS.md). Arithmetic only. Labels: CITED, DERIVED, ASSUMED, FITTED (none), UNVERIFIED.

## Pass/fail rule (written before computing)
**PASS** if at least one knot-derived R0, taken as it stands from the PHY-106 knot sizes, is at or above the XENONnT 2026 95% bound R0 > 4.5×10⁻¹⁰ m, **with no extra free parameter** (no rate suppression, no cutoff, no rescaling of the knot size). **FAIL** otherwise. The reported factor is bound ÷ R0. Because the DP radiation and heating rates scale as R0⁻³, the rate at the knot size exceeds the rate at the bound by (bound ÷ R0)³.

## 1. The knot sizes, verified from the repo (CITED, repo values)
Source: [size-and-delay-residual-2026-12-06.md](size-and-delay-residual-2026-12-06.md) (PHY-106) and its output [physics/size_bound_check_results.txt](physics/size_bound_check_results.txt). The knot is the Faddeev–Skyrme ground state. Its rms size is R = 2.185 L_unit, with L_unit set by identifying the knot mass M_gs with m_e c².

| ħ̃ | R_rms (m) | in results file |
|---|---|---|
| 0.15 | 7.13×10⁻¹² | yes (not quoted in the PHY-106 summary) |
| 0.25 | 4.40×10⁻¹² | yes |
| 0.50 | 2.30×10⁻¹² | yes |
| 1.00 | 1.38×10⁻¹² | yes |
| 1.50 | 1.17×10⁻¹² | yes |
| 1.77 | 1.15×10⁻¹² | yes |
| 2.00 | 1.14×10⁻¹² | yes (minimum over the table) |
| 3.00 | 1.26×10⁻¹² | yes |

The task's "roughly 1–4 pm" matches the PHY-106 summary "≈ 1.2–4.4×10⁻¹² m" for the rotor regime ħ̃ ≈ 0.25–1.8. Two corrections:
- The results file also has **7.13 pm at ħ̃ = 0.15**. That row is outside the rotor regime: [rotor-spectrum-2026-12-06.md](rotor-spectrum-2026-12-06.md) notes the collective-coordinate picture collapses to a tunnelling splitting for ħ̃ ≲ 0.2 (UNVERIFIED limit). I include it below as the most favourable case anyway.
- The minimum size is about **1.14 pm**, not ~2.9 ƛ_C rounded up to 1.2 pm. Nothing in the table is smaller.

## 2. Bounds (CITED, re-fetched this session)
- **XENONnT, PRL 136, 120201 (2026)**, [arXiv:2506.05507](https://arxiv.org/abs/2506.05507) v2, fetched this session: "R0 > 4.9 × 10⁻¹⁰ m [4.5 × 10⁻¹⁰ m] at 90 % C.L. [95 % C.L.]". **Confirmed.** The paper also says the DP rate scales "by the leading term proportional to R0⁻³".
- Other cutoffs from [collapse-gravity-bounds-2026-12-07.md](collapse-gravity-bounds-2026-12-07.md) (repo values, originally fetched from the sources listed there):
  - Gran Sasso Ge: R0 > 0.54×10⁻¹⁰ m (95%)
  - Majorana: R_DP ≈ 8.7×10⁻¹¹ m (erratum value)
  - Cu heat leak: R0 ≳ 4.6×10⁻¹² m
  - Penrose's own R0 in Cu: 4.3 pm

## 3. Mapping (ASSUMED)
R0 := the knot's rms size R. This is the loophole as posed: the smearing length of the mass density is the knot size instead of Penrose's nuclear zero-point spread. Nothing in Dan's notes derives this identification (ASSUMED). It also takes the Markovian (white-noise) DP dynamics.

## 4. Comparison (DERIVED)
| R0 = knot size | bound ÷ R0 (XENONnT 95%, 4.5×10⁻¹⁰ m) | rate excess (bound ÷ R0)³ | vs Gran Sasso 5.4×10⁻¹¹ | vs Majorana 8.7×10⁻¹¹ | vs Cu heat leak 4.6×10⁻¹² |
|---|---|---|---|---|---|
| 7.13 pm (ħ̃ = 0.15, outside rotor regime) | **63×** | 2.5×10⁵ | 7.6× | 12× | 0.65× (above the heat-leak bound) |
| 4.40 pm (ħ̃ = 0.25, top of rotor regime) | **102×** | 1.1×10⁶ | 12× | 20× | 1.05× |
| 1.14 pm (minimum) | **395×** | 6.2×10⁷ | 47× | 76× | 4.0× |

XENONnT 90% bound 4.9×10⁻¹⁰ m: 69× (7.13 pm), 111× (4.40 pm), 430× (1.14 pm).

**Cube-root check (DERIVED).** To lift 4.40 pm up to 4.5×10⁻¹⁰ m, the DP rate would need to be suppressed by f = (4.40/450)³ ≈ 9.3×10⁻⁷. To lift 7.13 pm, f ≈ 4.0×10⁻⁶. Any rate suppression relaxes the R0 bound only by f^(1/3), so a suppression of even 10³ moves 4.40 pm only to 44 pm.

**Only marginal case:** the weakest bound, the Cu heat leak (R0 ≳ 4.6 pm), is met only by the 7.13 pm row, which is outside the rotor regime. The X-ray bounds exclude every row.

## 5. Verdict (one line)
**FAIL.** Even the largest PHY-106 knot size (7.13 pm) is 63× below the XENONnT 95% bound, and the rotor-regime sizes (1.14–4.40 pm) are 102–395× below it. Setting R0 from the knot size leaves the exclusion about as strong as for Penrose's own 4.3 pm in Cu (104.7× below XENONnT 95%). The loophole is closed.

Labels: CITED (knot sizes from the repo files, XENONnT from arXiv, other bounds from the PHY-121 note), DERIVED (ratios, cube-root factors), ASSUMED (R0 = knot rms size, Markovian DP), UNVERIFIED (validity of the ħ̃ = 0.15 row). PRELIMINARY.
