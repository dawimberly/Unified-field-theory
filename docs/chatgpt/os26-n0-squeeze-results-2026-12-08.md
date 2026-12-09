# PHY-145 results: OS26-covariant n = 0 kernel, unsmeared drift, coherent terms and current data (2026-12-08, PRELIMINARY)

> **SEE ERRATA:** [errata-claude-review-phy145-2026-12-08.md](errata-claude-review-phy145-2026-12-08.md) (Claude review of PHY-145 = PHY-146, 2026-12-08). SOUND WITH CORRECTIONS. The section "Why Claude's 12.6 orders open (PHY-144) does not carry over" attributes the gap to bulk density; this is RETRACTED — Claude used the nucleon form factor, and the gap is from the 2022 OSSW inputs vs LPF/Panda inputs. Exclusion reproduced by Claude (−6.08 / −6.04 vs our −5.90 / −5.86 dex). Precise label: OS26 n = 0, universal Φ-independent kernels, unsmeared drift, m̂ resolved at ≲ 80 fm.


Prereg: `os26-n0-squeeze-prereg-2026-12-08.md` (commit 80b53da, pushed before compute). Code: `physics/phy145_os26_n0_squeeze.py`. Raw: /workspace/uft-work/runs/phy145/ (2605.05375, 2203.01982, 2507.21211, 2210.07289 PDFs + text, results.json, run.log). Sources and quotes are listed in the prereg.

## Verdict: **FAIL — OS26 n = 0 with an unsmeared Newton drift is EXCLUDED** (Branch M, primary; conditional on A1 and A2). Margin −5.7 to −6.2 dex, beyond the −2.30 dex tolerance for both normalisations. Branch P: FAIL by construction.

## Numbers (DERIVED unless marked)
- **LPF D2 ceiling.** Inputs: S_Δg^½ = 1.74 fm s⁻²/√Hz (CITED); M = 1.928 kg, a = 46 mm (CITED); equal-volume sphere R = 28.5 mm (ASSUMED shape); coherent I_self = 24πM²/(5R) = 1.96e3 kg² m⁻¹.
  - Incoherent nucleon self-terms are 2.5e-14 of that, so negligible.
  - **D2_max = 4.8e-13 kg² s m⁻³** (c = 0), or 6.0e-13 (c = 0.2).
- **Decoherence D0 ceilings** (Branch M, nucleons as homogeneous 1 fm spheres):
  - Panda 2024 (Cs, Δz = 1.9 µm, 70 s): λ_max = ln(0.5/0.0086)/70 s = 0.058 s⁻¹ → D0_max = 3.3e5 m³ s⁻¹ kg⁻².
  - Pedalino 2026 (172 kDa, t = 12.3 ms): λ_max = 81 s⁻¹ → D0_max = 3.5e5. The two independent experiments agree to within 0.04 dex.
- **Equivalent statement.** Saturating the trade-off at the LPF ceiling (κ = 1/8, 1 fm) forces **λ ≥ 346 s⁻¹ per nucleon**. That is 4.6e4 s⁻¹ for a Cs atom, which Panda bounds at 0.058 s⁻¹, and 6e7 s⁻¹ for the 172 kDa cluster, which Pedalino bounds at about 81 s⁻¹.

| Regulator | c | Panda, κ = 1/8 | Panda, κ = 1/4 | Pedalino, κ = 1/8 | Pedalino, κ = 1/4 |
|---|---|---|---|---|---|
| r_N = 1.0 fm | 0 | −5.90 | −6.20 | −5.86 | −6.17 |
| r_N = 1.0 fm | 0.2 | −5.80 | −6.10 | −5.77 | −6.07 |
| r_N = √(5/3)·r_p = 1.085 fm | 0 | −5.79 | −6.09 | −5.76 | −6.06 |
| r_N = 1.085 fm | 0.2 | −5.70 | −6.00 | −5.66 | −5.96 |

- **Branch P (point constituents):** Σm²/V = ∞, so D0_max = 0 and the trade-off is violated for any finite D2. **FAIL for any data.**
- **Regulator needed to reopen it:** r* ≈ **84–117 fm**, because λ ∝ r⁻³. The mass-density operator would have to be smooth on scales ≳ 100 fm (far beyond nucleon or nuclear size) for n = 0 to survive.

## Why Claude's 12.6 orders "open" (PHY-144) does not carry over
For the ultra-local kernel, λ = 2D0∫m², which is dominated by the densest structure the kernel resolves. With nucleon-scale structure (A1), ∫m² per nucleon is m_p²/V_N, about 1e14 times the bulk value. A calculation that uses continuum (bulk) density for the interferometer particle misses this factor. Claude's 2.7e-26 vs 1e-13 is consistent with a bulk-density treatment (UNVERIFIED: Claude's inputs were not given). The coherent treatment matters for σ_F (the LPF side, where it dominates and is used here). It does not matter for λ with a δ kernel.

## Assumptions the verdict hinges on
- **A1:** the mass density m̂ is resolved by the δ kernel down to nucleon size (1 fm). If the theory's physical regulator is ≳ 100 fm, the verdict flips to open. The verdict is robust to any r ≲ 80 fm.
- **A2:** D0 and D2 are universal constants (OS26's premise), so the LPF and interferometer bounds combine through D0·D2 ≥ κ. They are also Φ-independent.
- **The OSSW Newtonian normalisation** (Eq 42, E16, D1 = ½) is used for OS26's kernel. The factor-2 κ bracket (1/8 vs 1/4) is included. The G-placement mapping is ASSUMED. Any residual O(10) normalisation error is far inside the 5.7 dex margin.
- **λ_max conversions are ASSUMED.** Panda uses the 2σ-low contrast at 70 s. Pedalino uses λt ≤ 1, which is conservative. The noise is white, the LPF ASD is one-sided, the cube is modelled as a sphere, and the TM correlation is bracketed with c ∈ [0, 0.2]. Each of these is ≲ 0.3 dex.
- **The LPF test-mass geometry** comes from a search-result excerpt of the 2016 PRL, not the full PDF (CITED, excerpt).

## Consequences (PRELIMINARY)
- OS26's own ultra-local kernel, with an unsmeared Newton drift and fm-scale matter, is excluded by about 6 orders. For n = 0 the drift must be smeared, or the matter regulator must be ≳ 100 fm, or the kernel must be Φ-dependent. This agrees with OSSW's statement that the Φ-independent δ kernel is ruled out.
- This does not touch the n = 1 (Diósi–Penrose) branch of PHY-143, which is non-covariant, or Gaussian-smeared OS26 (the PHY-134/137 ℓ-window).
- No independent review yet.
