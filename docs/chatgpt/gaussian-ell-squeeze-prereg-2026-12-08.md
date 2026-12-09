# PHY-147 prereg: Gaussian-smeared CQ gravity, ℓ window from the LPF × (Panda, Pedalino) squeeze (2026-12-08)

Status: PREREGISTRATION, committed and pushed before compute. Claude's next check from the PHY-145 review (errata-claude-review-phy145-2026-12-08.md, PHY-146). Approved by Dan ("Do it").

## Sources (fetched this session or last run; raw in /workspace/uft-work/runs/phy145 and phy147)
- **LPF noise floor:** S_Δg^½ = 1.74 fm s⁻²/√Hz above 2 mHz. Armano et al., PRL 120, 061101 (2018), abstract via PubMed 29481269 (CITED; also confirmed by Claude in PHY-146).
- **LPF test mass, now confirmed from a full source:** arXiv 1606.03637 (Helou et al., "LISA Pathfinder appreciably constrains collapse models"), fetched this session, Table: "M Mass 1.928 kg", "ρ Density 19881 kg/m3", "b Side length 46 mm" (CITED). The same paper says "S_F = 2D_C is the single sided spectrum", which supports the one-sided convention. TM separation 376 mm (CITED from the 2016 PRL search excerpt; used only for the c bracket).
- **Panda et al. 2024,** arXiv 2210.07289: Cs-133, Δz = 1.9 µm, λ ≤ 0.058 s⁻¹ (DERIVED in PHY-145 from Ĉ(70 s) = 2.86 ± 1.00 %, C_max = 0.5).
- **Pedalino et al. 2026,** arXiv 2507.21211: 172 kDa Na clusters, "diameter around 8 nm", grating period "d = 133 nm", λ ≤ 81 s⁻¹ (DERIVED in PHY-145: t = 2 × 0.983 m / 160 m s⁻¹, λt ≤ 1).
- **OSSW 2203.01982** Eq 23/30 (trade-off), 38 (local Newtonian back-reaction), 42 (σ_F²), E16 (λ). **OS26 2605.05375** Eq 5 text (ultra-local kernels, D0 ≥ 64π²G²/D2). All CITED, fetched last run.
- **NIST:** G, m_p, u, r_p (CITED, fetched last run).
- **Eöt-Wash Gaussian upper edge:** ℓ_max ≈ 35–50 µm (PHY-137 + review-3 errata; REPO).

## Model (as in PHY-130/136/137)
- m̂ is smeared by a Gaussian s_ℓ of width ℓ, with s̃(k) = e^(−k²ℓ²/2). The two-body potential is then −G m₁m₂ erf(r/2ℓ)/r, the PHY-137 Gaussian.
- The CQ kernels are ultra-local with respect to the smeared density m_ℓ: decoherence D0 δ, diffusion D2 δ, Newton drift via H_I = ∫Φ m_ℓ.
- In k-space this is a Gaussian decoherence kernel D̃0(k) = D0 s̃², a smeared drift s̃, and the mode-by-mode minimal diffusion D̃2(k) = s̃²/(8 D0 s̃²) = κ/D0, which is constant (white) in k. **The saturated (minimal) D2 = κ/D0 is used at each ℓ.**
- κ ∈ {1/8 (OSSW, primary), 1/4 (OS26 literal)}.
- Assumption A2: D0 and D2 are universal and Φ-independent.

## Observables under smearing (DERIVED from OSSW Eq 42, E16)
- **Force noise.** σ_F² as in PHY-145, with I(ℓ) = ∫|E_ℓ|² = 8 M² ∫₀^∞ dk F_sph(kR)² e^(−k²ℓ²).
  - LPF TM: equal-volume sphere, R = 0.6204 × 46 mm (ASSUMED shape). Limits: ℓ ≪ R gives 24πM²/(5R), as in PHY-145; ℓ ≫ R gives 4√π M²/ℓ.
  - Incoherent constituent terms are negligible (≤ 2.5e-14 of coherent, PHY-145).
  - D2_max(ℓ) = 3 S_Δg M² / (8 G² I(ℓ)(1 − c)), with c ∈ {0, 0.2}.
- **Decoherence.** λ(ℓ) = D0 ∫d³k/(2π)³ |m̃_A(k)|² e^(−k²ℓ²) · 2[1 − sinc(kΔx)] (angle-averaged), so D0_max(ℓ) = λ_max / [that integral].
  - Mass structure, hierarchical incoherent + coherent (ASSUMED homogeneous spheres at each level): |m̃_A|² = m_p² F(k r_N)² · [N A + N A² F(kR_n)² + N² A² F(kR_A)²], where N is the number of nuclei of mass number A.
    - **Cs:** N = 1, A = 133, no cluster term, Δx = 1.9 µm.
    - **Na cluster:** N = 172000/23, A = 23, R_A = 4 nm (diameter "around 8 nm"), Δx = d = 133 nm (ASSUMED: superposition size taken as the grating period).
    - r_N = 1 fm; R_n = 1.2 A^(1/3) fm (ASSUMED, standard nuclear radius, not fetched).
  - Scaling regimes, stated in advance:
    - ℓ below nucleon size: as PHY-145, per-nucleon ∝ m_p²/r_N³.
    - r_N ≪ ℓ ≪ R_n: incoherent nucleons, λ ∝ N A m_p²/ℓ³.
    - R_n ≪ ℓ ≪ R_A (cluster only): incoherent nuclei, ∝ N A² m_p²/ℓ³.
    - R_A ≪ ℓ ≪ Δx: whole particle coherent, ∝ M_A²/ℓ³.
    - ℓ ≫ Δx: ∝ M_A² Δx²/ℓ⁵.
- **Margin(ℓ)** = log10(D0_max(ℓ) D2_max(ℓ)/κ). ℓ_min is the smallest ℓ with margin ≥ 0. ℓ_min(±tol) are where the margin reaches ∓2.30 dex: 2 orders plus log10 2 for the κ bracket (same rule as PHY-145, applied on the margin axis).

## ℓ scan
1e-16 to 1e-3 m, coarse log grid (40 points per decade is enough for the edges; no tuning).

## PASS / FAIL rule
- **PASS:** ℓ_min(+tol), the edge where the margin is ≥ +2.30 under the worst case of κ = 1/4 and c = 0 with the best bound, lies below ℓ_max = 35 µm, the conservative end of the Eöt-Wash edge. A nonempty window [ℓ_min, 35–50 µm] survives and is reported.
- **FAIL:** ℓ_min(−tol) ≥ 50 µm, so the Gaussian CQ model is excluded by the squeeze plus Eöt-Wash.
- **OVERLAP:** if the edges overlap within tolerance (ℓ_min band intersects 35–50 µm), I report that and name the deciding measurement.
- The LVK-based lower edge (≈ 10 nm, PHY-134) is not used here. This is the LVK-independent edge. Branch P (point constituents) is irrelevant for ℓ ≫ fm, because the smearing regulates; it is reported only for ℓ < 1 fm.
