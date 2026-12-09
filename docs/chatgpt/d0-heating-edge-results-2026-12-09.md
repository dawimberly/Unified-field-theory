# PHY-149 results: D0-localisation heating lower edge, Gaussian-smeared CQ gravity (2026-12-09, PRELIMINARY)

> **Cross-reference (PHY-150):** [errata-claude-review2-phy147-2026-12-09.md](errata-claude-review2-phy147-2026-12-09.md) (Claude second review of PHY-147). Claude's DP-mapped estimate of the LPF heating/momentum-diffusion lower edge is ≈ 0.15 nm, about 5× above this note's 27–31 pm (direct lattice calculation); unresolved. Claude also quotes an X-ray emission bound (σ_DP > 4.94e5 fm → ≈ 9 nm; UNVERIFIED-by-us), not used here.


Prereg: `d0-heating-edge-prereg-2026-12-09.md` (commit 3df5c59, pushed before compute). Code: `physics/phy149_d0_heating_edge.py`. Raw: /workspace/uft-work/runs/phy149/ (results.json, run.log, margin_primary.txt, H_mass.txt, H_atom.txt, sources.txt, arXiv 1606.03637 and 2203.01982 text). Follows Significant item 1 of the PHY-148 errata.

## Verdict: **PASS — a heating-based lower edge exists, and Claude's 18–27 pm estimate is CONFIRMED.**
- **ℓ_min(heating) = 27 pm** (κ = 1/8, c0 = 1, approach A, c = 0; primary) and **31 pm** (κ = 1/4). Both sit inside the pre-registered [6, 81] pm confirmation band. The κ = 1/8 value is at the top of Claude's 18–27 pm range, and κ = 1/4 is 15 % above it.
- Over every pre-registered bracket the edge spans **22.5–47 pm** (48 combinations).
- This is about **100–130× above the decoherence-only edge** (≈ 0.2 pm, PHY-147).
- **Updated LVK-independent window for the Gaussian CQ model: ℓ ∈ [≈ 27–31 pm, 35–50 µm]**, about 6 orders wide. It is nonempty: at 35 µm the heating margin is +16 to +17 dex.

## Inputs (all re-fetched this session; labels)
| Input | Value | Source / label |
|---|---|---|
| LPF noise | 1.74 fm s⁻²/√Hz above 2 mHz (white, one-sided) | PRL 120, 061101 abstract via PubMed 29481269: CITED |
| TM mass, side, density | 1.928 kg, 46 mm, 19881 kg/m³ | arXiv 1606.03637 table: CITED |
| Alloy | 73 % Au / 27 % Pt, "mono-phasic" | arXiv 1606.03637 text and ESA COSMOS inertial-sensor page: CITED. Mass vs atomic % not stated: UNVERIFIED, so both run, and they give identical edges |
| Lattice constant | a = 4.0 Å (fcc) | arXiv 1606.03637: CITED. The density-implied a = 4.034 Å (+0.8 %) is consistent; DERIVED check |
| Atomic weights | Au 196.966569, Pt 195.084 | NIST: CITED |
| ħ, u, G | 1.054571817e-34, 1.66053906892e-27, 6.67430e-11 | NIST: CITED |
| Decoherence normalisation | λ = ∫∫D0 Δm Δm (OSSW E16) | OSSW 2203.01982 E15–E16: CITED. E14 carries a ½ that E16 drops; this is the c0 bracket (ASSUMED) |
| D2_max | 4.82e-13 (c = 0), 6.03e-13 (c = 0.2) | DERIVED, recomputed (PHY-147 formula, equal-volume sphere ASSUMED). D0_min = κ/D2_max = 2.59e11 for κ = 1/8, matching the brief's ≈ 2.6e11 |
| Nuclear masses | A·u | ASSUMED (electrons and p-vs-u mass difference ≲ 3e-4 in m²) |
| r_N = 1 fm, R_n = 1.2 A^{1/3} fm | | ASSUMED, **not edge-relevant**: at ℓ ~ 10 pm the nucleus is already coherent and point-like |

## Method (DERIVED)
- Γ0 = (D0/3) H(ℓ), with H = ∫d³k/(2π)³ k²|ρ̃|² e^(−k²ℓ²) = ∫|∇ρ_ℓ|².
- d⟨p²⟩/dt = 2ħ²Γ0, so S_F,heat = (4/3)ħ²c0·D0·H per axis and per TM.
- Budget: B = S_Δg M²/2 for one TM (the two TMs' heating is independent).
- **Approach A (primary, as specified):** D2 = D2_max, D0 = κ/D2_max, heating alone against the full budget.
- **Approach B (rigorous existence):** D2 is free, and total noise ≥ 2√(a h κ). B is stricter by 4^{1/5} = 1.32 in ℓ.
- H uses incoherent point-lump nuclei (nucleon-incoherent → coherent nucleus) for ℓ < 0.15 a = 60 pm. Beyond that it uses a static fcc lattice sum (mean mass) + Laue (disorder) + finite-body term.

## ℓ_min (pm), primary composition (mass %), c = 0
| κ | c0 | Approach A (primary) | A: ∓2.30 dex band | Approach B |
|---|---|---|---|---|
| 1/8 | 0.5 | 23.6 | 8.2–64.8 | 31.1 |
| 1/8 | 1 | **27.1** | 9.4–71.1 | 35.7 |
| 1/8 | 2 | 31.1 | 10.8–77.1 | 41.0 |
| 1/4 | 0.5 | 27.1 | 9.4–71.1 | 35.7 |
| 1/4 | 1 | **31.1** | 10.8–77.1 | 41.0 |
| 1/4 | 2 | 35.7 | 12.4–82.7 | 47.1 |

- Atomic-% composition gives identical values to 0.01 pm (the 73/27 ambiguity is irrelevant).
- c = 0.2 lowers the edges by about 4.5 %, to 22.5–45 pm.
- c0 and κ enter only through their product, so the edge scales as (c0·κ)^{1/5}, and doubling either gives +15 %.
- Each margin curve has exactly one sign change.
- **Against the prereg rule:** at c0 = 1 in approach A, ℓ_min is 27.1 and 31.1 pm, both inside [6, 81] pm. **CONFIRMED.**

## Margin curve (approach A, κ = 1/8, c0 = 1, c = 0; log10[budget / heating], positive = allowed)
| ℓ | 0.1 fm | 1 fm | 10 fm | 0.1 pm | 1 pm | 10 pm | 27 pm | 0.1 nm | 1 nm | 1 µm | 35 µm | 1 mm |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| margin | −21.6 | −19.9 | −17.1 | −12.2 | −7.2 | −2.2 | 0 | +3.9 | +12.0 | +15.1 | +16.7 | +18.1 |

- **ℓ ≲ r_N:** the nucleon-structure regime, slope ≈ 1 (H ∝ 1/ℓ).
- **From ≈ 10 fm to ≈ 60 pm:** slope **5** (H ∝ N M_nuc²/ℓ⁵, coherent point nuclei), exactly Claude's scaling. The numerical H at 20 pm is 6.66e27 against the analytic asymptote 6.62e27 (0.6 % apart; the difference is the 1/A nucleon-incoherent term).
- **Around a/4 to a/2 (≈ 0.1–0.2 nm):** the lattice sum switches the power law to e^(−G₁²ℓ²). The margin jumps by about 8 dex between 0.1 and 1 nm.
- **ℓ ≫ a:** only the Laue and finite-body surface terms remain, with slope ≈ 1 (H ∝ 1/ℓ, surface of the cube). The margin is +13 to +18 dex out to 1 mm.
- **Continuity at the switch (ℓ = 0.15 a):** the lattice and incoherent H differ by −0.06 dex (14 %). They agree to 1e-4 dex at 0.1 a, and the lattice H is lower beyond 0.15 a.

## What changes
- The Gaussian CQ model's LVK-independent lower edge moves from 0.2 pm (decoherence only, PHY-147) to **≈ 27–31 pm** once D0-heating of the LPF test mass is included. The window is [~30 pm, 35–50 µm].
- PHY-147's PASS verdict stands. (No comparison with PHY-134's numerical heating floor was made in this run.)
- The lower edges (≈ 30 pm heating, 0.2 pm decoherence, 10.6 nm LVK-conditional) are all matter-structure scales, as noted in PHY-148. No new testable-gravity prediction follows.

## Assumptions the result depends on
- **A2** (universal, Φ-independent D0, D2), and the **PHY-147 model**: m̂ and the drift smeared by the same Gaussian. Whether OS26 p. 13 smears the coupling or only the D0 kernel is **not** addressed here (queued next).
- c0 ∈ {0.5, 1, 2} and κ ∈ {1/8, 1/4} brackets (ASSUMED); the OS26 ↔ OSSW normalisation stays ASSUMED.
- White noise and a one-sided PSD; the heating of the two TMs independent; isotropic per-axis share 1/3 of Γ0.
- Static lattice. **One-line remark (not run):** Debye–Waller and thermal-diffuse scattering were not fetched or included. They redistribute weight between Bragg and diffuse terms and would change H at ℓ ≲ 0.15 a by O(1). The edge scales as H^{1/5}, so a factor-2 change in H moves ℓ_min by 15 %.
- Approach A (primary) lets D2 sit at its ceiling with all the budget; approach B (free D2) is stricter by 1.32× and is reported in the table.
- Equal-volume sphere for D2_max (PHY-147); Eöt-Wash upper edge (35–50 µm) taken from PHY-137 and not revisited.

## Next check (not run)
Derive from OS26 (p. 13, the Φ-variance smoothing) whether it smears the coupling m̂ (the PHY-147/149 assumption) or only the D0 kernel. The second reading gives D2 ∝ e^{+k²ℓ²} and restores the original exclusion.

No independent review yet.

**PHY-151 pointer (2026-12-09):** PHY-149 reproduced by a multiplicative DP-scaling chain (27.04 vs 27.07 pm); the X-ray ceiling raises the window lower edge to ~6 nm: [xray-d0-edge-results-2026-12-09.md](xray-d0-edge-results-2026-12-09.md).
