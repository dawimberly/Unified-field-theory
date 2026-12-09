# PHY-147 results: Gaussian-smeared CQ gravity, ℓ window from the LPF × (Panda, Pedalino) squeeze (2026-12-08, PRELIMINARY)

> **SEE ERRATA (PHY-150):** [errata-claude-review2-phy147-2026-12-09.md](errata-claude-review2-phy147-2026-12-09.md) (Claude second review of PHY-147, 2026-12-09). SOUND WITH CORRECTIONS on "a window exists"; **UNSOUND on the quoted 0.2 pm lower edge** (D0 bounded only by contrast loss; D0 momentum-diffusion/heating not bounded). PHY-149 direct LPF heating run: 27–31 pm; Claude's DP-mapped LPF-alone estimate ≈ 0.15 nm, X-ray ≈ 9 nm (UNVERIFIED, unresolved). PASS is limited to the ultra-local single-ℓ family. Possible prior art: arXiv 2611.38148.


> **SEE ERRATA:** [errata-claude-review-phy147-2026-12-08.md](errata-claude-review-phy147-2026-12-08.md) (Claude review of PHY-147 = PHY-148, 2026-12-09). SOUND WITH CORRECTIONS: the D0-localisation heating channel on the LPF test mass is missing; estimate ℓ_min ≈ 18–27 pm (~100× the 0.2 pm decoherence edge), ESTIMATE/UNVERIFIED. Window remains nonempty. Smearing m̂ in the rest frame is non-covariant.


Prereg: `gaussian-ell-squeeze-prereg-2026-12-08.md` (commit 7971850, pushed before compute). Code: `physics/phy147_gaussian_ell_squeeze.py`. Raw: /workspace/uft-work/runs/phy147/ (results.json, run.log, margin_*.txt, arXiv 1606.03637 PDF + text).

## Verdict: **PASS — a nonempty window survives: ℓ ∈ [≈ 0.1–0.3 pm, 35–50 µm]** (conditional on A2 and the model assumptions below).
The LVK-independent squeeze lower edge is ℓ_min ≈ 1.1–2.8e-13 m. That is 8 orders below the Eöt-Wash Gaussian upper edge. At ℓ = 35 µm the squeeze is passed by +27 dex.

## Lower edges ℓ_min (margin = 0), with the ∓2.30 dex tolerance band (DERIVED)
| Bound | c | κ = 1/8 | κ = 1/4 |
|---|---|---|---|
| Panda (Cs, 70 s) | 0 | 2.2e-13 m [3.8e-14, 1.3e-12] | 2.8e-13 m [4.7e-14, 1.7e-12] |
| Panda | 0.2 | 2.1e-13 [3.5e-14, 1.2e-12] | 2.7e-13 [4.5e-14, 1.5e-12] |
| Pedalino (172 kDa) | 0 | 1.2e-13 [2.1e-14, 7.1e-13] | 1.5e-13 [2.7e-14, 8.9e-13] |
| Pedalino | 0.2 | 1.1e-13 [1.9e-14, 6.7e-13] | 1.4e-13 [2.4e-14, 8.4e-13] |

- Panda is the binding bound. **Worst case: ℓ_min(+tol) = 1.7e-12 m (κ = 1/4, c = 0), which is ≪ 35 µm, so the PASS rule is met.**
- Each margin curve crosses zero exactly once.
- Check against PHY-145: at ℓ = 1 fm the margin is −5.6 (Panda, κ = 1/8), close to PHY-145's −5.9 for the unsmeared fm-regulated case.

## Scaling of the squeeze with ℓ (d margin / d log ℓ)
- **D2 side (LPF):** essentially flat over the whole scan, because ℓ ≪ R = 28.5 mm. I(ℓ) changes by 0.3 % at 1 mm. The LPF D2 ceiling is ℓ-independent here (4.8e-13 kg² s m⁻³ at c = 0).
- **D0 side (interferometers):** D0_max ∝ 1/λ-integral.
  - ℓ ≲ r_N: slope ≈ 0.3, regulated by the nucleon form factor, as in PHY-145.
  - r_N ≪ ℓ ≪ Δx with a point-like constituent: **slope 3, margin ∝ ℓ³** (∫m_ℓ² ∝ m²/ℓ³). Above ~R_n ≈ 6 fm the whole Cs nucleus is coherent (A² = 1.8e4). That is why the edge sits at ~0.2 pm, not at PHY-145's r* ≈ 100 fm, which counted nucleons incoherently.
  - Cluster, between atomic spacing and R_A = 4 nm: slope drops (≈ 0.6) while the coherence switches from incoherent nuclei to the whole particle. It returns to 3 above R_A.
  - ℓ ≫ Δx: **slope 5, margin ∝ ℓ⁵** (∝ M²Δx²/ℓ⁵), seen for ℓ ≳ 2 µm with Panda.
- **Net:** margin ≈ −5.6 at 1 fm, 0 at ≈ 0.2 pm, +11 (Panda) or +9 (Pedalino) at 1 nm, and +27 at 35 µm.

## What this means
- **Gaussian CQ survives** the decoherence–diffusion squeeze with current data for all ℓ above ~0.2 pm. The upper edge is still Eöt-Wash (35–50 µm, PHY-137; −α limit unseen).
- **The LVK-independent lower edge (≈ 0.2 pm) is much weaker** than the LVK-conditional ≈ 10 nm edge of PHY-134. The ≈ 10 nm edge therefore still rests on the OS26 covariant LVK ceiling (1.3e-66), which holds only within OS26's model.
- Without LVK, the Gaussian window spans about 8 orders: ~2e-13 m to 35–50 µm.

## Assumptions it hinges on
- **A2:** universal, Φ-independent (D0, D2) that couple to the same smeared m̂ in atoms and test masses.
- **Model:** the m̂ smearing equals the drift smearing (same Gaussian), with kernels ultra-local with respect to m_ℓ. The saturated (minimal) D2 = κ/D0 is used. Since any larger D2 only tightens the squeeze, the PASS is for the most favourable D2.
- **OS26 ↔ OSSW normalisation:** κ bracket 1/8 or 1/4 (ASSUMED mapping, as in PHY-145/146).
- **Interferometer modelling (ASSUMED):**
  - homogeneous-sphere form factors at each level (nucleon, nucleus R_n = 1.2 A^(1/3) fm, cluster R_A = 4 nm);
  - Pedalino's superposition size taken as the grating period, 133 nm (it matters only for ℓ ≳ 0.1 µm);
  - λ_max conversions as in PHY-145 (Panda: 2σ-low contrast; Pedalino: λt ≤ 1).
- **LPF:** equal-volume sphere for the cube, one-sided PSD (supported by arXiv 1606.03637: "S_F = 2D_C is the single sided spectrum"), c ∈ [0, 0.2]. The TM mass (1.928 kg) and side (46 mm) are now CITED from arXiv 1606.03637, Table.

## Caveats
- The Eöt-Wash edge itself is soft (35–50 µm; the −α limit is unseen). It is unaffected here.
- No independent review yet.
