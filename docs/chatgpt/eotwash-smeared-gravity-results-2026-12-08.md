> **SEE ERRATA:** [errata-claude-review-3-2026-12-08.md](errata-claude-review-3-2026-12-08.md) (Claude review 3, 2026-12-08). PHY-137: SOUND WITH CORRECTIONS (quote ℓ_max ≈ 35–50 µm; −α limit unseen; the 21/23 µm candidates are invalid, see errata).

**SURVIVES (PRELIMINARY): the reduced-Planck candidates ℓ = 21 µm and 23 µm are ALLOWED by Eöt-Wash 2020 under every kernel and both mapping methods. The CKN 47 µm, 52 µm and dark-energy 88 µm candidates are EXCLUDED. ℓ_max ≈ 43 µm (Gaussian, primary); 38 µm (Lorentzian); 45 µm (top-hat).**

# PHY-137 results: smeared-Newton CQ gravity vs Eöt-Wash short-range data (2026-12-08, PRELIMINARY)

Prereg: `eotwash-smeared-gravity-prereg-2026-12-08.md` (commit 7a417b1, pushed before any comparison). Code: `physics/eotwash_smeared.py`. Raw: `/workspace/uft-work/runs/phy137/` (paper PDFs and text, page renders, `fig5_vectors.json`, results.json, run.log).

## Method and how faithful it is
- **No residual fit was possible.** The torque values and the ±α limits are in the Supplemental Material, and the APS URL returned 403. I therefore mapped the smearing onto the published 95 % |α|–λ curve.
- **The curve is digitised from the PDF's vector paths** (the "this work" green polygon edge in Fig. 5), not read by eye.
  - Gate V1: it gives |α| = 1 at λ = 38.4 µm vs the quoted 38.6 µm, and α_lim(38.6 µm) = 0.98 (within 2 %).
  - Label: CITED (digitised).
  - Limit: it is the |α| curve; the −α limit (our sign) is ASSUMED equal.
- **Physics of the comparison.** Smearing removes attraction at r ≲ ℓ, which is the sign of a negative-α Yukawa. The anomalous torque was modelled as the anomalous force between infinite Pt slabs, 54 µm and 99 µm thick (CITED). The geometric factor is common to every short-range anomaly, so it cancels (ASSUMED; valid for ranges ≪ the mm-scale hole pattern).
  - Gates V2 (Lorentzian = exact Yukawa) and V3 (Gaussian closed form) agree with the numerics to 1e-14.
- **M1, effective Yukawa (FITTED):** (λ_eff, α_eff) is matched to the slab anomaly at s = 52 and 72 µm, then compared with α_lim(λ_eff).
- **M2, pointwise dominance (bracketing):** a candidate is excluded if its anomaly is ≥ some boundary Yukawa's at every s in 52–300 µm, and allowed if it is ≤ one everywhere. M2 is robust where it makes a call, but it sometimes makes none.
- **Overall faithfulness:** good to roughly ±5 µm in ℓ_max. The main approximations are the slab geometry, the |α|-for-−α assumption, and treating 95 independent χ² points as a curve. A fit to the actual torque data would settle the 44–50 µm Gaussian gap, where M2 makes no call.

## Kernel (Step 1)
Neither OSSW23 (Eq 29–31) nor OS26 fixes a kernel shape; OSSW23 says only that a smearing is "implicitly understood". PHY-136 showed that positivity forces the Newtonian coupling to be smeared like the noise. All kernels share the same ℓ through K̃ ≈ 1 − k²ℓ²:
- **Gaussian (primary):** V = −G m1 m2 erf(r/2ℓ)/r.
- **Lorentzian:** V = −G m1 m2 (1 − e^{−r/ℓ})/r, exactly a Yukawa with α = −1, λ = ℓ.
- **Top-hat:** each mass is a uniform sphere of radius √5ℓ.

## Candidates
| ℓ | Origin (PHY-136) | Gaussian: M1 (λ_eff, α_eff vs α_lim) / M2 | Lorentzian | Top-hat | Status |
|---|---|---|---|---|---|
| 21.04 µm | CKN, reduced M_P | 9.9 µm, 21 vs 3300 / ALLOWED | ALLOWED (α = 1 vs 15.5) | M2 ALLOWED (M1 λ_eff = 5.4 µm, below the digitised curve; extrapolation also allows it) | **ALLOWED** |
| 23.12 µm | CKN, de Sitter + reduced | 11.4 µm, 14 vs 970 / ALLOWED | ALLOWED (1 vs 9.4) | ALLOWED | **ALLOWED** |
| 47.10 µm | CKN primary | 32.5 µm, 2.7 vs 1.9 / no call | EXCLUDED (1 vs 0.50) | EXCLUDED (M1) | **EXCLUDED** (M1, M2 no call) |
| 51.77 µm | CKN, de Sitter | 37.3 µm, 2.4 vs 1.1 / EXCLUDED | EXCLUDED | EXCLUDED (M1) | **EXCLUDED** |
| 88.08 µm | dark-energy cutoff | 81 µm, 1.4 vs 0.12 / EXCLUDED | EXCLUDED | EXCLUDED | **EXCLUDED** |

**ℓ_max** (1 µm grid):

| Kernel | M1 | M2 |
|---|---|---|
| Gaussian | 43 µm | allowed up to 44 µm, excluded from 50 µm |
| Lorentzian | 38 µm | 38 µm |
| Top-hat | 45 µm | allowed up to 45 µm, excluded from 69 µm |

So the smeared-CQ window is now **(10.6 nm, ≈ 43 µm]** for the primary kernel. That is stricter than the 1 mm assumed in PHY-130–136 and looser than PHY-136's rough 33 µm.

No candidate is UNDECIDED: no method flips a call. The top-hat at 21 µm has no M1 call (outside the curve's range), and M2 allows it.

## Verdict
**SURVIVES.** The reduced-Planck CKN candidates (21 and 23 µm) are allowed with a wide margin: α_eff is 70–160 times below the limit for the Gaussian and 9–15 times below for the Lorentzian. The CKN primaries and the dark-energy cutoff are dead. The surviving value depends on the reduced-Planck-mass convention, which is an O(1) choice of convention (flagged in PHY-136).

## What a next short-range test must see (ℓ = 21 µm, Gaussian)
- **Predicted signal.** A force deficit (weaker than Newton) between Pt slabs of this geometry. As a fraction of the slab Newtonian force: 4.6 % at s = 10 µm, 2.5 % at 20 µm, 1.2 % at 30 µm, 0.56 % at 40 µm, 0.20 % at 52 µm. For ℓ = 23 µm: 5.9 %, 3.3 %, 1.8 %, 0.90 % and 0.36 % at the same separations.
- **What is needed to kill or confirm it**, as the equivalent-Yukawa sensitivity:
  - Gaussian: |α| ≈ 20 at λ ≈ 10 µm, which is about 160 times better than Eöt-Wash 2020 at that λ.
  - Lorentzian: |α| ≈ 1 at λ ≈ 21 µm, about 15 times better.
  - In practice this means separations of 20–30 µm with about 0.5 % force resolution. Eöt-Wash say they are adding active vibration isolation to go below 52 µm.
- **Confirmation signature:** a repulsive-sign (α < 0) anomaly whose separation dependence is Gaussian-like rather than exponential (erf shape; a fitted λ_eff that drifts with s). It should be accompanied by the CQ decoherence predicted in PHY-136 (Γ ≥ 7.6e3 s⁻¹ for a 1e-14 kg, 1 µm, 1 s superposition). A null result at |α| ≲ 1 for λ ≈ 10–20 µm with the −α sign kills both 21 and 23 µm.

## Caveats
- Fitting the Supplemental torque data is needed to turn this from a mapping into a fit.
- The −α limit is ASSUMED equal to the |α| limit.
- The slab approximation ignores hole-edge effects (important only at λ ≳ 300 µm, outside the decisive range).
- Isolation-foil and glue films are ignored (uniform, so they produce no torque).
- No independent review yet.
