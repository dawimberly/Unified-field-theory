# Errata from Claude's second review of PHY-147: Gaussian-smeared CQ ℓ window (PHY-150, 2026-12-09)

- **Review:** Claude's second referee review of PHY-147 ([prereg](gaussian-ell-squeeze-prereg-2026-12-08.md), [results](gaussian-ell-squeeze-results-2026-12-08.md), script `physics/phy147_gaussian_ell_squeeze.py`), as pasted by Dan on 2026-12-09. Claude read only those three PHY-147 files. It did not read PHY-136/137/145, the OSSW/OS26 papers or the XENONnT paper. First review: [PHY-148](errata-claude-review-phy147-2026-12-08.md). Later run: [PHY-149](d0-heating-edge-results-2026-12-09.md) (LPF test-mass heating).
- **Scope:** this note records the review. The original notes are not rewritten; each affected one gets a pointer at the top. No new physics was run. **The τ_c working paper was not edited.**
- **Status:** PRELIMINARY.

## Verdict (review)
- **SOUND WITH CORRECTIONS** on "a window exists".
- **UNSOUND on the quoted 0.2 pm lower edge** and its "8 orders, LVK-independent" wording. D0 is bounded there only by contrast loss; the D0 term's momentum diffusion (heating) is not bounded in PHY-147.

## 1. What Claude reproduced
The Panda edge by hand: at ℓ = 2.2e-13 m, D0max ≈ 2.8e11 and D2max ≈ 4.8e-13 give margin +0.03 at κ = 1/8. The arithmetic is right.

## 2. Errors, ranked

**Fatal to the headline: D0 momentum diffusion is unbounded in PHY-147**
- The D0 term localises the smeared mass density, so it also heats and kicks particles. This is the Diósi–Penrose (DP) structure, and the same bounds apply.
- At the edge, D0 ≥ κ/D2max ≈ 2.6e11 (SI). The DP-equivalent strength at the same smearing is about Gℓ²/ħ ≈ 3e-2, with an O(10) conversion factor not tracked. So at the claimed edge the decoherence strength is about 1e13 × DP.
- Literature bounds on the DP regularisation scale σ_DP, **all quoted by Claude and UNVERIFIED by us:**
  - Helou et al. (LPF, arXiv 1606.03637): σ_DP ≥ 40.1 fm.
  - A later LPF update: σ_DP > 285.5 fm.
  - X-ray emission: σ_DP > 4.94e5 fm (= 494 pm = 0.494 nm).
- Rate ∝ D0/ℓ⁵ at fixed D0, equal to G/(ħσ³) at DP strength. Imposing D0/ℓ⁵ ≤ (G/ħ)/σ_bound³ with D0 ≥ 2.6e11 gives:
  - LPF alone (285 fm): lower edge ≈ **0.15 nm**.
  - X-ray (4.94e5 fm): lower edge ≈ **9 nm**.
- **Caveat:** the ℓ⁻⁵ scaling is only trustworthy up to about the atomic spacing, so these are order-of-magnitude. The edge moves up by 3–4 or more orders, probably toward PHY-134's ≈ 10 nm, now without LVK.
- **What survives:** at ℓ ≳ 1 µm the required D0 is below DP strength at the same σ, which DP bounds allow. So the window stays nonempty. Claude says this is not computed in the PHY-147 script.
- **Shared budget:** LPF's noise budget is shared, so D0-induced force noise adds to the D2-induced noise used for the ceiling.

**Our note — tension with PHY-149 (later run):**
- PHY-149 added LPF test-mass D0-heating with the real Au/Pt composition and a static fcc lattice sum. It gives **ℓ_min(heating) = 27 pm (κ = 1/8) / 31 pm (κ = 1/4)**, with a range of 22.5–47 pm over all brackets.
- Claude's LPF-alone DP-mapped scaling gives ≈ 0.15 nm, about **5× higher**. **Unresolved.**
- Difference in kind: PHY-149 is a direct lattice calculation with the LPF noise budget (it shares the D2 budget via its approach B, stricter by 1.32×). Claude's figure is a DP-mapped scaling estimate with an untracked O(10) conversion. The X-ray bound (≈ 9 nm, UNVERIFIED) was not used in PHY-149.

**Significant**
1. **Possible prior art: arXiv 2611.38148.** Per Claude, it treats Panda (Δx ≈ 1.9 µm, C(70 s) ≈ 0.03) and plots the minimal prediction under the decoherence–diffusion trade-off vs the Gaussian smearing scale. Its LPF entry uses R = 28.5 mm, d = 376 mm and M = 1.928 kg, the same inputs as PHY-147.
   - **Our check (abstract page fetched this session):** it exists. Title: **"Millimetre-scale experiments can test the quantum nature of spacetime"**. Authors: **Lorenzo Braccini and Emanuele Panella (equal contribution), Alessio Serafini, Sougato Bose, Jonathan Oppenheim** (UCL; Tor Vergata/INFN Roma 2).
   - Abstract (as fetched): it derives conditions for all continuous, Markovian theories coupling classical gravity to quantum matter. It says such theories have a minimal noise floor from a trade-off between classical randomness and quantum decoherence. It claims the trade-off forbids entanglement between masses that can be separated by a plane, unless the density of the two masses is smeared at the same scale as their separation, which weakens the Newtonian force by an order of magnitude. It notes short-range experiments already limit a change in the strength of gravity to below the millimetre scale, implying an acceleration-noise floor about five orders of magnitude beneath LPF's sensitivity.
   - **Not read in depth.** Whether it overlaps PHY-147's squeeze, or claims the same window, is **UNVERIFIED**. Compare before claiming novelty.
2. **Ansatz dependence.** The squeeze exists only for ultra-local kernels, with D̃0 and D̃2 white in k before smearing. LPF probes k ~ 1/R and the interferometers probe k ~ 1/ℓ, which are 10+ orders apart at 0.2 pm. A nonlocal pair with D̃0·D̃2 ≥ κ per mode evades the squeeze entirely. **So PASS means "not excluded in the ultra-local single-ℓ family".**

**Minor (each ≲ 0.3 dex against the ±2.3 dex tolerance)**
- **Helou's S_a = 2S_F/M² factor.** Our quick code read of `physics/phy147_gaussian_ell_squeeze.py` (line `D2max=np.array([3*S*M**2/(8*G**2*I_LPF(l)*(1-c))`, same form in PHY-145 and PHY-149): the prereg defines the differential acceleration S_Δg = (2/M²)(4/3)G² D2 I_self (1 − c), so the 2 (two test masses) multiplied by 4/3 gives the 8 in the 3/8. **The differential factor is inside the 3/8 prefactor** (DERIVED from the prereg formulas; no arithmetic run).
- **λ = 2D0∫ρ² vs (D0/2) convention:** another factor of 2, the same size as the κ bracket.
- **Lowest LPF floor:** the strictest choice for the model, so PASS is robust to it.

## 3. Coherence regimes
The coherent nucleus (A² = 1.8e4) is right for a Gaussian-smeared m̂. This is not a quantum-coherence assumption; it is the structure of ∫ρ_ℓ². Nucleons 6 fm apart have overlapping smeared densities once ℓ ≫ 6 fm, so the cross terms are present. PHY-145's incoherent count undercounts λ by up to A = 133, which pushes the edge up by 133^(1/3) ≈ 5 in the slope-3 regime, shrinking the window. Claude cannot reproduce PHY-145's 84–117 fm (a different regulator).

## 4. Saturated D2
Margin ≥ 0 is exactly the condition for some (D0, D2) with D0 ≤ D0max, D2 ≤ D2max and D0D2 ≥ κ. **Saturation is the optimum, not an extra assumption.** Claude has not seen PHY-136/137, but from first principles D̃0 = D0 s̃² and drift s̃ give D̃2 = κ/D0, white in k, as used. **"Same Gaussian" is conservative:** different widths for decoherence and drift only enlarge the allowed set, because the lower edge depends on the decoherence width and Eöt-Wash on the drift width.

## 5. Literature (Claude's checks)
| Value | Status (Claude) |
|---|---|
| LPF TM 1.928 kg, 46 mm | Confirmed: Helou Table 1 lists 1.928 kg and 46 mm. One other source gives 1.920 kg, which is negligible |
| LPF 1.74 fm s⁻²/√Hz | Not rechecked; recalled. Helou used the older 5.2 fm s⁻²/√Hz |
| Panda Δx ≈ 1.9 µm, C(70 s) ≈ 0.03 | Confirmed via the secondary source (arXiv 2611.38148, per Claude). C_max = 0.5 is in Panda. λ ≤ 0.058 s⁻¹ matches ln(0.5/0.0086)/70 |
| Pedalino d = 133 nm | Confirmed: grating period 133 nm, L = 0.983 m, ~160 m/s |
| Pedalino 172 kDa, ~8 nm | Confirmed; 4 nm radius matches bulk-density Na (≈ 4.1 nm by Claude's arithmetic) |
| Pedalino Δx = d | Our assumption |
| t = 2L/v → λ ≤ 81 s⁻¹ | Claude's arithmetic checks |
| Nucleus 1.2·A^(1/3) fm | Recalled textbook value |
| Eöt-Wash 35–50 µm | Not checked; Claude recalls ≈ 38.6 µm for the α = 1 Yukawa. The Gaussian mapping is ours |

## 6. Falsifiable predictions
The only live falsifier is the short-range deficit, an erf(r/2ℓ)/r potential. Its upper edge is soft, since the −α limit is unseen. Inside the window, the predicted noise floor D2 ≥ κ/D0max sits 9–27 dex below current sensitivity, and ℓ spans 4+ orders as a free parameter. So the model has no definite prediction yet, and constants do not emerge.

## 7. Next check (NOT run)
Add D0 momentum-diffusion bounds to the script, with the same Gaussian ℓ and form factors: LPF TM heating with the shared budget (**largely done in PHY-149**, which gives 27–31 pm) plus the **X-ray emission bound**. Pre-register first. Recompute the lower edge, check it against PHY-134's ≈ 10 nm, resolve the ~0.15 nm vs 27–31 pm tension, and read arXiv 2611.38148 at the same time.

**PHY-151 pointer (2026-12-09):** the X-ray ceiling and the resolution of the 0.15 nm vs 27 pm tension are in [xray-d0-edge-results-2026-12-09.md](xray-d0-edge-results-2026-12-09.md): lower edge 6.2 nm (5.1-8.6 nm), tension resolved, PHY-149 not in error.
