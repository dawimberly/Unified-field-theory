# Errata from Claude's review of PHY-161 (PHY-162, 2026-12-09, PRELIMINARY)

Reviews: [eotwash-torque-refit-prereg/prereg-2026-12-09.md](eotwash-torque-refit-prereg/prereg-2026-12-09.md) (9fa524f), [eotwash-torque-refit-prereg/results-2026-12-09.md](eotwash-torque-refit-prereg/results-2026-12-09.md) (5f7daaf), physics/phy161_eotwash_torque_refit.py. This note records Claude's review faithfully. No new physics was run, and the script was not changed. Figures marked "(Claude)" are Claude's. The Scribd links in Claude's pasted review are omitted; the legitimate source is Lee's dissertation, UW ResearchWorks hdl 1773/45542.

## Headline (Claude)
- **GATE FAIL is SOUND.**
- **Closing the covariant CQ line on that evidence is UNSOUND.**
- Claude independently reproduced Newtonian χ² = 306.196 and the nuisance pulls.
- The reconstruction missed Lee's benchmark, and no Gaussian fit ran. **PHY-161 therefore supplies no exclusion at ℓ = 111 µm.**
- Revised status (per this review): the covariant CQ line is **parked: not excluded**.

## Item verdicts (Claude)
| Item | Verdict (Claude) | Finding (Claude) |
|---|---|---|
| (a) Torque model | **SOUND for the centred kernel. UNSOUND as an exact reconstruction.** | The angular coefficient c_m = sin(mβ)/(nπ) (half-angle β), the Hankel moment H_m = ∫ r J_m(kr) dr, the density-contrast sign and the grams reading are correct. The overcut is applied to the wrong angular convention, and the foil identities are recoverable from the thesis. |
| (b) χ² and nuisances | **SOUND for the stated three-nuisance model** | The residual weights and nuisance penalties implement the reduced Eq. 11.1. The normalisation of the Appendix A.1 torques and the per-run alignment still need to be established before comparing with Lee's full fit. |
| (c) Gate ii | **UNSOUND implementation. SOUND fail decision.** | There is no crossing to bisect at 63 µm. The returned −0.0584 is the local best fit, not a confidence limit. |
| (d) Explanation of the 31-unit gap | **UNSOUND as a diagnosis** | Run-dependent alignment and calibration are plausible contributors. On the available evidence, the foil assignments, the measured runout and tilt, and the tested gap-zero convention do not account for the discrepancy. |

## Errors ranked by impact (Claude)
1. **A failed reconstruction cannot exclude the Gaussian.** The 200 µm Yukawa minimum is the best point on PHY-161's sparse range grid. Its shift from Lee's 7.1 µm minimum shows that the reconstruction does not reproduce the signed Yukawa fit. It does not isolate which part of the torque model is responsible. Calling the preregistered run complete is justified. Closing the physics branch is not.
2. **The excess χ² is concentrated in the nuisance pulls.**
   - Claude's refit: 280.92 from the torque residuals and 25.28 from the three penalties (Claude). The separation and overcut penalties alone contribute 11.78 and 8.90 (Claude).
   - Near a 55 µm gap, a +4.81 µm shift reduces the predicted 120ω torque by about 3.1%, against 0.5% at 18ω and 1.1% at 54ω (Claude). Separation is therefore an effective way for the fit to absorb a harmonic-dependent mismatch. The pull by itself does not identify a gap error.
   - Lee defines the gap as z_p,j + z_a + s0, and his measured-to-fitted s0 change is only 1.0 µm (Claude). PHY-161's alternate convention worsens the fit to 311.38.
   - The calibration convention also matters. Appendix A.1 says the torques were scaled by the measured calibration (Claude). In a sensitivity test, centring γ at unity gives 301.01, enough to flip gate i alone, while the separation pull stays at +4.60 µm (Claude). This tests the ambiguity; it does not establish that unity is the correct prior centre.
3. **The missing geometry is narrower than reported.**
   - For m = nN, integrating the N wedges gives c_m = sin(mβ)/(nπ) with β the half-angle. The radial factor H_m = ∫ r J_m(kr) dr is correct. Using ρ_Pt − ρ_g for both bodies gives the correct product for two epoxy-filled deficits.
   - Lee applies a separate mass correction to his nominal-density torque table, so the script's effective-density treatment is slightly different (Claude).
   - **Table 4.2** explicitly gives the masses in grams and identifies foil #4 as the attractor and foil #2 as the pendulum, matching the masses in Table 11.3 (Claude). Using those foils changes χ² from 306.20 to 305.70 (Claude).
   - The script applies Lee's full-width overcut increment to the half-angle. Halving that increment with the identified foils gives 316.67 and a +6.90 µm separation pull (Claude). The convention error matters, but fixing it does not recover Lee's fit.
4. **The bisection needs an empty-slice check.**
   - Lee's signed contour uses Δχ² = 6.17. With the reported grid minimum of 295.26, the contour level is 301.43 (Claude).
   - The profiled minimum at 63 µm is already 305.65, which is 4.22 above that level (Claude). Both ends of the proposed bracket are outside the contour.
   - The code converges to α̂_63 because it starts there without checking the sign.
   - The correct output is **"empty confidence slice at 63 µm"**. The gate still fails.

## Most plausible missing correction (Claude)
Run-by-run lateral alignment. Appendix A.2 recovers x, y for eight of the science runs, including run 6276, whose listed position is about 68 µm from the simplified-fit centre (Claude). The full set is still missing. Setting R_m = 1 can bias 120ω by an amount that a gap shift can absorb. Lee's measured 7.5 µm attractor runout and small tilts enter at second order and are unlikely to mimic that shift by themselves (Claude). The small penalties Lee reports for x0, y0 constrain where the centre moves in his fit; they do not measure the cost of dropping the whole R_m correction.

## Single next check (Claude)
Recover Lee's run-by-run reduction inputs, especially x_j, y_j and the reference conventions for s and γ. Then rerun the Newtonian benchmark with the identified foils and the correct overcut. Compare the 120ω residuals before and after applying R_m. This directly tests whether the separation pull is compensating for omitted alignment, and shows whether the signed Yukawa gate is worth rerunning.

## Effect on PHY-161
- GATE FAIL stands. No Gaussian result.
- Status wording changed from "covariant CQ line closed" to **"covariant CQ line parked: not excluded"**.
- Known implementation issues, not fixed here (no new physics):
  - the overcut increment on the half-angle;
  - foil means rather than foils #4 (attractor) and #2 (pendulum);
  - the gate-ii bisection without an empty-slice check.
