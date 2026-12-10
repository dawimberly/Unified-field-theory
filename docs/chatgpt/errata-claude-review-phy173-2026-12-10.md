# Errata from Claude's review of PHY-173 (2026-12-10, PRELIMINARY)

Reviews: [spin-junction-prereg/prereg-2026-12-10.md](spin-junction-prereg/prereg-2026-12-10.md) (288831d), [spin-junction-prereg/results-2026-12-10.md](spin-junction-prereg/results-2026-12-10.md) (1976359). Dan pasted Claude's review and accepted its corrections. The review content below is recorded as pasted by Dan, with no new computation. Reviewer figures are Claude's. The PHY-173 results file carries an appended correction block.

## Claude's review (content as pasted by Dan)

Verdict: SOUND WITH CORRECTIONS. Claude independently reproduced the table: T₁(10⁻³) = 0.0476, T₃(10⁻³) = 6.17×10⁻¹³, T₁(0.0631) = 0.227, T₃(0.0631) = 9.6×10⁻⁶, T₃(1) = 0.184, and T₁ low-m values 0.0276, 0.01255, 0.00733. This reused the exact-solution setup, so it checks the arithmetic, not the setup. Claude did not read run.log.

Claude also wrote: "The numerics are right and the process is clean. But 'spin' is the wrong label for what sorts, one analytic claim is mis-generalized, and the proposed next step is predictable in advance."

### Corrections, all accepted

1. **Spin is not the sorting variable. This changes what PASS means.**
   - The sorting parameter is the kinetic weight a^p, which is 3 for any 5D massless minimally coupled scalar and 1 for a 1-form. A scalar action gives √g g^{MN} → a⁵a⁻² = a³. Gauge fields give a⁵a⁻⁴ = a. The RS2 graviton's TT modes obey the scalar equation.
   - So a spin-0 bulk scalar has exactly T₃ and is localized exactly like the graviton. The test sorts forms by degree, not by spin. The prereg question "does spin alone sort?" is answered "no" in the strict sense.
2. **The exponent attribution is wrong, though T₃ ∝ m⁴ is right.**
   - T₃ ≈ 0.6165 (m/k)⁴, which Claude confirmed. But the general exponent is 4ν − 4, not 2ν. They coincide only at ν = 2.
   - A weight-2 field (ν = 3/2) gives slope 2.0 numerically, not 3. For ν = 1 the exponent is 0, which is the log case.
   - T₁ ≈ 1/(a + (2/π)ln(k/m))². Claude found 1/√T₁ rising by ≈ 0.63 per e-fold of m, close to 2/π.
   - Slopes for p ≥ 4 are unreliable in double precision because the extraction subtracts huge numbers.
3. **Reading of T: it is an even–odd interference, not a physical RS2 transmission.**
   - On the full line, T = |S_even − S_odd|²/4. Claude checked this numerically to 10 digits. S_even feels the brane. S_odd (ψ(0) = 0) feels only the 1/x² tail.
   - So T measures how differently the brane-coupled channel scatters from the Dirichlet channel. In true RS2 the odd channel is projected out and nothing crosses.
   - Use "covering-space" wherever the note says "RS2 junction".
4. **PASS is narrow and lenient.**
   - The window is m/k ≈ 0.011–0.34. Below it T₁ < 0.1. Above it T₃ > e⁻⁵.
   - T₁ ≥ 0.1 is a weak reading of "O(1)", and T₁ never exceeds 0.6 inside the window.
   - At low energy both vanish (T₁ log, T₃ ∝ m⁴). Physical photons and gravitons at m ≪ k fall in the low-m tail, and the window sits at m ~ 0.01–0.3 k.
5. **Minor: record the flux-gate change as a formal amendment in the results header.**
   - The change was legitimate, not a rescue. The absolute defect |B|² − |A|² − 1 cannot reach 10⁻⁶ in double precision once |B|² ≳ 10¹⁰. T₃ ~ 10⁻¹³ means |B|² ~ 10¹².
   - The relative defect (|B|² − |A|² − 1)/|B|² is exactly the unitarity check R + T = 1, which is the correct form.
   - Only the diagnostic changed. T₁, T₃, the grid and the rule were identical in both runs, and the first log was kept.
   - Limit: at T₃ ≲ 10⁻¹⁰ the unitarity check has no power to verify T₃. That rests on ODE vs. exact Bessel agreement, and on T₃/m⁴ = 0.6165 at both m = 10⁻³ and 10⁻².

### Answers to the six questions

(1) **Potentials: right.**
- RS2 prints [−½∂² + 15k²/(8(k|z|+1)²) − (3k/2)δ]ψ = m²ψ. Eq. (9)–(10) of RS2 give −½∂_z² + V with V = 15k²/(8(k|z|+1)²) − (3k/2)δ(z).
- Standard later treatments use the doubled form with eigenvalue m²: V = 15μ²/(4(1+μ|z|)²) − 3μδ(z), with boundary condition 2u′(0) + 3μu(0) = 0, i.e. ψ′/ψ = −3k/2, which matches our p = 3 jump.
- The factor-of-2 correction is right. The printed form is inconsistent with RS2's own order-2 Bessel solutions unless the eigenvalue is m²/2.
- V_p = p(p+2)k²/(4x²) − pkδ and ν = (p+1)/2 are right. Claude derived p = 1 and p = 3 independently from the metric weights. Our two routes agree, and the jump condition and sign convention in the script are correct.

(2) **Full line vs Z₂:** fair to Dan's picture, labelled correctly, but see correction 3. Use "covering-space" wherever the note says "RS2 junction". The ×4-at-fixed-m remark in our results for the as-printed form holds, since T₃ ∝ m⁴.

(3) **Flux gate change:** legitimate, not a rescue (see correction 5).

(4) **T₃ ∝ m⁴ and the T₁ log fall-off:** both correct. See correction 2 for the proper exponent.

(5) **Is the PASS meaningful?**
- It is known physics. RS2 already says the graviton is a localized bound state ("the graviton is confined to a small region within this space") and the gauge field is not.
- It reverses Dan's picture. Gravity is the species that stays, not the one that leaks. A bound-state graviton means low-energy continuum gravitons couple weakly to the brane, which is the same fact as gravity being localized.
- Given correction 1, it says nothing about spin.

(6) **Thick brane with width d: NOT the right next step.**
- Any asymptotically AdS thick brane has the same 1/x² tail. The WKB barrier integral ∫√V dx diverges logarithmically, so the sorting stays a power law. Smoothing the delta changes only the core.
- An exponential e^(−κd) needs a bounded barrier, i.e. non-AdS asymptotics such as a finite warped region embedded in flat bulk. That needs bulk matter to be a solution at all.
- The outcome is predictable, so a thick-brane run adds little. The only exponential in RS-type models is the warp-factor hierarchy in RS1, which is input.

### Claude's suggested next steps (NOT approved by Dan; recorded only)

- Write the WKB statement as a one-paragraph analytic note.
- Run the same transmission for a bulk scalar versus the graviton to show they are identical, which demonstrates "weight, not spin".
- If a finite-width barrier is still wanted, preregister a bounded-warp-region junction as a toy and state its non-gravitational status up front.

## Disposition (ours)

- All five corrections are accepted by Dan. The results file gets an appended correction block. The verdict is restated as: **PASS on a covering-space even/odd interference; sorting by form weight, not spin; power law, no exponential; known RS2 physics with roles reversed.**
- The gate change is recorded as a formal amendment.
- The PHY-173 suggested next step (a thick brane) is withdrawn in favor of the reviewer's list above, which is not approved, so nothing is scheduled.
- Not verified by us this session: the reviewer's analytic statements (exponent 4ν−4, T₁ ≈ 1/(a + (2/π)ln(k/m))², T = |S_even − S_odd|²/4 to 10 digits, the WKB divergence). They are recorded as reviewer claims, **UNVERIFIED** by us; they do not change the verdict restatement, which is a relabeling.
