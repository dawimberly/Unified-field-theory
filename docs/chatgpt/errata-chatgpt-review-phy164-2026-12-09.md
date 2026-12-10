# Errata from ChatGPT's reply to PHY-164: recoil-integrated profile E and routes to a causal response (PHY-165, 2026-12-09, PRELIMINARY)

Records ChatGPT's reply (pasted by Dan) faithfully, followed by our verification. Figures marked "(ChatGPT)" are ChatGPT's. Script: physics/phy165_recoil_integral.py. Raw output: /workspace/uft-work/runs/phy165/results.json. No fit was rerun.

## ChatGPT's reply (as received)
1. **Withdraws the factor-36 claim.** "PHY-164 is right. I misread Fig. S1." At 10 keV, Eq. 10 gives 5.090 and the digitised red curve gives 5.066 events/(t·y·keV), before efficiency, Diósi convention. This clears the emitted-spectrum normalisation check for PHY-157.
2. **Recoil.**
   - At fixed noise momentum q = k_γ, recoil increases the required noise frequency and makes that point timelike, where profile E gives exactly zero weight (as PHY-164 found).
   - But the rate integrates over noise momenta, so the question is where the new spacelike domain starts.
   - With ħ = c = 1, k = E_γ, M = Xe rest energy, μ = q̂·k̂:
     - ω(q) = k + √(M² + q² + k² − 2qkμ) − M, z = q² − ω².
     - The boundary q_* = ω(q_*) gives **q_*(μ) = Mk/(M − k(1−μ))**.
   - Integral: I = ∫₋₁¹ dμ (1−μ²) ∫_{q_*(μ)}^∞ dq q⁴ W(√(q² + k² − 2qkμ)) e^{−ℓ² z(q)}.
   - Recoil-free baseline: q_* = k and z = q² − k².
   - W is unity or the orbital-shell elastic charge weight.
   - **Result at 30 keV, ℓ = 50 µm: +0.981 ppm (W = 1) and +1.159 ppm (orbital weighting)** (ChatGPT).
   - The 1.42e7 vs 2.83e7 widths: "Your 1.42×10⁷ widths correspond to final-atom momentum k, which occurs at 60° on the old shell. My 2.83×10⁷ used 90°." The shell moves by millions of widths, but its integrated weight changes only at order k/M for this fixed scalar integrand. The full stress amplitude and inelastic channels remain open.
3. **Sharper next check: test the noise-generating mechanism and the Newtonian IR limit together.**
   - **Exact causal white-noise filter: ruled out.** Its transfer function inherits profile E's hard frequency cutoff and fails the same Paley–Wiener test.
   - **Passive thermal bath:** FDT fixes χ'' = S_E tanh(βħω/2)/ħ. The unsubtracted dispersion relation gives **χ_R(Q,0) ~ A β c Q/π** for constant noise amplitude A, which vanishes in the IR for every ℓ. The same construction gives a **|Q|³ term at fixed positive time**, a nonanalyticity that rules out a spatial response confined to the light cone. So it reproduces the stationary spectrum but fails both the shared Newtonian response and relativistic causality.
   - **Proposal:** a model that derives its causal response and noise together, and demands the Newtonian limit before fitting ℓ. Keeping profile E as a phenomenological input leaves ℓ free.

## Our verification
**Pass rule (stated in the task, before this compute):** PASS if our fractional change of the W = 1 integral lies within a factor of 2 of +0.981 ppm with the same sign.

| Check | ChatGPT | Ours | Status |
|---|---|---|---|
| W = 1 fractional change, 30 keV, ℓ = 50 µm | +0.981 ppm | **+0.9812 ppm** (DERIVED, mpmath, 40 digits; integrated in z with the Jacobian dq/dz = [2q − 2ω dω/dq]⁻¹) | **PASS** |
| Orbital-weighted | +1.159 ppm | not recomputed | UNVERIFIED |
| Old-shell shift at fixed q = k, 60° (μ = 0.5) | 1.42e7 widths (ours) | **1.4175e7** e-folding widths | Confirmed |
| Old-shell shift at fixed q = k, 90° (μ = 0) | 2.83e7 widths | **2.8349e7** | Confirmed: the 60°/90° explanation holds |
| Boundary formula q_* | Mk/(M − k(1−μ)) | z(q_*) = 0 to 1e-26 (numerical) | Confirmed |

Scale check: k/M = 2.45e-7 and ℓk = 7.6e6. The integrated change (+0.98 ppm) is about 4× k/M (k/4M = 0.061 ppm), i.e. of order k/M, as ChatGPT says. It is irrelevant for the profile E comparison.

**Thermal bath, χ_R(Q,0) ∝ Q (scaling only, DERIVED):**
- Unsubtracted Kramers–Kronig: χ'(Q,0) = (1/π) P∫ dω χ''(Q,ω)/ω.
- At low temperature, tanh(βħω/2) → sgn(ω). For a noise amplitude A that is constant on the spacelike band |ω| < c|Q| and zero outside (profile E's θ cutoff), χ'' ≈ A sgn(ω)/ħ on that band.
- The integral is then (2/π)(A/ħ) ∫₀^{cQ} dω/ω, which **diverges logarithmically**.
- With the high-temperature form tanh(x) ≈ x, χ'' ≈ A β ω/2, and (1/π)(Aβ/2)·2cQ = **A β c Q/π**, which is exactly ChatGPT's expression.
- So the IR-vanishing ∝ Q scaling holds **in the classical (high-T) regime**, and under the spacelike band cutoff. The zero-temperature form is logarithmically divergent and needs regularisation.
- Label: DERIVED, scaling only. The |Q|³ fixed-time term was not checked (UNVERIFIED).

## Status statements
- **Recoil effect on the profile E near-cone integral:** about +1 ppm (W = 1: +0.981 ppm, reproduced; orbital-weighted +1.159 ppm, ChatGPT, UNVERIFIED). Irrelevant to the profile E comparison.
- **Routes to profile E:** the exact causal white-noise filter fails Paley–Wiener (ChatGPT; consistent with PHY-164). The passive thermal bath fails the Newtonian IR limit (χ_R ∝ Q → 0 in the classical regime) and light-cone confinement (ChatGPT's |Q|³ term, UNVERIFIED). Both routes fail.
- **Xenon DP calibration:** stands (ChatGPT withdraws the factor-36 claim).
