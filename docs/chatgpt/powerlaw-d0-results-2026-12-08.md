# PHY-143 results: power-law D0 vs unsmeared Newton drift (2026-12-08, PRELIMINARY)

> **SEE ERRATA:** [errata-claude-review-phy143-2026-12-08.md](errata-claude-review-phy143-2026-12-08.md) (Claude review of PHY-143 = PHY-144, 2026-12-08). SOUND WITH CORRECTIONS: restate as "the 35–50 µm edge is conditional on a faster-than-power-law D0"; PASS covers OSSW's non-covariant model, not OS26; n = 0 PASS not established; "25 orders" is a necessary-condition floor. Branch M headlines are conditional on A1; report Branch P (FAIL, edge general) alongside.


Prereg: `powerlaw-d0-prereg-2026-12-08.md` (commit a6ad5b2, pushed before any compute). Code: `physics/phy143_powerlaw_d0.py`. Raw: /workspace/uft-work/runs/phy143/ (2605.05375, 2203.01982 PDFs + text, results.json, run.log). G = 6.67430e-11 m³ kg⁻¹ s⁻² (CITED, NIST CODATA page fetched this session).

## Verdict: **PASS** (primary branch). The PHY-137 Eöt-Wash upper edge is NOT general.
A power-law decoherence kernel keeps a point-like 1/r Newton drift with finite force noise and finite decoherence. The edge exists only for kernels whose D̃0(k) falls faster than a power law (Gaussian included). Under the point-particle branch (no matter form factor), the answer is FAIL for every kernel, by a kernel-independent inequality.

## Argument (each step checkable)
1. **Trade-off per mode (CITED → DERIVED).** OSSW Eq 30 is a kernel inequality: D1 D0⁻¹ D1 ⪯ 2D2. The Newtonian limit needs a LOCAL back-reaction (OSSW Eq 38; D1 = ½δ in App D). So for translation-invariant kernels it reads, mode by mode, **D̃2(k) ≥ 1/(8 D̃0(k))** (saturated in OSSW Eq D10–D11). The drift stays exactly 1/k². Positivity alone therefore never forces drift smearing. It only fixes D̃2 once D̃0 is chosen. (In OS26 normalisation, D1 = 8πG and D0 ≥ 64π²G²/D2, Eq 5 text, is the ultra-local n = 0 member.)
2. **Observables (CITED, Fourier form DERIVED).**
   - σ_F² = (2G²/T)(4π)²∫d³k/(2π)³ |m̃_B|² D̃2/k² (OSSW Eq 42).
   - λ = ∫d³k/(2π)³ D̃0 |Δm̃_A|² (OSSW Eq E16).
3. **Family D̃0 ∝ k^(−2n), D̃2 ∝ k^(2n) (DERIVED power counting).**
   - Branch M uses constituents of radius r_N as homogeneous spheres (ASSUMED shape), so |m̃|² ~ k⁻⁴ in the UV. Both integrals are finite for **−½ < n < 3/2** (n = 0, ½, 1 pass; −½ and 3/2 are log-divergent; 2 fails).
   - Branch P (point constituents) has |m̃|² → const. No n makes both finite.
   - The Gaussian D̃0 with unsmeared drift gives D̃2 ∝ e^{+k²ℓ²}, so σ_F diverges in both branches. That is why PHY-136/137 needed drift smearing.
4. **Kernel-independent inequality (DERIVED, Cauchy–Schwarz on step 1).** For ANY PSD translation-invariant D0:
   **λ_A · σ_F,B² ≥ (1/8)·[4πG√(2/T) ∫d³k/(2π)³ |Δm̃_A(k)| |m̃_B(k)| / k]².**
   - Branch P: the integral diverges quadratically, so no kernel at all works with an unsmeared drift. The drift must be smeared (|K̃(k)| must fall faster than 1/k²).
   - Branch M: the integral is finite, ≈ √(2N_A N_B) m_N²·I/(2π² r_N²), with I = ∫x F(x)² dx = 2.25 (numerical).
5. **Experimental check with OSSW's own inputs (CITED, order-of-magnitude):** σ_a ∼ 1e-7 m s⁻², T ∼ 1e2 s, N ∼ 1e26 per kg, r_N ∼ 1e-15 m, M_λ ∼ 1e-24 kg, R_λ ∼ 1e-9 m, λ ≲ 10 s⁻¹; m_N = 1e-26 kg DERIVED from N.
   - **Any-kernel floor** (incoherent part only, so a valid lower bound): λσ_F² ≥ 4.6e-39. The experiments allow ≤ 1e-13, a margin of 25 orders.
   - **Explicit Diósi–Penrose pair, n = 1** (OSSW Eq D7–D11, F15–F18): the recomputed squeeze is l_P²D2 ≤ 2.2e-11 (the source quotes ∼1e-9; within the 2-order rule) and ≥ 1e-40 (the source quotes 1e-40). **The window is open by ≈ 29 orders.** OSSW's own words: "this model is not ruled out by experiment."
   - So an explicit kernel exists that satisfies the PASS rule.

## What the Eöt-Wash upper edge becomes
- For power-law kernels (−½ < n < 3/2, e.g. Diósi–Penrose) the drift is point-like Newton, so Eöt-Wash 2020 **does not constrain** the noise kernel at all. The kernel has no intrinsic ℓ; it is constrained only through the amplitude squeeze (step 5).
- The ℓ window ≈ 10 nm to 35–50 µm (PHY-134/137) holds **only inside the Gaussian, or faster-than-power-law, kernel family**, where unsmeared drift is impossible. Label: CONDITIONAL on that kernel ASSUMPTION.
- Any drift smearing becomes an optional, independent parameter ℓ₁. Eöt-Wash bounds that parameter (ℓ₁ ≲ 35–50 µm), not the noise range.

## Assumptions the verdict depends on
- **A1, primary:** the mass-density operator has a finite constituent size (r_N ∼ fm) that acts as the UV regulator, as OSSW use in F15–F18. If it is rejected (Branch P), the verdict is FAIL for every kernel, and the edge is general for any smeared-drift theory.
- **A2:** translation-invariant, Φ-independent kernels with the same D0 entering λ and the trade-off. Φ-dependent kernels such as OSSW D13 are not covered.
- **A3:** non-relativistic Newtonian limit (OSSW §V). OS26 covariance requires ultra-local kernels (condition 2(a)). Power-law n ≠ 0 kernels are therefore outside OS26's covariant model. n = 0 is inside it and finite under A1. However, OSSW state the Φ-independent δ kernel is "already ruled out by precision Cavendish experiments" (Eq 44–45, their volume argument), which I did not re-adjudicate.
- The step 5 inputs are OSSW's conservative 2022 numbers. Modern LISA Pathfinder or torsion data would tighten the squeeze (UNVERIFIED by how much; not fetched).

## Caveats
- The power counting uses a homogeneous-sphere form factor. A softer UV tail would shift the allowed n range but not remove n = 1.
- IR finiteness for σ_F uses the coherent |m̃_B|² → M². Differential measurements only improve it.
- No independent review yet.
