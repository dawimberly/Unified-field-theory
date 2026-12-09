> **SEE ERRATA:** [errata-claude-review-3-2026-12-08.md](errata-claude-review-3-2026-12-08.md) (Claude review 3, 2026-12-08). PHY-133: SOUND WITH CORRECTIONS (kill test conditional on the LVK ceiling).

**FAIL at the pre-registered operating points: no real setup is decisive at either ℓ = 1 nm or ℓ = 100 nm.** The classical-gravity side is never the bottleneck: for micron-size diamonds, Oppenheim-type CQ gravity (B1 ceiling) predicts a minimum decoherence rate of about 1e12 s⁻¹ (coherence time ≲ 1 ps) at both test lengths, 1e12–1e15 times above the setups' environmental rates. The quantum-gravity side fails in each case: the Bose 2017 numbers are washed out by their own collisional decoherence, the Schut–Mazumdar 2025 operating points sit 4–25% below the entanglement threshold, and Pedalino 2026 gives Φ ≈ 1.5e-13 rad. PRELIMINARY.

# Quantum vs classical gravity predictor for real GME setups (PHY-133, 2026-12-08, PRELIMINARY)

Prereg: [qg-vs-classical-gravity-prereg-2026-12-08.md](qg-vs-classical-gravity-prereg-2026-12-08.md) (commit `1750fd1`, pushed before any computation). Script: `physics/qg_vs_classical.py`. Plot: `physics/qg_vs_classical_2026-12-08.png`. Raw output: `/workspace/uft-work/runs/phy133/results.json` and the fetched papers. All inputs CITED from papers fetched 2026-12-08 unless labelled.

## What each hypothesis predicts
- **Quantum gravity (CITED BMV, 1707.06050 / 1707.06036):** branch phases φ_ab = G m² τ/(ħ r_ab); entanglement for any Φ > 0, limited only by decoherence.
- **Classical gravity (Oppenheim CQ, B1):** zero entanglement (LOCC, CITED 2502.12474 intro; 2203.01982). Decoherence floor (DERIVED, PHY-130 v3 functional unchanged): a superposition of separation s cannot stay coherent longer than t_max(ℓ) = CEIL c³ / [(25/9)(4πG)² (I(0) − I(s))], CEIL = 1.3e-66 (CITED OS26), i.e. Γ_CQ,min = 1/t_max.

## Gates
| Gate | Result |
|---|---|
| G1 PHY-130 flip reproduced | ℓ* = 10.64 nm (ref 10.64), PASS |
| G2 ℓ → 0 numeric vs analytic delta-kernel limit | ratio 0.998 (S1), 0.997 (S2), PASS |
| G3 Bose geometry | Δφ_RL/Δφ_LR = −3.50, matches the paper's 0.7/−0.2. The paper's phases imply m = 1.26e-14 kg (not exactly 1e-14). **Bose's quoted W ≈ 1.16 NOT reproduced:** the printed operators give W = 0.33 at the paper's own phases (0.19 at m = 1e-14 kg); the best CHSH-type witness over local phases gives 1.41. The 1.16 is UNVERIFIED here, so the "stated criterion" W > 1 is unmet in my implementation and I rely on partial-transpose negativity. |
| G4 dimensional / small-Δx limit | Bose geometry: exact Φ = 2.00 × G m² τ Δx²/(ħ d³), so the suggested formula is low by 2 for the four-branch sum. Parallel geometry (S2): ratio 1.00. PASS |

## Decision table (B1 ceiling; ℓ_lo = 1 nm below ℓ*, ℓ_hi = 100 nm above ℓ*)
| Setup (inputs) | Under quantum gravity | Under classical (CQ) gravity | (a) QG signal vs environment | (b) CQ floor ≥ 10× environment | Decisive? |
|---|---|---|---|---|---|
| **S1 Bose 2017**: m = 1e-14 kg, R = 1 µm (ASSUMED sphere), Δx = 250 µm, d = 450 µm, τ = 2.5 s, γ_env = 1/3.5 s⁻¹ (ASSUMED reading of "same order as the 3.5 s fall time") | Φ = 0.31 rad (DERIVED); with γ_env, PPT λ_min = **+0.068** (not entangled); W = 0.09 | W ≤ 1, no entanglement; Γ_CQ,min = 1.3e12 s⁻¹ (ℓ = 1 nm), 1.1e12 s⁻¹ (100 nm), t_max ≈ 1 ps | **FAIL**: the decoherence kills the entanglement (needs γ_env ≤ 0.062 s⁻¹ at these parameters; no phase can survive γ_env τ ≥ 0.89) | TRUE: ratio 4.6e12 and 3.9e12 | **NON-DECISIVE** at both ℓ |
| S1 with γ_env × 0.1 (sensitivity) | λ_min = −0.040 (entangled), W = 0.18 | same | TRUE (literal rule); strict printed-W > 1 never met | TRUE: 4.7e13, 3.9e13 | **decisive at both ℓ (literal rule)** |
| **S2A Schut–Mazumdar 2025**: m = 1e-14 kg, d_min = 35 µm, τ = 1 s, **Δx = 1 µm, γ = 1e-3 Hz** (parallel, PPT) | Φ = 1.5e-3 rad; λ_min = +3.9e-7 (separable by a hair) | no entanglement; Γ_CQ,min = 9.1e11 and 7.0e11 s⁻¹ | FAIL (needs Δx ≥ 1.16 µm) | TRUE: 9.1e14, 7.0e14 | NON-DECISIVE (16% short) |
| S2B: Δx = 3 µm, γ = 1e-2 Hz | Φ = 0.013 rad; λ_min = +3.6e-5 | Γ_CQ,min = 1.3e12, 1.1e12 s⁻¹ | FAIL (needs Δx ≥ 3.70 µm) | TRUE: 1.3e14, 1.1e14 | NON-DECISIVE (23% short) |
| S2C: Δx = 11 µm, γ = 1e-1 Hz | Φ = 0.166 rad; λ_min = +3.8e-3 | same | FAIL (needs Δx ≥ 12.2 µm) | TRUE: 1.3e13, 1.1e13 | NON-DECISIVE (11% short) |
| **S3 Pedalino 2026** (as a comparator with a hypothetical identical partner at 8 nm, ASSUMED): 172 kDa, R = 4 nm, Δx = 133 nm, τ = 12.3 ms, γ_env ≤ 1/τ | Φ = 1.5e-13 rad (would need t ≈ 8e8 s for 0.01 rad) | Γ_CQ,min = 1.0e4 s⁻¹ at 1 nm; 0.036 s⁻¹ at 100 nm | FAIL | TRUE at 1 nm (124×); **FALSE at 100 nm** (4.5e-4×) | NON-DECISIVE (and it is exactly the PHY-130 situation: closes B1 below 10.6 nm, silent above) |

(a) = [Φ ≥ 0.01 rad or the setup's stated criterion] and the decohered state is NPT. Where the paper's stated points (S2) were run through my implementation, they land 11–23% below the threshold; this agrees with the paper's own numbers within the rounding of "~", for example 4 µm at 1e-2 Hz (mine 3.7 µm).

## Overall result
FAIL (pre-registered rule: at least one setup decisive at both ℓ_lo and ℓ_hi). Under the stated operating points no setup is decisive at either ℓ. One honest qualifier: with the Bose setup's environmental decoherence reduced tenfold, or with the Schut–Mazumdar superposition widths raised to the minimum decisive values below, setups become decisive at both test lengths. These are reported as conditions, not as a PASS.

## Minimum decisive parameters (one axis at a time, others at the setup's values; DERIVED)
| Setup | Minimum mass | Minimum separation | Hold time | Environment |
|---|---|---|---|---|
| S1 Bose, γ_env = 0.29 s⁻¹ | none exists (up to 1e-8 kg) | none exists (up to 3 mm, with closest approach fixed at 200 µm) | none exists | **needs γ_env ≲ 0.062 s⁻¹** at m = 1e-14 kg, Δx = 250 µm, τ = 2.5 s |
| S1 Bose, γ_env = 0.029 s⁻¹ | ≥ 6.8e-15 kg | Δx ≥ 107 µm (d = 307 µm) | 0.09 s to 28 s window | the printed-W > 1 criterion is never met |
| S2A (γ = 1e-3 Hz) | ≥ 1.16e-14 kg | **Δx ≥ 1.16 µm** | no rescue by hold time (Φ and γτ both ∝ τ) | |
| S2B (1e-2 Hz) | ≥ 1.23e-14 kg | **Δx ≥ 3.70 µm** | same | |
| S2C (1e-1 Hz) | ≥ 1.10e-14 kg | **Δx ≥ 12.2 µm** | same | |
| S3 Pedalino | impractical | impractical | ~8e8 s for 0.01 rad | |

Minimum mass for (b) alone (CQ floor ≥ 10× environment, density fixed at the setup's implied density): S1 ≥ 1.6e-24 kg at 1 nm, ≥ 1.5e-21 kg at 100 nm; S2A ≥ 9e-26 kg and 8.9e-23 kg. These are far below any mass at which (a) is possible, so (b) never binds for diamonds. Over the whole allowed ℓ range (b) holds for S1 up to ℓ ≈ 0.56 mm and for S2A up to ℓ ≈ 0.18 mm; for S3 only up to ℓ ≈ 3 nm.

## Sensitivity and caveats
- **B2 (transverse positivity, ceiling 1.0e-55, CITED):** Γ_CQ,min drops by 7.7e10. (b) still holds for S1 (ratios 60 and 50) and all S2 points (≥ 144), but fails for S3 at both ℓ.
- **Redundancy with PHY-130:** below ℓ* B1 is already closed by Pedalino, so a new decisive setup adds nothing there. The new information would be above ℓ* (up to about 0.2–0.5 mm), where Pedalino is silent.
- **Superposition existence itself:** at Γ_CQ,min ~ 1e12 s⁻¹ CQ-B1 says the micron-size superposition could not be prepared at all, so merely holding Δx ≳ 1 µm coherently for microseconds would already test B1, independently of any entanglement witness. That is a statement about the PHY-130 functional extended from 8 nm clusters to micron spheres (uniform-sphere density, saturated rate, no atomic granularity), UNVERIFIED beyond that regime.
- **Environment readings:** γ_env for S1 is an order-of-magnitude reading of the paper (ASSUMED), and the verdict for S1 hinges on it (shown with ×0.1). R = 1 µm for S2 is ASSUMED from S1. The DP-model note (2411.02287) says a Diósi–Penrose classical model does produce entanglement, so "classical gravity gives zero entanglement" is specific to the Oppenheim CQ/LOCC class.
- Context papers (2610.04471, 2609.10697, 2611.07153) were fetched but not parameterised; nothing from them is used. Label count: CITED inputs, DERIVED outputs, ASSUMED γ_env(S1), R, partner distance; UNVERIFIED Bose W = 1.16 and CQ rates beyond 8 nm; none FITTED.

**Meaning** A grain-size gravity-entanglement experiment would separate the two hypotheses on the classical side with an enormous margin, so the experiment is limited by whether its environment lets the quantum signal survive (Bose-type collisions) or whether the superposition is wide enough (Schut–Mazumdar needs 1.2, 3.7 or 12 µm at the stated decoherence rates).

No τ_c edits, no emails.
