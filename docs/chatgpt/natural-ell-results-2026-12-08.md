> **SEE ERRATA:** [errata-claude-review-3-2026-12-08.md](errata-claude-review-3-2026-12-08.md) (Claude review 3, 2026-12-08). **PHY-136: UNSOUND.** The reduced-Planck conversion was inverted: reduced mass gives 105/116 µm, not 21/23 µm; no zero-parameter principle lands in the window, so PHY-136 FAILS its own rule.

**PASS by the letter of the rule, but tensioned (PRELIMINARY).** Two principled, zero-parameter candidates land inside (10.6 nm, 1 mm]: the Cohen–Kaplan–Nelson holographic UV cutoff ℓ = √(ℓ_P c/H0) = 47 µm, and the dark-energy cutoff ℓ = (ħc/u_Λ)^{1/4} = 88 µm. These are one piece of physics (the CKN vacuum energy Λ⁴ ≈ dark-energy density), not two independent hits. Both primaries are excluded by the Eöt-Wash 1/r² test **if** the Newtonian coupling is smeared at ℓ, and CQ positivity says it must be (DERIVED below). Only the reduced-Planck-mass CKN variant (21–23 µm) survives that test. Separately, OP25's crude CQ energy budget, taken at face value, excludes the whole window (it needs ℓ ≳ 0.3 m). None of the CQ-native candidates lands in the window.

# PHY-136 results: a natural home for the CQ smearing length ℓ? (2026-12-08, PRELIMINARY)

Prereg: `natural-ell-prereg-2026-12-08.md` (commit 85fb593, pushed before computing). Code: `physics/natural_ell.py`. Raw: `/workspace/uft-work/runs/phy136/` (sources, NIST pages, results.json, run.log).
Constants (CITED, fetched this session): ħ, G, c, m_p, ℓ_P = 1.616255e-35 m, r_p = 0.84075 fm (CODATA via NIST); H0 = 67.4 km/s/Mpc, Ω_m = 0.315 (Planck 2018). Derived from these: Ω_Λ = 0.685, c/H0 = 1.3725e26 m, u_Λ = 5.25e-10 J/m³ (DERIVED).

## Candidates
| # | Principle (argument in prereg) | ℓ | Status |
|---|---|---|---|
| C1 | Planck length | 1.6e-35 m | OUT (below; excluded by PHY-130) |
| C2 | Nucleon Compton wavelength ħ/(m_p c) | 2.1e-16 m | OUT (below) |
| C3 | Proton radius (Penrose mass distribution; GMORS24's "as large as the proton radius") | 8.4e-16 m | OUT (below) |
| C4 | Gravitational Bohr radius ħ²/(G m_p³) | 3.6e22 m | OUT (above) |
| C5 | Ng–van Dam foam (ℓ_P² c/H0)^{1/3} | 3.3e-15 m | OUT (below) |
| **C6** | **CKN UV/IR bound √(ℓ_P c/H0)** | **4.71e-5 m (47 µm)** | **IN; excluded by Eöt-Wash if the drift is smeared; over the C9 budget** |
| C6 variants | de Sitter L / reduced M_P / both | 52 / 21 / 23 µm | IN. The reduced-M_P versions pass Eöt-Wash; all are over the C9 budget |
| **C7** | **Dark-energy cutoff (ħc/u_Λ)^{1/4}** | **8.81e-5 m (88 µm)** | **IN; excluded by Eöt-Wash if the drift is smeared; over the C9 budget** |
| C8 | CQ noise = quantum zero-point at the cutoff, ℓ_P/√(2πD_T), with D_T ≤ 3.3e-67 | ≥ 1.12e-2 m | OUT (above, for every allowed D_T) |
| C9 | CQ energy budget = dark energy (OP25 Eq 3.53 saturated, D_T ≥ floor/4) | ≳ 0.3 m (coarse grid) | OUT (above) |
| C10 | Tradeoff edge (LVK-saturated) | 10.6 nm | boundary by construction; not a prediction |
| C11 | GMORS24 dimensional transmutation | none | free parameter ("can happen at any scale … determined by experiment"); does not qualify |

## Checks on the in-window candidates
- **Existing data (PHY-134 machinery).** Not excluded. At 47 µm the binding floor is LPF D0-heating, 1.2e-72, against the LVK ceiling 1.3e-66: a margin of 6.0 dex (6.3 dex at 88 µm).
- **The drift must be smeared (DERIVED from OSSW23 Eq 29–31, CITED).** Positivity requires 2D2(k)D0(k) ≥ |D1(k)|². With D0 and D2 smeared as e^{−k²ℓ²} (the PHY-130/134 convention), the Newtonian coupling D1(k) must fall at least as fast, e^{−k²ℓ²}. Otherwise D2 has to grow as e^{+k²ℓ²}, which is UV-divergent diffusion. So the Newtonian potential between point masses becomes ∝ erf(r/2ℓ)/r.
- **Eöt-Wash (2002.11761, CITED).** 1/r² holds from 52 µm to 3 mm; gravitational-strength Yukawa forces are excluded for λ ≥ 38.6 µm. The rough mapping erfc(52 µm/2ℓ) = e^{−52/38.6} gives ℓ_max ≈ 33 µm (UNVERIFIED approximation, not a fit to their data). So C6 (47 µm) and C7 (88 µm) are excluded at the primary level, and the reduced-M_P CKN variants (21–23 µm) survive. This also lowers the window's assumed 1 mm upper end to ≈ 33 µm.
- **C9 energy budget (OP25, CITED, heavily caveated).** It assumes a linear model, no Hubble friction, no running of the couplings, and D_T ≈ D2. Under those assumptions the CQ gravitational-wave energy over 1/H0 exceeds u_Λ for every ℓ below ≈ 0.3 m, even at the minimum D_T allowed by the coherence and heating floors (at 47 µm: needed D_T ≤ 4e-93, but D_T ≥ 1e-72). Taken at face value, this excludes the whole (10.6 nm, 1 mm] window. OP25 itself calls it "only a guide".

## Predictions (decoherence floor Γ_min = K_P[I(0)−I(Δx)]/(c³·1.3e-66), DERIVED; the minimum CQ decoherence for D2 at the LVK ceiling)
| Setup | C6 CKN 47 µm | C6 reduced-M_P 21 µm | C7 88 µm |
|---|---|---|---|
| Bose 2017 (1e-14 kg, R = 1 µm, Δx = 250 µm, τ = 2.5 s) | 1.2e6 s⁻¹ (Γτ = 3e6) | 1.3e7 s⁻¹ | 1.6e5 s⁻¹ |
| Schut–Mazumdar 2025 (1e-14 kg, Δx = 1 µm, τ = 1 s, target γ ~ 1e-3 Hz) | 1.4e2 s⁻¹ | 7.6e3 s⁻¹ | 5.9 s⁻¹ |
| Pedalino 2026 (172 kDa, Δx = 133 nm, τ = 12.3 ms) | 1.9e-15 s⁻¹ (Γτ = 2e-17) | 1.1e-13 s⁻¹ | 8.5e-17 s⁻¹ |

- **Already excluded or tensioned?** Pedalino-type data cannot see any of them; they are 15–17 orders below. Bose-type and Schut–Mazumdar-type runs have not been done. If either ever reaches its target coherence, it kills every candidate here by 2–7 orders of magnitude.
- **Next-generation Pedalino-type run** (R ≪ ℓ). To kill or confirm, it needs Γ_min τ ≥ 1:
  - Δx ≪ ℓ: M·Δx·√τ ≥ 8.6e-22 kg·m·s^{1/2} (CKN 47 µm), 1.1e-22 (21 µm), 4.1e-21 (88 µm). At Pedalino's Δx and τ that means M ≥ 3.5e13 Da (47 µm), 4.7e12 Da (21 µm), 1.7e14 Da (88 µm), about 10^8–10^9 times today's 172 kDa.
  - Δx ≫ ℓ, τ = 1 s: M ≥ 9e-18 kg (47 µm), 2.7e-18 kg (21 µm), 2.3e-17 kg (88 µm).
  - Confirmation signature: excess decoherence ∝ M²Δx²/ℓ⁵ for Δx ≪ ℓ, saturating to M²/ℓ³ for Δx ≫ ℓ, with a matching acceleration noise S_a = c³D2/(24π^{3/2}ℓ) (R ≪ ℓ). A coherent superposition at those parameters kills it.

## Verdict
**PASS (rule letter), tensioned.**
- **What the window contains.** Only the holographic/dark-energy family (C6/C7, one idea) gives a parameter-free ℓ in the window, anchored to measured H0 and Ω_Λ. Every CQ-native or particle-physics principle lands outside it: C1–C5 and C8–C9 are out, C10 is the edge, C11 has a free parameter.
- **What the tensions do.** The primaries at 47 and 88 µm fall to Eöt-Wash once the drift is smeared, which positivity requires. The reduced-Planck variant (21 µm) survives, but choosing it is an O(1) convention choice. The OP25 budget, if it is right, removes the whole window.
- **Plain reading.** Smeared classical gravity has at best one fragile natural home: holographic, near 20–50 µm. It has no home if the OP25 budget holds, and that leans towards quantum gravity. The decisive lab test for the surviving 21 µm value is a Bose- or Schut–Mazumdar-type 1e-14 kg superposition held for 1 s. CQ at ℓ = 21 µm predicts Γ ≥ 7.6e3 s⁻¹ there, against their 1e-3 Hz target.

## Caveats
- The Eöt-Wash mapping is a one-point approximation (UNVERIFIED). A proper fit of erf-smearing to their data is needed before calling C6/C7 excluded.
- The C9 grid is coarse (0.25 dex), and the heating floors beyond 1 mm are extrapolated from PHY-134 data.
- CKN is not a CQ result. Applying it as the CQ smearing scale is ASSUMED.
- The diamond radius of 1 µm is ASSUMED, carried over from PHY-133.
- No independent review yet.
