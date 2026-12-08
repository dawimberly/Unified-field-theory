# PHY-131 pre-registration: live atomic- and nuclear-scale anomalies against one-parameter new physics

Date: 2026-12-08 (America/Chicago). Status: PRE-REGISTRATION, written before any fit. Label: PRELIMINARY. Every value below comes from a source fetched this session; abstracts and PDFs are in /workspace/uft-work/runs/phy131/.

## Question

Among measured discrepancies at fm to nm scales that are still LIVE in December 2026, is there one where a single new ingredient with one free parameter explains it without violating the other existing bounds?

## Stage 0: status survey

| Candidate | Status | Basis (fetched source, date) |
|---|---|---|
| X17 / ATOMKI | **LIVE (contested)** | PADME 2505.24797 (May 2025): largest excess at √s ≈ 16.90 MeV, about 2σ global (1.77±0.15σ per 2504.11439). MEG II 2411.07994 (Nov 2024): no significant signal; the ATOMKI hypothesis (R18.1 = 6(1)e-6, m = 16.97(22) MeV) has p = 6.2% (1.5σ) and the Feng et al. hypothesis p = 1.8%. Jefferson Lab Hall-B X17 run planned for May–July 2026 (2601.05288); no result fetched. |
| Muon g−2 | **RESOLVED** | FNAL final 2506.03069 (June 2025): a_μ(exp) = 116 592 0715(145)e-12. WP25 2505.21476: a_exp − a_SM = 38(63)e-11, "no tension". |
| Proton radius puzzle | **RESOLVED** | 2604.15546 (Apr 2026): "The proton radius puzzle is no more." |
| Hydrogen and deuterium spectroscopy | Hydrogen: **RESOLVED** with the proton radius (same source). Deuterium: not classified, because no 2024–2026 status source was fetched, so it is dropped. | — |
| Helion–alpha radius difference (found in survey) | **RESOLVED** | 2601.19444 (Jan 2026): r_h² − r_α² = 1.0676(10) fm², "consistent with other recent determinations". Against muonic 1.0636(31) fm² (2305.11679) the difference is 1.2σ (DERIVED). The earlier 3.6σ (2306.02333) is superseded. |
| Neutron lifetime (beam vs bottle) | **LIVE** | 2406.10378 (2024): 4.4σ between proton-detection beam (NIST 887.7±2.2 s) and storage. UCNτ 2409.05560: 877.82 ± 0.22 (stat) +0.20/−0.17 (sys) s. J-PARC beam with electron detection 2412.19519: 877.2 ± 1.7 (stat) +4.0/−3.6 (sys) s, consistent with bottle and 2.3σ from the proton-beam average. Still called open in 2611.29328 (Nov 2026). |
| King-plot nonlinearity (Ca, Yb) | **WEAKENED** (as a BSM signal) | Ca 2412.10277: about 900σ nonlinearity, but nuclear polarisation is identified as a possible SM explanation; it gives bounds, not a signal. Yb 2601.08487 (Jan 2026): five-transition data are inconsistent with a new particle as the sole extra contribution for m_φ ≤ 6.5 keV and 18–100 keV. |
| Electron g−2 / α (Cs vs Rb) | **LIVE** (a measurement conflict) | 2601.05288 (Jan 2026) Eqs (38)–(39): Δa_e(Cs 2018) = −102(26) and Δa_e(Rb 2020) = +34(16), in units of 1e-14. The paper prints ×10⁻¹⁰, but its own ε values (0.69e-3, 1.19e-3 at 17 MeV) reproduce only with 1e-14 (DERIVED consistency check). The Cs–Rb gap is 4.5σ (DERIVED). |
| Cabibbo angle anomaly | **WEAKENED** | 2611.18830 (Nov 2026): the earlier 2.8σ deficit is reduced to 1.8σ by realistic nuclear (EFT) uncertainties, δV_ud ≈ 6e-4. |

## Models for the LIVE anomalies (fixed form, one free coupling)

### A. X17: protophobic vector, mass fixed at m_X = 16.88 MeV

- **Mass:** 16.88 ± 0.05 MeV, the PADME + nuclear combination (2504.11439).
- **Couplings:** lepton-universal kinetic-mixing-like ε_e = ε_μ = ε is the single free coupling. Nucleon couplings are fixed (protophobic) to reproduce the ATOMKI rate, so they are not free. Neutrino coupling is set to zero (2601.05288 benchmark).
- **Required band at ≤ 2σ:** ε_e ∈ [2e-4, 1.3e-3], the ATOMKI-preferred range (2601.05288 Sec. 4.1, citing Feng et al.).
- **Constraints (90% CL):**
  - (a) NA64 visible excludes 1.2e-4 < ε_e < 6.8e-4 (2601.05288 Eq 44).
  - (b) PADME 90% limit g_ve ≤ 5.6e-4 near 16.9 MeV, so ε_e ≤ 1.9e-3 (Eq 49).
  - (c) Electron g−2 with α(Rb): δa_X ∈ [Δa − 1.645σ, Δa + 1.645σ] = [7.7, 60.3]e-14. A second variant uses α(Cs): [−145, −59]e-14, which is negative, so a vector (δa > 0) is excluded entirely.
  - (d) Muon g−2 WP25: δa_X ≤ 38 + 1.645 × 63 = 142e-11.
  - (e) MEG II: the ATOMKI rate hypothesis has p = 0.062 < 0.10, so it is excluded at 90% CL independently of ε (a FAIL criterion on the fixed nucleon sector). Reported separately as "marginal" because p > 0.05.
  - (f) NA48/2: requires protophobia (2601.05288), satisfied by construction.
- **Loop formula:** δa_ℓ = (α/2π) ε² ∫₀¹ 2x(1−x)² / [(1−x)² + x (m_X/m_ℓ)²] dx (standard one-loop vector; the ε² α scaling as in 2601.05288 Eq 3).

### B. Neutron lifetime: neutron dark decay n → χ + φ, branching ratio BR as the single parameter

- **Form:** Fornal–Grinstein type, dark-baryon mass near the neutron mass, no self-interactions.
- **Required:** τ_β = τ_bottle/(1−BR) must match the proton-beam value 887.7 ± 2.2 s within 2σ, and τ_bottle = UCNτ 877.82 ± 0.29 s.
- **Constraints:**
  - (a) J-PARC electron-detection beam measures τ_β directly: 877.2 s with upper error √(1.7² + 4.0²) = 4.35 s. The 90% upper bound is τ_β ≤ 877.2 + 1.645 × 4.35.
  - (b) Neutron stars heavier than 0.7 M☉ require a dark baryon above 1.2 GeV or strongly repulsive self-interactions (McKeen et al. 1802.08244). The observed compact star XTE J1814-338 has M = 1.2 M☉ (2602.04477). The fixed one-parameter form (χ near the neutron mass, no self-interaction) therefore fails (b) unless a second ingredient is added.

### C. α tension (Cs vs Rb)

- Both are atom-recoil h/m measurements. A new boson coupled to electrons shifts a_e but cannot make two recoil determinations of α disagree, so the conflict itself is not addressable by the model class. It is recorded as N/A (not a PASS).
- The a_e residual relative to α(Rb) (+2.1σ) is tested inside model A as the bonus cross-check.

## PASS/FAIL rule (fixed now)

- **PASS** for an anomaly: some coupling value in the required band (≤ 2σ residual) lies inside the 90% CL allowed region of every listed constraint.
- **FAIL:** every required coupling is excluded by at least one constraint.
- **Margin:** in coupling space, the width of the overlap if one exists (log10 of upper over lower); otherwise the log10 gap to the nearest allowed edge, or the σ excess for rate-type constraints.
- **Bonus:** does a single ε explain both X17 (ATOMKI band) and the a_e(Rb) residual?
- **Output:** one plot of ε vs mass near 17 MeV with the required bands and exclusions. No tuning after results.
