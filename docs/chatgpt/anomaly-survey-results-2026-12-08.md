No anomaly passes (PRELIMINARY). X17 fails because MEG II excludes the fixed ATOMKI rate at 90% CL (p = 0.062, marginal), though a narrow electron-coupling window survives if α(Rb) is used. The neutron-lifetime dark decay fails the neutron-star bound. The Cs-vs-Rb α conflict cannot be addressed by a new boson. All other candidates are RESOLVED or WEAKENED.

# PHY-131 results: live fm–nm anomalies vs one-parameter new physics (2026-12-08, PRELIMINARY)

- Pre-registration: [anomaly-survey-prereg-2026-12-08.md](anomaly-survey-prereg-2026-12-08.md) (`2f9e510`).
- Script: [physics/anomaly_survey.py](physics/anomaly_survey.py). Plot: [physics/anomaly_survey_2026-12-08.png](physics/anomaly_survey_2026-12-08.png).
- Raw sources (abstracts, PDFs) and results.json are in `/workspace/uft-work/runs/phy131/` (not committed).

## Status (Stage 0; full sources in the prereg)

| Candidate | Status | Key fetched source |
|---|---|---|
| X17 / ATOMKI | LIVE (contested) | PADME 2505.24797 (≈2σ global at 16.90 MeV); MEG II 2411.07994 (null; ATOMKI hypothesis p = 6.2%) |
| Muon g−2 | RESOLVED | WP25 2505.21476: 38(63)e-11; FNAL final 2506.03069 |
| Proton radius | RESOLVED | 2604.15546 ("no more") |
| Hydrogen spectroscopy | RESOLVED (with proton radius) | 2604.15546 |
| Deuterium spectroscopy | not classified (no current source fetched) | — |
| Helion–alpha radius difference | RESOLVED (1.2σ, DERIVED) | 2601.19444 vs 2305.11679 |
| Neutron lifetime | LIVE | 2406.10378 (4.4σ), UCNτ 2409.05560, J-PARC 2412.19519 (beam with electron detection agrees with bottle) |
| King-plot nonlinearity | WEAKENED (SM nuclear polarisation possible; Yb disfavours a lone new boson) | 2412.10277, 2601.08487 |
| α (Cs vs Rb) / electron g−2 | LIVE (measurement conflict, 4.5σ DERIVED) | 2601.05288 Eqs (38)–(39) |
| Cabibbo angle anomaly | WEAKENED (2.8σ → 1.8σ) | 2611.18830 (Nov 2026) |

## PASS/FAIL

### A. X17 (protophobic vector, m = 16.88 MeV)

Single coupling ε = ε_e = ε_μ. The ATOMKI-preferred band is [2e-4, 1.3e-3].

| Constraint (90% CL) | Allowed ε | Effect on the band |
|---|---|---|
| NA64 visible | excludes 1.2e-4 to 6.8e-4 | leaves [6.8e-4, 1.3e-3] |
| PADME | ≤ 1.9e-3 | no cut |
| μ g−2 (WP25) | ≤ 1.34e-3 | no cut |
| e g−2, α(Rb) | [3.3e-4, 9.3e-4] | leaves **[6.8e-4, 9.3e-4]** (0.14 orders wide) |
| e g−2, α(Cs) | none: needs δa_e < 0, a vector gives > 0 | **closed** |
| MEG II (fixed ATOMKI nucleon rate) | p = 0.062 < 0.10 | **excluded at 90% CL** (by 0.15σ; not at 95%) |

**Verdict: FAIL.** The cause is the nucleon sector (MEG II), marginal. The electron sector alone would PASS with α(Rb) (window 6.8e-4 to 9.3e-4) and FAIL with α(Cs).

### B. Neutron lifetime (dark decay n → χφ, parameter BR)

- **Required:** τ_β = τ_bottle/(1−BR) within 2σ of the proton-beam value 887.7 ± 2.2 s, so τ_β ∈ [883.3, 892.1] s. The central value gives BR = 1.11%.
- **J-PARC beam (electron detection), 90% CL:** τ_β ≤ 884.3 s. That leaves a marginal window τ_β ∈ [883.3, 884.3], i.e. BR = 0.62–0.74%. The central value is 2.4σ off.
- **Neutron stars:** a dark baryon near the neutron mass without self-interactions is excluded once stars above 0.7 M☉ exist (1802.08244). XTE J1814-338 has 1.2 M☉ (2602.04477).

**Verdict: FAIL** (neutron stars). Escaping this requires a second ingredient (repulsive self-interaction).

### C. α conflict (Cs vs Rb)

**N/A.** Both are atom-recoil h/m determinations, and a boson coupled to electrons cannot split them. Not a PASS.

## Checks

- My one-loop evaluation reproduces 2601.05288's couplings at 17 MeV:
  - ε_e(Rb) = 0.702e-3 against their 0.69e-3.
  - ε_μ(WP25) = 0.699e-3 against their 0.703e-3.
  - |Cs| gives 1.22e-3 against their 1.19e-3.
- 2601.05288 quotes ε_e(Cs) = 1.19e-3 from the absolute value of a negative residual. A vector cannot produce a negative δa_e, so that number is not a valid fit, and α(Cs) excludes the vector outright.
- Their Eqs (38)–(39) print ×10⁻¹⁰. Only 1e-14 is consistent with their own ε values, so 1e-14 is used here (DERIVED).
- NA64's exclusion is quoted at 16.7 MeV and applied flat at 16.88 MeV (approximation, flagged).

## Bonus: one coupling for two anomalies?

Yes, within the electron sector only. ε ∈ [6.8e-4, 9.3e-4] simultaneously:
- sits in the ATOMKI-preferred band;
- fits the a_e residual relative to α(Rb) within 2σ (allowed range [1.7e-4, 9.7e-4]);
- respects NA64, PADME and muon g−2 (now SM-consistent).

The same model fails as a whole because MEG II disfavours the nuclear rate it needs (p = 0.062), and because α(Cs) would forbid any vector.

## Meaning

Following the data: by December 2026 most of the famous small-scale anomalies are resolved or weakened. The two still alive cannot be explained by a single one-parameter ingredient without breaking an existing bound, the X17 only marginally so. The decisive near-term tests are the Jefferson Lab Hall-B X17 run (scheduled May–July 2026; no result fetched), a resolution of α(Cs) vs α(Rb), and more MEG II statistics.
