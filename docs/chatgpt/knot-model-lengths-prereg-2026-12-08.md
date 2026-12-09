# PHY-139 pre-registration: does Dan's knot model produce a gravity-smearing length in the allowed window? (2026-12-08, PRELIMINARY)

Run under [METHODS.md](METHODS.md). Written and committed **before any candidate length is computed**. The τ_c working paper is not touched.

## Question (one, yes/no)
Does the knot model, with **no new parameters and no tuning**, produce a length that lands in the classical-gravity smearing window **(10.6 nm, 43 µm]** (PHY-130..137), and one within ×2 of ℓ = 21 µm (10.5–42.1 µm; the survivor is 21.04 µm, with 23.12 µm also allowed)? Window numbers are CITED from the repo notes [natural-ell-results](natural-ell-results-2026-12-08.md) and [eotwash-smeared-gravity-results](eotwash-smeared-gravity-results-2026-12-08.md), read this session.

## What the model actually has fixed (read from the repo this session)
- **Dimensionless model:** Faddeev–Skyrme field, κ = 0.5, M = 1 (ASSUMED), knot rms size 2.185 L₀, barrier/knot-energy ratio 0.1286 (grid B), ħ̃ unfixed. Source: [claude-brief-2026-12-06](claude-brief-2026-12-06.md), [barrier-anchor](barrier-anchor-2026-12-06.md) (PHY-90).
- **The model has no length scale of its own.** PHY-90, PHY-91, PHY-106 each show that an SI length needs an inserted measured constant plus an identification. So "no new parameters" means: use only the SI conversions the repo has **already committed**, with their existing labels. Three exist:
  1. **PHY-106 / PHY-122 route:** E_knot = m_e c², L_unit = ƛ_C·M_gs/ħ̃, ħ̃ free (range 0.15–3). Knot rms 1.14–7.13 pm.
  2. **PHY-91 Mode A (EM anchor):** E_knot = m_e c² plus α inserted: L₀ = 2.80×10⁻¹⁰ m (grid A), 2.84×10⁻¹⁰ m (grid C). The only conversion with 2 equations for 2 unknowns. Its dipole check failed, so the identification is weak.
  3. **PHY-90 (barrier = measured ionization energy):** needs a free coupling g. g = 1 is the "no number" choice.
- **τ_c inputs (REPO, not derived from the model):** the motivating window 0.35–0.9 as, and 0.14572 as (PHY-71/76, R = a₀, one declared fit). PHY-122 found no energy anchor; τ_c has only upper bounds.
- **Internal mode frequencies** (PHY-110, grid A, units of 1/L₀, c = 1): tilt 0.181, rotor 0.354, magnon gap 0.433, 2×rotor 0.708.

## Eligibility rules (fixed now)
A candidate **counts toward PASS only if all hold**:
- **E1 Universal.** A gravity smearing scale must be the same for all matter, so anchors tied to one target atom or one material are ineligible.
- **E2 Zero free parameters.** No free g, no free ħ̃. If a candidate's range over a free parameter straddles the window edge, it is ineligible.
- **E3 Reason first.** The physical reason below is fixed before its number is seen.
Ineligible candidates are still reported with their values and labelled "not a pass".

## Candidate list (N = 14 plus sub-rows; fixed; nothing may be added after the numbers are seen)
Disclosure: while reading the repo notes I saw that the quoted SI lengths are mostly pm–nm. The list was built to include **every** length the notes expose, not only likely hits.

| ID | Length | Physical reason it would be the gravity smearing scale | Inputs | Eligible? |
|---|---|---|---|---|
| A1 | c·τ_c for τ_c = 0.35, 0.9 and 0.14572 as | In a causal theory, mass can only be smeared over the distance a signal travels during one release/lock event | τ_c (REPO), c (CITED) | yes |
| A2 | √(ħ τ_c / m_e) | The quantum spreading length of the bound electron during one release time | τ_c (REPO), ħ, m_e (CITED) | yes |
| B1 | knot rms size R = 2.185 L_unit, ħ̃ = 0.15–3 | Mass-density smearing equals the knot core (the mapping used in PHY-121/PHY-106's R0 test) | PHY-106 table | ħ̃ free: ineligible if range straddles an edge |
| B2 | PHY-91 Mode A rms R = 2.185 L₀ (and L₀ itself) | The one SI conversion with equations equal to unknowns | α, m_e (CITED) | yes |
| C1 | ħc / E_lock, E_lock = 0.1286 m_e c² (the knot's own barrier, 65.7 keV) | Coherence (reduced Compton) length of the lock energy: shorter distances resolve the lock | barrier ratio (REPO), m_e (CITED) | yes |
| C2 | ħc / IE, IE = He 24.58741 eV and H₂ 15.42593 eV | Same, with the lock barrier anchored to the measured binding energy as in PHY-90 (the "length tied to a measured binding energy") | NIST WebBook | **no (E1: per target)** |
| C3 | PHY-90 L₀ and R = 2.185 L₀ at g = 1 (He, H₂) | The "one ħ-scale quantum of action" choice | PHY-90 | **no (E1, E2: g)** |
| C4 | FeGe mapping: L = κA/D = 2.78 nm; knot ≈ 11 nm | Material hopfion size from measured FeGe constants | PHY-108 | **no (E1: one material)** |
| D1 | λ = 2π L₀/ω for the magnon gap ω = 0.433 | Dan's "waste wavelength": the longest wavelength the knot can radiate freely | Mode A L₀, PHY-110 | yes |
| D2 | λ = 2π L₀/ω for 2×rotor, ω = 0.708 | The rotor's second-harmonic radiation (PHY-110 resonance 2) | same | yes |
| D3 | λ = 2π L₀/ω for the tilt mode, ω = 0.181 | The longest internal period of the knot (bound, not radiated) | same | yes |
| E1 | √(R_B2 · ℓ_P) | Geometric mean of the knot and gravity's own length | Mode A R, ℓ_P (CITED) | yes |
| E2 | √(c τ_c · ℓ_P), τ_c = 0.9 as | Geometric mean of the release distance and gravity's own length | τ_c, ℓ_P | yes |
| E3 | ƛ_C · (m_P / m_e) | The hierarchy length: the knot's Compton length scaled by the gravity-to-electron mass ratio (the model's α_G = G m_e²/ħc is exactly (m_e/m_P)²) | m_e, m_P (CITED) | yes |

**Numerology guard.** No exponent scans (E1–E3 use exponents ½ and 1 only, written above). No new constants. No rescaling by 2, π or 2π except where the formula above has it. No candidate may be added, dropped or redefined after numbers are seen. The only number-dependent step is reading the in/out status.

**Look-elsewhere baseline (DERIVED, stated now):** the window is ln(43 µm / 10.6 nm) = 8.31 e-folds wide; the ×2 band around 21 µm is ln 4 = 1.39 e-folds. If model-derived lengths were spread log-uniformly over 10⁻²⁰–10⁻³ m (39.1 e-folds), a random candidate lands in the window with p = 0.21 and in the ×2 band with p = 0.035. I will report how many of the N candidates land in each and compare with that rate.

## Pass/fail rule
- **PASS:** at least one **eligible** candidate lies in (10.6 nm, 43 µm].
- **STRONG PASS:** an eligible candidate lies within ×2 of 21 µm (10.5–42.1 µm).
- **FAIL:** no eligible candidate lies in the window. Report where each one lands, and the factor to the nearest window edge.
- Ineligible in-window values are reported as "not a pass".
- Also reported, as DERIVED context: the τ_c that c·τ_c would need to reach 10.6 nm and 21 µm.

## Labels and verification
External inputs fetched this session and logged in `/workspace/uft-work/runs/phy139/inputs.txt`: NIST CODATA 2022 (c, ħ, m_e, ℓ_P, m_P, ƛ_C, G, α), NIST WebBook IEs, Sainadh arXiv:1707.05445 (7.13 as/°). Repo values (τ_c window, 0.14572 as, barrier ratio, L₀ values, knot sizes, mode frequencies, window edges) are REPO, read this session from the committed notes cited above; they are not external. The repo's 10.3 as attoclock ceiling was not re-fetched, so it is UNVERIFIED and is not used for any verdict. PRELIMINARY.
