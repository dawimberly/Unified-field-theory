# PHY-145 prereg: is the OS26-covariant n = 0 kernel with an unsmeared Newton drift still allowed with coherent terms and current data? (2026-12-08)

Status: PREREGISTRATION, committed and pushed before the computation. This is Claude's named next check from the PHY-143 review (errata-claude-review-phy143-2026-12-08.md, PHY-144). Approved by Dan ("Run it").

Disclosure: while planning, I did a back-of-envelope estimate in my head. It suggested that the nucleon-regulated decoherence rate is far above the atom-interferometer bounds. The rule below is fixed regardless of that estimate.

## Sources fetched this session (2026-12-08, ~22:15 CST; raw in /workspace/uft-work/runs/phy145/)
- **OS26**, arXiv 2605.05375 (https://arxiv.org/pdf/2605.05375). Quotes (CITED):
  - "D1 = 8πG_N"; "we will stick to a local diffusion matrix of the form D2(x,x′) := D2 δ⁴(x−x′) for reasons of general covariance".
  - Trade-off "D0 ≥ 64π²G_N² D2⁻¹".
  - Condition 2(a): "the noise kernel is ultra-local, so that the noise contains no spatial or temporal derivatives". The n = 0 kernel is D0, D2 ∝ δ⁴, i.e. constant in k.
- **OSSW**, arXiv 2203.01982 (https://arxiv.org/pdf/2203.01982). CITED:
  - Eq 23: D1 D0⁻¹ D1† ⪯ 2D2. Eq 30: the kernel form.
  - Eq 38: local Newtonian back-reaction ⟨D1,πΦ⟩ = −⟨m̂⟩, with D1 = ½ in App D. This gives D2 = ⅛ D0⁻¹ at saturation (D10–D11).
  - Eq 42: σ_F² = (2G²/T)∫…⟨D2⟩ for the time-averaged force magnitude.
  - Eq E16: λ = ∫∫ D0(x,y) Δm(x) Δm(y).
- **LISA Pathfinder final**, Armano et al., PRL 120, 061101 (2018). The abstract was fetched via PubMed 29481269 and ESA sci.esa.int/59964 (CITED): differential acceleration noise "(1.74 ± 0.05) fm s⁻²/√Hz above 2 mHz" (ESA page: ±0.01) and "(6 ± 1)×10 fm s⁻²/√Hz at 20 μHz".
- **LPF test masses**, Armano et al., PRL 116, 231101 (2016). The text was obtained only as a search-result excerpt of the APS PDF, so it is CITED (excerpt): "two quasi cubic test masses, of size (46.000 ± 0.005) mm and mass M = (1.928 ± 0.001) kg … gold platinum alloy … centers separated by … (376.00 ± 0.05) mm".
- **Pedalino et al. 2025/2026**, arXiv 2507.21211 (Nature 2026). CITED:
  - "sodium clusters with a mean mass of 172 kDa"; "visibility of V = 0.10 ± 0.01".
  - Velocities "around 160 m/s"; gratings "separated by 0.983 m".
  - The visibility agrees with the quantum model.
- **Panda et al. 2024**, arXiv 2210.07289 (Nature Physics 2024). CITED:
  - Cs-133 spatial superposition with "Δz = 1.9 μm", coherence "up to 70 seconds".
  - Ext. Data Table 1, 70 s row: contrast Ĉ = 2.86 % with σ = 1.00 %. "The maximum contrast is C = 0.5".
- **NIST CODATA** (physics.nist.gov/cuu, fetched this session; CITED): G = 6.67430e-11 m³ kg⁻¹ s⁻²; m_p = 1.67262192595e-27 kg; u = 1.66053906892e-27 kg; proton rms charge radius r_p = 8.4075e-16 m.

## Question (one)
For the n = 0 kernel (D0(x,y) = D0 δ³, D2(x,y) = D2 δ³, Φ-independent, universal constants) with a local Newton drift, is there a pair (D0, D2) that satisfies the trade-off D0·D2 ≥ κ and is still allowed by the best sourced force noise (LPF) and the best sourced decoherence bound (Panda 2024, Pedalino 2026)?

## Normalisation bracket (factor-2 issue, unresolved, so both are reported)
- **κ_OSSW = 1/8:** OSSW Eq 23 with D1 = ½, in the Newtonian normalisation where Eq 42 and E16 are written. This is the primary value.
- **κ_OS26 = 1/4:** OS26 writes D0D2 ≥ D1² (64π²G²) instead of D1²/2 (32π²G²). Mapped to the OSSW normalisation, this doubles κ.
- The G-placement difference (D1 = 8πG vs G in the Φ dynamics) is ASSUMED to be absorbed by working entirely in the OSSW normalisation, which is the one where Eq 42 and E16 are stated.

## Squeeze formula, combining two experiments
A2 (ASSUMED, an OS26 premise): D0 and D2 are universal constants. The bound on D2 from one system and the bound on D0 from another can then be combined through D0·D2 ≥ κ.
1. **D2 ceiling from LPF (one axis, differential).**
   - The n = 0 noise is white in time (Markovian δ). Eq 42 implies, per axis (isotropic self term), a one-sided PSD S_Fx = (4/3)G² D2 I_self, where I_self = ∫d³x |E|² and E(x) = ∫d³y m(y)(x−y)/|x−y|³.
   - The differential acceleration then has S_Δg = (2/M²)(4/3)G² D2 I_self (1 − c), where c ∈ [0, 0.2] is the TM1–TM2 correlation (bracket; the full-vector value is (5R/6d) ≈ 0.063).
   - So D2_max = 3 S_Δg,meas M² / (8 G² I_self (1 − c)), using the LPF minimum S_Δg^½ = 1.74 fm s⁻²/√Hz. White noise must lie below the lowest measured point, so I use the band above 2 mHz. The one-sided PSD convention is ASSUMED, and its possible factor 2 is inside the tolerance.
   - **Geometry: the actual LPF test mass.** M = 1.928 kg, a 46 mm cube, modelled as a homogeneous sphere of equal volume, R = 0.6204 × 46 mm. Coherent I_self = 24πM²/(5R), plus the incoherent constituent self-terms N·24π m_p²/(5 r_N) (computed and shown; expected negligible).
2. **D0 ceiling from interferometers (per experiment, separation ≫ r_N, so cross terms vanish, E18 form).**
   - λ = D0 ∫(m_L² + m_R²) = 2 D0 Σ_i m_i²/V_i, so D0_max = λ_max / (2 Σ_i m_i²/V_i).
   - **Branch M (A1):** constituents are nucleons, modelled as homogeneous spheres of radius r_N = 1.0 fm (nominal). Cross-check: R = √(5/3)·r_p = 1.085 fm. N = M/u.
   - **Branch P:** point constituents, so Σ m²/V = ∞ and D0_max = 0. Any finite D2 then violates the trade-off (FAIL by construction, stated now).
   - **λ_max (ASSUMED conversion):**
     - Panda: λ_max = ln(0.5/C_2σ)/τ with C_2σ = 2.86 − 2×1.00 = 0.86 %, τ = 70 s.
     - Pedalino: λ_max = 1/t with t = 2L/v = 2 × 0.983 m / 160 m s⁻¹. This is conservative: e^(−1) suppression would conflict with V = 0.10 ± 0.01 agreeing with theory.
   - The best (smallest D0_max) of the two is used. Both are reported.
3. **Margin** = log10(D0_max · D2_max / κ).

## PASS / FAIL rule (tolerance = 2 orders + log10 2 for the κ bracket = 2.30 dex)
- **FAIL (OS26 n = 0 excluded):** margin < −2.30 for both κ, in the primary Branch M with the best sourced inputs.
- **PASS (open):** margin > +2.30 for both κ.
- **Otherwise: "WITHIN TOLERANCE"** (a stated outcome). I will name the single measurement that decides it.
- Branch P is reported alongside it, and is FAIL by construction.
- I also report the regulator radius r* at which the margin would reach 0 (λ ∝ r⁻³). This is not tuning; it shows how strongly the verdict depends on A1.

## Frequency band
White noise only, so the minimum of the measured ASD is used. The 20 μHz point is weaker and not used. No band integration.

No tuning, no extra data sets beyond those listed.
