# PHY-149 prereg: D0-localisation heating lower edge for the Gaussian-smeared CQ model (2026-12-09)

Status: PREREGISTRATION, committed and pushed before any compute. This is Significant item 1 of the PHY-148 errata (errata-claude-review-phy147-2026-12-08.md) on the PHY-147 result (gaussian-ell-squeeze-results-2026-12-08.md). Approved by Dan ("Do it").

Disclosure: before writing this rule I did a back-of-envelope version of the heating estimate in my head (order 20–30 pm, same method as Claude's). The rule and method below are fixed regardless of it.

## Question (one)
With D0 at its trade-off minimum (D0 = κ/D2_max, D2_max from the LPF force-noise ceiling as in PHY-147), what is the smallest ℓ at which D0-induced momentum diffusion (heating) of the LISA Pathfinder test mass is still consistent with LPF's measured force noise? Claude's estimate: ℓ_min ≈ 18–27 pm.

## Sources (fetched this session, 2026-12-09; raw in /workspace/uft-work/runs/phy149/, list in sources.txt)
- **LPF noise:** PubMed 29481269 (PRL 120, 061101 abstract): "(1.74 ± 0.05) fm s⁻²/√Hz above 2 mHz". CITED.
- **LPF test mass:** arXiv 1606.03637 table (re-fetched, pdftotext): M = 1.928 kg, ρ = 19881 kg/m³, lattice constant a = 4.0 Å, side b = 46 mm; text "alloy is 73% Au and 27% Pt". CITED. ESA COSMOS inertial-sensor page (re-fetched): "46mm on a side … 73% gold and 27% platinum … mono-phasic alloy" (that page's mass of 1.96 kg and density is rounded; not used). Whether 73/27 is by mass or by atoms is NOT stated in either source: UNVERIFIED, so both readings are run (the difference should be < 1%).
- **NIST CODATA / atomic weights:** ħ = 1.054571817e-34 J s (exact); u = 1.66053906892e-27 kg; G = 6.67430e-11; Au 196.966569(5); Pt 195.084(9). CITED.
- **OSSW** arXiv 2203.01982 (re-fetched): Eq 42 (σ_F², time-averaged force variance); E15–E16: off-diagonal elements decay at rate λ = ∫∫d³x d³y D0(x,y)(m_L−m_R)(x)(m_L−m_R)(y). CITED.
- **Carried from PHY-145/147 (DERIVED, recomputed in the script, not hard-coded):** D2_max = 3 S_Δg M²/(8G² I_self(1−c)), I_self = 24πM²/(5R), R = equal-volume sphere radius (ASSUMED shape); D0_min = κ/D2_max.

## Formulas
Notation: smeared density ρ_ℓ = s_ℓ * ρ with s̃ = e^(−k²ℓ²/2), so the kernel enters with e^(−k²ℓ²) exactly as in PHY-147. κ ∈ {1/8 (OSSW), 1/4 (OS26 literal)}.

1. **Decoherence rate for a displacement δ (OSSW E16, δ kernel):** λ(δ) = D0 ∫d³k/(2π)³ |ρ̃(k)|² e^(−k²ℓ²) · 2[1 − sinc(kδ)]. For small δ this is λ = Γ0 δ² with Γ0 = (D0/3) H(ℓ), where **H(ℓ) = ∫d³k/(2π)³ k² |ρ̃(k)|² e^(−k²ℓ²)** (= ∫|∇ρ_ℓ|² in real space). DERIVED.
2. **Heating:** ρ_pos(X,X′) ∝ exp(−Γ0 t (X−X′)²) ⇒ d⟨p_x²⟩/dt = 2ħ²Γ0. A white force noise with one-sided PSD S_F gives d⟨p²⟩/dt = S_F/2, so **S_F,heat (per axis, per TM) = 4ħ² Γ0 c0 = (4/3) ħ² c0 D0 H(ℓ)**. c0 ∈ {0.5, 1, 2} brackets the Lindblad-convention factor (OSSW E14 carries a ½ that E15/E16 drop; ASSUMED bracket).
3. **LPF budget.** The differential acceleration is S_Δg = (2/M²)[ (4/3)G² D2 I_self (1−c) + S_F,heat ], since the heating of the two TMs is independent (δ-correlated D0, TMs far apart) and the D2 noise is partly correlated (c ∈ {0, 0.2}, as in PHY-147). Budget: S_Δg ≤ (1.74e-15)² (white noise, one-sided; the same ASSUMED conventions as PHY-147).
   - **Approach A (the specification, Claude's method; primary):** D2 = D2_max and D0 = κ/D2_max. Heating alone must fit within the full budget B = S_Δg M²/2: margin_A(ℓ) = log10[B / S_F,heat(ℓ)].
   - **Approach B (rigorous existence, reported alongside):** free D2 with D0 = κ/D2, so total noise = a D2 + h κ/D2 ≥ 2√(a h κ) (a = (4/3)G² I_self(1−c), S_F,heat = h D0); margin_B(ℓ) = log10[B / (2√(a h κ))] (in dex of noise power). Approach B is stricter than A by a factor 4 in hκ, hence by 4^{1/5} = 1.32 in ℓ_min.
4. **Mass structure of ρ̃ (the real TM; nuclei as point lumps with form factors).** Au/Pt random fcc alloy; N_s atoms of species s, nuclear mass m_s = A_s u (ASSUMED; electrons and the p-vs-u mass difference are negligible, ≲ 3e-4 in m²). Per-nucleus factor G_s(k) = F(k r_N)² [F(k R_n)² + 1/A_s] with homogeneous-sphere F (nucleon radius r_N = 1.0 fm ASSUMED, R_n = 1.2 A^{1/3} fm ASSUMED; neither enters the edge, since at ℓ ~ 10 pm the nucleus is already coherent and a point).
   - **Incoherent-lumps regime (ℓ ≲ 0.15 a):** H_inc(ℓ) = Σ_s N_s m_s² (1/2π²) ∫ k⁴ e^(−k²ℓ²) G_s(k) dk, so for r_N ≪ R_n ≪ ℓ: H ∝ N M_nuc²/ℓ⁵ (3√π/(16π²ℓ⁵) per N m²). Regimes: ℓ ≲ r_N: nucleon-structure plateau (∝ N A m_p², nucleon-incoherent; weak ℓ-dependence). r_N ≲ ℓ ≲ R_n: nucleus not yet coherent (nucleons add incoherently, ∝ N A m_p²/ℓ⁵). ℓ ≳ R_n: coherent nucleus, ∝ N m_s²/ℓ⁵.
   - **Lattice + continuum regime (ℓ ≳ 0.15 a):** static fcc lattice with mean mass: H_lat = ⟨m⟩²(N/v_a) Σ_{G≠0} G² e^(−G²ℓ²) G_s(G) / 3-free form (written for the k² moment, no 1/3, which is in Γ0) + Laue disorder term N c(1−c)(m_Au − m_Pt)² ∫d³k/(2π)³ k² e^(−k²ℓ²) + the finite-body (surface) term M² ∫d³k/(2π)³ k² F_sph(kR)² e^(−k²ℓ²). Here G = (2π/a)(h,k,l), all odd or all even, and v_a = 4-per-cell volume, a = (4 v_a)^{1/3}. The lattice sum reproduces the incoherent integral for ℓ ≲ a/4 (Poisson resummation, the correction ~ e^(−R_nn²/4ℓ²)), and falls as e^(−G₁²ℓ²) beyond it. The crossover and the continuity ratio at ℓ = 0.15 a will be reported.
   - Atomic density from ρ = 19881 kg/m³ and the mean atomic mass of each composition reading; the implied a is compared with the cited 4.0 Å as a consistency check (not as an input).
   - Debye–Waller / thermal diffuse scattering (not fetched; no phonon input): only a one-line remark. The edge scales as (factor)^{1/5}, so O(1) structure-factor changes move ℓ_min by < 1.5×.
5. **Scan:** ℓ = 1e-16 to 1e-3 m, 40 points per decade. ℓ_min is the last upward zero-crossing of the margin (the smallest ℓ above which all larger ℓ are allowed); the number of sign changes is reported. A ∓2.30 dex band (the PHY-145/147 tolerance) is reported as ℓ(margin = ±2.30) for information; the edge moves as 10^(2.3/5) = 2.9× across it.

## PASS / FAIL rule (stated before compute)
- **PASS (heating-based lower edge exists and is computed):** ℓ_min is returned (a finite value in the scan range) for **both κ = 1/8 and 1/4**, each at **c0 = 0.5, 1, 2**, in approach A (primary) and approach B, for the primary TM composition reading (mass fractions) at c = 0, with the other composition reading and c = 0.2 reported as brackets.
- **FAIL:** no ℓ_min exists in the scan (the margin is negative for all ℓ ≤ 1 mm, so the Gaussian CQ model with D0 at its trade-off minimum is excluded by LPF heating alone), or the margin is positive at all ℓ ≥ 1e-16 m (heating never binds). Either would contradict the structure of the PHY-148 estimate.
- **Window update:** the new LVK-independent lower edge is max(ℓ_min,heating, 0.2 pm decoherence edge from PHY-147). The window is [ℓ_min, 35–50 µm] if ℓ_min < 35 µm; I report both κ.
- **Confirm or refute Claude's 18–27 pm:**
  - CONFIRMED if, at c0 = 1 in approach A, ℓ_min for both κ = 1/8 and 1/4 lies within a factor of 3 of the interval 18–27 pm, i.e. in [6 pm, 81 pm].
  - REFUTED if either lies outside that interval (the direction stated).
  - If c0 or approach B moves the values out while the primary stays in, I report CONFIRMED (primary) with the bracket.
  - A result within the factor-3 band but outside [18, 27] pm is stated as such (a number, not "inconclusive").
- No tuning: κ, c0, c, the composition reading and the approaches are fixed above; no other parameters are varied.
