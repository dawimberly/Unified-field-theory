# PHY-136 pre-registration: does a zero-parameter principle fix the CQ smearing length ℓ inside (10.6 nm, 1 mm]? (2026-12-08, PRELIMINARY)

Written and pushed before any candidate ℓ is computed by script.

## Status quo (PHY-130/134/135)
Oppenheim CQ classical gravity with mass density smeared at ℓ is allowed only for ℓ in (10.6 nm, 1 mm] (upper end ASSUMED from "gravity tested to mm"). The tightest constraint is 17.8 nm (Pedalino vs LVK, 0.66 dex). There is no N^p enhancement.

## Sources fetched this session (raw in /workspace/uft-work/runs/phy136/)
- CQ: 2203.01982 (OSSW23), 2605.05375 (OS26), 2402.17844 (GMORS24), 2511.10738 (OP25), 2307.02557 (LORW23).
- Holography: Cohen–Kaplan–Nelson hep-th/9803132 (CKN). Ng gr-qc/0305019 (spacetime foam).
- Cosmology: Planck 2018, 1807.06209 abstract (H0 = 67.4 ± 0.5 km/s/Mpc, Ω_m = 0.315 ± 0.007; flat, so Ω_Λ = 0.685, DERIVED).
- Constants: NIST CODATA pages (ħ, G, c, m_p, ℓ_P = 1.616255e-35 m, r_p = 0.84075 fm).
- Gravity tests: Lee et al. 2002.11761 (Eöt-Wash: 1/r² tested at 52 µm–3 mm; gravitational-strength Yukawa excluded for λ ≥ 38.6 µm).
- Setups: Bose 2017 1707.06050 (m = 1e-14 kg, Δx = 250 µm, τ = 2.5 s); Schut–Mazumdar 2025 2502.12474 (m = 1e-14 kg, Δx ≈ 1 µm, γ ~ 1e-3 Hz, τ = 1 s, d_min = 35 µm); Pedalino 2507.21211 (172 kDa, R = 4 nm, Δx = 133 nm, τ = 12.3 ms). All copied from the PHY-133 fetches made earlier today.

## What the CQ literature says about ℓ (CITED)
- GMORS24 p. 11–12: 1/Δ2 runs to zero in the UV, so "one expects to generate another length scale by dimensional transmutation … This can happen at any scale, and would be determined by experiment". It also notes a cut-off "in some models can be as large as the proton radius".
- OP25 §3 (Eq 3.53): the CQ gravitational-wave energy density is ρ_GW = D c⁵ Λ³ Δt/(4πG), with Λ = 1/ℓ. Requiring ρ_GW(Δt = 1/H0) ≤ ρ_c gives "ℓ > 10² m" for D ~ 1e-71 (heavily caveated: linear model, no Hubble friction, no running, D_tensor ≈ D2).
- OP25 discussion: "the Planck length is not necessarily the relevant length scale … set by the coupling constants G²/D2".
- OSSW23 App. D: making D2(x,x) finite "may require … a physical cut-off".

## Candidates, each with its physical argument (fixed now, numbers not yet computed)
Numerology guard: no exponent scanning. Every factor is the one the argument dictates. The primary form is listed first; O(1) variants are reported only as a range.

| # | Principle | Argument | Formula |
|---|---|---|---|
| C1 | Planck length | quantum-gravity scale where any classical description fails | ℓ = ℓ_P |
| C2 | Nucleon Compton wavelength | a nucleon's mass density cannot be localised below ħ/(m_p c) without pair creation, so the mass density operator is meaningful only above it | ℓ = ħ/(m_p c) |
| C3 | Proton size (Penrose/DP "actual mass distribution"; GMORS24's "as large as the proton radius") | the smallest physical extent of the mass distribution | ℓ = r_p (CODATA charge radius) |
| C4 | Gravitational Bohr radius of the nucleon | length at which a nucleon's own gravity would bind/localise its wavefunction (Schrödinger–Newton self-localisation) | ℓ = ħ²/(G m_p³) |
| C5 | Ng–van Dam holographic foam | minimum distance uncertainty from clock plus black-hole limits, δl ≳ (ℓ_P² l)^{1/3}; the largest physically meaningful l is the Hubble radius | ℓ = (ℓ_P² c/H0)^{1/3} |
| C6 | CKN UV/IR holographic bound | an EFT of matter plus gravity in a box of size L must exclude states inside their own Schwarzschild radius: L³Λ⁴ ≲ L M_P² (CKN Eq 2). With L = horizon this gives the UV cutoff; the smearing is the UV cutoff of the matter–gravity coupling | ℓ = (ℓ_P c/H0)^{1/2}; variants L = de Sitter radius c/(H0√Ω_Λ), reduced Planck mass |
| C7 | Dark-energy cutoff | the UV cutoff whose vacuum energy density (CKN convention ħcΛ⁴, Λ = 1/ℓ) equals the measured dark energy density u_Λ = Ω_Λ·3H0²c²/(8πG) | ℓ = (ħc/u_Λ)^{1/4} |
| C8 | CQ noise = quantum zero-point at the cutoff | the classical theory takes over where the CQ energy injected in one light-crossing time ℓ/c (OP25 Eq 3.53: ρ̇ = Dc⁵/(4πGℓ³)) equals the zero-point energy density of the two gravitational polarisations up to k = 1/ℓ (ħc/(8π²ℓ⁴)) | ℓ = ℓ_P/√(2πD_T); D_T ≤ 3.3e-67 (LVK tensor, OS26 Eq 91), so this is a lower bound on ℓ |
| C9 | CQ energy budget = dark energy (OP25 saturated) | CQ gravitational-wave energy accumulated over 1/H0 equals the measured u_Λ; D_T is not free but bounded below by the coherence and heating floors (D_T ≥ D2,floor(ℓ)/4, OS26 full-positivity ratio ≤ 4) | solve D_T c⁵/(4πGℓ³H0) = u_Λ with D_T ∈ [floor(ℓ)/4, 3.3e-67] |
| C10 | Tradeoff edge | minimal CQ theory: saturated tradeoff with D2 = LVK ceiling, just matching measured coherence | ℓ = ℓ* (10.6 nm) by construction: an excluded endpoint, not a prediction |
| C11 | GMORS24 dimensional transmutation | running of 1/Δ2 | no value: GMORS24 say it "can happen at any scale … determined by experiment", so it has a free parameter and does not qualify |

## Consistency check applied to any in-window candidate (fixed now)
- **Drift smearing.** OSSW23's trade-off is positivity of the matrix kernel [[2D2, D1],[D1†, D0]] (Eq 29–31, CITED). In Fourier space: D2(k)·D0(k) ≥ |D1(k)|²/2. If D0 is smeared (e^{−k²ℓ²}) but the Newtonian drift D1 is left local, D2(k) must grow as e^{+k²ℓ²} (UV-divergent diffusion). So a consistent smearing at ℓ also smears the Newtonian coupling (DERIVED, to be stated as a modelling consequence).
- **Smeared Newtonian potential.** It is ∝ erf(r/2ℓ)/r. I compare it with Eöt-Wash (λ ≥ 38.6 µm excluded at gravitational strength) through the rough mapping erfc(r/2ℓ) = e^{−r/λ} at r = 52 µm (UNVERIFIED approximation). Output: ℓ_ISL,max. Report the candidate as "excluded/tensioned" if it is above ℓ_ISL,max.
- **Existing data.** PHY-134 floors and ceilings at the candidate ℓ.

## Rule (Dan's, fixed now)
- **PASS:** at least one principled candidate (C1–C9) gives ℓ in (10.6 nm, 1 mm] with no free parameters. Anchors to measured quantities (H0, Ω_Λ, LVK ceiling) count as anchors, not free parameters.
- **FAIL:** none lands in the window. Report where each lands.
- For each passing candidate, report:
  - the CQ decoherence floor Γ_min = K_P[I(0)−I(Δx)]/(c³ D2,max) with D2,max = 1.3e-66 (LVK scalar), for Bose 2017, Schut–Mazumdar 2025 (Δx = 1 µm) and Pedalino;
  - whether the candidate is already excluded or tensioned (PHY-134 data, Eöt-Wash, C9 energy budget);
  - what a next-generation Pedalino-type run must show: the (M, Δx, τ) at which Γ_min τ = 1, so that coherence there kills the candidate and an excess with the predicted scaling confirms it.
- The variant range (C6 variants) is reported. A candidate counts as passing only if its primary form is inside the window.

## Disclosure
While reading I estimated by hand (nothing run) that C6/C7 come out at tens of µm, C1–C5 far outside, and C8 near a centimetre. This prereg fixes the arguments and formulas before the script computes them. Labels: DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED. PRELIMINARY.
