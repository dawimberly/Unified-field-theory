# Quantum vs classical gravity predictor for real gravity-mediated-entanglement setups: pre-registration (PHY-133, 2026-12-08, PRELIMINARY)

**ONE QUESTION** For real proposed or published gravity-mediated-entanglement (GME) setups, what do quantum gravity and Oppenheim-type postquantum classical gravity (CQ) each predict, and does any planned setup separate them decisively on both sides of the PHY-130 flip length ℓ* = 10.6 nm?

**Status** Written and pushed BEFORE any number in this note is computed. Raw fetches: `/workspace/uft-work/runs/phy133/`. Sources fetched 2026-12-08 (arXiv PDFs → text): 1707.06050, 1707.06036, 2502.12474, 2610.04471 (context only), 2507.21211, 2605.05375, 2203.01982 (the last three re-copied from the PHY-130 fetches made earlier today and re-grepped for the numbers below).

**DISCLOSURE (what I have already seen/estimated)** (i) A back-of-envelope with the PHY-130 floor formula says a micron-size 1e-14 kg diamond superposed over ≥ 1 µm has Γ_CQ,min of order 1e12 s⁻¹ for ℓ ≲ R (1 µm), so I expect (b) to be easy for Bose-type masses at ℓ_lo and probably at ℓ_hi too, because the PHY-130 floor ∝ M²/V_eff and V_eff is capped by the particle volume when ℓ < R. (ii) Bose 2017 phases −0.2 and 0.7 (cited) imply a mass of about 1.3e-14 kg, not 1e-14. (iii) For Schut–Mazumdar 2025 at Δx = 1 µm the exact entangling phase is of order 1e-3 rad, below the suggested 0.01 rad, so (a) there rests on the paper's own stated criterion. The rules below were fixed with this knowledge and are not changed by it.

## 1. Setups and inputs (fetched; labels CITED unless stated)

### S1 Bose et al. 2017 (arXiv 1707.06050, PRL 119, 240401)
m ≈ 1e-14 kg per mass; micro-diamond radius R ≈ 1 µm; Stern–Gerlach splitting Δx ≈ 250 µm; centre separation d ≈ 450 µm; closest approach d − Δx ≈ 200 µm; hold time τ = 2.5 s (fall time τ + 2τ_acc ≈ 3.5 s); P = 1e-15 Pa, T = 0.15 K internal; collisional decoherence time for Δx = 250 µm "the same order of magnitude" as the 3.5 s fall time; thermal decoherence "negligible"; quoted phases Δφ_LR ≈ −0.2, Δφ_RL ≈ 0.7; witness W = |⟨σx⊗σz⟩ − ⟨σy⊗σz⟩|, entangled if W > 1, quoted W ≈ 1.16 from the phase alone.
Geometry (ASSUMED reading of Bose Eq 4 and the text): LL and RR at d, RL at d − Δx, LR at d + Δx. Reference phase φ(r) = G m² τ /(ħ r).
Environmental decoherence rate (ASSUMED reading): γ_env = 1/(3.5 s) = 0.29 s⁻¹; sensitivity: 0.1 × that (better vacuum).
Density: R = 1 µm with M = 1e-14 kg, implied ρ = 2.4e3 kg/m³ (ASSUMED uniform sphere; mismatch with bulk diamond noted, not corrected; the CQ floor in the regime ℓ < R scales as Mρ so a factor 1.5 changes nothing decisive).

### S2 Schut & Mazumdar 2025 (arXiv 2502.12474), electromagnetically screened QGEM
Parallel setup, m = 1e-14 kg, d_min = 35 µm (parallel: d = d_min), τ = 1 s (Fig. 2), PPT witness. Their stated requirement: Δx ≈ 1 µm at γ ≈ 1e-3 Hz (optimistic, primary operating point A); Δx ≈ 3 µm at 1e-2 Hz (B); Δx ≈ 11 µm at 1e-1 Hz (C). Phases (CITED Eq 3): ω₁ = ω₂ = (Gm²/ħ)[1/√(d_min² + Δx²) − 1/d_min] (negative; total phase τ(ω₁+ω₂)). Decoherence map CITED: ρ_{ij,i'j'} → e^{−γτ(2−δ_ii'−δ_jj')} ρ_{ij,i'j'}; witness: most negative eigenvalue of the partial transpose (their Eq 4–6). Radius not stated: R = 1 µm ASSUMED (same diamond as S1).
A: the setup's own stated criterion = ⟨W⟩ < 0 at (Δx, γ) with the above map.

### S3 Pedalino et al. 2026 (arXiv 2507.21211, Nature 649, 866)
Not a GME proposal; a real interferometer, used as the CQ-side comparator and as an honest "no QG signal" case. M = 172 kDa, sphere diameter ≈ 8 nm, grating period d = 133 nm, L = 0.983 m, v ≈ 160 m/s, so τ_run = 2L/v = 12.3 ms (DERIVED). A hypothetical identical partner is needed for any entanglement phase: partner distance = 8 nm (cluster diameter, the closest physically allowed; ASSUMED, most favourable), Δx = 133 nm, parallel geometry, γ_env ≤ 1/τ_run (the fringes are seen, so coherence ≥ τ_run: bounded, not measured).

Not parameterised, context only: 2610.04471 (Maleki 2026, geometry optimisation, no setup numbers extracted), 2609.10697, 2611.07153, 2411.02287 (Diósi–Penrose "classical" model reported to produce entanglement; a different classical model, not Oppenheim CQ), 1707.06036 (Marletto–Vedral: entanglement as witness of non-classical mediator; quotes 1e-12 kg oscillators for another scheme, not used).

## 2. Predictions (fixed forms)

**Quantum gravity (BMV-type, CITED 1707.06050, 1707.06036).** Final state phases φ_ab = G m² τ/(ħ r_ab) for each branch pair. Entangling phase Φ ≡ |φ_LL + φ_RR − φ_LR − φ_RL| (DERIVED, exact; for small Δx this → 2·... G m² τ Δx²/(ħ d³) up to a geometry factor, which I check numerically). Density matrix with the CITED decoherence map at γ_env. Outputs: Φ, Bose witness W (S1), PPT witness λ_min (S1, S2, S3). **Detectable-in-principle without decoherence for any Φ > 0.**

**Classical gravity (CQ; CITED trade-off and LOCC statement).** (1) No entanglement: the CQ channel is LOCC (CITED: 2502.12474 intro; 2203.01982 text on the "onset of entanglement" implying non-classical gravity). Predicted witness: W ≤ 1 (Bose), λ_min ≥ 0 (PPT). (2) Decoherence floor (DERIVED, PHY-130 v3 functional, kept unchanged): the D2·D0 ≥ 1 (2203.01982 Eq 23) and scalar D·C ≥ 25/18 (2605.05375 Eq 102) trade-off with the D2 ceiling gives the largest coherence time any superposition can have,
  t_max(ℓ) = CEIL · c³ / [(25/9)(4πG)² (I(0) − I(s))],
  with I(r) = ∫∫ ρ(x) K_ℓ(x−y) ρ(y−r) d³x d³y, uniform sphere of mass M, radius R, Gaussian kernel with Fourier transform e^{−k²ℓ²}, separation s = Δx (the v3 `dI` function), CEIL = 1.3e-66 (B1, LVK ceiling, CITED OS26 p. 23, primary). Γ_CQ,min(ℓ) = 1/t_max(ℓ). This is the v3 floor re-expressed as a rate: D_floor = (25/9)(4πG)² τ [I(0)−I(s)]/c³ ≤ CEIL. Sensitivity: B2 (transverse positivity, CEIL = 1.0e-55 CITED) lowers Γ_CQ,min by 7.7e10.
Range: ℓ ∈ [1e-15, 1e-3] m (PHY-130); ℓ → 0 uses the analytic delta-kernel limit I(0) − I(s) = (M²/V_p)(1 − V_overlap(s)/V_p).

## 3. Pass/fail rule (fixed)

For setup X and smearing length ℓ:
- **(a) QG signal detectable against standard environment**: [Φ ≥ 0.01 rad OR the setup's own stated detection criterion is met (S1: W > 1; S2: PPT ⟨W⟩ < 0; S3: none)] AND the decohered state at γ_env is entangled (λ_min < 0 after the CITED decoherence map). The ratio of the signal to its decoherence limit is reported (signal = −λ_min).
- **(b) CQ floor distinguishable**: Γ_CQ,min(ℓ) ≥ 10 × Γ_env (at least one order of magnitude above the environmental decoherence the setup already tolerates). Also reported: whether Γ_CQ,min · τ_run ≥ 1 (CQ would destroy the superposition outright).
- **DECISIVE at ℓ** = (a) AND (b). **NON-DECISIVE** otherwise.
- ℓ test points fixed now: **ℓ_lo = 1 nm** (below ℓ*) and **ℓ_hi = 100 nm** (above ℓ*), plus a full log scan 1e-15 to 1e-3 m for the interval over which (b) holds.
- **Overall PASS** iff at least one real setup (S1, S2, S3; S3 can only qualify if (a) holds) is DECISIVE at both ℓ_lo and ℓ_hi. Otherwise FAIL, reported with the missing condition.
- Caveat fixed in advance: for ℓ_lo < ℓ*, PHY-130 already closes B1 with Pedalino (CQ coherence time 12.3 ms is exceeded at that ℓ); a new setup being decisive there is therefore partly redundant, and I will say so.

## 4. Minimum decisive parameters (coarse, one axis at a time, others at the setup's values)
For S1 and S2: the smallest mass m (with R ∝ m^{1/3} at the setup's density), smallest hold time τ, and smallest separation Δx for which (a) holds at the setup's γ_env; and the smallest m for which (b) holds at ℓ_lo and ℓ_hi. Also report the combined minimum when both are met. Grid: log-spaced factors 1e-3…1e3 (coarse), then bisection on the boundary.

## 5. Gates (must pass before any verdict)
- **G1** The same code reproduces PHY-130 v3 ℓ* = 10.64 nm ± 1% for the Pedalino config (floor = CEIL at ℓ*, i.e. t_max(ℓ*) = 12.3 ms).
- **G2** ℓ → 0 numeric limit matches the analytic delta-kernel overlap expression within 2% for S1 and S2.
- **G3** S1: exact φ(r) ratio (Δφ_RL/Δφ_LR = −3.5 from the cited geometry) matches the paper's 0.7/−0.2; report the mass implied by 0.7 and the W obtained with the paper's own phases (cited 1.16).
- **G4** Dimensional check [G² M² t/(c³ V)] = 1 and the small-Δx limit of Φ against G m² τ Δx²/(ħ d³).

Labels used: CITED, DERIVED, ASSUMED, UNVERIFIED (nothing is FITTED). PRELIMINARY. No τ_c edits. No emails or outreach.
