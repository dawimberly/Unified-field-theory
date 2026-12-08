# Does the classical-gravity (CQ) tradeoff conflict with mesoscopic measurements for ℓ > ℓ*? Pre-registration (PHY-134, 2026-12-08, PRELIMINARY)

**ONE QUESTION** Correctly scaled to the object, does Oppenheim's decoherence–diffusion tradeoff (D2·D0 ≥ 1, 2203.01982 Eq 23; scalar D·C ≥ 25/18, 2605.05375 Eq 102; PHY-130 conventions) already leave no allowed (D0, D2) for any smearing length ℓ > ℓ* = 10.6 nm?

**Status** Written and pushed BEFORE any comparison number is computed. Fetched this session (PDF → text, in `/workspace/uft-work/runs/phy134/`): Delić 2020 (arXiv 1911.04406), Magrini 2021 (2012.15188), Tebbenjohanns 2021 (2103.03853), Hofer 2023 (2211.06289), Vinante 2020 (1912.12252, fetched, no usable noise number: only damping time/Q, dropped), plus OS26 (2605.05375), 2203.01982, Pedalino 2026 (2507.21211) re-grepped from the earlier fetches. No torsion-balance/Cavendish force-noise paper was fetched this session, so none is used (UNVERIFIED, dropped).

**DISCLOSURE** Hand estimates before writing: (i) every mesoscopic heating ceiling on D2 is between 1e-36 (nanosphere) and 1e-55 (LISA Pathfinder), far above the LVK ceiling 1.3e-66; (ii) the D0-localisation heating floors from the same experiments are of order 1e-69 to 1e-70 at ℓ ~ 100 nm, below 1.3e-66. I therefore expect the run to FAIL (allowed window above ℓ*) and to show that the PHY-130 closure below ℓ* rests on the LVK ceiling and the Pedalino floor. The rules below were fixed with that expectation and are not adjusted to it.

## 1. Scaling derivation (step 1; DERIVED unless marked)
Model (PHY-130 conventions): uniform sphere mass M, radius R, density form factor f̃(k) = F(kR) = 3(sin x − x cos x)/x³; smearing kernel with Fourier transform e^{−k²ℓ²}; I(s) = ∫∫ρ K_ℓ ρ(·−s); decoherence at the saturated tradeoff (D·C = 25/18).

1. **Decoherence rate for separation s.** Γ(s) = κ(D) [I(0) − I(s)], κ(D) = K_P/(c³ D), K_P = (25/9)(4πG)². This is the PHY-130 floor D_floor = K_P τ [I(0)−I(s)]/c³ solved for rate (coherence over τ requires Γτ ≲ 1). I(0) − I(s) = M²(2π)⁻³ ∫d³k |F|² e^{−k²ℓ²}(1 − cos k·s).
   - R ≫ ℓ, s ≳ 2R: I(0)−I(s) → M²/V_p = (3/4π) M²/R³ (∝ ρ²R³). Γ ∝ M²/(R³ D).
   - R ≪ ℓ ≪ s: → M²/(8π^{3/2}ℓ³); Γ ∝ M²/(ℓ³ D), independent of R.
   - ℓ → 0 and s ≳ 2R: → M²/V_p (the PHY-130 particle-volume limit).
2. **Force-noise (diffusion) from D2.** OS26 Eq (72)–(80): ⟨∂iΦ ∂jΦ⟩ = (c³ D2/16π)(δij − r̂i r̂j)/r (D2 = D2,scalar). For a single body: per-axis two-sided acceleration PSD S_a⁽²⁾ = c³ D2 ⟨1/r⟩_ℓ/(24π), with ⟨1/r⟩_ℓ = (2/π)∫dk |F(kR)|² e^{−k²ℓ²}.
   - R ≫ ℓ: ⟨1/r⟩ = 6/(5R), S_a⁽²⁾ = c³D2/(20πR) (this reproduces OS26 Eq (78); one-sided S⁽¹⁾ = c³D2/(10πR), Eq (80)).
   - R ≪ ℓ: ⟨1/r⟩ = 1/(√π ℓ), S_a⁽²⁾ = c³D2/(24π^{3/2} ℓ).
   - Acceleration noise is independent of the mass at fixed R; force noise ∝ M². Heating (energy per axis): Ė₂ = (M/2) S_a⁽²⁾ ≡ A·D2, A = M c³⟨1/r⟩_ℓ/(48π).
   - Convention: the same smearing e^{−k²ℓ²} is applied in the diffusion kernel (primary, the weaker bound, i.e. conservative toward ALLOWED); the unsmeared 6/(5R) is a sensitivity.
3. **Localisation (D0) heating.** For s ≪ ℓ, R: Γ(s) = Λ s², Λ = κ M² J₂/2, J₂ = (1/6π²)∫dk k⁴ |F|² e^{−k²ℓ²}. A master equation ρ̇ = −Λ(x−x')²ρ gives d⟨p²⟩/dt = 2ħ²Λ, so Ė₀ = ħ²Λ/M = B/D2, B = ħ² (K_P/c³) M J₂/2.
   - R ≫ ℓ: J₂ = 3√π/(8π² R⁴ ℓ), so B ∝ M/(R⁴ℓ). R ≪ ℓ: J₂ = 1/(16π^{3/2}ℓ⁵), B ∝ M/ℓ⁵.
4. **Total heating at saturation:** Ė = A·D2 + B/D2 ≥ 2√(AB) for any D2: the tradeoff makes a heating floor that does not depend on D2. A measured heating Ė_meas gives, for each ℓ, the roots of A D² − Ė_meas D + B = 0: D_lo ≤ D2 ≤ D_hi, empty if Ė_meas² < 4AB (that single experiment alone then rules out CQ at that ℓ).
5. **PHY-133 micron number.** Γ_min(D) = K_P [I(0)−I(s)]/(c³ D). The PHY-133 value (1.3e12 s⁻¹ at R = 1 µm) is this formula at D = 1.3e-66, the LVK ceiling: correct as a conditional ("minimum decoherence rate if D2 ≤ 1.3e-66"), not a measured quantity. It scales as 1/D; with a mesoscopic-only ceiling (LPF 1.0e-55) it drops by 7.7e10 to ~17 s⁻¹. I will state "right / too high / too low" from the computed numbers after the gates.
6. **Check vs PHY-130 at 8 nm (gate G1):** the same dI code must give ℓ* = 10.64 nm ± 1% for the Pedalino cluster.

## 2. Data (CITED unless marked; fetched this session)
| Object | M, R | Datum | Kind |
|---|---|---|---|
| Pedalino 2026 (2507.21211) | 172 kDa, R = 4 nm, s = 133 nm | coherence over τ = 2L/v = 12.3 ms (L = 0.983 m, v = 160 m/s); floor D ≥ K_P τ [I(0)−I(s)]/c³ | floor (coherence) |
| Delić 2020 (1911.04406) | 143 ± 4 nm diameter silica (R = 71.5 nm); M = 2.8e-18 kg taken from Magrini for the same nominal diameter (ASSUMED) | total heating Γ_x/2π = 20.6 ± 2.3 kHz at Ω_x/2π = 305 kHz, so Ė = ħΩΓ (+1σ used) | heating (both bounds) |
| Magrini 2021 (2012.15188) | R = 71.5 nm, M = 2.8e-18 kg | Γ_tot = 2π·(19.7 ± 1.5) kHz at Ω_z/2π = 104 kHz | heating |
| Tebbenjohanns 2021 (2103.03853) | 100 nm diameter (R = 50 nm), m ≈ 1 fg ("∼1 fg") | Γ_tot/2π = (5.5 ± 0.3) kHz at Ω_z/2π = 77.6 kHz | heating |
| Hofer 2023 (2211.06289) | 100 µm Pb–Sn sphere, M = 5.6 µg, R = 50 µm | thermal force-noise limit 5e-19 N/√Hz (CITED, Q = 2.6e7, 212 Hz, 15 mK); measured "approximately 1 order of magnitude above thermal" so S_F⁽¹⁾ᐟ² = 5e-18 N/√Hz (ASSUMED reading of "1 order") | heating (force noise); Ė = S_F⁽¹⁾/(4M) |
| LISA Pathfinder (OS26 Eq 80–81) | M = 1.928 kg, cube side 46 mm, sphere-equivalent R = 28.5 mm | S⁽¹⁾_Δg = 3.0e-30 m² s⁻⁴ Hz⁻¹ (flat branch above 2 mHz), OS26 gives D2,scalar ≤ 1.0e-55 | heating, ceiling (gate G2) |
| LVK (OS26 summary table) | not mesoscopic | D2,scalar ≤ 1.3e-66 (B1, full positivity, ratio ≤ 4) | ceiling, global (variant G only) |

## 3. Rule (fixed)
For each ℓ: floors F(ℓ) = {Pedalino coherence floor; D_lo of each heating experiment}; ceilings C(ℓ) = {D_hi of each heating experiment; LPF 1.0e-55 re-derived; LVK 1.3e-66 in variant G}. **ALLOWED at ℓ iff max F ≤ min C (and no heating experiment is empty); RULED OUT otherwise.** Binding datum = the one setting max F or min C.
- **Variant G (primary, PHY-130-consistent: includes the LVK ceiling).** **PASS iff RULED OUT at every ℓ in (ℓ*, 1e-3] m** (grid: 1e-15…1e-3 m log, 49 points plus ℓ*; the ℓ > ℓ* points are those from 1.06e-8 m up). FAIL if any ℓ > ℓ* stays allowed; then report the allowed ℓ window.
- **Variant M (mesoscopic data only, no LVK).** Reported alongside; it answers the literal question "do mesoscopic measurements alone conflict".
- Sensitivities (reported, not decisive): unsmeared diffusion kernel (6/(5R)); floors × N^{2/3} (Grudka packing, CITED OP25; N = M/atomic mass with ASSUMED mean atomic masses Na 23 u, silica 20 u, Pb–Sn 190 u, Au–Pt 195 u); B2 ceiling 1.0e-55 replaces LVK; heating at −1σ.

## 4. Gates (before any verdict)
G1 ℓ* = 10.64 nm ± 1% (Pedalino). G2 the formula reproduces OS26 LPF ceiling 1.0e-55 within 10% from S = 3.0e-30, R = 28.5 mm. G3 J₂ (numeric/asymptotic) matches the small-s limit of the PHY-130 `dI` for a test configuration within 2%. G4 limits: ⟨1/r⟩ → 6/(5R) and 1/(√π ℓ); J₂ asymptotics above. A gate failure is reported and the affected datum dropped.

Labels: CITED, DERIVED, ASSUMED, UNVERIFIED (nothing FITTED). PRELIMINARY. No τ_c edits, no emails or outreach.
