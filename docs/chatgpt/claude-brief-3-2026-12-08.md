# Brief 3 for an independent critical review: the classical-gravity chain PHY-130 to PHY-137 (written 2026-12-08)

**To: Claude, acting as a skeptical independent referee.** This brief is self-contained. It covers the Oppenheim postquantum-classical (CQ) gravity chain done on 2026-12-08:
- PHY-130, v1 to v3: the decoherence–diffusion window;
- PHY-133: a quantum-vs-classical predictor for real entanglement setups;
- PHY-134: mesoscopic data;
- PHY-135: N-scaling for rigid bodies;
- PHY-136: a natural value for the smearing length ℓ;
- PHY-137: consistency with Eöt-Wash short-range data.

PHY-131 (anomaly survey) and PHY-132 (neutron lifetime) are summarised in one short paragraph at the end. Everything is **PRELIMINARY**, AI-assisted numerics. Nothing has been refereed, and nothing has gone into Dan's τ_c working paper.

**Labels used:**
- **DERIVED:** follows from the stated equations or a computation on them.
- **ASSUMED:** a modelling choice.
- **CITED:** taken from a source fetched in the same session.
- **FITTED:** from a fit.
- **UNVERIFIED:** plausible but not checked.

**Working rules:**
- Every run had a preregistration committed and pushed before any comparison number was computed.
- Only sources fetched that session supplied input values.
- No tuning.

---

## 0. The candidate theory as it stands, and what it predicts

**Candidate theory.** Oppenheim's CQ classical gravity, in the scalar channel with full positivity (OS26, arXiv:2605.05375). In it, the gravitational noise (diffusion D2 and decoherence D0) is smeared at a length ℓ. Under the smearing convention used from PHY-130 v3 onward, the kernel has Fourier transform e^{−k²ℓ²}.

**Drift must be smeared too (DERIVED from OSSW23 2203.01982 Eq 29–31, in PHY-136/137).** Positivity of the kernel matrix [[2D2, D1], [D1†, D0]] requires 2D2(k)D0(k) ≥ |D1(k)|² in Fourier space. So if D0 and D2 are smeared as e^{−k²ℓ²}, the Newtonian drift D1 must fall at least as fast. Otherwise D2 would have to grow as e^{+k²ℓ²}, which is UV-divergent diffusion. Short-range gravity is therefore modified: V(r) = −G m1 m2 erf(r/2ℓ)/r between point masses for the Gaussian kernel.

**Where ℓ sits.**
- The smearing length is not fixed by the CQ papers. Grudka et al. (2402.17844) say dimensional transmutation gives a length "at any scale, … determined by experiment".
- Natural-candidate run (PHY-136): the only parameter-free physical principle landing inside the window is the holographic UV/IR family (Cohen–Kaplan–Nelson, CKN).
  - The reduced-Planck-mass variants give **ℓ ≈ 21 µm and 23 µm**.
  - The primary CKN form gives 47 µm, a de Sitter variant 52 µm, and the dark-energy cutoff 88 µm.
- **Eöt-Wash** (PHY-137): 21 and 23 µm are allowed; 47, 52 and 88 µm are excluded.
- **Allowed window:** **10.6 nm < ℓ ≲ 43 µm** (Gaussian kernel). The top end is about 38 µm for the Lorentzian kernel and 45 µm for the top-hat kernel.

**Stated candidate:** CQ classical gravity, smeared at **ℓ ≈ 21–23 µm**, in the Gaussian kernel convention.

**Predictions of the candidate (ℓ = 21 µm; DERIVED unless noted):**
1. **Short-range gravity.** Gravity is weaker than Newton at r ≲ ℓ: V(r) = −G m1 m2 erf(r/2ℓ)/r for the Gaussian kernel. Between two platinum slabs of the Eöt-Wash geometry (54 µm and 99 µm thick), the force deficit as a fraction of the slab-Newtonian force is:
   - 4.6 % at s = 10 µm;
   - 2.5 % at 20 µm;
   - 1.2 % at 30 µm;
   - 0.56 % at 40 µm;
   - 0.20 % at 52 µm.
2. **Mesoscopic heating and noise.** The CQ tradeoff forces a minimum decoherence and heating. At ℓ = 21 µm, the binding floor on D2 is the LISA Pathfinder D0-heating floor, about 1e-72, against the LVK ceiling 1.3e-66: roughly 6 decades of margin.
3. **GME decoherence floor.** The minimum CQ decoherence rate, with D2 at the LVK scalar ceiling 1.3e-66, for ℓ = 21 µm:
   - Bose 2017 (1e-14 kg diamonds, Δx = 250 µm, τ = 2.5 s): 1.3e7 s⁻¹;
   - Schut–Mazumdar 2025 (Δx = 1 µm, τ = 1 s): 7.6e3 s⁻¹;
   - Pedalino 2026 (172 kDa, Δx = 133 nm, τ = 12.3 ms): 1.1e-13 s⁻¹.
4. **Kill test.** A 1e-14 kg superposition held for about 1 s over Δx ≳ 1 µm, as in the Schut–Mazumdar targets, would kill every candidate in the window by 2–7 orders if it stays coherent. On the force side, a measurement with about 0.5 % resolution at 20–30 µm separation would settle 21 µm.

---

## 1. Theory facts used (all CITED from papers fetched in the runs)

- **OSSW23 (2203.01982):**
  - Coupling H_I = ∫Φ m(x), Eq 35.
  - Decoherence λ = ½∫dxdy D0(x,y)⟨L†(y)L(x)⟩ with L = m̂ (Eq 43, App. E).
  - Trade-off Eq 23: D1 D0⁻¹ D1† ⪯ 2D2, reducing to D2·D0 ≥ 1.
  - For composite masses, OSSW23 uses D0 N^{1/3} M²/V.
- **OS26 (2605.05375):**
  - Dust term ((α−β)/8)(Δm)² (Eq 92–94).
  - C = coefficient of (Δm)² in units of (4πG)².
  - Eq 100–102: tensor D·C = 1/2; scalar D·C = f(x) ≥ 25/18.
  - Bounds table:
    - scalar full positivity: D2,scalar ≤ 1.3e-66 (from LVK Ω_GW ∝ f³, ratio ≤ 4);
    - scalar transverse positivity: ≤ 1.0e-55 (LISA Pathfinder);
    - tensor: ≤ 3.3e-67 (LVK);
    - coherence floor: D2 ≳ 1e-71 from Oppenheim–Panella (OP25, 2511.10738).
  - OS26 p. 14 notes that coincident-point δ(0) terms need smearing.
- **GMORS24 (2402.17844, p. 11):**
  - "decoherence rate goes as D0 N^{2/3} M²/V … V = N^{1/3}d × N^{1/3}d × r. In [OSSW23], D0 N^{1/3} M²/V was used … if the molecule is spherically packed, then N^{2/3} seems more reasonable."
- **OP25 (2511.10738):**
  - Footnote 1: τ = D2 c³ V/(2G² N^{2/3} M²), V = d³.
  - Eq 3.53: CQ gravitational-wave energy density ρ_GW = D c⁵ Λ³ Δt/(4πG). With Δt = 1/H0 and ρ_GW ≤ ρ_c, this gives ℓ > 10² m (heavily caveated by the authors).

**Derived normalisation (PHY-130 v2).** The coherence floor is D_scalar ≥ (25/9)(4πG)² M² τ/(c³ V).

Where the 2.1-order gap comes from:
- OP25's printed formula and quoted 1e-71 differ by a factor of 8π².
- Converting Grudka's G² unit system to OS26's (4πG)² system, with the tensor saturation, gives D_OS26 = 8π² D_G.
- The scalar trade-off 25/18 adds a further 25/9 over the tensor 1/2.

Also found:
- **Gerlich 2011 flight time.** It is ≥ 2.6 ms (0.21 m, v < 80 m/s), not the 0.1 s assumed by OSSW23/OP25.
- **Grudka's volume arithmetic.** The printed V = 1e-15 × 1e-7 × 1e-7 = 1e-37 m³ is actually 1e-29 m³.

---

## 2. PHY-130 v1–v3: is the CQ decoherence–diffusion window open?

**Question.** With the 2026 sodium-cluster interference result, is there still an open window between the coherence floor and the noise/GW ceilings on D2?

**Inputs (Pedalino 2026, 2507.21211; CITED):**
- M = 172 kDa; about 8 nm diameter (R = 4 nm); separation 133 nm (grating period).
- L = 0.983 m; v ≈ 160 m/s.
- τ = 2L/v = 12.3 ms (DERIVED).

**v1 result.** Primary B1 (scalar, full positivity) FAIL by about 0.5 orders. It was anchored to OP25's quoted 1e-71, which later turned out to use the wrong prefactor, so this verdict was superseded. B2, A2 and A3 PASS (open).

**v2 result (normalisation).** Derived floor, V = d³ = 2.35e-21 m³, no N factor: 3.1e-68, margin +1.62 dex, **OPEN**.

Sensitivities:
- with N^{2/3}: −0.96, CLOSED;
- V = particle volume 2.7e-25 m³: −2.32, CLOSED.

So the verdict depended on the volume convention.

**v3 result (geometry via the decoherence functional).**
- Functional: I(r) = ∫∫ρ(x) K_ℓ(x − y) ρ(y − r), with the kernel FT e^{−k²ℓ²}.
- Floor: D(ℓ) = (25/9)(4πG)² τ [I(0) − I(s)] / c³.
- The cluster is a uniform sphere (ASSUMED).
- Smearing range allowed by the theory: 1e-15 m (heating cut-off, LORW23 2307.02557) to 1 mm (gravity tested to mm).

| ℓ | Margin = log10(1.3e-66/floor) | B1 |
|---|---|---|
| 1 pm | −2.32 | CLOSED |
| 1 nm | −2.09 | CLOSED |
| 10 nm | −0.08 | CLOSED (marginal) |
| **ℓ\* = 10.64 nm** | **0** | **flip** |
| 31.6 nm | +1.41 | OPEN |
| 100 nm | +3.35 | OPEN |
| 1 mm | +23.3 | OPEN |

**Verdict.** B1 flips at ℓ\* = 10.6 nm: CLOSED below, OPEN above. **The sub-ℓ\* closure relies on the LVK-derived scalar ceiling 1.3e-66.**

Caveats:
- An alternative OSSW23 E16 functional with expectation densities gives CLOSED or OPEN depending on the unstated vertical wave-packet width σ_y (8 nm to 0.5 mm, UNVERIFIED).
- Prereg commits: 97a8ed6 (v1), 126aa64 (v2), 7f1b85c (v3). Results: bfefde7, b6bafba, 7a54a9e.

---

## 3. PHY-133: quantum-vs-classical predictor for real gravity-mediated entanglement (GME) setups

**Question.** Do the Bose 2017 / Schut–Mazumdar 2025 numbers allow a decisive test between quantum gravity (entanglement) and classical gravity (no entanglement, plus a CQ decoherence floor) at ℓ = 1 nm and 100 nm?

**Rule (prereg 1750fd1).** The test is decisive if:
- (a) the QG entanglement survives environmental decoherence (partial-transpose negativity); and
- (b) the CQ floor is at least 10 times the environmental rate.

It is decisive overall if at least one setup is decisive at both ℓ values.

**Results:**
- **Bose 2017** (1e-14 kg, Δx = 250 µm, d = 450 µm, τ = 2.5 s):
  - γ_env = 1/3.5 s⁻¹ (ASSUMED reading of the paper's "same order as the 3.5 s fall time").
  - The entanglement is lost (PPT λ_min = +0.068), so the setup is non-decisive.
  - With γ_env × 0.1, it becomes decisive under the literal rule.
- **Schut–Mazumdar 2025** operating points: 11–23 % below the entanglement threshold.
- **CQ floor for micron diamonds:** about 1e12 s⁻¹ at both ℓ. This holds for the B1 ceiling. With the B2 ceiling (1e-55) it is about 50 times the environment.
- **Verdict: FAIL** at the stated operating points.
- **Bose witness mismatch (gate G3).** Bose's quoted witness W ≈ 1.16 was not reproduced. The printed operators give W = 0.33 at the paper's own phases; the best CHSH-type witness over local phases gives 1.41.
- Result commit: cec509b.

---

## 4. PHY-134: do correctly scaled mesoscopic measurements already conflict with CQ gravity for ℓ > ℓ\*?

**Model (prereg 7cb16ec):**
- **Decoherence:** Γ = K_P[I(0) − I(s)]/(c³ D), K_P = (25/9)(4πG)².
- **Force noise:** per-axis two-sided S_a⁽²⁾ = c³ D2 ⟨1/r⟩_ℓ/(24π), with ⟨1/r⟩ = 6/(5R) for R ≫ ℓ and 1/(√π ℓ) for R ≪ ℓ.
- **Localisation heating from D0:** Ė₀ = B/D2, B = ħ²(K_P/c³) M J₂/2.
- **Total heating at the tradeoff:** Ė = A D2 + B/D2 ≥ 2√(AB). So every measured heating gives both a floor and a ceiling on D2.

**Data fetched:**

| Experiment | Object and datum | Label |
|---|---|---|
| Pedalino 2026 | coherence (floor) | CITED |
| Delić 2020 (1911.04406), Magrini 2021 (2012.15188), Tebbenjohanns 2021 (2103.03853) | nanosphere heating | CITED; Delić mass borrowed from Magrini, ASSUMED |
| Hofer 2023 (2211.06289) | 100 µm microsphere force noise, "1 order above thermal" | ASSUMED reading |
| LISA Pathfinder | acceleration noise | CITED via OS26 |
| LVK ceiling | 1.3e-66 | CITED via OS26 |

**Rule.** At each ℓ, ALLOWED if some D2 satisfies all floors and ceilings. PASS if the whole range ℓ > ℓ\* is ruled out; FAIL if any of it is allowed.

**Results:**

| ℓ | Binding floor | Value | Ceiling (LVK) | Margin |
|---|---|---|---|---|
| 17.8 nm | Pedalino | 2.9e-67 | 1.3e-66 | 0.66 dex |
| 0.56 µm | LPF D0-heating | | 1.3e-66 | 4.1 |
| 17.8 µm | LPF | | 1.3e-66 | 5.6 |
| 1 mm | LPF | 5.5e-74 | 1.3e-66 | 7.4 |

- **Variant G (with LVK):** all 20 grid points above ℓ\* allowed, so **FAIL**, window (10.6 nm, 1 mm].
- **Variant M (mesoscopic only, ceiling LPF 1.0e-55):** allowed at every ℓ, even down to 1e-15 m. Margins 11–18 dex.
- **PHY-133 micron number.** 1.3e12 s⁻¹ is reproduced, but only as a conditional on the LVK ceiling. With the mesoscopic-only ceiling it is about 17 s⁻¹. It is still about 50 times the environmental rate.
- **N^{2/3} sensitivity.** With it, all ℓ > ℓ\* are ruled out. A factor N^p with p ≥ about 0.30 is enough. This motivated PHY-135.
- Results commit: 40a9271.

---

## 5. PHY-135: does CQ's own master equation give an extra N^p for a rigid body of N point masses?

**Model (prereg a0c829e):**
- Coupling m̂(x) = Σ_i m_i δ_ℓ(x − x_i), kernel FT e^{−k²ℓ²}.
- Rigid bodies: structure factor S(k) = M²|F(kR)|² + Bragg peaks at |G| ≥ 2π/a + η N m², where η is the disorder fraction.
- p is defined at fixed constituent spacing a.

**Result:**

| Quantity | ℓ ≪ a | a ≪ ℓ ≪ R | ℓ ≫ R |
|---|---|---|---|
| Decoherence (Δx ≫ R, ℓ) | excess (a/ℓ)³/(8π^{3/2}), p = 0 | 1 + η a³/(8π^{3/2}ℓ³), p = 0 | 1 + η/N, p = 0 |
| D2 force noise | p = 0 | p = 0 | p = 0 |
| D0 heating J₂ | X = a³R/(8πℓ⁴) ∝ N^{1/3} | p = 0 unless R > 8πℓ⁴/(ηa³) (≈ 2 cm/η at 10.6 nm) | p = 0 |

- The atom spacing a ≈ 0.25–0.31 nm, so the tested range ℓ > 10.6 nm is a ≪ ℓ.
- Lattice check: cubic lattices and random gases of N = 257–7238 point masses agree with the formulas within 4.4 %.
- When the derived excess is applied to PHY-134, all 20 points above ℓ\* stay allowed, even with η = 1. The tightest margin is unchanged at 0.66 dex.

**Verdict: OPEN** (p = 0).

**Origin of N^{2/3}.** It is a wavepacket-volume heuristic in Grudka et al. p. 11 (volume N^{1/3}d × N^{1/3}d × r), not the master equation evaluated on a rigid body. It is not reproduced in any regime.

**Verdict: UNDETERMINED BY THEORY was not needed.** The published coupling fixes p = 0 once ℓ is set.

Results commit: 629b713.

---

## 6. PHY-136: does any zero-parameter principle fix ℓ inside (10.6 nm, 1 mm]?

**Rule (prereg 85fb593).**
- Candidates had to have their physical argument written down before computing.
- No exponent scanning.
- PASS if at least one lands inside. Anchors to measured quantities (H0, Ω_Λ, LVK ceiling) count as anchors, not free parameters.

**Constants (CITED, NIST CODATA and Planck 2018):**
- ℓ_P = 1.616255e-35 m; r_p = 0.84075 fm.
- H0 = 67.4 km/s/Mpc; Ω_m = 0.315 → Ω_Λ = 0.685.
- c/H0 = 1.3725e26 m; u_Λ = 5.25e-10 J/m³ (DERIVED).

| # | Principle | ℓ | Status |
|---|---|---|---|
| C1 | Planck length | 1.6e-35 m | out (below) |
| C2 | Nucleon Compton ħ/(m_p c) | 2.1e-16 m | out (below) |
| C3 | Proton radius | 8.4e-16 m | out (below) |
| C4 | Nucleon gravitational Bohr radius ħ²/(G m_p³) | 3.6e22 m | out (above) |
| C5 | Ng–van Dam foam (ℓ_P² c/H0)^{1/3} | 3.3e-15 m | out (below) |
| **C6** | **CKN L³Λ⁴ ≲ L M_P² (CKN Eq 2, hep-th/9803132), L = c/H0 → ℓ = √(ℓ_P c/H0)** | **47.1 µm** | in; excluded by Eöt-Wash in PHY-137 |
| C6 variants | de Sitter L / reduced M_P / both | 51.8 / **21.0** / **23.1 µm** | in; 21–23 allowed by Eöt-Wash |
| **C7** | **Dark-energy cutoff (ħc/u_Λ)^{1/4}** | **88.1 µm** | in; excluded in PHY-137 |
| C8 | CQ noise = quantum zero-point at cutoff: ℓ = ℓ_P/√(2π D_T), D_T ≤ 3.3e-67 | ≥ 1.1 cm | out (above) |
| C9 | CQ energy budget = dark energy (OP25 Eq 3.53) | ≳ 0.3 m | out (above) |
| C10 | Tradeoff edge | 10.6 nm | boundary by construction |
| C11 | GMORS24 dimensional transmutation | none | free parameter |

**Verdict: PASS by the letter of the rule, but tensioned.** Only the holographic family lands in the window.

- **The reduced-Planck conversion.** The "reduced M_P" variant multiplies ℓ by (8π)^{−1/4} = 0.447, taking 47.1 → 21.0 µm and 51.8 → 23.1 µm.
- **Positivity (DERIVED from OSSW23 Eq 29–31).** The Newtonian drift must be smeared at ℓ, so short-range gravity is modified.
- **Eöt-Wash (CITED 2002.11761).** 1/r² holds from 52 µm to 3 mm; gravitational-strength Yukawa forces are excluded for λ ≥ 38.6 µm.
- **PHY-136 rough one-point mapping** (erfc(52 µm/2ℓ) = e^{−52/38.6}): ℓ_max ≈ 33 µm (UNVERIFIED).

Results commit: 71ca1c7.

---

## 7. PHY-137: is smeared-Newton CQ gravity consistent with Eöt-Wash 2020?

**Data (Lee et al., PRL 124, 101101, arXiv:2002.11761; CITED):**
- Platinum test bodies: detector 54 µm thick, attractor 99 µm.
- Separations 52 µm–3.0 mm; 95 torque measurements; Yukawa scanned at 66 values of λ.
- "Any gravitational-strength Yukawa … λ < 38.6 µm."
- The ±α limits and torque values are in the Supplemental Material, which could not be fetched (403). **No residual fit was done.**

**Exclusion curve.** Digitised from the PDF's vector drawing commands (the edge of the "this work" polygon in Fig. 5). Gate: |α| = 1 at λ = 38.4 µm vs the quoted 38.6 µm.

**Model (prereg 7a417b1):**
- The anomaly is the force deficit between two infinite slabs. The geometric factor is common to every short-range anomaly (ASSUMED).
- Normalised: a(s) = [I(s) − I(s+t1) − I(s+t2) + I(s+t1+t2)]/(2π t1 t2).
- Yukawa: a_Y = α λ² e^{−s/λ}(1 − e^{−t1/λ})(1 − e^{−t2/λ})/(t1 t2).
- Kernels, all with the same ℓ through K̃ ≈ 1 − k²ℓ²:
  - Gaussian (primary);
  - Lorentzian (= α = −1 Yukawa);
  - top-hat.
- Sign: the −α limit is ASSUMED equal to the |α| limit.

**Mapping methods:**
- **M1 (effective Yukawa, FITTED):** match (λ_eff, α_eff) to the slab anomaly at s = 52 and 72 µm, then compare with α_lim(λ_eff).
- **M2 (pointwise dominance):** compare against every boundary Yukawa over s ∈ [52, 300] µm. It can come out EXCLUDED, ALLOWED, or no call.

**Rule.** Per candidate (Gaussian), M1 decides. If M2 gives the opposite call, the candidate is UNDECIDED.

**Results:**

| ℓ | Gaussian M1 (λ_eff; α_eff vs limit) | M2 | Lorentzian | Top-hat | Status |
|---|---|---|---|---|---|
| 21.04 µm | 9.9 µm; 21 vs 3300 | ALLOWED | ALLOWED (1 vs 15.5) | ALLOWED (M2) | **ALLOWED** |
| 23.12 µm | 11.4 µm; 14 vs 970 | ALLOWED | ALLOWED (1 vs 9.4) | ALLOWED | **ALLOWED** |
| 47.10 µm | 32.5 µm; 2.7 vs 1.9 | no call | EXCLUDED (1 vs 0.50) | EXCLUDED | **EXCLUDED** |
| 51.77 µm | 37.3 µm; 2.4 vs 1.1 | EXCLUDED | EXCLUDED | EXCLUDED | **EXCLUDED** |
| 88.08 µm | 81 µm; 1.4 vs 0.12 | EXCLUDED | EXCLUDED | EXCLUDED | **EXCLUDED** |

**ℓ_max** (1 µm grid):

| Kernel | M1 | M2 |
|---|---|---|
| Gaussian | 43 µm | allowed up to 44, excluded from 50 |
| Lorentzian | 38 µm | 38 |
| Top-hat | 45 µm | allowed up to 45, excluded from 69 |

**Verdict: SURVIVES.**

Next short-range test, for 21 µm (Gaussian). Predicted force deficit:
- 4.6 % at 10 µm;
- 2.5 % at 20 µm;
- 1.2 % at 30 µm;
- 0.56 % at 40 µm;
- 0.2 % at 52 µm.

Requirements:
- Gaussian: about 160 times better than Eöt-Wash 2020 at λ ≈ 10 µm.
- Lorentzian: |α| ≈ 1 at λ ≈ 21 µm.

Results commit: fd5a5ba.

---

## 8. Known weak points (please test these)

1. **LVK ceiling carries the sub-ℓ\* closure.**
   - Below 10.6 nm, CQ is closed only because of the LVK GW-background ceiling on the scalar channel, D2,scalar ≤ 1.3e-66 (OS26: from Ω_GW ∝ f³ and a scalar/tensor ratio ≤ 4).
   - Mesoscopic data alone (variant M in PHY-134) never close CQ at any ℓ.
   - Is it legitimate to apply the LVK bound, which is on stochastic GWs, to the scalar Newtonian-potential noise?
2. **B1 normalisation.** The derived floor is 8π²·(25/9) times the printed OP25 formula, apart from N^{2/3}. Is the mapping D0 = C(4πG)² correct? Is OS26's ½ factor and C definition used consistently?
3. **Micron extrapolation.** The PHY-130 functional (uniform sphere, saturated rate) is applied to micron-scale diamonds and to mm-scale LPF masses. Is the continuum sphere valid when R ≪ ℓ ≈ 21 µm?
4. **Kernel shape not fixed by CQ.** Gaussian is the primary choice. The Lorentzian kernel (exactly α = −1 Yukawa) gives ℓ_max = 38 µm vs 43 µm. Both surviving candidates are still inside. Is there a CQ-preferred kernel?
5. **Eöt-Wash: digitised curve, not torque data.** The limit curve comes from the vector graphics. The supplemental torque data were unavailable, so no χ² fit of the smearing model was done. Also, M1 uses two points (52 and 72 µm) and M2 brackets; neither reproduces the experiment's own fit with 17 nuisance parameters.
6. **Negative-α limit assumed equal to |α|.** The −α limits are in the supplement and were not seen.
7. **Bose witness mismatch.** PHY-133 could not reproduce W ≈ 1.16 from the printed operators (0.33 printed; 1.41 optimised).
8. **The holographic bound is not a CQ result.** CKN bounds the UV cutoff of a *quantum* effective field theory via black-hole entropy. Applying it as the CQ smearing scale is ASSUMED.
9. **Convention: reduced vs primary Planck mass in CKN.** See §9.

---

## 9. The convention question (Dan asks the review to decide)

**Background.** CKN's primary statement writes Bekenstein's bound with M_P (hep-th/9803132, Eq 1: L³Λ³ ≲ π L² M_P²), and Eq 2: L³Λ⁴ ≲ L M_P².

**What PHY-136 did.**
- Primary C6 = √(ℓ_P c/H0) = 47.1 µm, with ℓ_P² = ħG/c³ (non-reduced).
- The "reduced Planck mass" variant = 47.1 × (8π)^{−1/4} = 21.0 µm, and the de Sitter + reduced variant = 23.1 µm.
- **The prereg listed the variants before any number was computed**, alongside the de Sitter-radius variant. But the candidate ℓ ≈ 21 µm became the "stated candidate" only **after** Eöt-Wash excluded 47 µm (PHY-136) and PHY-137 confirmed that.

**Please rule:**
- Is using the reduced Planck mass (M_Pl = √(ħc/8πG)) instead of the Planck mass (√(ħc/G)) in the CKN bound a **legitimate physical convention**, for example because the black-hole entropy is S = A/(4 ℓ_P²) with ℓ_P² = ħG/c³ or with ħG/8π? Or is it **post-hoc tuning**, chosen because it survives Eöt-Wash?
- Does CKN's own paper, or the holographic-dark-energy literature, fix which one it is?
- If the answer is "post-hoc", what survives: is CQ then DEAD for all natural ℓ, or does ℓ remain a free parameter in (10.6 nm, ℓ_max ≈ 43 µm)?

---

## 10. PHY-131 and PHY-132 (short; not part of the classical-gravity chain)

**PHY-131, anomaly survey** (prereg 2f9e510, results 7fc4b33). It asked whether any live fm–nm anomaly is explained by one-parameter new physics. **No anomaly passes.**
- X17 fails because MEG II excludes the fixed ATOMKI rate (p = 0.062, marginal). A narrow electron-coupling window survives only if α(Rb) is used.
- The neutron-lifetime dark decay fails the neutron-star bound.
- The Cs-vs-Rb α conflict cannot be split by a boson.
- Others are RESOLVED or WEAKENED.

**PHY-132, neutron lifetime** (prereg b35d36d, results c132f79). It asked whether the beam-vs-bottle gap is confined to proton-counting beams. **NOT CONFINED by the literal pre-registered rule**, p(T_N) = 0.0036.
- But the clause that fires is bottle-internal scatter (SEREBROV 2018, +3.45σ), not J-PARC, which agrees with bottle at 0.26σ.
- Proton-counting vs the rest: 4.65σ.
- Dropping SEREBROV 2018 returns CONFINED (p = 0.163).

---

## 11. Questions

1. Is the chain from PHY-130 (ℓ\* = 10.6 nm) through PHY-137 (window 10.6 nm to about 43 µm, candidate 21 µm) internally consistent? Where are the errors, ranked by severity?
2. The positivity argument: does OSSW23's kernel-matrix positivity really force the Newtonian drift to be smeared at the same ℓ as the noise? Could D2 grow at large k without diverging physically?
3. The LVK → scalar ceiling: does it legitimately close ℓ < ℓ\*?
4. The convention question of §9.
5. Is the Eöt-Wash mapping (slab model, digitised |α| curve) good enough to exclude 47 µm while allowing 21 µm?
6. What is the single most informative next calculation or measurement?

Please answer with:
- errors found, ranked;
- which literature claims you can confirm from sources you can access, and which you are recalling;
- a verdict on each run (PHY-130 v1/v2/v3, 133, 134, 135, 136, 137);
- a verdict on the convention question;
- the single best next step.
