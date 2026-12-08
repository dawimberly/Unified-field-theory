# PHY-130 pre-registration: is there still an open decoherence–diffusion window for postquantum classical gravity?

Date: 2026-12-08 (America/Chicago). Status: PRE-REGISTRATION, written before the final numbers are combined. Type: data and literature analysis, no simulation.

## Question

Given the newest published bounds fetched this session, does the decoherence–diffusion trade-off of Oppenheim's postquantum classical gravity (CQ) still leave a nonzero allowed range of the diffusion coefficient D2?

## Disclosure

While extracting sources I saw the order-of-magnitude bounds the papers quote (listed below) and did rough mental scalings of the new interferometry input. The convention choices below are fixed by the sources, not by those scalings. Every version is reported whatever it gives.

## Sources fetched this session (arXiv PDFs or HTML, raw copies in /workspace/uft-work/runs/phy130/)

| Tag | Paper | Used for |
|---|---|---|
| OSSW23 | Oppenheim, Sparaciari, Šoda, Weller-Davies, Nat. Commun. 14, 7910 (2023), arXiv:2203.01982 | Trade-off, Eqs (20), (23); Newtonian squeezes, Eqs (44), (46), (47); Cavendish and fullerene inputs |
| O23 | Oppenheim, PRX 13, 041040 (2023), arXiv:1811.03116 | Theory background only |
| J24 | Janse et al., Phys. Rev. Research 6, 033076 (2024), arXiv:2403.08912 | Upper bounds via FOM_D2 = σa² N ΔT (their Eq 3, Table I) |
| OP25 | Oppenheim and Panella, arXiv:2511.10738 (2025) | Decoherence floor formula τ = D2 c³ V / (2 G² N^{2/3} M²) (footnote 1, p. 22) and D2 ≳ 1e-71 |
| OS26 | Oppenheim and Sajjad, arXiv:2605.05375 (2026) | Relativistic scalar and tensor channels; LISA Pathfinder and LVK ceilings; summary table, p. 23 |
| P26 | Pedalino et al., Nature 649, 866 (2026), arXiv:2507.21211 | Newest largest-mass interference: 172 kDa Na clusters, ~8 nm, grating period d = 133 nm, L = 0.983 m, v ≈ 160 m/s |
| Critiques, context | Fabiano, Fujita, Matsumura and Carney, arXiv:2603.26075; Hirotani and Matsumura, arXiv:2603.29230; Penington's LHC-based argument as reported in OP25 | Model dependence and caveats |

## Trade-off (CITED)

- OSSW23 Eq (23): D1 D0⁻¹ D1† ⪯ 2 D2. In the normalisation used there, this reduces to D2 D0 ≥ 1.
- Observational form, Eq (20): 2⟨D2⟩⟨D0⟩ ⪰ ⟨D1⟩⟨D1⟩†.
- OS26 saturation, written in its own units: D·C = 1/2 for the tensor channel and D·C ≥ 25/18 for the scalar channel (Eqs 100–102).
- Applied to an experiment: a measured coherence time gives an upper bound on decoherence, and through the trade-off a lower bound (floor) on D2. Force or acceleration noise gives an upper bound (ceiling) on D2.

## Versions tested (each is reported separately)

**A. Newtonian-limit kernels (OSSW23, Section V, with dimensionful D2):**
- A1, ultra-local continuous: Eq (44), σa² N r_N⁴ T / (V_b G²) ≥ D2 ≥ M² / (V λ).
- A2, ultra-local discrete: Eq (46), σa² N r_N⁴ T / (m_N G²) ≥ (l_P³/m_P) D2 ≥ M / λ.
- A3, non-local continuous with a Diósi–Penrose kernel: Eq (47), σa² N r_N³ T / G² ≥ l_P² D2 ≥ M² / (R λ).

**B. Relativistic SVT formulation (OS26, dimensionless D2):**
- B1, scalar channel under full positivity: ceiling 1.3e-66 (LVK bound with ratio ≤ 4).
- B2, scalar channel under transverse positivity only: ceiling 1.0e-55 (LISA Pathfinder, Eq 67).
- B3, tensor channel: ceiling 3.3e-67 (LVK uniform prior) or 1.0e-67 (log-uniform). OS26 says matter-wave interferometry tests the scalar floor, not the tensor one, so B3 is reported only for comparison.

**Primary version: B1.** It is the newest and most complete formulation, and full positivity is the authors' own requirement for all ten components. A, B2 and B3 are secondary.

## Ceilings (upper bounds on D2)

**Version A.** All three ceilings are linear in FOM_D2 = σa² N ΔT, holding r_N and m_N fixed as J24 does. Each OSSW23 ceiling is therefore scaled by FOM / 1e14, where 1e14 m² s⁻³ is OSSW23's Cavendish value (J24).
- Primary set, direct on-Earth measurements (J24's conservative choice): Gisler '22, FOM = 2.98e-1.
- Secondary set, differential measurements whose validity J24 questions: Asenbaum '17 atom interferometer, FOM = 2.41e-11; LISA Pathfinder (Armano '18), FOM = 1.78e-5.
- OSSW23 base ceilings at FOM = 1e14:
  - A1: D2 ≤ 1e-41 kg² s m⁻³
  - A2: (l_P³/m_P) D2 ≤ 1e-1 kg s
  - A3: l_P² D2 ≤ 1e-9 kg² s m⁻¹

**Version B.** The ceilings are the OS26 table values, CITED.

## Floors (lower bounds on D2) from matter-wave coherence

**Qualifying rule, fixed now:** the superposition must be of a mass distribution over two distinct regions, with Δx larger than the particle size, as the OSSW23 and OP25 formulas assume. This excludes:
- the 16 µg mechanical cat (Δx ~ 1e-18 m, much smaller than the object);
- spin-qubit coherence;
- Fein 2019, because only partial inputs are available through J24, so it is dropped.

**Inputs:**
- OSSW23 fullerene reproduction (CITED): M = 1e-24 kg, τ = 0.1 s, size s = 1e-9 m, Δx = 1e-7 m, V = s² Δx, R = V^{1/3}.
- OP25 version (CITED): M = 1.15e-24 kg, N = 430, τ = 0.1 s, d = 2.7e-7 m, V = d³.
- P26 (newest):
  - M = 172 kDa = 2.856e-22 kg (CITED mean mass; conversion DERIVED)
  - N = 172000 / 22.99 ≈ 7.48e3 Na atoms (DERIVED; P26 says "> 7000")
  - s = 8e-9 m (CITED)
  - Δx = d = 133 nm (CITED grating period; P26 delocalisation scale)
  - τ = 2L/v = 2 × 0.983 m / 160 m s⁻¹ = 12.3 ms (DERIVED; time between G1 and G3)

**Floor formulas:**
- A1: M² τ / V
- A2: M τ
- A3: M² τ / R
- B: D2 ≥ 2 G² N^{2/3} M² τ / (c³ V), from OP25.

**Normalisation for version B (primary rule):** the floor is anchored to OP25's published value (D2 ≳ 1e-71 for their inputs). It is scaled by the ratio of the formula evaluated on P26 inputs to the formula evaluated on OP25 inputs. The ratio does not depend on the overall constant, which matters if the printed formula and the quoted number differ by a convention factor. The absolute value of the printed formula is reported as the secondary normalisation. If the two normalisations give different verdicts, both are named.

## Allowed region, PASS/FAIL rule and margin

- For each version, compare floor and ceiling in the same units, at the same mass scale, and in the theory's own convention.
- **PASS (window open):** ceiling > floor. Margin m = log10(ceiling / floor) orders of magnitude still open.
- **FAIL (window closed):** ceiling ≤ floor. Margin m < 0 gives the orders by which the window is overclosed.
- The headline verdict is the primary version B1 with primary normalisation and P26 floor. Every other version is listed with its own PASS or FAIL, so a flip is named explicitly.
- **Reproduction check:** with OSSW23 and OP25 inputs, I must recover their published windows to within one order of magnitude. These are A2 1e-1 ≥ · ≥ 1e-25 and A3 1e-9 ≥ · ≥ 1e-40 (J24 later quotes 1e-35 for the A3 floor), and B 1e-71 ≲ D2 ≲ 1.3e-66. If the check fails, that version is labelled UNVERIFIED rather than given a verdict.
- This run is an independent reproduction of OSSW23, J24 and OS26, which already did the comparison. What is new is the 2026 P26 interferometry input, which none of them used.
- No tuning after results. The output is a plot of D2 ceilings and floors on log axes per version, with surviving windows shaded.

Label: PRELIMINARY.

---

# v2 addendum (written 2026-12-08, ~3:05 PM CST, before the v2 numbers are computed)

Question v2: with the coherence-floor normalisation derived independently and the Gerlich 2011 τ verified, is B1 (scalar channel, full positivity) closed or open by the Pedalino 2026 data? Verdict wording: **B1 CLOSED if margin < 0, OPEN if margin > 0**, margin = log10(ceiling / floor), ceiling 1.3e-66 (CITED, OS26 summary table).

## Disclosure

While reading sources for this addendum I found, by reading and mental algebra only (nothing run), that the 2.1-order gap looks like 8π² (see "Chain" below), and that the printed formula comes from Grudka et al. arXiv:2402.17844 Sec. VI (CITED). The decision rule and tolerances below are fixed before any v2 number is computed by script.

## Derivation chain (theory's own definitions)

1. **Source of the action term:** OS26 (arXiv:2605.05375) Eqs (92)–(94): for pressureless dust m(x), the Lagrangian carries the term ((α−β)/8)(Δm)² in units of 8πG_N, i.e. 8π²G_N²(α−β)(Δm)² after restoring units (Δm = m₊ − m₋). The decoherence coefficient is C = (α−β)/2 in units of (4πG_N)² (OS26 "Summary of bounds").
2. **Rate for two disjoint branches** (OSSW23 Eqs E14–E16 style): the coherence decays at λ = C(4πG)² ∫d³x (m_L − m_R)² / c³ = 2C(4πG)² M²/(c³ V) for a mass M with uniform smeared density M/V in each branch. No N factor appears for a smeared density, so N enters only through V.
3. **Trade-off:** OS26 Eqs (100)–(102), scalar channel: D_scalar C_scalar = f(x) ≥ 25/18, minimum at x = 1/2 (β = α/6), which satisfies both positivity conditions. Floor: D_scalar ≥ (25/18)/C.
4. **Result (to be evaluated):** D_scalar ≥ (25/9)(4πG)² M² τ / (c³ V), with τ = 1/λ_obs.
5. **Dimensional check (to be shown):** G²M²τ/(c³V) = [m⁶ kg⁻² s⁻⁴][kg²][s]/([m³ s⁻³][m³]) = dimensionless.
6. **Expected relation to the printed Oppenheim–Panella formula** τ = D2 c³ V/(2 G² N^{2/3} M²): it is Grudka's D_G = G²/(D0 c³) with λ = 2 D0 N^{2/3} M²/V (CITED). Mapping D0 = C(4πG)² gives D_OS26 = 8π² D_G (tensor saturation D·C = 1/2), then × 25/9 for the scalar channel. The N^{2/3} is a rigid-packing modelling choice of Grudka and is not derivable from a smeared density. It is kept only as a sensitivity.

## Fixed conventions

- **Geometry (primary):** V = d³ with d the delocalisation scale, the same convention OP25 uses, so the comparison is like-for-like. For P26, d = 133 nm. This is the most generous V (largest V gives the lowest floor). Sensitivities reported: V = particle volume (4/3)π(4 nm)³; N^{2/3} factor on; overall factor 2 in the rate convention (OSSW23 E14 has ½ and E15 does not).
- **Primary N treatment:** none (smeared density, derived).
- **τ for P26:** 2L/v = 12.3 ms (DERIVED, unchanged). Gerlich τ affects only the reproduction of OP25 and the anchored variant, not the derived P26 floor.

## Decision rule (tolerance fixed now: "match" = within 0.3 orders, a factor of 2)

- Evaluate the derived formula on the OP25 inputs (M = 1.15e-24 kg, N = 430, τ = 0.1 s unless Gerlich says otherwise, d = 2.7e-7 m).
- If within 0.3 orders of the printed formula (1.3e-73): the absolute printed formula becomes primary and B1's margin is recomputed from it.
- If within 0.3 orders of the quoted 1e-71: the existing anchored result stands (B1 FAIL by 0.5).
- If neither: the derived value, with the full derivation, decides B1 on the P26 inputs under the primary geometry.
- Gerlich 2011 τ: fetch the paper. If time of flight differs from 0.1 s, rescale the OP25 reproduction and the anchored variant, and report the change.
- The verdict is B1 CLOSED or OPEN under the primary geometry, with the sensitivity table reported beside it. If the sensitivities flip the verdict they are named.

Label: PRELIMINARY. No τ_c edits. No contact with authors.

---

# v3 addendum (written 2026-12-08, before the v3 script is run)

Question v3: using the theory's own decoherence functional and the real Pedalino 2026 parameters, is B1 CLOSED or OPEN? Margin = log10(1.3e-66 / floor), ceiling CITED from OS26.

## Disclosure

Before writing this I did rough algebra (nothing run): the v2 flip volume is V* = V_d × (3.09e-68 / 1.3e-66) ≈ 5.6e-23 m³ = (38 nm)³, and for a Gaussian kernel V_eff ≈ 8π^{3/2}ℓ³, so I expect a flip near ℓ ≈ 10 nm. The functional, the models and the verdict rule below are fixed by theory and by the brief, not by that estimate.

## The functional

- **Action level (CITED):** OS26 Eqs (92)–(94), for dust: weight exp(−S) with S ∋ ∫d⁴x 8π²G²(α−β)(Δm)², where Δm = m₊ − m₋ is the mass density on the ket path minus the bra path. The static decoherence coefficient is D_decoh,stat(k) = 8π²G²(α−β) + (3α−β)/(4α(α−3β)k⁴) (OS26 text after Eq 99). The k⁻⁴ term is the secondary decoherence from integrating out ψ.
- **Rate (DERIVED):** λ = ∫d³k/(2π)³ D_decoh(k) |Δm̃(k)|² / c³ (G = c = ħ conversion as in v2). Local part: λ_loc = 8π²G²(α−β) ∫Δm² d³x / c³ = C(4πG)² ∫Δm²/c³ with C = (α−β)/2 (OS26 summary, Eq 101).
- **Smearing kernel:** OS26 (p. 14, after Eq 60) says the white-noise variance ⟨ΦΦ⟩ ∼ δ(0) "would need smearing with a smooth function", so the kernel is K_ℓ, a normalised Gaussian of width ℓ (the form is ASSUMED, the need for it is CITED). The exact width is left free by the theory. OSSW23 Eqs (E14)–(E16) give the equivalent master-equation form λ = ∫∫D0(x,y) Δm(x) Δm(y).
- **Trade-off (CITED):** OS26 Eqs (100)–(102), scalar channel D_scalar C_scalar ≥ 25/18 at x = 1/2. Floor: D_scalar ≥ (25/18)/C.
- **Resulting floor:** D(ℓ) = (25/9)(4πG)² τ [I(0) − I(s)] / c³, with I(r) = ∫∫ρ_X(x) K_ℓ(x−y) ρ_{X+r}(y) d³x d³y, ρ the cluster density, and s the separation of the two branches. V_eff ≡ M²/[I(0) − I(s)], so D = (25/9)(4πG)²M²τ/(c³V_eff), identical in form to v2.

## Branch density model

- **Primary (the theory's path-integral/master-equation form):** each branch is the rigid cluster at a centre-of-mass position X₊ (ket) or X₋ (bra). In OS26 Eq (94) m₊ and m₋ are the density on the ket and bra paths, and the master equation (OSSW23 E14) acts with the operator m̂(x). So the rate depends on the displacement X₊ − X₋ only. For |X₊ − X₋| ≫ R it saturates at the self term, and the centre-of-mass wave-packet width drops out. The cluster profile is a uniform sphere, diameter 8 nm (CITED, P26), density M/V_p with M = 172 kDa (CITED). Separation s = d = 133 nm (CITED grating period, the delocalisation scale).
- **Saturation check:** the displacement exceeds R = 4 nm over almost all of the 12.3 ms flight, since the separation grows from G1 to d at G2. The saturated rate is applied over all of τ, which is conservative toward OPEN by about 6%.
- **Alternative (reported, not primary):** OSSW23 Eq (E16) as printed, with m_L = ⟨L|m̂|L⟩ the expectation density = cluster profile ⊗ |ψ_L|². Widths: transverse σ_x ≈ 10 nm (press-release value for the first grating localisation; UNVERIFIED in the paper itself, whose ħ/σ_q = 10 nm is a macroscopicity-fit parameter), longitudinal coherence length 160–350 fm (CITED, P26), vertical beam height set by 0.5 mm and 1 mm slits (CITED), with the vertical wave-packet width itself not stated, so it is UNVERIFIED and bracketed between 8 nm (particle size) and 0.5 mm.

## Smearing range allowed by the theory

- **Lower end ℓ = 1e-15 m:** the heating bound on cut-offs (Layton et al. arXiv:2307.02557, Sec. 7, citing the Diósi–Penrose-kernel analysis: cut-offs below 1e-15 m are inconsistent with excess heating). CITED, from the 2307.02557 text fetched earlier this session.
- **Upper end ℓ = 1e-3 m:** gravity is tested down to the mm scale (OS26 p. 20 and OP25 p. 22), so a smearing scale above a millimetre would alter the tested Newtonian force law. This is a CITED scale used as an ASSUMED bound.
- **Granularity:** the cluster is a uniform sphere, so for ℓ below the atomic scale the true density is more concentrated, I(0) is larger, and the floor is higher. The uniform-sphere floor is therefore a lower bound there, which cannot turn CLOSED into OPEN.
- **Evaluation:** both ends, a log scan over the whole range, and the exact flip point ℓ* (root of margin = 0).

## Verdict rule

- CLOSED if margin < 0 for all ℓ in [1e-15 m, 1e-3 m].
- OPEN if margin > 0 for all ℓ in the range.
- If the sign changes inside the range, the result is the exact flip length ℓ*, with CLOSED below ℓ* and OPEN above, as the monotone trend shows.
- The secondary 1/k⁴ term is evaluated for size, and included if it exceeds 1% of the local term.

## Required checks (to be reported)

- **Dimensional:** as in v2, [G²M²τ/(c³V)] = 1. The natural-unit evaluation (G = ℓ_P², mass as M c/ħ) must reproduce the SI evaluation.
- **Limits:** ℓ → 0 gives V_eff → V_p = (4/3)πR³ = 2.68e-25 m³ (the v2 particle-volume case, margin −2.32). For R ≪ ℓ ≪ s, V_eff → 8π^{3/2}ℓ³, and V_eff = d³ is reproduced at ℓ = d/(8π^{3/2})^{1/3} ≈ 37.5 nm (v2 d³ case, margin +1.62, up to the cross term). For ℓ ≫ s, V_eff must grow faster than ℓ³ because of the cross-term cancellation.

Label: PRELIMINARY. No τ_c edits. No contact with authors.
