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
