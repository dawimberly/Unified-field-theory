> **SEE ERRATA:** [errata-claude-review-3-2026-12-08.md](errata-claude-review-3-2026-12-08.md) (Claude review 3, 2026-12-08). PHY-130: v1 UNSOUND; v2 UNSOUND as a verdict; v3 SOUND WITH CORRECTIONS (ℓ* conditional on the LVK scalar ceiling and the 4π/8π factor).

B1 verdict flips inside the theory-allowed smearing range: CLOSED for smearing length ℓ < ℓ* = 10.6 nm (margin −2.3 at ℓ → 0, −0.08 at 10 nm), OPEN for ℓ > ℓ* (+1.4 at 31.6 nm, +23 at 1 mm). The flip point is the result (PRELIMINARY): the theory leaves ℓ free, and Pedalino 2026 alone cannot close or open B1 without a bound on ℓ.

## v3: geometry settled (2026-12-08, PRELIMINARY)

- Prereg v3 addendum (functional, branch model, range, verdict rule): [oppenheim-window-prereg-2026-12-08.md](oppenheim-window-prereg-2026-12-08.md), v3 section (`7f1b85c`, committed before the script was run).
- Script: [physics/oppenheim_window_v3.py](physics/oppenheim_window_v3.py). Plot: [physics/oppenheim_window_v3_2026-12-08.png](physics/oppenheim_window_v3_2026-12-08.png). Raw output: `/workspace/uft-work/runs/phy130/results_v3.json` (not committed).
- **Kernel convention:** K_ℓ has Fourier transform exp(−k²ℓ²), i.e. each density smoothed by a Gaussian of standard deviation ℓ (kernel standard deviation √2 ℓ). The prereg limit formulas assume this.

### Functional used (CITED / DERIVED)

- **CITED:** OS26 Eqs (92)–(94) and the static decoherence coefficient D_decoh,stat(k) = 8π²G²(α−β) + (3α−β)/(4α(α−3β)k⁴); trade-off Eq (102), D C ≥ 25/18; OS26 p. 14: ⟨ΦΦ⟩ ∼ δ(0) "would need smearing with a smooth function".
- **DERIVED:** floor D(ℓ) = (25/9)(4πG)² τ [I(0) − I(s)] / c³, where I(r) = ∫∫ρ(x)K_ℓ(x−y)ρ(y−r)d³x d³y. This is the v2 formula with V_eff = M²/[I(0) − I(s)].
- **Cluster:** uniform sphere, 8 nm diameter (CITED), M = 172 kDa (CITED), separation s = 133 nm (CITED grating period), τ = 12.3 ms (DERIVED, 2L/v).
- **Computation:** I(r) is evaluated exactly in Fourier space (sphere form factor, Gaussian kernel, sinc cross-term), on a 2·10⁶-point k grid.
- **Centre-of-mass wave-packet widths drop out of the primary functional:** the rate depends only on the ket-minus-bra displacement of the cluster, which exceeds the cluster radius R = 4 nm over almost the whole flight. The saturated rate was applied over all of τ, which is conservative toward OPEN by about 6%.

### Result across the allowed range ℓ ∈ [1e-15 m, 1e-3 m]

| ℓ | V_eff (m³) | Floor D | Margin | B1 |
|---|---|---|---|---|
| 1e-15 m (limit, V_p) | 2.7e-25 | 2.7e-64 | −2.32 | CLOSED |
| 1 nm | 4.5e-25 | 1.6e-64 | −2.09 | CLOSED |
| 3.2 nm | 2.2e-24 | 3.3e-65 | −1.41 | CLOSED |
| 10 nm | 4.7e-23 | 1.6e-66 | −0.08 | CLOSED (marginal) |
| **ℓ\* = 10.64 nm** | **5.6e-23** | **1.3e-66** | **0** | **flip** |
| 31.6 nm | 1.4e-21 | 5.1e-68 | +1.41 | OPEN |
| 100 nm | 1.2e-19 | 5.8e-70 | +3.35 | OPEN |
| 1 µm | 1.0e-14 | 7.2e-75 | +8.26 | OPEN |
| 1 mm | 10 | 7.2e-90 | +23.3 | OPEN |

- **Granularity:** a uniform sphere is a lower bound on the floor below the atomic scale (true density is more concentrated). That cannot turn CLOSED into OPEN.
- **Secondary 1/k⁴ term:** at most 3e-23 of the local term at the ceiling D (1e-26 near the flip), so it is negligible and not included.

### Checks

- **Dimensional:** the SI result and the natural-unit evaluation (G = ℓ_P², mass as Mc/ħ, rate per unit length 1/(cτ)) agree to ratio 1.0000000000000002 (D = 2.48e-64 at ℓ = 0.2 nm).
- **ℓ → 0:** V_eff → V_p = 2.68e-25 m³ (ratio 1.09 at ℓ = 0.2 nm, corrections of order ℓ/R), reproducing the v2 particle-volume case, margin −2.32.
- **R ≪ ℓ ≪ s:** V_eff = 1.218e-21 at ℓ = 30 nm against 8π^{3/2}ℓ³ = 1.203e-21 (1.3%).
- **v2 d³ case:** V_eff(ℓ = 37.5 nm) = 2.47e-21 against d³ = 2.35e-21 (5%, from the cross term), reproducing the v2 margin +1.62.
- **ℓ ≫ s:** V_eff/(8π^{3/2}ℓ³) grows (21 at 0.3 µm, 2.3e6 at 0.1 mm), as the cross-term cancellation requires.
- The rough estimate in the prereg disclosure (ℓ ≈ 10 nm) is confirmed by the computation (10.6 nm).

### Alternative functional (OSSW23 Eq E16 as printed, not primary)

Using expectation densities ⟨m⟩_L = cluster ⊗ |ψ_L|² with the Gaussian-equivalent cluster, ℓ = 0, σ_x = 10 nm (UNVERIFIED: the press-release localisation figure, not stated in the paper) and σ_z = 250 fm (CITED, the longitudinal coherence length 160–350 fm):
- **Vertical width σ_y = 8 nm (minimum):** floor 1.1e-65, margin −0.92, CLOSED.
- **σ_y = 0.5 mm (slit height):** floor 1.8e-70, margin +3.87, OPEN.
- σ_y itself is not stated in the paper (UNVERIFIED), so this version cannot decide. It is also not the theory's own path-integral/master-equation form.

### Wave-packet widths used

None enters the primary result (saturated regime). Where used (alternative only): σ_x ≈ 10 nm (UNVERIFIED press-release value; the paper's ħ/σ_q = 10 nm is a fit parameter), σ_z = 160–350 fm longitudinal coherence (CITED P26), σ_y unspecified (bracketed 8 nm to 0.5 mm).

### Meaning

The geometry question reduces to one number the theory does not fix: ℓ* = 10.6 nm. If the gravitational noise kernel is smeared below about 10 nm, Pedalino 2026 closes B1, and if it is smeared above, B1 stays open. Any independent bound on ℓ (another interferometer or a short-range gravity test) that lands on either side of 10.6 nm would settle B1.

PRELIMINARY. v2 and v1 sections below are retained.

---

# v2 (superseded by v3 for the geometry question)

B1 OPEN by +1.6 orders under the pre-registered primary geometry (derived normalisation, V = d³, smeared density), PRELIMINARY; but CLOSED under two tighter and physically plausible geometries (N^{2/3} packing factor: −1.0; V = particle volume: −2.3), so the verdict is set by the volume convention, not by the normalisation. This supersedes the v1 B1 FAIL (−0.5), which came from an anchor that had the wrong prefactor.

## v2: normalisation settled (2026-12-08, PRELIMINARY)

- Addendum with the chain and decision rule: [oppenheim-window-prereg-2026-12-08.md](oppenheim-window-prereg-2026-12-08.md), v2 section (`126aa64`, committed before the v2 script was run).
- Script: [physics/oppenheim_window_v2.py](physics/oppenheim_window_v2.py). Plot: [physics/oppenheim_window_v2_2026-12-08.png](physics/oppenheim_window_v2_2026-12-08.png). Raw output: `/workspace/uft-work/runs/phy130/results_v2.json` (not committed).
- Verdict wording fixed in advance: B1 CLOSED if margin < 0, OPEN if > 0. Margin = log10(1.3e-66 / floor).

### Derivation, step by step (DERIVED unless marked CITED)

1. **Action term (CITED):** OS26 Eqs (92)–(94). For pressureless dust the Lagrangian carries ((α−β)/8)(Δm)² in units of 8πG_N, with Δm = m₊ − m₋. Restoring units gives 8π²G_N²(α−β)(Δm)² (OS26 text under Eq 94).
2. **Coefficient C (CITED):** OS26 "Summary of bounds" defines C as the coefficient D0/8 of (Δm)² in units of (4πG_N)². So 8π²G²(α−β) = C(4πG)² with C = (α−β)/2, which matches Eq (101).
3. **Rate (DERIVED):** coherence between two disjoint branches m_L, m_R decays at λ = C(4πG)² ∫d³x (m_L − m_R)²/c³ (the same structure as OSSW23 Eqs E14–E16). For a smeared mass M of uniform density M/V per branch, ∫(m_L − m_R)² = 2M²/V, so λ = 2C(4πG)² M²/(c³V). N does not appear: for a smeared density N enters only through V.
4. **Trade-off (CITED):** OS26 Eqs (100)–(102). D_scalar C_scalar = f(x) ≥ 25/18, with the minimum at x = 1/2 (β = α/6), which satisfies both positivity conditions (x > 0 and x ≥ 1/4).
5. **Floor (DERIVED):** D_scalar ≥ (25/18)/C = (25/9)(4πG)² M² τ / (c³V), with τ = 1/λ.
6. **Dimensional check:** [G²M²τ/(c³V)] = (m⁶ kg⁻² s⁻⁴)(kg²)(s) / (m³ s⁻³ · m³) = 1. The script checks the exponents (m, kg, s) and returns [0, 0, 0].

### Where the 2.1-order gap comes from

- **Printed formula (CITED):** the Oppenheim–Panella formula τ = D2 c³ V/(2G²N^{2/3}M²) is the Grudka et al. relation (arXiv:2402.17844, Sec. VI): λ = 2 D0 N^{2/3} M²/V with D_G = G_N²/(D0 c³). On OP25's inputs it gives 1.27e-73.
- **The gap factor is 8π²:** the quoted 1e-71 divided by the printed value is 79.02, and 8π² = 78.96 (0.1% apart). It comes from converting Grudka's D_G to OS26's units. Matching the two rate expressions gives D0 = C(4πG)², and OS26 saturation D·C = 1/2 then gives D_OS26 = 8π² D_G. In words: the printed formula is in the G²/(D0c³) unit system, while the quoted 1e-71 is in the (4πG)² unit system with D·C = 1/2. Both are CITED, the identification is DERIVED, and OP25 never states it.
- **A second factor, 25/9, is new:** the quoted number uses the tensor-saturation value D·C = 1/2. OS26 uses the same 1e-71 as the scalar-channel floor, but the scalar trade-off is D·C ≥ 25/18 (Eq 102), which is 25/9 larger.
- **Net:** the predicted ratio derived/printed is 8π² × 25/9 = 219 times the N^{2/3} difference. The script gives 3.85 on OP25's inputs, because the derived version has no N^{2/3} = 57 (219/57 = 3.84 ✓).
- **N^{2/3} (CITED, not derivable):** it is Grudka's rigid-packing modelling choice. It cannot be derived from a smeared density, and the longitudinal-volume argument for it there contains an arithmetic slip (1e-15 × 1e-7 × 1e-7 m³ is 1e-29 m³, not the 1e-37 printed). With 1e-29 their quoted 1e-63 is recovered.
- **Rate convention:** OSSW23 E14 carries a ½ that E15–E16 drop, so λ itself is uncertain by a factor 2 (0.3 orders). Reported as a sensitivity.

### Decision rule outcome

On OP25's inputs (M = 1.15e-24 kg, N = 430, d = 2.7e-7 m, τ = 0.1 s as they state):

| Quantity | Value |
|---|---|
| Derived | 4.9e-73 |
| Printed formula | 1.27e-73 (0.59 orders away) |
| Quoted | 1e-71 (1.31 orders away) |

The tolerance was 0.3 orders, so it matches neither. Rule 3 applies: **my derived value decides.**

### Gerlich 2011 τ (CITED, fetched from nature.com/articles/ncomms1263)

- G2 to G3 is 105 mm, and the gratings are equally spaced, so G1 to G3 is 0.21 m.
- PFNS10 (6,910 AMU, 430 atoms) has v < 80 m/s (oven-position limit); the velocity was too weak to measure. The PFNS8 beam is at 63 m/s.
- So τ = 0.21/80 ≥ 2.6 ms, and 3.3 ms at 63 m/s. This is **not 0.1 s**: it is about 40 times shorter. I take 2.6 ms, the lower bound.
- The OP25 and Grudka "λ_obs ≈ 10 s⁻¹ / τ ≈ 0.1 s" is therefore not verified by the paper. A time of flight near 3 ms means the old 1e-71 would have been about 2.6e-73 at the paper's own numbers.
- **Propagation:**
  - The derived P26 floor uses P26's own τ = 2L/v = 12.3 ms, so it does not change.
  - The v1 anchored variant is also unchanged, because the ratio P26/OP25 cancels τ_OP25. Its absolute 1e-71 anchor, though, was too high.
  - OP25 reproduction: derived floor 1.3e-74 at the Gerlich τ, so OS26's 5.1-order window would be about 8 orders.

### P26 floors and B1 margin (ceiling 1.3e-66)

| Variant | Floor | Margin | B1 |
|---|---|---|---|
| **PRIMARY derived (V = d³ = 2.35e-21 m³, no N factor)** | **3.1e-68** | **+1.62** | **OPEN** |
| Derived, N^{2/3} on (Grudka packing) | 1.2e-65 | −0.96 | CLOSED |
| Derived, V = particle volume (r = 4 nm, 2.7e-25 m³) | 2.7e-64 | −2.32 | CLOSED |
| Derived, rate factor 2 | 6.2e-68 | +1.32 | OPEN |
| Derived, particle volume and N^{2/3} | 1.0e-61 | −4.90 | CLOSED |
| v1 printed formula, absolute | 5.4e-68 | +1.38 | OPEN (v1 UNVERIFIED) |
| v1 anchored to 1e-71 | 4.3e-66 | −0.52 | CLOSED (superseded: prefactor off by 8π²·25/9) |

### Reading the table

- The normalisation is now settled: derived factor 8π²·(25/9) relative to the printed formula. The ratio spread is about 4 orders across volume conventions, versus 0.3 orders for the rate convention.
- **B1 is OPEN under the pre-registered primary geometry, V = d³.** d³ is the most generous volume (largest V, lowest floor), and it is the one OP25 uses.
- **The verdict flips to CLOSED** if the mass density per branch is concentrated at the particle's own size (V ≈ 2.7e-25 m³: −2.3), or if Grudka's N^{2/3} packing factor is included (−1.0). Whether the expectation mass density in each branch is smeared over d³ or sits at the particle volume is the open question. OSSW23's own argument (y, z at particle size, x at the delocalisation) lies between the two.
- **What decides it:** which V is correct for a superposed solid cluster. A short calculation of ∫⟨m_L(x)⟩² d³x with the real wave-packet widths (10 nm grating selection transversally, broad vertically) would settle it. I did not do that here, and it is the next avenue.

### Meaning

The normalisation is settled, and it is not the 1e-71 anchor: the claimed floor was 8π²·(25/9) off in prefactor and 0.1 s off in τ. B1 comes out open by 1.6 orders only if the superposed mass is smeared over the full delocalisation volume. If it sits at the particle's own size, as a rigid sodium cluster does, Pedalino 2026 closes B1 by 2.3 orders.

PRELIMINARY. The v1 section below is retained unchanged.

---

# v1 (superseded for B1 by v2 above)

FAIL for the primary version (B1, the relativistic scalar channel under full positivity): the newest interferometry closes its window by about 0.5 orders of magnitude. PASS for B2 (transverse positivity), A2 (discrete) with direct on-Earth ceilings, and A3 (non-local continuous). PRELIMINARY.

# PHY-130 results: decoherence–diffusion window for postquantum classical gravity (2026-12-08, PRELIMINARY)

- Pre-registration: [oppenheim-window-prereg-2026-12-08.md](oppenheim-window-prereg-2026-12-08.md) (`97a8ed6`)
- Script: [physics/oppenheim_window.py](physics/oppenheim_window.py)
- Plot: [physics/oppenheim_window_2026-12-08.png](physics/oppenheim_window_2026-12-08.png)
- Raw sources and results.json are in `/workspace/uft-work/runs/phy130/` (not committed).

## What this run is

This is an independent reproduction of three earlier comparisons:
- OSSW23 (arXiv:2203.01982)
- Janse et al. 2024 (J24, arXiv:2403.08912)
- Oppenheim and Sajjad 2026 (OS26, arXiv:2605.05375)

It adds one new input, the 2026 sodium-cluster interference result, which none of them used: Pedalino et al., Nature 649, 866 (P26, arXiv:2507.21211).

## Trade-off used (CITED)

- **OSSW23 Eq (23):** D1 D0⁻¹ D1† ⪯ 2 D2. In their normalisation this reduces to D2 D0 ≥ 1. A long coherence time (small D0) forces large diffusion D2.
- **OS26 Eqs (100)–(102):** the trade-off becomes D·C = 1/2 for the tensor channel and D·C ≥ 25/18 for the scalar channel.
- **Coherence floor (OP25, arXiv:2511.10738, footnote 1):** τ = D2 c³ V / (2 G² N^{2/3} M²).

## New input (P26)

| Quantity | Value | Label |
|---|---|---|
| Mean mass M | 172 kDa = 2.86e-22 kg | CITED |
| N | 7.48e3 Na atoms | DERIVED |
| Particle size | ≈ 8 nm | CITED |
| Delocalisation | grating period 133 nm | CITED |
| Grating spacing L | 0.983 m | CITED |
| Velocity v | ≈ 160 m/s | CITED |
| Superposition time τ = 2L/v | 12.3 ms | DERIVED |

It passes the qualifying rule because Δx (133 nm) is larger than the particle size (8 nm).

## Results: log10(ceiling / floor), where a positive number means the window is open

| Version | Ceiling | Floor | Margin (orders) | Verdict |
|---|---|---|---|---|
| **B1 scalar, full positivity (primary)** | 1.3e-66 (LVK via OS26) | 4.3e-66 (P26, anchored to OP25's 1e-71) | **−0.5** | **FAIL** |
| B1 (reproduction) | 1.3e-66 | 1e-71 (OP25 fullerene) | +5.1 | PASS (matches OS26's 5.1) |
| B1, printed-formula floor | 1.3e-66 | 5.4e-68 | +1.4 | UNVERIFIED (see below) |
| B2 scalar, transverse positivity only | 1.0e-55 (LISA Pathfinder) | 4.3e-66 | +10.4 | PASS |
| B3 tensor (comparison only) | 3.3e-67 (LVK uniform prior) | 4.3e-66 | −1.1 | FAIL |
| A2 ultra-local discrete, (l_P³/m_P) D2 [kg s] | 3.0e-16 (Gisler '22, direct) | 3.5e-24 (P26) | +7.9 | PASS |
| A2 with the atom-interferometer ceiling | 2.4e-26 (Asenbaum '17, differential) | 3.5e-24 | −2.2 | FAIL |
| A3 non-local continuous (DP), l_P² D2 [kg² s m⁻¹] | 3.0e-24 (Gisler) | 4.9e-38 (P26) | +13.8 | PASS |
| A3 with the atom-interferometer ceiling | 2.4e-34 (Asenbaum) | 4.9e-38 | +3.7 | PASS |
| A1 ultra-local continuous | 3.0e-56 (Gisler) | 1.2e-22 (P26) | −33.6 | FAIL (already ruled out by OSSW23) |

### Reproduction checks

- **A versions:** with OSSW23's inputs I recover their windows: A2 1e-1 ≥ · ≥ 1e-25; A3 1e-9 ≥ · ≥ 2e-41, against their quoted 1e-40.
- **B, ratio method:** the 1e-71 to 1.3e-66 window (+5.1 orders) is recovered when OS26's numbers are used as given.
- **B, printed formula:** OP25's printed formula with OP25's own inputs gives 1.3e-73, not the quoted 1e-71. That is 2.1 orders off, probably a convention factor; (4π)² ≈ 158 would account for most of it (ASSUMED, not verified).
- **Consequence:** following the prereg, the absolute printed-formula floor is UNVERIFIED. The primary floor uses the convention-free ratio, which raises the floor by a factor of 4.3e5 (5.6 orders), anchored to the published 1e-71.

## Key numbers

- **New P26 floor:** 4.3e-66 (dimensionless D2), up 5.6 orders from 1e-71. The gain comes from:
  - M² (×6.2e4)
  - N^{2/3} (×6.7)
  - the smaller volume d³ (×8.4)
  - partly cancelled by the shorter τ (×0.12)
- **B1 margin:** −0.5 orders, i.e. closed by a factor of about 3. This is smaller than both the 2.1-order normalisation discrepancy above and OS26's own "preliminary" caveat (a linearised, Markovian treatment), so the B1 FAIL is marginal.
- **The window stays open in:**
  - B2, if only transverse positivity is required: +10.4 orders
  - A2, discrete Newtonian kernel with direct Earth-based ceilings: +7.9 orders
  - A3, non-local DP kernel: +13.8 orders, or +3.7 even with the atom-interferometer ceiling

## Model dependence

- The answer flips with theory version, as the table shows.
- It also flips with whether differential measurements (atom interferometry, LISA Pathfinder) are accepted as ceilings. J24 questions this, and OS26 uses LISA Pathfinder for B2.
- **Not verified:** OP25 takes τ = 0.1 s for the Gerlich 2011 molecules, carried over from OSSW23's fullerene estimate. I did not fetch Gerlich 2011, so I cannot check that value. A shorter true τ would raise the anchored ratio and close B1 further.
- **Penington's argument:** an LHC-based floor of D ≳ 1e-64 against an LVK ceiling of 1e-68, as reported in OP25, would close the tensor window by about 4 orders. The authors dispute that it applies, so it is not used here.

## What would close the remaining windows

- **B2 and A3:** need ceilings near the floors. B2 needs about 10 orders lower Newtonian-potential noise than LISA Pathfinder at the same mass scale. A3 needs about 4 more orders of direct (not differential) acceleration-noise improvement beyond atom interferometry. Alternatively, raise the floor with longer coherence at high mass: P26's proposed slowdown to about 25 m/s (≈ 6× longer τ) and the MDa regime (≈ 30× M²) would give roughly 2–3 more orders.
- **A2:** an accepted direct ceiling at the atom-interferometer level, or a P26-style floor raised by 8 orders.
- **B1:** settling the floor normalisation (the 2.1-order discrepancy) and whether the LVK-to-scalar ratio bound applies, since it currently closes by only 0.5 orders.

## Meaning

The newest matter-wave data (2026) squeezes Oppenheim's most complete formulation, the full-positivity scalar channel, to marginally closed (PRELIMINARY). The theory still survives in its transverse-positivity scalar version and in the Newtonian-limit discrete and DP kernels. So classical gravity is not ruled out as a whole; the window is now version-dependent and narrow where it is best defined.

PRELIMINARY. No tuning after results.
