# Does the medium's effective dimension run with scale? (PHY-78, 2026-12-05)

- **Builds on:** [single-medium-battery](single-medium-battery-2026-12-05.md) (PHY-76), [string-net-photon-test](string-net-photon-test-2026-12-04.md) + errata (PHY-72), [hopfion-spin-half](hopfion-spin-half-2026-12-04.md) (PHY-73/75).
- **Script:** [physics/medium_effective_dimension.py](physics/medium_effective_dimension.py); **tables:** [physics/medium_effective_dimension_results.txt](physics/medium_effective_dimension_results.txt) (all numbers below are copied from that file).
- **Labels:** DERIVED (computed here, conditional on the stated model), CITED (source fetched 2026-12-05, §7), ASSUMED (modelling choice), FITTED (none in this note), UNVERIFIED.
- **Motivation:** Dan's year-old intuition that dimensionality is fractal / scale-dependent and the medium is "fluid and forgiving". The mainstream analogue is spectral-dimension running in quantum gravity. CDT measures D_S(σ) = 4.02 − 119/(54+σ), which is 4.02 at large scales and 1.80 as σ → 0 (CITED hep-th/0505113, fetched). PHY-76 failed 0/4 because knots need ordered n and the photon needs disordered n. A Kaluza–Klein circle is one textbook way to get an independent photon sector.

## 0. Bottom line (plain words)

**Honest negative for the bulk media.** None of the simulated media changes the dimension that its own excitations feel at large scale. The GP fluid, the PHY-76 two-component medium (both its hedgehog-allowed and hedgehog-suppressed forms) and the compact-U(1) string-net were each tested in their ordered, critical and disordered phases. Measured against the bare lattice at the same diffusion time, d_s stays at **3 within about ±0.1** by the largest reliable scale, and 4 for the 4D string-net within its small-lattice limits. A short-scale "running" does appear, but **the bare lattice shows exactly the same running** (a lattice artefact). Disorder adds a transient of at most about +0.4 that dies away with scale. It is the same size in the ordered phase, so it is not critical physics. In the scrambled (disordered/confined) phases, the charged probes (CP¹ spinon, string-net charge) see a **mass gap**, not a lower dimension. Once the gap is removed they are back at about 3 (DERIVED, §3).

**Where something genuinely fractal does appear, it is the defects, and only at the critical point.** Vortex-line networks at criticality, in both the GP fluid and the PHY-76 medium, have Hausdorff dimension d_H ≈ 2.7–2.9 and spectral dimension d_s ≈ 1.3–1.5. That is the same class of behaviour as a percolation cluster at threshold, and our estimator reproduces the percolation values (d_H = 2.48–2.59 vs CITED 2.523; d_s = 1.23–1.29 vs CITED 1.32(6)). This is real, but it is standard **critical-point physics**: the tangle is space-filling in the disordered phase (d_H → 3, d_s climbing to ~3) and absent in the ordered phase. It does not flow from 4 to 2 the way the quantum-gravity results do, because our geometry is fixed and only the matter fluctuates.

**Kaluza–Klein: the crossover works exactly, but a gauge medium cannot supply the KK photon.** On Z³ × circle, d_s is 4 below the circle size and 3 above it, with the crossover at s ≈ 2N_c²/(2π)² (DERIVED, exact). The circle component of a *gauge* field (A₅, its Wilson line) gives a massless **scalar**, not an independent photon (DERIVED: lattice polarisation content plus little-group counting). The genuine KK photon comes from the **metric** component g_μ5, so it needs a spin-2/metric sector. That is the sector PHY-73 and PHY-76 found missing. So the "two-layer medium" fix cannot be done with a curled-up dimension alone. The medium would need an elastic/metric layer.

## 1. Why the bare grid is not the answer, and what we measured instead

The cubic grid is trivially 3-dimensional, and its heat kernel already "runs": P(s) = [e^{−2s}I₀(2s)]³ gives d_s = 3.62 at s = 1 and 3.11 at s = 4, flowing to 3 (DERIVED, exact, V1). Every medium number is therefore reported as **Δd_s(s) = d_s^medium(s) − d_s^bare(s)** at the same s and on the same lattice.

**Estimators (DERIVED definitions):**
- **Spectral dimension** d_s(s) = −2 d ln P / d ln s, with P(s) = Tr e^{−sH}/N for an operator H the medium defines. P is computed as the average local return probability ⟨i|e^{−sH}|i⟩ over 48 random sites per configuration, using Lanczos (Gauss) quadrature. Errors come from a bootstrap over sites. Hutchinson ±1 vectors were tried first and **rejected**: they gave 10–20 % noise at the largest s.
- **Hausdorff dimension** d_H from mass–radius scaling M(r) ~ r^{d_H} on a defect network or cluster, using periodic minimum-image distances and non-integer radii to avoid lattice-shell jumps.
- **Correlator** G(r) ~ r^{−(d−2+η)}. At criticality the exponent measures the anomalous dimension η, **not** a change in d.

**Operators "seen by the medium" (ASSUMED, fixed once, not tuned):**
1. **Stiffness Laplacian:** bond conductance w_ij = (1 + s_i·s_j)/2. An excitation hops freely along aligned bonds and is blocked across anti-aligned ones.
2. **CP¹ covariant Laplacian (PHY-76 medium):** a spinon hopping with U_ij = z_i†z_j, where |U|² = (1+n_i·n_j)/2. It feels the emergent gauge field a = Im z†dz (Berry phase / skyrmion flux).
3. **Charge-1 covariant Laplacian (string-net):** link phases e^{iθ}.

**Phases (ASSUMED):** K/K_c = 0.66, 1, 1.54 for the 3D media, with K_c(XY) = 0.45420 and K_c(Heisenberg) = 0.6930 (CITED). For the string-net, β/β_T = 0.79, 1, 1.29 with β_T = 1.0111331 (CITED). The hedgehog-suppressed run uses K = 0.2, one of the PHY-76 scan values. Lattices: L = 32 for the 3D media (L = 16 for the suppressed run) and L = 10 in 4D, giving reliable s up to L²/40 ≈ 25 in 3D (torus images ~e^{−10}).

## 2. Validation of the estimators (all PASS)

| case | expected | measured |
|---|---|---|
| V1 3D torus L=32, heat kernel | exact sum | SLQ vs exact: max rel. error 6×10⁻¹⁵; d_s(1, 4, 16) = 3.62, 3.11, 3.02 (bare-lattice running, → 3) |
| V2 slab 96×96×4 | 3 → 2 crossover | d_s(0.5, 2, 8, 32, 128) = 2.99, 2.85, 2.12, 2.008, 2.002 (exact to 10⁻¹⁴) |
| V3 random-walk path, 2×10⁵ steps | d_H = 2 | 2.008 (fit r = 4–24); it rolls off to 1.92 over r = 4–64 because the walk has finite length |
| V4 site percolation at p_c = 0.3116077 (CITED), L = 72, 3 clusters | d_f = 2.52293, d_s = 1.32(6) (CITED; Alexander–Orbach 4/3) | d_H = 2.588, 2.480, 2.528; d_s (fit s = 8–512) = 1.292, 1.268, 1.229 |

The estimator therefore **can** see fractal dimensions when they are there. The percolation d_s comes out about 5 % low, within roughly 1–1.5σ of the cited value, as is typical for a finite cluster with dangling ends.

## 3. Results: d_s and d_H per medium and phase vs scale

Here s is the diffusion time in lattice units (length ~ √s). "Δ" means minus the bare lattice at the same s, after the one-parameter time rescaling P(s) → P₀(D_eff s), where D_eff is the mean hopping rate. Bootstrap errors on d_s are 0.01–0.07 unless shown.

### 3a. Bulk operators (stiffness Laplacian; all DERIVED)

| medium, phase | m | d_s(s=1) | d_s(4) | d_s(16) | Δ(1) | Δ(4) | Δ(16) |
|---|---|---|---|---|---|---|---|
| bare 3D lattice | — | 3.62 | 3.11 | 3.02 | 0 | 0 | 0 |
| GP/XY disordered K=0.300 | 0.009 | 2.80 | 3.54 | 3.15 | −0.43 | +0.23 | +0.09 |
| GP/XY critical K=0.4542 | 0.181 | 3.01 | 3.51 | 3.11 | −0.42 | +0.28 | +0.07 |
| GP/XY ordered K=0.700 | 0.769 | 3.40 | 3.34 | 3.08 | −0.23 | +0.19 | +0.05 |
| PHY-76 O(3) disordered K=0.457 | 0.010 | 3.08 | 3.42 | 3.08 | −0.27 | +0.16 | +0.03 |
| PHY-76 O(3) critical K=0.693 | 0.195 | 3.33 | 3.31 | 3.06 | −0.18 | +0.10 | +0.02 |
| PHY-76 O(3) ordered K=1.067 | 0.706 | 3.59 | 3.17 | 3.04 | −0.04 | +0.03 | +0.01 |
| PHY-76 MV hedgehog-suppressed K=0.2 (L=16) | 0.259 | 3.09 | 3.48 | — | −0.26 | +0.21 | — |

**Reading:** every phase relaxes back to the bare value. The residual at s = 16 is ≤ +0.09 and shrinking. That is what random-conductance homogenisation predicts (DERIVED: bounded, positive, ergodic conductances give ordinary diffusion at large scale). **There is no fractal running in the bulk.**

### 3b. CP¹ spinon and string-net charge (covariant operators; DERIVED)

| medium, phase | band bottom λ₀ (gap) | raw d_s(1 / 4 / 16) | gap-removed d_s(1 / 4 / 16) | gap-removed Δ(16) |
|---|---|---|---|---|
| PHY-76 O(3) disordered | 0.352 | 3.74 / 5.94 / 14.8 | 3.03 / 3.11 / 3.44 | +0.41 |
| PHY-76 O(3) critical | 0.171 | 3.75 / 4.62 / 8.70 | 3.40 / 3.25 / 3.21 | +0.18 |
| PHY-76 O(3) ordered | 0.020 | 3.66 / 3.31 / 3.70 | 3.62 / 3.14 / 3.05 | +0.02 |
| PHY-76 MV suppressed (L=16) | 0.205 | 3.71 / 4.94 / — | 3.30 / 3.30 / — | — |
| string-net confined β=0.80 (4D, L=10) | 1.799 | 6.85 / 17.4 / (s=6) 23.8 | 3.24 / 2.98 / (s=6) 2.96 | bare 4D torus: 4.83 / 3.91 / 3.21 |
| string-net β_T=1.011 (cold start) | 0.820 | 5.97 / 10.1 / 12.7 | 4.32 / 3.49 / 3.20 | ″ |
| string-net Coulomb β=1.30 | 0.571 | 5.55 / 7.71 / 9.31 | 4.41 / 3.12 / 2.71 | ″ |

**Reading:** the "raw d_s" blow-up in the scrambled phases is **exponential decay from a gap**, P ~ e^{−λ₀ s}. It is not a large dimension: a charged spinon in the scrambled-n phase is massive, which is the PHY-76 photon failure seen from the other side. Once the gap is removed, the 3D medium is back to about 3. The +0.41 in the disordered phase at the largest s is a Lifshitz-tail effect (low states localised by random flux) and is labelled UNVERIFIED as a dimension. **4D string-net: INCONCLUSIVE at L = 10.** The bare 4D torus itself has only reached 3.2 by s = 6 (finite size). The gap-removed confined value of about 3 is again a localisation effect at the band edge, not evidence of a 3D world. A larger lattice would be needed, and nothing here points to a fractal.

### 3c. Defect networks (vortex lines = preimage lines of n = ±ẑ; monopole currents; DERIVED)

| network, phase | segments | fraction in largest cluster | d_H (mass–radius) | d_s of largest cluster: s = 2 / 8 / 32 / 128 / 512 |
|---|---|---|---|---|
| GP/XY vortices, disordered | 25 074 | 0.95 | 3.22 (local 2.9–3.1): space-filling | 1.26 / 1.30 / 1.65 / 2.12 / 3.37 (climbs toward 3) |
| GP/XY vortices, **critical** | 15 470 | 0.58 | **2.88 (local 2.65–2.73)** | **1.28 / 1.24 / 1.40 / 1.43 / 1.37** |
| GP/XY vortices, ordered | 622 | 0.02 (largest = 14 nodes) | — (small loops only) | — |
| PHY-76 O(3) vortices, disordered | 25 724 | 0.95 | 3.22 (local 2.9–3.1) | 1.33 / 1.43 / 1.74 / 2.03 / 2.96 |
| PHY-76 O(3) vortices, **critical** | 17 772 | 0.73 | **2.95 (local 2.74–2.84)** | **1.31 / 1.28 / 1.26 / 1.46 / 1.65** |
| PHY-76 O(3) vortices, ordered | 7 520 | 0.03 (214 nodes) | ~2.2, unreliable | 1.40 / 1.55 / — |
| PHY-76 MV suppressed, K=0.2 (L=16) | 2 852 | 0.82 | 3.53 (L=16, short range) | 1.48 / 1.43 / 1.49 / 2.20; fit s=8–279: 1.74 |
| string-net monopoles, confined | 9 582 | 1.00 | local 3.1–4.5 (4D, space-filling) | 1.55 / 2.00 / 3.58; fit 3.36 |
| string-net monopoles, β_T | 1 612 | 0.09 | — | 1.24 / 1.20; fit 1.26 |
| string-net monopoles, Coulomb | 82 | 0.07 | — (tiny loops) | — |

**Reading:** the only scale-dependent, non-integer geometry is the **critical defect tangle**, with d_H ≈ 2.7–2.9 and d_s ≈ 1.3–1.5 over s = 2–512. That puts it in the same family as the percolation cluster in V4. This is standard critical-point physics. It is not a property of the medium's bulk excitations, and it disappears one step to either side of the transition. In the disordered phase the tangle fills space and a walker on it eventually sees d_s → 3. In the ordered phase there is no network.

### 3d. Correlation functions (DERIVED vs CITED)

G(r) power-law exponents fitted over r = 2–8 at L = 32: XY critical 0.912 (CITED 2Δ_φ = 1.038) and O(3) critical 0.896. Both are reduced by finite size, since the magnetisation is still 0.18–0.20 at L = 32. Disordered phases decay exponentially (no power law fits) and ordered phases are flat (0.05–0.08). The critical exponent is d − 2 + η with d = 3 and small η, so it does **not** indicate a different dimension.

## 4. Kaluza–Klein check: 3D × small circle (DERIVED)

**Dimension crossover (exact product heat kernel; SLQ on a real 24³×8 lattice agrees to 5×10⁻¹⁴):**

| s | 1 | 2 | 4 | 8 | 16 | 32 | 64 | 256 |
|---|---|---|---|---|---|---|---|---|
| Z³ × C₁₆ | 4.83 | 4.37 | 4.15 | 4.05 | 3.75 | 3.16 | 3.01 | 3.00 |
| Z³ × C₈ | 4.83 | 4.35 | 3.87 | 3.23 | 3.03 | 3.01 | 3.01 | 3.00 |
| bare Z⁴ / Z³ | 4.83 / 3.62 | | 4.15 / 3.11 | | 4.03 / 3.02 | | 4.01 / 3.01 | 4.00 / 3.00 |

The crossover sits at s ≈ 2N_c²/(2π)², which is 3.2 for N_c = 8 and 13.0 for N_c = 16. The medium feels 4D below the circle size and 3D above it, exactly as Kaluza–Klein says. This is the one place in this note where the dimension genuinely runs, and it does so because we **put in** the extra dimension.

**Does the circle give an independent massless U(1)?** We took lattice Maxwell on Z³ × C₈ (four spatial components, classical real time) and computed ω² and the polarisation content at small k:
- **n₅ = 0 (large-scale sector):** there are three massless modes with ω² = |K|². Two are polarised transverse within the 3D space (the ordinary photon, from A_i). One is polarised **along the circle**: A₅, the Wilson-line phase ∮A₅, which is a **spin-0 scalar**.
- **n₅ = 1, 2:** a massive vector with three polarisations, mass² = 0.586 and 2.000 (= |1 − e^{2πi n₅/8}|², the KK tower).
- **Counting (DERIVED, little group):** 5D Maxwell has D − 2 = 3 degrees of freedom, which split into 4D as 2 (photon) + 1 (scalar). The 5D graviton has D(D−3)/2 = 5, which split as 2 (graviton) + **2 (KK photon g_μ5)** + 1 (radion).

**Verdict:** in a gauge medium, the circle components give a compact massless **scalar**, not a second photon. The original Kaluza–Klein photon is the metric component g_μ5, and its gauge symmetry is reparametrisation of the circle coordinate. So a "two-layer" fix built from a curled-up dimension needs the medium to carry a **metric/elastic (spin-2) sector**. That is precisely the ingredient PHY-73 (rank-2 coupling failed) and PHY-76 (no helicity-2 mode) found missing. This turns the next question into: *can the medium be elastic, with a dynamical metric, rather than just a fluid?*

## 5. What this does and doesn't say about Dan's intuition

- **Supported (DERIVED):** scale-dependent dimension is real in two places. One is fractal defect geometry at a critical point, with spectral dimension around 4/3. The other is a curled-up extra dimension, which gives 4 → 3 above the circle size.
- **Not supported (DERIVED, honest negative):** the bulk "fluid" media do not make space look fractal to their own excitations in any phase. "Juicy and fluid" disorder washes out with scale (homogenisation). Scrambled phases give **mass**, not lower dimension.
- **Open (UNVERIFIED):** the quantum-gravity 4 → 2 flow (CDT, asymptotic safety, Hořava–Lifshitz) comes from a **fluctuating geometry**. Our lattices keep the geometry fixed. Testing Dan's idea in the form those programmes use would mean letting the medium's metric itself fluctuate, which is the same elastic/metric sector §4 points to.

## 6. Run details and caveats

- MC: checkerboard Metropolis plus one over-relaxation step (odd count, see the PHY-72 erratum). The hedgehog-suppressed run is Metropolis only, as in PHY-76. Runs: 1500 thermalisation sweeps and 3–4 configurations spaced 300 sweeps apart (3D); 600 + 3×150 sweeps (4D). Fixed seeds. Total wall time about 15 min on 6 parallel processes.
- The string-net at β_T was started cold; the transition is first order (CITED hep-lat/0210010), so the run sits on the Coulomb-side metastable branch (plaquette 0.657).
- Vortex networks use one configuration per phase. d_H is from mass–radius over r = 2–L/4 (8 lattice units), which is a short lever arm, so the critical d_H values are ±0.15-level estimates (UNVERIFIED precision).
- Stiffness-Laplacian weights and the choice of spinon operator are ASSUMED. Different PSD weightings change D_eff, but homogenisation fixes the large-s value at 3 regardless (DERIVED).
- No knob was fitted to any target. Nothing in PHY-76's scorecard changes.

## 7. Sources (all fetched 2026-12-05)

- Ambjørn, Jurkiewicz, Loll, *Spectral dimension of the universe*, hep-th/0505113: D_S(σ) = 4.02 − 119/(54+σ).
- Wikipedia, *Percolation critical exponents* (raw wikitext): 3D d_f = 2.52293(10) (Xu–Wang–Lv–Deng 2014); 3D spectral dimension 1.32(6) (Argyrakis–Kopelman 1984); Alexander–Orbach 4/3.
- Wikipedia, *Percolation threshold*: simple-cubic site p_c = 0.3116077(2) (Wang–Zhou–Zhang–Garoni–Deng 2013).
- Gottlob & Hasenbusch, cond-mat/9305020: 3D XY K_c = 0.45420(2).
- Holm & Janke, hep-lat/9209017 (PDF): 3D Heisenberg β_c = 0.6930(1).
- Arnold, Bunk, Lippert, Schilling, hep-lat/0210010: compact U(1) β_T = 1.0111331(21), first order.
- Wikipedia, *Classical XY model*: 3D XY Δ_φ = 0.519088(22) (conformal bootstrap, Chester et al. 2020).
