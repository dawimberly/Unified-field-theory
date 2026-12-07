# Knot small-oscillation spectrum: harmonics, ratios, resonances (PHY-110 Step A, 2026-12-07, PRELIMINARY)

> **Erratum 2026-12-07 (Claude review 2):** this note is PHY-110 Step A, not PHY-111 (duplicate label fixed; PHY-111 is the shear-thickening medium, 6b11974). See [claude-review-2-errata-2026-12-07.md](claude-review-2-errata-2026-12-07.md).

**Question.** What are the lowest internal mode frequencies of the κ=0.5, M=1 hopfion (grid A, full kinetic term)? Do they form a harmonic, simple-ratio or golden/geometric series? Are there resonance conditions?

**Method (DERIVED).** We linearised the same Lagrangian used in PHY-105/109, L = v·M(n)v − E[n], about the relaxed knot. This gives the generalized eigenproblem Hess ξ = ω²(2M₀)ξ, with ξ tangent to n₀. M₀ is local, so we symmetrised with the 2×2-per-site B^{-1/2} and took the 18 lowest eigenvalues with ARPACK. The Hessian-vector products come from finite differences of the projected gradient (1092 products, about 1 minute). Each mode was identified by its B-weighted overlap with symmetry generators (translations, spatial rotations, isorotations, breathing r·∇n) and by how localised it is. Script: `physics/knot_mode_spectrum.py`. Analysis: `physics/knot_mode_analysis.py`. Full table: `physics/knot_mode_spectrum_results.txt`.

## Spectrum (grid A, 51³, h=0.2, box ±5 with fixed boundary)

The magnon gap is ω_g = √(M−κ²)/2 = 0.433 (DERIVED).

| ω | degeneracy | identity (overlap²) | status |
|---|---|---|---|
| 0.029, 0.050 | 1 + 2 | translations Tz, Tx/Ty (≈1.0) | should be 0; lifted by lattice pinning and the box (ARTEFACT) |
| **0.181** | 2 | tilt of the knot axis (Lx/Ly 0.81 + 0.14) | **bound** |
| **0.354** | 1 | rotor, e₃×n (0.99) | **bound**; matches the PHY-105 value of ≈0.36 |
| 0.571 | 1 | breathing, r·∇n (0.97) | above gap: a quasi-bound resonance, 70% of weight at r<3 |
| 0.693 | 2 | isorotation about x/y (0.41 + 0.39) | above gap: resonance, 50% at r<3 |
| 0.890, 0.916(×2), 0.974, 0.981, 0.983, 0.996(×2), 1.059 | – | no generator overlap; 35–47% of weight at r>4 | box-quantised continuum (ARTEFACT) |

**Honest headline.** Only **two** genuine internal vibrations sit below the gap: the tilt doublet at 0.181 and the rotor at 0.354. Breathing and transverse isorotation are resonances embedded in the continuum. Everything above about 0.85 is box modes, which carry no physical meaning on their own. So the knot does not carry a rich internal "harmonic ladder". It has a handful of collective modes, and then the continuum takes over.

## Ratio tests with a look-elsewhere baseline (FITTED/statistical)

- **All 11 distinct frequencies.** 6 pair ratios fall within 1% of {2, 3, 4, p/q with q≤4, φ, φ²}. Uniform random spectra with the same count and range give a mean of **8.9** such matches. P(≥6) = 0.89, so this is **no evidence** of harmonic, simple-ratio or golden structure. Sum resonances within 2%: 4 found against a random mean of 8.6 (P = 0.91).
- **Bound modes plus the two resonances (ω<0.75).** The only match is breathing/rotor = 0.571/0.354 = 1.612 ≈ φ (0.4% off). The random baseline gives ≥1 such match with P = 0.67. Given that, plus the fact that 0.571 is a box- and grid-dependent resonance, this is **not significant**. We flag it but do not claim it.
- **Rotor/tilt ratio = 1.955**, which is within 2.2% of 2:1. Two random bound frequencies in [0.1, gap] land this close to some listed target with P = 0.37. So this is **not significant as numerology**. It does matter dynamically, though (see below).

## Resonance conditions (DERIVED from the numbers above)

1. **2ω_tilt = 0.362 ≈ ω_rotor = 0.354 (2.3% detuned).** Symmetry allows this: the tilt doublet carries m=±1 about the axis, so the product of an m=+1 and an m=−1 tilt has an m=0 part, which can couple to the m=0 rotor. A strongly excited rotor can therefore parametrically pump the tilt (and the reverse). This is a candidate internal channel through which rotor energy leaks into wobble. UNVERIFIED dynamically; it is a prediction to check with a drive run.
2. **2ω_rotor = 0.708 > gap.** The rotor's second harmonic sits in the magnon continuum. A quadratic coupling therefore radiates at 2ω, matching the second-harmonic flux seen in PHY-109 and Dan's "waste wavelength" picture. It also sits close to the 0.693 isorotation resonance, but that resonance's position depends on the box.
3. **The drive sweeps through the spectrum.** The PHY-87/109 frame rate ramps Ω from 0 to 0.8, so it passes ω_tilt = 0.181, ω_rotor = 0.354 and the gap 0.433. Above Ω ≈ 0.433 the co-rotating frame itself can shed magnons. ASSUMED interpretation; not tested here.

## Caveats

- Single grid (h=0.2) and a small box (±5). The above-gap entries depend on the box. Translation modes at 0.03–0.05 show the size of the lattice artefact, about 0.03–0.05 in ω, which is comparable to the 2% detunings above. **The 2:1 tilt/rotor near-coincidence is therefore within the discretisation error.** A finer grid could move it either way.
- The finite-difference Hessian uses ε=1e-4. The residual gradient of the base state is about 3e-3 (max). Both are small next to the reported λ values.
- PRELIMINARY. No τ_c paper edits.
