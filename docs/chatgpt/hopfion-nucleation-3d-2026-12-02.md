# 3D hopfion nucleation from fluctuation pile-ups (2026-12-02)

Script: [physics/hopfion_nucleation_3d.py](physics/hopfion_nucleation_3d.py) (numpy only, fixed seeds). Labels: **DERIVED**, **ASSUMED**, **CITED** (fetched this session from arXiv and from Sutcliffe 0705.1468), **FITTED**, **UNVERIFIED**. Grid sizes, spectra, amplitudes and seeds were fixed before the production runs. Nothing was tuned to make a hopfion appear. The cone-gate stage finished after the first commit and is included below.

Context: Dan's picture (Tasks 1–2) is that a rogue pile-up of fluctuations in a separate 4th-dimensional fluid layer can be captured by a knot lock into a particle. Task 2 showed that a 1D φ⁴ lock does exactly that (identical kinks at E = 0.6663 vs M = 2/3). This test asks the 3D question: do random pile-ups in the Faddeev–Skyrme model lock into hopfions with Hopf charge Q_H ≠ 0, and does Dan's angle-cone gate change the rate?

## Plain summary

We built a small 3D computer version of the standard Faddeev–Skyrme “knot” model and first checked that it can hold a known one-twist hopfion. That check passed: after a gentle relaxation the knot kept charge exactly 1 and its energy came out within about one percent of the published value. Then we started from empty space plus random ripples, at several strengths and two kinds of ripple spectrum, and let the same relaxation run. In 96 trials, not a single lasting knot formed. The initial twist sometimes looked sizable, but it always unwound before the first checkpoint, leaving either empty space or a few un-twisted lumps whose energy is not a hopfion. As a control, we planted a real hopfion into the same ripples: even a modest ripple was enough for that planted knot to unwind too. So this run does not show random pile-ups tying themselves into hopfions, and it also shows that the hopfion’s “basin” under this cooling is small — a nucleated knot would not automatically have been kept. A different protocol, a genuine Kibble-style quench in which the field is first randomized over the whole sphere and then cooled, is the fairer comparison to published texture rates and is the natural next test. The angle-cone sweep finished after the first write-up: a narrow cone does cut the *initial* twist when it also removes power, in the same direction as the earlier exp(−A²/(2fσ²)) gate, but no lasting knot formed at any angle — including the wide-open 90° cone — so the gate could not be tested as a change in nucleation *rate*.

## Sources (fetched this session)

- **Skyrme–Faddeev energy** (Sutcliffe, [arXiv:0705.1468](https://arxiv.org/abs/0705.1468), eq. 2.1, Table 1): E = 1/(32π²√2) ∫ [∂_iφ·∂_iφ + ½(∂_iφ×∂_jφ)·(∂_iφ×∂_jφ)] d³x, with φ → e₃ at infinity. Published E(Q=1, A_{1,1}) = 1.204, obtained with Δx = 0.1 on a (151)³ grid and Dirichlet φ = e₃ on the boundary. Sutcliffe writes that this “appear[s] to underestimate the energy by an amount of the order of 1%,” and that taken together earlier work “suggest[s] that the charge one soliton has an energy of around E = 1.21.” The proven bound is E ≥ c Q^{3/4} with c = (3/16)^{3/8} ≈ 0.534; Ward conjectures c = 1 (hence the normalization). The A_{1,1} rational-map ansatz and the linear profile f(r) = π(L − r)/L for r ≤ L (otherwise 0) are also from that paper; Sutcliffe used L equal to the half-box, here L = 2.3 (ASSUMED, a scale comparable to the soliton).
- **Hopf charge** (Battye–Sutcliffe, [hep-th/9808129](https://arxiv.org/abs/hep-th/9808129), eq. 2; Sutcliffe eq. 2.2): Q = (1/4π²) ∫ F ∧ A with F = n*ω. The vector form used here (DERIVED) takes the *unnormalized* area density b_i = n · (∂_j n × ∂_k n) (cyclic), solves curl a = b in Coulomb gauge by FFT, and uses Whitehead’s integral for the *normalized* area form F/4π, Q = −(1/16π²) ∫ a·b. The overall sign is chosen so the A_{1,1} ansatz gives +1. (Battye–Sutcliffe’s 1/4π² belongs to a differently normalized ω.) Spectral (FFT) derivatives give Q = 1.000 on the unrelaxed ansatz at dx = 0.2, 0.15 and 0.1; central differences gave 0.85, 0.91 and 0.96 and were not used in production.
- **Texture / Kibble rates** (Åminneborg, [astro-ph/9208003](https://arxiv.org/abs/astro-ph/9208003), fetched this session). In three dimensions he finds a true-knot (full cover of S³) probability p_knot = 0.003 and a half-knot probability p_half = 0.066 per minimal region, and after annihilation p_coll ∈ [0.01, 0.04]. He quotes Spergel, Turok, Press and Ryden, Phys. Rev. D 43, 1038 (1990): “the number of unwinding textures per horizon volume per unit time is constant and equal to 0.04 with a relative error of about 50%.” He quotes Borrill, Copeland and Liddle, Phys. Lett. B 258, 310 (1991): “the relative number of collapsing textures to be 0.035, it is said to be an overestimation and having a relative error of about 50%.” Leese and Prokopec, Phys. Rev. D 44, 3749 (1991), and Prokopec, Phys. Lett. B 262, 215 (1991), are cited there as the continuous-approach counting papers; their own numerical intervals were not re-fetched as open PDFs this session and are not quoted. These are rates for *global textures after a phase-transition quench*, not for hopfions nucleated from vacuum noise.
- **Random minimization in this model** (Hietarinta and Salo, Phys. Rev. D 62, 081701(R) (2000); abstract fetched this session): “We started minimization runs on a large set of initial states and found topologically new ground states for the Hopf charges Q=4 and 5.” That is energy minimization from a large set of (already topological) initial states, not vacuum-plus-noise.
- **Laguna–Zurek scaling** (already cited in the 2026-12-02 pile-up note from [gr-qc/9607041](https://arxiv.org/abs/gr-qc/9607041)): in 1D, n ≈ (η/τ_Q)^{1/4}. Our protocol is not a quench through a critical point, so this scaling is not tested here.

## Method (ASSUMED choices, fixed before the production runs)

- Model: static Skyrme–Faddeev O(3) sigma model in Sutcliffe’s units, evolved by arrested Newton flow on S² (kinetic energy removed when the potential rises; CITED Battye–Sutcliffe), with rejected uphill steps and an adaptive time step. Dirichlet n = e₃ on the outer two layers.
- Energy: forward differences for the quadratic term. The Skyrme term is a four-corner average of |∂_i n × ∂_j n|² (forward and backward differences in each pair of directions). Central differences, and forward-only differences, both let the Q=1 soliton unwind through grid-scale modes those stencils do not see: the lattice E₄ fell while an independent spectral E₄ rose by a factor of about five. The corner average closed that loophole. A finite-difference gradient check then matched to all reported digits.
- Grids: validation on 48³ (dx = 0.2, box ±4.8), 64³ (dx = 0.15, box ±4.8), 80³ (dx = 0.15, box ±6.0) and 96³ (dx = 0.125, box ±6.0), 700 steps, initial dt = 0.1 dx. Nucleation and injection on 48³ only. Box volume V = 9.6³ = 884.7.
- Noise: n = normalize(e₃ + σ · taper · v), with v a unit-rms Gaussian random field (two spectra: Gaussian P ∝ exp(−k²/(2k₀²)) and a narrow shell around k₀, width 0.15 k₀). k₀ = 1 and 2 (ASSUMED, so 2π/k₀ = 6.3 and 3.1, comparable to the hopfion size). A 1.5-unit taper (ASSUMED) sends the field to the vacuum at the boundary. σ ∈ {0.5, 1, 2, 4}, eight seeds per (spectrum, k₀, σ) cell.
- Survival cut: |Q| > 0.5 after 600 steps, compared with the validated E(Q=1) ≈ 1.21.
- Injection control: the same validated A_{1,1} hopfion plus the same noise, then the same flow (k₀ = 1 and 2; σ = 0.5, 1, 2; two seeds).

## Results

### 1. Validation passed (DERIVED vs CITED)

Relaxation of the A_{1,1} rational-map ansatz, linear profile with L = 2.3. Q is the spectral Whitehead integral. “Spectral E” is the same energy functional with FFT derivatives, an independent check for grid-scale junk.

| N³ | dx | box | initial E, Q | relaxed E (E₂ + E₄) | spectral E | Q | E / 1.204 | wall time |
|---|---|---|---|---|---|---|---|---|
| 48³ | 0.2 | ±4.8 | 1.486, +1.000 | 1.2107 (0.536+0.675) | 1.2561 | +1.000 | 1.006 | 53 s |
| 64³ | 0.15 | ±4.8 | 1.498, +1.000 | 1.2277 (0.564+0.664) | 1.2497 | +1.000 | 1.020 | 149 s |
| 80³ | 0.15 | ±6.0 | 1.498, +1.000 | 1.2179 (0.574+0.644) | 1.2382 | +1.000 | 1.012 | 694 s |
| 96³ | 0.125 | ±6.0 | 1.504, +1.000 | 1.2237 (0.584+0.640) | 1.2372 | +1.000 | 1.016 | 1401 s |

Q stayed at +1.000 at every logged step. Energies sit 0.6–2.0% above Sutcliffe’s 1.204, inside the band he describes as a ~1% underestimate of a true value around 1.21. The lattice–spectral gap shrinks from 3.7% at dx = 0.2 to 1.1% at dx = 0.125. E₂ ≈ E₄ after relaxation, as expected for a Derrick-balanced soliton. This is a pass: the code holds a Q=1 hopfion at the published energy in the same units.

### 2. Nucleation from vacuum noise: no hopfion survivors (DERIVED)

48³, dx = 0.2, 600 steps, eight seeds per cell, 96 runs, 1580 s. A “survivor” is a field with |Q| > 0.5 at the end. None appeared.

| spectrum, k₀ | σ | ⟨E₀⟩ | ⟨b²⟩ | south-pole fraction | ⟨|Q₀|⟩ | final Q (all 8) | final E (selected) | survivors |
|---|---|---|---|---|---|---|---|---|
| Gaussian, 2 | 0.5 | 25.92 | 3.29 | 0.00023 | 0.043 | all 0 | all 0 | 0/8 |
| Gaussian, 2 | 1 | 101.35 | 12.19 | 0.0034 | 0.161 | all 0 | all 0 | 0/8 |
| Gaussian, 2 | 2 | 181.30 | 20.49 | 0.011 | 0.368 | all 0 | all 0 | 0/8 |
| Gaussian, 2 | 4 | 228.07 | 24.54 | 0.021 | 0.566 | all 0 | all 0 | 0/8 |
| Gaussian, 1 | 0.5 | 5.37 | 0.62 | 0.00020 | 0.038 | all 0 | all 0 | 0/8 |
| Gaussian, 1 | 1 | 20.26 | 2.65 | 0.0033 | 0.071 | all 0 | 0.557, 0.562, 0.589, 0, 0, 0, 0.586, 0 | 0/8 |
| Gaussian, 1 | 2 | 34.95 | 4.41 | 0.011 | 0.116 | all 0 | two leftovers 0.559, 0.659; rest ≈ 0 | 0/8 |
| Gaussian, 1 | 4 | 47.45 | 5.52 | 0.019 | 0.124 | all 0 | 1.198, 0.647, 0.870, 1.270, 0.766, 0, 0.807, 1.318 | 0/8 |
| shell, 2 | 0.5 | 7.66 | 1.03 | 0.00021 | 0.009 | all 0 | all 0 | 0/8 |
| shell, 2 | 1 | 31.69 | 4.30 | 0.0034 | 0.086 | all 0 | one leftover 0.628 | 0/8 |
| shell, 2 | 2 | 56.54 | 7.39 | 0.011 | 0.348 | all 0 | all 0 | 0/8 |
| shell, 2 | 4 | 74.38 | 9.05 | 0.021 | 0.214 | all 0 | two leftovers 0.531, 0.561 | 0/8 |

Notes, all DERIVED:

- Initial |Q| can be O(1) at large amplitude (Gaussian k₀ = 2, σ = 4 has Q₀ up to +1.34 and −1.01), but every mid-run log already has |Q| ≲ 0.06, usually ≪ 0.01. The first log is at step 100, flow time 2.0 in these units, so lifetimes are shorter than that interval. The code’s “life” field is therefore not a useful lifetime measurement.
- Leftover energy at the softer spectrum (Gaussian k₀ = 1, especially σ = 4) can sit near the validated E(Q=1) ≈ 1.21, but always with Q ≈ 0. These are not hopfions. They may be slowly dying untwisted lumps; 600 steps may be too short to finish the drain. They do not satisfy the survival cut.
- High “lump” counts (103, 133, 172, 129) occur when the residual energy density is almost uniformly tiny. The connected-component threshold is 5% of the current maximum, so a near-vacuum field is chopped into noise. That is a diagnostic artefact, not a population of solitons.
- Even at σ = 4, only about 2% of the volume has n₃ < −0.9. The field stays near the north-pole vacuum. This is vacuum-plus-noise, not a field randomized over S².

Raw JSON: `/tmp/hopf/nucleation.json` (not in the repo).

### 2b. Injection control: a planted hopfion also unwinds (DERIVED)

The validated Q=1 hopfion was added to the same noise and relaxed with the same flow (12 runs).

| k₀ | σ | seed | Q₀ | E₀ | final Q | final E |
|---|---|---|---|---|---|---|
| 1.0 | 0.5 | 9001 | +0.766 | 7.88 | 0.000 | 0.000 |
| 1.0 | 0.5 | 9002 | +0.511 | 7.40 | 0.000 | 0.000 |
| 1.0 | 1.0 | 9001 | +0.054 | 19.20 | 0.000 | 0.000 |
| 1.0 | 1.0 | 9002 | +0.225 | 19.73 | 0.000 | 0.000 |
| 1.0 | 2.0 | 9001 | −0.086 | 38.20 | 0.000 | 0.000 |
| 1.0 | 2.0 | 9002 | +0.008 | 36.29 | +0.005 | 0.678 |
| 2.0 | 0.5 | 9001 | +0.539 | 28.37 | 0.000 | 0.556 |
| 2.0 | 0.5 | 9002 | +0.321 | 27.90 | 0.000 | 0.000 |
| 2.0 | 1.0 | 9001, 9002 | +0.196, +0.116 | 103, 105 | 0.000, 0.000 | 0.000, 0.000 |
| 2.0 | 2.0 | 9001, 9002 | −0.160, +0.382 | 181, 183 | 0.000, 0.000 | 0.000, 0.000 |

12/12 lost the hopfion. Already at σ = 0.5 the planted charge is pulled down from 1 to 0.32–0.77 before any flow, and the flow finishes the unwind, usually by step 100. Two runs left a Q ≈ 0 residual at E ≈ 0.56–0.68, the same kind of leftover seen in nucleation. This control fails as a “would we have kept a nucleated knot?” test: the basin of the Q=1 soliton under this arrested-Newton flow, starting from ansatz-plus-noise, is small. The nucleation null still means that nothing in this 96-member vacuum-noise ensemble relaxed to a hopfion. It does *not* mean “a hopfion that had formed would have been counted.”

### 3. Angle-cone gate (DERIVED)

Finished after the first commit (64 runs, Gaussian k₀ = 2, σ = 2, 1064 s). Same 48³ grid and flow as nucleation. Two readings: `renorm=False` cuts power (rms² = f, the Task-2 gate); `renorm=True` rescales to unit rms after the cone (geometry only). The double-cone power fractions on this grid are f = 0.0367, 0.141, 0.501, 1.000 at 15°, 30°, 60°, 90°, close to the geometric 1 − cos θ.

| gate | θ | f | ⟨E₀⟩ | ⟨b²⟩ | south | ⟨|Q₀|⟩ | std Q₀ | survivors | leftovers |
|---|---|---|---|---|---|---|---|---|---|
| geometry (renorm=True) | 15° | 0.0367 | 47.75 | 3.52 | 0.0149 | 0.134 | 0.200 | 0/8 | E = 0.653, 0.680 (Q=0) |
| geometry | 30° | 0.141 | 85.91 | 8.67 | 0.0110 | 0.240 | 0.318 | 0/8 | one E = 1.152 (Q=0) |
| geometry | 60° | 0.501 | 162.44 | 18.73 | 0.0122 | 0.364 | 0.470 | 0/8 | none |
| geometry | 90° | 1 | 181.96 | 20.61 | 0.0128 | 0.290 | 0.373 | 0/8 | none |
| power cut (renorm=False) | 15° | 0.0367 | 5.02 | 0.208 | 0.000005 | 0.0098 | 0.015 | 0/8 | none |
| power cut | 30° | 0.141 | 33.50 | 3.38 | 0.0016 | 0.047 | 0.056 | 0/8 | one E = 0.581 (Q=0) |
| power cut | 60° | 0.501 | 131.20 | 15.45 | 0.0076 | 0.308 | 0.315 | 0/8 | none |
| power cut | 90° | 1 | 181.96 | 20.61 | 0.0128 | 0.290 | 0.373 | 0/8 | none |

- **Final charge:** 0/64 survivors. Every mid-run log already has |Q| ≲ 0.04. A narrow cone cannot be shown to change the nucleation *rate*, because the isotropic rate is already zero.
- **Initial twist, power cut (the Task-2 reading):** a narrow cone does suppress twisting. Relative to 90°, ⟨b²⟩ falls to 0.749, 0.164, 0.010 at 60°, 30°, 15°, and ⟨|Q₀|⟩ falls to 0.308, 0.047, 0.010. The south-pole fraction drops from 1.3% to essentially 0 at 15°. That is the same *direction* as the Task-2 law exp(−A²/(2fσ²)), whose 3σ rate ratios vs 90° would be 1.1×10⁻², 1.1×10⁻¹², 5.4×10⁻⁵². Those ratios describe rare threshold crossings, not a second-moment such as ⟨b²⟩, so a point-by-point match is not expected and is not claimed. ⟨b²⟩/⟨b²⟩₉₀ tracks f more nearly than it tracks the exponential.
- **Initial twist, geometry only:** restoring the rms undoes most of the suppression. At 15°, ⟨b²⟩ is still 3.52 vs 20.61 (a factor 5.9, not 10⁵²), ⟨|Q₀|⟩ is 0.134 vs 0.290, and the south-pole fraction stays ~1.5%. Anisotropy alone, at fixed amplitude, is a mild effect.
- Leftovers are again Q=0 energy blobs, including one at E = 1.152 (geometry, 30°), and are not hopfions.

Raw JSON: `/tmp/hopf/cone.json` (not in the repo).

### 4. Kibble–Zurek / texture comparison (CITED vs DERIVED)

The published rates above are for *global textures after a cosmological (or laboratory) quench*, in which the field is randomized over the vacuum manifold in each correlation volume and then cools. Åminneborg’s own 3D numbers, and the Spergel–Turok 0.04 and Borrill 0.035 values he quotes, are all in that setting. They are not a prediction for hopfion nucleation from vacuum-plus-Gaussian-noise.

This run is a different experiment:

- The initial field is the vacuum plus a tapered ripple. Even at σ = 4 only ~2% of the volume approaches the south pole, so the map S³ → S² is not the uniformly random map the Kibble argument uses.
- There is no critical-point quench and no τ_Q, so Laguna–Zurek n ∝ τ_Q^{−1/4} is not tested.
- Hopfions, unlike textures, are stabilized by the Skyrme term. A texture probability is not a hopfion survival probability.
- The injection control shows that this particular cooling, applied to ansatz-plus-noise, does not stay in the Q=1 basin. A Poisson “0/96 ⇒ 95% CL upper bound 3/96 ≈ 0.03 per box of volume 885” would therefore overstate what was measured. The honest statement is: 0 hopfions relaxed out of 96 vacuum-noise draws under this flow.

Hietarinta and Salo *did* find new hopfion ground states by minimizing a large set of initial states, but those starts already carried topology. A fairer next test of Dan’s pile-up-to-knot idea in this model is a Kibble-style quench: draw n randomly on S² (or quench an O(3) linear sigma model through its critical point), then cool with a flow that has been shown to *keep* a planted hopfion in a noisy neighbourhood, and only then count Q_H ≠ 0 survivors per correlation volume.

## Verdict

**Validation passed. Spontaneous hopfion lock from vacuum fluctuations is not seen in this ensemble (0/96), and the same flow unwinds a planted Q=1 hopfion once modest noise is added (12/12). The test does not support “random pile-ups tie into hopfion knots” under this protocol. The hopfion basin is small; a Kibble-style quench with a flow that preserves planted knots is the next test. A narrow cone suppresses initial twist when it also cuts power, but no Q_H survivor appeared at any opening angle.**

## Next tests

1. Show a flow (or a smaller noise amplitude, or a two-stage cool) that *keeps* a planted Q=1 hopfion in a noisy neighbourhood, then repeat nucleation.
2. Kibble-style quench: random maps S³ → S², or an O(3) linear sigma model through T_c, then cool and count Q_H per correlation volume against Åminneborg / Spergel–Turok / Borrill.
3. Longer relaxation of the Q=0 leftovers at Gaussian k₀ = 1, σ = 4, to see whether they drain to vacuum or hide a slow, uncharged metastable lump.
4. A larger box at the validated resolution (dx ≲ 0.15) only after (1) works — more volume is wasted until the detector keeps planted knots.

## Reproducibility

```
python3 docs/chatgpt/physics/hopfion_nucleation_3d.py validate    # ~40 min on 48³–96³
python3 docs/chatgpt/physics/hopfion_nucleation_3d.py nucleation  # ~25 min, 48³, 6 processes
python3 docs/chatgpt/physics/hopfion_nucleation_3d.py inject      # ~10 min
OUTDIR=/tmp/hopf python3 docs/chatgpt/physics/hopfion_nucleation_3d.py cone
```

JSON checkpoints go to `$OUTDIR` (default `/tmp/hopf`): `validation.json`, `nucleation.json`, `injection.json`, `cone.json`. Production numbers in this note come from `/tmp/hopf/validate.log`, `/tmp/hopf/nucleation.json` and `/tmp/hopf/injection.json`.
