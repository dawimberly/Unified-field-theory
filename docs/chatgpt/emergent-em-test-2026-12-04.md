> **SEE ERRATA (review 4):** [errata-claude-review-4-2026-12-08.md](errata-claude-review-4-2026-12-08.md) (Claude review 4, PHY-142, 2026-12-08). **Emergent EM: SOUND WITH CORRECTIONS.** Numerical validation of known results in assumed models; e² = 38.5 vs 39.48, the 2.014 ratio and the exact E×B drift are tautological given the setup; no constant is derived.

# Does the superfluid's own motion produce electromagnetism? (2026-12-04, PHY-68)

Script: [physics/emergent_em_test.py](physics/emergent_em_test.py); aggregator: [physics/emergent_em_report.py](physics/emergent_em_report.py). Checkpoints and `summary.json` are in `/tmp/em` and are not committed. The commands to regenerate them are at the end.

**Question (Dan, 2026-12-04):** is this moving toward unification? The deciding test was whether the fluid's own motion, with no field added by hand, produces electromagnetism.

**Model (ASSUMED):** defocusing Gross–Pitaevskii (GP), i∂ₜψ = −½∇²ψ + g(|ψ|²−1)ψ.
- Units: ħ = m = n₀ = 1 and g = ½. That gives healing length ξ = ħ/√(2mgn₀) = 1, sound speed c_s = √g = 0.7071 and circulation quantum κ = 2π. This is the Roberts–Grant / Zuccher–Caliari normalization, so their ring formula applies directly.
- Numerics: periodic boxes, split-step Fourier, complex128 in 2D and complex64 in 3D.
- **No tuning.** Every fit is a fit to simulation output (labelled DERIVED-fit). None feeds back into a parameter.

## Verdict

**Partly.** The fluid does make a real, quantitative analog of electrostatics in 2D, but it is not Maxwell electromagnetism in 3D.

- **It passes:** in 2D, quantized vortices are charges with a log (2D Coulomb) interaction. The charge is set by the circulation quantum, and charge quantization is exact. A vortex in a background flow drifts exactly like a charge in crossed E and B fields, and a vortex–antivortex pair annihilates into phonons ("radiation").
- **It fails:**
  - In 3D the defects are lines, not points. Their kinematics are magnetostatics-like (Biot–Savart rings), but there are no point charges and no 1/r² force. The dual gauge field is a 2-form (Kalb–Ramond), not Maxwell's 1-form.
  - The only massless mode is one longitudinal phonon. There is no transverse mode with 2 polarizations, so there is no photon.
  - The analog coupling is not a pure number. It is set by the gas parameter, a free dial, and it is strongly coupled exactly where GP is valid.

So the scalar superfluid gives gravity-like analog geometry and 2D electrostatics-like vortex physics. **Real electromagnetism needs extra structure**: a medium with transverse rigidity, or a condensate of strings (string-net), as below. This is an honest negative for the bare scalar superfluid. It is not a negative for every superfluid-like vacuum.

## 1. 2D vortex–charge duality

**CITED (fetched 2026-12-04):**
- Senthil–Son–Wang–Xu, arXiv:1810.05174, eqs. (14)–(15): the 2+1d superfluid L = (K/2)(∂θ)² is exactly dual to a free Maxwell photon in 2+1d, with **e² = 4π²K**.
- Beekman et al., arXiv:1603.04254, §2.2: "Vortices in a 2+1D superfluid are identical to a gas of charged particles, interacting by the electromagnetic-like dual gauge fields b_λ."
- Franz, cond-mat/0607310 (abstract and intro), on Lee–Fisher duality: the bosons map to a fictitious superconductor "in an external magnetic field whose flux in the temporal direction is proportional to the density of the original bosons".

In GP units K = n₀ħ²/m = 1, so the predicted charge is **e² = 4π² = 39.48** (DERIVED from the CITED formula). Point-vortex theory then gives E_int = −(e²/2π) s₁s₂ ln d = −2π s₁s₂ ln d (DERIVED).

### 1a. Pair energy vs separation

Method: constrained minimum of the GP energy with the phase pinned to the point-vortex phase (ASSUMED constraint). The amplitude is relaxed, inside a disk of R_b = 64. Separations d = 4–24.

| quantity | expected | h = 0.5 | h = 0.25 |
|---|---|---|---|
| control: no vortex, E | 0 | 0.0 | 0.0 |
| single vortex, dE/d ln R_b (s=1) | π = 3.1416 | 3.1407 | 3.1397 |
| single vortex, dE/d ln R_b (s=2) | 4π = 12.566 | 12.548 | 12.544 |
| (+1,−1) local slope dE/d ln d, d = 16→24 | +2π = 6.283 | 6.127 | 6.128 |
| (+1,+1) local slope, d = 16→24 | −2π = −6.283 | −6.076 | −6.075 |
| (+2,−1) local slope, d = 16→24 | +4π = 12.566 | 12.341 | 12.344 |
| (+2,+1) local slope, d = 16→24 | −4π = −12.566 | −11.859 | −11.856 |

All values are DERIVED. Notes on the table:
- **Grid convergence:** h = 0.5 and h = 0.25 agree to ≤ 0.1 %.
- **Approach to the asymptote:** the local slopes approach ±2π s₁s₂ as d grows. For example, (+1,+1) goes −4.10, −5.08, −5.60, −5.90, −6.08 over d = 4→24. At d = 16–24 they sit within 2–6 % of the asymptote. The residual comes from core overlap at small d and the finite disk at large d.
- **Signs:** opposite charges attract in energy and like charges repel, as in 2D electrostatics.
- **Charge set by circulation:** the slope ratio (+2,−1)/(+1,−1) is 2.014, against 2 for charge ∝ circulation (DERIVED).
- **Coupling:** e² from the (+1,−1) slope is 2π × 6.128 = 38.5, vs 39.48 predicted (−2.5 %, DERIVED).

### 1b. Dynamics: Magnus = Lorentz, and like vs opposite sign

Real-time GP in a periodic box, L = 160. Vortex velocities come from plaquette winding plus a bilinear zero of ψ. The comparison is the periodic point-vortex velocity (DERIVED).

| run | GP / point-vortex prediction, h = 0.5 | h = 0.25 |
|---|---|---|
| dipole d = 8, speed | 0.9988 | 0.99996 |
| dipole d = 12, speed | 0.9851 | 0.9855 |
| background flow ∥ (v_b = 0.0785), Δv/v_b | 0.9997 | 1.00001 |
| background flow ⊥, Δv/v_b | 0.9994 | 0.99998 |
| like pair d = 8, rotation rate Ω | 0.923 | 0.922 |
| like pair d = 12 / 16, Ω (h = 0.5 only) | 0.957 / 0.972 | — |

All values are DERIVED. What the runs show:

- **E×B drift is exact.** A vortex is carried by an imposed flow with Δv = v_b. The off-axis component is < 3×10⁻⁶. In dual language the superflow is the electric field and the density is the magnetic field (CITED, Franz/Lee–Fisher). The vortex is a **massless charge in a strong B**: its drift velocity is E×B/B². This is also just Kelvin/Helmholtz kinematics, so it passes "for free".
- **First-order dynamics (honest difference from Maxwell–Newton charges):**
  - Opposite charges do *not* accelerate toward each other. The dipole translates at fixed separation: 7.88 → 7.63 over t = 40, a slow 3 % shrink from sound emission.
  - Like charges do *not* fly apart. They orbit at fixed separation, with a drift of −0.01 at d = 8.
  - In other words, a force produces a velocity perpendicular to it (Magnus), not an acceleration. Vortices have no Newtonian inertia here, so they behave like charges confined to the lowest Landau level.
- **The like-pair Ω deficit** is −8 % at d = 8, −4 % at d = 12 and −3 % at d = 16. It shrinks with d and is grid-independent, so it is a finite-core/compressibility correction, not a failure. It is UNVERIFIED against a literature value, because I did not fetch one.

### 1c. Annihilation → phonons ("radiation")

The energies are a Helmholtz split of √n·v into incompressible (vortex) and compressible (sound) kinetic energy, plus quantum-pressure and interaction terms (DERIVED).

| run (h = 0.25) | vortices at t = 0 → 5 → 60 | E_inc start → end | E_comp start → end |
|---|---|---|---|
| dipole d = 1.6 | 2 → 0 → 0 | 1.48 → 0.07 | 0.19 → 3.43 |
| dipole d = 2.4 | 2 → 0 → 0 | 2.97 → 0.32 | 0.17 → 4.20 |
| control dipole d = 8 | 2 → 2 → 2 | 10.43 → 10.27 | 0.03 → 0.31 |
| control, no vortex | 0 | 0 → 0 | 0 → 0 |

All values are DERIVED. What the runs show:
- Close pairs annihilate within t < 5, and 89–95 % of the vortex (incompressible) energy ends up as sound. This is the "pair annihilation into radiation" analog.
- The radiation is **longitudinal sound**, not transverse light (see §3).
- **Caveat (UNVERIFIED):** the energy bookkeeping for the overlapping-core imprint is accurate only to about 10 %. The d = 1.6 total goes from 6.63 to 7.22, while the d = 8 control conserves its total to 10⁻⁴. The h = 0.5 and h = 0.25 residual E_inc differ (0.04 vs 0.32 at d = 2.4).

## 2. 3D: vortex lines, rings and the Kalb–Ramond dual

**CITED:**
- Franz, cond-mat/0607310: the 3+1d dual of a superfluid is "a theory of bosonic strings interacting through a Kalb-Ramond rank-2 tensorial gauge field". Vortex loops "can no longer be thought of as particles".
- Roberts & Grant 1971 (J. Phys. A 4, 55; abstract fetched via IOP/DOI) and Zuccher & Caliari 2021 (J. Phys. A 54, 015301; PDF fetched): the large-ring GP velocity is **U = (κ/4πR)[ln(8R/ξ) − 0.615]**. In these units that is U = [ln 8R − 0.615]/(2R).

### 2a. Ring self-velocity

Box L = 64, ring imprinted with the exact solid-angle phase. U is fitted over t = 4–16 (DERIVED-fit).

| R (imprint) | h | R measured | U_GP | U_RG(R_meas) | ratio | ratio with box counterflow −2π·πR²/L³ |
|---|---|---|---|---|---|---|
| 4 | 0.5 | 3.41 | 0.373 | 0.394 | 0.946 | 0.948 |
| 6 | 0.5 | 5.53 | 0.274 | 0.287 | 0.956 | 0.964 |
| 6 | 0.4 | 5.55 | 0.273 | 0.286 | 0.953 | 0.961 |
| 8 | 0.5 | 7.62 | 0.218 | 0.229 | 0.950 | 0.968 |
| 10 | 0.5 | 9.66 | 0.191 | 0.193 | 0.989 | 1.027 |
| 10 | 0.4 | 9.67 | 0.192 | 0.193 | 0.995 | 1.033 |

All values are DERIVED. The ratio column uses the CITED U_RG.
- The ratios are 0.95–0.995, and the two grids agree to ≤ 0.6 %.
- **Box counterflow:** with zero net phase winding, a periodic box carries a counterflow −κπR²/L³ (DERIVED). It brackets the result: the truth for an isolated ring lies between the two ratio columns.
- **Ring shrinkage:** rings shrink by 0.2–0.3 ξ over the run, from sound left by the imprint.
- **Conclusion:** a vortex ring moves under its own Biot–Savart field, just as a current loop's field obeys Biot–Savart. This is the "magnetostatics" analogy, and it works at the 1–5 % level.

### 2b. Far field on the axis

I took the divergence-free part of the current, which removes longitudinal sound, along the ring axis at t = 8. I compared it with the Biot–Savart on-axis field κR²/[2(R²+z²)^{3/2}], including z-images and the box counterflow.

| run | median relative error, 6 ≤ \|z\| ≤ 20 | median relative error, 12 ≤ \|z\| ≤ 20 | log–log slope, GP / BS on the same points |
|---|---|---|---|
| R=10, h=0.5 | 10 % | 18 % | −1.61 / −1.83 |
| R=10, h=0.4 | 9 % | 14 % | −1.56 / −1.82 |
| R=8, h=0.5 | 12 % | 35 % | −2.45 / −2.13 |

All values are DERIVED. Near the ring the field is the current-loop (magnetic-dipole) field to about 10 %. Farther out, the small signal is contaminated by residual nonlinear sound and box images. The box is too small to resolve the 1/z³ asymptote cleanly; that part is UNVERIFIED at large z.

### 2c. Ring–ring interaction (leapfrog) vs a Biot–Savart filament model

Setup: two coaxial rings with R = 5 and Δz = 4. The comparison model is axisymmetric: Roberts–Grant self-velocity (CITED) plus full Biot–Savart mutual induction (DERIVED).

**h = 0.5 (t ≤ 60):**
- **Early agreement:** for t ≤ 5, |ΔR| ≤ 0.50 and |Δz| ≤ 0.43. The sense is right: the trailing ring contracts and speeds up, and the leading ring expands.
- **Divergence afterwards:**
  - In the filament model, ring R stays within 3.09–6.08, with passes at t = 11.2, 33.0 and 54.8.
  - In GP, the leading ring never exceeds R = 5.21. The trailing ring shrinks to R ≈ 0.9–1.6 ξ, where its speed nears the Jones–Roberts limit, and passes through the leading ring somewhere in t = 16–37.5. The tracker lost the cores in that window. There is a second order change at t ≈ 55.5–56.
- **h = 0.4 (partial, t ≤ 16):** same early behaviour (|ΔR| ≤ 0.64 at t ≤ 5) and no pass by t = 16, consistent with h = 0.5.
- **Reading:** the Biot–Savart "magnetostatic" kinematics holds while the rings are large compared with ξ. It breaks when one ring shrinks to a few ξ, through compressibility and sound radiation. This is ordinary GP physics, but it means the "magnetostatics" is only an approximation.

### What 3D does and doesn't give

- **No point charges (DERIVED, topological):** a U(1) phase in 3D supports only line defects. A closed vortex loop carries no net "charge", because its far field is a dipole. So there is **no 1/r² Coulomb force** between point sources.
- **Kalb–Ramond strings, not Maxwell charges (CITED, Franz):** vortex lines are strings coupled to a 2-form gauge field.
- **Wrong sign for magnetostatics:** the vortex–current analogy is kinematic (Biot–Savart). Parallel vortex lines co-rotate under Magnus forces; they do not attract like parallel currents.
- **So 3D gives:** a magnetostatics-like kinematics of closed current loops, i.e. magnetic dipoles without monopoles, and no electrostatics.

## 3. Photon test: excitation spectrum and polarizations

Setup: 3D box with L = 32, h = 0.5, seeded with complex white noise of amplitude ε. The run lasts T = 200 with frequency resolution dω = 0.031.
- **Spectrum:** the measured peaks match Bogoliubov ω = √[k²/2(k²/2 + 2g)] (DERIVED, standard) for all 14 wavevectors k = 0.196–2.75. The maximum |Δω| is 0.015, below the resolution 0.031. The spectrum is phonon-like, ω → c_s k, at small k.
- **Polarizations:** there is exactly **one** positive-frequency peak per k at both ε = 10⁻³ and 10⁻² (n_peaks = 1 for 14/14 k). Algebraically, the Bogoliubov problem is 2×2 per k, which gives one branch (±ω), i.e. **1 polarization, longitudinal** (DERIVED).
- **Transverse current:** for |k| < 1, the ratio of transverse to longitudinal current power is 6.95×10⁻⁵ at ε = 10⁻³ and 6.93×10⁻³ at ε = 10⁻². The ratio grows **×99.6** for ε ×10 (DERIVED). So the transverse current is purely second order (∇δn × ∇δθ). There is **no linear transverse mode at all**.
- **Verdict: no photon.** Light has 2 transverse polarizations; the scalar superfluid has 1 longitudinal one. This is the old aether problem: a fluid cannot shear.

**What extra structure would give 2 transverse massless modes (CITED, fetched 2026-12-04):**
- **An elastic, solid-like medium.** Beekman et al. 1603.04254 map crystal phonons onto gauge bosons ("stress photons"), with dislocations as their sources. When the solid melts into a liquid crystal, "the shear sector of the gauge bosons becomes massive". So transverse gauge modes need shear rigidity, which a superfluid lacks. A crystal also has 3 phonon branches, not 2 (Levin–Wen, cond-mat/0407140, §VI).
- **A string-net condensate.** Levin–Wen cond-mat/0407140: "strings can only vibrate in two transverse directions … So string vibrations can only produce excitations with two modes". Fluctuations of condensed strings are U(1) gauge bosons ("artificial photons"), and string ends are charges. Their example lattice models (pyrochlore and cubic spin models) have gapless artificial photons. **This is the closest match to "vortex lines as strings"**: what is needed is a *condensate of strings*, not a superfluid containing a few strings.
- **A vortex lattice (rotating superfluid) is not enough.** Baym cond-mat/0305294 finds that Tkachenko modes go from linear to quadratic in k at rapid rotation; there is one such in-plane mode plus a gapped inertial mode (≥ 2Ω). The lattice does give a transverse elastic mode, but not two degenerate, isotropic, massless ones.

## 4. Charge quantization and a fine-structure-like constant

- **Charge quantization: YES, exact (DERIVED).** Single-valuedness of ψ forces circulation = κ × integer. The numerics confirm that the charge scales with winding: the slope ratio is 2.014 for s = 2 vs 1, and every detected plaquette winding is ±1.
- **Coupling: NOT a pure number fixed by the model; it is a free dial (DERIVED).**
  - The classical GP equation is scale-free, so it fixes e² = 4π²K in units of ħ²n₀/m only. Turning that into a dimensionless strength against ħc_s brings in the interaction parameter, which the field equation cannot see.
  - 2D definition (ASSUMED): α_v ≡ (e²/2π)/(mc_s²) = 2πħ²/(mg) = 2π/g̃. For g̃ = 0.01, 0.1 and 1, α_v = 628, 62.8 and 6.28.
  - 3D definition (ASSUMED): α_v ≡ (e²/2π)ξ/(mc_s²) = 4πn₀ξ³ = 0.0997 (n₀a³)^{−1/2}. For n₀a³ = 10⁻⁶, 10⁻⁴ and 10⁻², α_v = 99.7, 9.97 and 1.00.
  - In the dilute (GP-valid) regime the dual charge is **strongly** coupled (α_v ≫ 1), the opposite of electromagnetism's weak 1/137.
  - For reference only (not fitted; CITED NIST CODATA α⁻¹ = 137.035999177): α_v = 1/137 would need g̃ ≈ 861 in 2D or n₀a³ ≈ 187 in 3D. Both are far outside any dilute-gas or GP regime, so a match there would be meaningless.
  - Other O(1) choices of definition shift these numbers. They do not change the scaling: the coupling is set by a free gas parameter.

## Controls and convergence

- **Controls:**
  - No-vortex runs give E = 0 (static) and zero energy in every channel (dynamic).
  - The single-vortex ln R_b slopes come out π and 4π.
  - The d = 8 dipole conserves its energy to 10⁻⁴.
  - The 3D noise spectrum uses two amplitudes to separate linear from nonlinear behaviour.
- **Two-grid checks:**
  - 2D statics h = 0.5/0.25: ≤ 0.1 %.
  - 2D dynamics h = 0.5/0.25: dipole speeds within 0.1 %, Ω within 0.2 %.
  - 3D rings h = 0.5/0.4: U within 0.6 %. On-axis field: 10 % → 9 % median error.
  - Leapfrog h = 0.5/0.4: early-time deviations of the same size; h = 0.4 is a partial run.
  - The Bogoliubov spectrum is single-grid, which is exact for linear modes on a spectral grid. Its error is below the frequency resolution.
- **Not done:**
  - A 2-box-size check for the 3D counterflow correction. The result is reported bracketed instead.
  - A self-consistent leapfrog beyond t ≈ 16, because the tracker lost the cores during the pass.

## What this means for the unification question

- **What the fluid gives on its own:**
  - Gravity-like analog geometry (earlier docs).
  - 2D Coulomb charges with exact quantization.
  - E×B-like drift.
  - Pair annihilation into waves.
  - 3D magnetostatics-like kinematics of closed loops.
- **What it does not give:**
  - Point charges in 3D.
  - A 1/r² force.
  - A photon (two transverse polarizations).
  - A fixed coupling constant.
- **The missing ingredient is identifiable:** transverse rigidity, or a condensate of strings. The vortex lines Dan's fluid already has are the right kind of object (strings, per Franz). They would have to *condense into a string-net* (Levin–Wen) for their fluctuations to become a 2-polarization photon, with string ends as charges. That is a different phase of the medium from the superfluid used so far.

**Next test (proposed):** a lattice U(1) string-net / quantum-rotor model in the Levin–Wen sense, e.g. a compact U(1) lattice gauge model in its Coulomb phase as the "condensed vortex-string" phase of the fluid. Measure:
1. the number of gapless transverse modes (expect 2);
2. the static potential between string ends (expect 1/r in 3D);
3. whether the emergent coupling is fixed or tunable.

Alternatively, add shear rigidity (a supersolid-like term) to the GP model and count the transverse branches.

## Regenerate

```
cd docs/chatgpt/physics
python3 emergent_em_test.py pair2d --h 0.5 ; python3 emergent_em_test.py pair2d --h 0.25
python3 emergent_em_test.py dyn2d --h 0.5 ; python3 emergent_em_test.py dyn2d --h 0.25
for R in 4 6 8 10; do python3 emergent_em_test.py ring3d --h 0.5 --R $R; done
python3 emergent_em_test.py ring3d --h 0.4 --R 6 ; python3 emergent_em_test.py ring3d --h 0.4 --R 10
python3 emergent_em_test.py leap3d --h 0.5 ; python3 emergent_em_test.py leap3d --h 0.4
python3 emergent_em_test.py spec3d --eps 0.001 ; python3 emergent_em_test.py spec3d --eps 0.01
python3 emergent_em_report.py      # writes /tmp/em/summary.json
```

## Sources fetched this session (2026-12-04)

- T. Senthil, D. T. Son, C. Wang, C. Xu, *Duality between (2+1)d quantum critical points*, arXiv:1810.05174: superfluid ↔ Maxwell duality, e² = 4π²K.
- A. J. Beekman et al., *Dual gauge field theory of quantum liquid crystals in two dimensions*, arXiv:1603.04254: vortex Coulomb gas; stress photons; the shear sector becomes massive in liquids.
- M. Franz, *Vortex-boson duality in four space-time dimensions*, arXiv:cond-mat/0607310 (EPL 2007): Kalb–Ramond strings; Lee–Fisher density ↔ magnetic flux.
- M. Levin, X.-G. Wen, *Photons and electrons as emergent phenomena*, arXiv:cond-mat/0407140 (RMP 2005): string-net condensation; two transverse string modes; artificial photons.
- G. Baym, *Tkachenko modes of vortex lattices in rapidly rotating BECs*, arXiv:cond-mat/0305294: Tkachenko modes go from linear to quadratic in k.
- P. H. Roberts, J. Grant, J. Phys. A 4, 55 (1971), abstract (doi:10.1088/0305-4470/4/1/009); S. Zuccher, M. Caliari, J. Phys. A 54, 015301 (2021), PDF: U = (κ/4πR)[ln(8R/ξ) − 0.615].
- NIST CODATA, inverse fine-structure constant 137.035 999 177(21): reference only, not fitted.
