> **SEE ERRATA (review 4):** [errata-claude-review-4-2026-12-08.md](errata-claude-review-4-2026-12-08.md) (Claude review 4, PHY-142, 2026-12-08). **Emergent EM: SOUND WITH CORRECTIONS.** Validation of known results in assumed models; polarizations are model-set; no constant (α) is derived.

# Stage 4: keep the fluid vs drop the fluid — head-to-head (PHY-71, 2026-12-04)

- **Scripts:** [physics/fluid_vortex_photon_test.py](physics/fluid_vortex_photon_test.py) (route A), [physics/stringnet_gravity_test.py](physics/stringnet_gravity_test.py) (route B), [physics/fluid_vs_stringnet_report.py](physics/fluid_vs_stringnet_report.py) (report).
- **Raw tables:** [physics/fluid_vs_stringnet_results.txt](physics/fluid_vs_stringnet_results.txt).
- **Checkpoints:** `/tmp/em4` (not committed).

## Verdict (plain)
- **(A) Keep the fluid: the photon cannot come from the condensate's own vortex strings.**
  - In the exact 3+1D dual of a superfluid, sound is a 2-form gauge field b with one polarization (CITED Franz).
  - If the vortex strings condense into a string net, the would-be 2-polarization photon is **eaten by b**: all 3 modes become massive with gap √α·M (DERIVED, exact spectra).
  - The gap closes only when α (∝ n_s/m) → 0. At that point the sound speed √(αβ) is also 0, so the superfluid is gone.
  - No regime has a gapless photon and a gapless phonon at the same time. Franz's Higgs mechanism is generic, not a corner case.
  - Even where a photon-like branch exists, its speed √(U·M²) and the sound speed √(αβ) come from independent parameters. The ratio is free and structure does not fix it.
  - The 2D vortex-lattice simulation confirms the fluid side. On both sizes the vortex network gaps sound at the inertial frequency, 0.0498 vs 2Ω = 0.0503–0.0505 (FITTED vs DERIVED). Its only soft mode is the single, elliptically polarized Tkachenko mode, which matches Baym's formula to 0.96–1.02 at the lowest k with a sub-linear dispersion. That is not a photon (see A2).
- **(B) Drop the fluid: this gives a real photon and Coulomb charges (stage 2), but no gravity.**
  - There is no universal metric:
    - Electric charges respond only to ε. Monopoles respond only to κ. Light responds to κ/ε.
    - Magnetic-field energy slows light: c_∥ = 0.940 c₀ for one polarization and 1.000 for the other, i.e. birefringent.
    - Electric-field energy of the same density does not slow light at all (1.0000).
    - The only self-sourced "lensing" is around monopoles, falling as r⁻⁴·³ (continuum r⁻⁴), not as 1/r.
  - Spin-2 needs an extra rank-2 U(1) tensor field. I reproduced Pretko's catalogue exactly (5/4/3/2 gapless modes; linear/linear/quadratic/cubic).
    - Exactly-2 helicity ±2 modes come out only with ω ∝ k³, the Gu–Wen L-type model.
    - Linear dispersion always brings extra helicity-1 (and 0) modes moving at different speeds.
    - Their charges are fractons, coupled to "rank-2 charge" rather than to energy. There is no equivalence principle.
  - The rank-2 sector evades Weinberg–Witten only by lacking Lorentz invariance (and, per Pretko, by fractonic charges having no momentum eigenstates).
- **Which route is closer? Drop the fluid (B).** It keeps a massless 2-polarization photon with Coulomb's law, and gravity-like spin-2 modes can at least exist in that family.
  - The fluid route loses the photon outright, and the one structural relation it gains (photon gap = c_s·M/√β) is the wrong kind: it forces the photon to be massive whenever sound exists.
  - **Free dials, honestly counted:**
    - A: α, β, U, M² (4), with no gapless photon.
    - B: c_γ (κ/ε), α (from β), plus a separate rank-2 stiffness and speed, and the Newton constant is not determined at all.
  - **Neither route gives one medium producing both light and gravity.** What is missing in B:
    - a rank-2 sector whose Gauss-law charge **is** the energy density (universal coupling);
    - exactly 2 linear helicity-±2 modes;
    - a common light cone for photon and graviton enforced by a symmetry;
    - a mechanism for the 1/r potential.

## Sources fetched this session (CITED)
- **Weinberg–Witten**, "Limits on massless particles", Phys. Lett. B 96, 59 (1980). Text fetched via Wikipedia ("Weinberg–Witten theorem") and the Loebbert essay (Ann. Phys. (Berlin) 17, 803 (2008)). A 3+1D QFT with a Poincaré-covariant conserved stress tensor admits no massless particles with |h| > 1, and no |h| > ½ particles carrying a Lorentz-covariant conserved current. Analogue/acoustic-metric theories evade it by not being Lorentz covariant.
- **Gu & Wen**, arXiv:0907.1203 (Nucl. Phys. B 863, 90). In the L-type qubit model, gapless helicity ±2 modes are the only low-energy excitations, with ε_k ∝ |k|³. For the N-type model a linear ω ∝ k is *argued*, but "there is no reliable approach".
- **C. Xu**, cond-mat/0602443 (and PRB 74, 224433). A boson model on an fcc lattice with graviton-like polarizations, but a soft ω ∼ k² dispersion.
- **Pretko**, arXiv:1606.08857: the four rank-2 U(1) theories. Vector charge: 3 polarizations, quadratic. Traceless vector: 2, cubic. Traceless scalar: 4, linear. Scalar charge: 5, linear. Charges are fractons or subdimensional.
- **Pretko**, arXiv:1702.07613. Fractons in the scalar-charge theory attract (a gravity-like force, generically short-ranged; 1/r only "under certain conditions"). Weinberg–Witten is circumvented by non-Lorentz invariance, a graviton that carries no charge in the linear model, and the absence of asymptotic momentum eigenstates for fractons.
- **Rasmussen–You–Xu**, arXiv:1601.08235: stable algebraic Bose liquids with graviton-like modes; dispersions ω ∼ k, k², …, k⁵ in the family.
- **Franz**, cond-mat/0607310. The dual of a 3+1D superfluid is bosonic strings coupled to a Kalb–Ramond 2-form; "string condensation produces Higgs mass for the gauge field."
- **Baym**, cond-mat/0305294:
  - ω_I² = 4Ω² + (s² + 4(C1+C2)/nm)k²;
  - ω_T² = (2C2/nm)·s²k⁴/(4Ω² + (s² + 4(C1+C2)/nm)k²);
  - incompressible C2 = nΩ/8 = −C1;
  - ms² = gnb with b = ⟨n²⟩/n²;
  - inertial mode ≥ 2Ω.

## A1 — the condensate's own vortex strings as a photon (exact linear spectra, N = 16 and 24 k-grids)
**Model (ASSUMED quadratic dual):**

H = ½α|π|² + ½β(∇·b)² + ½M²|b − ∇×A|² + ½U|E|²

| Symbol | Meaning |
|---|---|
| b | dual 2-form (written as a vector), the superfluid's KR field |
| π | its conjugate, ∝ superfluid velocity |
| α | ∝ n_s/m |
| β | ∝ g |
| A | the string-condensate (Stückelberg) 1-form; its electric field E is the vortex-line density, with Gauss law E = ∇×π, i.e. vorticity = curl of the velocity |
| M² | string-condensate stiffness |
| U | vortex-line inertia / energy |

- **Gauge symmetries:** b → b + ∇×λ, A → A + λ. They give 3 exact zero modes; the null check is ≤ 4×10⁻¹⁶.
- **Physical modes, DERIVED (numerics = closed forms to 4 decimals at every k):**

| regime | α | β | M² | U | physical ω at k = 0.393 (N = 16) | closed form |
|---|---|---|---|---|---|---|
| dilute strings (superfluid) | 1 | 1 | 0 | 1 | 0, 0, **0.3902** | phonon ω = √(αβ)K, plus 2 static (non-propagating) vortex-line modes |
| condensed strings | 1 | 1 | 0.25 | 1 | 0.5367, 0.5367, 0.6342 | T: ω² = M²(α + UK²) (×2), L: ω² = α(βK² + M²) |
| condensed | 1 | 1 | 1 | 1 | 1.0734 ×3 | gap √α·M = 1 |
| weak superfluid | 0.25 | 1 | 1 | 1 | 0.5367, 0.6342 ×2 | gap 0.5, c_s = 0.5 |
| nearly no superfluid | 0.01 | 1 | 1 | 1 | 0.1073, 0.4028 ×2 | gap 0.1, c_s = 0.1 |
| no superfluid (α = 0) | 0 | 1 | 1 | 1 | 0, **0.3902 ×2** | gapless 2-pol photon, c_γ = √(UM²) = 1, **no phonon** |

N = 24 gives the same closed forms (e.g. 0.5168 ×2 and 0.5640 at k = 0.262 for α = β = U = 1, M² = 0.25).

- **DERIVED:** gap_γ = √α·M = (c_s/√β)·M. The photon is gapless if and only if c_s = 0. This is the exact, structural form of Franz's statement: the string-net "photon" of condensed vortex lines is the Stückelberg field eaten by the phonon's own 2-form.
- **DERIVED:** above the gap, c_T = √(U·M²) vs c_s = √(αβ). U (line inertia) and M² (loop-condensate stiffness) are not functions of n_s/m and g alone, so the ratio is a free parameter. Example: α = 0.25 gives c_s = 0.5 and c_T = 1.0.
- **Flow drag, DERIVED (Galilean invariance, not separately simulated):** every mode here is a mode of the moving fluid, so a uniform flow Doppler-shifts all of them by k·v. That is the one thing route A does better than stage 3. But the only gapless thing left to drag is the phonon.

## A2 — 2D vortex lattice in a real GP simulation (rotating frame = uniform synthetic field)
**Model (ASSUMED):**
- GP on a 2D torus: iψ̇ = −½Σ(Peierls hopping) + g(|ψ|² − 1)ψ.
- A uniform flux φ = 2Ω per plaquette represents rotation (m = ħ = 1), with N_v = n_c² vortices and lattice constant a.
- The ground state is prepared by imaginary time with a weak commensurate pinning potential that is ramped to zero. The final relaxation has no pinning.
- Then small noise is added and the system is evolved in real time. The modes are read from FFTs of the low-k density and current.

| run | grid | N_v | Ω | ξ/h | S(G)/N_v² | analysed T |
|---|---|---|---|---|---|---|
| **fine 1** (g = 0.25, a = 12) | 144×125 | 144 | 0.0251 | ≈1.5 | 0.66–0.78 | 120 000 |
| **fine 2** (g = 0.25, a = 12) | 192×166 | 256 | 0.0252 | ≈1.5 | 0.50–0.72 | 92 000 (partial; run was still going) |
| coarse control (g = 1, a = 6) | 96×83 / 144×125 | 256 / 576 | 0.101 | ≈0.8 | 0.60–0.70 | 40 000 |

**Results (prediction = CITED Baym formulas with C2 = nΩ/8 = −C1, s² = gnb, b measured as 1.063):**

| run | inertial gap (fit ω² = a + bk²) vs 2Ω | slope b vs s² | Tkachenko ω_T measured / Baym at the lowest four k (along x) |
|---|---|---|---|
| fine 1 | **0.04984 vs 0.05027** (−0.9 %) | 0.271 vs 0.221 | 0.00126/0.00131, 0.00419/0.00438, 0.00749/0.00804, 0.01115/0.01180 |
| fine 2 | **0.04983 vs 0.05047** (−1.3 %) | 0.273 vs 0.221 | 0.00075/0.00076, 0.00253/0.00271, 0.00492/0.00526, 0.00758/0.00804 |
| coarse | 0.239 vs 0.202 (+18 %) | 0.94 vs 0.88 | not resolved (lattice-pinned vortices) |

- **DERIVED/FITTED, fine runs on both sizes:**
  - Sound is **gapped** at the inertial (Kohn) frequency 2Ω, within 1 %.
  - The only gapless branch is the Tkachenko mode. It matches Baym at the lowest k to 0.96–1.02 and falls 5–25 % below at higher k, consistent with the expected decrease of the shear modulus with Ω/ms² (CITED, Baym).
  - Its local exponent is 1.6–1.8, in the crossover between k¹ and k². It goes to ω ∝ k² for sk ≪ 2Ω (CITED regime).
  - It is a single, elliptically polarized mode, not a pair of transverse linear modes.
- The coarse grid (ξ ≈ one grid spacing) is a **resolution control**. There the vortices lock to the grid, the gap moves 18 % above 2Ω, and no Tkachenko peak appears. Its numbers are not physics.
- **Route-A answer from the simulation:** a vortex network in the condensate does not supply a photon. It **removes** the fluid's own massless sound (gap 2Ω) and leaves one soft, sub-linear shear mode.

## B1 — rank-2 U(1) lattice spectra (exact; N = 16 and 24 k-grids; identical results)
These use the plain E² + B² Hamiltonian and the lattice symbol K = 2 sin(k/2). Exact gauge invariance holds, with C·G ≤ 1.4×10⁻¹⁴.

| theory (Pretko label) | components | gauge | gapless physical modes (all k) | dispersion exponent | helicities (k ∥ z), relative speeds |
|---|---|---|---|---|---|
| Maxwell (control) | 3 | 1 | **2** | 1.0000 | ±1 |
| scalar charge (D) | 6 | 1 | **5** | 1.0000 | ±1 at 0.7071; 0, ±2 at 1.0 |
| traceless scalar (C) | 5 | 1 | **4** | 1.0000 | ±1 at 0.5; ±2 at 1.0 |
| vector charge (A) | 6 | 3 | **3** | 2.0000 | 0, ±2 |
| traceless vector (B) | 5 | 3 | **2** | 3.0000 | **±2 only** |

- **DERIVED:** this reproduces the CITED Pretko table (5/4/3/2 polarizations; linear, linear, quadratic, cubic) and the Gu–Wen L-type result (helicity ±2 only, ω ∝ k³).
- There are no flat zero bands (extra zero modes = 0 everywhere on the grid).
- Within this catalogue, **exactly 2 graviton polarizations come only with a cubic dispersion.** Every linear (Lorentz-like) option carries extra helicity-1 (and 0) modes at a *different* speed, 0.71 or 0.5 of the helicity-2 speed. A massless spin-2 with a single light cone is not obtained.
- **Weinberg–Witten (CITED) and how these evade it:**
  - (i) there is no Lorentz invariance: dispersions are k³ or k², or multiple speeds;
  - (ii) the conserved charges are fractonic (rank-2 Gauss law), not a Lorentz-covariant T^μν;
  - (iii) per Pretko, fractons have no asymptotic momentum eigenstates.
- **Honest negative:** the evasion is real, but it is exactly what stops these modes being Einstein gravitons. They couple to rank-2 "charge," not to energy, and nothing makes a photon's or a monopole's energy source them.

## B2 — does field energy curve light universally? (real-time compact U(1), classical)
Background fields are set at equal energy density u = κ(1 − cos B0) = ½E0². N = 16 uses B0 = 0.4909 (20 flux quanta); N = 24 uses B0 = 0.4800 (44 quanta). The wrapped plaquette deviation is ≤ 2×10⁻¹⁴.

| N | background | c(A_y)/c₀ (k = 2πm/N, m = 1…4) | c(A_z)/c₀ | prediction |
|---|---|---|---|---|
| 16 | B (u = 0.118) | 0.9399, 0.9397, 0.9388, 0.9393 | 1.0000 ×4 | √cos B0 = 0.9391 for A_y, 1 for A_z |
| 24 | B (u = 0.113) | 0.9401, 0.9431, 0.9423, 0.9421 | 1.0000 ×4 | 0.9418 / 1 |
| 16 | E (same u) | 1.0000 ×4 | 1.0000 ×4 | 1 |
| 24 | E (same u) | 1.0000 ×4 | 1.0000 ×4 | 1 |

**DERIVED:** magnetic energy slows light, and only for one polarization (birefringence). Electric energy of the same density has no effect. Gravity would bend both polarizations equally for any energy. This medium's "gravity of field energy" is neither universal nor polarization-blind.

## B3 — inhomogeneous medium: who feels the "metric"? (static energies, N = 16, 24, 32)
A Gaussian profile (amplitude 0.3, width N/6) is applied to ε(x) and/or κ(x). The table gives the self-energy at the centre relative to far away.

| profile | charge ΔE/E | monopole ΔE/E | photon index Δn/n |
|---|---|---|---|
| κ dip | 0.0000 | −0.268 / −0.279 / −0.285 | +0.195 |
| ε bump | −0.209 / −0.217 / −0.221 | 0.0000 | +0.140 |
| ε = 1/κ (impedance-matched) | −0.209 / −0.217 / −0.221 | **equal** to charge | +0.300 |
| ε = κ (c fixed) | −0.209 / −0.217 / −0.221 | **+0.267 / +0.279 / +0.284** | 0 |

- **DERIVED:** charges feel only ε, monopoles only μ = 1/κ, and light only εμ.
- Light bends toward regions that attract only one species: a κ dip attracts monopoles and bends light, but charges ignore it.
- Universal behaviour (equal fractional shifts and lensing) needs ε and κ to vary in lockstep, ε = 1/κ. That is the analogue of GR's isotropic ε = μ (DERIVED from Maxwell in an isotropic static metric).
- Nothing in the string-net vacuum enforces that lockstep. It is a tuning of two independent fields.
- A static medium also gives **no frequency redshift** of light (ω is conserved), unlike g₀₀ in GR (DERIVED).

## B4 — the only self-sourced lensing: field around a compact monopole (N = 16, 24)
- δκ/κ = ⟨cos B⟩ − 1 around a relaxed monopole: −1.9×10⁻² at r = 1.1, −6.3×10⁻⁴ at r = 2.9, −3.6×10⁻⁵ at r = 5.7 (N = 24).
- FITTED power: −4.31 (N = 16) and −4.36 (N = 24). The continuum estimate is −1/(24 r⁴), from |B| = 1/(2r²) (DERIVED).
- An index perturbation ∝ r⁻⁴ (an Euler–Heisenberg-like nonlinearity) is not Newtonian 1/r. Electric charges produce none at this (classical, quadratic-E) level.

## Head-to-head scorecard
| requirement | A: keep the fluid (own vortex strings) | B: drop the fluid (string-net U(1) + rank-2) |
|---|---|---|
| gapless photon, 2 transverse polarizations | **no**: eaten by the 2-form; gap √α·M; gapless only if α = 0 (no superfluid) | **yes** (stage 2; B1 control) |
| Coulomb charges | vortex-line ends don't exist; static only | yes (stage 2), plus monopoles |
| c_γ = c_s by structure | no: c_T = √(UM²) vs √(αβ), free | no graviton cone to compare; rank-2 speeds are separate dials |
| one metric / flow drag | all fluid modes are advected (Galilean), but no photon is left | no flow; no universal metric (B2, B3) |
| massless spin-2 | no (Tkachenko/inertial modes only, 2D) | only with an added rank-2 field: exactly ±2 needs ω ∝ k³; linear options bring extra helicities |
| couples universally to energy | — | **no**: E-energy doesn't lens, B-energy lenses birefringently, fractons ≠ energy |
| Weinberg–Witten | evaded trivially (no Lorentz invariance), irrelevant without a photon | evaded by non-Lorentz dispersion and fractons, the same features that block Einstein gravity |
| free dials | α, β, U, M² (4) | c_γ, α; plus rank-2 stiffness, speed and dispersion class; G undetermined |

## Next test
Couple a rank-1 compact U(1) (the photon) to a rank-2 U(1) on the same lattice so that the rank-2 Gauss law's charge is the local energy density of the rank-1 sector, ∂_i∂_j E^{ij} = u_EM(x). Then measure:
- (i) whether helicity-±2 modes stay gapless and linear;
- (ii) the ratio of the photon and graviton speeds, and whether any lattice symmetry pins it to 1;
- (iii) whether a photon wavepacket and a static charge or monopole respond to a rank-2 "mass" with the same deflection, i.e. an equivalence-principle test.

## Erratum (2026-12-04, from external audit)

An external audit claimed the charged-condensate runs start with a Gauss-law violation. That is true for the stage-3 time evolutions (see the erratum in [combined-medium-test-2026-12-04.md](combined-medium-test-2026-12-04.md)), and it has **no effect on this note**: the dual-string Higgs spectra and the gap √α·M = c_s·M/√β (DERIVED) are exact eigenvalues of the Stückelberg dynamical matrix (`physics/fluid_vortex_photon_test.py`, `stueck_modes()`), which are not time evolutions and have no initial state. The compact-U(1) over-relaxation bug (see [string-net-photon-test-2026-12-04.md](string-net-photon-test-2026-12-04.md)) is also not used here. No value in this note changes.
