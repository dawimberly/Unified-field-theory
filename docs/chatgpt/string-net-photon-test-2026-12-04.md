> **SEE ERRATA (review 4):** [errata-claude-review-4-2026-12-08.md](errata-claude-review-4-2026-12-08.md) (Claude review 4, PHY-142, 2026-12-08). **Emergent EM: SOUND WITH CORRECTIONS.** The 2 polarizations are set by the lattice gauge model; the α_R(β) errors are statistical only (free-exponent fit p = 1.34–1.73, needs L = 16/24); "1/137 is a choice" means α does not emerge.

# Stage 2: compact U(1) "condensed strings" — photon, Coulomb force, coupling and monopoles (2026-12-04, PHY-69)

Script: [physics/string_net_photon_test.py](physics/string_net_photon_test.py); report: [physics/string_net_photon_report.py](physics/string_net_photon_report.py). Checkpoints and `summary.json` are in `/tmp/em2` and are not committed. The commands to regenerate them are at the end.

This follows [emergent-em-test-2026-12-04.md](emergent-em-test-2026-12-04.md) (stage 1). Stage 1 found that the bare scalar superfluid gives 2D Coulomb vortices and 3D Biot–Savart loops, but no photon and no fixed coupling. The missing ingredient was identified there as a condensate of strings. Stage 2 tests the standard model of exactly that.

**Model (ASSUMED):** compact U(1) lattice gauge theory in 3+1D.
- Euclidean Monte Carlo with the Wilson action, S = β Σ_P (1 − cos θ_P), on periodic L⁴ lattices with L = 8 and 12.
- β = 0.8, 0.9 and 0.95 (confined side) and β = 1.1, 1.3, 1.5 and 2.0 (Coulomb side).
- Updates: 1 Metropolis step plus 2 over-relaxation steps per link, 400 thermalization sweeps, then 4000 measurements every 2 sweeps. Errors are jackknife errors with 20 blocks.
- The matching classical Hamiltonian lattice theory, H = Σ E²/2 + Σ_p (1 − cos B_p), is evolved in real time on N³ lattices with N = 16 and 24.
- Interpretation (CITED, Levin–Wen cond-mat/0407140): in a string-net condensate, the condensed strings are electric flux lines. Fluctuations of the condensed strings are the photon, and string ends are the charges. The Coulomb (deconfined) phase of compact U(1) is that phase.

**No tuning.** β values were picked on both sides of the cited β_c before running. Every fit is a fit to simulation output.

## Verdict

**Yes for the photon and Coulomb's law; no for a predicted coupling.** A condensate of strings does what the bare superfluid could not:
- In the Coulomb phase there are **exactly 2 transverse, massless, linearly dispersing photon polarizations**.
- The force between string ends (charges) is **Coulomb** (lattice 1/r potential, force ~1/r²).
- On the other side of the transition, the same model **confines** (linear potential). The control works.
- Emergent **magnetic monopoles** appear and are what drive confinement.

The effective fine-structure constant is a **free, continuously tunable coupling**. It is bounded above, at about 0.19 at the transition (cited), but not fixed. Nothing in the model selects 1/137.

**Bridge to Dan's fluid:** the needed structure is not "a superfluid with some vortices". It is a phase where oriented flux lines are cheap and fluctuate (proliferate) while obeying a local Gauss law. Condensing the vortex loops of an ordinary superfluid gives the opposite: a gapped, Higgsed 2-form (Franz). Hopfions cannot be the charges, because charges are string *ends* and knots have none. See §4.

## Sources fetched this session (2026-12-04)

- Levin & Wen, *Photons and electrons as emergent phenomena*, cond-mat/0407140:
  - "strings can only vibrate in two transverse directions … So string vibrations can only produce excitations with two modes".
  - String ends behave as charges.
  - Gapless "artificial photons" in lattice spin models.
- Hermele, Fisher & Balents, *Pyrochlore photons*, cond-mat/0305401, abstract: the U(1) spin liquid has "gapped S^z = 1/2 spinons carrying the U(1) 'electric' gauge charge, a gapped topological point defect or 'magnetic' monopole, and a gapless 'photon' … linearly dispersing".
- Arnold, Bunk, Lippert & Schilling, *Compact QED under scrutiny: it's first order*, hep-lat/0210010:
  - Wilson action **β_T = 1.0111331(21)** (L → ∞).
  - The transition is first order.
  - Quoting Jersák NPB 499 (1997) 371: renormalized **α_T = e_R²/4π = 0.19(1)** at the transition.
- Crean, Giansiracusa et al., arXiv:2403.07739 (via search excerpt): DeGrand–Toussaint monopoles; β_c ≈ 1.01; finite-L pseudo-critical **β_c(6) = 1.001794(64), β_c(8) = 1.00744(2), β_c(12) = 1.010245(1)**. In the confined phase, Cooper pairs of monopoles condense (dual Meissner effect).
- Jersák, Neuhaus & Pfeiffer, hep-lat/9903034 (search excerpt): the monopole is a massive particle in the Coulomb phase, with m ∝ (β − β_c)^0.49(4).
- Franz, cond-mat/0607310 (fetched in stage 1, same session): string (vortex-loop) condensation in a 3+1D superfluid "produces Higgs mass for the gauge field".
- Kerler, Rebbi & Weber, hep-lat/9607009 / 9612001 (search excerpt): the monopole density is roughly constant in the Coulomb phase and falls in the confining phase.

## 1. Photon: count the massless transverse modes

**(a) Linearized lattice spectrum (DERIVED).** In temporal gauge with small fields, ω² are the eigenvalues of the lattice curl†curl, a 3×3 matrix per k.
- For all 53 sampled k on N = 16, the eigenvalues are {0, ω², ω²} with ω² = Σᵢ 4 sin²(kᵢ/2). The largest deviation is 2.7×10⁻¹⁵.
- The zero mode is pure gauge (longitudinal). So there are **2 physical polarizations, transverse and degenerate**, with ω → |k| as k → 0. That means massless and linear, with c = 1 in lattice units.

**(b) Real-time classical lattice simulation (DERIVED).** Setup: random transverse E, A = 0, leapfrog with dt = 0.05, T = 200 (dω = 0.031). The table uses k along x.

| run | Gauss law, max\|∇·E\| start → end | peak ω of A_y and A_z vs 2 sin(k/2) | longitudinal power fraction | monopoles per cube |
|---|---|---|---|---|
| N=16, rms E = 0.05 | 6×10⁻¹⁷ → 1.2×10⁻¹⁵ | both modes peak at the same ω, max error 0.014 over 7 k | 3×10⁻²⁶ | 0 |
| N=24, rms E = 0.05 | 8×10⁻¹⁷ → 1.1×10⁻¹⁵ | both modes, max error 0.016 over 11 k | 4×10⁻²⁶ | 0 |
| N=16, rms E = 2.0 ("hot") | 2×10⁻¹⁵ → 5×10⁻¹⁴ | no propagating peak (peaks at ω ≈ 0.03–0.2) | ~10⁻²⁷ | 0.10–0.12 |
| N=24, rms E = 2.0 ("hot") | 4×10⁻¹⁵ → 8×10⁻¹⁴ | no propagating peak | ~10⁻²⁷ | 0.11–0.12 |

What this shows:
- At weak field, both transverse polarizations propagate on the lattice dispersion within frequency resolution, on both lattice sizes.
- The small-k slope is 0.96, within resolution of 1.
- The Gauss law holds to rounding, so no longitudinal photon is ever generated, even nonlinearly.
- At strong field the compactness matters: a monopole plasma (about 0.11 per cube) destroys the propagating photon. This is the classical analog of the confined phase, and it serves as the photon control.

## 2. Static force between string ends: Wilson loops

Method:
- Measure W(R,T).
- Potential: V(R) = ln[W(R,T−1)/W(R,T)], at the largest T where every R has a signal above 4σ. That is T = L/2 in the Coulomb phase and T = 2–3 in the confined phase.
- Creutz ratios: χ(R) = −ln[W(R,R)W(R−1,R−1)/(W(R,R−1)W(R−1,R))], which is about the force at R − ½.
- Fits: V = A − α_R·4πG_L(R) + σR. Here G_L is the exact periodic L³ lattice Coulomb Green function, so Coulomb means 4πG → 1/R and a 1/R² force.

All values in the table are DERIVED (fits are DERIVED-fit).

| β | L | ⟨cos θ_P⟩ | monopoles per 3-cube | σ (Coulomb + linear) | α_R (Coulomb + linear) | χ²/dof, Coulomb only | χ²/dof, linear only | Creutz χ(2), χ(3) |
|---|---|---|---|---|---|---|---|---|
| 0.80 | 12 | 0.4020 | 0.2443 | **0.871(9)** | 0.022(17) | 10481/3 | 2.2/3 | 0.883(1), 0.79(10) |
| 0.80 | 8 | 0.4022 | 0.2441 | 0.890(13) | −0.010(25) | 3538/2 | 0.2/2 | 0.885(3), — |
| 0.90 | 12 | 0.4694 | 0.1946 | **0.673(3)** | 0.032(6) | 40454/4 | 20.5/4 | 0.691(1), 0.671(18) |
| 0.90 | 8 | 0.4693 | 0.1948 | 0.668(9) | 0.043(17) | 4597/2 | 4.1/2 | 0.690(2), 0.664(41) |
| 0.95 | 12 | 0.5139 | 0.1602 | **0.526(2)** | 0.068(4) | 70551/4 | 211/4 | 0.562(1), 0.501(5) |
| 0.95 | 8 | 0.5146 | 0.1596 | 0.454(21) | 0.156(38) | 510/2 | 13.9/2 | 0.558(2), 0.484(14) |
| 1.10 | 12 | 0.7167 | 0.0131 | 0.0008(2) | **0.1140(5)** | 15.0/4 | 21334/4 | 0.1061(1), 0.0370(2) |
| 1.10 | 8 | 0.7171 | 0.0130 | 0.0037(4) | 0.1124(10) | 29.8/2 | 2909/2 | 0.1053(3), 0.0337(4) |
| 1.30 | 12 | 0.7767 | 0.0021 | 0.0008(1) | **0.0818(2)** | 49.5/4 | 40086/4 | 0.0758(1), 0.0265(1) |
| 1.30 | 8 | 0.7770 | 0.0021 | 0.0028(2) | 0.0809(5) | 94.4/2 | 8892/2 | 0.0751(1), 0.0243(2) |
| 1.50 | 12 | 0.8126 | 0.0004 | 0.0005(1) | **0.0666(2)** | 41.4/4 | 56138/4 | 0.0612(1), 0.0215(1) |
| 1.50 | 8 | 0.8128 | 0.0004 | 0.0024(1) | 0.0651(4) | 100/2 | 7778/2 | 0.0607(1), 0.0199(1) |
| 2.00 | 12 | 0.8648 | < 10⁻⁴ | 0.0004(1) | **0.0462(1)** | 26.8/4 | 28285/4 | 0.0423(1), 0.0148(1) |
| 2.00 | 8 | 0.8649 | < 10⁻⁴ | 0.0016(1) | 0.0453(2) | 84.0/2 | 7116/2 | 0.0420(1), 0.0138(1) |

**Confined phase (β < β_T), the control:**
- The potential is **linear**: the linear-only fits are good, and the Coulomb-only fits fail by factors of 10³–10⁴ in χ².
- The string tension is σ = 0.87, 0.67 and 0.53 at β = 0.8, 0.9 and 0.95. The Creutz ratio is flat in R (0.69 → 0.67 at β = 0.9), i.e. a constant force.
- L = 8 and L = 12 agree within errors, except at β = 0.95, where L = 8 is limited by T = 3 statistics.

**Coulomb phase (β > β_T):**
- The potential is **Coulombic**: the linear-only fit fails by χ² ~ 10⁴. The fitted residual σ is 400–1000× smaller than in the confined phase. It shrinks with L (0.0016–0.0037 at L = 8 → 0.0004–0.0008 at L = 12), so it is consistent with a finite-size or excited-state artifact rather than a string tension.
- The Creutz force falls steeply with R: 0.0612 → 0.0215 → 0.0096 → 0.0046 at β = 1.5, L = 12.
- **Free-exponent check (honest):** fitting V = A − cR^−p with the *continuum* R^−p over R ≥ 2 gives p = 1.34–1.47 at L = 12 and 1.69–1.73 at L = 8. Coulomb is p = 1. The excess comes from periodic images flattening V near R = L/2. It moves toward 1 as L grows (1.7 → 1.4), and the fit with the exact periodic lattice Coulomb function needs no extra exponent. So the 1/r² force is supported through the lattice-Coulomb fit and the L trend, not through a free power law on these small lattices. The pure power-law confirmation is UNVERIFIED pending larger L.

**Two-lattice-size check:**
- ⟨cos θ_P⟩ agrees to ≤ 7×10⁻⁴ between L = 8 and 12.
- Monopole densities agree to ≤ 4×10⁻⁴.
- α_R agrees within 1–2.5 %.
- σ agrees within errors in the confined phase.

## 3. Is the fine-structure constant fixed? Do monopoles appear?

| β | α_bare = 1/(4πβ) (DERIVED) | α_R, L = 12 (DERIVED-fit) | α_R, L = 8 | α_R / α_bare |
|---|---|---|---|---|
| 1.1 | 0.0723 | 0.1140(5) | 0.1124(10) | 1.58 |
| 1.3 | 0.0612 | 0.0818(2) | 0.0809(5) | 1.34 |
| 1.5 | 0.0531 | 0.0666(2) | 0.0651(4) | 1.25 |
| 2.0 | 0.0398 | 0.0462(1) | 0.0453(2) | 1.16 |

- **The coupling is free.** α_R varies smoothly and monotonically with the bare coupling β, the model's one input. It approaches α_bare at weak coupling (ratio 1.16 at β = 2) and grows toward the transition, consistent with the CITED α_T = 0.19(1) at β_T.
- **There is an upper bound, not a value.** A Coulomb phase exists only for α_R ≲ 0.19 (CITED). Real-world α = 1/137.035999177 = 0.0073 (NIST, fetched in stage 1) lies inside the allowed range. Reaching it would need β ≈ 1/(4π·0.0073) ≈ 11, an estimate from α_R ≈ α_bare at weak coupling (UNVERIFIED; not simulated). That is a **choice**, not a prediction. There is no running toward 1/137 and no tuning was done.
- **Monopoles: yes, emergent.**
  - DeGrand–Toussaint monopoles (integer magnetic charge per cube, DERIVED) appear with density 0.24, 0.19 and 0.16 per 3-cube in the confined phase.
  - The density **drops ×12** across the transition (0.160 at β = 0.95 → 0.013 at β = 1.1), then to 0.002, 4×10⁻⁴ and < 10⁻⁴ at β = 1.3, 1.5 and 2.0.
  - So monopoles are dilute, massive particles in the Coulomb phase (CITED: Jersák et al. measure their mass; Hermele et al. call them gapped "magnetic" monopoles) and condense in the confined phase (CITED: dual Meissner, Crean et al.).
  - Their magnetic charge is quantized by compactness, Dirac-dual to the unit electric charge (DERIVED from integer M).

## 4. Connection back to Dan's superfluid

- **What has to play the role of the condensed strings:**
  - A medium whose basic objects are **oriented, conserved flux lines**, with a local Gauss law (div = 0 except at charges).
  - These lines must be **cheap and strongly fluctuating**: string kinetic energy beats string tension, in Levin–Wen's language. A soup of strings at all scales is the vacuum.
  - Superfluid vorticity has the right bookkeeping, since ∇·ω = 0 and circulation is quantized. But in an ordinary superfluid the vortex lines are *costly* (tension ∝ ln(R/ξ)) and rare.
  - The direct route of making them proliferate — condensing the vortex loops — is known to *Higgs* the dual 2-form gauge field and gap everything (CITED, Franz cond-mat/0607310). That is a Mott-insulator-like phase, not a photon phase.
  - So Dan's fluid would need a **different medium** whose fluctuating vortex/flux strings form a *string-net* with U(1) branching rules (CITED, Levin–Wen). Example lattice versions are quantum spin ice and other ice-rule magnets (CITED, Hermele–Fisher–Balents): a "quantum ice" of flux, not a smooth superfluid. In that phase the gauge field is the coarse-grained string density, and its two string-vibration modes are the photon.
- **Could hopfions/knots be the charges? No (DERIVED):**
  - Electric charges are the *ends* of open strings, i.e. sources of the Gauss law.
  - A hopfion is a closed, knotted texture. Its Hopf number is a linking number, not a source, so it has zero net flux through any enclosing surface. It is **electrically neutral** in this construction.
  - At most a hopfion could be a neutral bound state, or carry a magnetic-dipole-like moment.
  - Charges need a structure where flux lines can terminate. In a single-component superfluid ∇·ω = 0 exactly, so vortex lines never end. Lines can end on point defects only with extra order-parameter structure (multi-component or spinor fields). That would be an added ingredient (ASSUMED requirement; no source fetched for a specific model).
- **What this does for unification:** stage 2 shows that the *right kind of condensed-string vacuum* gives Maxwell electromagnetism with 2 photon polarizations, Coulomb charges, confinement on the other side and monopoles. Stage 1 showed the superfluid gives gravity-like analog geometry. The two need *different* phases of the medium (a smooth condensate vs a flux-string ice), and no single model run here produces both. The coupling stays a free parameter.

## Next test (proposed)

Build one medium that has both:
- a superfluid-like sector (analog geometry), and
- an ice-rule flux-string sector (photon),

for example a quantum-rotor / spin-ice lattice model coupled to a condensate density. Then check:
1. whether the photon speed and the sound speed (the "light cone" and the "gravity cone") can coincide without tuning;
2. whether any point defect in it can terminate flux, i.e. carry charge.

## Regenerate

```
cd docs/chatgpt/physics
for L in 8 12; do for b in 0.8 0.9 0.95 1.1 1.3 1.5 2.0; do python3 string_net_photon_test.py mc --L $L --beta $b --nmeas 4000; done; done
python3 string_net_photon_test.py linear
for N in 16 24; do for a in 0.05 2.0; do python3 string_net_photon_test.py realtime --N $N --amp $a; done; done
python3 string_net_photon_report.py     # writes /tmp/em2/summary.json
```

## Erratum (2026-12-04, from external audit)

**Claim (ChatGPT audit): the over-relaxation steps cancel. TRUE.**
- Code: `physics/string_net_photon_test.py`, `sweep()` (original lines 55 and 65–66): `n_or=2` default, and the loop applied `t = -t - 2*phi` twice. That reflection is an involution, so two applications are the identity.
- Unit test (`physics/audit_or_unit_test.py`, output in `physics/audit_erratum_results.txt`, DERIVED): with `n_or` = 0, 1, 2, 3 the max link change is 0, π, 0, π, and the action change is 0 to 1e-13 in every case. One step is a valid action-preserving move; two steps do nothing.
- So the runs reported above (L = 8 and 12, "1 Metropolis + 2 over-relaxation") were **Metropolis only**. The sampling was still correct (Metropolis alone is a valid algorithm). The text above that says "2 over-relaxation steps" was wrong.
- Fix: the default is now `n_or=1` (odd), with a `--nor` option and an `n_or` field in the output JSON.

**Impact (rerun, shortened; DERIVED/FITTED from simulation output).** L = 8 only, 1500 measurements (old: 4000), 400 thermalization sweeps, every 2 sweeps, same seed and starts, all 7 β. Compared with the old data (`old`), plus a same-statistics Metropolis-only control (`nor0`) and the fixed code (`nor1`). L = 12 was **not** rerun.
- Plaquette, monopole density, Creutz ratios and the Coulomb + linear fit are unchanged within errors. The largest deviation of any fitted α_R or σ between old and fixed is **1.4σ** (β = 0.8, σ), and **0.9σ** on the Coulomb side.
- Fitted α_R (Coulomb + linear, L = 8), old → fixed:

  | β | α_R old | α_R fixed | z |
  |---|---|---|---|
  | 0.8 | −0.010(25) | 0.058(51) | 1.2 |
  | 0.9 | 0.043(17) | 0.026(18) | −0.7 |
  | 0.95 | 0.156(38) | 0.122(63) | −0.5 |
  | 1.1 | 0.1124(10) | 0.1118(9) | −0.5 |
  | 1.3 | 0.0809(5) | 0.0817(7) | 0.9 |
  | 1.5 | 0.0651(4) | 0.0649(4) | −0.3 |
  | 2.0 | 0.0453(2) | 0.0453(3) | −0.1 |

  On the confined side (β ≤ 0.95) a linear potential dominates and the α_R errors are large (comparable to the values themselves), so those α_R values carry little weight either way.
- Autocorrelation (integrated time in units of 2 sweeps, plaquette, L = 8): β = 0.95: 7.9 (old) → 3.0 (fixed); β = 0.9: 3.4 → 2.5; β = 1.1: 2.7 → 1.8. So over-relaxation does help decorrelation, as expected. The old jackknife blocks (200 measurements) were far longer than τ, so the old error bars were valid.
- **β_c ≈ 1.011 was never measured in this note.** It is CITED (Arnold et al.). The MC here covers β on either side, and the phase assignment (linear vs Coulomb) is unchanged by the fix. No new β_c determination was attempted.
- **Photon count (2 transverse massless polarizations) is unaffected**: it comes from the linearised spectrum and the real-time Hamiltonian simulation (`realtime()`, `linear_spectrum()`), which do not use `sweep()`.
- **Conclusion: no result changes.** Verdict stays as stated. The "2 over-relaxation steps" description in the Model section is withdrawn.

Raw output: `/tmp/em5/{old,nor0,nor1}/summary.json`; text copy in `physics/audit_erratum_results.txt`.
