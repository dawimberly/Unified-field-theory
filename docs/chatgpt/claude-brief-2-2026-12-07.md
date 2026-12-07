# Brief 2 for an independent critical review (written 2026-12-07)

> **Erratum 2026-12-07 (Claude review 2):** several labels in this brief were downgraded after Claude's review (PHY-99/100 sector ASSUMED, PHY-104 'within 14%', PHY-112B scope, PHY-113 GHz not meaningful, PHY-114 0.82/0.84 generic, PHY-116 S1/field-flat/Hopf integral/1.09 GHz comb, PHY-110 Step A label). See [claude-review-2-errata-2026-12-07.md](claude-review-2-errata-2026-12-07.md).

**What I am asking of you (Claude).** You reviewed the first brief, [claude-brief-2026-12-06.md](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/chatgpt/claude-brief-2026-12-06.md) (commit `58a2c52`). This brief covers everything done since then, PHY-102 to PHY-116, on branch `hyperfield-stages` of github.com/dawimberly/Unified-field-theory. Please act again as a skeptical referee:

- find errors, circular reasoning and over-claimed labels;
- say what is new versus already known;
- name the single most informative next calculation or experiment.

**Status of the material.** Everything is **PRELIMINARY** AI-assisted numerics. No result has been refereed, and none is in the τ_c working paper, which stays frozen until there is a proof or a complete theory.

**Labels.**

- **DERIVED**: follows from the stated model and equations, or from a computation on it.
- **ASSUMED**: a modelling choice.
- **CITED**: taken from a source that was fetched in-session and linked.
- **FITTED**: obtained from fits.
- **UNVERIFIED**: plausible but not checked.

**Rules that shaped the work.**

- Dan wants constants to emerge rather than be set by hand.
- Use measured anchors rather than assumed ones.
- Report honest negatives; do no tuning.
- Ask one question per run, coarse grid first.

Dan is a self-taught amateur (formal math through precalculus) and says he has no ego about being wrong.

---

## 1. Recap: the model and what is being tested

**Field and energy (same as brief 1).** n: R³ → S², n → e₃ at infinity, Hopf charge Q = 1. In Sutcliffe units, with NORM = 1/(32√2π²):

  E = NORM ∫ [ ∂ᵢn·∂ᵢn + ½|∂ᵢn×∂ⱼn|² + κ n·(∇×n) + M(1−n₃)/2 ] d³x

- κ = 0.5 (bulk DMI) and M = 1 (Zeeman-like stabiliser), both ASSUMED and chosen a priori. κ is half the vacuum-stability limit κ² < M.
- Kinetic term (ASSUMED): T = NORM∫[|ṅ|² + Σᵢ|ṅ×∂ᵢn|²], with c = 1.
- DERIVED mass gap for linear waves about the vacuum: ω_g = √(M−κ²)/2 = 0.433.
- Static knot energy ≈ 1.19 (grid A, h = 0.20) to 1.21 (grid C); rms size ≈ 2.1–2.2 length units.

**Symmetry and the rotor.**

- DMI breaks separate spatial and isospin rotations down to the diagonal rotation about z.
- The orientation (internal phase) c of the axial knot sits in a single-well first-harmonic potential: a rigid barrier, with the relaxed barrier lower (see errata).
- Small oscillations of c are the "rotor" mode, ω_rot ≈ 0.354–0.36, i.e. **0.82 of the gap**.
- Quantising the full SU(2) rotor (PHY-99/100, brief 1) gives a Π-odd ground state that is >99% J = ½ for ħ̃ ≳ 0.5. This is the "spin-½ rotor" result.

**Lock/release.** The DMI frame is rotated at a ramped rate Ω (the "rotating-DMI drive"). With damping, the knot locks to the frame at low Ω, slips ("releases") above a threshold, and recaptures at a lower Ω on the down-ramp. This up/down hysteresis was the original motivation: Dan's idea that a bound electron is released over a finite universal time τ_c (0.35–0.9 as) with lock/release hysteresis.

**Context from brief 1 (unchanged):**

- The length/time scale of the model cannot be fixed without inserting measured constants; α never emerged.
- The knot-as-electron reading fails the excited-lepton (e*) bound by 6×10⁴ to 3×10⁶ (PHY-101).

---

## 2. How the points of your first review were addressed

Your review text itself is not stored in the repo. The mapping below is reconstructed from the notes that cite it.

| Your point (paraphrased) | Run | Outcome |
|---|---|---|
| The 12–17% generator residual might be a convention bug: the invariant combination depends on the winding weights | PHY-102 | **Not a convention bug.** λ_min = +0.991/+0.994/+0.996 (expected +1). The full-box floor is a Dirichlet-cube / Zeeman-tail artefact; inside the knot it falls as ~h². PHY-99/100/101 stand. |
| The 2–3× inertia gap to Krusch–Speight may be a normalisation error | PHY-103 | **Not a factor-2 bug.** KS's own ansatz is reproduced to 0.90×/0.85×. The rest is physics plus ansatz: KS is massless and uses the rational-map tail. |
| (Q5 / point 3) The hysteresis gap may just be an underdamped driven pendulum set by the assumed η | PHY-104 | **Mostly yes.** It maps onto RCSJ; the gap exists because of the assumed η, though the knot is a non-ideal pendulum. |
| In vacuum the only damping is radiation, so η must come from the field equations | PHY-105, PHY-109 | Rotor is below the gap, so no linear radiation: η_eff/ω ≲ 2×10⁻³. At field-allowed damping there is **no lock/release** (PHY-109). |
| Size of the knot as an electron: compositeness bounds; is there any handle on τ_c? | PHY-106 | **Fails on size alone** by 6.5–8.3 orders. Delay data are relative, so a universal τ_c cancels and the test cannot see it. |
| Look for a real system where the model has a material frame and measured damping (my reading of your "cheap falsifiable tests") | PHY-108 → PHY-116 | Mapped onto FeGe with no tuning, then followed up with LLG and OOMMF. This produced the only surviving falsifiable item, a breathing line. |

Not prompted by your review but done since:

- PHY-107 (moving-knot E-field), from Dan's question;
- the mode spectrum and medium runs PHY-110 to PHY-112, from Dan's "spacetime as a non-Newtonian fluid" idea.

---

## 3. Results PHY-102 to PHY-116

All numbers below are copied from the repo notes. Commit = the commit that added the note.

### PHY-102: generator scan (commit `c1c6be4`)
- **Question:** is the 12–17% residual of (L_z + I_z)n a convention bug?
- **Method:** scan G(λ) = L_z + λI_z for λ ∈ [−2, 2] on the saved minimisers (grids A/B/C), with masks.
- **Numbers (DERIVED):**
  - λ_min = +0.9912 / +0.9941 / +0.9958 (A/B/C).
  - Full-box r_L(+1) = 0.171 / 0.174 / 0.176: no h-convergence, with about 90% of the residual at r > 3.5.
  - Inside r < 2.5: 4.2 / 2.8 / 1.9%, falling ~h².
  - λ = −1 is the worst point (residual ≈ 1).
- **Verdict:** box/tail artefact. The earlier "12–17%" should not be read as a symmetry error of the knot.

### PHY-103: inertia check vs Krusch–Speight (commit `8aff11d`)
- **Question:** where does the 2–3× gap to KS Table 2 come from? (KS: M* = 275.0, a* = 418.8, b* = 369.7, CITED hep-th/0503067)
- **Numbers (DERIVED):**
  - Normalisation passes: a = 2T convention; translation-mass identity exact.
  - KS's own ansatz reproduced to M = 272.5, a = 378.4, b = 313.2 (0.90×/0.85×), box-converged.
  - Our relaxed knot at M → 0.03 gives a = 284, b = 173 (0.68×/0.47×).
- **Verdict:** physical + ansatz, not a bug. The leftover 10–15% between our KS-ansatz evaluation and KS is UNRESOLVED (profile fit, optimiser cap). Masked inertias make the ground state *more* J = ½-pure, so there is no change to PHY-100's qualitative result.

### PHY-104: hysteresis vs the driven pendulum (commit `4d26b5c`)
- **Question:** is the PHY-87 gap (0.18–0.23 of Ω_ud at η = 0.2) just the RCSJ / Stewart–McCumber effect?
- **Method:** map the rotor onto RCSJ (ω₀ = 0.717, β_C = (ω₀/η)² = 12.9 at η = 0.2), then scan η in the full PDE.
- **Numbers:**
  - The PDE gap is a broad maximum of 0.20–0.23 at η ≈ 0.2–0.4.
  - It is 0.04–0.10 for η ≤ 0.1, 0.075 at η = 0.8, and 0 at η = 1.6. The RCSJ critical η_c ≈ 0.82 matches, UNVERIFIED as more than coincidence.
  - The ideal pendulum predicts a quasi-static gap of 0.65 (ODE on the same ramp: 0.73), so the knot's gap is about 3× smaller.
- **Verdict:** mostly a generic pendulum effect set by the assumed η, with no knot-specific hysteresis. The knot is a poor, non-ideal pendulum; the cause of the deviation is UNVERIFIED.

![PHY-104: PDE vs pendulum gap scan (physics/pendulum_scan.png)](physics/pendulum_scan.png){width=80%}

### PHY-105: radiation damping of the rotor (commit `9671de9`)
- **Method:** full second-order Skyrme–Faddeev dynamics with sponge boundaries; kick the rotor and fit the decay.
- **Numbers:**
  - ω ≈ 0.36 < ω_g = 0.433 (ω/ω_g ≈ 0.83), so linear radiation is forbidden (DERIVED).
  - The fitted damping falls 12× from box ±4.6 to ±6.6 and is amplitude-independent, i.e. a sponge/tail artefact.
  - Bound: **η_eff/ω ≲ 2×10⁻³ (Q ≳ 600)**, versus PHY-87's ASSUMED η/ω ≈ 1/3.
- **Verdict:** in vacuum the rotor is essentially undamped at linear order.

### PHY-106: size vs compositeness bounds, and delay residuals (commit `d62ec72`)
- **Size:**
  - Knot-as-electron is ≈ 3–11 ƛ_C ≈ 1.2–4.4×10⁻¹² m for ħ̃ = 0.25–1.8, never below ≈ 2.9 ƛ_C.
  - Bounds: g−2 gives 3.2×10⁻¹⁹ m (CITED, model-dependent); the eeee contact bound gives Λ > 8.3 TeV (PDG 2026, CITED).
  - The knot is too large by 3.6×10⁶–1.4×10⁷ and 5×10⁷–2×10⁸ respectively. **Fails.**
- **Delays:**
  - All attosecond data are relative, so a universal τ_c cancels.
  - 90-eV cross-atom residuals are +8 to +20 as, against a smallest σ of 1.5 as. A pooled constant is rejected (χ²/dof 3.2); Xe within-atom data are consistent with 0.
  - The test cannot see τ_c = 0.35–0.9 as.

### PHY-107: emergent E-field of a translating knot (commit `6c8eb9e`)
- **Numbers (DERIVED):** rigid translation gives a real, local, neutral emergent E (Schulz 2012 eq. 1, E = −v×B, checked).
  - Monopole 0; net ∫E and dipole ≈ 0 to ~2% of ∫|E|.
  - Core E_ρ ≈ −4 per unit v at ρ = 1; κ = 0.5 adds an azimuthal circulation.
  - Central EMF line integral ≈ +8 ħv/L.
- **Verdict:** it separates *spin*, not electric charge. Charge separation would need a spin-polarised carrier population.

### PHY-108: mapping onto FeGe with no tuning (commit `db75e37`)
- **Map (ASSUMED identifications):** L = κA/D = 2.78 nm, B = (M/κ²)B_D = 0.80 T, t_unit = 3.56 ps.
- **Results:**
  - Knot ≈ 11 nm across. This **clashes** with real hopfions (≥ 70 nm), because our size is set by the unmeasured quartic term.
  - Barrier 5.7–6.8 eV (thermally rigid); magnon gap 16.8 GHz = γ(B − B_D); rotor 11.6–16.1 GHz (in-gap).
  - Release under a rotating DMI frame at 0.06–1.15 GHz for α = 0.0036–0.066.
  - Structural match: the model's vacuum stability κ² < M ⇔ B > B_D.

### PHY-109: lock/release at field-allowed damping; energy budget (commit `5bd3483`)
- **Method:** full-kinetic drive at η = 0 / 0.002 / 0.01, sponge boundaries, T = 100 and T = 40 ramps.
- **Numbers:**
  - No release, no relock and no gap at T = 100: the knot follows the frame (Ω_k = −0.77 at Ω = 0.8, lag ≤ 52°).
  - Work split at the peak: rotor 62% / non-rotor 17% / sponge 10%, with 10% time-step closure. Net loss is mostly to the sponge (51%).
  - Fast ramp (T = 40): inertial release on the down-ramp, no relock. Sponge loss rises smoothly through ω_g.
- **Verdict:** **the PHY-87/104 lock/release is a damping-made effect.** At the damping the field equations allow, it is absent.

### PHY-110 Step A: small-oscillation mode spectrum (commit `8352002`; mislabeled "PHY-111" in its note and INDEX, see errata)
- **Numbers (DERIVED):** two bound modes below the gap 0.433: the tilt doublet at 0.181 and the rotor at 0.354.
  - Breathing (0.571) and transverse isorotation (0.693) are resonances in the continuum.
  - Everything above ~0.85 is box modes.
- **Statistics (FITTED/statistical):**
  - 6 pair ratios within 1% of simple targets, versus 8.9 expected for random spectra (P(≥6) = 0.89): no harmonic or golden structure.
  - breathing/rotor = 1.612 ≈ φ, with P = 0.67 under the random baseline: not significant.
  - 2ω_tilt ≈ ω_rotor (2.3%) is within grid error.

### PHY-110: gapless medium coupling and damping (commit `ebfe27a`)
- **Method:** L_int = G ρ_DMI φ_t, coupling the knot to a gapless scalar medium φ (sound speed c_s).
- **Numbers:**
  - DERIVED η_eff = G²ω²A(ω/c_s)/(16π²c_s³I). Fitted values are 0.55–0.9× the derived ones.
  - Steady co-rotation is radiationless, so there is **no release** on T = 40/80 ramps and no gap.
  - Static coupling and G ≥ 2 are unstable; energy closure is poor.
- **Verdict:** a medium produces damping but does not bring back lock/release.

### PHY-111: shear-thickening medium with a rest frame (commit `6b11974`)
- **Method:** ultra-local Maxwell medium ψ: L_int = −G/2|n−ψ|², ν(s)ψ_t = G(n−ψ), ν = ν₀(1+(s/s_c)^p). No damping on n.
- **Numbers:**
  - Release at Ω ≈ 0.77–0.78, recapture 0.52–0.54.
  - Gap 0.23 (Newtonian ν = 1) and 0.26 (thickening ν₀ = 0.3, s_c = 0.3, p = 2). No release for Newtonian ν₀ = 0.3.
  - The gap tracks the effective ν at release, not p.
  - DERIVED: at low rate the medium acts as drag on n relative to its rest frame. Energy closure fails at O(dt).
- **Verdict:** a rest-frame medium restores lock/release, but only as drag.

### PHY-112: can a vacuum medium do it without a rest frame? (commit `d9ba3c1`)
- **(A)** The PHY-111 gap survives dt = 0.02: Newtonian 0.234 → 0.189, thickening 0.262 → 0.272. The closure error halves (first order).
- **(B) DERIVED symmetry argument:** the locked axisymmetric knot is a rigidly rotating pattern, so every invariant density is static, and no frame-free medium (linear, or DBI/K-essence) can drag it.
  - Numerical check: the DBI c = 1 run matches the medium-free lag to ≤ 2°; the only release is inertial.
  - The Zel'dovich superradiance route needs a spin-index channel above ω_g, which is too weak (PHY-109).
- **(C) Bound:** rest-frame drag needs γ/ω ≈ 0.6, i.e. an O(1) preferred frame. CITED bounds: Nagel et al. 2015 (Δν/ν ≲ 10⁻¹⁸, https://arxiv.org/abs/1412.6954) and κ̃_o+ ≲ 10⁻¹⁴ (Kostelecký–Russell tables, https://arxiv.org/abs/0801.0287).
- **Verdict:** lock/release **survives only with a material frame** (magnets), not in the vacuum.

### PHY-113: FeGe lock/release with measured damping (commit `5097b14`)
- **Inputs (CITED):**
  - α = 0.003–0.066: Turgut et al. JAP 122, 183902 (2017), https://pubs.aip.org/aip/jap/article/122/18/183902/144388 ; Budhathoki 2022, https://par.nsf.gov/servlets/purl/10417678
  - FeGe A, D, Ms: Zheng et al. Nature 623, 718 (2023), https://pmc.ncbi.nlm.nih.gov/articles/PMC10665190/
- **Numbers:**
  - Mapping (ASSUMED) η = 2αω₀ gives β_C = 1/(4α²) = 57–28 000.
  - Pendulum release is predicted at 240–5300 GHz, far above the 16.8-GHz magnon band.
  - Full-field runs (η = 0.03, T = 100/400) show an intrinsic release at Ω ≈ 2.3 and recapture ≈ 1.7 (≈ 100/75 GHz, naive map), independent of η and ramp rate: not the pendulum.
  - A uniform rotating in-plane field exerts zero torque on the rotor by symmetry, and the DMI frame (the crystal lattice) cannot be rotated in the lab.
- **Verdict:** **no falsifiable lab prediction** for lock/release; it is model-level hysteresis only.

### PHY-114: the rotor is the LLG helicity–breathing mode (commit `8d04818`)
- **DERIVED:** under first-order LLG dynamics, helicity (isorotation) is canonically conjugate to the reversed moment N, so the second-order model's rotor becomes the m = 0 helicity–breathing mode, ω = √(k_β k_N).
- **Method:** 2D FeGe skyrmion-tube cross-section proxy (Zheng A, D, Ms; NIST γ; no demag). Kicks: rigid isorotation, out-of-plane pulse, in-plane pulse.
- **Numbers:**
  - Breathing at 2.37 GHz (100 mT) and 4.65 GHz (200 mT), i.e. 0.848 and 0.833 of the gap (2.79 / 5.59 GHz). The model's rotor is 0.82 of its gap.
  - The in-plane kick shows only the Kittel edge and continuum.
- **Selection rule (DERIVED):** ∫m_⊥ = 0 for an axisymmetric texture, so the breathing mode needs out-of-plane rf.
- **Comparison:** Turgut's measured CCW 1–2 / CW 2–4 GHz lines are skyrmion-lattice gyration modes under in-plane rf, which cannot excite breathing, so they are not comparable.

### PHY-115: 3D hopfion in a pinned slab (commit `8dc62d2`)
- **Setup:** reduced LLG, thin slab with m = +z pinned on both faces (ASSUMED Tai–Smalyukh-type), 40×40×20 grid at 0.7 A/D.
- **Numbers:**
  - Q = +1.000 relaxes only at h = B/B_D ≤ 0.2 (40 mT); it unwinds at 0.35.
  - At 40 mT the rotor kick and out-of-plane pulse give the same lines: **B1 = 2.62 GHz, B2 = 3.11 GHz** (both m = 0), plus helicity lines at 4.20 / 4.57 GHz.
  - B1 is ≈ 2.3× the bulk gap (1.12 GHz) and ≈ 2.8× the 2D-proxy scaling: confinement-dominated.
  - The in-plane kick excites B1 at 1/80 amplitude.
- **Caveat:** the pinned uniform background is linearly unstable at this thickness (DERIVED); the hopfion is metastable only by symmetry.

### PHY-116: OOMMF with demag; ring + skyrmion string (commits `96f1f53`, `c352bdb`, `a4fbee6`)
- **Setup:**
  - Validated solver: OOMMF 2.1a0 with Oxs_DMI_T, Newell demag, free surfaces.
  - Zheng constants and geometry (CITED, including their Mumax scripts).
  - Block 320 × 320 × 180 nm, 5-nm cells.
- **Stage 1 (statics):**
  - An isolated hopfion keeps a closed ring but nucleates two Bloch-point-terminated axial string fragments; the Hopf integral goes 0.89 → 0.33–0.43, so it is **not a clean Q = 1**.
  - Zheng's motif, a ring around one through-going skyrmion string, is a local minimum at 150 and 200 mT (ring radius ≈ 98 nm).
  - **In a 400-nm footprint the ring unwinds**, so the ring is confinement-assisted at this grid.
- **Stage 2 (dynamics):** OOMMF RK45, α = 0.005, 1.5–2.5 ns ringdowns (0.4–0.67 GHz resolution); rotor, out-of-plane and in-plane kicks; per-cell FFT mode maps.
  - **Ring breathing R1 = 2.23 GHz (150 mT), ≈ 2.0 GHz (200 mT):** nearly field-flat, ring-localized.
  - **R2 = 3.26–3.32 GHz (150 mT), ≈ 3.1 GHz (200 mT, weak):** a ring–string hybrid partner with Δf ≈ 1.1 GHz, partly box-induced (four-lobed maps follow the square block).
  - String lines: S1 = 4.62 → 6.2 GHz (field-linear, FITTED from two points) and S2 ≈ 8.5 GHz.
  - The rotor and out-of-plane kicks give in-plane moment ≈ 10⁻⁹ (zero). The in-plane tilt excites R1 7–26× more weakly per unit drive.
  - Time-step check passed (≈ 10⁻⁵ of signal); the grid was not refined.
- **Comparison:** R1 ≈ 0.43 of the PHY-114 2D value at 200 mT and ≈ 0.36 of the bare Larmor scale 5.60 GHz. That is lower and flatter in field than the 2D proxy, plausibly from demag lowering the internal field.

![PHY-116: ringdown spectra, ring + string at 150 mT (rot, oop, ip kicks)](physics/fege_hopfion_demag_spectrum_150mT.png){width=88%}

![PHY-116: per-cell FFT mode maps at 150 mT (rotor kick); top xz cut, bottom mid-plane](physics/fege_hopfion_demag_modemap_150mT_rot.png){width=100%}

---

## 4. Current standing

**Ruled out (as far as these runs go):**

- **Knot as the electron:**
  - size fails by 6.5–8.3 orders (PHY-106);
  - the e* bound fails by 6×10⁴–3×10⁶ (PHY-101);
  - no α, length scale or charge emerges (PHY-89 to 94, 107).
- **Vacuum medium without a preferred frame:** no frame-free medium can drag a rigidly rotating invariant pattern (PHY-112 B), and the O(1) preferred frame needed is excluded by Lorentz-violation bounds (PHY-112 C).
- **Lock/release in the vacuum model at field-allowed damping:** absent (PHY-105, 109). The earlier gap was a damping-made pendulum effect (PHY-104).
- **Harmonic/golden structure in the knot spectrum:** consistent with chance (PHY-110 Step A).

**Survives:**

- **Spin-½ rotor (DERIVED within the model):** the Π-odd quantised rotor is J = ½-dominated (PHY-100), robust to the PHY-102/103 checks. Its physical relevance is unclear because ħ̃ is not fixed.
- **Magnet lock/release only with the lattice frame:** it needs a material rest frame (PHY-111/112). In FeGe the frame is the crystal, which cannot be rotated, and a uniform rotating field gives zero torque. So there is no lab test yet (PHY-113).
- **FeGe breathing-line prediction:**
  - The model's rotor is the LLG m = 0 breathing mode (PHY-114, DERIVED).
  - For a realistic ring + string at 150–200 mT, OOMMF gives ≈ 2.0–2.2 GHz, field-flat, a ≈ 3.1–3.3 GHz partner, and string lines (PHY-116).
  - Only out-of-plane rf excites them.
  - This is a micromagnetic prediction that does not depend on the speculative particle interpretation.

**Open issues and errata:**

1. **Duplicate PHY-111 label.** The knot mode-spectrum note (`8352002`, `knot-mode-spectrum-2026-12-07.md`) calls itself PHY-111 in its note and INDEX entry. It is PHY-110 Step A. PHY-111 proper is the shear-thickening medium (`6b11974`). Not yet fixed in INDEX.
2. **12% residual erratum.** PHY-100's "12% amplitude residual" of S_z + I_z (and PHY-93's 17%) was explained by PHY-102 as a Dirichlet-cube / Zeeman-tail artefact. Inside the knot it is 1.9–4.2%, falling as ~h². Brief 1's open problem "12–17% residual" is closed.
3. **Barrier correction** (spin-orbit-locking note):
   - The rigid barrier is not 2|E_DMI|: A/|E_DMI| = 1.04 / 0.953 / 0.873 for κ = 0.25 / 0.5 / 0.75, because of a rotation-invariant part of the DMI. Ramps use τ_ref ≡ |E_DMI| = 0.09643 as a fixed unit.
   - The grid-A string saddle 0.1692 was not converged (0.142 with pinned relaxation). Brief 1's "saddle 0.92 of rigid" is **withdrawn**; the relaxed/rigid ratio is 0.79–0.80 on grids B and C.
   - The absolute barrier is not converged (0.142 → 0.155 → 0.161).
4. **Model length scale.** Size is set by the unmeasured quartic (Skyrme) term, so the model's knot is 11 nm against FeGe's ≥ 70 nm (PHY-108). The FeGe work therefore switched to the real micromagnetic energy (PHY-114 to 116), which has no quartic term.
5. **PHY-116 limitations:** box-wall dependence (400 nm unwinds); 5-nm grid versus Zheng's 2–2.5 nm; short ringdowns; no temperature; the DMI sign convention between Mumax and OOMMF was not checked (UNVERIFIED).
6. **Missing comparisons:** quantitative hopfion spectral theory was not fetched. Only the abstract of Bo et al. APL 119, 212408 (2021) was used (https://scispace.com/papers/spin-excitation-spectrum-of-a-magnetic-hopfion-2y8vll7me1).

---

## 5. Specific questions for you

1. **α → η mapping (PHY-113).** We used η = 2αω₀ (a second-order damping rate) and β_C = 1/(4α²) to move between Gilbert damping and the reduced pendulum. Is this legitimate when the real dynamics are first-order LLG, where the "rotor" is a canonical pair (helicity, N) rather than an inertial coordinate? Would a correct treatment change the "release at 240–5300 GHz" conclusion?
2. **PHY-112 symmetry argument.** Claim: a locked axisymmetric knot co-rotating with the frame is a rigidly rotating pattern, so every Lorentz-invariant local density built from n is static, and no frame-free medium coupled to such densities can exert drag. Is this airtight? What about couplings to non-invariant (spin-index) currents, or nonlocal or retarded media? Is the Zel'dovich / rotational-superradiance loophole correctly dismissed?
3. **Rotor → breathing (PHY-114).** Is the identification right that the second-order model's internal-phase rotor maps, under LLG, to the m = 0 helicity–breathing mode with ω = √(k_β k_N)? Or does gyrotropic first-order dynamics make this a category error, given that the "rotor" has no inertia in LLG?
4. **0.82 vs 0.84 of the gap.** The model rotor is 0.82 of its gap; the 2D FeGe breathing is 0.848 / 0.833 of its gap. Is this agreement meaningful, or is "sub-gap m = 0 mode at ~0.8 of the gap" generic for any soliton in a gapped ferromagnet? We think it is likely generic. Please confirm or refute.
5. **Box-wall dependence (PHY-116).** The ring + string survives at 320 nm and unwinds at 400 nm; the R0 and R2 modes show four-fold box lobes. Is a single-string hopfion ring expected to be metastable in an extended 180-nm FeGe plate at all? (Zheng mostly observe rings around several strings.) Is R1 ≈ 2 GHz plausibly intrinsic, or likely a box mode too?
6. **Novelty.** Is the FeGe prediction new, given the existing literature on skyrmion and hopfion breathing modes?
   - Breathing modes of skyrmions and skyrmion tubes are well known (for example Mochizuki 2012, Onose 2012 and Schwarze 2015; these references are recalled, not fetched this session, so UNVERIFIED).
   - Hopfion spectra have been computed: Bo et al. 2021 (abstract fetched); Sobucki et al. 2022 (title only).
   - What would make the ring + string breathing line a non-trivial test, rather than just "micromagnetics predicts micromagnetics"?
7. **Decisive experiment.** What single measurement would most sharply test anything here? Candidates:
   - out-of-plane-rf FMR / BLS on a FeGe lamella with a confirmed ring + string, looking for a field-flat ≈ 2 GHz line absent without the ring;
   - time-resolved Lorentz TEM;
   - something else entirely.
   Is there any experiment that tests the *particle* part of the idea rather than just magnetism?
8. **What are we missing?**
   - Errors in the Hopf-charge diagnostics (masked Whitehead integral, not quantized in canted backgrounds).
   - Whether OOMMF's Oxs_DMI_T boundary conditions at free surfaces are right for FeGe.
   - Whether the 0.2-ns transient cut biases the peaks.
   - Any result above whose label should be downgraded (e.g. DERIVED → ASSUMED).
9. **Overall.** Given the negatives, is there any version of "particles as knots with lock/release" that is still worth Dan's time? Or should the project be reframed as "hopfion dynamics in chiral magnets" with no particle-physics claims?

Please answer with: errors found (ranked), what is salvageable, and the single most informative next calculation or measurement.

---

## 6. Repo links (branch `hyperfield-stages`)

Raw files (for direct reading). Prefix every path with https://raw.githubusercontent.com/dawimberly/Unified-field-theory/hyperfield-stages/docs/chatgpt/

| Run | File |
|---|---|
| Brief 1 | claude-brief-2026-12-06.md |
| Index | INDEX.md |
| PHY-102 | generator-scan-2026-12-06.md |
| PHY-103 | inertia-check-2026-12-06.md |
| PHY-104 | hysteresis-pendulum-2026-12-06.md |
| PHY-105 | radiation-damping-2026-12-06.md |
| PHY-106 | size-and-delay-residual-2026-12-06.md |
| PHY-107 | moving-knot-efield-2026-12-06.md |
| PHY-108 | chiral-magnet-mapping-2026-12-06.md |
| PHY-109 | zero-damping-energy-2026-12-06.md |
| PHY-110 Step A | knot-mode-spectrum-2026-12-07.md |
| PHY-110 | medium-damping-2026-12-07.md |
| PHY-111 | shear-thickening-medium-2026-12-07.md |
| PHY-112 | vacuum-medium-ruleout-2026-12-07.md |
| PHY-113 | fege-lock-release-prediction-2026-12-07.md |
| PHY-114 | fege-rotor-resonance-2026-12-07.md |
| PHY-115 | fege-hopfion-3d-breathing-2026-12-07.md |
| PHY-116 | fege-hopfion-demag-2026-12-07.md |
| Earlier model notes (barrier erratum) | spin-orbit-locking-2026-12-06.md |
| PHY-100 rotor (12% erratum) | rotor-spectrum-2026-12-06.md |

Example: https://raw.githubusercontent.com/dawimberly/Unified-field-theory/hyperfield-stages/docs/chatgpt/fege-hopfion-demag-2026-12-07.md

Scripts are in docs/chatgpt/physics/ (e.g. fege_hopfion_oommf.py, fege_hopfion_oommf_dyn.py, fege_rotor_llg.py, fege_hopfion_3d.py). This brief: claude-brief-2-2026-12-07.md and claude-brief-2-2026-12-07.pdf in the same folder.
