# FeGe lock/release prediction with measured Gilbert damping (PHY-113, 2026-12-07, PRELIMINARY)

> **Erratum 2026-12-07 (Claude review 2):** The GHz conversions are not meaningful (model knot 11 nm vs ≥ 70 nm FeGe hopfions); the 240–5300 GHz range only reflects the α spread; in LLG a lattice rotation is a Barnett field plus advection, not a pendulum torque. See [claude-review-2-errata-2026-12-07.md](claude-review-2-errata-2026-12-07.md).

**Question.** Take FeGe's MEASURED damping α as the allowed drag (PHY-112 found that the lattice is the rest frame). Would a hopfion in FeGe lock to a rotating drive and then release with hysteresis? If so, at what frequency (in GHz) and what field?

Files: script `physics/fege_lock_release.py`; results `physics/fege_lock_release_results.txt`. The full-field runs use the existing PHY-104 code `physics/pendulum_pde.py`, unchanged.

## 1. Inputs (CITED, all fetched this session)

**Material constants:**
- A = 4.75 pJ/m, D = 0.853 mJ/m², Ms = 384 kA/m. Zheng et al., Nature 623, 718 (2023), Methods: https://pmc.ncbi.nlm.nih.gov/articles/PMC10665190/ . Their hopfions sit in 180-nm plates at T = 180–200 K, with about 200 mT for holography.
- γ_e = 1.76085962784×10¹¹ s⁻¹T⁻¹. NIST CODATA: https://physics.nist.gov/cgi-bin/cuu/Value?gammae

**Gilbert damping α for FeGe:**

| α | sample | temperature | source |
|---|---|---|---|
| 0.066 ± 0.003 | B20 single crystal | 264 K | Turgut et al., JAP 122, 183902 (2017), https://pubs.aip.org/aip/jap/article/122/18/183902/144388 (publisher text via search excerpt) |
| 0.021 ± 0.005 | sputtered film on Si(111) | 263 K | quoted in the same excerpt |
| 0.0036 ± 0.0003 | film on MgO | 310 K | Zhang et al., quoted in the same excerpt |
| 0.038 ± 0.005 | thin film | 258 K | Turgut et al., PRB 95, 134416 (2017) (search excerpt only) |
| 0.003 ± 0.001 (out of plane); 0.0185 (in plane) | strained epitaxial film, 72 nm | room temperature | Budhathoki et al., JMMM 564, 170053 (2022), https://par.nsf.gov/servlets/purl/10417678 (PDF fetched) |

**Range used: α = 0.003–0.066.** The mid value is 0.021. Only the 0.066 value is bulk; the rest are films.

## 2. Mapping and pendulum prediction

**Mapping α → η** (DERIVED for a circularly polarised precessional mode; ellipticity factor ξ ASSUMED = 1):
- An LLG mode at ω₀ decays in amplitude at αω₀. The pendulum θ'' + ηθ' + ω₀²θ = 0 decays at η/2.
- So η = 2αξω₀ and **β_C = (ω₀/η)² = 1/(4α²ξ²)**, which is unit-free.
- An elliptical rotor (θ ↔ N exchange) has ξ > 1, which lowers β_C.

**Units** (the PHY-108 map, re-derived from the inputs above):
- L = κA/D = 2.78 nm; B_D = 0.1995 T; model field B = 4B_D = 0.80 T; t_unit = Ms L²/(γA) = 3.56 ps.
- One model rad per time unit = 44.7 GHz, using the naive second-order map f = Ω/(2π t_unit). ASSUMED.

| α | β_C | η (PHY-87 code, ω₀ = 0.717) | release Ω_ud = ω₀/(2α) | release frequency | recapture Ω_r = 4ω₀/π | recapture frequency | Larmor-equivalent ΔB, release / recapture |
|---|---|---|---|---|---|---|---|
| 0.003 | 27 800 | 0.0043 | 120 | 5300 GHz | 0.913 | 40.8 GHz | 191 T / 1.46 T |
| 0.0036 | 19 300 | 0.0052 | 100 | 4500 GHz | 0.913 | 40.8 GHz | 159 T / 1.46 T |
| 0.021 | 567 | 0.030 | 17.1 | 760 GHz | 0.913 | 40.8 GHz | 27 T / 1.46 T |
| 0.038 | 173 | 0.055 | 9.4 | 420 GHz | 0.913 | 40.8 GHz | 15 T / 1.46 T |
| 0.066 | 57 | 0.095 | 5.4 | 240 GHz | 0.913 | 40.8 GHz | 8.7 T / 1.46 T |

- **Hysteresis exists on paper** (β_C ≫ 1 for every measured α). The pendulum gap is about 1 − 8α/π, i.e. 0.83–0.99 of Ω_ud.
- **The recapture frequency does not depend on α** (DERIVED): Ω_r = 4ω₀/π.
- **But every number lies above FeGe's magnon band**, whose bottom is at 16.8 GHz (PHY-108). In the model the release needs 5–120 times the rotor frequency, so the rigid-rotor pendulum is outside its validity range. Before the drag can pull the knot off, the drive would pump magnons and deform the knot.
- In the full-kinetic model the rotor itself sits at 0.354, about 15.8 GHz on the naive map. That is just below the gap, as PHY-108 found.

## 3. Full-field check (grid A, κ = 0.5, M = 1, PHY-104 code, η = 0.030 ↔ α = 0.021)

The drive ramps i = Ω/Ω_ud from 0 to 1.5 and back to 0. Ω_ud = 17.14, as the code computes it.

| run | ramp acceleration dΩ/dt vs ω₀² = 0.514 | PDE release i (Ω) | PDE recapture i | PDE gap | pendulum ODE, same ramp |
|---|---|---|---|---|---|
| T = 100 | 0.51, about 1 × ω₀² | 0.138 (Ω = 2.37) | 0.132 | 0.006 (38 slips) | 0.144 / 0.150 / −0.006 |
| T = 400 | 0.13 | 0.134 (Ω = 2.29) | 0.098 (Ω = 1.67) | 0.036 (141 slips) | 0.824 / 0.057 / 0.767 |
| T = 4000 | 0.013 | not run (would take more than 60 minutes) | – | – | 0.989 / 0.059 / 0.930 |

- **T = 100:** the PDE and the pendulum ODE happen to agree (release 0.138 vs 0.144, gap about 0). For the ODE this is inertial release, because the ramp's angular acceleration equals ω₀².
- **T = 400 shows the PDE release is not the pendulum's.** With the ramp 4× slower, the ODE moves its release to i = 0.82 (gap 0.77). The PDE still releases at **Ω ≈ 2.3 (i = 0.134)**, the same as at T = 100. It recaptures at **Ω = 1.67**, a gap of ΔΩ ≈ 0.62.
- PHY-104 at η = 0.05 (T = 200) gave the same picture: release Ω = 0.213 × 10.3 = 2.19, recapture 1.82, gap 0.036 in i.
- **So the knot has an intrinsic release threshold at Ω ≈ 2.2–2.4 (recapture 1.7–1.8), independent of η (0.03–0.05) and of ramp rate.** It is knot-specific (FITTED from 3 runs), not RCSJ. The cause is UNVERIFIED; the likely cause is the frame rotation running far above the internal-mode and magnon frequencies, so that the knot can no longer follow.
- The Hopf charge stays 1.0000 in every run, so the knot survives the slipping.
- On the naive map: **release ≈ 100–106 GHz, recapture ≈ 75–81 GHz, gap ≈ 20–28 GHz**. All of these lie above the 16.8-GHz magnon band.

## 4. Lab realisability: honest negatives (DERIVED)

- **A rotating uniform in-plane field cannot lock the rotor, at any order.**
  - A uniform field at angle θ, followed by a joint space-and-spin rotation by −θ, maps the knot onto itself (axial symmetry) and leaves the uniform field unchanged. So the energy cannot depend on θ.
  - At linear order this is already visible: ∫n_x = ∫n_y = 0 to machine precision on the grid-A knot (−4.5×10⁻¹⁵ and −7.3×10⁻¹⁵).
  - A uniform rotating in-plane field (circularly polarised microwave) therefore exerts no locking torque on the hopfion rotor. It excites the background and the gyration and breathing modes instead.
- **The PHY-87 rotating-DMI frame has no lab knob.** DMI is fixed to the lattice (PHY-108).
- **The field-step (Larmor) equivalent is not exact once damping is included.** A static ΔB along the axis is equivalent to a rotating frame only for undamped LLG. With Gilbert damping, the lab dynamics relax to a static state, so they cannot sustain slipping. The ΔB column above is an order-of-magnitude label only (UNVERIFIED as a drive).

## 5. Rescaling to real knot size (ASSUMED, UNVERIFIED)

- The model knot is about 11 nm across at 0.8 T. Real FeGe rings are 70 nm or larger at about 0.2 T.
- If the frequencies scale like exchange, ∝ R⁻², the 40.8-GHz recapture scale becomes about 1.0 GHz (factor (11/70)²).
- If they scale with field instead (×0.25), it becomes about 10 GHz.
- The measured FeGe skyrmion resonances lie between those two: CW at 2–4 GHz and CCW at 1–2 GHz (Turgut, JAP 2017, same excerpt). That is the only relevant experiment fetched: microwave absorption with an in-plane rf field, in the skyrmion phase. It measures **resonances, not lock/release**. No rotating-field lock/release experiment on B20 hopfions was found this session.

## Verdict (PRELIMINARY)

**No falsifiable lock/release prediction for FeGe in the form asked. There is a model-level hysteresis number, but no lab drive to test it.**
1. With measured α (0.003–0.066), the pendulum gives strong hysteresis (β_C = 57–28 000). But release would need a drive at 240–5300 GHz (naive map). That is far above the 16.8-GHz magnon band, where the rigid-rotor picture fails.
2. The full-field knot does **not** follow the pendulum at FeGe-like damping. It releases at an intrinsic Ω ≈ 2.3 and recaptures at about 1.7, with a gap ΔΩ ≈ 0.6, whatever η (0.03–0.05) and the ramp rate. On the naive map that is release about 100 GHz, recapture about 75 GHz, gap about 25 GHz: a model-level hysteresis prediction.
   - It sits 5–6× above FeGe's 16.8-GHz magnon band.
   - It needs a 3–4 T Larmor-equivalent frame rotation.
   - The model knot is 11 nm and the real one 70 nm or more, so a real ring would be roughly 2–25 GHz under the two scalings in §5. UNVERIFIED.
3. There is no lab drive that couples to the rotor: the DMI frame cannot be rotated, and a uniform rotating field gives zero torque by symmetry.

**What survives as testable:**
- The rotor should appear as a sharp resonance just below the magnon band (PHY-108). Its Q ≈ 1/(2α) is about 8–170 for the measured α (DERIVED, ξ = 1).
- Any α-independent recapture scale (Ω_r = 4ω₀/π) would only be visible with a non-uniform or texture-locked drive, which has not been designed.

## Caveats

- Second-order model vs first-order LLG, the frequency map, and ξ = 1 are all ASSUMED.
- The model's knot size and field do not match real FeGe hopfions (PHY-108), so absolute GHz values are UNVERIFIED.
- Some α values come from search excerpts, not the full text.
- One η value, single grid, no tuning. No τ_c paper edits.
