# Can a vacuum medium give lock/release without a preferred rest frame? (PHY-112, 2026-12-07, PRELIMINARY)

> **Erratum 2026-12-07 (Claude review 2):** Part (B) is derived only for couplings to O(3)-invariant densities, not in general. The base Lagrangian (DMI, Zeeman) already has an O(1) preferred frame, so the vacuum reading was excluded before the medium test. An isovector bath (G n·φ) is an OPEN, untested conjecture; its zero-isospin-chemical-potential state is preferred in isospin space, so the Lorentz bounds of (C) do not apply to it. See [claude-review-2-errata-2026-12-07.md](claude-review-2-errata-2026-12-07.md).

Dan: "rule it out before we drop it." This follows PHY-111 (6b11974), where a medium with a lab rest frame brought back release with a gap of about 0.23–0.26.

**Single question:** can a vacuum medium (Lorentz-invariant, with no preferred frame) produce lock/release under the PHY-87 rotating-DMI drive?

Files: script `physics/frame_free_medium.py`; report `physics/vacuum_medium_ruleout_report.py`; results `physics/vacuum_medium_ruleout_results.txt`. Part A reuses `physics/shear_thickening_medium.py` with `DT=0.02`.

## (A) Robustness of the PHY-111 rest-frame result versus dt

Setup: T = 100, Ω 0 → 0.8 → 0, G = 8. In the table, + means up-ramp and − means down-ramp. "Closure" = W − (ΔH + D), relative to the maximum work W.

| case | dt | release Ω | recapture Ω | gap | closure |
|---|---|---|---|---|---|
| Newtonian ν₀ = 1.0 | 0.04 | −0.774 | −0.541 | 0.234 | −16.3% |
| Newtonian ν₀ = 1.0 | 0.02 | +0.794 (at the peak) | −0.605 | 0.189 | −7.7% |
| thickening ν₀ = 0.3, s_c = 0.3, p = 2 | 0.04 | −0.781 | −0.518 | 0.262 | −20.2% |
| thickening ν₀ = 0.3, s_c = 0.3, p = 2 | 0.02 | −0.776 | −0.504 | 0.272 | −10.0% |

- **The closure error halves with dt.** It is first order, and Richardson extrapolation to dt → 0 gives ≈ 0 to 1%. So the PHY-111 energy budget closes in the limit; it was a time-step artefact, not missing physics.
- **The gap survives in both cases.**
  - Thickening: 0.262 → 0.272, Richardson ≈ 0.28. Stable.
  - Newtonian: 0.234 → 0.189, Richardson ≈ 0.14. It shrinks with dt but stays nonzero.
- So at dt = 0.02 the thickening gap (0.27) is clearly larger than the Newtonian one (0.19). The nonlinearity therefore matters somewhat more than PHY-111 concluded at dt = 0.04 (0.26 vs 0.23).
- The release threshold still sits at the top of the ramp (Ω ≈ 0.78–0.79).
- dt = 0.01 was **not run**: the box has a single core and it would have taken about 25–40 minutes. FITTED/PRELIMINARY.

## (B) Frame-free nonlinear medium

### DERIVED: the co-rotating axisymmetric knot is a stationary source

1. **Symmetry.** The model (exchange, quartic, isotropic DMI, Zeeman along e₃) is invariant under a combined rotation about z of space and spin. The relaxed knot obeys R_γ m(R_{−γ}x) = m(x).
2. **The locked lab configuration is a rigid spatial rotation.** Locked to the frame, the lab field is n(x,t) = R_{−α(t)} m(x). Setting γ = −α in the symmetry gives n(x,t) = m(R_{−α(t)} x). So the internal rotation is the same as a rigid rotation of the pattern about its own axis.
3. **Invariant densities don't change.** Any local density built from n that is invariant under the combined rotation (energy density, |∂ₜn|², ∂_μn·∂^μn, Faddeev, DMI, Zeeman) is axisymmetric. A rigid rotation therefore leaves it unchanged, and **the source is exactly static during steady co-rotation**.
4. **Consequence for any covariant medium.** Take any medium whose own dynamics are time-translation invariant and that starts in its vacuum: a linear, K-essence, DBI or other nonlinear scalar coupled to such densities. A static source drives it only to a static dressed state, so there is no energy flux to infinity and **no drag at any Ω, whatever the nonlinearity**. Nonlinearity cannot turn a static source into a radiating one unless the medium itself goes unstable. Only transients (dΩ/dt, lag oscillations) radiate, and those just damp wobbles (as in PHY-110).
5. **Why PHY-111 is different.** There ψ couples to the components of n, which are not invariant, in a fixed lab frame. Those components do rotate, so the knot drags them. That is exactly the rest frame.

### Zel'dovich / superradiant rotational friction: does it apply?

- Rotational friction against a frame-free vacuum needs a **non-axisymmetric** time-dependent source (azimuthal number m ≠ 0) coupled to a field that is gapless at frequency mΩ.
- Our scalar channels have m = 0 (step 3), so the route is **closed** for them.
- The route is open only for channels that carry n's internal (spin) index:
  - The components n_⊥ rotate as an m = 1 pattern. A gapless field χ_a coupled as χ_a(n_a − δ_a3) would radiate at Ω.
  - But such a field needs a preferred internal axis (e₃, set by the applied field), and its mode is a magnon-like Goldstone mode.
  - In this model that channel is n's **own** magnon continuum, which has a gap ω_g = 0.433. It opens only for Ω > ω_g, which is the Zel'dovich-type threshold.
  - PHY-109 already measured it: at η = 0 and T = 100 there was **no release** up to Ω = 0.8, and the sponge loss rose smoothly through ω_g.
- So the threshold route exists but is far too weak to give release in the model's own vacuum (CITED from PHY-109, committed).

### Numerical check

- **Medium:** a relativistic scalar χ with the light speed c = 1 of n's kinetic term, and a DBI-type kinetic term K(X) = (1 − √(1 − 2bX))/b with b = 20. K′ = (1 − 2bX)^{−1/2} stiffens without limit as χ_t → 1/√b, which is the frame-free analogue of shear thickening.
- **Coupling:** −Gχ(ρ − ρ₀), with ρ the DMI density (invariant under the combined rotation). ASSUMED. ρ is a spatial pseudoscalar, not a Lorentz scalar, but the model's DMI term already breaks boosts. The medium is boost-invariant and starts in its vacuum χ = 0.
- **Grid and boundary:** 101³ medium grid with a sponge at r > 8. No damping on n.
- **Ramp and constants:** T = 40 ramp (time cap). New constants set by hand: G, b.

| Ω (up-ramp) | lag with DBI medium, G = 0.25 | lag without medium (PHY-109, η = 0, T = 40) |
|---|---|---|
| 0.19 | 20.7° | 20.8° |
| 0.40 | 39.6° | 39.8° |
| 0.59 | 39.5° | 40.0° |
| 0.80 | 41.9° | 43.7° |

- **No drag on co-rotation.** The up-ramp lag matches the medium-free run to within ≤ 2°. The medium holds only about 1.7e-3 of energy at the peak and absorbs 9e-5. This is FITTED agreement with the DERIVED stationarity.
- **The only release is inertial, as in the baseline.** The baseline releases once on the down-ramp at Ω = 0.19 and never relocks. With DBI it releases once at Ω = 0.24 on the down-ramp, also with no relock. That is the PHY-109 overshoot, not drag-driven, and there is no hysteresis loop.
- **Honest negatives:**
  - With G = 0.5 the run went numerically unstable just after the peak (t ≈ 20–30). Up to the peak its lags also matched the baseline: 15.5/36.9/40.6/41.5/43.9° against 15.5/36.9/40.0/40.5/43.7°.
  - In the G = 0.25 run the χ field blew up at t ≈ 38.5, after the release at t ≈ 34. This is probably the DBI singularity at χ_t → 1/√b on the grid. Outputs are kept in `runs/ffm/unstable/`.

**(B) verdict: no lock/release from a frame-free medium.** Steady co-rotation is drag-free (DERIVED; confirmed numerically to within 2°).

## (C) Observational bound, if a rest frame is required

All of the following is CITED from sources fetched this session:

- **Nagel et al., Nat. Commun. 6, 8174 (2015), arXiv:1412.6954** (https://arxiv.org/abs/1412.6954): a modern Michelson–Morley test.
  - Δν/ν = (9.2 ± 10.7)×10⁻¹⁹ (95% CI).
  - SME photon sector: κ̃_e− components at the few×10⁻¹⁸ level (e.g. κ̃_e−^XY = −0.7(1.6)×10⁻¹⁸); boost coefficients κ̃_o+ at the 10⁻¹⁴ level (e.g. κ̃_o+^YZ = −2.0(1.6)×10⁻¹⁴); κ̃_tr = −6.0(4.0)×10⁻¹⁰.
  - Earth's orbital speed β⊕ = 9.9×10⁻⁵, as quoted there.
- **Kostelecký & Russell, "Data Tables for Lorentz and CPT Violation", arXiv:0801.0287** (https://arxiv.org/abs/0801.0287): I fetched only the title. No matter-sector values were extracted, so **none are used** (dropped as unverified).

**What the model needs (DERIVED from PHY-111 numbers):**
- Release with Ω_max = 0.8 needs ν ≈ 1. The rotor drag rate is then γ = ν⟨u,u⟩h³/I = 71/318 ≈ 0.22 per time unit, against the rotor frequency ω ≈ 0.354. So γ/ω ≈ 0.6 (Q ≈ 1.6).
- **The preferred-frame coupling has to be order one.** The knot loses a sizeable fraction of its rotational energy to the frame every cycle.

**Comparison:**
- *Electron/particle mapping:*
  - If the knot is an elementary particle and its rotor is spin, an O(1) frame-fixed drag on internal rotation is an O(1) Lorentz violation in that sector.
  - Any such frame also makes velocity-dependent effects of order (coupling)×β⊕ ~ 10⁻⁴ as Earth moves.
  - Measured photon-sector anisotropy is ≲ 10⁻¹⁸ (orientation) and ≲ 10⁻¹⁴ (boost).
  - **A direct comparison is not strictly meaningful.** The drag is dissipative and acts on the knot, while the SME coefficients are conservative and the bounds above are for photons. Matter-sector bounds were not verified this session.
  - Even so, a frame strong enough to give release would sit about 10–14 orders of magnitude above the scale of the photon-sector limits, unless it couples to knots and to nothing else. ASSUMED interpretation; UNVERIFIED for the matter sector.
- *Magnet mapping (PHY-108, FeGe, t_unit = 3.56 ps, committed):*
  - γ ≈ 0.22/3.56 ps ≈ 6×10¹⁰ s⁻¹.
  - Here the rest frame is the crystal lattice, a material frame. Damping of this kind is ordinary in magnets and violates no Lorentz bound. No measured FeGe damping was fetched this session, so there is no quantitative comparison.

## Verdict (PRELIMINARY)

**SURVIVES only with a material frame (magnets).**
- A frame-free (Lorentz-invariant) vacuum medium coupled to the knot's invariant densities gives **no** lock/release: co-rotation is stationary (DERIVED, verified to within 2°).
- The Zel'dovich route needs Ω > ω_g in a spin-index channel and is too weak (PHY-109).
- A rest-frame medium does give release with a gap that survives halving dt (0.19 Newtonian, 0.27 thickening at dt = 0.02, with closure converging at first order). But it needs an O(1) preferred frame, which is untenable for the vacuum if the knots are particles, and natural in a magnet, where the lattice is the frame.

## Caveats

- Single grid, coarse runs. DBI runs use a T = 40 ramp (not T = 100); G = 0.5 is unstable, and in the G = 0.25 run the χ field blew up after the release.
- Only scalar media were tested. The spin-index Goldstone channel was argued, not simulated.
- No τ_c paper edits.
