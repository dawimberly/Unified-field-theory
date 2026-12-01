# Superfluid + superconducting spacetime as "the 4th dimension" — audit (2026-12-01)

**Hypothesis (Dan, ASSUMED for evaluation):** spacetime is a non-Newtonian *superfluid* that is also *superconducting* (one fluid), and this fluid *is* the 4th dimension. Follow-ups: light must cross the fluid with no resistance, and mass might be "resistance" (ohms, friction, gravity).

Script: [`physics/superfluid_spacetime_checks.py`](physics/superfluid_spacetime_checks.py). It uses only the standard library and fits nothing. Every number below comes from that script or from a source fetched on 2026-12-01 (quoted). Labels: **DERIVED**, **CITED**, **ASSUMED**, **FITTED** (none), **UNVERIFIED**.

## Verdict in one paragraph

- **The superfluid part is a real research program,** and it does fix the blowup problem. A Gross–Pitaevskii (GP)-type superfluid cannot blow up, and quantized vortices cap the flow speed.
- **The superconducting part is already in the Standard Model.** The electroweak vacuum is a superconductor for W and Z, through the Anderson–Higgs mechanism. QCD's vacuum is modelled as a *dual* superconductor. For electromagnetism, though, the vacuum is not superconducting on any scale below 2×10¹¹ m.
- **"The fluid is the 4th dimension"** is coherent only as *emergent time from the flow*, i.e. a preferred-frame analog spacetime. Even then it buys nothing new unless its Lorentz violation sits near the Planck scale.
- **The hard negative:** the release time τ_c = 0.35–0.9 as cannot be a property of the vacuum fluid. Read as a healing time, it is excluded by about 10²². Read as a viscoelastic relaxation time, it is excluded by about 10⁵⁴. If τ_c exists, it belongs to matter (the bound state), not to the fluid.

## 1. Superfluid-vacuum literature: what it gets and where it fails (CITED)

- **Volovik** (arXiv [gr-qc/0005091](https://arxiv.org/abs/gr-qc/0005091)): "In the extreme limit of low energy the condensed matter system of special universality class acquires all the symmetries, which we know today in high energy physics: Lorentz invariance, gauge invariance, general covariance, etc. The chiral fermions as well as gauge bosons and gravity field arise as fermionic and bosonic collective modes." He is also explicit about the limit: "the effective theory cannot give any prediction for the vacuum energy and thus for the cosmological constant."
- **Barceló–Liberati–Visser, *Analogue Gravity*** ([gr-qc/0505065](https://arxiv.org/abs/gr-qc/0505065)): analogue models capture "the kinematic features that have to do with how fields … are defined on curved spacetime, and the sine qua non of any analogue model is the existence of some 'effective metric'." Their failure mode, verbatim: "in Einstein gravity the spacetime metric is related to the distribution of matter by the nonlinear Einstein–Hilbert differential equations. In contrast, in the present context, the acoustic metric is related to the distribution of matter in a simple algebraic fashion." In short, they get the *kinematics* but not the *dynamics*.
- **Zloshchastiev** (logarithmic superfluid vacuum; [0906.4282](https://arxiv.org/abs/0906.4282)): "We demonstrate the emergence of the evolution time … such time parametrization is essentially energy-dependent and becomes global only asymptotically … Similar thing happens to the Lorentz invariance." The [Wikipedia SVT page](https://en.wikipedia.org/wiki/Superfluid_vacuum_theory) adds: "in the logarithmic superfluid the maximal velocity of fluctuations is constant in the leading (classical) order."
- **Huang, *A Superfluid Universe*** ([World Scientific 2016](https://www.worldscientific.com/worldscibooks/10.1142/10249)): "a theory describing the universe as a quantum superfluid, and how dark energy and dark matter arise". Its chapters include "Superconductivity", "Higgs mechanism", "The vortex tangle: quantum turbulence" and "Quantum vorticity in the universe". The book's equations are not checked here (**UNVERIFIED**).
- **Failure mode for emergent gravitons, Weinberg–Witten** ([Wikipedia](https://en.wikipedia.org/wiki/Weinberg%E2%80%93Witten_theorem)): "massless particles with spin j > 1 cannot carry a Lorentz-covariant stress-energy … usually interpreted to mean that the graviton (j = 2) cannot be a composite particle." Analog models escape it because "these theories are not Lorentz covariant", but "the violation of Lorentz covariance, however, usually leads to other problems." That trade-off is exactly what Section 5 tests.
- **Universality problem (DERIVED from CITED):** every species (photon, graviton, electron, …) must see the *same* limiting speed. GW170817 gives (c_g − c)/c between −3×10⁻¹⁵ and +7×10⁻¹⁶ ([1710.05834](https://arxiv.org/abs/1710.05834)). In a fluid, nothing forces different modes to share one sound speed.

## 2. Regulator: does the superfluid stop Navier–Stokes-type blowup?

- **CITED:** the GP equation is the cubic nonlinear Schrödinger equation (NLS) ([Wikipedia GPE](https://en.wikipedia.org/wiki/Gross%E2%80%93Pitaevskii_equation): "sometimes referred to as the nonlinear Schrödinger equation"). For the *defocusing* (repulsive) cubic NLS on ℝ³: "global well-posedness of (1.1) for s ≥ 1 … follows immediately from energy conservation law. Scattering in energy space or above is proved by Ginibre and Velo" ([arXiv 1111.4021](https://arxiv.org/abs/1111.4021)). **No finite-time blowup for finite-energy data.**
- **CITED:** healing length ξ = ħ/√(2 m n g). It "determines the size of vortices that can form in a superfluid" (Wikipedia GPE). Landau criterion: v_c = min_p ε(p)/p. For Bogoliubov ε = √((cp)² + (p²/2m)²), "the critical velocity is the speed of sound" ([Illustrated Physics essay](https://www.illustrated-physics.com/essays/the-speed-below-which-nothing-can-be-made/); also [NII lecture notes, Ch. 5](https://www.nii.ac.jp/qis/first-quantum/e/forStudents/lecture/pdf/qis385/QIS385_chap5.pdf)).
- **DERIVED:** circulation is quantized, κ = h/m, so v(r) = ħ/(m r). With ξ = ħ/(√2 m c_s), the speed at the core edge is v(ξ) = √2 c_s, and inside the core the density goes to zero. Vorticity is confined to lines of fixed thickness ξ, and the speed cannot run away. This is a *dispersive* regulator (quantum pressure), not a viscous one.
- **What scale it must be (DERIVED):** mathematically any ξ > 0 works. Physically, if light and gravitons are phonons of this fluid, the Bogoliubov term is a quadratic, superluminal Lorentz-violating (LIV) term with E_LIV,2 = 2mc² = √2 ħc/ξ. LHAASO requires E_LIV,2 > 10⁻³ M_Pl = 1.22×10²⁵ eV, so **ξ < 2.29×10⁻³² m ≈ 1400 ℓ_Pl and ξ/c < 7.6×10⁻⁴¹ s.** Coincidence flag: "≈1400 Planck lengths" is *by construction*, because LHAASO quotes its bound as a fraction of M_Pl.
- **Verdict:** ✅ the superfluid version does regulate blowup, and better than a viscous "Silly Putty" version (Section 3). It works only if the core size is near or below about 10⁻³² m.

## 3. Non-Newtonian / viscous vacuum is very strongly constrained

- **CITED:** Liberati & Maccione ([1309.7296](https://arxiv.org/abs/1309.7296)): "dispersive effects can only arise if also dissipative effects are present." Their "spacetime viscosity" dispersion is ω² = c²k² − iσ₂c²k³/M_Pl, with σ₂ = (4ν₂M_Pl)/(3c). Bounds: "σ₂ ≤ … ≈ 1.3×10⁻²⁶" (Crab, 80 TeV) and "of the order of 3×10⁻³⁰" (Mkn 501).
- **DERIVED:** the effective viscous length is ℓ_ν = σ₂ ℓ_Pl ≤ 4.9×10⁻⁶⁵ m. A Maxwell viscoelastic vacuum with relaxation time τ_c (ν₂ = c²τ_c, **ASSUMED** mapping) would give σ₂ ≈ 0.9–2.2×10²⁵, **excluded by about 3–7×10⁵⁴**.
- **Verdict:** a *dissipative* non-Newtonian vacuum (oobleck, Silly Putty, Maxwell or Bingham fluids) is effectively dead. A *superfluid* survives because its non-Newtonian behavior is a threshold (v_c) plus dispersion, with zero viscosity below threshold. That matches Dan's "light crosses with no resistance".

## 4. Superconductivity in the same fluid (CITED + DERIVED)

- **Anderson–Higgs** ([Wikipedia Higgs mechanism](https://en.wikipedia.org/wiki/Higgs_mechanism)): "A superconductor does not allow penetration by external magnetic fields (the Meissner effect). This strange observation implies that the electromagnetic field somehow becomes short-ranged." Also: "The Higgs mechanism occurs whenever a charged field has a vacuum expectation value. In the non-relativistic context this is a superconductor, more formally known as the Landau model of a charged Bose–Einstein condensate."
- **Already real (DERIVED from PDG 2024, [summary table](https://pdg.lbl.gov/2024/tables/rpp2024-sum-gauge-higgs-bosons.pdf)):** m_W = 80.3692 GeV and m_Z = 91.1880 GeV give Meissner lengths ħc/m of 2.46×10⁻¹⁸ m and 2.16×10⁻¹⁸ m. **The vacuum is literally a superconductor for the weak force.** The photon is the unbroken combination.
- **For electromagnetism:** PDG gives a photon "Mass m < 1 × 10⁻¹⁸ eV" ([listing](https://pdg.lbl.gov/2024/listings/rpp2024-list-photon.pdf), "λ̄_C = (1.973 × 10⁻⁷ m)×(1 eV/m_γ)"), so the EM penetration length is > 1.97×10¹¹ m. Likewise the graviton mass < 1.76×10⁻²³ eV puts the gravity screening length > 1.1×10¹⁶ m. **An EM-superconducting vacuum is excluded below roughly the Earth–Sun scale.**
- **Two-component "superconducting superfluid" exists as a concept** (Babaev, Sudbø & Ashcroft, [cond-mat/0410408](https://arxiv.org/abs/cond-mat/0410408)): liquid metallic hydrogen "cannot be categorized exclusively as a superconductor or superfluid … we have an Abrikosov lattice of composite vortices, which we may call a superconducting superfluid because of the coexistence of a neutral and charged modes." Dan's "same fluid" idea therefore has a precise condensed-matter template: one neutral (superfluid) mode and one charged (superconducting) mode.
- **QCD confinement as a dual superconductor** ([Wikipedia](https://en.wikipedia.org/wiki/Dual_superconductor_model)): "the Meissner effect tries to expel electric field lines … the electric field lines get compressed to a flux tube. The energy associated to the tube is proportional to its length." The page also gives a known shortcoming: "it fails to confine color of some gluons."
- **Vortex lines as cosmic strings** (Planck 2013 XXV, [1303.5085](https://arxiv.org/abs/1303.5085)): "Gμ/c² < 1.5×10⁻⁷" (Nambu–Goto) and "Gμ_AH/c² < 3.2×10⁻⁷" (abelian-Higgs), 95% CL. **DERIVED** with the **ASSUMED** order-of-magnitude μ ≈ 2πη²: a cosmic condensate with string-forming vortices needs η ≲ 2–3×10¹⁵ GeV.
- **Verdict:** ✅ "superconducting vacuum" is real for W and Z (Higgs) and, in the dual sense, for color (QCD). ❌ It is not real for the photon. Putting both behaviors in one fluid is consistent with the Babaev template, but it is the Standard Model's existing structure, not a new prediction.

## 5. Light with no resistance; mass as stiffness, not friction (Dan's follow-up)

- **Light without resistance (DERIVED):** in a Bogoliubov fluid whose phonon is the photon, propagation below the healing scale is lossless (v < v_c, no dissipation channel). The photon is massless *because* the EM U(1) is not condensed. Its mass bound, < 10⁻¹⁸ eV, measures how un-superconducting the vacuum is for light.
- **Mass = stiffness (reactive), not resistance (dissipative) (DERIVED):** Meissner/Proca gives ω² = c²k² + (mc²/ħ)², which is real and lossless, while friction gives ω² = c²k² − iγω, which is lossy. In a superconductor the London relation **E = μ₀λ² dJ/dt** makes the mass term an *inductance* (kinetic inductance) with **R = 0**. **So in circuit language, mass is like inductance, not ohms.** For illustration, a London depth of 100 nm (**ASSUMED**) gives a photon "mass" of 1.97 eV inside the metal, compared with < 10⁻¹⁸ eV in vacuum. A massive body coasting in vacuum does not slow down (Lorentz invariance), and the σ₂ bounds of Section 3 show any velocity-dependent drag is ≤ 10⁻³⁰ of natural Planck strength.
- **Why gravity is not drag (DERIVED + CITED):** drag acceleration depends on cross-section/mass and on velocity relative to the medium, so it is body-dependent and dissipative (orbits would decay). Gravity is universal. MICROSCOPE ([2209.15487](https://arxiv.org/abs/2209.15487)) finds "η(Ti,Pt) = [−1.5 ± 2.3 (stat) ± 1.5 (syst)] × 10⁻¹⁵", i.e. no composition dependence at the few×10⁻¹⁵ level. In the fluid picture gravity is *flow*, not friction: the acoustic metric is set by the flow velocity, and in Volovik's words "free quasiparticles move along geodesics." That is the right fluid translation of gravity. The catch from Section 1 remains: the acoustic metric is algebraic in matter, not Einstein-dynamic.

## 6. "The fluid IS the 4th dimension": three readings

| Reading | Coherent? | What it predicts | Status |
|---|---|---|---|
| (a) Time emerges from the flow (condensate rest frame = time; the GP phase ψ ∝ e^(−iμt/ħ) is literally a clock — [Wikipedia GPE](https://en.wikipedia.org/wiki/Gross%E2%80%93Pitaevskii_equation)). Cf. Zloshchastiev's "emergence of the evolution time" and Barbour (*The End of Time*: "time is nothing but change", [Wikipedia](https://en.wikipedia.org/wiki/The_End_of_Time_(book))) | **Yes**, the most coherent | A preferred frame, so energy-dependent propagation, possible vacuum Cherenkov, and Landau v_c | Allowed only if LIV is Planck-suppressed: ξ < 2.3×10⁻³² m (quadratic) and ξ < 1.4×10⁻⁴⁰ m if any linear term exists (sub-Planckian, so the fluid must forbid odd orders). v_c must equal c within 7.4×10⁻²⁴ (Amaterasu proton, 244 EeV, γ = 2.6×10¹¹). Earth's CMB motion, β = 1.23357×10⁻³ (Planck 2018), is trivially sub-critical |
| (b) A 4th *spatial* dimension filled by the fluid (bulk/brane) | Coherent, but not specific | Short-range gravity deviations and KK modes | Eöt-Wash ([2002.11761](https://arxiv.org/abs/2002.11761)): "the largest extra dimension must have a toroidal radius less than 30 μm"; Yukawa range < 38.6 μm, so the first KK mass is > 6.6 meV. A closed-hypersphere (curvature) reading needs Planck's Ω_K bound, not fetched here (**UNVERIFIED**) |
| (c) The order-parameter U(1) phase as a Kaluza–Klein circle | Analogy only | In KK, the circle's unbroken isometry gives a *massless* photon. A superconducting condensate breaks that U(1) and *gives the photon mass* | **Self-contradictory for EM**: the superconducting and KK-circle roles fight each other (m_γ < 10⁻¹⁸ eV). It can work for the Higgsed weak U(1)/SU(2), which is just the Standard Model again |

## 7. Link to the release time τ_c (honest negative)

- **DERIVED:** τ_c = 0.35–0.9 as corresponds to ħ/τ_c = 731–1881 eV and cτ_c = 1.0–2.7×10⁻¹⁰ m (about 10²⁵ ℓ_Pl).
  - *As the vacuum healing time* (photon = phonon): E_LIV,2 = 1.0–2.7 keV, **excluded by 1.2×10²² and 4.6×10²¹**.
  - *As a Maxwell viscoelastic relaxation time*: **excluded by ≈10⁵⁴–10⁵⁵** (Mkn 501).
- **Conclusion:** τ_c cannot be a property of the spacetime fluid. It survives only as a matter-sector (bound-state "unlock") timescale, which is what the attoclock and H₂ tests already probe. The fluid picture and the do-si-do τ_c are **independent**, and neither supports the other.

## 8. The single most promising testable angle

The generic, unavoidable prediction of *any* superfluid vacuum is high-energy **dispersion plus dissipation** (Kramers–Kronig ties them together). The quadratic superluminal term means **photon decay or splitting cutoffs in PeV γ-ray spectra.** That is the LHAASO channel (current floor: 10⁻³ M_Pl), together with energy-dependent spectral attenuation over cosmic distances (Liberati–Maccione σ₂).

- A next-generation improvement of about 10³ in E_LIV,2 would push ξ to the Planck length and decide whether the "phonon photon" picture is viable at all.
- Labs can test the mathematics (analogue BECs), not nature.
- Nothing in this picture is testable with attosecond experiments.

## Labels summary

- **CITED:** every quoted number and sentence above (fetched 2026-12-01).
- **DERIVED:** all script outputs (ξ bounds, Meissner lengths, the τ_c exclusions, Landau/UHECR, KK mass).
- **ASSUMED:** Dan's hypothesis; photon = phonon of the fluid; the Maxwell map ν = c²τ; μ ≈ 2πη²; the 100 nm London depth (illustration only).
- **UNVERIFIED:** Huang's equations; a closed-hypersphere curvature bound.
- **FITTED:** none.
