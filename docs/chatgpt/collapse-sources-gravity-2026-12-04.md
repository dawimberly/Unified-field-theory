# DAN'S HYPOTHESIS: the collapse of the wave function may be what causes gravity (2026-12-04)

**Status: DAN'S HYPOTHESIS (stated Dec 4, 2026).** This note does not claim it is true. It records what the idea says, what published work already covers it, which measurements it must survive, and what is and is not new in Dan's version.

Script: [physics/collapse_gravity_estimates.py](physics/collapse_gravity_estimates.py), output: [physics/collapse_gravity_results.txt](physics/collapse_gravity_results.txt) (pure Python, no tuning, run it to regenerate).

**Labels.** **CITED** = taken from a source fetched on 2026-12-04 (listed in §7). **DERIVED** = follows from stated CITED inputs by a stated formula. **ASSUMED** = a premise, or an O(1) prefactor or scaling I did not verify. **FITTED** = none are used here. **UNVERIFIED** = not checked, or sources disagree. Every number below is from a source fetched this session or computed from such numbers. No value was recalled from memory.

## Summary (honest version)

1. **Not new as a bare idea.** Tilloy & Diósi already built a Newtonian-limit model in which gravity is sourced by the collapse signal (CITED arXiv:1509.08705). Their later "principle of least decoherence" paper (CITED arXiv:1706.01856) singles out a unique kernel and finds that the result **coincides with the Diósi–Penrose (DP) model**, the model in which gravity *causes* collapse. So the two arrows, "gravity → collapse" and "collapse → gravity", end at the same master equation. They differ in interpretation, not in the equation.
2. **Strongest constraint:** the Gran Sasso underground radiation test gives **R0 ≥ 0.54×10⁻¹⁰ m** for the DP cutoff (CITED, Donadi et al., arXiv:2111.13490). That excludes Penrose's parameter-free value (~5×10⁻¹² m) by a factor of ~11 and Tilloy–Diósi's own "natural" 10⁻¹⁴ m by ~5×10³ (DERIVED, E2). For the CSL-type version, the same experiment gives **λ < 5.2×10⁻¹³ s⁻¹ at r_C = 10⁻⁷ m** (CITED, arXiv:2107.11237).
3. **BMV prediction:** if gravity is sourced only by collapse (classical-field-mediated, as in Tilloy–Diósi), the two masses are **not** entangled by gravity. A DP/PLD-type version goes further and predicts the Bose-scale masses lose coherence in ~13 ms (DERIVED, E4), so the test would show decoherence, not just a missing witness. A null result therefore **cannot by itself single out Dan's idea** from any classical-gravity model.
4. **What is distinctive in Dan's version:** only the *mechanism and ontology* (collapse = a knot locking in a vacuum medium) and the *strong reading* "gravitational source exists only at lock events". Those are not yet equations. See §5.
5. **Correction to my earlier chat wording.** I said a spread-out wave "doesn't source a field". In Tilloy–Diósi that is only true for *self*-gravity (no one-particle self-interaction). The source is the signal ϱ_t = ⟨ϱ̂_σ⟩_t + noise (CITED 1509.08705, Eqs. 16 and 28), whose mean is still the conditional-state density. A microscopic delocalized particle still sources a delocalized field. The model's gain is that a macroscopic Schrödinger-cat source collapses to one branch. Dan's stronger statement ("gravity only at lock") is a different, stronger hypothesis.

## 1. Plain-language statement and mapping to the lock/release picture

**The hypothesis (ASSUMED).** Gravity is not a property that mass has all the time. A spread-out, wave-like thing does not pull. The pull switches on where and when the thing localizes: where it collapses to a definite place.

**Mapping to Dan's picture (ASSUMED, a reading of his earlier statements, not a derivation).**

| Dan's picture | Collapse-sources-gravity reading |
|---|---|
| Wave state: field spread through the vacuum medium | No localized source; no definite gravitational field from that wave |
| **Lock:** the configuration knots (hopfion-style), becoming a particle | **Collapse event.** A definite position exists, so a localized source appears |
| **Release:** the knot opens back into a wave (finite time, hysteresis) | Source "dissolves" back into a spread-out state (no published analogue; collapse models are one-way) |
| "Mass is resistance from the medium" (Higgs sense) | Mass is the amount of source created at each lock |

Two readings must be kept apart (labels ASSUMED):

- **Weak reading = Tilloy–Diósi.** Gravity is sourced by the continuous collapse record. On average it reproduces ordinary Newtonian gravity. Conditionally on the record, a macroscopic object has one definite source, not a superposed one.
- **Strong reading = what Dan said, taken literally.** Source exists only at discrete lock events (a "flash"-type ontology). Tilloy–Diósi mention taking the signal as the "primitive ontology", "the only local physical stuff living in space" (CITED 1509.08705, Sec. III), so the weak reading is already close to this. I did not find a worked-out strong version in the sources fetched here (UNVERIFIED that none exists).

## 2. Prior art (CITED, abstracts and text fetched 2026-12-04)

- **Penrose and Diósi: gravity → collapse (the opposite arrow).** A spatial superposition collapses as a back-reaction from spacetime curved differently by each branch. Penrose gave a heuristic decay-time formula, similar to Diósi's earlier one, hence "Diósi–Penrose model" (CITED abstract of 2111.13490; its reference list gives Diósi, Phys. Lett. A 120, 377 (1987); Phys. Rev. A 40, 1165 (1989); Penrose, Gen. Rel. Grav. 28, 581 (1996)).
- **Tilloy & Diósi, arXiv:1509.08705 (Sept 2015; PRD 93, 024026): collapse → gravity.** They build a consistent stochastic semiclassical gravity in the Newtonian limit, using the collapse signal as source. Results: the Newtonian pair potential up to a short-distance cutoff, **no one-particle self-interaction**, and an extra gravitational decoherence term. They hint at a program beyond the Newtonian limit; "relativistic" is explicitly open (their outlook says Markovian covariant noise leads to "fatal divergences").
- **Tilloy & Diósi, arXiv:1706.01856 (June 2017; PRD 96, 104045): least decoherence.** The principle of least decoherence (PLD) picks a unique kernel γ = −2V, giving a decoherence kernel D(x,y) = G/|x−y|. "The resulting model is found to coincide with the old … proposal of Penrose and one of us". They say new phenomena may show up in the submillimeter behavior of gravity, and note that the relativistic extension "does not yet exist".
- **Kafri, Taylor & Milburn, arXiv:1401.0946 (Jan 2014).** Gravity as a classical measurement channel gives a Diósi-type decoherence model. A classically mediated interaction "cannot create entanglement". Decoherence and heating rates are of the order of the gravitationally induced normal-mode splitting.
- **Oppenheim, arXiv:1811.03116 (Nov 2018).** Classical gravity coupled to quantum matter is consistent if the dynamics are stochastic. The coupling "necessarily causes decoherence". **Oppenheim et al., arXiv:2203.01982 (Mar 2022):** a proven trade-off between decoherence of the quantum system and diffusion of the classical metric; current interferometry bounds "squeeze out" part of the parameter space of such theories. Relevant because Dan's picture is a classical-sourced, collapse-driven gravity: the same trade-off applies to it (ASSUMED relevance).
- **Different causal story, same family:** a lock-driven source is a hybrid classical–quantum picture. It is not a quantized graviton. Whether this evades Weinberg–Witten-type obstacles (cited in the earlier stage-4 write-up) was **not checked** in this session (UNVERIFIED).

## 3. Experimental limits it must survive (CITED unless marked)

All CSL values are at r_C = 10⁻⁷ m. Source for the table: Carlesso et al., review arXiv:2203.04231 (Table 1 and text) unless noted.

| Probe | Bound | Notes |
|---|---|---|
| Gran Sasso X-ray emission (Ge) | **λ < 5.2×10⁻¹³ s⁻¹** (95 %) | Donadi et al., arXiv:2107.11237 Eq. 15; strongest for r_C ≤ 10⁻⁶ m |
| Heating of Neptune | λ < 6.6×10⁻¹¹ s⁻¹ | review Table 1 |
| Cantilever (tailored setup) | λ < 2.0×10⁻¹⁰ s⁻¹ | review text; "completely covers the values suggested by Adler" |
| LISA Pathfinder | λ < 3.8×10⁻⁹ s⁻¹ | review text; Carlesso et al. 1606.04581 says LISA Pathfinder gives the strongest bound among GW detectors for r_C > 10⁻⁶ m |
| Heating of intergalactic medium | λ < 10⁻⁸ s⁻¹ | review Table 1 |
| LIGO / AURIGA | λ < 1.0×10⁻⁵ / 4.6×10⁻² s⁻¹ | review text |
| **DP cutoff (Gran Sasso)** | **R0 ≥ 0.54×10⁻¹⁰ m** | Donadi et al., 2111.13490 (Nature Phys. 17, 74), 95 %; "about three orders of magnitude larger than previous bounds"; "rules out the natural parameter-free version of the Diósi–Penrose model" |
| Newtonian 1/r² law | tested to 52 μm separation; gravitational-strength Yukawa ranges < 38.6 μm excluded | Lee et al., arXiv:2002.11761 (95 %) |

Reference values (CITED, review text): GRW λ = 10⁻¹⁶ s⁻¹ (the 2016 paper 1606.04581 quotes 10⁻¹⁷; **the sources differ**, UNVERIFIED which convention is meant); Adler λ = 4×10⁻⁸ ± 2 s⁻¹ at r_C = 10⁻⁷ m. The Adler value is above every bound in the table (X-ray bound is 7.7×10⁴ times lower; DERIVED, E3).

**What this means for the hypothesis (DERIVED numbers from the script).**

- **E1, CSL-type version, minimal-decoherence value:** the PLD heuristic gives λ ≈ G m0²/(√π ħ r_C) = **9.9×10⁻²⁴ s⁻¹** at r_C = 10⁻⁷ m. (The paper prints G m0²/(π ħ r_C) = 5.6×10⁻²⁴; the printed equation and its own preceding relations differ by √π, so I carry both. It does not matter at order of magnitude.) That is ~5×10¹⁰ below the X-ray bound and 10⁷ below GRW. **No current experiment constrains it.**
- **E2, DP-type version:** the cutoff R0 must be ≥ 0.54×10⁻¹⁰ m. Tilloy–Diósi's 2015 "natural" cutoff (10⁻¹² cm = 10⁻¹⁴ m) is excluded by ×5.4×10³. Their 2017 statement that DP is falsified below 10⁻¹³ cm has been strengthened by ~5×10⁴.
- **Short-distance gravity tests barely matter for the cutoff itself.** The cutoff R0 ≳ 5×10⁻¹¹ m is ~10⁶ below the 52 μm length probed by the torsion-balance test, so the pair potential's modification is invisible there. They would matter only if the smearing were tens of μm, which the BMV estimate in E4 shows is already in tension.
- **Heating (E6):** the DP heating of a free gas scales as R0⁻³ (CITED formula, CITED reference ~10⁻⁴ K/s at 10⁻¹⁵ m). At R0 = 5.4×10⁻¹¹ m that is ~6×10⁻¹⁹ K/s (DERIVED). The cited paper itself notes dissipation could change the steady-state picture.

**Minimum collapse rate for a solid to gravitate steadily (E3, CSL-type kernel, DERIVED).** In the signal-sourced picture the density signal in a cell of volume V = (4πr_C²)^{3/2} averaged over time T has relative noise ε = 1/(2 N_cell √(λT)), where N_cell is the number of nucleons in the cell. That is the same as requiring the cell's own collapse rate (≈ λN_cell²) times T to be large. With ρ = 2.4×10³ kg/m³ (derived from Bose's own m and r), N_cell = 6.4×10¹⁰:

- ε = 10 % over 1 s needs **λ ≳ 6×10⁻²¹ s⁻¹** for a *single* 100-nm cell.
- The window up to the X-ray bound is **~7.9 decades** wide (6×10⁻²¹ to 5.2×10⁻¹³). So steady gravity of ordinary matter does **not** conflict with the bounds.
- At the PLD value (10⁻²³), a single cell fluctuates by ~250 % per second, but a 1 kg body has ~10¹⁶ cells and the relative noise drops to ~3×10⁻⁸ under independent-cell averaging (ASSUMED).

Conclusion: collapse rates large enough for ordinary objects to look steady are allowed, and the pressure comes from the other side (decoherence in the BMV regime, below).

## 4. The BMV gravity-mediated entanglement proposals

- **Bose et al., arXiv:1707.06050 (July 2017), "A Spin Entanglement Witness for Quantum Gravity".** Two micron-size masses in adjacent matter-wave (Stern–Gerlach) interferometers; gravity can "detectably entangle them", witnessed through spin correlations. Their benchmark: m ~ 10⁻¹⁴ kg, r ~ 1 μm, branch separation Δx ~ 250 μm, trap separation d ~ 450 μm (closest approach ~200 μm), τ ~ 2.5 s, witness W ~ 1.16 from phase accumulation alone, with internal cooling to ~0.15 K and pressure ~10⁻¹⁵ Pa assumed. They state that "speculated spontaneous collapse mechanisms … if true, will typically lead to a strong loss of coherence on the time-scale of the experiment and inhibit the gravitationally mediated entanglement."
- **Marletto & Vedral, arXiv:1707.06036 (July 2017).** Any system mediating entanglement between two quantum systems "must itself be quantum" (under the paper's locality assumptions). The entanglement of two masses via gravity is therefore a witness of quantum features in the gravitational field.
- **Status as published (fetched this session):** the papers I found are proposals and feasibility studies, with no report of an observed gravity-mediated entanglement (UNVERIFIED as a universal negative; I only searched, I did not survey the experimental literature):
  - arXiv:2511.11879 (Nov 2025): a feasibility comparison finds QGEM "insufficient by a factor of 4–5" in the figure of merit; MAQRO "marginally feasible at long t".
  - arXiv:2211.03661v2 (May 2026): a spinless variant needs ~7 orders of magnitude of position squeezing, which they call "the next experimental milestone".
  - arXiv:2610.22097 (Oct 2026): finite wave-packet width and dephasing shrink the usable parameter window, and an electrostatic residual can cancel the gravitational phase. It also says entanglement "would not automatically settle every possible question about semiclassical, hybrid, or postquantum descriptions of gravity."
  - The largest matter-wave superposition mass I have a source for is "beyond 25 kDa" (Fein et al., 2019, title only fetched) ≈ 4×10⁻²³ kg, about 2.4×10⁸ below the 10⁻¹⁴ kg benchmark (DERIVED, E4).

**Clear prediction of the hypothesis (DERIVED/ASSUMED as marked).**

1. If gravity is sourced only by collapse (classical field driven by the collapse record, as in Tilloy–Diósi), then **there is no gravity-mediated entanglement**. This is the Kafri–Taylor–Milburn/Marletto–Vedral logic applied to this model, not something unique to Dan's mechanism. The observed outcome would be: no entanglement witness.
2. If the collapse is the DP/PLD kind (the natural reading of "gravity-linked collapse"): the decoherence rate between branches more than 2R apart is Γ = (6/5)G M²/(ħR) (DERIVED from the CITED kernel D = G/|x−y| and the standard uniform-sphere self-energy), which for Bose's M = 10⁻¹⁴ kg, R = 1 μm is **76 s⁻¹ (τ_deco ≈ 13 ms)**. Over 2.5 s the coherence factor is e⁻¹⁹⁰ (E4). So the *interference itself* would disappear, which is a stronger and different signature from "interference present, entanglement absent".
3. If the smearing σ were larger than R, Γ falls roughly as G M²/(ħσ) (ASSUMED, c = 1). It would take σ ≳ 160 μm to get Γτ below 1, beyond the 52 μm scale where the 1/r² law is verified (Lee et al.). At σ = 52 μm, Γτ ≈ 3 (coherence factor ~0.05). So **every DP/PLD-type version consistent with current 1/r² tests predicts loss of coherence in the Bose-scale experiment**.
4. The CSL-type version at its minimal-decoherence rate (10⁻²³ s⁻¹) does not wash out the BMV masses through its *own* CSL collapse; I did **not** compute the CSL decoherence of a micron-size sphere (UNVERIFIED, needs the sphere-form-factor formula, which I did not fetch).

**What would count against it:** an observation of gravity-mediated entanglement between the two masses (under the usual BMV assumptions). Under Marletto–Vedral's argument that would show the mediating gravitational field is quantum, which contradicts classical-collapse-sourced gravity of this kind. Because BMV also tests "classical gravity" in general, a clean entanglement witness would **falsify** Dan's version but a null would not **confirm** it.

## 5. What is new or distinctive in Dan's version, and open problems

**Honest comparison.** For the weak reading, nothing new: it is the Tilloy–Diósi program. For the DP-coincident version, also nothing new: it is the Diósi–Penrose model. What could be distinctive (ASSUMED, none of it is an equation yet):

1. **A physical mechanism for the localization.** Collapse models posit λ and r_C; Dan's picture would derive the localization events from knot locking in a medium (angle-of-incidence gates, finite release time, hysteresis). That is a candidate answer to "what sets the collapse rate", the main open parameter question.
2. **Release.** In published collapse models localization is one-way. A lock/release cycle with asymmetry is new in kind, but has no formalism and no connection to a gravitational noise kernel.
3. **Ontology.** The strong reading, "mass gravitates only at lock events", is a flash-type ontology. Tilloy–Diósi come close with the signal as primitive ontology; a lock-based ontology would add a discrete event structure.
4. **Medium-based unification.** Earlier tests in this repo found fluid and string-net media give gravity-like behavior or light but not both. A collapse-driven gravity does not need the medium itself to carry spin-2 waves (UNVERIFIED that this gets around the earlier obstacles).

**Open problems.**

- **Beyond the Newtonian limit.** Both Tilloy–Diósi papers are Newtonian-limit only; a covariant version "does not yet exist" (CITED). Dan's picture, built on a medium, would need to supply one.
- **Energy non-conservation and heating.** Collapse noise heats matter (E6). The DP heating at the allowed R0 is tiny for a free gas, but the sourcing noise also gives potential noise ħG/(2r)δ(t−t') for the PLD kernel (DERIVED from CITED Eq. 13); how a lock-event picture keeps energy bookkeeping is open.
- **What sets the rate.** In Tilloy–Diósi it is either a free pair (λ, r_C) or, in PLD, fixed by G and the smearing scale σ (a free length). A lock model would have to *predict* the collapse rate or σ. Nothing is tuned here.
- **Source noise at small scales (E5, ASSUMED prefactor).** With the PLD kernel a probe resolving scale L feels acceleration noise ~√(ħG/(L³T)): ~2×10⁻⁷ m/s² at the atomic scale L = R0_min (larger than the 6.7×10⁻⁹ m/s² of a 1 kg source at 0.1 m), and ~8×10⁻²⁰ m/s² at L = 1 cm. Steady gravity is a statement about macroscopic probes only.
- **Universality (equivalence principle).** The signal is sourced by mass density in these models. Whether a lock-based source couples to mass-energy universally (not just rest mass) is untested here.
- **Speculative note on τ_c (UNVERIFIED, no calculation).** If the lock/release asymmetry has a characteristic time τ_c (the "release delay" in the repo), then in a collapse-sourced picture τ_c would set a time scale over which gravitational source appears or fades after a lock or release. That could in principle connect τ_c to a decoherence time like the BMV τ_deco in §4. This is only a pointer; nothing in the sources supports or tests it.
- **The earlier list item is kept:** whether lock/release is a switch between the two vacuum phases found in the string-net/fluid tests, and how that links to the release delay (from the Dec 4 discussion), remains an open item and is not addressed here.

## 6. Verdict for the repo

- **Prior art: yes**, directly (Tilloy–Diósi 2015 and 2017); the arrows meet in the DP master equation.
- **Constraints:** DP-type gravity-linked collapse needs R0 ≥ 5.4×10⁻¹¹ m (Gran Sasso, 2111.13490); CSL-type needs λ < 5.2×10⁻¹³ s⁻¹ at r_C = 10⁻⁷ m. The minimal-decoherence value (~10⁻²³ s⁻¹) is unconstrained.
- **Test:** BMV-type experiments; entanglement would falsify it; absence would not confirm it. The DP-type version predicts decoherence in ~13 ms for the Bose-scale masses (E4).
- **Next step if pursued:** formalize the *strong* (event-only) reading as a stochastic source and check it reproduces the Newtonian pair potential and the no-self-force result of Tilloy–Diósi; then ask what a lock/release asymmetry does to the noise kernel.

## 7. Sources fetched this session (2026-12-04)

- Tilloy & Diósi, arXiv:1509.08705 (abstract and HTML full text); arXiv:1706.01856 (HTML full text, Eqs. 8–19; also PRD 96, 104045 via APS page).
- Kafri, Taylor & Milburn, arXiv:1401.0946 (abstract); Oppenheim, arXiv:1811.03116 and Oppenheim et al., arXiv:2203.01982 (abstracts).
- Donadi et al., arXiv:2111.13490 (Nature Phys. 17, 74; abstract, main text, supplement excerpts) and arXiv:2107.11237 (EPJC 81, 773; Eq. 15).
- Carlesso, Donadi et al., arXiv:2203.04231 (review: Table 1 and text) and Carlesso et al., arXiv:1606.04581 (text).
- Bose et al., arXiv:1707.06050; Marletto & Vedral, arXiv:1707.06036; status papers arXiv:2511.11879, arXiv:2211.03661 (v2), arXiv:2610.22097 (abstracts and search excerpts); Fein et al. 2019 (title via search).
- Lee et al., arXiv:2002.11761 (abstract).
- NIST CODATA 2022 values for G, ħ and the atomic mass constant (physics.nist.gov).
