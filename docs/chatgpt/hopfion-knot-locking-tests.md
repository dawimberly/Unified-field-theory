# Hopfion knot locking: do knotted solitons reproduce particle properties without tuning? (2026-12-01)

**Terminology note.** Earlier repo documents (for example [do-si-do-deep-dive.md](do-si-do-deep-dive.md) and [do-si-do-prior-work-audit-2026-11-27.md](do-si-do-prior-work-audit-2026-11-27.md)) use "do-si-do". Dan clarified on 2026-12-01 that **"do-si-do" was only a metaphor for hopfion knot locking**: particles are locked, knotted field configurations, and "unlocking" is the knot coming undone. Read "do-si-do" in earlier documents that way. Nothing more is implied.

Script: [`physics/hopfion_knot_tests.py`](physics/hopfion_knot_tests.py). It uses only the Python standard library, with fixed-seed Monte Carlo, and runs in about 50 s. Every external number was fetched on 2026-12-01 and is quoted in the source table at the end. Labels: **DERIVED** (computed here from cited inputs), **CITED**, **ASSUMED**, **FITTED** (an overall scale only), **UNVERIFIED**.

## Verdict in plain English

- **Hopfions are real, well-defined, stable knotted solitons, but they do not reproduce particle masses without tuning.** In the Faddeev–Skyrme model the energy ratios are fixed by the model, with no adjustable parameter. They grow smoothly like Q^{3/4}. That spectrum is far too sparse and has the wrong spacing for the glueballs Faddeev and Niemi proposed hopfions describe. The lightest-states fit fails at 6–17σ, and 3 classical states face 15–20 lattice glueballs.
- **The only "hit" is a coincidence.** With the 0⁺⁺ glueball setting the scale, the Q=3 hopfion lands 0.4% from a lattice state. It is a *different* state in the two lattice data sets, though, and about 10% of random spectra do as well. It is not evidence.
- **Skyrmions, the hopfions' 3-D cousins with baryon number as the topological charge, are the success story,** but with three fitted parameters and ~30% accuracy for nucleon properties. Binding energies come out too large by 10–20×. They make one good parameter-free ratio, the band slopes in Carbon-12 (3% off).
- **Knot untying does not naturally land in the 0.35–0.9 as window.** In a superfluid vacuum, a knot of proton or electron size takes 10⁻⁷–10⁻² s to untie. Hitting attoseconds needs a knot size of ~2–3×10⁻²¹ m chosen by hand, which is one free parameter for one number. This agrees with 0eedd10: τ_c is not a vacuum-fluid property. If anything, it is a property of the knot (matter).
- **Spin-½ from a hopfion is possible** (Krusch–Speight: odd Hopf charge can be quantised as a fermion). The spin comes locked to a half-integer "isospin", though, and nothing gives lepton mass ratios. The μ/e ratio would need Q ≈ 1200.
- **Lock/unlock asymmetry is real, but only in systems that can tear the field.** In the pure Faddeev–Skyrme model the knot can never unlock, so it is symmetric and infinitely locked. In superfluids, knots untie spontaneously: untying beats re-tying 9.6:1 per reconnection, and tying needs external forcing.

## 1. Faddeev–Skyrme hopfions and the glueball test

**CITED** (Sutcliffe 2007, arXiv:0705.1468) energy bound: "E ≥ cQ^{3/4}, where c = (3/16)^{3/8} ≈ 0.534 has been proved … Ward has conjectured … c = 1." Table 2 gives energies for Q = 1…16, "relative energies … accuracy of around 0.1%". Types run from unknots (A), through links (L, Q=5,6,8–12), to trefoils (K3,2, first at Q=7: "There are no trefoil knots with Q < 7").

**DERIVED** (script §A). Minimal energies E_Q/E_1 = 1, 1.634, 2.287, 2.861, 3.401, 3.862, 4.354, 4.835 for Q = 1…8, and E/Q^{3/4} ∈ [1.170, 1.228] for all Q ≤ 16. The classical spectrum is therefore essentially a single curve E ≈ 1.22 Q^{3/4}. **The model's two couplings only set the units of energy and length, so static energy ratios have zero free parameters.** That makes it a clean test.

**CITED** proposal: Faddeev & Niemi (hep-th/9807069) say the knotlike solitons "are natural candidates for describing glueballs."

**Comparison (DERIVED, script §B)** against continuum SU(3) lattice glueballs: Morningstar–Peardon 1999 (15 states, in r₀ units) and Athenodorou–Teper 2020 (20 J^PC-identified states, in √σ units). One overall scale is **FITTED**.

| Test | Result | Verdict |
|---|---|---|
| Counting: hopfions vs glueballs in the observed mass-ratio range (1–2.75) | 3 classical states (Q=1,2,3) vs 15 (MP) / 20 (AT) glueballs | **fails** (needs unknown quantum excitations, each a new model input) |
| Lowest N in order (N=2…8), 0.1% theory error | χ² = 26–14,600 for N−1 dof; p ≤ 4×10⁻⁷ | **fails** |
| Same with a generous 5% "quantum correction" allowance | N=2: p = 0.03–0.07; N≥3: p ≤ 10⁻⁶ | **fails** for N≥3 |
| 2⁺⁺/0⁺⁺ vs E₂/E₁ = 1.634 | MP 1.390±0.037 (6.7σ), AT 1.437±0.011 (17.5σ) | **fails** |
| Free assignment (any J^PC, free scale), Q=1..3 | MP χ² = 0.66, but random spectra do as well 24–37% of the time; AT χ² = 25.3, worse than 99% of random spectra | **no evidence** |
| 0⁺⁺ fixes the scale; Q=3 lands on … | MP: 2⁻⁻ (+0.4%); AT: 1⁺⁻* (−0.4%); random-spectrum p ≈ 0.10–0.11 (MP) | **coincidence** (different J^PC in each data set; Q=2 misses by 4–5%) |

**Best match, stated honestly.** Q₃/Q₁ = 2.287 vs MP 2⁻⁻/0⁺⁺ = 2.278 (0.4%), with 1 fitted scale and 0 other parameters. The full fit is χ² = 0.86–1.68 for 2 states, but only because Q=2 is matched to the 0*⁺⁺ state, which has a ±0.44 error. The look-elsewhere p is ≈ 0.10. Nothing explains why a Hopf-charge-3 knot would carry J^PC = 2⁻⁻, and with the newer lattice data it lands on 1⁺⁻* instead. **Flagged as coincidence.**

**Physical obstacle (CITED/ASSUMED).** Q is conserved in the Faddeev–Skyrme model. A Q=2 hopfion is absolutely stable: E₂ = 1.967 < 2E₁ = 2.408, and it cannot go to Q=0. QCD glueballs carry no known conserved knot number, so the identification is an **UNVERIFIED** conjecture whatever the masses do.

**Aside (generic, not hopfion-specific, DERIVED §B4).** A rigid-rotor J(J+1) band through AT 0⁺⁺, 2⁺⁺, 4⁺⁺ predicts (E₄−E₀)/(E₂−E₀) = 3.33. Lattice gives 2.82±0.10 (5.2σ off). So "rotational excitations of one knot" would not rescue the counting with a simple rigid-rotor band either.

### Prior art: Buniy–Kephart tight-knot glueballs

**CITED** (hep-ph/0209339): "We model the observed glueball mass spectrum in terms of energies for tightly knotted and linked QCD flux tubes. The data is fit well with one parameter." Fit (7): "E(G) = (23.4 ± 46.1) + (59.1 ± 2.1)ε(K) [MeV], with χ² = 9.1", using an assumed 1% knot-length error.

**DERIVED (script §C, our reconstruction).** Their table offers 29 knot/link "rungs" between ε = 12.6 and 47, with a median gap of 2.5%. A slope-only fit with free assignment of 9 f-states gives χ² = 4.1 and a slope of 59.8 MeV/unit, reproducing their scale. Random masses with the same errors do as well **22% of the time**. With assignments free and the ladder dense, the fit is not significant evidence. Note too that real f-mesons mix with q̄q states, which BK themselves acknowledge.

## 2. Skyrmions (baryon number = topological charge) as nucleons and nuclei

| Claim | Parameters | Accuracy | Source |
|---|---|---|---|
| Nucleon static properties | F_π, e **FITTED** to the proton and Δ masses | "generally within about 30% of experimental values" | Adkins–Nappi–Witten 1983 (CITED) |
| Fitted F_π vs physical | e = 4.84, F_π = 108 MeV, "the B = 0 sector … requires F_π = 186 MeV" | tension in the fitted value | Manko–Manton–Wood 2007 (CITED) |
| Light-nuclei rigid-rotor spectra (B = 1–8, 12) | 3 (F_π, e, m_π), refit: e = 3.26, F_π = 75.2 MeV | qualitative band and spin ordering; "not possible by a single parameter choice to correctly" fit all | Manko–Manton–Wood 2007 (CITED) |
| ¹²C Hoyle/ground band-slope ratio | **0 extra** (scale cancels) | 2.52 vs exp 2.45 (+3.0%, DERIVED) | Lau–Manton 2014 (CITED) |
| Binding energies | same | "typically, these are too large by an order of magnitude"; DERIVED here: ¹²C→3α is 1.25% (Skyrme) vs 0.065% (AME2020), **×19** | Gillard–Harland–Speight 2015; Lau–Manton 2014; AME2020 |
| Fix via sextic/quartic-potential variants | +1–2 extra terms | "close to the experimental values" | Gillard–Harland–Speight 2015 (CITED) |

**DERIVED (§D).** If "particles are knots and bound states are higher-charge knots" is applied to Faddeev–Skyrme hopfions as nuclei, the binding fraction 1−E_Q/(QE₁) = 18–46% vs real 0.1–0.8%: **38–155× too large.** That is the Q^{3/4} law again, so this is not a viable reading.

## 3. Hopfions in a superfluid / superconducting vacuum, and untying times

**CITED.**
- Babaev–Faddeev–Niemi (cond-mat/0106152): a charged two-condensate GL model "can be mapped onto a version of the nonlinear O(3) σ-model … allows for the formation of stable knotted solitons."
- Jäykkä–Hietarinta–Salo (cond-mat/0608424): in that GL model, "Hopfions tend to shrink into a thin loop that is too close to a singular configuration."
- Rybakov–Garaud–Babaev 2019 (arXiv:1807.02509): "vortex loops and knots in superfluids and ordinary superconductors … are unstable by Derrick theorem", but stable vortex knots exist "near certain critical points" of some superconducting states.
- Hall et al. 2016 (arXiv:1512.08981) created knot solitons in a spinor BEC (knot tied for ~558 µs).
- Ollikainen et al. 2019 (arXiv:1908.01285): "the knot disappears … decays into a polar-core spin vortex."
- Kleckner & Irvine 2013 (Nat. Phys. 9, 253): water vortex knots "stretch themselves and then deform … towards a series of local vortex reconnections."
- Kleckner–Kauffman–Irvine 2016 (arXiv:1507.07579), 1,458 GP knots: "knots untie efficiently and completely … ⟨t_unknot⟩ ≈ (3.5 − 4.0) r₀²/Γ", "the timescale for unknotting is determined predominantly by the overall scale of the knot."

**DERIVED (§F).** In GPE units, t_unknot ≈ 0.597 (r₀/ξ)² ξ/c_s. **ASSUMED** c_s = c, with the repo bound ξ ≤ 2.3×10⁻³² m (0eedd10).
- The smallest simulated knot (r₀ = 15ξ) unties in ≤ 10⁻²⁰ as, which is far too fast.
- Landing in **0.35–0.9 as requires r₀ = 2.0–3.2×10⁻²¹ m (r₀/ξ ≈ 10¹¹)**. That is a free length fitted to one number: **zero predictions**.
- Natural sizes miss badly: proton-radius knot ≥ 6×10⁻⁸ s; electron-Compton knot ≥ 10⁻² s.

**Consistency with 0eedd10.** The untying time is set by the knot size, not by the fluid alone. This agrees with "τ_c is not a vacuum-fluid property; if it exists it belongs to matter". It reframes that as "it belongs to the knot". Superfluid vortex knots also untie spontaneously, so they are not "locked" particles. A locked knot needs a stabilising (Skyrme/Faddeev-type or critical-point) term.

## 4. Stability: what locks and what unlocks a knot

- **CITED** (Sutcliffe 2007): maps S³→S² "are classified by π₃(S²) = Z … the Hopf charge". Q is a linking number of preimage curves.
- **CITED** (Battye–Sutcliffe 1998/99): the variety of knots arises from "the reconnection of string-like segments". **DERIVED/interpretation:** these are reconnections of preimage curves inside a smooth unit-vector field, so Q is unchanged.
- **Unlocking (ASSUMED reasoning, standard topology).** Changing Q requires the field to leave S², meaning the order-parameter magnitude must vanish somewhere (a core singularity). In the pure σ-model that costs infinite energy, so the knot is **permanently locked** in both directions. In GL/GP-type fluids the magnitude can vanish at a core, so reconnection can change linking.
- **Hysteresis (DERIVED from KKI 2016 Table I):** reconnections remove crossings 88.7% of the time and add them 9.2% of the time, a **9.6:1 untie:retie asymmetry**. Tying in experiments always needs external driving: shaped hydrofoils (Kleckner–Irvine) or magnetic-field ramps (Hall et al.). The minimum "tying cost" in Faddeev–Skyrme units is bounded below by c = 0.534 (proved) and equals 1.204 numerically.
- **Takeaway for Dan's lock/unlock asymmetry:** it is physical only in a medium that can tear (a vanishing core). The asymmetry then comes from dissipation and entropy, not from the knot itself. In a medium that cannot tear, knots never unlock. Neither case supplies a natural attosecond time scale without choosing the knot size.

## 5. Leptons as knots? Spin-½?

- **CITED** Jehle (PRD 6, 441, 1972): "One closed flux loop … to define the magnetic field of a source lepton … A quark may be represented by a quantized flux loop if interlinked with another loop." It is qualitative and gives no mass spectrum.
- **CITED** Bilson-Thompson (hep-ph/0503213): braids in B₃ reproduce charges and quantum numbers, but "three significant issues the helon model has not yet addressed: the origin of spin, the origin of mass, and the nature of Cabbibo-mixing."
- **CITED** Finkelstein–Rubinstein (1968): "a rotating kink can have half-odd angular momentum, if double-valued state functionals are admitted."
- **CITED** Krusch–Speight (hep-th/0503067): "Hopf solitons can be quantized as fermions if their Hopf charge is odd … the spin quantum numbers L and J are half integer if and only if Q is odd … isospin quantum numbers K₃ and I₃ are also half integer if and only if Q is odd." Q=1 ground state |L L₃ K₃⟩ = |½, −½, ½⟩.
- **DERIVED (§E).** Spin-½ from a hopfion is mathematically allowed, but it comes paired with half-integer "isospin". With E ∝ Q^{3/4}, m_μ/m_e = 206.768 needs Q ≈ 1,200 and m_τ/m_e = 3477.23 needs Q ≈ 52,000. Both are extrapolated far beyond any computed solution and have no reason to be singled out. **No lepton mass ratio emerges.**

## Parameter count vs predictions

| Model | Free / fitted | Predictions tested here | Outcome |
|---|---|---|---|
| Faddeev–Skyrme hopfions → glueballs | 1 FITTED scale (length scale drops out) | ≥ 2 ratios (2⁺⁺/0⁺⁺; counting; ordered spectrum) | fail (6–17σ; counting off by 12–17) |
| Same, free J^PC assignment | 1 scale + assignment freedom | — | consistent with chance (p = 0.24–0.99) |
| Buniy–Kephart tight knots | 2 FITTED (slope, intercept) + assignment | ~9 masses | reproduces fit, but chance p ≈ 0.22 |
| Skyrme model nuclei | 3 FITTED (F_π, e, m_π) | ¹²C slope ratio | +3% ✔; binding ×19 ✘; nucleon ~30% |
| Superfluid knot untying → τ_c | 1 free size (r₀) | 0 | no prediction (tuned) |
| Hopfion leptons | — | m_μ/m_e, m_τ/m_e | no natural Q |

## Most promising next test

The cleanest remaining test is **quantum (collective-coordinate) spectra of the Q=1 and Q=2 hopfions vs the lattice glueball J^PC pattern**, with bosonic Finkelstein–Rubinstein sectors. Krusch–Speight's constraints fix which spins are allowed. The moments of inertia are computable in the same model, and only one dimensionless combination enters: the coupling that sets the ratio of rotational to static energy. Fix it with 0⁺⁺ and 2⁺⁺, then predict the next ~5 J^PC levels with no further freedom. If the allowed-spin pattern does not match the lattice ordering (0⁺⁺ < 2⁺⁺ < 0⁻⁺ < 1⁺⁻ < 2⁻⁺), the glueball reading is dead. This test is a moderate computation, the 3-D Q=1 solution plus inertia tensors, and needs no new data.

## Sources (all fetched 2026-12-01)

| Source | URL | Quote / values used |
|---|---|---|
| Sutcliffe, Proc. R. Soc. A 463 (2007) | https://arxiv.org/abs/0705.1468 | bound c = (3/16)^{3/8} ≈ 0.534; Table 2 energies; "accuracy of around 0.1%"; "no trefoil knots with Q < 7" |
| Battye & Sutcliffe, PRL 81 (1998) 4798; Proc. R. Soc. A 455 (1999) 4305 | https://arxiv.org/abs/hep-th/9808129, https://arxiv.org/abs/hep-th/9811077 | "stable toroidal solitons with twists, linked loops and also knots … reconnection of string-like segments" |
| Hietarinta & Salo, PLB 451 (1999) | https://arxiv.org/abs/hep-th/9811053 | "Faddeev-Hopf knots: Dynamics of linked un-knots" (independent numerics; cited in Sutcliffe's Q=1 consensus E ≈ 1.21) |
| Vakulenko & Kapitansky, Sov. Phys. Dokl. 24 (1979) 433 | https://inspirehep.net/literature/148148 | original E ≥ c|Q|^{3/4} bound (bibliographic; constant taken from Sutcliffe) |
| Ward, Nonlinearity 12 (1999) 241 | https://inspirehep.net/literature/479655 | conjecture c = 1 (as stated by Sutcliffe 2007; Ward abstract: Hopf map on S³ "unstable for R > √2") |
| Faddeev & Niemi, Nature 387 (1997) 58; PRL 82 (1999) 1624 | https://arxiv.org/abs/hep-th/9610193, https://arxiv.org/abs/hep-th/9807069 | "knotted, stable solitonic configurations which are natural candidates for describing glueballs" |
| Morningstar & Peardon, PRD 60 (1999) 034509 | https://arxiv.org/abs/hep-lat/9901004 | continuum r₀m_G table: 0⁺⁺ 4.21(11)(4), 2⁺⁺ 5.85(2)(6), … 0⁺⁻ 11.57(12)(12) |
| Chen et al., PRD 73 (2006) 014516 | https://arxiv.org/abs/hep-lat/0510074 | cross-check: 0⁺⁺ 4.16(11), 2⁺⁺ 5.82(5) |
| Athenodorou & Teper, JHEP 11 (2020) 172 | https://arxiv.org/abs/2007.06422 | Table 17 M_G/√σ: 0⁺⁺ 3.405(21), 2⁺⁺ 4.894(22), … |
| Buniy & Kephart, PLB 576 (2003) 127 | https://arxiv.org/abs/hep-ph/0209339 | "fit well with one parameter"; fit (7) χ² = 9.1; Table 1 knot lengths |
| Adkins, Nappi & Witten, NPB 228 (1983) 552 | https://inspirehep.net/literature/190174 | "generally within about 30% of experimental values" |
| Manko, Manton & Wood, PRC 76 (2007) 055203 | https://arxiv.org/abs/0707.0868 | e = 4.84, F_π = 108 MeV; "B = 0 sector … requires F_π = 186 MeV"; e = 3.26, F_π = 75.2 MeV |
| Lau & Manton, PRL 113 (2014) 232503 | https://arxiv.org/abs/1408.6680 | B=4 energy 613, B=12 1816/1812; slope ratio 12699/5039 = 2.52 vs 2.45; "a problem in the Skyrme model concerning nuclear binding energies" |
| Gillard, Harland & Speight, NPB 895 (2015) 272 | https://arxiv.org/abs/1501.05455 | binding energies "too large by an order of magnitude"; variants "close to the experimental values" |
| AME2020 (IAEA AMDC) | https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt | B/A (keV): ²H 1112.2831, ⁴He 7073.9156, ¹²C 7680.1446, etc. |
| CODATA 2022 (NIST) | https://physics.nist.gov/cgi-bin/cuu/Value?mmusme (also mtausme, rp, ecomwlbar, mpc2mev, mnc2mev) | m_μ/m_e 206.7682827; m_τ/m_e 3477.23; r_p 8.4075×10⁻¹⁶ m; ƛ_C 3.8615926744×10⁻¹³ m; m_p, m_n |
| Babaev, Faddeev & Niemi, PRB 65 (2002) 100512 | https://arxiv.org/abs/cond-mat/0106152 | two-condensate GL ↔ O(3) σ-model, "stable knotted solitons" |
| Jäykkä, Hietarinta & Salo, PRB 77 (2008) 094509 | https://arxiv.org/abs/cond-mat/0608424 | Hopfions "shrink into a thin loop … singular configuration" |
| Babaev, PRB 79 (2009) 104506 | https://arxiv.org/abs/0809.4468 | stability only at intermediate length scales |
| Rybakov, Garaud & Babaev, PRB 100 (2019) 094515 | https://arxiv.org/abs/1807.02509 | knots "unstable by Derrick theorem"; stable near critical points |
| Hall et al., Nature Physics (2016; volume/page not re-verified) | https://arxiv.org/abs/1512.08981 | knot solitons in spinor BEC; "knot is tied for T_evolve = 558 µs" |
| Ollikainen et al., PRL 123 (2019) 163003 | https://arxiv.org/abs/1908.01285 | "the knot disappears … decays into a polar-core spin vortex" |
| Kleckner & Irvine, Nat. Phys. 9 (2013) 253 | https://doi.org/10.1038/nphys2560 | trefoil vortex knots in water, "towards a series of local vortex reconnections" |
| Kleckner, Kauffman & Irvine, Nat. Phys. 12 (2016) 650 | https://arxiv.org/abs/1507.07579 | ⟨t_unknot⟩ ≈ (3.5−4.0) r₀²/Γ; Table I jump probabilities |
| Finkelstein & Rubinstein, J. Math. Phys. 9 (1968) 1762 | https://doi.org/10.1063/1.1664510 | "a rotating kink can have half-odd angular momentum" |
| Krusch & Speight, CMP 264 (2006) 391 | https://arxiv.org/abs/hep-th/0503067 | odd-Q fermionic quantisation; Q=1 ground state ⟨½,−½,½⟩ |
| Jehle, PRD 6 (1972) 441 | https://inspirehep.net/literature/75941 | flux-loop leptons, linked-loop quarks |
| Bilson-Thompson (2005) | https://arxiv.org/abs/hep-ph/0503213 | "not yet addressed: the origin of spin, the origin of mass" |
| Repo: superfluid audit (0eedd10), precision requirements (2c6676a) | [superfluid-superconducting-spacetime.md](superfluid-superconducting-spacetime.md), [precision-requirements-2026-11-30.md](precision-requirements-2026-11-30.md) | ξ < 2.3×10⁻³² m; τ_c window 0.35–0.9 as |

**UNVERIFIED / not fetched.** The Vakulenko–Kapitansky and Ward constants were not read from the original papers; they are taken from Sutcliffe's statement. Hopfion quantum (rotational) energies for glueball J^PC were not computed. Chi-squared values use lattice statistical errors, plus systematic errors in a second MP pass, with a 0.1% or 5% theory error as stated.
