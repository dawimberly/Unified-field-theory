# All-pass keV streaking and incoherent attoclock: precision requirements for the surviving τ_c window

**Date** 2026-12-01 (America/Chicago). **Script** [`physics/allpass_streaking_spec.py`](physics/allpass_streaking_spec.py) (NumPy + matplotlib, under 2 s, ALL PASS). **Figure** [`figures/allpass_streaking_signature.png`](figures/allpass_streaking_signature.png). **Builds on** [cross-track-synthesis-2026-12-01.md](cross-track-synthesis-2026-12-01.md) §§3–4 and 9, and replaces the keV half of [precision-requirements-2026-11-30.md](precision-requirements-2026-11-30.md), which used the now-excluded minimum-phase kernel.

Labels: **DERIVED** by the script from the stated inputs. **CITED** from sources fetched on 2026-12-01, with quotes in §12. **ASSUMED** is a modelling choice. **UNVERIFIED** is not established. Targets are fixed, not tuned. The window is τ_c = 0.35–0.9 as (REPO, 0b41390 and ee733ec): it is a range of ceilings, not a measured value.

This note covers the two principal surviving branches: the **causality-compatible all-pass** (energy-dependent signed delay, unit modulus) and the **incoherent lag** (energy-independent delay, attoclock only). The contrived two-population kernel is left to synthesis §3.4.

---

## 1. What changed

The 2026-11-30 keV-streaking spec assumed the coherent minimum-phase factor H = 1/(1 + i E τ_c/ħ). Causality plus X-ray attenuation exclude that reading for the window (τ_c < 48–69 zs; synthesis §3). The all-pass reading keeps |H| = 1, so it evades the attenuation and ionization tests, and it still has a keV signature, but the shape, the half-saturation energy, and (once analyticity is imposed) the **sign** all change.

The attoclock magnitude spec is unchanged, because both survivors have |δ| = τ_c at attoclock energies.

---

## 2. Which all-pass, and why the sign flipped

**ASSUMED (hypothesis, all-pass branch).** The photoionization amplitude carries a universal unit-modulus factor whose low-energy group delay has magnitude τ_c.

Two algebraic forms have the same |H| = 1 and the same |τ_g|:

| Form | Pole of H(E) | Analytic in the UHP of E? | Signed group delay τ_g = −ħ d(arg H)/dE |
|---|---|---|---|
| PHY-56 write-up, H = (1 − i x)/(1 + i x), x = E τ_a/ħ, τ_a = τ_c/2 | E = + i ħ/τ_a (upper half-plane) | **no** | + 2 τ_a / (1 + x²) (a delay, largest at low E) |
| Blaschke / causal, H = (E − i γ)/(E + i γ), γ = ħ/τ_a | E = − i γ (lower half-plane); zero in the UHP | **yes** | − 2 τ_a / (1 + x²) (an **advance**, largest at low E) |

**CITED.** Ji, Kheifets et al., arXiv:2301.03697: "the scattering amplitude was shown to be analytical in the upper-half complex k-plane"; "using the analyticity of the ionisation amplitude, Im{ln(D(E))} is similarly connected to its real part." The same analyticity was used in synthesis §3 to exclude the minimum-phase kernel. A factor of D(E) is therefore not allowed to have a pole in the upper half-plane of E (or of k).

**Verdict.** The form written in synthesis §4, H = (1 − i x)/(1 + i x), is the one requested in the original all-pass sketch, and it reproduces the published |S| numbers (48–461 zs at 1.5 keV, 224–829 zs at 5 keV). It is **not** a legal factor of D(E). This note therefore takes the UHP-analytic Blaschke factor as the all-pass branch. The **magnitudes** |S| and the precision table are unchanged from §4. The **sign** of the predicted delay is the opposite of the excluded minimum-phase proposal and of the PHY-56 write-up: the slow electron comes out *earlier* than the fast one (an advance that shrinks toward zero as E increases).

The overall phase jump of π at E → 0 in the causal form is invisible to a relative measurement. Streaking and RABBITT measure the group delay, not the phase delay π ħ/E (~207 as at 10 eV), so that large number is not an observable here.

---

## 3. Predicted signature (DERIVED)

With τ_a = τ_c/2, so that |τ_g|(E → 0) = τ_c,

  τ_g(E) = − 2 τ_a / [1 + (E τ_a/ħ)²],

  S(E_lo, E_hi) ≡ δ(E_lo) − δ(E_hi),    |S| = |τ_g(E_lo) − τ_g(E_hi)|.

The half-magnitude energy is E_1/2 = 2 ħ / τ_c. |S| grows as E_hi² at low energy, passes E_1/2, and saturates at τ_c for E_hi ≫ E_1/2. A slow line at 10–100 eV sits on the plateau: moving E_lo from 10 eV to 100 eV changes |S|(5 keV) by 0.11 % (0.35 as) or 0.50 % (0.90 as).

| τ_c | τ_a | E_1/2 | \|S\|(1.5 keV) | \|S\|(5 keV) | \|S\|(9 keV) | \|S\|(12.8 keV) | fraction of saturation at 5 / 12.8 keV |
|---|---|---|---|---|---|---|---|
| 0.35 as | 175 zs | 3761 eV | 48 zs | 224 zs | 298 zs | 322 zs | 0.639 / 0.921 |
| 0.90 as | 450 zs | 1463 eV | 461 zs | 829 zs | 877 zs | 888 zs | 0.921 / 0.987 |

These |S| values at 1.5 and 5 keV match synthesis §4 to 1 zs. The excluded minimum-phase group-delay S at 5 keV and 0.35 as is 307 zs, so the all-pass signal at 5 keV is a factor 0.73 smaller; going up to 12.8 keV almost recovers it (322 zs).

![signature](figures/allpass_streaking_signature.png)

**Energy pairs that maximize the signal.** For a fixed slow line, |S| increases monotonically with E_hi. The best pair is the lowest practical slow line (10–100 eV) against the highest practical fast line. Mid-energy pairs are weaker: 1.5 vs 5 keV gives only 176 zs at 0.35 as, versus 224 zs for 10 eV vs 5 keV and 322 zs for 10 eV vs 12.8 keV. To test the *shape* (and to discriminate all-pass from a constant residual or from a Wigner-like 1/v term), E_hi should be scanned through E_1/2, i.e. through 1.5–8 keV, not taken at a single point.

**How the two survivors differ.**

- All-pass: S(E) has the curve above, and a field-referenced low-energy clock sees an **advance** of magnitude τ_c.
- Incoherent lag: S(E) = 0 at every energy pair. Only an absolute clock sees a delay +τ_c, the same at all E.

A two-line relative measurement with no energy dependence is a null for all-pass and a null for incoherent. An attoclock residual of the right *magnitude* still has to be read with its *sign*: delay versus advance.

---

## 4. Required timing precision (DERIVED)

Targets, fixed: 3σ detection at the window edges, and a one-sided 95 % exclusion of the whole window (central value 0). On the relative observable |S|, with E_lo = 10 eV:

| E_fast | \|S\| (0.35–0.90 as) | 3σ at 0.35 as | 3σ at 0.90 as | 95 % exclusion | gap vs 10 as (3σ @ 0.35 / 95 %) |
|---|---|---|---|---|---|
| 1.5 keV | 48–461 zs | 16.0 zs | 154 zs | 29.2 zs | ×625 / ×343 |
| 3 keV | 136–727 zs | 45.4 zs | 242 zs | 82.7 zs | ×220 / ×121 |
| 5 keV | 224–829 zs | **74.5 zs** | 276 zs | 136 zs | **×134 / ×74** |
| 9 keV | 298–877 zs | 99.3 zs | 292 zs | 181 zs | ×101 / ×55 |
| 12.8 keV | 322–888 zs | **107 zs** | 296 zs | 196 zs | **×93 / ×51** |

The 10 as comparison is the Driver et al. 2024 angular-gradient systematic (CITED, §6). It is a demonstrated *method* precision at soft X-ray kinetic energies, not a demonstrated precision on 5–13 keV photoelectrons (see the imaging caveat in §6).

---

## 5. Incoherent lag, and the attoclock for both survivors (DERIVED)

The incoherent branch has delay = τ_c at every energy, so a relative keV measurement cannot see it. The attoclock remains the only current absolute, field-referenced test. The UHP-analytic all-pass has |τ_g| → τ_c at the same low energies, so the attoclock magnitude spec is identical for both survivors. It is unchanged from the 2026-11-30 note:

| Target | total σ | vs current 6.3 as | angle at 770 nm |
|---|---|---|---|
| 3σ at 0.35 as | 0.117 as | ×54 | 0.016° |
| 3σ at 0.90 as | 0.300 as | ×21 | 0.042° |
| 95 % exclusion of the window | **0.213 as** | **×30** | **0.030°** |

The make-or-break requirement is still an intensity scale ≤ 0.27 % (best demonstrated 1 %), theory ≤ 0.017°, and about ×650 in counts, as in the 2026-11-30 budget.

**Sign, stated plainly.** The 2019 residual exp − TDSE = −10.6 ± 6.3 as (REPO ee733ec) sits on the *advance* side. For the excluded "universal delay" reading that was the wrong sign. For the UHP-analytic all-pass it is the right sign, but the residual is an order of magnitude larger than the window and was read as an intensity systematic. It is **not evidence** for the window. A future attoclock at the 0.213 as spec could distinguish an all-pass advance from an incoherent delay by the sign of a significant residual, once the intensity scale is under control.

---

## 6. Facility match (CITED, fetched 2026-12-01)

**LCLS-II-HE** is the best energy match for the tight window. E_1/2(0.35 as) = 3.76 keV sits just below the HE hard-X-ray range, and 5–12.8 keV covers 64–92 % of saturation. Official statements, not a single date:

- LCLS-II-HE fact sheet (November 2026): "extending the X-ray energy range from 5 keV to 13 keV"; "3,000-fold increase in the brightness of these high-energy ('hard') X-rays."
- Gonnella, *Status of LCLS-II-HE*, 17 August 2026: "Photon Energy 200 – 12,800 eV" for HE versus "200 – 5,000 eV" for LCLS-II; "20 µJ @ 12.8 keV"; "LCLS-II-HE Will Begin Delivering X-Rays to Users in Mid-2027!"
- LCLS Run 27 Town Hall, 4 February 2026: "LCLS-II-HE Long Down Time: Jan 2026 – Jan 2027"; "Early finish for HE First Light: Oct 2027."
- Alsberg, 22 September 2025: first lasing September 2027, first users December 2027.

The official user-start window is therefore mid-to-late 2027, not a single month.

**Demonstrated delay precision at LCLS (not yet at HE energies).** Driver et al., arXiv:2402.12764 (*Nature* **632**, 762, 2024): "We measure the photoemission delay of low energy electrons from the oxygen K-shell of nitric oxide with respect to >120 eV electrons emitted from the nitrogen K-shell of the same molecule ionzied by the same attosecond x-ray pulse." The reference "can be calculated with confidence to be less than ∼5 as with reference to the arrival of the x-ray pulse." They report "delays, ranging up to 700 attoseconds in NO." The SI: "additional error accumulated due to neglecting the angular gradient is below ∼10 as at the 2.3 µm streaking wavelength." The spectrometer: "c-VMI… detection of electrons of kinetic energies up to a few hundred electron volts." So the ~10 as figure is a demonstrated angular-streaking systematic on a same-pulse two-line measurement, at kinetic energies of order 10² eV, not at 5–13 keV.

**EuXFEL** already has hard-X-ray attosecond *pulses*, which LCLS-II-HE does not yet. Yan et al., *Nat. Photonics*, 25 November 2024: "9 keV single-spike X-ray pulses with a mean pulse energy of around 180 μJ… estimated average pulse duration of 200 as at full-width at half-maximum"; "attosecond X-ray pulses at a 2.25 MHz repetition rate." That is pulse generation, not a published photoemission-delay measurement at 9 keV. SQS Cookiebox (16-eTOF, 1030 nm) has been "successfully commissioned" for "characterization of short pulses (< 3.5 fs)"; Funke et al., DPG 2024, quote "pulse durations on the order of 300 as" at SQS, which is a soft-X-ray pulse diagnostic, not a keV two-line delay precision. No demonstrated attosecond photoemission-delay precision at 9 keV was found this session.

**SwissFEL Aramis** covers the energy window: "hard X-ray (1.77 – 12.4 KeV) beamline" (PSI). Pump-probe timing is quoted as "accuracy of <10 fs" — femtoseconds, not attoseconds. No demonstrated attosecond angular-streaking photoemission-delay precision was found this session.

**Hardware gap, in addition to the timing gap.** Imaging 5–13 keV photoelectrons in a c-VMI-style spectrometer is not what has been demonstrated ("a few hundred electron volts"). The gap factors versus 10 as therefore compare the *method's* published systematic to the required σ(S); they do not include a still-unquantified keV-imaging systematic. A practical two-line target at 9–13 keV photons also has to produce a slow (10–100 eV) line, for example a high-Z K-edge just below the photon energy, a mixed-gas / two-color scheme, or a scan that walks a core line from slow to fast. That is an experimental-design problem, not a change in |S|.

---

## 7. Other constraints the all-pass must satisfy (checked)

**Optical sum rules: satisfied automatically.** |H| = 1 on the real axis, so the photoionization cross section is unchanged. Thomas–Reiche–Kuhn / oscillator-strength sum rules, and the X-ray attenuation and ionization tests that excluded the minimum-phase kernel, are untouched. That is the point of the all-pass.

**Wigner causality bound on negative delays: does not exclude the window.** CITED, Wigner, *Phys. Rev.* **98**, 145 (1955): "the scattered wave cannot leave the scatterer before the incident wave has reached it"; "the 'retardation' cannot assume arbitrarily large negative values, in classical theory it could not be less than −2a"; "dn/dk > −a"; "the wave nature of the particles does permit some infringement"; "nevertheless, (2) is essentially preserved also in quantum theory. It does hold, in particular, for large k."

The corresponding time-delay bound is τ > −2a/v (and, for photoionization as half-scattering, a tighter τ > −a/v is sometimes used). Taking a = a_0 (atomic size; a smaller a is the more restrictive choice) and a non-relativistic v = c √(2E/m_e c²) (at 5 keV, v/c ≈ 0.14, so a relativistic correction is about 1 % and is not needed for this bound):

| E | −2 a_0/v | −a_0/v | all-pass advance in the window |
|---|---|---|---|
| 10 eV (slow line; most restrictive) | −56.4 as | −28.2 as | 0.35–0.90 as |
| 100 eV | −17.8 as | −8.9 as | 0.35–0.90 as |
| 5 keV | −2.52 as | −1.26 as | only 27–71 zs (almost saturated) |

An advance of 0.90 as at 10 eV is a factor 31 inside even the tighter −a_0/v bound. The bound does not exclude either sign of the window at atomic size. (Using a few times a_0 only loosens it.)

**No other hard constraint was found** that the all-pass must satisfy and that the window fails. The remaining objection is theoretical, not a sum-rule or causality exclusion: see §8.

---

## 8. The all-pass branch's theoretical weakness, stated plainly

There is **no mechanism** for a *universal* amplitude zero — a Blaschke factor with the same τ_a for every atom, shell, and energy. UHP zeros of D(E) do occur (Cooper minima, channel couplings, shape-resonance partners), and they add Lorentzian delay terms, but they are channel-specific and energy-specific. The topology of D(E) is exactly the loophole that lets a delay exist without a cross-section change: Ji, Kheifets et al. note that "a quantitative reproduction of the cross section is not sufficient to guarantee the accuracy of calculated photoionisation delays," because of the winding number in the complex plane. That is a statement about particular structured continua, not a licence for one universal zero.

The all-pass also ceases to be a positive "release-time density": the causal impulse response is a prompt δ(t) plus an exponential for t > 0, with a sign change, not a delayed probability density. The "particle-to-wave release" picture is lost. The branch is alive as a mathematically allowed factor, not as a derived mechanism.

---

## 9. Best experiment

1. **Cheapest magnitude test of both survivors: the attoclock**, table-top, at the PHY-52 spec. 95 % exclusion still needs total σ ≤ 0.213 as (×30 versus the current 6.3 as). The intensity scale ≤ 0.27 % remains the make-or-break item. This test does not see the all-pass *shape*. It can, if the residual is significant and the intensity systematic is controlled, distinguish an all-pass advance from an incoherent delay by sign.
2. **Distinctive all-pass test: same-pulse two-line angular streaking**, scanning the fast line through E_1/2 (1.46–3.76 keV) up to 9–12.8 keV, against a 10–100 eV slow line. This is the only measurement that can see the curve in the figure and thereby separate all-pass from incoherent (S = 0) and from a 1/v Wigner remainder. **LCLS-II-HE (5–12.8 keV, users mid-to-late 2027)** is the best facility match for the tight-window half-saturation. **EuXFEL** already has 9 keV, ~200 as pulses, so it is the earliest place the energy is available, but it has no demonstrated two-line photoemission-delay precision at that energy. **SwissFEL Aramis** covers 1.77–12.4 keV but the quoted timing tool is <10 fs.
3. H₂ event-level data (PHY-37) still test only an angle-dependent term, not isotropic τ_c.

None of these is feasible at the required σ today. The all-pass keV measurement is a next-generation target (timing gap ×51–134, plus a keV-imaging gap). The attoclock is nearer, and is blocked by intensity calibration rather than by photon energy.

---

## 10. Caveats

1. **Sign convention.** If a future analysis were to adopt the non-analytic PHY-56 form anyway, |S| and the precision table would stand and the predicted sign would flip back to "fast electron earlier." That form is not allowed under the analyticity used to exclude the minimum-phase kernel, so this note does not treat it as a live prediction.
2. **The 10 as figure is not a keV-electron precision.** Driver's c-VMI reaches "a few hundred electron volts." Gap factors versus 10 as understate the hardware work remaining at 5–13 keV.
3. **LCLS-II-HE user dates conflict** across official 2025–2026 sources (mid-2027 / first light October 2027 / first users December 2027). The range is reported, not a picked date.
4. **EuXFEL 9 keV, 200 as** is a pulse-duration result, not a delay-metrology result.
5. **A slow/fast pair at 9–13 keV photons** needs a near-threshold slow line or a two-color / mixed-gas scheme. Not automatically available in a single core-level spectrum of a light atom.
6. **The attoclock 2019 residual** has the same sign as an all-pass advance and must not be quoted as evidence.
7. **Universality (A1)** is still assumed. A non-universal all-pass (a zero in one channel) is ordinary atomic physics and is not this claim.
8. **No anomaly** attributable to a release delay has been seen.

---

## 11. What this changes in the repo

- This document and its script and figure are the all-pass / incoherent precision spec. The 2026-11-30 keV numbers (minimum-phase, ×54–86 at 5 keV) should not be used.
- The attoclock half of the 2026-11-30 note still stands, including the intensity-scale budget, and is restated in §5 with the sign clarification.
- [release-delay-experiment-proposal.md](release-delay-experiment-proposal.md) Table A remains the excluded minimum-phase reading. The live keV curve is the figure above.
- Synthesis §4 keeps its |S| table and is amended for the UHP-analytic form and the sign.

---

## 12. Inputs fetched 2026-12-01 (quote and source)

| Input | Quote or value | Source |
|---|---|---|
| ħ = 6.582119569×10⁻¹⁶ eV s (exact) | "6.582 119 569... x 10 -16 eV s (exact)" | [NIST CODATA, Value?hbarev](https://physics.nist.gov/cgi-bin/cuu/Value?hbarev) |
| c = 299792458 m/s (exact) | "299 792 458 m s -1 (exact)" | [NIST CODATA, Value?c](https://physics.nist.gov/cgi-bin/cuu/Value?c) |
| m_e c² = 0.51099895069 MeV | "0.510 998 950 69 MeV" | [NIST CODATA, Value?mec2mev](https://physics.nist.gov/cgi-bin/cuu/Value?mec2mev) |
| a_0 = 5.29177210544×10⁻¹¹ m | "5.291 772 105 44 x 10 -11 m" | [NIST CODATA 2022, Value?bohrrada0](https://physics.nist.gov/cgi-bin/cuu/Value?bohrrada0) |
| Analyticity of the amplitude | "the scattering amplitude was shown to be analytical in the upper-half complex k-plane for the physical region of the reaction"; "using the analyticity of the ionisation amplitude" | Ji, Kheifets et al., [arXiv:2301.03697](https://arxiv.org/abs/2301.03697) |
| Cross section does not fix the delay | "a quantitative reproduction of the cross section is not sufficient to guarantee the accuracy of calculated photoionisation delays" | same, introduction |
| Wigner bound | "the scattered wave cannot leave the scatterer before the incident wave has reached it"; "the 'retardation' cannot assume arbitrarily large negative values, in classical theory it could not be less than −2a"; "dn/dk > −a" | Wigner, *Phys. Rev.* **98**, 145 (1955), [PDF](https://chaosbook.org/library/WignerDelay55.pdf) |
| LCLS-II-HE energy and brightness | "extending the X-ray energy range from 5 keV to 13 keV"; "3,000-fold increase in the brightness of these high-energy ('hard') X-rays." | [LCLS-II-HE fact sheet, Nov 2026](https://www6.slac.stanford.edu/sites/default/files/2026-11/LCLS-II-HE_Fact_Sheet_112026.pdf) |
| LCLS-II-HE 12.8 keV, mid-2027 users | "Photon Energy 200 – 12,800 eV"; "20 µJ @ 12.8 keV"; "LCLS-II-HE Will Begin Delivering X-Rays to Users in Mid-2027!" | Gonnella, Status of LCLS-II-HE, 17 Aug 2026 |
| Alternate HE timeline | "LCLS-II-HE Long Down Time: Jan 2026 – Jan 2027"; "Early finish for HE First Light: Oct 2027." | LCLS Run 27 Town Hall, 4 Feb 2026 |
| Alternate HE timeline | first lasing Sep 2027, first users Dec 2027 | Alsberg, 22 Sep 2025 |
| Demonstrated two-line X-ray delay method | "photoemission delay of low energy electrons from the oxygen K-shell of nitric oxide with respect to >120 eV electrons … ionzied by the same attosecond x-ray pulse"; "less than ∼5 as with reference to the arrival of the x-ray pulse"; "delays, ranging up to 700 attoseconds in NO." | Driver et al., [arXiv:2402.12764](https://arxiv.org/abs/2402.12764) |
| ~10 as systematic; keV imaging not demonstrated | "additional error accumulated due to neglecting the angular gradient is below ∼10 as at the 2.3 µm streaking wavelength"; "detection of electrons of kinetic energies up to a few hundred electron volts" | same, SI |
| EuXFEL 9 keV attosecond pulses | "9 keV single-spike X-ray pulses with a mean pulse energy of around 180 μJ… estimated average pulse duration of 200 as at full-width at half-maximum"; "attosecond X-ray pulses at a 2.25 MHz repetition rate" | Yan et al., *Nat. Photonics*, 25 Nov 2024 |
| SwissFEL energy and timing | "hard X-ray (1.77 – 12.4 KeV) beamline"; pump-probe "accuracy of <10 fs" | [PSI Aramis](https://www.psi.ch/en/lsx/aramis-swissfel) |
| Window, attoclock residual, 6.3 as | τ_c = 0.35–0.9 as; exp−TDSE = −10.6 ± 6.3 as | REPO, ee733ec / published-data-tests-2026-11-30.md |

Constants used as numbers are the NIST values in the table. The window edges and the 6.3 as / −10.6 as attoclock figures are repository results, not re-fitted here.
