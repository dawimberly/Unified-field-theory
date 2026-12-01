# All-pass keV streaking and attoclock: precision requirements for the surviving τ_c branches

**Date** 2026-12-01 (America/Chicago); **revised the same day** after an internal review of the working paper (commit `af3a1fe`). The first version of this note used opposite half-plane conventions for H_mp and H_ap and reported the causal all-pass as an advance. Magnitudes |S| were already correct and are unchanged. **Script** [`physics/allpass_streaking_spec.py`](physics/allpass_streaking_spec.py) (NumPy + matplotlib; includes a numerical sign and causality check, ALL PASS). **Figure** [`figures/allpass_streaking_signature.png`](figures/allpass_streaking_signature.png). **Builds on** [cross-track-synthesis-2026-12-01.md](cross-track-synthesis-2026-12-01.md) §§3–4 and 9, and replaces the keV half of [precision-requirements-2026-11-30.md](precision-requirements-2026-11-30.md), which used the now-excluded minimum-phase kernel. The working paper is [release_time_bounds](../paper/release_time_bounds.pdf).

Labels: **DERIVED** by the script from the stated inputs. **CITED** from sources fetched on 2026-12-01, with quotes in §12. **ASSUMED** is a modelling choice. **UNVERIFIED** is not established. Targets are fixed, not tuned.

The interval τ_c = 0.35–0.9 as (REPO, 0b41390 and ee733ec) is a **motivating range** of H₂ ceilings, not a window and not a lower bound on an isotropic τ_c: the 0.35 as edge comes from |d| < 350 zs on an *angle-dependent* term. Nothing bounds an isotropic τ_c from below. The only real ceiling on a universal τ_c is the attoclock, 10.3 as at 95 % (REPO ee733ec). The minimum-phase exclusion holds for any τ_c above ~21–113 zs, independently of the motivating range. The incoherent (pure-delay) branch is allowed anywhere under the attoclock ceiling.

This note covers the two principal surviving branches: the **causality-compatible all-pass** (energy-dependent *delay*, unit modulus) and a **pure time translation** H = exp(i E τ_c/ħ) (a global clock offset, flat delay, attoclock only). The contrived two-population kernel is left to synthesis §3.4. There p is an *amplitude* weight, not an electron fraction: the delayed tail carries only p² of the flux (0.026% at p=0.016, low energy), and the high-energy deficit is 1−(1−p)² = 2p−p² ≈ 2p (script `two_population_deficit`).

---

## 1. What changed

The 2026-11-30 keV-streaking spec assumed the coherent minimum-phase factor. In the convention used throughout this revision — time factor e^{−iEt/ħ}, causal ⇒ analytic in the UHP, delay τ_g = +ħ ∂φ/∂E — that kernel is H_mp = 1/(1 − i x), x = E τ_c/ħ, with delay +τ_c/(1+x²) and |H|² = 1/(1+x²) unchanged. Causality plus X-ray attenuation and ionization exclude the minimum-phase reading for *any* τ_c above ~21–113 zs (synthesis §3; this does not depend on the motivating range). The all-pass reading keeps |H| = 1, so it evades those tests, and it still has a keV signature, but the shape and the half-saturation energy change. The causal all-pass is a **delay**, not an advance: a unimodular function analytic in the UHP is an inner function, and its phase derivative is non-negative (Bechhoefer, *Am. J. Phys.* **79**, 1053 (2011); Dang & Qian, *IEEE Trans. Signal Process.* **59**, 4708 (2011)).

The attoclock magnitude spec is unchanged, because both survivors have δ = +τ_c (a delay) at attoclock energies. The attoclock *sign* can no longer distinguish them. The two-line keV scan is the only discriminator.

---

## 2. Which all-pass, and why the causal form is a delay

**ASSUMED (hypothesis, all-pass branch).** The photoionization amplitude carries a universal unit-modulus factor whose low-energy group delay has magnitude τ_c.

Convention (one, throughout): time factor e^{−iEt/ħ}; causal ⇔ H analytic in the UHP of E; group delay τ_g = +ħ dφ/dE. A delayed signal f(t−τ) multiplies by e^{i E τ/ħ}. The first draft of this note (and of the working paper, commit `af3a1fe`) mixed this derivative with the opposite one, and wrote H_mp with a UHP pole.

Two algebraic forms have the same |H| = 1 and the same |τ_g|:

| Form | Pole of H(E) | Analytic in the UHP of E? | Signed group delay τ_g = +ħ d(arg H)/dE |
|---|---|---|---|
| PHY-56 / first-draft write-up, H = (1 − i x)/(1 + i x), x = E τ_a/ħ, τ_a = τ_c/2 | E = + i ħ/τ_a (upper half-plane) | **no** (IFT of H−H(∞) has support at t<0) | − 2 τ_a / (1 + x²) (an **advance**; illegal in this convention) |
| Blaschke / causal, H = (E − i γ)/(E + i γ), γ = ħ/τ_a; φ = −2 arctan(γ/E) for E>0 | E = − i γ (lower half-plane); zero in the UHP | **yes** | + 2 τ_a / (1 + x²) (a **delay**, largest at low E) |

**CITED.** Ji, Kheifets et al., arXiv:2301.03697: "the scattering amplitude was shown to be analytical in the upper-half complex k-plane"; "using the analyticity of the ionisation amplitude, Im{ln(D(E))} is similarly connected to its real part." The same analyticity was used in synthesis §3 to exclude the minimum-phase kernel. A factor of D(E) is therefore not allowed to have a pole in the upper half-plane of E (or of k).

**Verdict.** The form H = (1 − i x)/(1 + i x) reproduces the published |S| numbers (48–461 zs at 1.5 keV, 224–829 zs at 5 keV) but is **not** a legal factor of D(E) in this convention. This note takes the UHP-analytic Blaschke factor as the all-pass branch. The **magnitudes** |S| and the precision table are unchanged. The signed delay is **positive**: the slow electron comes out *later* than the fast one (a delay that shrinks toward zero as E increases). The companion script asserts this by a finite-difference phase derivative (all causal kernels have τ_g > 0; the illegal form has τ_g < 0) and by an inverse Fourier transform of each regularized kernel that vanishes for t<0.

**Energy variable (ASSUMED).** E is identified with kinetic energy, as in the original proposal. Using hν instead only strengthens the minimum-phase exclusion. For the all-pass, E_1/2 and the table energies are those of the chosen variable, so the keV-test specification is conditional on that assumption. Companion numbers for neon K (I = 870.2 eV; E_lo still 10 eV kinetic): at τ_c = 0.35 as, |S|(5 keV kinetic) = 224 zs versus |S|(hν = 5.87 keV) = 248 zs (+11 %); the shift is +2.6 % at 9 keV and +1.0 % at 12.8 keV. At 0.90 as the shifts are smaller (+2.2 % / +0.4 % / +0.2 %).

The overall phase jump of π at E → 0 in the causal form is invisible to a relative measurement. Streaking and RABBITT measure the group delay, not the phase delay π ħ/E (~207 as at 10 eV), so that large number is not an observable here.

---

## 3. Predicted signature (DERIVED)

With τ_a = τ_c/2, so that τ_g(E → 0) = +τ_c,

  τ_g(E) = + 2 τ_a / [1 + (E τ_a/ħ)²],

  S(E_lo, E_hi) ≡ δ(E_lo) − δ(E_hi),    |S| = |τ_g(E_lo) − τ_g(E_hi)|.

The half-magnitude energy is E_1/2 = 2 ħ / τ_c. |S| grows as E_hi² at low energy, passes E_1/2, and saturates at τ_c for E_hi ≫ E_1/2. A slow line at 10–100 eV sits on the plateau: moving E_lo from 10 eV to 100 eV changes |S|(5 keV) by 0.11 % (0.35 as) or 0.50 % (0.90 as).

| τ_c | τ_a | E_1/2 | \|S\|(1.5 keV) | \|S\|(5 keV) | \|S\|(9 keV) | \|S\|(12.8 keV) | fraction of saturation at 5 / 12.8 keV |
|---|---|---|---|---|---|---|---|
| 0.35 as | 175 zs | 3761 eV | 48 zs | 224 zs | 298 zs | 322 zs | 0.639 / 0.921 |
| 0.90 as | 450 zs | 1463 eV | 461 zs | 829 zs | 877 zs | 888 zs | 0.921 / 0.987 |

These |S| values at 1.5 and 5 keV match synthesis §4 to 1 zs. The excluded minimum-phase group-delay S at 5 keV and 0.35 as is 307 zs, so the all-pass signal at 5 keV is a factor 0.73 smaller; going up to 12.8 keV almost recovers it (322 zs).

![signature](figures/allpass_streaking_signature.png)

**Energy pairs that maximize the signal.** For a fixed slow line, |S| increases monotonically with E_hi. The recommended slow line is 50–100 eV, away from threshold (Palatchi consistency within 30 as at 10–50 eV; Isinger few-as agreement at 65–100 eV). Moving it from 10 eV to 100 eV changes |S| by at most 0.5% (0.11% at 0.35 as and 5 keV), so the signal cost is negligible. Mid-energy pairs are weaker: 1.5 vs 5 keV gives only 176 zs at 0.35 as, versus 224 zs for 10 eV vs 5 keV and 322 zs for 10 eV vs 12.8 keV. To test the *shape* (and to discriminate all-pass from a constant residual or from a Wigner-like 1/v term), E_hi should be scanned through E_1/2, i.e. through 1.5–8 keV, not taken at a single point.

**How the two survivors differ.**

- All-pass: S(E) has the curve above, and a field-referenced low-energy clock sees a **delay** of magnitude τ_c, falling at high E. That fall also resembles ordinary Wigner delay (~2a/v ~ E^{−1/2}); the all-pass is Lorentzian in E, so a scan through E_1/2 can still discriminate, but the signature is less distinct as new physics than an advance would have been.
- Pure delay / clock offset: H = exp(i E τ_c/ħ) is a global time translation. S(E) = 0 at every energy pair. Only an absolute clock, referenced to the field (attoclock: pulse peak or ellipse major axis), can see a delay +τ_c, and only if the offset relative to that field-defined zero is nonzero. No mechanism is offered for why it would be.

A two-line relative measurement with no energy dependence is a null for all-pass and a null for the clock offset. An attoclock residual of the right *magnitude* is the same sign (a delay) for both branches: the sign no longer distinguishes them. The two-line keV shape scan is the only discriminator.

---

## 4. Required timing precision (DERIVED)

Targets, fixed: 3σ detection *if* τ_c equals each motivating-range edge, and a one-sided 95 % exclusion of τ_c ≥ 0.35 as (central value 0; this would bring the attoclock ceiling down to the motivating-range lower edge — it is not exclusion of a bounded window, because nothing bounds isotropic τ_c from below). Energies in the table are kinetic (**ASSUMED**; see §2). On the relative observable |S|, with E_lo = 10 eV:

| E_fast | \|S\| (0.35–0.90 as) | 3σ at 0.35 as | 3σ at 0.90 as | 95 % exclusion | gap vs 10 as (3σ @ 0.35 / 95 %) |
|---|---|---|---|---|---|
| 1.5 keV | 48–461 zs | 16.0 zs | 154 zs | 29.2 zs | ×625 / ×343 |
| 3 keV | 136–727 zs | 45.4 zs | 242 zs | 82.7 zs | ×220 / ×121 |
| 5 keV | 224–829 zs | **74.5 zs** | 276 zs | 136 zs | **×134 / ×74** |
| 9 keV | 298–877 zs | 99.3 zs | 292 zs | 181 zs | ×101 / ×55 |
| 12.8 keV | 322–888 zs | **107 zs** | 296 zs | 196 zs | **×93 / ×51** |

The 10 as comparison is the Driver et al. 2024 angular-gradient systematic (CITED, §6). It is a demonstrated *method* precision at soft X-ray kinetic energies, not a demonstrated precision on 5–13 keV photoelectrons (see the imaging caveat in §6).

---

## 5. Clock-offset branch, and the attoclock for both survivors (DERIVED)

The clock-offset branch is a pure time translation e^{i E τ_c/ħ}: delay = τ_c at every energy, so a relative keV measurement cannot see it. It is a global clock offset, not a distinct “rate-level” mechanism. The open question is what would make the offset nonzero relative to the field that defines the attoclock zero (the pulse peak, or the major axis of the polarization ellipse). The attoclock remains the only current absolute, field-referenced test. The UHP-analytic all-pass has τ_g → +τ_c at the same low energies, so the attoclock magnitude spec is identical for both survivors. It is unchanged from the 2026-11-30 note:

| Target | total σ | vs current 6.3 as | angle at 770 nm |
|---|---|---|---|
| 3σ at 0.35 as | 0.117 as | ×54 | 0.016° |
| 3σ at 0.90 as | 0.300 as | ×21 | 0.042° |
| 95 % excl. of τ_c ≥ 0.35 as | **0.213 as** | **×30** | **0.030°** |

The make-or-break requirement is still an intensity scale ≤ 0.27 % (best demonstrated 1 %), theory ≤ 0.017°, and about ×650 in counts, as in the 2026-11-30 budget.

**Sign, stated plainly.** The 2019 residual exp − TDSE = −10.6 ± 6.3 as (REPO ee733ec) sits on the *advance* side. That is the **wrong sign for both** surviving branches (clock offset and causal all-pass are both delays). The residual is an order of magnitude larger than 0.9 as and was read as an intensity systematic. It is **not evidence** for either branch, and a future attoclock at the 0.213 as spec **cannot** distinguish them by sign. Only the two-line keV shape scan can.

---

## 6. Facility match (CITED, fetched 2026-12-01)

**LCLS-II-HE** is the best energy match for the half-saturation at the 0.35 as motivating-range edge. E_1/2(0.35 as) = 3.76 keV sits just below the HE hard-X-ray range, and 5–12.8 keV covers 64–92 % of saturation. Official statements, not a single date:

- LCLS-II-HE fact sheet (November 2026): "extending the X-ray energy range from 5 keV to 13 keV"; "3,000-fold increase in the brightness of these high-energy ('hard') X-rays."
- Gonnella, *Status of LCLS-II-HE*, 17 August 2026: "Photon Energy 200 – 12,800 eV" for HE versus "200 – 5,000 eV" for LCLS-II; "20 µJ @ 12.8 keV"; "LCLS-II-HE Will Begin Delivering X-Rays to Users in Mid-2027!"
- LCLS Run 27 Town Hall, 4 February 2026: "LCLS-II-HE Long Down Time: Jan 2026 – Jan 2027"; "Early finish for HE First Light: Oct 2027."
- Alsberg, 22 September 2025: first lasing September 2027, first users December 2027.

Official statements of the date when user operations start therefore range over mid-to-late 2027, not a single month.

**Demonstrated delay precision at LCLS (not yet at HE energies).** Driver et al., arXiv:2402.12764 (*Nature* **632**, 762, 2024): "We measure the photoemission delay of low energy electrons from the oxygen K-shell of nitric oxide with respect to >120 eV electrons emitted from the nitrogen K-shell of the same molecule ionzied by the same attosecond x-ray pulse." The reference "can be calculated with confidence to be less than ∼5 as with reference to the arrival of the x-ray pulse." They report "delays, ranging up to 700 attoseconds in NO." The SI: "additional error accumulated due to neglecting the angular gradient is below ∼10 as at the 2.3 µm streaking wavelength." The spectrometer: "c-VMI… detection of electrons of kinetic energies up to a few hundred electron volts." So the ~10 as figure is a demonstrated angular-streaking systematic on a same-pulse two-line measurement, at kinetic energies of order 10² eV, not at 5–13 keV.

**EuXFEL** already has hard-X-ray attosecond *pulses*, which LCLS-II-HE does not yet. Yan et al., *Nat. Photonics*, 25 November 2024: "9 keV single-spike X-ray pulses with a mean pulse energy of around 180 μJ… estimated average pulse duration of 200 as at full-width at half-maximum"; "attosecond X-ray pulses at a 2.25 MHz repetition rate." That is pulse generation, not a published photoemission-delay measurement at 9 keV. SQS Cookiebox (16-eTOF, 1030 nm) has been "successfully commissioned" for "characterization of short pulses (< 3.5 fs)"; Funke et al., DPG 2024, quote "pulse durations on the order of 300 as" at SQS, which is a soft-X-ray pulse diagnostic, not a keV two-line delay precision. No demonstrated attosecond photoemission-delay precision at 9 keV was found this session.

**SwissFEL Aramis** covers the energy range: "hard X-ray (1.77 – 12.4 KeV) beamline" (PSI). Pump-probe timing is quoted as "accuracy of <10 fs" — femtoseconds, not attoseconds. No demonstrated attosecond angular-streaking photoemission-delay precision was found this session.

**Hardware gap, in addition to the timing gap.** Imaging 5–13 keV photoelectrons in a c-VMI-style spectrometer is not what has been demonstrated ("a few hundred electron volts"). The gap factors versus 10 as therefore compare the *method's* published systematic to the required σ(S); they do not include a still-unquantified keV-imaging systematic. A practical two-line target at 9–13 keV photons also has to produce a slow (10–100 eV) line, for example a high-Z K-edge just below the photon energy, a mixed-gas / two-color scheme, or a scan that walks a core line from slow to fast. That is an experimental-design problem, not a change in |S|.

---

## 7. Other constraints the all-pass must satisfy (checked)

**Optical sum rules: satisfied automatically.** |H| = 1 on the real axis, so the photoionization cross section is unchanged. Thomas–Reiche–Kuhn / oscillator-strength sum rules, and the X-ray attenuation and ionization tests that excluded the minimum-phase kernel, are untouched. That is the point of the all-pass.

**Wigner causality bound: inapplicable to a delay.** The bound τ > −2a/v (Wigner 1955) constrains advances. The causal all-pass is a delay, so the −28 as (−a₀/v at 10 eV) figure does not test this branch.

**Atomic Wigner term and theory uncertainty.** Real atoms already have positive, energy-dependent Wigner (and Coulomb–laser) delays of a few to tens of attoseconds typically at low energy, falling with E; delays of hundreds of attoseconds appear only near Cooper minima, shape resonances, and the NO K-edge. A universal sub-as Lorentzian has to be extracted from under that channel-specific term. Table |S| and the 75–107 zs timing specification assume a calibrated ab initio subtraction. Fetched 1 December 2026:

- Isinger et al., *Science* **358**, 893 (2017), doi 10.1126/science.aao7043: neon 2s Wigner delay “approximately equal to −3 as” between 65 and 100 eV; 2s–2p difference agrees with calculations “within a few attoseconds.”
- Kheifets, *J. Phys. B* **56**, 022001 (2023), doi 10.1088/1361-6455/acb188, Table 1: Ne 2s–2p at 105 eV, theories 8.4–12 as, Isinger experiment 11 ± 7 as. Near the Ar 3s Cooper minimum, correlation “drives the time delay in the 3s shell to several hundreds of attoseconds.”
- Palatchi et al., *J. Phys. B* **47**, 245003 (2014), doi 10.1088/0953-4075/47/24/245003: extracted rare-gas delays “are consistent within 30 as over the energy range from 10 to 50 eV.”
- Driver et al. 2024 (already cited): delays “ranging up to 700 attoseconds” near the O K threshold of NO; a high-energy N K reference “calculated with confidence to be less than ∼5 as.”

The required theory accuracy on the slow-minus-fast atomic delay is 75–107 zs (0.075–0.107 as) at 3σ for 0.35 as. Existing consistency is a few as in the cleanest valence cases, ~30 as over 10–50 eV, and ≲5 as for Driver's high-energy reference — still a factor of 50–70 coarser than 75–107 zs (400× if the 30 as figure is used). No calibrated ab initio subtraction at 5–13 keV at this accuracy was found. Without one, the shape test is limited by theory uncertainty, not just by σ(S).

**Lorentzian vs E^{−1/2} (DERIVED, script `shape_discrimination`).** Wigner ~ E^{−1/2} only in a Coulomb-like regime, away from thresholds and resonances. On the proposed scan (slow line fixed at 10 eV, fast line 1–13 keV) the two are *not* degenerate: between 1.5 and 12.8 keV, S for E^{−1/2} rises by only 6%, while the 0.35 as all-pass still rises through E_{1/2} by a factor of 6.7. Best-fit residual on a six-point grid: 111 zs (E^{−1/2}; A E^{−1/2}+B is the same, because a constant cancels in S), or 88 zs for free n (including the log limit). The σ requirement uses χ² = Σ r_i²/σ² over N points and a threshold Δχ²_k between the noiseless all-pass and the best-fit alternative, where Δχ²_k is the exact two-sided 3σ (99.73%) χ² quantile for the k fitted parameters of the alternative: 9 for k = 1 and 11.83 for k = 2 (−2 ln erfc(3/√2); equals `chi2.ppf(0.9973002, 2)`). Then σ = sqrt(Σ r_i² / Δχ²_k) = rms √N / √Δχ²_k. For N = 6: σ ≲ 90 zs for the one-parameter E^{−1/2} fit (rms 111 zs, Δχ² = 9), comparable to the 75 zs timing spec; σ ≲ 62 zs for the two-parameter free-n fit (rms 88 zs, Δχ² = 11.83). The earlier single-threshold Δχ² = 9 would give 71 zs for free n, which is only about 2.5σ at 2 dof, so 71 zs was lenient. Subtlety: the all-pass τ_c is itself a fitted parameter, so both models have free parameters; the thresholds are standard approximations, not a Monte-Carlo calibration. A two-point measurement at 5 and 12.8 keV *is* nearly degenerate with A E^{−n} at 0.90 as (residual 0.12 zs), because both points sit past E_{1/2}. Discrimination requires a scan through E_{1/2}, not two high-energy lines.



---

## 8. The all-pass branch's theoretical weakness, stated plainly

There is **no mechanism** for a *universal* amplitude zero — a Blaschke factor with the same τ_a for every atom, shell, and energy. UHP zeros of D(E) do occur (Cooper minima, channel couplings, shape-resonance partners), and they add Lorentzian delay terms, but they are channel-specific and energy-specific. The topology of D(E) is exactly the loophole that lets a delay exist without a cross-section change: Ji, Kheifets et al. note that "a quantitative reproduction of the cross section is not sufficient to guarantee the accuracy of calculated photoionisation delays," because of the winding number in the complex plane. That is a statement about particular structured continua, not a licence for one universal zero.

The all-pass also ceases to be a positive "release-time density": the causal impulse response is a prompt δ(t) plus an exponential for t > 0, with a sign change, not a delayed probability density. The "particle-to-wave release" picture is lost. The branch is alive as a mathematically allowed factor, not as a derived mechanism.

---

## 9. Best experiment

1. **Cheapest magnitude test of both survivors: the attoclock**, table-top, at the PHY-52 spec. 95 % exclusion of τ_c ≥ 0.35 as still needs total σ ≤ 0.213 as (×30 versus the current 6.3 as). The intensity scale ≤ 0.27 % remains the make-or-break item. This test does not see the all-pass *shape*, and its sign can no longer distinguish an all-pass from a clock offset: both are delays, and the 2019 residual is the wrong sign for both.
2. **Distinctive all-pass test — now the only discriminator: same-pulse two-line angular streaking**, scanning the fast line through E_1/2 (1.46–3.76 keV, *if* E is kinetic energy; see §2) up to 9–12.8 keV, against a 10–100 eV slow line. This is the only measurement that can see the curve in the figure and thereby separate all-pass from a clock offset (S = 0) and from a 1/v Wigner remainder. **LCLS-II-HE (5–12.8 keV, users mid-to-late 2027)** is the best facility match for the half-saturation at 0.35 as. **EuXFEL** already has 9 keV, ~200 as pulses, so it is the earliest place the energy is available, but it has no demonstrated two-line photoemission-delay precision at that energy. **SwissFEL Aramis** covers 1.77–12.4 keV but the quoted timing tool is <10 fs.
3. H₂ event-level data (PHY-37) still test only an angle-dependent term, not isotropic τ_c.

None of these is feasible at the required σ today. The all-pass keV measurement is a next-generation target (timing gap ×51–134, plus a keV-imaging gap). The attoclock is nearer, and is blocked by intensity calibration rather than by photon energy.

---

## 10. Caveats

1. **Sign convention.** This revision adopts one convention throughout (e^{−iEt/ħ}, UHP analyticity, τ_g = +ħ ∂φ/∂E) and checks it numerically in the script. The illegal PHY-56 form (UHP pole) would flip the sign back to an advance; it is not allowed under the same analyticity used to exclude the minimum-phase kernel, and is not a live prediction.
2. **The 10 as figure is not a keV-electron precision.** Driver's c-VMI reaches "a few hundred electron volts." Gap factors versus 10 as understate the hardware work remaining at 5–13 keV.
3. **LCLS-II-HE user dates conflict** across official 2025–2026 sources (mid-2027 / first light October 2027 / first users December 2027). The range is reported, not a picked date.
4. **EuXFEL 9 keV, 200 as** is a pulse-duration result, not a delay-metrology result.
5. **A slow/fast pair at 9–13 keV photons** needs a near-threshold slow line or a two-color / mixed-gas scheme. Not automatically available in a single core-level spectrum of a light atom.
6. **The attoclock 2019 residual** is the wrong sign for both surviving branches and must not be quoted as evidence for either.
7. **Universality (A1)** is still assumed. A non-universal all-pass (a zero in one channel) is ordinary atomic physics and is not this claim.
8. **No anomaly** attributable to a release delay has been seen.
9. **The 0.35–0.9 as interval is a motivating range, not a window.** Nothing bounds isotropic τ_c from below; the only real ceiling is the attoclock (10.3 as at 95 %).
10. **Energy variable.** E = kinetic energy is assumed. The keV-test specification (E_1/2 and Table |S|) is conditional on that choice; using hν changes the all-pass numbers (see §2) and only strengthens the minimum-phase exclusion.

---

## 11. What this changes in the repo

- This document and its script and figure are the all-pass / clock-offset precision spec, revised the same day to a single sign convention (causal all-pass = delay). The 2026-11-30 keV numbers (minimum-phase, ×54–86 at 5 keV) should not be used.
- The attoclock *magnitude* half of the 2026-11-30 note still stands, including the intensity-scale budget, and is restated in §5. The earlier claim that the attoclock sign distinguishes the branches is withdrawn.
- [release-delay-experiment-proposal.md](release-delay-experiment-proposal.md) Table A remains the excluded minimum-phase reading. The live keV curve is the figure above.
- Synthesis §4 keeps its |S| table and is amended for the UHP-analytic form, the delay (not advance), the motivating-range framing, and the clock-offset reading.
- The working paper [release_time_bounds](../paper/release_time_bounds.pdf) is the archival write-up of the same claims.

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

Constants used as numbers are the NIST values in the table. The motivating-range edges and the 6.3 as / −10.6 as attoclock figures are repository results, not re-fitted here.
