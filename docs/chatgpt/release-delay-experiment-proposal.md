# Proposal: test for a universal photoemission release time τ_c (425 zs – 0.9 as)

> **Update 2026-12-01 (PHY-56), revised the same day: read this first.** Both conventions in A2 below, the phase delay arctan(ωτ)/ω and the group delay τ/[1+(ωτ)²], are the phase of one causal minimum-phase factor. By the Hilbert (Kramers–Kronig) relation, that same factor multiplies the photoionization cross section by 1/[1+(Eτ_c/ħ)²]. That means 74–99 % suppression of keV photoabsorption for the motivating range 0.35–0.9 as, and the exclusion holds for any τ_c above ~21–113 zs, independently of that range. Precision X-ray attenuation data (Si 5–20 keV, Au 38–50 keV) agree with theory to about 5 %, so this reading is **excluded** (τ_c < 48–69 zs). A follow-up literature check (synthesis §9) closes the loophole that the missing flux might go to a non-photoelectric channel: gas-phase photoion/photoelectron yields vs a cryogenic radiometer agree to 4 % at 4.4–13.8 keV, and silicon photodiode ionization vs radiometers agrees to about 1 % at 5 keV. **Table A below therefore describes an excluded reading.** Surviving readings:
> - a pure time translation (a global clock offset, H = exp(i E τ_c/ħ)): S(E) = 0, attoclock only, allowed anywhere under the 10.3 as attoclock ceiling;
> - a causal all-pass *delay* (not an advance): E_1/2 = 2ħ/τ_c, S(5 keV) = 224–829 zs (E = kinetic energy assumed);
> - a contrived two-population kernel.
>
> See [cross-track-synthesis-2026-12-01.md](cross-track-synthesis-2026-12-01.md), Secs. 3–4, the working paper [release_time_bounds](../paper/release_time_bounds.pdf), and the live all-pass / clock-offset precision spec, figure, and facility match in [all-pass-precision-requirements-2026-12-01.md](all-pass-precision-requirements-2026-12-01.md). The attoclock sign no longer distinguishes the two principal survivors; the two-line keV scan is the only discriminator. The text below (the excluded minimum-phase proposal) is otherwise unchanged.


**Date** 2026-11-30 (America/Chicago). **Status** experimental proposal for a *hypothesis*; nothing here is an observed effect. **Script** [`physics/make_release_delay_prediction.py`](physics/make_release_delay_prediction.py) (NumPy + matplotlib, about 1 s, ALL PASS). **Figure** [`figures/release_delay_prediction.png`](figures/release_delay_prediction.png). **Builds on** [chronon-release-time-link.md](chronon-release-time-link.md) (commit cdd9855).

Labels: **DERIVED** comes from the stated model by the script. **ASSUMED** is a modelling choice. **CITED** is quoted from a source fetched on 2026-11-30, with its location. **UNVERIFIED** is not established. The proposal makes no gravitational, spin-2 or quantum-gravity claim.

## Plain-language summary (for an email)

> We are exploring a hypothesis that a photoelectron is not released instantly but over a short, universal "release time" τ_c, between about 0.4 and 0.9 attoseconds. The motivation is a weak (1.3σ, not significant) angle effect in our re-analysis of the Grundmann et al. 2020 H₂ zeptosecond data. Existing attosecond experiments cannot see such a universal delay, because it cancels whenever two photoelectrons are compared at similar energies. Our model predicts one clean signature. In the same atom and the same X-ray pulse, a fast (keV) photoelectron should come out *earlier* than a slow (tens of eV) one by an extra 0.03–0.9 attoseconds. That offset grows with energy and levels off at τ_c above roughly 1–4 keV. Measuring it needs a slow/fast delay difference good to about 0.03–0.3 as at keV photon energies. The best demonstrated keV method, XFEL angular streaking at LCLS, is currently at the several-to-10-attosecond level, so this is a target for the next generation rather than something testable today. Even a null result at about 0.1 as would rule out the whole proposed window.

**Sign note.** Earlier phrasing said the fast electron "emerges later". In this model it is the reverse. The slow electron carries the full release delay, while the fast electron's delay is suppressed by $1/[1+(E\tau_c/\hbar)^2]$, so the **fast electron emerges earlier**, relative to conventional theory (DERIVED).

## 1. Hypothesis and motivation

**ASSUMED (hypothesis).** In the repo's "do-si-do" model (`docs/chatgpt/do-si-do-deep-dive.md`), a bound electron is a locked configuration. The probe opens a hysteretic gate, which "opens on crossing $q=Q_+$ upward, closes on crossing $q=Q_-$ downward, and retains its state in between" (l.11). Release is then gradual: $\dot L=-g(t)L/\tau_\theta$ (l.13–16), with release-time density $K_\theta(t)=e^{-t/\tau_\theta}/\tau_\theta$, whose "standard deviation is $\tau_\theta$" (l.21). Here τ_c is the isotropic mean release time τ₀, taken to be **universal**: the same for every atom, shell and energy. The hypothesis has no microscopic derivation. The repo itself notes that "driven bistability, delayed transitions, lifetime spread, and classical hysteresis are not individually distinguishing" (l.125).

**Motivation: H₂, explicitly not significant (CITED).**
- Grundmann et al., *Science* **370**, 339 (2020), arXiv:2010.08298, observe "zeptosecond delays in photoelectron emission corresponding to the travel time of the light along a molecular orbital" (one-sentence summary). The expected birth delay is "±247 zs for R = 0.74 Å" (p. 6).
- The repo reanalysis, `docs/hyperfield/STAGE52_grundmann_504_audit.md`:
  - l.50: slope "**441 ± 36 (stat) ± 32 (fit model) zs**";
  - l.52: residual over the paper's model "**+171 ± 130 zs (1.3σ)** with the matched fit";
  - l.54: "|d₁| < 425 zs with the matched fit, or **< 489 zs** as a conservative envelope".
- The angle effect is **not significant**. The H₂ data only give *ceilings*: fork A τ₀ ≲ 0.76–0.90 as (deep dive l.31), and "Both forks admit $d=0$" (l.94).
- The window 425 zs – 0.9 as used below is the range of these ceilings, not a measured value. The energy-dependent variant τ = ħ/E is already excluded by helium data (cdd9855, Sec. 4).

## 2. Prediction

**Transfer assumptions (ASSUMED, stated plainly).**
- A1: The H₂ release kernel applies to every photoelectron channel, with a single τ_c.
- A2: A channel of kinetic energy E (ω = E/ħ) acquires either the phase delay $\delta_P=\arctan(\omega\tau_c)/\omega$ (the deep-dive convention, l.27) or the group delay $\delta_G=\tau_c/[1+(\omega\tau_c)^2]$ (the convention streaking and RABBITT measure). Neither convention is derived for atoms, so both are reported.
- A3: The release term adds to the conventional (Wigner + Coulomb–laser) delay with no cross-terms.
- A4: Kinetic energy, not total or photon energy, sets ω.

**Observable.** $S(E_{\rm hi})=\delta(E_{\rm lo})-\delta(E_{\rm hi})$, the extra advance of the fast line over the slow line beyond conventional theory, with $E_{\rm lo}=10$ eV. Moving the slow line to 60 eV changes S by less than 1% (script check), so a slow line at 50–100 eV is fine.

**Table A (DERIVED, zs; phase / group):**

| τ_c | 100 eV | 300 eV | 735 eV | 1 keV | 1.5 keV | 3 keV | 5 keV |
|---|---|---|---|---|---|---|---|
| 425 zs | 0.6 / 1.7 | 5.2 / 15 | 28 / 78 | 48 / 125 | 87 / 206 | 185 / 336 | 258 / 388 |
| 489 zs | 0.9 / 2.7 | 7.9 / 23 | 41 / 112 | 68 / 174 | 121 / 271 | 237 / 407 | 317 / 456 |
| 0.76 as | 3.3 / 9.9 | 28 / 81 | 130 / 318 | 196 / 434 | 301 / 570 | 477 / 701 | 576 / 738 |
| 0.90 as | 5.5 / 16 | 46 / 130 | 194 / 452 | 282 / 586 | 410 / 727 | 608 / 849 | 712 / 881 |

**Shape (DERIVED).** At low energy, S grows as $\tau_c(E\tau_c/\hbar)^2$, i.e. ∝ E²τ_c³. It saturates at S → τ_c. The half-saturation energy is $E_{1/2}=\hbar/\tau_c$ (group), which is 1549, 1346, 866 and 731 eV for the four τ_c values, or $2.33\,\hbar/\tau_c$ (phase), which is 3.6, 3.1, 2.0 and 1.7 keV.

![prediction](figures/release_delay_prediction.png)

## 3. Why existing data cannot see it, and a design that can

**Cancellation (DERIVED).** For $E\ll\hbar/\tau_c$, both conventions give $\delta\approx\tau_c$, a constant. Every published delay compares two channels at similar, low energies, so the term cancels:
- He direct vs shake-up (Ossiander), He streaking s.e. about 1 as at ≤113 eV photons;
- Ne 2s vs 2p (Isinger, 65–100 eV photons);
- the two H₂ centres at 735 eV.

In cdd9855, the H₂-scale τ_c gave ≤ 9 zs in the helium observable.

**The helium "absolute" zero is theory-anchored (CITED).** Ossiander et al., *Nat. Phys.* **13**, 280 (2017): "Sub-attosecond agreement with quantum mechanical ab initio modelling allows us to determine the absolute zero of time … to a precision better than 1/25th of the atomic unit of time" (abstract). Their absolute τ_d comes "from the numerically simulated spectrograms" (p. 282). A universal offset common to all channels is therefore invisible there too.

**Design that avoids cancellation.**
- Use the same pulse and the same target (or a gas mixture, which is legitimate under A1 universality), and two photolines at widely different kinetic energies: a slow line at 50–100 eV and a fast line at 1–5 keV.
- Scan photon energy so the fast line sweeps through $E_{1/2}$, and fit the *shape* S(E), not a single offset.
- Conventional delays must be computed for both lines. Prefer rare-gas atoms, avoiding molecular shape resonances.
- Ossiander suggests helium "can now serve as a tracer system for the determination of the absolute zero of time by adding it into a gas mixture" (p. 284).

**Candidate methods (CITED, fetched this session).**
- **XFEL attosecond angular streaking, LCLS.** Driver et al., "Attosecond delays in X-ray molecular ionization", *Nature* **632**, 762 (2024), doi:10.1038/s41586-024-07771-9, arXiv:2402.12764. Their design is the same-pulse, two-line scheme proposed here:
  - "We measure the photoemission delay of low energy electrons from the oxygen K-shell of nitric oxide with respect to > 120 eV electrons emitted from the nitrogen K-shell of the same molecule ionzied by the same attosecond x-ray pulse."
  - The reference "can be calculated with confidence to be less than ∼ 5 as" (arXiv p. 4).
  - They report "delays, ranging up to 700 attoseconds in NO" (abstract), with "the absolute agreement is poor" for the simple analytical model (arXiv p. 8).
  - The SI estimates that the angular-gradient approximation adds an error "below ∼ 10 as at the 2.3 µm streaking wavelength" (supplementary, arXiv p. 28).
  - Streaking period $T_L=7.7$ fs; the spectrometer covers "energies up to a few hundred electron volts" (supplementary, arXiv p. 32).
- **Attosecond XFEL source.** Duris et al., *Nat. Photonics* **14**, 30–36 (2020), doi:10.1038/s41566-019-0549-5, arXiv:1906.10649: isolated soft-X-ray attosecond pulses with "a median duration of 284 as FWHM" at 905 eV and "476 as" at 570 eV (arXiv p. 5 and p. 7). They also note that "the shortest possible pulse duration increases to 1-2 fs for photon energies below 1 keV" for standard schemes (introduction).
- **XFEL attosecond pump–probe.** arXiv:2401.15250 (LCLS): "control of the pulse delay down to 270 as" (abstract).
- **Table-top HHG streaking or RABBITT.** Ossiander 2017: standard errors of 0.85–1.60 as (Table 1). Isinger et al., *Science* **358**, 893 (2017), arXiv:1709.01780: "high temporal (20 as) and spectral (200 meV)" resolution (p. 1). Above ≈10 eV, the Coulomb–laser term "can be accurately calculated" (p. 2). These photon energies (≤ about 113 eV here) are far below the keV fast lines required.

**Theory uncertainty.** For a keV fast line, conventional delays are expected to be small; Driver bounds a >120 eV reference at <5 as. A sub-as theory uncertainty at 1–5 keV has not been located (UNVERIFIED). For the slow line, Ossiander's helium agreement is sub-as at 45–90 eV kinetic energy. Core-level slow lines bring Auger and shake-up complications (Driver).

## 4. Feasibility

| Requirement or capability | Value | Source |
|---|---|---|
| Signal at E_hi = 1.5 keV (phase–group) | 87–206 zs (425 zs) to 410–727 zs (0.9 as) | Table A (DERIVED) |
| Required total 1σ for a 3σ detection at 1.5 keV | 29–69 zs (425 zs) to 137–242 zs (0.9 as) | script |
| Required 1σ for a 3σ detection at 5 keV | 86–129 zs (425 zs) to 237–294 zs (0.9 as) | script |
| Demonstrated keV same-pulse delay method | systematic "below ∼10 as"; reference theory "< ∼5 as"; fast line > 120 eV, detector up to a few hundred eV | Driver 2024 |
| Demonstrated best statistical precision (any energy) | 0.85–1.60 as s.e., photons ≤ 113 eV | Ossiander 2017 |
| Isolated pulse duration at 905 eV | 284 as median FWHM | Duris 2020 |

**Verdict: not feasible today.** XFEL angular streaking at about 10 as, against a requirement of about 0.03–0.3 as, has a **gap of roughly 30–350×**. Its spectrometer also does not yet reach multi-keV fast lines. Table-top streaking at about 1 as precision has a gap of 3–35×, but its photon energies are 10–50× too low to reach $E_{1/2}$. Closing the gap needs three things together: keV attosecond pulses, keV-capable momentum imaging, and sub-0.1 as statistical and theoretical control. All three are UNVERIFIED as near-term roadmap items.

## 5. Outcomes

**Null result (DERIVED, 2σ, E_hi = 5 keV, phase / group).** A total uncertainty σ on S excludes:

| σ | τ_c excluded above |
|---|---|
| 10 as | 21 / 22 as |
| 1 as | 2.2 / 2.0 as |
| 0.3 as | 0.79 / 0.63 as |
| 0.1 as | 0.36 / 0.25 as (whole window excluded) |
| 0.03 as | 0.19 / 0.13 as |

Helium already excludes a universal τ_c of about 6–250 as or more (cdd9855), so only σ ≲ 0.3 as adds new information.

**Positive signature (DERIVED).** A residual advance of the fast line, after conventional theory is subtracted, that:
1. grows as E² at low energy;
2. bends over at $E_{1/2}=\hbar/\tau_c$ (group) or $2.33\hbar/\tau_c$ (phase);
3. saturates at a constant equal to τ_c;
4. is identical in sign and size for different atoms and shells at the same kinetic energies (universality, A1).

Conventional Wigner and Coulomb–laser delays decrease toward zero at high kinetic energy, so they do not produce an E²-rising, saturating residual (expected behaviour; quantitative keV theory UNVERIFIED). A constant offset alone would be ambiguous with reference-delay systematics. The shape across 0.3–5 keV and the atom independence are what discriminate.

## 6. Limits and labels

- Every model ingredient (A1–A4, universality, the exponential kernel) is **ASSUMED**. The window is set by H₂ ceilings, not by a measurement.
- The H₂ angle effect is 1.3σ. The energy-dependent variant is excluded. Neither phase nor group transfer is derived from first principles.
- Sub-as keV theory uncertainties and facility roadmaps are **UNVERIFIED**. The Driver SI numbers are approximation-error estimates, not total error budgets.
- No gravitational interpretation is made. cdd9855 found that any chronon/gravity link is relabeling.
