# Barrier-switch release: derivation chain and test of its three trends against published attosecond delays (PHY-77, 2026-12-05)

- **Question (Dan):** can the attosecond-timing idea be written as a clean logical chain, and do existing measurements already support or kill its three predicted trends, before we ask any facility for beamtime?
- **Builds on:** [phase-switch-tau-c](phase-switch-tau-c-2026-12-04.md) (PHY-71, commit 2600518), [published-data-tests](published-data-tests-2026-11-30.md) (attoclock ceiling, T5), [chronon-release-time-link](chronon-release-time-link.md) (cdd9855).
- **Script:** [physics/delay_trends_vs_data.py](physics/delay_trends_vs_data.py) (NumPy + stdlib, <1 s). **Output:** [physics/delay_trends_vs_data_results.txt](physics/delay_trends_vs_data_results.txt). **Data:** [physics/data/attosecond_delays_2026-12-05.csv](physics/data/attosecond_delays_2026-12-05.csv) (23 rows, each with source, figure/table locator and access route).
- **Labels:** ASSUMED (premise / mapping choice), DERIVED (follows by computation or logic here), CITED (read from a source fetched 2026-12-05, §7), FITTED (least-squares amplitude, used **only** to set an upper bound, never to hit the window), REPO(commit) (carried from an earlier committed result), UNVERIFIED. No tuning.

## 0. Verdict (plain)

| Trend | Barrier-switch prediction | What the data say | Verdict |
|---|---|---|---|
| 1. Delay falls with excess energy | Extra delay ∝ (E − E_th)^−½ near threshold, ∝ 1/E for a strong drive; size ≲ 0.9 as | Delays do fall with energy, but standard theory already makes them fall **much faster** (≈ E^−1.8 to E^−2) and **reproduces the data**. The cleanest residual test (He direct vs shake-up, 0.85–1.6 as errors) shows residuals +0.1, +0.4, +0.9, +0.9 as. That is consistent with zero (χ² = 1.34 / 4 dof) and also consistent with a switch delay up to 1.7–3.6 as, and its trend runs the wrong way (larger at high energy). | **NOT DISTINGUISHABLE FROM STANDARD THEORY** (window not tested; data 3.5–7× too coarse) |
| 2. Delay rises with ramp / pulse rise time | Delay grows with drive rise time (5.7× over the PHY-71 scan) | No published measurement found that varies the XUV pulse duration at fixed photon energy with sub-as precision. Standard theory expects no intrinsic dependence for non-resonant emission: only a chirp artefact, which the He experiment measured and removed (0.1–1.0 as). | **NO DATA** |
| 3. Onset threshold with angle | No release beyond a threshold angle; delay diverging just inside it | He angle-resolved RABBITT shows delay anisotropy up to 60 as above ~50°, matched by ab initio theory to 10–15 as. Sidebands are present over the whole measured range 0–65°, and theory puts a delay step near the 90° yield node. | **NOT DISTINGUISHABLE FROM STANDARD THEORY** (a threshold inside 0–65° is disfavoured under the ASSUMED cos²θ mapping) |

**Bottom line.** Nothing in the published data contradicts the barrier-switch idea, and nothing supports it either. The standard theory of photoemission delays (Wigner/EWS delay + Coulomb–laser coupling + correlation) already explains the energy and angle dependence that has been measured, to about 1 as in the best case (helium). The predicted extra delay (≤ 0.9 as) is smaller than the best error bars. One striking coincidence must be stated plainly: the ordinary Coulomb Wigner delay itself is 0.9 as at 73 eV and 0.35 as at 133 eV kinetic energy (DERIVED). So any delay in the 0.35–0.9 as range at those energies has an ordinary explanation by default. The only trend standard theory does **not** already produce is trend 2 (dependence on pulse duration). That makes it the distinguishing experiment.

## 1. Derivation chain

Each step is numbered, labelled, and followed by its gap.

1. **P1 (ASSUMED, key premise).** A bound electron going from "locked" to "released" is a switch between two states of a local medium, separated by a barrier (the PHY-71 damped GP/TDGL model). *Gap:* nothing in the repo derives P1 from a deeper principle. PHY-76 found that no single simple medium supports both knots and photons, so the medium that would host the switch is itself open.
2. **P2 (ASSUMED).** The probe photon acts as the drive: deposited/excess energy sets the drive strength (ε_d or δ = drive − threshold), the XUV envelope sets the ramp, and the angle between field and "lock" sets the projection (cos²θ). *Gap:* this mapping is chosen, not derived. In particular, mapping "drive" to the photoelectron kinetic energy E_kin, with E_th = 0 at the ionization threshold, is a modelling choice.
3. **D1 (DERIVED, PHY-71 §3).** A switch obeying damped relaxation cannot be instantaneous: τ = F · ħ/μ, with F set by γ, the drive, R/ξ, the ramp and the noise. For a strong drive, τ_unlock(½) → (ln 2 / 2γ) · ħ/(ε_d μ), i.e. ∝ 1/E_dep. In the first-order (barrier) variant, τ ∝ (d − d_th)^−½ near threshold (fitted exponent −0.455 at small δ, REPO 2600518).
4. **D2 (DERIVED from D1 + P2).** So, *if* P1–P2 hold:
   - (T1) the extra delay falls with excess energy, as (E − E_th)^−½ just above threshold and towards 1/E for a strong drive;
   - (T2) the extra delay grows with ramp time (0.67 → 1.70 → 3.81 ħ/μ for ramps 0, 2, 8 ħ/μ);
   - (T3) there is no release past a threshold angle, and the delay diverges as (cos²θ − cos²θ_th)^−½ just inside it.
5. **F1 (FITTED, PHY-71).** The magnitude is not predicted. μ/F = 0.73–1.88 keV is what puts τ in 0.35–0.9 as. *Gap:* the window is a choice, so any magnitude test is a test of a FITTED scale. Only the **shapes** (exponents, signs, the existence of a ramp dependence and of an angle threshold) are parameter-free.
6. **C1 (DERIVED, logic).** Falsifiable form: **if release is a barrier switch (P1) driven as in P2, then T1–T3 must appear as additive delays on top of the standard EWS + CLC + correlation delays, with the exponents and signs of D2.** The trends falsify the switch if they are absent at a precision better than the predicted size. Seeing them supports the switch only if standard theory does not already produce them.
7. **C2 (DERIVED, logic).** Cancellation: a universal (channel-independent) delay cancels in every *relative* measurement (2s vs 2p, direct vs shake-up, angle vs 0°) (REPO cdd9855). T1 survives a relative measurement only through the **difference** of switch delays at the two channels' different kinetic energies. T2 survives only if the ramp is varied. T3 survives in angle-relative data.

**What would falsify each trend (stated before looking at the data):**
- **T1:** a residual (exp − full theory) that is flat or rises with kinetic energy, measured with σ ≲ 0.2 as on the inferred switch delay. Or residuals consistent with zero at that precision.
- **T2:** an absence of delay change between, for example, a ~200 as and a ~1000 as XUV pulse at fixed central energy, at σ ≲ 0.2 as after chirp correction.
- **T3:** photoemission yield and smooth, theory-matched delays continuing past the would-be threshold angle.

## 2. The confound: standard theory already predicts energy and angle dependence

**Energy (DERIVED + CITED).** The measured atomic delay is τ_A = τ_W + τ_cc (CITED Isinger et al.; Ivanov et al. Eq. (3)). Here τ_W = ħ dη_l/dE is the Wigner/EWS delay (CITED Klünder et al.). For a pure Coulomb field the textbook phase σ_l = arg Γ(l+1+iη), with η = −Z/k for attraction, gives τ_W = (Z/k³) Re ψ(l+1+i|η|) (DERIVED in the script). It grows without bound at threshold and falls steeply with energy:

| E_kin (eV) | He τ_W, RPAE (CITED Ivanov Table 1) | Coulomb l = 1, Z = 1 (DERIVED) |
|---|---|---|
| 3.3 | 231 as | 187 as |
| 6.4 | 60 as | 55 as |
| 9.5 | 30 as | 27 as |
| 12.6 | 16 as | 16.5 as |

- Log-log slope over 3.3–12.6 eV: RPAE −1.97, Coulomb −1.82 (DERIVED). The barrier switch gives −0.5 (near threshold) or −1 (strong drive).
- So trend 1's *sign* is not distinguishing at all. Only its *shape* could be, and the switch delay is a small, slowly varying addition on top of a large, fast-falling standard term.
- The CLC term τ_cc is of opposite sign and similar size near threshold (−324 as at 3.3 eV, CITED Ivanov Table 1).
- **Magnitude coincidence (DERIVED):** the plain Coulomb τ_W is 0.95 as at 70 eV, 0.55 as at 100 eV, and crosses 0.9 as at 73 eV and 0.35 as at 133 eV. So "a sub-attosecond delay at ~100 eV" is what standard theory already gives.

**Angle (CITED).** For He 1s → Ep there is a single XUV channel, so τ_W is angle-independent. The angular dependence of the RABBITT delay comes from τ_cc: in the IR step, the s and d final states interfere. That makes the delay drop from 0 as at 60° to −550 as near 90° in theory (Ivanov et al. p. 13), and gives up to 60 as anisotropy in the experiment (Heuser et al., abstract). Near a Cooper minimum the competing XUV channel adds its own angular dependence (Ivanov et al. Sec. 1, citing Palatchi 2014 and Dahlström & Lindroth 2014). **A sharp delay feature near an angular yield node is therefore standard physics.** It is the very look-alike of trend 3.

**Correlation (CITED).** In He shake-up, part of the delay (τ_e−e) is *not* in the single-electron EWS + CLC picture, and it falls with photon energy: 5.8, 5.2, 4.8, 3.1 as at 93.9–113 eV. Full ab initio theory gives 7.3, 6.9, 5.8, 5.4 as (Ossiander thesis Table 5.6; per-point errors not captured, UNVERIFIED). The paper traces it to a dc Stark shift of the polarized ion in the streaking field. This is an example of an "extra delay that falls with energy" that turned out to be ordinary many-body QM, which is exactly the trap a trend-1 claim must avoid.

## 3. Data check, trend by trend

### Trend 1: energy. Best dataset: He direct vs shake-up, Ossiander et al. 2017

- **Why this dataset.** It is the only one found with (i) sub-as errors, (ii) a full ab initio prediction run through the *same* retrieval, and (iii) two channels with very different kinetic energies at the same photon energy. A switch delay with p > 0 does not cancel there (C2).
- **Inputs:**
  - Δτ = τ_SU − τ_d, experiment vs simulation, from thesis Table 5.4; standard errors from thesis Table 5.2 (CITED).
  - He IP 24.5874 eV (CITED Heuser et al.).
  - He⁺ 1s → n=2 = 40.817 eV, from CODATA R∞hc with Z = 2 and no reduced-mass correction (DERIVED).
  - The shake-up ensemble is treated as n=2 (ASSUMED; the thesis/SI state that the retrieval is dominated by the n=2 peak).

| hν (eV) | E_direct | E_SU | Δτ exp (as) | Δτ theory | residual | σ | res/σ |
|---|---|---|---|---|---|---|---|
| 93.9 | 69.3 | 28.5 | −12.6 | −12.7 | +0.1 | 0.99 | +0.10 |
| 97.2 | 72.6 | 31.8 | −10.6 | −11.0 | +0.4 | 0.85 | +0.47 |
| 108.2 | 83.6 | 42.8 | −5.0 | −5.9 | +0.9 | 1.01 | +0.89 |
| 113.0 | 88.4 | 47.6 | −4.9 | −5.8 | +0.9 | 1.60 | +0.56 |

- **Null (no extra delay), DERIVED:** χ² = 1.34 for 4 dof; weighted mean residual +0.50 ± 0.51 as (statistical only). Fully consistent with standard theory. The thesis states that systematic errors in experiment and modelling are each below 1 as (CITED). Including them would loosen every bound below.
- **Shape, DERIVED:** the residual slope is +0.046 as/eV. Trend 1 predicts a **negative** slope: the switch-delay difference between the slower shake-up electron and the direct electron should be largest at low hν. The data lean the other way, at well under 2σ. This is a weak tension, not a contradiction.
- **Bound on a switch delay, FITTED amplitude → bound.** Model: residual = τ_sw(50 eV) · [(E_SU/50)^−p − (E_d/50)^−p]. The 50 eV reference is ASSUMED and sits inside the data range.
  - p = ½ (near-threshold form): τ_sw(50 eV) = +1.08 ± 1.29 as, χ² = 0.64 / 3 dof, 95 % upper bound 3.61 as.
  - p = 1 (strong-drive form): τ_sw(50 eV) = +0.49 ± 0.62 as, χ² = 0.72 / 3 dof, 95 % upper bound 1.71 as.
  - p = 0 (universal τ_c): cancels identically, so no constraint (C2).
  - **The 0.35–0.9 as window is not excluded.** Excluding 0.35 as at 2σ would need the switch-amplitude error to be about 0.18 as, i.e. 3.5× (p = 1) to 7.2× (p = ½) better than these data.
- **Other datasets (CITED; resolution too coarse):**
  - Ar 3s − 3p (Klünder et al.): −40 ± 10, −110 ± 10, −80 ± 30 as at about 34, 37 and 40 eV. The lowest-energy point lies outside the authors' estimate, which they attribute to the core and the Wigner delays near the 3s minimum. Errors are 11–33× the window top.
  - Ne shake-up − 2p (Isinger et al.): −70 ± 25 as.
  - Ne 2s − 2p over 65–100 eV: "agree very well" with MBPT, with other calculations "within a few as". Plotted values were not digitized (UNVERIFIED).
  - These test standard theory at the 5–30 as level, not a sub-as switch.
- **Verdict T1: NOT DISTINGUISHABLE FROM STANDARD THEORY.** No residual beyond standard theory is detected. The data allow, but do not require, a switch delay of the window's size, and the residual's energy trend is (weakly) opposite to trend 1.

### Trend 2: ramp / pulse duration

- **Searched:** arXiv queries on photoemission delay vs pulse duration and vs chirp (§7). **No experiment found** that measures an atomic photoemission delay at two or more XUV pulse durations at the same central energy with sub-as precision.
- **Closest available (CITED, Ossiander SI §4):**
  - XUV pulses were kept "nearly Fourier-limited" (about 200 as in the simulation, SI §6).
  - The chirp-induced *apparent* delay, a pure measurement artefact from chirp × cross-section slope, was computed and subtracted: −0.4, −0.4, −0.1, −1.0 as at the four energies.
  - Ab initio TDSE with a Fourier-limited pulse gives an intrinsic direct-channel delay dispersion "less than 0.15 as/eV".
  - So standard theory, as applied by the experimenters, has no intrinsic pulse-duration term beyond chirp and bandwidth averaging. A delay that tracks the pulse rise time after chirp correction would be a genuine residual.
- **Mapping gap (UNVERIFIED):** in PHY-71 units the ramp is in ħ/μ (≈ sub-as for the FITTED μ), while real XUV rise times are ~100 as. That puts experiments deep in the slow-ramp regime. The model's slow-ramp delay is then dominated by the time for the drive to reach threshold, which needs a definition of time zero (pulse centroid vs ramp start) before it can be compared with data. That definition is not yet made.
- **Verdict T2: NO DATA.**

### Trend 3: angle threshold

- **CITED (Heuser et al., He RABBITT + COLTRIMS):**
  - Delays relative to 0° deviate significantly from zero above ~50° for SB18–SB24, up to 60 as.
  - Ab initio TDSE is "in quantitative agreement", with discrepancy "not larger than 10–15 as".
  - The measurable range ends near 65° because the sideband signal falls (as cos⁴θ in the soft-photon limit, Ivanov et al. p. 13). Theory puts a delay step near 90°.
- **Comparison (DERIVED / ASSUMED):** under the ASSUMED mapping ε_d = ε cos²θ (emission angle measured from the polarization axis), the switch predicts zero yield beyond θ_th and a delay divergence just inside it.
  - Signal and theory-matched delays are present across 0–65°. A threshold inside that range is disfavoured.
  - A threshold between 65° and 90° would sit where the standard yield already vanishes and the standard delay already has a large step, so it cannot be separated with these data.
  - The precision (10–15 as agreement) is 11–17× coarser than the window anyway.
  - The H₂ odd-in-angle bound |d| < 350 zs (REPO T5, ee733ec) remains the best angular constraint and is consistent with no extra angular term.
- **Verdict T3: NOT DISTINGUISHABLE FROM STANDARD THEORY.**

## 4. Which trend distinguishes, and what a clean experiment needs (the facility / collaborator ask)

**Most distinguishing: trend 2 (pulse-duration dependence).**
- Trends 1 and 3 are swamped by large, well-modelled standard dependences: the energy dependence goes as E^−1.8 to E^−2 at tens to hundreds of as near threshold, and τ_cc has s/d interference near the angular node.
- In the non-resonant, weak-probe regime, standard theory gives **no** intrinsic dependence on XUV pulse duration once chirp is corrected. A barrier switch says there must be one.

**Minimal clean experiment (DERIVED requirements; numbers from §3):**
1. **Target:** helium, direct vs shake-up (or direct vs a reference with theory at the ~1 as level). He is the only system where ab initio theory and experiment agree to under 1 as (CITED).
2. **Variable:** XUV pulse duration at fixed central photon energy (for example ~100 eV), with at least two settings a factor of ≥ 3 apart (for example ~200 as vs ≥ 600 as, by spectral filtering). Chirp is measured on each setting and corrected as in Ossiander SI §4.
3. **Precision:** σ ≲ 0.2 as on the per-setting delay *difference*, after chirp correction. Today's per-point errors are 0.85–1.6 as from 26–46 spectrograms each (CITED thesis Table 5.2), so about 25–60× more spectrograms, or better stability.
4. **Same-run energy scan:** at least 4 photon energies between 90 and 130 eV, to test the T1 shape (sign of the residual slope) at the same precision. Excluding the window for p = ½ needs about 7× smaller errors than in 2017.
5. **Theory partner:** an ab initio TDSE group running the identical retrieval on simulated spectrograms with the *actual* pulses, as in Ossiander 2017, so the residual is exp − theory, pulse by pulse.
6. **Absolute variant:** the attoclock route (REPO published-data-tests: about 0.02° needed, 44× today) is the only absolute channel where a universal τ_c does not cancel.

**Natural first contact:** the group that produced the 2017 helium benchmark (MPQ / TUM attosecond streaking, with the TU Wien ab initio theory team), or the Lund RABBITT group (Isinger et al.) for a pulse-train version. **No message drafted or sent** (paper not yet bulletproof, per Dan).

## 5. Limitations

- Kinetic-energy mapping (P2), E_th = 0, the n=2 treatment of the shake-up ensemble and the 50 eV reference are ASSUMED. Other mappings rescale the bounds but do not change the verdicts.
- Ossiander thesis tables 5.2, 5.4 and 5.6 were read from the search-index text of the open TUM mediaTUM PDF, because direct download returned HTTP 429 twice this session. The corrected Δτ values and chirp corrections were cross-checked in the directly fetched Nat. Phys. SI Table 1 and agree.
- Per-point theory uncertainties are not published, so bounds use statistical errors only.
- Isinger Ne 2s–2p and Heuser angle data were not digitized; only text-stated numbers are used. Cirelli 2018 (Ar near a Fano resonance) and solid-state streaking (W, Ossiander 2018) were not analysed. In those cases resonances and transport dominate and a universal term cancels against theory-referenced He.
- Single test statistic per trend; no look-elsewhere correction needed, because nothing is claimed as a detection.

## 6. Status

- **SUPPORTED:** none.
- **CONTRADICTED:** none. T1 shows weak, sub-2σ opposite-trend tension; T3 disfavours a threshold inside 0–65° under the ASSUMED mapping.
- **NOT DISTINGUISHABLE FROM STANDARD THEORY:** T1, T3.
- **NO DATA:** T2.
- Window 0.35–0.9 as: **still allowed and untested** by photoemission-delay data.

## 7. Sources fetched this session (CITED, 2026-12-05)

| Key | Source | Used for | Route |
|---|---|---|---|
| Os | Ossiander et al., *Nat. Phys.* **13**, 280 (2017), doi:10.1038/nphys3941: abstract (nature.com) and Supplementary Information PDF | SI §4 Table 1 (corrected/uncorrected Δτ, chirp delays); SI §6 (200 as XUV, 3 fs IR); "less than 0.15 as/eV" | nature.com page; static-content.springer.com SI PDF |
| OsT | M. Ossiander, *Absolute Photoemission Timing*, PhD thesis, TU München (mediaTUM 1430558) | Tables 5.2 (scans, std err), 5.3 (chirp), 5.4 (exp vs simulation, deviations), 5.6 (τ_e−e); "systematic errors ... below 1 as" | search-index text of the open PDF (download HTTP 429) |
| Iv | Ivanov, Dahlström, Lindroth, Kheifets, arXiv:1605.04539 | Table 1 (τ_a, τ_W RPAE, τ_cc, SB18–24); angular step to −550 as near 90°; cos⁴θ; 0–65° range | arxiv.org PDF |
| He | Heuser et al., arXiv:1503.08966 (journal ref per arXiv: Phys. Rev. A 94, 063409 (2016)) | anisotropy up to 60 as, >50°, theory agreement 10–15 as; He IP 24.5874 eV | arxiv.org PDF + arXiv API metadata |
| Is | Isinger et al., arXiv:1709.01780, doi:10.1126/science.aao7043 | τ_A = τ_W + τ_cc; Ne 2s–2p agreement; shake-up − 2p = −70 ± 25 as; 20 as / 200 meV | arxiv.org PDF + arXiv API metadata |
| Kl | Klünder et al., arXiv:1012.3863, doi:10.1103/PhysRevLett.106.143002 | Ar 3s−3p −40 ± 10, −110 ± 10, −80 ± 30 as; τ_W = ħ ∂η/∂ε | arxiv.org PDF + arXiv API metadata |
| CO | CODATA 2022 (physics.nist.gov): R∞hc = 13.605693122990 eV; atomic unit of time = 2.4188843265864 × 10⁻¹⁷ s | He⁺ n=2 energy; Coulomb delay units | NIST CUU pages |

arXiv searches run (API): "RABBITT angle delay", "photoemission delay pulse duration", "time delay chirp RABBITT", "Cooper minimum delay argon", "absolute timing". No sources were used from memory; Sci-Hub links that appeared in web search results were not opened or used.
