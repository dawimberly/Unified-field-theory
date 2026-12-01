# Is the chronon time quantum the do-si-do release time?

**Date** 2026-11-30 (America/Chicago). **Script** [`physics/check_chronon_release_link.py`](physics/check_chronon_release_link.py) (NumPy only, under 1 s, ALL PASS). **Builds on** [chronon-graviton-polarization-proposal.md](chronon-graviton-polarization-proposal.md) (commit 50e5af9).

Labels: **DERIVED** follows from stated inputs by algebra or the script. **ASSUMED** is a modelling choice. **CITED** is quoted from a source fetched or read on 2026-11-30, with its location. **UNVERIFIED** is not established here. No spin-2, graviton pole, quantum-gravity, constraint-algebra, emergent-dimension or Einstein-limit result is claimed.

## Verdict

**The link does not survive as a gravitational result, and it does not fix τ_c.**

1. The H₂ data supply only *ceilings* on the release time, and both forks admit $d=0$. Nothing pins a value of τ_c.
2. The energy-dependent reading τ = ħ/E is **excluded** by helium attosecond data, at Δχ² ≈ 95–567 depending on convention.
3. A universal τ_c at the H₂ scale (425 zs – 0.9 as) is **allowed but untested**. It cancels or nearly cancels in every relative delay measured so far. Helium excludes only a universal τ_c of about 6–250 as or more.
4. At gravitational coupling, the "gravitational" side of a 0.7–1.5 keV scalar with a 1–3 Å range is invisible to every gravity test, by 14–25 orders of magnitude. Identifying it with a chronon is relabeling, not a connection.

## 1. Inputs (CITED, read from the repo this session after `git pull`; branch hyperfield-stages at 50e5af9)

- `docs/hyperfield/STAGE52_grundmann_504_audit.md`
  - l.41: "**pure Gaussian, |cos α| ≤ 0.25** | **441.0 ± 35.8** (χ² 12.7/13)"
  - l.50: "the slope is **441 ± 36 (stat) ± 32 (fit model) zs** … 1.79 × R/c (246.8 zs)"
  - l.52: "**+171 ± 130 zs (1.3σ)** with the matched fit"
  - l.54: "The 95 % bound is |d₁| < 425 zs with the matched fit, or **< 489 zs** as a conservative envelope"
  - l.23: E_e = 735 eV
- `docs/chatgpt/do-si-do-deep-dive.md`
  - l.21: release kernel $K_\theta(t)=e^{-t/\tau_\theta}/\tau_\theta$, "Its standard deviation is $\tau_\theta$"
  - l.23: "$E_e=735\,\mathrm{eV}$ gives $\hbar/E_e\simeq896\,\mathrm{zs}$"
  - l.25–28, measured-delay law: $\Delta t=\dfrac{\arctan(\omega_e\tau_+)-\arctan(\omega_e\tau_-)}{\omega_e}=\dfrac{d\cos\beta}{1+(\omega_e\tau_0)^2}+O(\omega_e^2d^3x^3)$
  - l.31, fork A: "$\tau_0\lesssim896\,\mathrm{zs}\sqrt{1/V_{\rm obs}-1}$, or about $0.76$–$0.90\,\mathrm{as}$ … a conditional ceiling"
  - l.33, fork B: "no release-induced visibility penalty"
  - l.88–90: both forks require "$\tau_0>|d|/2$" and $|d|<B[1+(\omega_e\tau_0)^2]$
  - l.94: "At $\tau_0=\hbar/E_e$, the leading matched ceiling doubles to $850\,\mathrm{zs}$ … not a global ceiling … Both forks admit $d=0$"
  - l.196: "It is circular as an empirical comparison"

External sources (CITED, fetched 2026-11-30):

| Tag | Source | Value used | Location |
|---|---|---|---|
| N | NIST CODATA 2022 allascii.txt | ħ = 6.582119569e-16 eV s; G = 6.67430e-11; m_e, m_p (kg and MeV); a₀ = 5.29177210544e-11 m; E_P = 1.220890e19 GeV; t_au = 2.4188843265864e-17 s; Hartree = 27.211386245981 eV | table rows |
| O | Ossiander et al., *Nat. Phys.* **13**, 280 (2017), TUM PDF | Table 1: Δτ = τ_SU − τ_d (as) exp/s.e./theory: 93.9 eV −12.6/0.99/−12.7; 97.2 −10.6/0.85/−11.0; 108.2 −5.0/1.01/−5.9; 113.0 −4.9/1.60/−5.8. "IP He = 24.6 eV"; shake-up "ΔE su n=2 = 40.8 eV (47.5 … for n = 3)". Abstract: "Sub-attosecond agreement with quantum mechanical ab initio modelling allows us to determine the absolute zero of time … better than 1/25th of the atomic unit of time." | p. 280; Table 1, p. 282; abstract |
| I | Isinger et al., *Science* **358**, 893 (2017), arXiv:1709.01780 | Ne 2s–2p delays over 65–100 eV, "excellent agreement with theoretical calculations"; "high temporal (20 as) and spectral (200 meV)" resolution | abstract; p. 1. Fig. 1 values not digitized (UNVERIFIED) |
| Gr | Grundmann et al., *Science* **370**, 339 (2020), arXiv:2010.08298 | "the expected birth time delay was ±247 zs for R = 0.74 Å" | p. 6, l.234 of text extraction |
| EW | Lee et al., arXiv:2002.11761 (Eöt-Wash) | "limiting with 95% confidence any gravitational-strength Yukawa interactions to ranges < 38.6 µm" | abstract |
| Ad | Adelberger, Heckel & Nelson, hep-ph/0307284 | Yukawa convention $V(r)=-G\frac{m_1m_2}{r}(1+\alpha e^{-r/\lambda})$ | Eq. (2) |
| Ha | Haddock et al., arXiv:1712.02984 (pulsed neutrons) | "α(0.1 nm) = (0.0 ± 16.5) × 10²² … with 95% confidence" | Sec. V, p. 7 |
| HL | Hardy & Lasenby, arXiv:1611.05852 | $\alpha_{\phi\bar ee}\lesssim8\times10^{-31}$ (HB, m ≪ keV, Eq. 3.5); $\alpha_{\phi\bar NN}\lesssim1\times10^{-25}$ (RG resonant, Eq. 3.9) | Sec. 3.4.1 |
| Pa | Parthey et al., arXiv:1107.3101 | H 1S–2S "fractional frequency uncertainty of 4.2 × 10⁻¹⁵" | abstract |
| GW | 50e5af9 doc, re-quoted: GWTC-3 arXiv:2112.06861 abstract "$m_g\le2.42\times10^{-23}$ eV/c²"; GW170817 arXiv:1710.05834 "between −3 × 10⁻¹⁵ and +7 × 10⁻¹⁶" | | abstracts |

## 2. Readings and scales

The readings are **ASSUMED**; the numbers are **DERIVED** (script §1).

| Reading | τ_c | f_c = 1/(2πτ_c) | mc² = ħ/τ_c | Compton range cτ_c |
|---|---|---|---|---|
| (i) τ_c = τ₀, fork A ceiling, lower end | 0.76 as | 2.09×10¹⁷ Hz | 866 eV | 2.28 Å |
| (i) τ_c = τ₀, fork A ceiling, upper end | 0.90 as | 1.77×10¹⁷ Hz | 731 eV | 2.70 Å |
| (ii) τ_c = d₁ bound, matched | 425 zs | 3.74×10¹⁷ Hz | 1549 eV | 1.27 Å |
| (ii) τ_c = d₁ bound, conservative | 489 zs | 3.26×10¹⁷ Hz | 1346 eV | 1.47 Å |
| (iii) τ = ħ/E at E_e = 735 eV | 896 zs | 1.78×10¹⁷ Hz | 735 eV | 2.69 Å |

For reference, ħ/(1 as) = 658 eV and ħ/(425 zs) = 1.55 keV.

**Structural problems (DERIVED).**
- **(i) and (ii) are upper bounds, not values.** Fork A gives τ₀ ≲ 0.76–0.90 as. Positivity gives only τ₀ > |d|/2, and $d=0$ is allowed (deep dive l.88, l.94). Reading (ii) sets a time quantum equal to a 95% limit on a *differential* delay, which has no physical motivation. Nothing in the H₂ analysis selects a τ_c value.
- **(iii) is circular.** Setting τ₀ = ħ/E_e gives $F=[1+(\omega_e\tau_0)^2]^{-1}=1/2$ exactly, which *is* the V_obs = 0.50 benchmark that produced the 0.90 as ceiling (script check). Also, τ = ħ/E is not a quantum of time: it varies event by event with the electron's energy, so it defines no single scalar mass.

**Coincidence flags (DERIVED).**
- The fork A upper value 0.90 as gives mc² = 731 eV ≈ E_e = 735 eV. This is because the ceiling equals ħ/E_e × √(1/V−1), and V = 0.50 sets the square root to 1. It is by construction.
- The Compton ranges, 1.3–2.7 Å, sit at the H₂ bond-length scale (R = 0.74 Å, R/c = 246.8 zs). That too is by construction: any delay measured against R/c maps back to a length of order R.
- Neither is evidence.

## 3. Constraints (DERIVED from CITED inputs; script §2)

| Check | Value for the readings | Bound | Status |
|---|---|---|---|
| Radiable as a GW mode? | f_c = 1.8–3.7×10¹⁷ Hz | detector bands ≲ kHz (50e5af9) | **No.** Far too heavy; no extra polarization in any band |
| If τ_c gives the graviton its mass | m ≥ 731 eV | m_g ≤ 2.42×10⁻²³ eV (GW) | **Excluded** by a factor of 3.0×10²⁵ |
| Speed of gravity | a massive tensor would be subluminal at every GW frequency | \|Δv/v\| ≲ 10⁻¹⁵ (GW) | **Excluded** with the graviton-mass reading |
| Yukawa, gravitational strength (α = 1), λ = 1.3–2.7 Å | α = 1 | neutrons \|α\| < 1.65×10²³ at 0.1 nm (Ha); Eöt-Wash reaches only 38.6 µm, 1.4×10⁵ × longer (EW) | **Trivially safe** (margin about 10²³) |
| Stellar cooling, scalar–electron coupling $g=m_e/M_P$ | α_φee = 1.4×10⁻⁴⁶ | 8×10⁻³¹ (HL Eq. 3.5; at m ~ keV the bound is of similar order per HL Fig. 5, figure reading UNVERIFIED) | **Trivially safe** (about 6×10¹⁵) |
| Stellar cooling, nucleon coupling $g=m_p/M_P$ | α_φNN = 4.7×10⁻⁴⁰ | 1×10⁻²⁵ (HL Eq. 3.9) | **Trivially safe** (about 2×10¹⁴) |
| Atomic spectroscopy | e–p gravitational energy at a₀ = 1.2×10⁻³⁸ eV (α = 1 at most doubles it) | 1S–2S resolution ≈ 4×10⁻¹⁴ eV (Pa) | **Trivially safe** (about 4×10²⁴) |
| MeV-scale beam-dump, supernova or BBN bounds | masses here are keV, not MeV | n/a | Not applicable (Caldirola's 105 MeV chronon is treated in 50e5af9) |

The coupling normalization uses the non-reduced Planck mass (ASSUMED). The reduced mass shifts these margins by about 8π, which is immaterial.

**Meaning.** At gravitational strength, a keV scalar with an Å range is unconstrained *because it is unobservable*. Any visible effect would need a non-gravitational coupling, which is no longer the chronon–graviton idea.

## 4. The attosecond test (DERIVED, script §3)

**ASSUMED transfer of the H₂ mapping.** Each photoelectron channel of kinetic energy E acquires the release-induced delay of the deep-dive kernel. Two conventions are used:
- phase delay $\delta_P=\arctan(E\tau/\hbar)/(E/\hbar)$, the convention of deep dive l.27;
- group delay $\delta_G=\tau/[1+(E\tau/\hbar)^2]$, which is what streaking and RABBITT measure.

Neither is derived for helium. Both are shown.

**Data (O).** For direct ionization, E_d = E_γ − 24.6 eV. For shake-up, E_SU = E_d − 40.8 eV (n = 2, ASSUMED dominant; n = 3 at 47.5 eV is shown as a check). Experiment minus theory is +0.1, +0.4, +0.9, +0.9 as, with χ² = 1.34 for 4 points and no extra term. The theory uncertainty is not quoted and is treated as zero (ASSUMED). That makes the exclusions below somewhat optimistic.

**(iii) τ = ħ/E is excluded.** The predicted extra Δτ (as) at the four photon energies:

| Convention | Extra Δτ at 93.9 / 97.2 / 108.2 / 113.0 eV | χ² (4 points) |
|---|---|---|
| phase, n = 2 | 10.7, 9.1, 5.9, 5.0 | 251 |
| group, n = 2 | 6.8, 5.8, 3.8, 3.2 | 96 |
| phase, n = 3 | 16.3, 13.5, 8.1, 6.8 | 568 |
| group, n = 3 | 10.4, 8.6, 5.2, 4.3 | 222 |

Against χ² = 1.34 without the extra term, this is an **honest negative**. Isinger's Ne 2s–2p "excellent agreement" (I) points the same way qualitatively, but its values were not digitized.

**Universal τ_c.**
- Δχ² > 3.84 excludes τ_c ≈ **9.3 as and above** in the phase convention. That reaches the 1 fs scan edge and beyond, because δ_P saturates at (π/2)ħ/E.
- It excludes τ_c ≈ **6.3–251 as** in the group convention.
- Readings (i) and (ii) predict at most **3.1 zs** (phase) or **9.2 zs** (group) in the helium observable, against a standard error of about 1 as, with Δχ² ≤ 1.02. They are **allowed but untested**.
- A universal *additive* delay cancels in every relative measurement: He direct vs shake-up, Ne 2s–2p, the two H₂ centres. It also cancels in "absolute" timings that are referenced to computed He delays, since Ossiander's absolute zero comes from theory.

**The one prediction testable soon (ASSUMED mapping, DERIVED numbers).** A universal τ_c in the H₂ window should add a delay that depends on kinetic energy, between a slow (about 10 eV) and a fast (about keV) photoelectron from the same atom and pulse:

| τ_c | Extra delay, E_hi = 735 eV (phase / group) | Extra delay, E_hi = 1500 eV (phase / group) |
|---|---|---|
| 425 zs | 28 / 78 zs | 87 / 206 zs |
| 489 zs | 41 / 112 zs | 121 / 271 zs |
| 0.76 as | 130 / 318 zs | 301 / 570 zs |
| 0.90 as | 194 / 452 zs | 410 / 727 zs |

The predicted signal is 0.03–0.7 as, against the about 1 as standard errors in (O) and the sub-as absolute-zero claim (t_au/25 = 0.97 as). Testing it needs keV attosecond pulses, for example X-ray free-electron-laser streaking (feasibility UNVERIFIED). It also needs a theory baseline for the standard Wigner and Coulomb–laser delays good to about 0.1 as at 10 eV. A null at that level would close the H₂-scale window. It is a release-kernel prediction, not a gravitational one.

## 5. Honest assessment

- **Consistent?** Only in the trivial sense. Readings (i) and (ii) are ceilings that nothing contradicts, because current delay data cannot reach the zs level that matters.
- **Excluded?** The energy-dependent reading is. A universal τ_c from about 6–9 as up to the hundreds of as (or, in the phase convention, without upper limit) is excluded, given the ASSUMED transfer of the kernel to helium.
- **Circular?** Reading (iii) is, as the earlier audit (deep dive l.196) already said. Fork A's 0.90 as ceiling is numerically ħ/E_e because of V = 0.50.
- **Gravitational connection?** None beyond relabeling. The chronon of 50e5af9 needed a massless or very light scalar to show up in GW polarizations. A τ_c at the zs–as scale makes it a keV scalar with an Å range, invisible to GW, fifth-force, stellar and atomic tests at gravitational strength. The release time remains an atomic-physics parameter.

## Open

- Digitize the Isinger Ne 2s–2p points with the theory curve and repeat the fit. UNVERIFIED.
- A derivation, rather than an assumption, of how a release kernel enters streaking or RABBITT group delays.
- The theory uncertainty for the Ossiander Table 1 calculations.
- Grundmann event-level data, still needed to measure τ₀ rather than bound it (deep dive l.117).
