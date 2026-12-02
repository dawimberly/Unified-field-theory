# Weak points 1 and 2: lost flux (TRK / Kramers–Kronig) and circular reference data (2026-12-01)

**Scope.** These are weak points 1 and 2 of the ranked list in [`renormalized-contact-test-2026-12-01.md`](renormalized-contact-test-2026-12-01.md), tested against paper v5.6 (`docs/paper/release_time_bounds.tex`, source `591d69f`, stamp `c23273c`). The paper is **not** edited. The proposed text is in the combined draft [`v5.7-proposed-paper-edits-2026-12-01.md`](v5.7-proposed-paper-edits-2026-12-01.md), edits W1–W10.

**Script.** [`physics/flux_circularity_test.py`](physics/flux_circularity_test.py) uses numpy only and runs in about 2 s. Result: **ALL PASS, 19 checks** (12 original plus F9 and F10, added after the Claude review). It reads [`physics/data/ffast_Si_Ar.csv`](physics/data/ffast_Si_Ar.csv), the Si and Ar rows extracted from the NIST FFAST database file `https://physics.nist.gov/PhysRefData/FFast/FFAST_data.sqlite`. That file was downloaded 2026-12-01; size 2,961,408 bytes, sha256 `b3daf92362eb7465ce369615849340705fb0860cf76bf034c1a0c390fcee2957`.

**Labels.**
- DERIVED: computed here.
- ASSUMED: our choice.
- CITED: quoted from a source fetched this session.
- UNVERIFIED: could not be checked.

The only typed-in values are CODATA constants. Nothing is fitted or tuned.

## Verdicts

| Weak point | Verdict |
|---|---|
| **1. Lost flux** | **Needs a stated assumption. It does not weaken the bounds. It adds an independent, refraction-based confirmation for the motivating range only.** Multiplying absolute photoabsorption by \|H\|² removes oscillator strength, so read literally it violates the Thomas–Reiche–Kuhn (TRK) sum rule. Uncompensated, it is grossly excluded by optical refractivity. Compensation is therefore required. At the bound values the missing strength is small (Si: 0.075 e at 48 zs) and fits unseen below 200 eV. The Kramers–Kronig shift of Si f₁ at Mo Kα excludes the motivating range by more than 10× an assumed tolerance. It does **not** improve 48 zs, because the shift changes sign at 35–50 zs. |
| **2. Circular data** | **One bound dropped, two downgraded or reclassified, one unchanged.** Si attenuation (48/69 zs) is experiment vs ab initio theory: not circular, unchanged. The gas-monitor bound (113/139/163 zs) holds only for the *diversion* branch; for *suppression* it is circular if the Henke value at 4.4 keV is empirical (unverified). The 21 zs photodiode bound rests on a calibration-service statement, not a comparison, so it is **dropped**. The 47 zs bound is re-based on Scholze's W constancy as a relative, conditional diversion test. |

## 1. Lost flux: TRK, KK and f₁

### 1.1 Framework (DERIVED; standard relations, checked numerically on FFAST)

- **Atomic scattering factor.** f = f₁ + i f₂, with σ_a = 2 r_e λ f₂ (CITED: CXRO/Henke intro page).
- **Causality of the forward amplitude.** f₁(E) = f₁(∞) − (2/π) P∫ ε f₂(ε)/(ε² − E²) dε, with f₁(∞) fixed by Thomson scattering.
- **Neutral atom.** For a neutral atom f₁(0) = 0, which gives the TRK sum (2/π)∫ f₂/ε dε = f₁(∞) ≈ Z.
- **Code check (F1).** Applied to FFAST f₂, our KK code reproduces the tabulated FFAST f₁ differences (5 → 8, 17.5, 22, 100 keV) to 4.5×10⁻⁴ e.
- **Sum check (F2).** FFAST's own range (Si from 5 eV) sums to 10.8 e for Si and 16.6 e for Ar. Of the Si total, 1.48 e is K shell and 9.9 e lies above 100 eV. The remainder of Z sits in the valence/optical region, where FFAST quotes 50–200% uncertainty (CITED: FFAST Table 2). This check is bookkeeping, not a test.

### 1.2 Missing strength (DERIVED, F3)

Model:
- f₂ → f₂·|H(E_kin)|², with E_kin = E − 1839 eV for Si K and E − 99.4 eV for the other shells.
- For Ar: E − 3205.9 and E − 248.4 eV.
- Binding energies are CITED from X-ray Data Booklet Table 1-1.
- Releasing all non-K shells at the L₃ energy is ASSUMED; it slightly overstates the effect.

ΔN = (2/π)∫ f₂ (1 − |H|²)/E dE, in electrons per atom:

| τ_c | 0.35 as | 0.90 as | 113 zs | 69 zs | 48 zs | 47 zs | 21 zs |
|---|---|---|---|---|---|---|---|
| Si | 0.737 | 1.654 | 0.224 | 0.121 | **0.075** | 0.073 | 0.022 |
| Ar | 1.181 | 2.448 | **0.403** | 0.232 | 0.149 | 0.145 | 0.048 |

- **Motivating range.** It removes 0.74–1.65 e from Si, comparable to the whole K-shell strength (1.48 e).
- **At the bounds.** The deficit is a few percent of an electron.

### 1.3 Uncompensated is excluded (DERIVED vs CITED, F4)

- **Effect.** If the strength simply vanished, f₁(E → 0) = ΔN ≠ 0. The atom would scatter like ΔN free electrons at optical frequencies: δn = −r_e λ² N ΔN/(2π).
- **Data.** For Ar at 800 nm, 273 K and 1 bar, Börzsönyi et al. 2008 give n − 1 = 2.76×10⁻⁴ (CITED; formula from the refractiveindex.info database file).
- **Size of the shift.** It is 7.6×10⁻³ per missing electron. At the gas bound (ΔN = 0.40) that is **11×** the measured n − 1 itself.
- **Conclusion.** "|H|² multiplies the absolute cross section" can only be read with compensation. Any Hamiltonian model gives compensation automatically, because TRK is an operator identity.
- **Branch dependence.** Under the *diversion* reading, total absorption is unchanged and TRK is untouched.

### 1.4 Where can the strength go without being seen? (DERIVED vs CITED, F6)

- **Assumption the bounds need (ASSUMED).** The compensating strength lies outside the tested windows: 5–20 keV (Si attenuation), 4.4 keV (gas) and 1.5 keV (diode).
- **Is that plausible?** At the bound level, yes:
  - FFAST quotes 50–100% (gases) and 100–200% (solids) uncertainty for f₂ below 200 eV (CITED, FFAST Table 2).
  - Si carries ≈ 5 e of tabulated strength there (plus the unresolved remainder).
  - ΔN = 0.075 e is 1.5% of that.
- **Weakening route.** Compensation placed *at the test energies* would weaken the bounds. But that would cancel the very suppression being tested, i.e. tuning. We do not consider it.
- **K-only kinetic energy is conservative (F7).** The K shell carries 92.9% of Si photoabsorption at 5 keV. The shell-weighted suppression at 47.8 zs is 5.45%, against 5.0% for K only.

### 1.5 Measured f₁ (DERIVED, CITED tolerance basis, ASSUMED tolerance; F5)

- **Probes.** We moved the missing strength to a sink at 20 eV, at 1.85 keV or at 100 keV. We then computed the KK change of Si f₁ at Mo Kᾱ (0.7093 Å) and Ag Kᾱ (0.5594 Å).
- **Wavelength source.** Those wavelengths are the ones in the Deutsch & Hart f′ list as reproduced in a search excerpt of Aust. J. Phys. 41, 423 (1988). That page timed out and was **not** opened; only the wavelengths are used.
- **Measurement precision (CITED).** Deutsch & Hart (PRB 30, 640, 1984) measured Si f′ with Mo Kᾱ and Ag Kᾱ "to ±2 millielectron accuracy".
- **Theory–experiment difference (CITED).** Wang & Chia (PRA 37, 2968, 1988) find Dirac–Slater theory vs experiment differences of "∼3–5% of the value of f′".
- **Tolerance (ASSUMED).** 0.005 e.

| τ_c | Δf₁(Mo), sink 20 eV | sink 1.85 keV | sink 100 keV | Δf₁(Ag), sink 20 eV |
|---|---|---|---|---|
| 0.35 as | −0.063 | −0.055 | −0.823 | −0.047 |
| 0.90 as | −0.080 | −0.061 | −1.786 | −0.057 |
| 113 zs | −0.028 | −0.026 | −0.259 | −0.026 |
| 69 zs | −0.010 | −0.009 | −0.136 | −0.014 |
| 48 zs | +0.000 | +0.001 | −0.077 | −0.006 |
| 21 zs | +0.007 | +0.007 | −0.016 | +0.004 |

Findings:
- **Motivating range.** Every sink tried shifts f₁ by ≥ 0.055 e, more than 10× the tolerance. This is an independent confirmation: refraction rather than attenuation, and experiment vs ab initio theory.
- **Honest negative.** Δf₁ changes sign. In a 10 zs–1 as scan with a low-energy sink, both probes are inside tolerance at **10–13 zs and 38–44 zs**. So f₁ does **not** sharpen the 48 zs attenuation bound, and we do not adopt an f₁ bound.
- **Conditional cross-check.** Above 55 zs at least one probe exceeds tolerance (low-energy sink).

## 2. Circular reference data

### 2.1 Provenance (CITED, pages fetched 2026-12-01)

- **XCOM** (NIST SRD 8, v1.5), "Database for Elements": the photoelectric cross sections "were obtained by Scofield by a phase-shift calculation for a central potential and a Hartree-Slater atomic model". XCOM omits Scofield's renormalization because "agreement with experiment is better when the renormalization is not done". That is a choice between two ab initio variants, not a fit. **Ab initio.**
- **FFAST** (NIST SRD 66, v2.2; Chantler 1995/2000): "computed within a self-consistent Dirac-Hartree-Fock framework". In Table 2, estimated f₂ uncertainty is 1% well above edges, 3% for 1.1 < E/E_K < 1.2, and 50–200% below 200 eV. **Ab initio.**
- **Henke 1993** (CXRO intro page): "(semi-empirical) atomic scattering factors are based upon photoabsorption measurements of elements in their elemental state … a compilation of the available experimental measurements and theoretical calculations". **Empirical / semi-empirical.**
- **Tran, Chantler & Barnea 2003** (PRL abstract): XERT Si 5–20 keV, "accuracy of between 0.27% and 0.5%"; "Discrepancies between experimental results and theoretical computations of the order of 5%". Absolute experiment vs theory.
- **Sorokin 2019** (XGMD, full text via PMC):
  - "The total photoionization cross sections are well known from the literature (Henke et al., 1993)."
  - The effective length is calibrated at 20–100 eV (Xe/Kr).
  - Hard-X-ray agreement with the AIST radiometer is "within 4%".
  - Cross-section uncertainty is "2% to 5%".
  - At 10 keV the target gas is xenon.
- **Kato 2012** (APL abstract via Crossref): radiometer vs gas monitor, 4.4–16.8 keV, "agreement within 3.3%". The gas species is not given in the abstract (UNVERIFIED; Ar stays as the conservative choice).
- **Scholze 1998** (JAP abstract via Crossref):
  - responsivity measured "with a relative uncertainty of less than 0.3%" against a cryogenic radiometer;
  - W deduced with a model of escape and recombination losses;
  - "a constant value W=(3.66±0.03) eV was obtained in the photon energy range from 50 to 1500 eV".
- **Krumrey 2009** (letter, journals.iucr.org, opened this session):
  - "A calibration service with relative uncertainties below 1% is available at PTB in the spectral range from 0.05 keV to 60 keV."
  - It also says that diode self-calibration "relies on data for the absorption coefficient with mostly unknown uncertainty".
  - It cites radiometer calibrations of photodiodes (Krumrey et al. 2007; Gerlach et al. 2008, Metrologia 45, 577). We did not open those (UNVERIFIED). They are the place to look for a real diode-vs-model comparison.

### 2.2 Each bound, traced (DERIVED from the stated ASSUMED tolerances; F8)

| Bound (v5.6) | What is compared | Table used | Circular? | v5.7 status |
|---|---|---|---|---|
| **48 / 69 zs** (Si, 5 keV, 5/10%; 8.3/12.1 zs at 20 keV) | XERT absolute attenuation vs XCOM/FFAST | ab initio | **No** | **Unchanged.** Tests *suppression*. Now labelled "against ab initio theory". |
| **113 / 139 / 163 zs** (gas, Ar K 4.4 keV, 4/6/8%) | XGMD ion signal ÷ (σ_Henke·n·L_eff) vs cryogenic radiometer | Henke (semi-empirical) + VUV-calibrated L_eff | Diversion: **no**. Suppression: **yes**, if σ_Henke(4.4 keV) is measured on the real gas. Which data underlie it is **UNVERIFIED**. | **Reclassified:** diversion branch only. VUV calibration is unaffected (1 − \|H\|² ≤ 6×10⁻⁴ at 100 eV, 163 zs). |
| **21 zs** (Si diode, 5 keV, 1%) | none; a calibration-service statement | — | Yes: calibration defines responsivity and is no test | **Dropped.** |
| **47 zs** (Si diode, 1.5 keV, 1%) | W at 1.5 keV vs W at 50 eV (Scholze), with a loss model | loss model uses tabulated data | Not circular as a *relative yield* test; blind to suppression in a thick diode | **Downgraded / re-based:** conditional diversion test. 47.2 zs at 1%, 42.7 zs at the quoted 0.82% (0.03/3.66). |

**Net effect:**
- **Suppression branch:** τ_c < 48 zs (5%) / 69 zs (10%), unchanged.
- **Diversion branch:** τ_c < 113 zs (4%) [139/163 zs at 6/8%], plus 47 zs conditional.
- **Both branches together:** τ_c < 113 zs at the assumed tolerances.
- **The motivating range** (0.35–0.9 as) stays excluded in both branches, by large factors.

## 3. Added after the Claude review of the v5.7 draft (script checks F9, F10; ALL PASS)

### 3.1 Mixtures of suppression and diversion (DERIVED, F9)

**Model.**
- A fraction f of the lost flux L = x²/(1+x²) is diverted, and 1 − f is suppressed.
- Si attenuation (XERT vs ab initio) sees d_A = (1 − f)L_A at E_A = 3161 eV.
- For the gas monitor, take the Henke σ as *measured* on the real gas (the conservative case). It then contains the suppressed part, while the ions miss both parts. The gas deficit is d_G = fL_G/[1 − (1 − f)L_G] at E_G = 1194 eV.
- Its small-x / linear form fL_G gives the closed form τ* = ħ[(ε_A/E_A² + ε_G/E_G²)/(1 − ε_A − ε_G)]^½, with no small-x approximation in L.

**Worst case over f.**

| ε_A / ε_G | worst-case τ (exact gas response) | worst f | linear / closed form |
|---|---|---|---|
| 5% / 4% | **124.9 zs** | 0.81 | 125.5 zs |
| 10% / 4% | 137.4 zs | 0.67 | 138.5 zs |
| 5% / 6% | 150.7 zs | 0.85 | 151.4 zs |
| 5% / 8% | 173.5 zs | 0.88 | 174.4 zs |
| 10% / 8% | 184.9 zs | 0.77 | 186.9 zs |

- A brute-force scan over f confirms the boundary solution.
- If Henke's 4.4 keV value is ab initio, the gas test sees all of L_G for every f. It then gives 112.5 zs for any mixture.
- Conditional variant, with the Scholze W test (1%, 1401 eV) in place of the gas: 68 zs at f = 0.48.
- Claude's estimate was f ≈ 0.85, τ ≲ 120 zs. Our exact worst case is **125 zs at f = 0.81** (5%/4%).

### 3.2 TRK as a second argument (DERIVED, F10)

- |H_mp|² = 1/(1 + x²) ≤ 1 at every energy and every τ_c, so the kernel adds oscillator strength nowhere. ΔN > 0 for every τ_c > 0.
- The compensation TRK requires must therefore come from a mechanism *outside* the kernel. On its own, the minimum-phase kernel is inconsistent with the sum rule, independently of any data.
- x² at 200 eV:
  - 2.1×10⁻⁴ at 48 zs (the "≈2×10⁻⁴" in the review refers to this τ);
  - 1.2×10⁻³ at 113 zs;
  - 1.1×10⁻² at 0.35 as.
- 1 − |H|² at 100 eV and 113 zs is 2.95×10⁻⁴, which reproduces the review's 2.9×10⁻⁴. The 6.1×10⁻⁴ in F8b is the 163 zs case.

### 3.3 Energies

- The review's 3161 eV and 1194 eV are the photoelectron kinetic energies for 5 keV photons on Si K and 4.4 keV photons on Ar K.
- The "5 keV" and "4.4 keV" in our documents are the photon energies of the same tests. The two agree; there is nothing to reconcile.

### 3.4 f₁ cross-check

- In v5.7 the f₁ cross-check (§1.5) is in this note only.
- The paper keeps one sentence, citing Deutsch & Hart 1984. The Wang & Chia citation was removed from the paper.

## 4. What is still open

- **UNVERIFIED:**
  - the measurements behind the Henke Ar/Xe value at 4.4 keV;
  - Kato's gas species;
  - Gerlach et al. 2008 / Krumrey et al. 2007, which were not opened;
  - the Aust. J. Phys. 1988 page was not opened (only two wavelengths are used from its excerpt).
- **ASSUMED:**
  - the tolerances (5/10%, 4/6/8%, 1%, 0.005 e);
  - non-K shells released at E − E_L3;
  - compensation outside the tested windows.
- **Not done:**
  - a full optical sum-rule test for Si (the valence-region data precision was not checked);
  - an independent absolute Ar or Xe cross section at 4.4 keV against theory. Either would let the gas test bound suppression as well.
