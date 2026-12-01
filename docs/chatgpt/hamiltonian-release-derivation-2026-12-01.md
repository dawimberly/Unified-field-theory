# Can a Hamiltonian give the paper's universal all-pass release delay? (2026-12-01)

Script: [`physics/hamiltonian_release.py`](physics/hamiltonian_release.py) (NumPy only; ALL PASS; every number below is printed by it). The paper itself is untouched.

Target (paper convention e^(−iEt/ħ), τ_g = +ħ d arg H/dE, causal ⇔ analytic in the upper half plane):

    H(E) = (E − iγ)/(E + iγ),   γ = ħ/τ_a = 2ħ/τ_c,   τ_c = 0.35 / 0.9 as  →  γ = 3761.2 / 1462.7 eV.

Note on the brief's numbers: γ = 3.8 / 1.5 keV is the **half**-width; the resonance FWHM is 2γ = 7.5 / 2.9 keV, and the amplitude decay rate of GPT's resonator is Γ = 1/τ_a = 5.71 / 2.22 per as (ħΓ = γ).

Labels: **DERIVED** (from the model, checked in the script), **ASSUMED**, **CITED** (fetched this session), **FITTED** (free parameters given to the model to help it), **UNVERIFIED**.

## 1. The model and when it is exactly the all-pass (DERIVED)

Fano–Anderson / Friedrichs Hamiltonian H = Σ_k ε_k c†_k c_k + ε₀ a†a + Σ_k (V_k a†c_k + h.c.). It is quadratic, so exactly solvable and the many-electron S-matrix is the product of one-electron S-matrices (no saturation of the single mode a).

    Σ(E) = Σ_k |V_k|²/(E − ε_k + i0) = Δ(E) − iΓ_w(E)/2,   Γ_w(E) = 2π Σ_k |V_k|² δ(E − ε_k),   Δ = Hilbert transform of Γ_w/2π
    S(E) = (E − ε₀ − Δ − iΓ_w/2)/(E − ε₀ − Δ + iΓ_w/2)          (|S| = 1 exactly; pole at ε₀+Δ − iΓ_w/2 in the lower half plane)
    τ(E) = ħ Γ_w (1 − Δ′)/((E − ε₀ − Δ)² + Γ_w²/4)

This is **exactly** H(E) iff (i) Γ_w = 2γ is constant, and (ii) ε₀ + Δ(E) = 0 for **every real E where the channel exists**. By Kramers–Kronig, (i) on the whole real line gives Δ = 0, so ε₀ = 0 is then the centre of a symmetric band. The closed forms for Δ used (flat symmetric band, flat half-line band, √E contact band) are checked against a numerical principal-value integral in section 0 of the script.

Results (all with Γ_w = 2γ fixed, no tuning):

| band | Δ(E) | delay error vs the all-pass |
|---|---|---|
| flat on (−Λ, Λ) | (γ/π) ln|(E+Λ)/(E−Λ)| ≈ 2γE/(πΛ) | 2.4 % at Λ = 100 keV, 0.24 % at 1 MeV, 0.024 % at 10 MeV (τ_c = 0.35; falls as 1/Λ): **exact in the limit** |
| flat on (0, Λ) (threshold at 0) | (γ/π) ln|E/(E−Λ)| (log-divergent at E → 0) | ε₀ = 0: max relative error 0.9–2.0, delay **negative** at the lowest energies; best ε₀ within ±6γ: 0.37–1.08 relative, **157–901 zs** absolute (0.2–13 keV and 1–13 keV grids, Λ = 0.1, 1 MeV) |

So the all-pass is exact only for a **symmetric** flat band: the "wide-band limit" of quantum optics, where E is a detuning from a carrier and states exist on both sides. The half-line band gives the factor (1 − Δ′) = 1 − (γ/π)(1/E + …), which is large and changes sign for E ≲ γ/π: the threshold distorts the delay at exactly the energies of interest.

## 2. The energy-variable problem: "ε₀ = 0 of what?" (DERIVED)

* **E = kinetic energy of the outgoing electron** (what the paper's observable uses): the electron continuum is E ≥ 0, a half line, so the exact conditions fail (previous section). Bound atomic levels are discrete, not a continuum; the Dirac negative continuum lies 2mc² = 1022 keV below, i.e. 272 γ (τ_c = 0.35) or 699 γ (τ_c = 0.9) away, and does not restore symmetry on the scale γ. ε₀ = 0 sits **at the threshold**, where the wide-band approximation breaks down (γ ~ keV is the same size as the distance to it).
* **E = photon energy**: the threshold is the ionisation energy I_p, shell- and atom-specific. With I_p = 870.2 eV (Ne K, repo value) the delay at fixed kinetic energy changes by +46 / +272 zs (1 keV, τ_c = 0.35 / 0.9) and +25 / +18 zs (5 keV): not universal in the measured variable.
* A universal ε₀ would have to be tied to a universal reference energy (e.g. the electron rest energy), which is again the kinetic-energy threshold.

## 3. Universality and the form of the coupling (DERIVED unless stated)

* **Flat V_k means a point coupling.** V = g_c a† ψ(0), with ψ(0) = Σ_k c_k/√Vol, has constant |V_k|². The free density of states at the origin is ρ(E) = mk/(2π²ħ²) (box counting checked in the script), so Γ_w = 2π g_c² ρ ∝ √E: the **Wigner threshold law**, not a flat width. A flat width over 0.2–13 keV needs an energy-dependent vertex |V(k)|² ∝ 1/k (non-local; ASSUMED, not derived from any principle).
* **A point coupling is at one place**, the atom/emitter: universality over atoms then requires an identical mode attached to every emitting site (or the field a(x) to be a local degree of freedom of the electron itself, which is a form factor of the electron, i.e. a charged excited-electron-like state).
* **Gauge invariance (U(1) Ward identity).** a†c_k conserves charge only if a carries the electron's charge and spin; exact 3-mode check: [Q, H_int] = 0 for a charged a (norm 0), 1.52 for a neutral a. A neutral boson requires a Fröhlich vertex c†c b, whose intermediate electron + boson states are an open channel: |S| < 1 (loss), contradicting unit modulus. So unit modulus (closed single channel) **and** gauge invariance **and** universality require a charged keV-scale partner state of the electron: no such state is part of the Standard Model, and none is assumed available here.
* **The contact vertex's own energy dependence.** For Λ → ∞, Δ → const (absorbed into ε₀′) and S = (E − ε₀′ − ia√E)/(E − ε₀′ + ia√E). For ε₀′ = 0 this is (k − iq)/(k + iq) in k = √E, with τ = ħa/(√E (E + a²)): diverges ∝ E^(−1/2) at threshold and has an **E^(−3/2)** tail (vs finite at E = 0 and E^(−2) for the all-pass). The untuned matching Γ_w(E* = γ) = 2γ gives delays of 3.4 / 5.4 as at 10 eV and 0.27 / 0.32 as at 1 keV (all-pass: 0.35 / 0.90 as and 0.33 / 0.61 as).
  With both a and ε₀′ **fitted** (FITTED, best case) the contact resonance reaches max |τ − τ_ap| = 32 / 30 zs on 1–13 keV (τ_c = 0.35 / 0.9) and 103 / 141 zs on 0.2–13 keV (relative 0.24–0.53), with ε₀′ ≈ +0.3–3 γ. So a *channel-specific* threshold resonance placed at keV can mimic the all-pass to within the ~60 zs per point that the identifiability note already finds unresolvable; this agrees with the earlier conclusion that shape alone cannot separate them, but it is ordinary atomic physics, not a universal release.
* **Sum rule (Kramers–Kronig/Levinson-type).** ∫₀^∞ τ dE = ħ[arg S(∞) − arg S(0)] = πħ for both the all-pass and the contact resonance (3.14159 and 3.14083 ħ numerically). Unit modulus plus causality fix only the total phase winding; the shape is dynamics. The previous v5.3 paper statement is consistent with this: |H| = 1 preserves the modelled cross-section magnitude and says nothing about the phase.

## 4. Confrontation with measured precision (numbers CITED; the estimates are marked)

Sources fetched this session: NIST CODATA 2022 (m_e c² = 0.510 998 950 69 MeV; Hartree energy 27.211 386 245 981 eV; Bohr radius 5.291 772 105 44×10⁻¹¹ m; α = 7.297 352 5643×10⁻³; ħ in eV s, via the repo's `sp.HBAR`); Fan et al. (Northwestern), arXiv:2209.13084 (PRL 130, 071801 (2023)): g/2 = 1.001 159 652 180 59 (13), 0.13 ppt; Parthey et al. arXiv:1107.3101 (PRL 107, 203001 (2011)): f(1S–2S) = 2 466 061 413 187 035 (10) Hz, 4.2×10⁻¹⁵; Bezginov et al., Science 365, 1007 (2019), as listed in CODATA 2018 Table X: 2S₁/₂–2P₁/₂ = 1 057 829.8 (3.2) kHz.

* **If the vertex is universal it also couples the bound electron (ASSUMED vertex; the shift scaling is DERIVED).** With V_n = g_c ψ_n(0) and g_c² from Γ_w(E* = γ) = 2γ, hydrogen s levels are shifted by V_n² G_a(E_n), G_a⁻¹(E<0) = E − ε₀′ − a√(−E) (physical sheet; bare second order ignoring the mode's width gives 452–905 eV for 1S and is invalid, shown only as an upper scale).

  | τ_c | δE(1S) | δE(2S) | δ(1S–2S) | ratio to 10 Hz | Lamb (2S–2P) shift/3.2 kHz |
  |---|---|---|---|---|---|
  | 0.35 as | −51.3 eV | −13.2 eV | −38.1 eV | 9.2×10¹⁴ | 1.0×10¹² |
  | 0.9 as | −49.6 eV | −13.0 eV | −36.7 eV | 8.9×10¹⁴ | 9.8×10¹¹ |

  (1S binding energy 13.61 eV; 1S–2S interval 10.20 eV; 2P has ψ(0) = 0 so only 2S moves.) The shifts exceed the binding energies, so first-order perturbation theory is not quantitatively valid, and the Hz-level ratios are linear-response scalings; the robust statement is that such a vertex perturbs hydrogen by O(10–100 eV). To be invisible, |V(bound)|² must be suppressed relative to |V(continuum)|² by ≲ 1×10⁻¹⁵ (1S–2S) or ≲ 1×10⁻¹² (Lamb): the coupling would have to discriminate bound from outgoing electrons, i.e. be atom-dependent, which is not universality.
* **Electron g−2: superseded (see the audit section, item 4).** The first version of this note scaled the Schwinger term by a decoupling-type factor (γ/mc²)^p and quoted 7×10⁴–7×10⁷ times the 1.3×10⁻¹³ uncertainty. That presupposes a decoupling law, which holds for new physics *heavier* than the electron; here the scale (γ, or the partner splitting) is far *below* m_e, so there is no such suppression. That range is **withdrawn as a bound**. The note now quotes only unsuppressed scale comparisons (coefficient not computed, UNVERIFIED as exclusions): α/π = 2.3×10⁻³ → 1.8×10¹⁰ times the uncertainty for an O(1)-coupled charged partner, and (α/π)² = 5.4×10⁻⁶ → 4.2×10⁷ for a pure vacuum-polarisation-type effect. The verdict does **not** rest on g−2.
* **Not done (UNVERIFIED):** existing fifth-force / light-boson limits and collider limits on charged excited electrons were not fetched or compared, and no electron–electron or Bhabha/Møller observable was estimated.

## 5. Low-energy limit (DERIVED)

At E ≪ γ the all-pass is a pure time translation, arg H = π + 2(E/γ) + O((E/γ)³): 2 arctan(E/γ) − 2E/γ = −3×10⁻⁸ rad (τ_c = 0.35) / −5×10⁻⁷ (0.9) at E = 13.6 eV. So the filter is invisible at atomic and QED-spectroscopy energies if it is a *filter*; the only way it is visible is at keV, where it cannot be separated from the atomic background (`allpass_identifiability.py`). But a *Hamiltonian* realisation acts on bound states too, as in section 4.

## Verdict (revised after the GPT review audit below)

**No Hamiltonian is found that gives the universal all-pass without contradicting the measurements. The branch is closed for any local, gauge-invariant, translation-invariant, electron-side realisation, but this is an argument with stated assumptions, not a theorem.**

1. **The flat-coupling Friedrichs model fails on the half line** (structural, derived): best-case delay mismatch 0.37–1.08 relative, 157–901 zs absolute over the scanned grids (flat Γ on (0, Λ), ε₀ fitted). This kills that model only, **not** the on-shell phase: an energy-dependent Γ(E) reproduces H exactly on E > 0 (constructed in the audit, item 1).
2. **That Γ(E) is a fine-tuned form factor** (Wigner √E at threshold, → 2γ at high E), a zero-energy resonance with every scatterer, and **a charged discrete state per scatterer** (gauge invariance; CDD-type extra state). Translation invariance gives no width at all (level repulsion), so a universal width needs a non-universal sink or a loss channel.
3. **A universal vertex also acts on bound electrons**: ~10¹⁵ times the 1S–2S precision for the note's contact normalisation (scaling robust, normalisation not); even |V|² suppressed by 10⁻⁶ leaves ≈ 9×10⁸ (1S–2S) but only ≈ 10⁶ (Lamb). Avoiding it needs a bound/continuum-discriminating vertex (route B), which is atom-dependent (width varies 3–14× between Z = 1 and 10–30).
4. **g−2 is not part of the argument**: the earlier range is withdrawn; unsuppressed scale comparisons give 4×10⁷–2×10¹⁰ (coefficients not computed).

What remains is either **unobservable** (a universal photon-side unitary phase cancels between source and detector), **non-universal** (electron-only or projected vertices), or **not a weak-field release phenomenon** (field-dependent coupling). The all-pass should be read as a phenomenological shape with no viable local microscopic realisation, not as a surviving mechanism.

**Coincidences and caveats flagged:** (i) the contact-resonance fit reaching ≈ 30 zs on 1–13 keV is a fitted best case; (ii) the integrated winding π is shared by both shapes by construction; (iii) the half-line best-case ε₀ often lands on the ±6γ scan edge for the 0.2–13 keV grids; (iv) bound-state numbers depend on the assumed matching Γ_w(γ) = 2γ and the contact vertex.

## GPT review audit (Dan's message t269u; the reviewer had only a summary, not this note) — all numbers from `hamiltonian_release.py` sections 10–16

Labels as above. New CITED sources this session: arXiv:1001.1659 (CDD poles), Prog. Theor. Phys. 29, 87 (generalized Jost function), JHEP 11 (2017) 143 (S-matrix bootstrap II); Grundmann et al., Science 370, 339 (2020) / arXiv:2010.08298; Ultrafast Science 0160 (nondipole attosecond delays); arXiv:2010.11142 (Amusia & Chernysheva); arXiv:nucl-th/9908079 (Gamow–Sommerfeld factor, Eq. 1).

**1. Half line and inverse scattering. CONFIRMED, with two corrections.**
* Δ(E) = (Γ/2π) ln[E/(Λ−E)] is exactly what the script's closed form and independent numerical principal-value check give. The drift Δ(5 keV) − Δ(10 eV) = 1.98γ (1.994γ at Λ = 100 keV, 1.980γ at 1 MeV; (1/π) ln 500 = 1.978): GPT's "about 2γ" is right.
* **Correction 1 (GPT understates it):** the delay carries (1 − Δ′) with Δ′ = (γ/π)/E ≈ 375 at 10 eV, so the failure at the slow line is not "comparable to |S|" but 4–21× larger (relative to |S|): for S = δ(10 eV) − δ(5 keV) the half-line model gives −2.9 to −4.4 as against +224 / +829 zs, and even with ε₀ tuned over ±6γ the pair is off by 0.67–1.34 as.
* **Correction 2 (reproducing 157–901 zs):** that range is not that pair; it is the *maximum over a scan grid* (0.2–13 keV or 1–13 keV) of |τ − τ_ap| at the best ε₀ in ±6γ, flat Γ = 2γ on (0, Λ), Λ = 0.1 and 1 MeV. It does not depend on any vertex definition (the contact-vertex numbers, 30–141 zs, are a different model, section 4 of the script). Likewise 37 eV and the g−2 range depend on the definitions stated in items 3 and 4.
* **Inverse scattering (constructed, checked).** With F(z) = z − ε₀ − Σ(z) analytic in the cut plane, S = F(E−i0)/F(E+i0) = H requires arg F(E+i0) = θ = arctan(γ/E), θ(0⁺) = π/2. The zero-free Omnès solution F = zΩ, Ω = exp[(1/π)∫₀^∞ θ(s)/(s−z) ds], gives

      Γ(E) = 2 E sin θ · exp[L(E)],   L = (1/π) P∫₀^∞ arctan(γ/s)/(s−E) ds,   Re F = E e^L cos θ,   ε₀′ = 0.

  Checks: Γ > 0 everywhere; Γ ∝ √E at threshold (Γ/√E = 2.00, 1.96 at E/γ = 10⁻⁴, 10⁻²); Γ → 2γ at high E (Γ/γ = 1.995 at E = 10³γ); the dispersion relation Re F = E − Δ_sub[Γ] holds to ≤ 1.7×10⁻³ (abs., on Re F ≈ 0.03–9) at E/γ = 0.1, 1, 10; the numerical delay matches the all-pass to 0.01 zs (15 eV–15 keV, τ_c = 0.9). **So it is physical in sign and asymptotics, and it is exactly H.** It is a Levinson-allowed zero-energy resonance (S(0) = −1) with the vertex |V(k)|² = Γ/(2πρ) ∝ const at low k and ∝ 1/k above k_γ = √(2mγ) (form-factor range 0.06–0.10 a₀).
* **Fine tuning (τ_c = 0.9, max |τ − τ_ap| over 15 eV–15 keV | over 1–15 keV only):** ε₀′ shifted by 10⁻⁴γ (0.15 eV): 44 | 0.1 zs; 10⁻³γ: 439 | 1.4 zs; 10⁻²γ: 4345 | 14.5 zs; 0.1γ: 21 407 | 154 zs. Γ(E) rescaled by 1 + η: η = ±1%: 47 | 2.4 zs; 10%: 427–522 | 22–27 zs. In count it is one function fixed by the single number γ plus a threshold condition, so it is not many parameters, but it requires a specific form factor (to ~1–10 %) and a zero-energy resonance for every scatterer.

**2. Charged partner and translation invariance. CONFIRMED (with a CDD nuance).**
* A translation-invariant mixing g(a†_p ψ_p + h.c.) is diagonal in p; each p has a 2×2 Hermitian matrix with real eigenvalues; the dispersion crossing is an avoided crossing of gap exactly 2g (3761.2 eV = 2g checked), not a decay. A width needs a recoil sink (the atom: not universal) or an emitted particle (|S| < 1). In such a theory the effect is a modified dispersion with a delay that grows with path length (e.g. +12 to +30 as per nm at E ~ γ for an assumed M = 10 m, E_c = γ, g = γ/2: ASSUMED parameters), applying to every free electron at once, not a fixed release delay.
* **CDD ↔ extra state (CITED):** arXiv:1001.1659: CDD poles "arise when the interaction of particles includes intermediate states that are internally different from combined-particle states. These are discrete eigenstates of the system … referred to as elementary particle or compound states", with S = D(s−i0)/D(s+i0). **Nuance:** they are not automatically new particles (primitives lie on the cut and are not S-matrix poles), and the generalized-Jost-function paper separates elementary-particle poles from composite (bound-state) ones. The sources establish the Dyson-model correspondence, not a no-go theorem for every completion: UNVERIFIED as a theorem; adequate as the S-matrix-side restatement of the Fano mode a.

**3. Bound-state shifts. CONFIRMED arithmetic; the "10⁻⁶ leaves ≥ 10⁹" claim is borderline and definition-dependent.** 36.7–38.1 eV = 8.9–9.2×10¹⁵ Hz = 8.9–9.2×10¹⁴ × 10 Hz and (2S shift 13 eV) ≈ 10¹² × 3.2 kHz (GPT's "3×10¹²" and "9×10¹⁴" match to the factor). The vertex behind them is stated explicitly (contact V = g_c a†ψ(0), Γ(E* = γ) = 2γ, ε₀′ = 0, G_a⁻¹ = E_n − a√(−E_n), a = √γ); it is a normalisation, not a derived off-shell completion (on-shell phases do not fix the bound-state couplings), so only the scaling is robust. A |V|² suppression of 10⁻⁶ leaves 9.2×10⁸ / 8.9×10⁸ for 1S–2S (≈ 10⁹ but **not** ≥ 10⁹) and ≈ 10⁶ for Lamb; an *amplitude* suppression of 10⁻⁶ (|V|² 10⁻¹²) leaves ≈ 10³ (1S–2S) and ≈ 1 (Lamb): not excluded. Required |V|² suppression to hide: ≲ 10⁻¹⁵ (1S–2S), ≲ 10⁻¹² (Lamb).

**4. g−2. CONFIRMED: GPT is right that the v1 range is not a bound, and it is withdrawn.** √(m_ec²γ) = 43.84 keV (γ = 3761 eV) and 27.34 keV (1463 eV) (GPT's 44 keV verified); pc at E = γ is 62.0 / 38.7 keV/c. With γ ≪ m_e there is no decoupling suppression; an O(1)-coupled charged partner gives δa ~ α/π = 2.3×10⁻³, i.e. 1.8×10¹⁰ times σ(a_e) = 1.3×10⁻¹³. If direct vertex effects cancelled for a degenerate copy, a vacuum-polarisation-type effect (α/π)² = 5.4×10⁻⁶ would still be 4.2×10⁷ times σ. Both are scale comparisons with coefficients not computed (UNVERIFIED as exclusions). **Decision:** the note quotes these two unsuppressed numbers, labels them non-bounds, and removes the 10⁴–10⁷ range as a bound; the verdict does not depend on g−2.

**5. Route A (photon-side unitary phase). CONFIRMED.** A unimodular real-analytic F(ω) is a unitary rotation U = exp(iΣφ(ω)a†a): H′ = UHU† has an identical spectrum (sections 6–7 pass exactly). Checks: with F at both vertices the source→detector amplitude is unchanged (|diff|/|amp| = 1.4×10⁻¹⁶; random couplings, 400 modes) — **unobservable**; with F on the absorbing vertex only the amplitude changes by 44 %, but then the coupling is not charge-universal (e–μ universality violated: ASSUMED consequence, not computed; the loop-level mismatch estimate is GPT's and is not computed here). F(ω)F(−ω) = 1 exactly in real time and in the Euclidean form (checked). **Nondipole retardation (verified):** cτ_c = 0.1049 nm = 1.98 a₀ (0.35 as) and 0.2698 nm = 5.10 a₀ (0.9 as) (Bohr radius CITED). Travel time of light across a₀ is 176.5 zs (88.3 / 17.7 zs across a₀/Z, Z = 2, 10). CITED magnitudes: the measured H₂ birth-time delay equals the photon travel time across the bond, 0.074 nm/c = 247 zs at 800 eV (Grundmann et al.), "one to two orders of magnitude shorter than the Wigner delay"; nondipole vs dipole partial waves differ by ≈ 10 as near 10 eV in a theory paper (Ultrafast Science 0160); forward–backward delay differences are "quite measurable" (Amusia & Chernysheva, magnitude not quoted in the abstract). **Assessment:** a retardation systematic of order (orbital size)/c ≈ 18–177 zs is comparable to the claimed |S| = 224–829 zs for valence-scale orbitals (177 vs 224 zs) and at or above the 10–100 zs per-point σ in all cases; it depends on the emission direction relative to the photon, unlike a universal energy-only delay, so angle-resolved data can separate it, but the paper does not currently bound it. (Travel time DERIVED; no keV nondipole delay calculation was fetched.)

**6. Routes B, C, D.**
* **B (continuum-projected vertex): unprincipled and atom-dependent.** It removes the bound-state shift by construction but needs the atom's spectral projector (non-local), still needs a charged a per scatterer, and couples to the Coulomb-distorted continuum: with the Gamow–Sommerfeld factor G(η) = 2πη/(1 − e^(−2πη)) (CITED, arXiv:nucl-th/9908079 Eq. 1) at E = γ the width varies G(Z=10)/G(Z=1) = 3.2 / 4.6 and G(Z=30)/G(Z=1) = 9.4 / 13.6 (τ_c = 0.35 / 0.9; Z = effective charge near the nucleus, ASSUMED; the true factor lies between the cases).
* **C (field-dependent coupling): evades all linear weak-field tests but is not a one-photon release time**; only strong-field (attoclock-type) data constrain it and it is hard to separate from tunnelling-delay physics. Not quantified.
* **D (pure delay): a constant delay is a time translation that cancels in S(E) = δ(E_lo) − δ(E)** (the all-pass delay at 13.6 eV is τ_c to 0.01 %); it needs no resonance or partner; its only Hamiltonian realisation is a causal delay of the field at the electron (route A). Allowed under the 10.3 as attoclock bound; a clock-offset convention, not a mechanism.
