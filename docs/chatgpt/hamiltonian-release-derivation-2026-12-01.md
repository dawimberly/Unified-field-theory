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
* **Electron g−2 (ORDER OF MAGNITUDE, coefficient ASSUMED = 1, UNVERIFIED as an exclusion).** A modification of the electron propagator on the scale γ ≪ mc² (γ/mc² = 7.4×10⁻³ / 2.9×10⁻³) changes the Schwinger term α/2π by a relative (γ/mc²)^p, p = 1 (generic) or 2 (decoupling): δa_e ~ 8.6×10⁻⁶ / 3.3×10⁻⁶ (p = 1) or 6.3×10⁻⁸ / 9.5×10⁻⁹ (p = 2), i.e. 6.6×10⁷ / 2.6×10⁷ (p = 1) or 4.8×10⁵ / 7.3×10⁴ (p = 2) times the 1.3×10⁻¹³ experimental uncertainty. This is a scale comparison, not a calculation: a specific Hamiltonian would fix an O(1) coefficient; a coefficient below the inverse ratios would be required to hide.
* **Not done (UNVERIFIED):** existing fifth-force / light-boson limits and collider limits on charged excited electrons were not fetched or compared, and no electron–electron or Bhabha/Møller observable was estimated.

## 5. Low-energy limit (DERIVED)

At E ≪ γ the all-pass is a pure time translation, arg H = π + 2(E/γ) + O((E/γ)³): 2 arctan(E/γ) − 2E/γ = −3×10⁻⁸ rad (τ_c = 0.35) / −5×10⁻⁷ (0.9) at E = 13.6 eV. So the filter is invisible at atomic and QED-spectroscopy energies if it is a *filter*; the only way it is visible is at keV, where it cannot be separated from the atomic background (`allpass_identifiability.py`). But a *Hamiltonian* realisation acts on bound states too, as in section 4.

## Verdict

**No Hamiltonian is found that gives the universal all-pass without contradicting the measurements; within the Fano–Anderson/Friedrichs class the universal branch is excluded, and what survives is the channel-dependent resonance (ordinary physics).**

1. **Structural (derived, exact):** the all-pass is exactly the response of a single mode to a flat, symmetric continuum. The electron's kinetic-energy continuum is a half line starting at the very point (E = 0) where the resonance would have to sit; the threshold log in Δ(E) spoils the delay: best-case mismatch 0.37–1.08 relative, 157–901 zs absolute (flat half-line band, ε₀ fitted), versus the ~60–100 zs σ at which the keV test is marginal. A point vertex gives Γ_w ∝ √E and an E^(−3/2) tail instead (best case 30–141 zs, 0.24–0.53 relative, with its parameters fitted).
2. **Gauge invariance + unitarity + universality:** needs a charged keV-scale partner of the electron coupling identically everywhere; nothing in the model supplies it, and a neutral mediator opens a loss channel.
3. **Universal vertex on bound electrons:** shifts hydrogen by O(10–100 eV) (about 10¹⁵ times the 1S–2S precision, 10¹² times the Lamb-shift precision in linear-response scaling); evading needs a suppression ≲ 10⁻¹⁵ between bound and continuum couplings, i.e. atom-dependent coupling.
4. **g−2 scale estimate:** 10⁵–10⁸ times the experimental uncertainty (coefficient assumed); a hiding coefficient is fine tuning.

What this does not exclude: (a) non-Hamiltonian-quadratic or nonlinear realisations (e.g. a field-dependent coupling acting only in the strong-field/time-domain release step) were not examined; (b) a photon-side (vacuum-polarisation-like) universal mode was not examined and is not claimed excluded; (c) the g−2 ratio rests on an assumed O(1) coefficient; (d) channel-specific upper-half-plane zeros are ordinary resonances and remain allowed, in agreement with the paper.

**Coincidences and caveats flagged:** (i) the contact-resonance fit reaching ≈ 30 zs on 1–13 keV is a fitted best case, not a prediction; (ii) the integrated winding π is shared by both shapes by construction (S(0) = −1, S(∞) = +1); (iii) the half-line best-case e₀ often lands on the ±6γ scan edge for the 0.2–13 keV grids (delay otherwise → 0); (iv) the bound-state numbers depend on the assumed matching Γ_w(γ) = 2γ.
