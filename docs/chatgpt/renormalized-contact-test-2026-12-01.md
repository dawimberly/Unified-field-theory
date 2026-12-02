# PHY-60: does a properly renormalized contact (Friedrichs a†c) coupling survive the hydrogen test?

2026-12-01. Script: [`physics/renormalized_contact_test.py`](physics/renormalized_contact_test.py) (numpy only; ALL PASS, about 70 s; with mpmath installed it also checks the Coulomb Green-function expansion against the exact Whittaker form). Paper context: working paper v5.6, Appendix A.3 and Section 6 item (iv). **The paper has not been edited**; proposed v5.7 text is in [`v5.7-proposed-paper-edits-2026-12-01.md`](v5.7-proposed-paper-edits-2026-12-01.md).

Labels: **DERIVED** (calculated here), **ASSUMED** (model or tolerance choice), **CITED** (source fetched 2026-12-01), **FITTED**, **UNVERIFIED**.

## Verdict

**No.** With the correct renormalization the model becomes finite and convergent, but it is excluded by hydrogen spectroscopy for **every** value of its one new free parameter, so no amount of tuning of that parameter rescues it (DERIVED within the ASSUMED model; tolerance ASSUMED from CITED data).

1. **Why v5.6 did not converge (DERIVED).** In a Coulomb field the contact bubble g²G_C(0,0;E) has a logarithmic divergence (g²Z/π) ln r₀ in addition to the linear one, −g²/(2πr₀). The v5.6 grid subtracted only the linear part, which is fixed by the free-electron condition. Without the log term the bare constant drifts by (g²/π) ln 2 per halving of h (ratio to that value 1.70 → 1.06 as h → 0), and the lowest level runs away (steps −60, −71, −83, −95 eV).
2. **Renormalized, it converges (DERIVED).** With the counterterm ε₀(r₀) = −g²/(2πr₀) + (g²Z/π) ln r₀ + λ g²Z/π, the grid levels converge geometrically. The steps are −1.59, −0.98, −0.58, −0.33 eV, extrapolated as h^0.8. They agree with an exact analytic solution to 0.2 % (1S), 0.08 % (2S) and 0.05 % (3S). The box size R = 40 vs 80 a₀ makes no difference (< 10⁻³ E_h).
3. **The free-electron condition cannot fix λ (DERIVED).** At Z = 0 the response is independent of λ. So λ is one new parameter beyond τ_c. It is universal if a single value multiplies Z for every atom (a counterterm ∝ Z, as in Coulomb EFT), and atom-specific otherwise.
4. **Natural scale choices give 1S shifts of 22–349 eV (DERIVED, Table 1).** That is 10¹⁴–10¹⁶ times the 10 Hz 1S–2S precision.
5. **No λ works (DERIVED).** Near each pole the level shift obeys δE_n · (E_n − ε_R − R_n) = V_n² exactly to leading order, with V_1S² = g²/π = 1.23×10⁴ eV² (τ_c = 0.35 as) or 7.7×10³ eV² (0.90 as). Keeping the 1S shift within the ≈ 10 kHz QED–experiment tolerance therefore needs |ε_R| ≳ 3.6×10¹⁴ eV (2.0×10¹⁴ eV at 0.90 as). The same D(E) = E − ε_R − Σ_R(E) is the mode propagator in hydrogen photoionization, so the mode-induced keV delay is then ≤ 8×10⁻¹¹ (0.35 as) or ≤ 1×10⁻¹⁰ (0.90 as) of the all-pass value.
   * Even a 1 meV tolerance (2.4×10¹⁰ times looser than 1S–2S) leaves ≤ 0.09 % of the delay.
   * Within |λ| ≤ 50 (|ε_R| ≤ 23 keV), the best attainable max deviation of the 1S, 2S, 3S levels from hydrogen is 0.54 eV.
   * The λ that best reproduces the all-pass delay in hydrogen at 1–13 keV is λ = −0.19 (FITTED; rms mismatch 10 %). It rearranges the spectrum (coupled levels −44.5, −5.56, −2.07, −1.07 eV), so the nearest level to 1S is 8.0 eV away.
   * In one sentence: D(E) changes by only keV-scale amounts between E_1S and the keV continuum, but would have to be keV-sized at keV energies and ≳ 10¹⁴ eV at E_1S. No single analytic D does both.

**Scope (ASSUMED).** The test assumes one mode, a contact vertex at the nucleus, the non-relativistic s-wave, a point proton and g fixed by the free-electron width. Not tested: a vertex not at the nucleus or co-moving with the electron, extended form factors, several modes, and a Dirac treatment. An extended form factor of range b would cut off the logs at b, and V_1S² is then of order g²|ψ_1S(0)|² as long as b ≪ a₀. So the conclusion is expected to persist, but this is not calculated (**UNVERIFIED**).

## 1. Literature (CITED, fetched 2026-12-01)

* **3D delta needs regularization and renormalization.**
  * Phillips, Beane & Cohen, *Ann. Phys.* 263, 255 (1998), arXiv:hep-th/9706070: "The study of such potentials requires regularization and renormalization." They show cutoff vs dimensional-regularization differences for 3D δ + ∇²δ.
  * Manuel & Tarrach, *Phys. Lett. B* 328, 113 (1994), arXiv:hep-th/9309013: regularized and renormalized perturbation theory reproduces exact contact-interaction results.
  * Both cite Jackiw (Bég memorial volume, 1991) and Albeverio–Gesztesy–Høegh-Krohn–Holden, *Solvable Models in Quantum Mechanics* (1988). These are cited secondhand and were not opened.
* **Coulomb + point interaction.** Albeverio, Gesztesy, Høegh-Krohn & Streit, "Charged particles with short range interactions", *Ann. Inst. H. Poincaré A* 38, 263 (1983). Only the bibliographic page was fetched; the body was not read (**UNVERIFIED** beyond the title and reference list).
* **Coulomb-dressed contact interaction in EFT, the log running.** Kong & Ravndal, arXiv:nucl-th/9811076 (*Phys. Lett. B* 450, 320 (1999)).
  * The Coulomb-dressed bubble is J₀^finite = (αM²/4π)[ln(μ√π/αM) + 1 − (3/2)C_E − H(η)] − μM/4π, with H(η) = ψ(iη) + 1/(2iη) − ln(iη).
  * It has a linear (PDS) piece and a logarithm ∝ αM ln μ, both absorbed into C₀(μ): 1/a_pp(μ) = 1/a_pp^C + αM[ln(μ√π/αM) + 1 − (3/2)C_E].
  * Our G_C(0,0;E) is the attractive (Z = 1, m = 1) analogue: the same ψ-function structure and the same Z ln μ running.
* **Hydrogen data.**
  * Parthey et al., *PRL* 107, 203001 (2011): f(1S–2S) = 2 466 061 413 187 035(10) Hz (abstract).
  * Grinin et al., *Science* 370, 1061 (2020): f(1S–3S) = 2 922 743 278 665.79(72) kHz, R∞ = 10 973 731.568226(38) m⁻¹, r_p = 0.8482(38) fm (abstract via the search result and INSPIRE).
  * CODATA 2022 (NIST pages): R∞ relative uncertainty 1.1×10⁻¹²; E_h = 27.211386245981 eV; α⁻¹ = 137.035999177.

## 2. Model and renormalized solution

Atomic units (m_e = ħ = a₀ = 1), Z = 1, E = −κ²/2, ν = Z/κ.

* H = H_atom + ε₀a†a + g(a†ψ(0) + h.c.) (ASSUMED; A.3 of the paper), with g² = γ/(πρ(γ)) fixed by Γ_w(γ) = 2γ (52.23 E_h²a₀³ at 0.35 as, 32.57 at 0.90 as).
* The mode propagator is 1/D(E), with D(E) = E − ε₀ − g²G_C(0,0;E).
* **Short-distance expansion (DERIVED; checked against the exact −Γ(1−ν)W_{ν,1/2}(2κr)/(2πr) with mpmath to 9×10⁻¹⁰ at r = 10⁻¹⁰):**
  G_C(r,0;E) = −1/(2πr) + (Z/π) ln r + (Z/π)[ln 2κ + ψ(1−ν) + 1/(2ν) + 2γ_E − 1] + O(r ln r).
* **Renormalized propagator:** D(E) = E − λg²Z/π − Σ_R(E), with Σ_R(E) = g²{(Z/π)[ln 2κ + ψ(1−ν) + 2γ_E − 1] + κ/(2π)} (renormalization point μ = 1/a₀; a change of μ shifts λ by −ln μa₀).
* **Checks (DERIVED):**
  * −2 Im Σ_R(E + i0) = (g²k/π)·2πη/(1 − e^{−2πη}), the free width times the Sommerfeld factor, to 10⁻¹⁰.
  * The residue at E_n is g²/(πn³) = g²|ψ_ns(0)|²: V_1S, V_2S, V_3S = 111.0, 39.2, 21.4 eV.
  * The grid offset Σ_grid − C_free − (g²/π) ln h − Σ_R is E-independent as h → 0 (spread 18.9 → 0.61 E_h, halving with h) and converges to 7.088 E_h. That constant is the grid's own scheme, λ_grid = 0.426.

**Table 1 (DERIVED). Converged shifts, analytic solution (eV).** The 1S column is the lowest coupled level minus E₁; the 2S column is the second-lowest minus E₂.

| τ_c | scale | λ | 1S | 2S | 1S–2S |
|---|---|---|---|---|---|
| 0.35 as | μ = 1/a₀ | 0 | −27.9 | −2.04 | −25.9 |
| 0.35 as | μ = k_γ | −2.81 | −136.0 | −4.41 | −131.6 |
| 0.35 as | μ = m_ec/ħ | −4.92 | −348.9 | −5.92 | −343.0 |
| 0.35 as | grid scheme | +0.43 | −22.6 | −1.78 | −20.8 |
| 0.90 as | μ = 1/a₀ | 0 | −27.2 | −2.03 | −25.1 |
| 0.90 as | μ = k_γ | −2.34 | −96.9 | −3.98 | −92.9 |
| 0.90 as | μ = m_ec/ħ | −4.92 | −297.6 | −5.92 | −291.6 |
| 0.90 as | grid scheme | +0.43 | −22.1 | −1.77 | −20.3 |

The v5.6 Table 3 grid numbers (121–263 eV) were the unrenormalized, cutoff-dependent values. They are superseded by these.

## 3. Tolerances (CITED data; tolerance choice ASSUMED)

* 1S–2S experiment: 10 Hz = 4.1×10⁻¹⁴ eV (CITED).
* 1S–3S experiment: 0.72 kHz = 3.0×10⁻¹² eV (CITED).
* QED–experiment test of an extra 1S shift, limited by r_p: the leading finite-size shift is (2/3)(Zα)⁴m_ec²(r_p/ƛ_C)² = 1.13 MHz. Its uncertainty from δr_p = 0.0038 fm is 10.1 kHz = 4.2×10⁻¹¹ eV. The formula is ASSUMED standard leading order; the numbers are DERIVED from the CITED r_p and constants.
* **This 10 kHz figure is the assumed tolerance.** The verdict does not depend on it (see the ladder in the script output: 10 Hz to 0.1 eV).

**Table 2 (DERIVED). Required decoupling and surviving keV delay vs tolerance (τ_c = 0.35 as).** The last column is the best |τ_H/τ_allpass| at 1, 5 and 13 keV.

| tolerance | needs \|ε_R\| ≥ | best delay ratio |
|---|---|---|
| 10 Hz | 3.6×10¹⁷ eV | 3.6×10⁻¹⁴ |
| ≈ 10 kHz (r_p-limited) | 3.6×10¹⁴ eV | 8.3×10⁻¹¹ |
| 1 MHz | 3.6×10¹² eV | 3.7×10⁻⁹ |
| 1 GHz | 3.6×10⁹ eV | 3.6×10⁻⁶ |
| 1 meV | 1.4×10⁷ eV | 9.1×10⁻⁴ |
| 0.1 eV | 1.4×10⁵ eV | 0.12 |

The ε_R thresholds are on a logarithmic λ scan, so they are upper bounds on the true threshold to within a factor 1.26. The analytic threshold V_1S²/tolerance is 3.0×10¹⁴ eV at 10 kHz.

## 4. Honest negatives and remaining uncertainty

* The first-order "37 eV" and the v5.6 grid values were both uncontrolled. Renormalized values (22–349 eV) are controlled but scheme-dependent through λ. Only the exclusion is scheme-independent.
* The level-to-state assignment is ambiguous when the mode hybridizes with 1S. The tuning test therefore uses the most generous measure: the distance from each E_n to the nearest coupled level.
* The results rest on the vertex at the nucleus, which makes the mode see the full Coulomb singularity. A mode attached elsewhere, or co-moving with the electron, is a different model (**UNVERIFIED**, not calculated).
* The Albeverio et al. (1983) body and the Jackiw and Albeverio et al. (1988) texts were not read.

## 5. Remaining weak points of v5.6 a hostile referee would still hit (ranked)

1. **What the minimum-phase |H| < 1 does to the flux.** The bounds assume the release kernel multiplies absolute ionization and attenuation cross sections by |H|². The paper does not say where the missing oscillator strength goes, or whether a universal suppression at keV is compatible with the Thomas–Reiche–Kuhn sum rule and Kramers–Kronig for the atomic form factor. This is the foundation of every zs bound.
2. **Circularity of the reference cross sections.** Gas-monitor ion yields use tabulated photoionization cross sections, and the silicon comparison uses XERT/FFAST theory vs measurement. If any table is partly empirical, a universal suppression would already be absorbed. The provenance of each cross section (ab initio vs fitted to data) is not documented.
3. **The energy variable and kernel are chosen, not derived.** The bounds scale as 1/E′, and the paper picks the kinetic energy with an exponential minimum-phase kernel. A referee will ask why not the photon energy or another kernel. The scaling is stated, but the choice is not justified physically.
4. **Attoclock 10.3 as bound.** It assumes a direct transfer to the laser-referenced offset. Attoclock interpretation (Coulomb, nondipole and model dependence in Sainadh 2019) is contested, and the bound is labelled a sensitivity bound but still features prominently.
5. **Nondipole retardation is unquantified** at exactly the keV energies of the proposed streaking test. It is a direct confound for the positive proposal.
6. **Feasibility of the proposed all-pass test.** It needs atomic delays modelled to ~10 zs at keV, and identifiability is basis-dependent (6–100 zs). No demonstrated theory achieves this.
7. **Hamiltonian classes not tested.** A non-nuclear vertex, form factors, several modes, relativistic, field-dependent and nonlocal couplings. The "no successful realization is known" statement is fair, but the list is short.
8. **Statistical thresholds are model-dependent** (the Monte Carlo calibration is for one null model).
9. **The Margolus–Levitin identification ⟨H − E₀⟩ = hν is assumed.**
10. **Sourcing gaps.** Kato's uncertainty budget is paywalled; the Krumrey statement is a calibration-service claim, not a comparison; Albeverio 1983 is unread.
11. **Weak motivation.** The H₂ residual is 1.3σ.
