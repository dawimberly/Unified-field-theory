# Is the knot a neutral (neutrino-like) particle? (PHY-94, 2026-12-06)

Script [`physics/neutral_knot.py`](physics/neutral_knot.py), results [`physics/neutral_knot_results.txt`](physics/neutral_knot_results.txt), sources [`physics/neutral_knot_inputs_2026-12-06.txt`](physics/neutral_knot_inputs_2026-12-06.txt).
Follows PHY-91 to PHY-93 (3882281): zero net emergent charge, zero dipole, nonzero toroidal moment T.

**Verdict: FAIL (inconsistent with the bounds as identified; scale unconstrained).** The only sourced quantities are upper limits, not values, so none fixes the scale. With the natural identification (the emergent photon is the real one, α_q = α) the predicted anapole is about 10³¹–10³² times the bound.

## Sources (fetched this session, 2026-12-06)
- **CITED, KATRIN** arXiv:2406.13516 (Science 388, 180 (2025)): m_ν² = −0.14 (+0.13/−0.15) eV², **m_ν < 0.45 eV (90 % CL)**, effective electron-antineutrino mass, direct. Cosmological bounds were not fetched, so they are dropped.
- **CITED, Giunti & Studenikin** arXiv:0812.3646v5: a diagonal Majorana neutrino has only an anapole form factor; ν_e charge radius **−1.3×10⁻³² cm² < ⟨r²⟩ < 3.32×10⁻³² cm²** (Eq. 102); SM massless-Dirac relation **a = ⟨r²⟩/6** (Eq. 105, "in general model dependent"; arXiv:2102.05468 uses the opposite sign); the anapole couples as σ·curl B (Eq. 104). The compilation is older; later and tighter limits were not fetched (UNVERIFIED). A bound specific to a Majorana anapole (axial radius) was not fetched.
- Toroidal-moment definition: Wikipedia "Toroidal moment" (Gaussian form, as PHY-92); CODATA 2022 values as before.
- **Bridge (ASSUMED, O(1) factor UNVERIFIED):** T = e c a, between the SI toroidal moment T (A m³) and the anapole form factor a (m²). Then |a| < 3.32×10⁻³²/6 cm² = 5.5×10⁻³³ cm² gives **|T| < 2.7×10⁻⁴⁷ A m³**.

## Prediction (DERIVED given ASSUMED I1, I2 of PHY-91, knot rest energy = m_ν c², q = e√(α_q/α))
Committed: |T_code| = 48.65 (grid C), 51.45 (Richardson, PHY-92); E_norm = 1.2097. L₀ = [E_norm/(32π NORM α_q)]·ħ/(m c), T_phys = c q L₀²|T_code|/(8π α_q) ∝ α_q^(−5/2).
| α_q | L₀ at 0.45 eV | \|T\| (A m³) | \|T\| / bound |
|---|---|---|---|
| α (7.3×10⁻³) | 0.32 mm | 1.3×10⁻¹⁵ | 5×10³¹ |
| 0.1 | 24 µm | 1.9×10⁻¹⁸ | 7×10²⁸ |
| 1 | 2.4 µm | 6.0×10⁻²¹ | 2×10²⁶ |
| 4π | 0.19 µm | 1.1×10⁻²³ | 4×10²³ |
| 3.5×10¹⁰ (needed) | 7×10⁻¹⁷ m | = bound | 1 |
- The bound mass 0.45 eV gives the **smallest** T for allowed masses (T ∝ m⁻²); lighter neutrinos are worse (10³³ at 0.1 eV, illustrative, not sourced).
- To satisfy the bound one needs α_q ≈ 3.5×10¹⁰ (q ≈ 2×10⁶ e) and a knot of size ~10⁻¹⁷ m, 10⁻¹⁰ of its own ħ/(mc). That is not a sensible regime. The bound therefore does constrain the free parameter, but only by excluding all reasonable values.
- The count is unchanged: unknowns E₀, L₀, q; equations mass (only an upper limit here) and field energy. Bounds are inequalities, not equations: **no scale is fixed** and α does not emerge.

## Implication for the paper's delay link (2 lines)
A neutral knot has no electron charge or photoemission coupling, so it cannot be the electron's release mechanism: the link to the electron τ_c (0.35–0.9 as) data is cut, not supported. It would need a separate (unspecified) coupling to the photoelectron.

## Pass/fail
Fail: inconsistent (by about 31 orders of magnitude at α_q = α) and unconstrained otherwise. Caveats: the bridge T = e c a and the identification of the emergent EM with the real one are ASSUMED, the SM relation a = r²/6 is model dependent, and ν_e charge-radius limits are from an older compilation. Even a 10³ error in these cannot close a 10³¹ gap.

**Labels:** CITED: KATRIN, Giunti–Studenikin bounds and relation, CODATA, Wikipedia T definition. DERIVED: the L₀, T family and ratios. ASSUMED: knot energy = m_ν c², I1, I2, T = e c a, q mapping. FITTED: none new. UNVERIFIED: later tighter bounds, Majorana-specific anapole limit, the O(1) in the bridge. No outreach.
