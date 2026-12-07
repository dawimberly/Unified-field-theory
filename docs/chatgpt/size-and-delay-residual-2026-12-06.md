# Knot size vs electron size bounds, and delay residuals across targets (PHY-106, 2026-12-06, PRELIMINARY)

Scripts: [`physics/size_bound_check.py`](physics/size_bound_check.py) → `physics/size_bound_check_results.txt`; [`physics/delay_residual_fit.py`](physics/delay_residual_fit.py) + [`physics/delay_residuals.csv`](physics/delay_residuals.csv) → `physics/delay_residual_fit_results.txt`.
Two separate questions. No τ_c paper edit. Labels: CITED / DERIVED / ASSUMED / FITTED / UNVERIFIED.

## Part 1. Is the "knot = electron" size consistent with electron compositeness bounds? **No: it fails by 6.5–8 orders of magnitude.**

**Mapping (DERIVED from PHY-100/101 numbers, ASSUMED identification).** With M_gs (model units) set equal to m_e c², the energy unit is E_u = m_e c²/M_gs, and ħ̃ = ħc/(E_u L_unit) gives
L_unit = ƛ_C · M_gs/ħ̃. The rms size is R = 2.185 L_unit (CITED from repo note barrier-anchor-2026-12-06.md; the brief rounds it to 2.2). M_gs(ħ̃) is the PHY-101 grid-C table, which includes the rotational zero-point energy
(the reviewer used the bare static energy 1.19, which understates M_gs).

| ħ̃ | M_gs | L_unit/ƛ_C | R (m) | R/ƛ_C |
|---|---|---|---|---|
| 0.25 | 1.30 | 5.2 | 4.4×10⁻¹² | 11.4 |
| 0.5 | 1.37 | 2.7 | 2.3×10⁻¹² | 6.0 |
| 1.0 | 1.63 | 1.63 | 1.4×10⁻¹² | 3.6 |
| 1.77 (rigid-rotor limit, E_rot = E_static) | 2.41 | 1.36 | 1.15×10⁻¹² | 3.0 |
| 2.0 | 2.70 | 1.35 | 1.14×10⁻¹² | 2.9 |

So in the rotor regime ħ̃ ≈ 0.25–1.8 the knot is **≈ 3–11 ƛ_C ≈ 1.2–4.4×10⁻¹² m** (the reviewer's 1.5–10 ƛ_C used the static mass; with the rotational energy included the lower end is 3). Reviewer's ħ̃ ≈ 1.19 ƛ_C/L_unit formula reproduced. Because L_unit/ƛ_C = M_gs/ħ̃ has a minimum ≈ 1.35 near ħ̃ ≈ 2 (and grows again at larger ħ̃ since M_gs ∝ ħ̃²), **no ħ̃ gives R below ≈ 2.9 ƛ_C ≈ 1.1×10⁻¹² m** (DERIVED within the rigid-rotor mass mapping, which itself fails for ħ̃ ≳ 1.8).

**Experimental size/compositeness bounds (CITED, fetched this session):**

| Quantity | Value | Source | Caveat |
|---|---|---|---|
| ƛ_C | 3.8615926744×10⁻¹³ m | NIST CODATA (physics.nist.gov/cgi-bin/cuu/Value?ecomwlbar) | – |
| m_e | 0.51099895069 MeV | PDG 2026 (PHY-101) | – |
| ħc | 197.327 MeV fm | DERIVED = ƛ_C·m_e c² from the two values above | – |
| e g−2 size | R_e < 3.2×10⁻¹⁹ m (and constituent mass > 620 GeV) | Fan, Myers, Sukra, Gabrielse, PRL 130, 071801, arXiv:2209.13084 | "generic chiral-symmetry model", uses δ(g/2) = 0.7×10⁻¹² (half the 5.5σ α discrepancy); model-dependent |
| eeee contact scale | Λ⁺_LL > 8.3 TeV, Λ⁻_LL > 10.3 TeV, 95 % CL | PDG 2026 "Scale Limits for Contact Interactions Λ(eeee)" (BOURILKOV 01, RVUE of ALEPH/DELPHI/L3/OPAL, √s = 192–208 GeV) | length ħc/Λ = 2.4×10⁻²⁰ m (8.3 TeV) / 1.9×10⁻²⁰ m (10.3 TeV): a convention-dependent length (g²/4π = 1), not a measured radius |

**Ratios (DERIVED):**
- vs g−2 bound 3.2×10⁻¹⁹ m: R / R_bound = **3.6×10⁶ (ħ̃ = 1.77) to 1.4×10⁷ (ħ̃ = 0.25)**; no ħ̃ gives less than 3.6×10⁶.
- vs contact length ħc/8.3 TeV = 2.4×10⁻²⁰ m: **4.8×10⁷ to 1.9×10⁸**.
- The reviewer's "5+ orders of magnitude" used an older ~10⁻¹⁸ m scale; with the current g−2 and contact numbers it is **6.5–7 orders (g−2) and 7.7–8.3 orders (contact)**. The conclusion stands and is stronger.

**Reading.** The knot as the electron fails on size alone, with no need for e* limits; this is the same independent of the dynamics, since it needs only R ≈ 2.2 L_unit, M_gs = m_e c² and ħ̃ in the range where the rotor treatment is valid. A knot a few Compton wavelengths across has a quantum-fluctuation scale (ħ/Mc ~ ƛ_C) comparable to its own size, so the semiclassical expansion is not controlled there (the reviewer's point; qualitative, UNVERIFIED as a quantitative statement). Escape routes (ASSUMED, untested): the knot is not the electron but a different, much larger object (magnetic hopfion; scales set by materials), or the electron mass is not E_static + zero-point.

## Part 2 (test c). Do attosecond-delay residuals (measured − theory) look like one constant across targets? **Not testable as posed, and what residuals exist are 5–20× larger than τ_c.**

**Key structural caveat (DERIVED, logical).** Every number below is a **relative** delay between two orbitals or atoms (RABBITT with a reference gas, or a streaking/subshell difference). A universal constant τ_c adds the same time to every absolute delay and **cancels exactly in every difference**. These data therefore cannot see a universal τ_c at all. They can only show whether something target-dependent is left after theory is subtracted, and that cannot be separated from incomplete theory (RPAE accuracy is not quantified in these papers). A test of a universal τ_c needs an *absolute* delay measurement; none was found/verified this session (UNVERIFIED that none exists).

**Data (CITED, fetched this session; CSV has every row).** Residual = measured − (calculated Wigner + continuum–continuum or Coulomb-laser term), oriented as (less-bound − more-bound).
- Ar 3p−Ne 2p and Ar 3p−He 1s, RABBITT: 90 eV **15.8 ± 3.4 vs −3.9 → residual +19.7 ± 3.4 as**; **7.9 ± 1.5 vs −0.3 → +8.2 ± 1.5 as**. Low-energy rows (31–37 eV, from Guénot et al. 2014): residuals −3 to +32 as with σ = 12–25 as. Source: Jain et al., Opt. Express 26, 28604 (2018), Tables 1–2 (ETH PDF). Two caveats: the low-energy measured values (52±25, 70±12, 68±15) are identical in the Ar−Ne and Ar−He rows, so they are not independent; and Table 1 lists He 1s τ_CC+W = −7.0 at 90 eV while Table 2 uses −7.5 (I used Table 2's Δτ_calc).
- Xe, 90 eV, RABBITT (Jain et al., Opt. Lett. 43, 4510 (2018), Table 1): 4d₅/₂−4d₃/₂ −4.0 ± 4.1 vs −3.7; 5p−5s +3.6 ± 5.3 vs 2.6; 5p₃/₂−5p₁/₂ +14.5 ± 9.3 vs −0.6 (authors flag this one as a disagreement). The sign of 3.6 was garbled in text extraction and read as +.
- Ar 3s/3p RABBITT sidebands 22/24/26 (Guénot et al., arXiv:1204.4009; theory from Kheifets arXiv:1302.4495 Table I, which quotes Guénot's expt −CC): expt τ_W(3s)−τ_W(3p) = 70, −30, 50 vs RPA 76, 53, 215 (MCHF 45, 10, −5), σ_expt = 50 as. Flipped to 3p−3s: residuals vs RPA +6, +83, +165 as (±50).
- Ne 2p−2s streaking at ~106 eV (Schultze et al. 2010 as quoted in Kheifets 2013): 21 ± 5 as vs calculated 11.9 as (ΔW 8.4 + ΔCLC 3.5; TDSE 10.2 ± 1.3 and ~12 from other groups) → +9.1 ± 5 as.
- Ionization energies (CITED, PDG 2026 table 5.1 from NIST ASD): He 24.5874, Ne 21.5645, Ar 15.7596, Kr 13.9996, Xe 12.1298 eV.

**Dropped (not verified / no usable numbers):** He, Kr, Ne RABBITT delays vs energy from Palatchi et al. 2014 (curves are shifted by hand to match theory, so there is no residual); Jordan et al. PRA 95, 013404 Kr/Xe spin-orbit delays (only two Xe numbers in the text, −9 ± 4 and +33 ± 6 as, theory values only in figures); molecular RABBITT (N₂, CO, CO₂, H₂O): no table with theory-subtracted residuals fetched in time; also the 2010 Ne streaking uncertainty on theory is not given.

**Fits (FITTED, stated 1σ; script output in `physics/delay_residual_fit_results.txt`):**

| Set | n | Constant fit | χ²/dof | Linear in ΔIE | Residual = 0 (what universal τ_c predicts) |
|---|---|---|---|---|---|
| Cross-atom, 90 eV (rows 1–2) | 2 | +10.1 ± 1.4 as | 9.6/1 | a = 42 ± 10 as, b = +3.8 ± 1.2 as/eV (0 dof) | χ² = 63.5/2 |
| Cross-atom, independent rows 1–5 | 5 | +10.5 ± 1.4 as | 13.9/4 | b = +4.2 ± 1.2 as/eV, χ² = 1.1/3 | χ² = 73.9/5 |
| Xe within-atom (3 rows) | 3 | +1.8 ± 3.1 as | 2.3/2 | n/a | χ² = 2.7/3 (consistent with 0) |
| Ar 3p−3s vs RPAE (3 rows) | 3 | +85 ± 29 as | 5.1/2 | n/a | χ² = 13.7/3 |
| All independent rows pooled | 12 | +9.2 ± 1.2 as | 34.9/11 (p = 3×10⁻⁴) | n/a | χ² = 93.5/12 |

**Verdict (PRELIMINARY).**
1. **Consistent with one constant? No.** The pooled constant fit is rejected (χ²/dof = 3.2), and the cross-atom residuals (+8 to +20 as at 90 eV, 5.5–5.8σ each with the quoted errors only) are far from zero, while Xe within-atom residuals are consistent with zero. A pooled "constant" is not even a meaningful prediction of a universal τ_c, which predicts 0 for these differences.
2. **Trend with ionization energy?** Weak hint only: for the cross-atom set the residual rises with the partner's ionization energy difference (slope +4.2 ± 1.2 as/eV, 3.6σ), but the cross-atom rows take only two distinct ΔIE values (Ne vs He partner), so this is a two-group comparison, not a trend; the low-energy rows are not independent; theory uncertainty is unquantified. Not claimed. Orbital-size trends were not tested (no sourced sizes).
3. **Sensitivity.** The smallest 1σ error in the set is 1.5 as; τ_c = 0.35–0.9 as is 0.23–0.60 of that, and in the 90 eV cross-atom rows the residuals are 8–20 as. The data cannot resolve a τ_c of 0.35–0.9 as, and a universal one is invisible in differences. **Honest negative: test (c) neither supports nor rules out a universal τ_c; it only shows that current theory-subtracted *relative* residuals are several to tens of as, ≫ τ_c.**

Caveats: residual uncertainty is the quoted experimental error only (theory error ignored, which makes χ² too large); orientation conventions are mine; values transcribed from text extraction of PDFs (checked against two extractions for Xe); only legal/open sources (arXiv, ETH author PDFs).
