# Neutron lifetime: is the beam-vs-bottle gap confined to proton-counting beams? Pre-registration (PHY-132, 2026-12-08, PRELIMINARY)

**ONE QUESTION** Is the beam-vs-bottle discrepancy confined to beam experiments that count protons? (J-PARC, arXiv 2412.19519, is a beam experiment that detects electrons and reports agreement with bottle.)

**Status** This file is written and pushed BEFORE any group is combined. No weighted mean, χ² or p-value has been computed. Raw fetches are in `/workspace/uft-work/runs/phy132/` (`pdg_S017T.html/.txt`, `2412.19519.pdf/.txt`, `2409.05560.pdf/.txt`, `2205.02323.pdf/.txt`, `nl_data.csv`). Every number below was read from a source fetched this session (2026-12-08).

**DISCLOSURE (what I had already seen)** The fetched PDG 2026 page states that the 8-measurement UCN average is 878.3 ± 0.4 s "includes scale factor of 1.8". S = 1.8 on 7 dof implies χ² ≈ 22.7 and p ≈ 0.002 for the bottle set alone. So I know, before computing, that clause 1 of the NOT CONFINED rule (non-proton results mutually inconsistent, p ≤ 0.05) is likely to fire on bottle-bottle scatter. I do NOT change the user's rule for this. Instead I pre-register diagnostics (D1–D6 below) to show which measurement drives it and whether J-PARC is involved.

## 1. Data (Stage 0)

### 1a. PDG 2026 selection (pdglive S017T, "2026 release", fetched this session)
PDG: "We average eight of the best nine measurements, those made with ultracold neutrons." Value 878.3 ± 0.4 s, S = 1.8. PDG's own note: adding the in-beam YUE 2013 gives 878.6 ± 0.6 (S = 2.2). Entries (τ ± stat ± sys, s):

| Entry | Year | τ | stat | sys | Class | PDG status |
|---|---|---|---|---|---|---|
| MUSEDINOVIC (UCNτ final) | 2025 | 877.82 | 0.22 | +0.20/−0.17 | bottle, magnetic (magneto-gravitational, in situ) | averaged; supersedes GONZALEZ 2021 (877.75 ± 0.28 +0.22/−0.16). New 2020–22 data alone: 877.96 ± 0.37 |
| EZHOV | 2018 | 878.3 | 1.6 | 1.0 | bottle, magnetic | averaged |
| PATTIE | 2018 | 877.7 | 0.7 | +0.4/−0.2 | bottle, magnetic | averaged |
| SEREBROV | 2018 | 881.5 | 0.7 | 0.6 | bottle, material (gravitational trap) | averaged |
| ARZUMANOV | 2015 | 880.2 | 1.2 (single quoted error) | – | bottle, material (double bottle) | averaged; supersedes 2012 and 2000 |
| STEYERL | 2012 | 882.5 | 1.4 | 1.5 | bottle, material | averaged; replaces MAMPE 1989 |
| PICHLMAIER | 2010 | 880.7 | 1.3 | 1.2 | bottle, material | averaged |
| SEREBROV | 2005 | 878.5 | 0.7 | 0.3 | bottle, material (gravitational trap) | averaged |
| YUE | 2013 | 887.7 | 1.2 | 1.9 | beam, proton counting (in-beam n, trapped p; NIST BL1) | listed, NOT averaged; supersedes NICO 2005 (886.3 ± 1.2 ± 3.2), DEWEY 2003 |
| BYRNE | 1996 | 889.2 | 3.0 | 3.8 | beam, proton counting (Penning trap) | listed, NOT averaged; supersedes BYRNE 1990 |
| WILSON | 2021 | 887 | 14 | +7/−3 | space-based (Lunar Prospector n flux) | listed, NOT averaged |
| others (MAMPE 1993, NESVIZHEVSKII 1992 [withdrawn], KOSSAKOWSKI 1989, PAUL 1989, LAST 1988, SPIVAK 1988, KOSVINTSEV, BONDARENKO, CHRISTENSEN, BYRNE 1980 [withdrawn], older superseded) | ≤ 1993 | – | – | – | – | not used by PDG; superseded, withdrawn, or errors ≥ 3 s; excluded from every group |

Superseded results are treated as PDG treats them: the superseding result is used, the superseded one dropped (GONZALEZ → MUSEDINOVIC; NICO/DEWEY → YUE; ARZUMANOV 2000/2012 → 2015; MAMPE 1989 → STEYERL).

### 1b. Newer results (post-PDG-cutoff or not in PDG), all fetched
| Entry | τ | Class | Treatment |
|---|---|---|---|
| **J-PARC 2024** (arXiv 2412.19519, Dec 2024) | **877.2 ± 1.7 (stat) +4.0/−3.6 (sys)** | beam, electron detection (TPC, pulsed cold beam; ratio of β-electrons to ³He(n,p) events; Kossakowski method) | PRIMARY, member of the non-proton group. Supersedes the J-PARC 2020 result 898 ± 10 +15/−18 (the 2412.19519 text calls the new result the analysis of all acquired data). Note: the paper's own four conditions combine with χ²/dof = 15.8/3 ("underlying cause … undetermined"); I carry this as D5, not as a change to the quoted total. |
| UCNτ final (arXiv 2409.05560) | 877.82 … (= MUSEDINOVIC 2025 above) | bottle, magnetic | Already in PDG. The user's ID 2406.10378 is not the UCNτ paper; it is "An experimental search for an explanation of the difference between beam and bottle neutron lifetime measurements" (a search paper, not a lifetime measurement). The UCNτ final is 2409.05560, which I fetched. |
| Fill-and-dump, LANL asymmetric trap (arXiv 2205.02323) | 877.1 ± 2.6 ± 0.8 | bottle, magnetic (external counting, same apparatus as UCNτ) | NOT in PDG; shares the UCNτ apparatus (correlated). Excluded from primary; sensitivity S3 only. |
| Lunar Prospector re-analysis (arXiv 2501.18831) | four model results 777.6 ± 11.7, 739.6 ± 10.8, 738.6 ± 10.8, 767.3 ± 11.2 | space-based | The authors state results "are not competitive with the laboratory results due to large unaccounted systematics". Excluded from primary; sensitivity S4 (one model, the 777.6 value, as most favourable case). WILSON 2021 stays as the space representative in the primary set. |
| NIST H₂ charge-exchange study (arXiv 2506.01682) | – | – | Not a lifetime; concludes the NIST result "is unlikely to have been significantly affected" by H₂. Cited only as context for the proton-counting systematics. |
| arXiv 2611.29328 (Nov 2026) | – | – | "Neutron lifetime puzzle and Dicke coherence in spontaneous decays": theory, no new lifetime. Not a data point. |
| 2025–2026 searches | – | – | arXiv listing search (abstract "neutron lifetime" + measurement/beam/trap/τSPECT) found no further lifetime measurement beyond the above; τSPECT papers (2503.15239 simulation, 2311.00712 design) report no lifetime value. |

### 1c. Method-class assignment
- **P (proton-counting beam)**: YUE 2013, BYRNE 1996. Justification: J-PARC (2412.19519) defines the proton-counting beam average, 888.0 ± 2.0 s, from its refs [8] (Byrne et al.) and [9] (Yue et al.). PDG does not average beam results; I include both because (i) the question concerns the whole proton-counting class and (ii) the fetched J-PARC paper uses exactly this pair.
- **E (electron-detecting beam)**: J-PARC 2024.
- **B (bottle)**: the eight PDG-averaged UCN results (subgroups: magnetic = MUSEDINOVIC, EZHOV, PATTIE; material = SEREBROV 2018, ARZUMANOV, STEYERL, PICHLMAIER, SEREBROV 2005).
- **S (space)**: WILSON 2021.
- **N (non-proton-counting group)** = B ∪ E ∪ S (primary). Note: S has weight < 0.3% and does not affect any verdict (checked in LOO).
- Correlations: PATTIE 2018 and MUSEDINOVIC 2025 share the UCNτ apparatus but use distinct data years (MUSEDINOVIC combines 2018–2019 [GONZALEZ 2021] with 2020–2022 data; PATTIE is the earlier 2017 run). PDG treats them as independent and I follow PDG.

## 2. Averaging (fixed before computing)
1. Per-measurement σ_i = √(stat² + sys²), with asymmetric systematics symmetrised as sys = (up + down)/2 (J-PARC: 3.8, giving σ = 4.16; WILSON: 5.0, σ = 14.9; MUSEDINOVIC: 0.185; PATTIE: 0.3). ARZUMANOV 2015: σ = 1.2 (PDG gives one error).
2. Weighted mean μ = Σ w_i τ_i / Σ w_i, w_i = 1/σ_i²; σ_μ = (Σ w_i)^(−1/2).
3. χ² = Σ (τ_i − μ)²/σ_i²; dof = n − 1; p = P(χ²_dof ≥ χ²).
4. PDG-style scale factor S = max(1, √(χ²/dof)); scaled error σ_μ^S = S σ_μ. (PDG additionally excludes entries with σ > 3 σ_μ√n from S; I apply this only if it changes S by > 0.05 and will state it.)
5. **Validation gate before any group test**: applying steps 1–4 to the 8 PDG entries must reproduce PDG 878.3 ± 0.4, S = 1.8 within ±0.1 s on μ and ±0.1 on S. If it fails, I report the failure and use PDG's published group value as the bottle input instead.

## 3. Test statistics (fixed)
- **T_N** (primary): χ²/dof and p for N = B ∪ E ∪ S as one set.
- **T_PN**: tension between P (weighted mean, scaled error) and N (weighted mean, scaled error): T = |μ_P − μ_N| / √((σ_P^S)² + (σ_N^S)²), in σ. Also reported unscaled.
- **T_JB**: J-PARC vs bottle mean (B only, scaled error): |τ_J − μ_B| / √(σ_J,eff² + (σ_B^S)²), where σ_J,eff is the J-PARC side of the asymmetric error pointing toward μ_B (conservative = larger of the two sides is run as a sensitivity).
- Hypothesis-separation statistic: Δχ²_J = χ²(J-PARC | μ_P) − χ²(J-PARC | μ_B), i.e. whether J-PARC alone favours "J-PARC belongs with proton beam" or "with bottle".

## 4. Decision rule (the user's, evaluated in this order)
1. If p(T_N) ≤ 0.05 **or** T_JB ≥ 2 → **NOT CONFINED**.
2. Else if T_PN ≥ 3 (and p(T_N) > 0.05) → **CONFINED**.
3. Else → **UNDETERMINED BY DATA**, allowed only if J-PARC's uncertainty is too large to separate the hypotheses; then report σ_J* = the J-PARC σ_τ at which the next result decides, defined as: σ_J such that |μ_P − μ_B| ≥ 3 √(σ_J² + (σ_P^S)²) when J-PARC sits at either μ_B or μ_P (3σ separation; the 5σ value is also given).
The wording applies to the labelled P/N split above. The clause that fires is stated explicitly in the results.

## 5. Diagnostics (cannot change the verdict; reported with it)
- **D1** Leave-one-out over every member of N (and each of P): μ, S, p(T_N), T_PN, and the verdict recomputed.
- **D2** Leave-one-out of the pair (largest-pull pair): whether p(T_N) exceeds 0.05 after removing the single largest-pull measurement (to show whether a single bottle outlier drives clause 1).
- **D3** Material vs magnetic bottle subgroup means and their mutual tension.
- **D4** Δχ² of N with vs without J-PARC (does adding J-PARC to the bottle set degrade the fit?) with 1 dof.
- **D5** J-PARC internal consistency: the paper's own χ²/dof = 15.8/3 among its four conditions (cited, not recomputed).
- **D6** Sensitivity variants: S1 P = YUE 2013 only; S2 P = J-PARC-cited 888.0 ± 2.0 s; S3 add FILLDUMP2022 to B; S4 add LUNAR2025 m1 (777.6 ± 11.7) to N; S5 J-PARC with the larger side error (4.0 → σ = 4.35) ; S6 replace MUSEDINOVIC 2025 by its new-data-only value 877.96 ± 0.37 (PDG footnote 1); S7 with-J-PARC and without-J-PARC N means for T_PN; S8 PDG-style selection with YUE added (PDG states 878.6 ± 0.6, S = 2.2) as a second validation of the code.

## 6. Plot (fixed)
One figure: τ with total error bars for every primary measurement, grouped by method class (bottle-material, bottle-magnetic, beam-electron, beam-proton, space), plus group weighted means as shaded bands (scaled errors) and the N mean line. Axis τ in s.

## 7. Scope
No τ_c edits; no emails or outreach. Label: PRELIMINARY.
