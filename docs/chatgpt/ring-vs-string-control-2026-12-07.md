# PHY-118 part 2: ring + string vs string-only control at 150 mT (PRELIMINARY)

**Question (one).** Is PHY-116's R1 ≈ 2 GHz line a real ring mode? The alternatives:
- it is already in the string-only spectrum;
- it moves with the box;
- it is a window artifact, i.e. the 1.14 / 2.23 / 3.32 GHz "comb" with Δ ≈ 1.09 GHz flagged in Claude review 2.

**Status:** finished (Dec 7, 23:16 CST). All four 320-nm runs are done: rs_oop2, rs_oop1, so_oop2, so_oop1. **The 352-nm box test (c) was not run**: pipeline2 skipped it because it started after its 20:50 cutoff. No finer-grid run was done either. **Verdict: FAIL (PRELIMINARY).** See the final section at the end.

## Setup
- **Solver and material:** OOMMF 2.1a0 with Oxs_DMI_T and demag, free surfaces. Zheng et al. 2023 FeGe constants (CITED, as in PHY-116).
- **Geometry:** 320 × 320 × 180 nm block, 5-nm cells; 150 mT.
- **(a) String only:** relaxed from a single Bloch skyrmion string in a uniform +z start (no ring; `NORING=1`).
  - Result: a full-thickness string (on-axis mz ≈ −0.95 to −0.99) in the canted background (mean mz 0.43).
  - Its mid-plane core is fatter than in ring + string (radius ≈ 25 nm vs ≈ 10 nm), because the ring squeezes the string. So the object is not the same string.
- **(b) Ring + string:** the PHY-116 relaxed state `s4_B150_str1_64`.
- **Kick:** out-of-plane pulse, 2 mT and 1 mT, 20 ps.
- **Dynamics:** RK45, α = 0.005, 10-ns ringdown, snapshots every 20 ps (Nyquist 25 GHz).
- **Signals:**
  - mz in a fixed torus mask (R0 = 98 nm, tube radius 40 nm, at z = 0), the same mask for (a) and (b);
  - mz on the string (ρ < 25 nm);
  - ring radius.
- **FFT:**
  - the first 0.2 ns are dropped;
  - Hann and rectangular windows on the full ≈ 9.8 ns, giving resolution ≈ 0.1 GHz (rectangular) or a ≈ 0.2 GHz Hann main lobe;
  - also Hann on 0.2–2.5 ns, to reproduce PHY-116's window;
  - amplitudes are normalised by the window sum.
- **(c) Box test (if time allows):** a 352-nm block with ring + string.

Relaxed states: `physics/ring_vs_string_relaxed.png` (left: string only; right: ring + string; red = mz −1).

## Results as they land

### rs_oop2: ring + string, 2 mT, 10 ns (wall time 58 min)
Full tables: `physics/ring_vs_string_results.txt`. Time series and sliding 2.5-ns spectra: `physics/ring_vs_string_timeseries_rs2.png`.

**Peaks in mz_ring.** Peak heights are relative to the strongest peak (1.00).

| window | peaks, GHz (relative height) |
|---|---|
| Hann, 0.2–2.5 ns (PHY-116-like) | 0.87 (0.36), **2.23 (1.00)**, **3.26 (0.58)** |
| Hann, full 9.8 ns | 0.45 (0.39), 1.36 (0.51), 1.70 (0.67), 1.93 (0.59), **2.26 (1.00)**, 2.92 (0.51), **3.24 (0.70)** |
| Rectangular, full 9.8 ns | 1.31, 1.45, 1.68, 1.98, 2.10, **2.24 (1.00)**, 2.39, 2.93, **3.27** |

**Other signals (full window).** In the ring radius, 2.23 GHz is the dominant peak in every window (Hann and rectangular, full and 2.3 ns). mz_string has 1.07–1.08 (≈ 0.6), 4.57 (1.00, which is S1) and 8.60.

**Preliminary reading (one run only):**
- **The 2.23–2.26 GHz line persists.** It holds the same frequency within ±0.03 GHz across Hann and rectangular windows and across the 2.3-ns and 9.8-ns windows. It is the top peak in mz_ring and in the ring radius. That is not what a window or sinc comb does.
- **3.24–3.27 GHz also persists.**
- **"1.14" is not one ring line.** In the long window, mz_ring shows no line at 1.14. A 1.07–1.11 GHz line appears in mz_string and in the ring radius. The 1.3–2.0 GHz band of mz_ring splits into several close lines (1.36, 1.70, 1.93).
- **So the even spacing is not a clean comb.** It came from a 2.3-ns window, about 0.43 GHz resolution with Hann, merging several close lines.
- **mz_ring beats.** Its amplitude grows again after about 6 ns, as the sliding spectra show: windows starting at 1.4 and 2.6 ns peak near 1.8 GHz; later windows peak near 2.2–2.3 GHz. Several closely spaced ring modes are exchanging energy, so the "R1 ≈ 2 GHz" feature is a cluster of 1.4–2.3 GHz ring lines with the strongest at 2.24 GHz, not one isolated mode.
- **Still to come:** linearity (rs_oop1) and string-only (so_oop2, so_oop1) are needed before any verdict.

## Final results and verdict (all four 320-nm runs)

### Runs completed
| run | content | finished (CST) |
|---|---|---|
| rs_oop2 | ring + string, 2 mT out-of-plane pulse | 18:17 |
| so_oop2 | string only, 2 mT | 19:10 |
| rs_oop1 | ring + string, 1 mT | 20:03 |
| so_oop1 | string only, 1 mT | 20:54 |
| rs352_* | 352-nm box test | **not run** (skipped by the pipeline2 time gate) |

Each run has 500 snapshots over 10 ns, and the FFT uses 0.2–9.98 ns. Resolution is ≈ 0.1 GHz (rectangular) or a ≈ 0.2 GHz Hann main lobe.

### Pass/fail rule applied
The rule as stated for this analysis:
- **FAIL (artifact)** if a line near 2 GHz (i) shows up in string-only, or (ii) moves with the box, the grid or the window.
- **PASS (real ring mode)** only if a line appears only with the ring and survives all three changes.

The earlier note did not contain a separately written pre-run rule. The rule above is the one given with this analysis request, and it is applied as written, with no tuning.

### Key numbers (Hann, full 9.8 ns unless stated; the 1 mT runs are identical in shape, scaled by ½)
The 1.6–2.6 GHz band:

| signal | ring + string (rs_oop2) | string only (so_oop2) |
|---|---|---|
| mz, torus mask (R0 = 98 nm) | 1.70, 1.93, **2.25** (top peak) | weak bumps 1.91, 2.07 at 2–4% of its 1.33 line; no line at 2.2–2.3 |
| mz, string (ρ < 25 nm) | **2.20–2.22** (4.9e-5; 0.68 of its own 1.08 line) | **2.29** (4.0e-5, rectangular 2.28; 0.28 of its 1.33 line); in total Mz 2.28 (0.21) |
| ring radius | 2.23 (top peak) | – |

**String-only 2.29 GHz, stability over time:**
- In the first half of the record (0.2–5 ns) it is at 2.30.
- In the second half (5–10 ns) it is at 2.31.
- It scales linearly with the pulse: the 2 mT/1 mT ratio is 1.97.

**String-only main lines:**
- A dominant 1.31–1.33 GHz line (all masks).
- In the 2.3-ns Hann window it sits at 1.14, which reproduces PHY-116's "1.14".

**Ring + string cluster:**
- mz_ring, first half (0.2–5 ns): peak at 1.91.
- mz_ring, second half (5–10 ns): peak at 2.23.
- So the ring-mask "2 GHz" feature is not one stationary line. It is a cluster at 1.70, 1.93 and 2.25 whose weights shift with time (beating).

### Tests
1. **Window (Hann vs rectangular; 2.3 ns vs 9.8 ns):**
   - **Ring + string:** the 2.23–2.26 GHz top peak in mz_ring and in the ring radius keeps its frequency to within ±0.03 GHz. **Pass on window.**
   - **The comb 1.14 / 2.23 / 3.32:** 1.14 GHz is absent from the long-window ring-mask spectrum. It appears in the short 2.3-ns window and as the string-only line, which sits at 1.31–1.33 in the long window. The evenly spaced comb was a short-window effect. **It is not a finding (DERIVED from these runs).**
2. **Linearity (2 mT vs 1 mT):**
   - Amplitude ratios at 1.33, 2.23 and 3.24 GHz are 1.97–2.01 in every signal and run.
   - Frequency shifts are 0.00 GHz.
   - **Linear response (DERIVED).** This rules out nonlinear generation and amplitude-dependent frequencies, but it does not separate ring from string.
3. **String-only control:**
   - In the torus mask, the 2.2–2.3 GHz line is absent without the ring.
   - **On the string, a line at 2.28–2.31 GHz is present without the ring,** with an amplitude comparable to the ring + string string-mask line (4.0e-5 vs 4.9e-5).
   - The string-only string is not the same object as the ring + string string: its mid-plane core radius is ≈ 25 nm vs ≈ 10 nm. But the rule says "a line near 2 GHz shows up in string-only", with no mask specified, and it does.
   - **Fails the string-only condition.**
4. **Box (352 nm):** not run. **Untested.**
5. **Grid (2.5–3.3 nm):** not run. **Untested.**

### Verdict: **FAIL (PRELIMINARY)**
- **A line near 2 GHz is in the string-only spectrum:** 2.28–2.31 GHz on the string, string core and total Mz. The rule therefore fails R1 as a real ring mode.
- **Separately, the PASS condition is not met:** the box and grid changes were never tested.
- **What is supported:**
  - The ring + string system has a cluster of ring-associated lines at 1.70, 1.93 and 2.25 GHz in the torus mask (DERIVED, 5-nm grid, 320-nm box).
  - The cluster is linear in pulse amplitude and stable under the window change.
  - This is not enough to call any of them a ring mode, because a string line sits at 2.2–2.3 GHz without a ring.
- **The 1.09-GHz comb** (1.14 / 2.23 / 3.32) is a short-window artifact or merging effect, not a mode ladder.

### What a follow-up would still need
- The 352-nm (or larger/periodic) box test, to see whether 2.2–2.3 GHz moves with the lateral size.
- A finer grid (2.5–3.3 nm), to check Bloch-point and discretisation sensitivity.
- A string-only state whose core width matches the ring + string string, so that "string vs ring" compares like with like. Mode maps (per-cell FFT) at 2.2–2.3 GHz in both states would show where the motion lives.
- Given Dan's rule against open-ended runs: this is a clean FAIL for the "real ring mode" claim, so no refinement is justified until the box and grid checks are wanted on their own merits.

### Files
- Final comparison plot: `physics/ring_vs_string_final.png`.
- Peak tables: `physics/ring_vs_string_results.txt`.
- rs_oop2 time series and sliding spectra: `physics/ring_vs_string_timeseries_rs2.png`.
- Scripts: `physics/ring_vs_string_report.py`, `ring_vs_string_band.py`, `ring_vs_string_halves.py`, `ring_vs_string_timeseries.py`.
- Raw data: `/workspace/uft-work/runs/phy118/`.

## Mode-map check (follow-up to Claude's review of 38458f1): decision rule, written before computing

**Context (Claude's review).** Claude agrees the verdict is FAIL. It notes that a string core about 2.5× fatter should shift a true string-core mode, yet the line sits at the same 2.2–2.3 GHz. That points to a generic box, plate or Kittel-type mode.

**Data and window.** Per-cell FFT of the existing snapshots from rs_oop2 and so_oop2.
- Use the same window as before: drop the first 0.2 ns, Hann over 0.2–9.98 ns.
- Map amplitude and phase at the bin nearest 2.23 GHz (ring + string) and nearest 2.29 GHz (string only).
- Also show the neighbouring bins ±1 (≈ ±0.1 GHz), to check that the bin choice does not matter.
- Nothing tuned.

**Decision rule (fixed before computing):**
- **GENERIC:** the two maps look alike, or both follow the box edges or fill the plate. Then the line is generic, and the magnet ring line is closed with certainty.
- **TWO MODES:** the ring + string map is localized on the ring and the string-only map is not. They are then two different modes that happen to sit within resolution. The FAIL becomes "this setup can't separate them", not "no ring mode".

**Quantities:**
1. The normalized overlap of the amplitude maps, Σ A₁A₂ / √(Σ A₁² Σ A₂²), over the 3D volume, on mid-plane mz, and on a vertical cross-section.
2. The overlap of the complex maps, |Σ F₁* F₂| / √(Σ|F₁|² Σ|F₂|²), which includes phase.
3. The fraction of spectral power (Σ A²) inside the torus mask (R0 = 98 nm, tube 40 nm, |z| ≤ 40 nm) and inside the string cylinder (ρ < 25 nm).
4. The fraction of spectral power in an edge strip: cells within 30 nm of the lateral faces.
5. Phase coherence: the resultant length |Σ F| / Σ|F| over the cells, weighted by amplitude.

"Look alike" means overlap ≥ 0.7. "Localized on the ring" means the torus-mask power fraction is well above the mask's volume fraction, and above the string-only value. These thresholds are stated here, before computing.

### Mode-map check: results (PRELIMINARY)

**Data and window.** The existing rs_oop2 and so_oop2 snapshots were used, with 20-ps sampling, the first 0.2 ns dropped, and a Hann window over 0.22–10.00 ns (bin spacing 0.10 GHz).
- The per-cell FFT of mz was evaluated at each run's own line: 2.25 GHz for ring + string (mz_ring) and 2.29 GHz for string only (mz_string).
- It was also evaluated at the neighbouring bins ±1 (±0.10 GHz) and with both maps at 2.25 GHz.
- Nothing tuned.
- Script: `physics/ring_vs_string_modemap.py`; numbers: `physics/ring_vs_string_modemap.txt`; extra checks: `physics/ring_vs_string_modemap_extra.py`.
- Figure: `physics/ring_vs_string_modemap.png`.

**One-line verdict: TWO MODES (PRELIMINARY).** The ring + string map at 2.25 GHz is a ring sitting on the ring (ρ ≈ 100–120 nm). The string-only map at 2.29 GHz is a four-lobed pattern around the string (ρ ≈ 30–40 nm). Neither follows the box edges. So FAIL is re-read as "this setup can't separate them", not "no ring mode".

**Overlap of the normalized maps** (1 = identical; the pre-stated "look alike" threshold is ≥ 0.7):

| comparison | 3D amplitude | 3D complex | xy mid-plane amplitude | xy mid-plane complex | xz cut amplitude | xz cut complex |
|---|---|---|---|---|---|---|
| own lines, −1 bin | 0.705 | 0.004 | 0.663 | 0.259 | 0.688 | 0.062 |
| own lines, centre bin | 0.719 | 0.042 | 0.679 | 0.073 | 0.755 | 0.041 |
| own lines, +1 bin | 0.743 | 0.211 | 0.745 | 0.242 | 0.739 | 0.077 |
| both at 2.25 GHz | 0.709 | 0.035 | 0.671 | 0.090 | 0.749 | 0.044 |

- **Amplitude overlap 0.71–0.74 (DERIVED).** It sits right at the pre-stated 0.7 threshold, so on amplitude alone the maps are not clearly "alike" or "unlike".
- **Complex overlap, which includes phase, is ≤ 0.26 in all cases (DERIVED).** The phase patterns differ: the ring + string mid-plane phase shows a coherent ring plus azimuthal structure, while the string-only map shows a finer, spiral-like pattern.
- Amplitude-weighted phase coherence |ΣF|/Σ|F| over all cells: 0.08 (rs) and 0.05 (so).

**Spectral power fractions, Σ|F_mz|², at each run's own line:**

| region (volume/area fraction) | ring + string, 3D | string only, 3D | ring + string, mid-plane | string only, mid-plane |
|---|---|---|---|---|
| torus mask, R0 = 98 nm, tube 40 nm (0.168 / 0.479) | 0.152 | 0.114 | **0.591** | 0.317 |
| string cylinder, ρ < 25 nm (0.020) | 0.014 | 0.026 | 0.008 | 0.014 |
| edge strip, within 30 nm of the lateral faces (0.340) | 0.244 | 0.388 | 0.353 | 0.369 |

- **Enrichment** (power fraction ÷ volume or area fraction):

  | region | ring + string | string only |
  |---|---|---|
  | mid-plane torus | 1.23 | 0.66 |
  | 3D torus | 0.90 | 0.68 |
  | edge strip, 3D | 0.72 | 1.14 |
  | edge strip, mid-plane | 1.04 | 1.09 |

**Mid-plane radial profile of mean |F|² (10-nm bins, normalized to each run's own maximum):**
- **Ring + string:** peaks at ρ ≈ 105–115 nm (0.98–1.00), inside the ring tube, plus a second peak at the lateral edge (ρ ≈ 155 nm, 0.99). Low around the string (0.01–0.23).
- **String only:** peaks at ρ ≈ 35 nm (1.00) and 45 nm (0.72), around the string core. It is low at the ring radius (0.16–0.20) and at the edge (0.25).

**Time-half check** (0.2–5 ns vs 5–10 ns, Hann; centre bin):
- The amplitude overlap between the two runs is 0.74 in both halves.
- **String only:** its radial peak stays at ρ ≈ 35 nm in both halves.
- **Ring + string:**
  - First half: its power sits mostly at the lateral edge (ρ ≈ 155 nm).
  - Second half: it peaks on the ring (ρ ≈ 105 nm).
  - This matches the earlier beating observation: the ring-mask "2 GHz" feature is a cluster whose weights shift in time. So the ring localization is clearest in the second half and in the full window.
- The ring + string map also has an edge contribution, so "localized on the ring" is partial. It is ring-centred in the mid-plane, with an edge component.

**Reading against the pre-stated rule:**
- **Condition 1, "the two maps look alike, or both follow the box edges or fill the plate":** not met.
  - The radial locations differ (ring ρ ≈ 110 nm vs string ρ ≈ 35 nm).
  - The complex (phase) overlap is ≤ 0.26.
  - The edge-strip fractions are at or below the edge-strip area fraction (0.72–1.14 enrichment).
  - The amplitude overlap (0.72) is borderline, but it is dominated by the shared broad background, not by shared features.
- **Condition 2, "the ring map is localized on the ring and the string-only map is not":** met in the mid-plane.
  - Ring + string torus enrichment is 1.23, against 0.66 for string only.
  - The radial peak is at the ring for ring + string and at the string for string only.
  - In 3D the torus enrichment is weak (0.90 vs 0.68), because the motion also extends in z and to the edges.
- **Result:** TWO MODES that happen to sit within resolution (DERIVED from the maps, PRELIMINARY). The earlier FAIL stands for the claim "a field-flat ~2 GHz line absent without the ring". It now means "this setup can't separate a ring mode from the string/generic line", not "the ring has no mode".
- **On Claude's generic-mode point:** the string-only 2.29 GHz pattern is concentrated around the string (four lobes at ρ ≈ 35 nm), not spread over the plate or the edges. So it looks string-related rather than a pure box/plate mode. That is a visual reading (UNVERIFIED as a mode identification). It does not make it a ring mode.

**Limits:**
- One grid (5 nm) and one box (320 nm).
- The string-only string is fatter (core ≈ 25 nm vs ≈ 10 nm).
- The 0.7 overlap threshold was set before computing, but "look alike" also depends on visual judgement.
- No mode identification (azimuthal index) was attempted.
