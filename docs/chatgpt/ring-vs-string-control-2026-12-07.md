# PHY-118 part 2: ring + string vs string-only control at 150 mT (PRELIMINARY)

**Question (one).** Is PHY-116's R1 ≈ 2 GHz line a real ring mode? The alternatives:
- it is already in the string-only spectrum;
- it moves with the box;
- it is a window artifact, i.e. the 1.14 / 2.23 / 3.32 GHz "comb" with Δ ≈ 1.09 GHz flagged in Claude review 2.

**Status:** runs in progress; results are added below as each run lands. Done so far: rs_oop2.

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
