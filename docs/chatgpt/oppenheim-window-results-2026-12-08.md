FAIL for the primary version (B1, the relativistic scalar channel under full positivity): the newest interferometry closes its window by about 0.5 orders of magnitude. PASS for B2 (transverse positivity), A2 (discrete) with direct on-Earth ceilings, and A3 (non-local continuous). PRELIMINARY.

# PHY-130 results: decoherence–diffusion window for postquantum classical gravity (2026-12-08, PRELIMINARY)

- Pre-registration: [oppenheim-window-prereg-2026-12-08.md](oppenheim-window-prereg-2026-12-08.md) (`97a8ed6`)
- Script: [physics/oppenheim_window.py](physics/oppenheim_window.py)
- Plot: [physics/oppenheim_window_2026-12-08.png](physics/oppenheim_window_2026-12-08.png)
- Raw sources and results.json are in `/workspace/uft-work/runs/phy130/` (not committed).

## What this run is

This is an independent reproduction of three earlier comparisons:
- OSSW23 (arXiv:2203.01982)
- Janse et al. 2024 (J24, arXiv:2403.08912)
- Oppenheim and Sajjad 2026 (OS26, arXiv:2605.05375)

It adds one new input, the 2026 sodium-cluster interference result, which none of them used: Pedalino et al., Nature 649, 866 (P26, arXiv:2507.21211).

## Trade-off used (CITED)

- **OSSW23 Eq (23):** D1 D0⁻¹ D1† ⪯ 2 D2. In their normalisation this reduces to D2 D0 ≥ 1. A long coherence time (small D0) forces large diffusion D2.
- **OS26 Eqs (100)–(102):** the trade-off becomes D·C = 1/2 for the tensor channel and D·C ≥ 25/18 for the scalar channel.
- **Coherence floor (OP25, arXiv:2511.10738, footnote 1):** τ = D2 c³ V / (2 G² N^{2/3} M²).

## New input (P26)

| Quantity | Value | Label |
|---|---|---|
| Mean mass M | 172 kDa = 2.86e-22 kg | CITED |
| N | 7.48e3 Na atoms | DERIVED |
| Particle size | ≈ 8 nm | CITED |
| Delocalisation | grating period 133 nm | CITED |
| Grating spacing L | 0.983 m | CITED |
| Velocity v | ≈ 160 m/s | CITED |
| Superposition time τ = 2L/v | 12.3 ms | DERIVED |

It passes the qualifying rule because Δx (133 nm) is larger than the particle size (8 nm).

## Results: log10(ceiling / floor), where a positive number means the window is open

| Version | Ceiling | Floor | Margin (orders) | Verdict |
|---|---|---|---|---|
| **B1 scalar, full positivity (primary)** | 1.3e-66 (LVK via OS26) | 4.3e-66 (P26, anchored to OP25's 1e-71) | **−0.5** | **FAIL** |
| B1 (reproduction) | 1.3e-66 | 1e-71 (OP25 fullerene) | +5.1 | PASS (matches OS26's 5.1) |
| B1, printed-formula floor | 1.3e-66 | 5.4e-68 | +1.4 | UNVERIFIED (see below) |
| B2 scalar, transverse positivity only | 1.0e-55 (LISA Pathfinder) | 4.3e-66 | +10.4 | PASS |
| B3 tensor (comparison only) | 3.3e-67 (LVK uniform prior) | 4.3e-66 | −1.1 | FAIL |
| A2 ultra-local discrete, (l_P³/m_P) D2 [kg s] | 3.0e-16 (Gisler '22, direct) | 3.5e-24 (P26) | +7.9 | PASS |
| A2 with the atom-interferometer ceiling | 2.4e-26 (Asenbaum '17, differential) | 3.5e-24 | −2.2 | FAIL |
| A3 non-local continuous (DP), l_P² D2 [kg² s m⁻¹] | 3.0e-24 (Gisler) | 4.9e-38 (P26) | +13.8 | PASS |
| A3 with the atom-interferometer ceiling | 2.4e-34 (Asenbaum) | 4.9e-38 | +3.7 | PASS |
| A1 ultra-local continuous | 3.0e-56 (Gisler) | 1.2e-22 (P26) | −33.6 | FAIL (already ruled out by OSSW23) |

### Reproduction checks

- **A versions:** with OSSW23's inputs I recover their windows: A2 1e-1 ≥ · ≥ 1e-25; A3 1e-9 ≥ · ≥ 2e-41, against their quoted 1e-40.
- **B, ratio method:** the 1e-71 to 1.3e-66 window (+5.1 orders) is recovered when OS26's numbers are used as given.
- **B, printed formula:** OP25's printed formula with OP25's own inputs gives 1.3e-73, not the quoted 1e-71. That is 2.1 orders off, probably a convention factor; (4π)² ≈ 158 would account for most of it (ASSUMED, not verified).
- **Consequence:** following the prereg, the absolute printed-formula floor is UNVERIFIED. The primary floor uses the convention-free ratio, which raises the floor by a factor of 4.3e5 (5.6 orders), anchored to the published 1e-71.

## Key numbers

- **New P26 floor:** 4.3e-66 (dimensionless D2), up 5.6 orders from 1e-71. The gain comes from:
  - M² (×6.2e4)
  - N^{2/3} (×6.7)
  - the smaller volume d³ (×8.4)
  - partly cancelled by the shorter τ (×0.12)
- **B1 margin:** −0.5 orders, i.e. closed by a factor of about 3. This is smaller than both the 2.1-order normalisation discrepancy above and OS26's own "preliminary" caveat (a linearised, Markovian treatment), so the B1 FAIL is marginal.
- **The window stays open in:**
  - B2, if only transverse positivity is required: +10.4 orders
  - A2, discrete Newtonian kernel with direct Earth-based ceilings: +7.9 orders
  - A3, non-local DP kernel: +13.8 orders, or +3.7 even with the atom-interferometer ceiling

## Model dependence

- The answer flips with theory version, as the table shows.
- It also flips with whether differential measurements (atom interferometry, LISA Pathfinder) are accepted as ceilings. J24 questions this, and OS26 uses LISA Pathfinder for B2.
- **Not verified:** OP25 takes τ = 0.1 s for the Gerlich 2011 molecules, carried over from OSSW23's fullerene estimate. I did not fetch Gerlich 2011, so I cannot check that value. A shorter true τ would raise the anchored ratio and close B1 further.
- **Penington's argument:** an LHC-based floor of D ≳ 1e-64 against an LVK ceiling of 1e-68, as reported in OP25, would close the tensor window by about 4 orders. The authors dispute that it applies, so it is not used here.

## What would close the remaining windows

- **B2 and A3:** need ceilings near the floors. B2 needs about 10 orders lower Newtonian-potential noise than LISA Pathfinder at the same mass scale. A3 needs about 4 more orders of direct (not differential) acceleration-noise improvement beyond atom interferometry. Alternatively, raise the floor with longer coherence at high mass: P26's proposed slowdown to about 25 m/s (≈ 6× longer τ) and the MDa regime (≈ 30× M²) would give roughly 2–3 more orders.
- **A2:** an accepted direct ceiling at the atom-interferometer level, or a P26-style floor raised by 8 orders.
- **B1:** settling the floor normalisation (the 2.1-order discrepancy) and whether the LVK-to-scalar ratio bound applies, since it currently closes by only 0.5 orders.

## Meaning

The newest matter-wave data (2026) squeezes Oppenheim's most complete formulation, the full-positivity scalar channel, to marginally closed (PRELIMINARY). The theory still survives in its transverse-positivity scalar version and in the Newtonian-limit discrete and DP kernels. So classical gravity is not ruled out as a whole; the window is now version-dependent and narrow where it is best defined.

PRELIMINARY. No tuning after results.
