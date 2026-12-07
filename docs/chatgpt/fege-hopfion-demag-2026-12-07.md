# PHY-116: FeGe hopfion ring with demag, thick free-surface slab, 100–200 mT (PRELIMINARY)

> **Erratum 2026-12-07 (Claude review 2):** "S1 FITTED" → two-point extrapolation. "Field-flat" R1 → field dependence not resolved (0.23 GHz shift vs 0.4–0.67 GHz resolution). The masked Hopf integral is not a topological invariant with free surfaces. The 1.14/2.23/3.32 GHz equal spacing (Δ ≈ 1.09 GHz) is flagged as a possible window/sinc artifact (tested in PHY-118). The object changed between PHY-114/115/116. See [claude-review-2-errata-2026-12-07.md](claude-review-2-errata-2026-12-07.md).

Goal of the whole task: breathing-line frequencies (and the B1/B2 splitting from PHY-115, 8dc62d2) of a FeGe hopfion ring under realistic conditions. Staged run, approved by Dan ("do it as you think is best").

## Stage 1: can a Q = 1 hopfion be relaxed and stay stable in that setup?

**Verdict (PRELIMINARY): no, not as a clean isolated Q = 1 hopfion.**
- With free surfaces, demag and 100–200 mT in a 180-nm-thick slab, the isolated hopfion ring does survive as a closed mid-plane ring.
- But it nucleates two Bloch-point-terminated skyrmion-string fragments on its axis, above and below the mid-plane. The Hopf integral then drops from 0.89 (initial ansatz, same grid) to 0.33–0.43, which is not quantized.
- The variant with Zheng's ansatz sign (as transcribed into OOMMF) collapses at all fields into a small central toron-like object (Q ≈ 0). That transcription is UNVERIFIED.
- **Zheng's observed motif is stable at 150 and 200 mT:** a ring threaded by one through-going skyrmion string. It is a closed ring of radius ≈ 98 nm (diameter ≈ 195 nm) around a full-thickness string.
- In that motif the Hopf integral is ill-defined because the string ends on the surfaces. The integral reads −0.43 and is not a valid charge check.
- With 3 strings at r = L_D, the ring opens on one side in this 320-nm box, which is too cramped.
- **Recommendation:** do the stage-2 spectrum on ring + 1 string (the experimentally observed object), not on an isolated Q = 1 hopfion.

### Solver (ASSUMED setup, validated code)
- **Solver:** OOMMF 2.1a0 from conda-forge, installed on the box CPU in about 2 min with micromamba under /workspace/uft-work/tools. Its bundled extensions include **Oxs_DMI_T** (bulk/T-class DMI).
- **Energy terms:** Oxs_UniformExchange + Oxs_DMI_T + Oxs_Demag (full Newell demag, open boundaries) + Oxs_FixedZeeman.
- **Minimizer:** Oxs_CGEvolve, run until max |m×H×m| < 1 A/m. Single thread.
- This beats the home-grown option, so no custom demag kernel was written.
- **Constants (CITED, re-fetched this session 2026-12-07 ~13:55 CST):** A = 4.75 pJ/m, D = 0.853 mJ/m², Ms = 384 kA/m. Source: Zheng et al., Nature 623, 718 (2023), https://pmc.ncbi.nlm.nih.gov/articles/PMC10665190/
- **Supplementary Mumax scripts:** fetched from https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06658-5/MediaObjects/41586_2023_6658_MOESM2_ESM.zip
- **Zheng geometry and fields (CITED):**
  - 180-nm plates (1 µm × 1 µm), and a 0.5 µm × 180 nm disk in simulation.
  - Meshes 256×256×64 and 400×400×72.
  - A 7.5-nm DMI-free FIB-damaged skin layer. It is crucial for *nucleation*.
  - Rings always surround skyrmion strings, and their size is "limited only by the geometry of the sample".
  - The 6-string ring collapses above ~190 mT and loses its shape below ~50 mT.
  - Script 1 field sequence: 250 → 150 → −50 → 150 → 200 → 250 mT.
  - Script 3 torus ansatz: tube radius L_D/2, ring radius 1.5 L_D.
- **Geometry here (ASSUMED):**
  - Free-surface prism 320 × 320 × 180 nm, i.e. Zheng's thickness. The lateral size is reduced from 1 µm for cost.
  - Fine cells 5 nm (64×64×36). Coarse cells 8×8×10 nm (40×40×18).
  - Initial state: Zheng Script-3 torus (R0 = 35 nm, R1 = 105 nm) in a uniform +z background ("pol") or Zheng's conical background ("con").
  - "f1" = tube twist mirrored relative to the literal transcription.
  - Optional skyrmion strings (STR = 1 on axis, or 3 at r = L_D). Their Bloch sense was chosen by which one survives, i.e. chirality selection, not tuning.
  - Optional 7.5-nm D = 0 skin (CITED Zheng value).

### Numbers

Fine grid, 5 nm cells. Q_init = 0.89 for the isolated-ring ansatz.

| run | B (mT) | result | ring radius, mid-plane (nm) | Hopf integral |
|---|---|---|---|---|
| isolated ring, f1 | 100 | closed ring (weak, worst sector mz = −0.31) + 2 axial string fragments; helical background | 118 (box-limited) | 0.33 |
| isolated ring, f1 | 150 | closed ring + 2 axial fragments | 118 (box-limited) | 0.37 |
| isolated ring, f1 | 200 | closed ring + 2 axial fragments (z ≈ ±40 nm, radius ≈ 20 nm, ~30 nm long) | 98 | 0.43 |
| isolated ring, f1, 7.5-nm damaged skin | 200 | same motif | 102 | 0.33 |
| ring + 1 string | 150 | closed ring + full-thickness string | 98 | −0.43 (ill-defined) |
| ring + 1 string | 200 | closed ring + full-thickness string | 98 | −0.44 (ill-defined) |
| ring + 3 strings | 200 | ring opens on one side (box too small) | ~112 | −2.6 (ill-defined) |

**Coarse grid (8–10 nm), 12 runs: {100, 150, 200} mT × {pol, con} × {f0, f1}:**
- f0 (literal sign) collapses to a central toron-like fragment at 150 and 200 mT.
- The conical-background starts break the ring into stripes or a horseshoe.
- Only pol + f1 keeps a closed ring at every field.
- Coarse Hopf integrals were 0.43–0.58 (initial 0.68). The odd value −1.04 at 100 mT pol f0 is a helical-stripe state, not a hopfion; the figure confirms this.

**Ring size vs Zheng:** the simulated ring radius is about 98–118 nm, about 1.4–1.7 L_D. Zheng's initial ansatz uses 1.5 L_D = 105 nm, and they report sizes limited by geometry and string count (CITED). In this 320-nm box, the 100–150 mT isolated rings expand until they reach the walls, so their size is not intrinsic.

**Stability:** every state above is a converged local energy minimum, i.e. metastable (DERIVED from the minimizer stopping criterion). I tested no thermal or dynamic stability. Mid-plane magnetization averages 0.29, 0.42 and 0.54 at 100, 150 and 200 mT: the demag-reduced internal field leaves a strongly canted, conical-like background, as in Zheng's samples.

**Preview ringdown: not done.** A clean Q = 1 relaxation did not succeed, and stage-1 time went into the configuration scan.

Figures: `physics/fege_hopfion_demag_isolated.png` (isolated-ring runs) and `physics/fege_hopfion_demag_strings.png` (ring + strings). Each shows the mid-plane mz and an xz cut; red = −1.

### Caveats
1. **Hopf-integral check.** It uses a masked Whitehead integral with finite-difference gradients. Even the ideal ansatz reads 0.68 (coarse) and 0.89 (fine), so grid error is about 10%. Bloch points, strings ending on surfaces and the canted background make it non-integer in principle. Topology was judged from the slices.
2. **Lateral box.** 320 nm, not 1 µm. The edges confine the ring at 100–150 mT. 5-nm cells are coarser than Zheng's 2–2.5 nm. Bloch-point nucleation is grid-sensitive, so the "two axial fragments" result could change with finer cells (UNVERIFIED).
3. **DMI sign.** The convention mapping between Mumax Dbulk and OOMMF DMI_T was not checked against documentation. The surviving twist (f1) is the one compatible with the solver's DMI sign.
4. **No temperature.** Zheng's rings are at 95–180 K, where the parameters differ.

### Recommended stage 2 (≈ 75–90 min on 1 core)
- **Object:** ring + 1 through-going skyrmion string. Box 320–400 nm lateral × 180 nm, 5-nm cells, optional 7.5-nm damaged skin. Fields 150 and 200 mT.
- **Dynamics:** OOMMF Oxs_RungeKuttaEvolve with α = 0.005.
- **Kicks:**
  - Rotor: rotate the in-plane m components by 0.05 rad.
  - Out-of-plane pulse: Oxs_ScriptUZeeman, 2-mT, 20-ps square pulse.
  - In-plane tilt, as a selection-rule check.
- **Readout:** ring-annulus-masked mz average and ring radius over 4 ns (≈ 0.25 GHz resolution), then Hann + zero-padded FFT.
- **Cost:** about 16 min per kick per field (measured eval cost ≈ 20–50 ms at 147k cells; RK45 step ≈ 0.5 ps, UNVERIFIED), i.e. about 65 min for 2 fields × 2 kicks, plus the in-plane check at one field.
- **Outputs:** B1, B2, the string's own breathing mode and any ring–string hybridization, compared with PHY-115 (B1 = 2.62 GHz, B2 = 3.11 GHz in the pinned toy slab) and with the bulk-gap scale.

### Files
- `physics/fege_hopfion_oommf.py`: builds the initial state and MIF, runs boxsi, analyses the result.
- `physics/fege_hopfion_oommf_analyze.py`: closure, ring radius, slices.
- `physics/fege_hopfion_demag_results.txt`: all run tables.
- Run example: `FLIPH=1 STR=1 STRH=1 fege_hopfion_oommf.py 200 pol 64 36 320 180 <tag>` (≈ 1–2 min per fine run, 1 core).
- Raw `.omf`/`.npy` files are kept in /workspace/uft-work/runs/phy116/ and are not committed.

## Stage 2: breathing lines of ring + skyrmion string (PRELIMINARY)

**Status:** both fields are complete: rotor, out-of-plane pulse and in-plane tilt at 150 and 200 mT, plus a time-step check at 200 mT.

**Verdict (PRELIMINARY):**
- A FeGe hopfion ring around a skyrmion string, in a 180-nm free-surface block with demag, has a **ring breathing line at ≈ 2.0–2.2 GHz** that is nearly field-independent between 150 and 200 mT. Only out-of-plane excitation (the rotor kick or an out-of-plane field pulse) drives it.
- A second ring-weighted line at ≈ 3.1–3.3 GHz forms a **B1/B2-like pair** with spacing ≈ 1.1 GHz. It is clear at 150 mT (relative amplitude 0.6) and weak at 200 mT (a shoulder). Its mode map mixes ring and string, and part of it follows the square box, so it is not established as an intrinsic split (UNVERIFIED).
- The string has its own lines:
  - S1 = 4.62 GHz at 150 mT and 6.2 GHz at 200 mT. The ratio 0.75 equals the field ratio, so S1 is field-linear (FITTED from two points only).
  - S2 ≈ 8.4–8.6 GHz, nearly field-independent.
- Caveat on the object itself: the ring is confinement-assisted. In a 400-nm footprint it unwinds at this grid.

### Footprint check: 400 nm (negative result)
- I relaxed ring + 1 string in a 400 × 400 × 180 nm block (80×80×36 cells, 5 nm) at 150 and 200 mT, starting from the same ansatz.
- **The ring unwound at both fields, leaving only the string** (`physics/fege_hopfion_demag_400nm_relax.png`).
- So the stage-1 ring + string in the 320-nm block is **stabilized partly by lateral confinement** at this grid. This qualifies the stage-1 "stable" claim.
- The dynamics below therefore use the 320-nm relaxed states. A 400-nm ringdown would also have cost about 60 min per kick.

### Method
- **Solver:** OOMMF Oxs_RungeKuttaEvolve (rkf54), α = 0.005, gamma_G = μ0·γ_e (NIST), the same energy terms as stage 1, free surfaces.
- **Starting states:** the relaxed 320 × 320 × 180 nm ring + string states at 64×64×36 cells (5 nm).
- **Kicks (ASSUMED small-amplitude):**
  - rot: rigid rotation of the in-plane magnetization by 0.05 rad;
  - oop: +2 mT along z for t < 20 ps (Oxs_ScriptUZeeman);
  - ip: uniform 0.02 rad tilt about y.
- **Snapshots** every 10 ps; ringdown 2.5 ns (rot), 2.0 ns (oop), 1.5 ns (ip).
- **Signals:**
  - mean mz in a torus mask around the ring (tube radius 40 nm about R0 = 98 nm, z = 0);
  - mean mz in the string mask (ρ < 25 nm, all z);
  - ring radius, weighted by (1 − mz) for ρ > 50 nm and |z| < 50 nm;
  - azimuthal m in the ring mask;
  - global M+ = Mx + iMy.
- **Analysis:** the first 0.2 ns (kick transient) is dropped, then Hann window and 8× zero padding. Spatial mode maps come from per-cell FFTs at chosen frequencies.
- **Time-step check:** 0.5 ns of the rotor run repeated at error_rate 0.1 °/ns (default 1). Every signal agreed to within 2e-7, which is about 1e-5 of the signal amplitude, so integration error is negligible. This checks the integrator only, not the grid.

### Lines at 200 mT (320-nm block; resolution ≈ 0.4–0.5 GHz)

| line | f (GHz) | where it lives (mode map) | excited by | id |
|---|---|---|---|---|
| R1 | **≈ 2.0** (1.85 rot / 2.15 oop / 2.21 ip-weak) | ring, both tube edges, axisymmetric in the mid-plane | rot, oop; ip only weakly | **ring breathing** (the B1 analogue) |
| R0 | ≈ 1.0 (0.97 oop) | ring outer edge, four lobes toward the box edges | oop, ip (in the ring radius) | ring mode hybridized with the box; confinement-sensitive (UNVERIFIED) |
| R2 | ≈ 3.1 | ring, four lobes | oop (shoulder) | ring mode with four-fold box modulation (UNVERIFIED) |
| S1 | ≈ 6.2 | string wall only | rot, oop, ip | string breathing |
| S2 | ≈ 8.4 | string (dominant) plus weak ring and background | rot, oop | second string mode; hybridizes with the ring's azimuthal-m signal (8.5–8.6 GHz) |
| — | 9–11, 12–14 | background / box | all | continuum and box modes |

- **Split:** there is no clean intrinsic B1/B2-like doublet. The ring's dominant breathing line R1 ≈ 2.0 GHz is flanked by R0 ≈ 1.0 and R2 ≈ 3.1 GHz. Their four-lobed maps follow the square box, so they look confinement-induced rather than intrinsic to the ring (UNVERIFIED). The PHY-115 B2 (+0.49 GHz) is below this run's resolution.
- **Selection rule (DERIVED from symmetry, confirmed numerically):**
  - The rotor and out-of-plane kicks leave M+ at about 1e-9, numerical zero; they excite only axisymmetric (m=0 and box-C4) modes.
  - The in-plane tilt produces M+ about 1e-3, with in-plane lines at +6.15, +9.6 and +12.3 GHz (Larmor sense) and −8.6 GHz (anti-Larmor).
  - The ring's 2.2-GHz line appears in the in-plane run at 1/17 of its rotor-kick amplitude (FFT normalized by sample count), about 1/7 per unit kick angle. That is second-order or box-symmetry leakage.
  - So the ring breathing line needs **out-of-plane rf**.
- **Linewidth / Q (ASSUMED Q ≈ 1/(2α), linewidth ≈ 2αf):**
  - at 2.0 GHz: α = 0.003 → Q ≈ 170, linewidth ≈ 12 MHz; α = 0.066 → Q ≈ 7.6, linewidth ≈ 0.26 GHz;
  - at 6.2 and 8.4 GHz: linewidths ≈ 37 / 50 MHz (α = 0.003) and 0.82 / 1.1 GHz (α = 0.066).
  - These ringdowns are too short to measure the intrinsic width; the resolution limit is about 0.4 GHz.
- **Comparison:**
  - PHY-114 2D proxy (no demag): 4.65 GHz at 200 mT, i.e. 0.84 of the gap.
  - The bare Larmor scale is γB/2π = 5.60 GHz at 200 mT. R1 ≈ 2.0 GHz is about 0.36 of that and about 0.43 of the 2D-proxy value. Demag lowers the internal field (canted background, mean mz ≈ 0.54), and the 3D ring is a different object.
  - PHY-115 pinned toy slab (40 mT): 2.62 / 3.11 GHz. The realistic R1 sits about 0.6 GHz lower, and its satellites are about 1 GHz either side.

### Lines at 150 mT (same box and grid; rotor and out-of-plane pulse agree to within 0.06 GHz)

| line | f (GHz) | mode map (`physics/fege_hopfion_demag_modemap_150mT_rot.png`) | id |
|---|---|---|---|
| R0 | ≈ 1.1 (1.14 in the azimuthal-m signal) | ring outer edge, four lobes to the box | ring–box hybrid (UNVERIFIED) |
| R1 | **2.23** | ring edges, box-modulated (the ring is squarish at 150 mT) | **ring breathing** |
| R2 | **3.26–3.32** (relative 0.57–0.65 in ring mz) | ring plus inner annulus plus string | ring–string hybrid: the B2-like partner, Δf ≈ 1.06 GHz |
| S1 | 4.62 | string wall only | string breathing (6.2 GHz at 200 mT) |
| S2 | 8.6 | string (dominant) | second string mode |

- **In-plane tilt (150 mT):**
  - M+ about 9e-4, versus about 1e-9 for the rotor and out-of-plane kicks.
  - In-plane lines at +6.8, +9.3, +11.8 and +12.6 GHz (Larmor sense) and −11.5 GHz (anti-Larmor).
  - R1 at 2.2–2.4 GHz appears at only 1/65 of its rotor amplitude (normalized), about 1/26 per unit angle.
  - Selection rule confirmed at both fields.
- **Field dependence of R1:** 2.23 GHz at 150 mT and ≈ 2.0 GHz at 200 mT (mean of 1.85 rot and 2.15 oop; resolution 0.4 GHz). Nearly flat or slightly decreasing with field, unlike the field-linear string line S1 and the 2D proxy (2.37 → 4.65 GHz for 100 → 200 mT).
- **Linewidth / Q:** as at 200 mT, ASSUMED Q ≈ 1/(2α). At 2.2 GHz: α = 0.003 → Q ≈ 170, linewidth 13 MHz; α = 0.066 → Q ≈ 7.6, linewidth 0.29 GHz. At high damping, R1 and R2 (1.06 GHz apart) would still be resolvable, but only just once the linewidths reach about 0.3–0.4 GHz.

### Testable prediction (plain terms, PRELIMINARY)
A 180-nm FeGe plate with a hopfion ring around a skyrmion string (Zheng's state, around 150–200 mT) is predicted to show:
- a microwave absorption line near **2.0–2.2 GHz** that barely moves with field;
- a partner near **3.1–3.3 GHz**;
- string lines near 4.6 → 6.2 GHz (field-linear) and about 8.5 GHz.

The 2-GHz ring line should appear only with **out-of-plane** rf (a coplanar waveguide's out-of-plane field component, or a loop under the sample). With in-plane rf it should be at least about 10× weaker per unit drive.

The quantity to test is the frequency **ratio and the flat field dependence**. Absolute values are uncertain by at least ±0.5 GHz because of the grid, the box and temperature.

### Caveats (stage 2)
1. **Confinement-assisted object:** the 320-nm box. The ring unwinds at 400 nm, and the square box imprints four lobes on the ring modes (R0, R2).
2. **Resolution and integration:**
   - Short ringdowns (1.5–2.5 ns) give 0.4–0.67 GHz resolution. Peak positions are ±0.2 GHz, and intrinsic linewidths are not measured.
   - The integrator check passed; the grid was not refined (5-nm cells vs Zheng's 2–2.5 nm).
3. **Large initial kick:** the rotor kick rotates the whole canted background too, so the kick is large and many modes are excited. The first 0.2 ns are dropped.
4. **Model scope:** no damaged layer in the dynamics (skipped for time), no temperature, single runs, no tuning.

### Files (stage 2)
- **Scripts:**
  - `physics/fege_hopfion_oommf_dyn.py` (kick + RK ringdown + signals)
  - `physics/fege_hopfion_oommf_spectrum.py` (FFT, peaks, PNG)
  - `physics/fege_hopfion_oommf_modemap.py` (per-cell FFT maps)
- **Spectra:** `physics/fege_hopfion_demag_spectrum_150mT.png` and `physics/fege_hopfion_demag_spectrum_200mT.png`.
- **Results:** `physics/fege_hopfion_demag_stage2_results_150mT.txt` and `..._200mT.txt`.
- **Mode maps:** `physics/fege_hopfion_demag_modemap_200mT_rot.png`, `physics/fege_hopfion_demag_modemap_200mT_oop.png`, `physics/fege_hopfion_demag_modemap_150mT_rot.png`.
- **Raw data** (binary snapshots, about 0.5 GB per run) is kept in /workspace/uft-work/runs/phy116/d200_*, d150_*.
