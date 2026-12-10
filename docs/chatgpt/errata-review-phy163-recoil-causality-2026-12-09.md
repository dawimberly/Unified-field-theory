# Errata from Dan's independent review: PHY-163 context, recoil and causality of profile E (2026-12-09, PRELIMINARY)

This note records Dan's independent review faithfully, followed by our verification of the parts the review gave numbers for. Figures marked "(review)" are the review's. Our checks are in [PHY-164 results](dp-benchmark-phy164/results-2026-12-09.md). Script: physics/phy164_dp_benchmark.py. No fit was rerun.

## The review (as received)
1. **Profile E is not a causal matter vertex.** Its exact timelike cutoff makes the frequency response band-limited at each fixed momentum. By Paley–Wiener, the time response cannot vanish for all t < 0 unless it vanishes everywhere. Profile E can still describe a **stationary noise spectrum** in a model with a **separately specified causal response**.
2. **Elastic xenon recoil is too small to change the earlier comparison.** At 30 keV and ℓ = 50 µm, recoil shifts the shell by about **28 million shell widths** (review). Integrating over the shifted shell changes the elastic rate by only **1.2 ppm** in the orbital-weighted calculation (review). Inelastic channels and the full stress response remain open.
3. **The absolute XENONnT Diósi–Penrose benchmark is unresolved.** At 10 keV, the cited DP equation (Eq. 10 of arXiv 2301.09920) gives **5.09 events/(t·y·keV)** at R0 = 4.5 Å (review). A visual read of the collaboration's supplemental curve gives about **0.14** in the plotted units (review). That is an apparent factor of about **36**.

Review's next step: the next model needs an explicit causal matter response and a defined coupling to xenon's stress. Another fit with profile E and only the elastic recoil correction would leave both questions unanswered.

## Our verification
| Review claim | Our check | Status |
|---|---|---|
| Eq. 10 gives 5.09 events/(t·y·keV) at R0 = 4.5 Å, 10 keV | **5.090** (DERIVED), from arXiv 2301.09920 source Eq. \label{ratecdp}, which is Eq. (10) in order, Diósi convention; Xe orbitals Table S1 of arXiv 2506.05507; per tonne per year per keV, no efficiency | Confirmed |
| Supplemental curve ≈ 0.14 at 10 keV | **≈ 5.07** (DIGITISED) for the red DP 95% C.L. curve (R0 ≈ 4.5e-10 m) at 10 keV. The light-blue DP best-fit curve (R0 ≈ 9.1e-10 m) is ≈ 0.61 at 10 keV and ≈ 0.16 at 140 keV. Neither is 0.14 at 10 keV. | **Not confirmed: the 0.14 reading is a misread** |
| Factor ≈ 36 | Digitised red / Eq. 10 = 0.995 at 10 keV; 0.96–1.00 over 5–140 keV. With the left edge of the x axis taken as 1 keV (the analysis range starts at 1 keV), the shape agreement is rms 0.3% in log. | **No discrepancy** |
| Recoil shifts the shell by ~2.8e7 widths (30 keV, 50 µm) | **1.42e7** e-folding widths (DERIVED): recoil 0.00368 eV, |z| shift 5.67e15 m⁻², width 1/ℓ² = 4.0e8 m⁻². Factor 2 below the review, depending on the recoil or width convention (e.g. p²/Mc² vs p²/2M). | Order of magnitude confirmed |
| Orbital-weighted elastic rate change 1.2 ppm | Not recomputed. Note: the elastic recoil displacement is **timelike** (energy increased by E_R at fixed |q|), where profile E is **identically zero** (θ cutoff). So the question is not a small shift within the shell. It needs the full recoil-resolved stress response. | UNVERIFIED |
| Profile E non-causal as a vertex | Not re-derived here. Consistent with the θ(p²) cutoff: at fixed momentum, f is zero for all timelike frequencies, so the response is band-limited in ω. | Recorded as the review's conclusion |

## Status statements for INDEX
- **Profile E:** non-causal as a matter vertex; viable only as a stationary noise spectrum with a separately specified causal response.
- **Xenon DP calibration:** the PHY-157 DP gate stands. Our absolute Eq. 10 normalisation matches the XENONnT supplemental DP 95% C.L. curve to within ~4% (digitisation), with no factor-36 discrepancy.
