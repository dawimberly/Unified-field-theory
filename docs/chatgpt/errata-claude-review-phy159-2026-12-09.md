# Errata from Claude's review of PHY-159 (PHY-160, 2026-12-09, PRELIMINARY)

Reviews: [eotwash-gaussian-prereg/prereg-2026-12-09.md](eotwash-gaussian-prereg/prereg-2026-12-09.md) (d87f106), [eotwash-gaussian-prereg/results-2026-12-09.md](eotwash-gaussian-prereg/results-2026-12-09.md) (f124d03). This note records Claude's review faithfully. No new physics was run. Figures marked "(Claude)" are Claude's.

## Overall verdict (Claude)
**SOUND WITH CORRECTIONS.** At ℓ = 111 µm the Yukawa comparisons are strong, but **PHY-159 does not establish a 95% Gaussian exclusion. UNDETERMINED remains the right verdict.** Lee's dissertation supplies sign-separated limits (Table 11.4).

| Claim | Verdict (Claude) | Severity and effect (Claude) |
|---|---|---|
| 1. Strict domination on r >= 52 µm admits only α = 0 | **SOUND** | The Gaussian tail beats every exponential at large r. This closes the proposed proof method; it says nothing about whether the apparatus excludes the Gaussian. |
| 2. The Fig. 5 digitization is accurate | **SOUND for the reported comparisons** | **Minor.** Claude's log interpolation of Lee's numerical \|α\| table gives **38.63 µm** at unit strength, vs the paper's 38.6 µm and our digitized 38.37 µm. Claude checked against the numerical table, not the vector path. |
| 3. The matched and truncated proxies are 27× and 11× over the curve | **SOUND WITH CORRECTIONS** | Claude gets **26.4× and 11.0×** from the tabulated \|α\| curve. Using the wrong sign column is **significant numerically**, but correcting it strengthens both comparisons. Calling either ratio a Gaussian torque exclusion is **fatal to that inference**. |
| 4. The 37.3 and 49.0 µm edges close profile E's window | **SOUND as proxy crossings. UNSOUND as experimental closure.** | Claude recovers **37.5 and 49.2 µm** with the absolute-value table. These are crossings of the matching prescriptions. The comparison with the SR0 edge of 105–147 µm is suggestive, but no joint exclusion follows from it. |
| 5. UNDETERMINED by rule | **SOUND** | The strict method could never return YES, as the preregistration recognized. A NO from the proxy rule would likewise fail to establish that a window exists. |

## Why the torque comparison falls short (Claude)
- **The slope match has a one-sided error.** log erfc(r/2ℓ) is strictly concave, so its tangent is an **upper** envelope. The slope-matched Yukawa gives a larger fractional potential correction everywhere away from the matching point. Even if the apparatus respected pointwise ordering, exclusion of that larger template would not exclude the smaller Gaussian.
- At 52 µm the match does reproduce the pair force (it matches both the potential correction and its derivative there).
- The Gaussian fractional force deficit is erfc(x) + 2x e^{-x²}/√π, x = r/(2ℓ): **99.1% at 52 µm** and **65.4% at 200 µm** for ℓ = 111 µm (Claude). These are **pair-force** deficits, not harmonic torque deficits.
- **Pointwise monotone torque is unproven for this geometry.**
  - The experiment uses both 18-fold and 120-fold patterns and fits the 18ω, 54ω and 120ω harmonics. The projection onto a harmonic assigns opposite signs to different angular contributions.
  - Lee's centered, identical-pattern Fourier–Bessel model is a useful starting point for proving monotonicity *within the Gaussian family*. It does not make a real-space ordering of different radial kernels an ordering of their torques.
  - The fit also lets five consequential nuisance parameters move (x0, y0, s0, ϵ, γ), including the separation zero and torque calibration. A larger pairwise correction does not guarantee a larger profiled Δχ².
- **Truncation is a sensitivity test.**
  - At the optimum λ ≈ 77.8 µm the five-range cutoff is about **441 µm**. The e^{-5} factor bounds the fractional Yukawa *potential* correction relative to its value at the starting distance; it does not bound the torque from omitted pairs.
  - The apparatus includes lateral pair separations beyond the cutoff and takes data at vertical gaps up to **3 mm**.
  - Changing the cutoff from **3 to 10 ranges** moves the absolute-curve proxy edge from **45.1 to 57.6 µm**, and the apparent margin at 111 µm from **14.3× to 7.1×** (Claude). The margin is large across that sweep, but the sweep does not measure the omitted torque.

## What the negative-sign limits change (Claude)
Lee's Table 11.4 gives the signs separately and explains that the signed contour and the absolute-value interval use different constructions. Log-interpolating the **negative-α** column (Claude):

| Proxy at ℓ = 111 µm | λ | Tested \|α\| | Negative-sign limit magnitude | Margin | Proxy crossing in ℓ |
|---|---:|---:|---:|---:|---:|
| Slope-matched | 153.9 µm | 1.038 | 0.0296 | **35.1×** | **28.7 µm** |
| Five-range truncation | 77.8 µm | 1.445 | 0.0480 | **30.1×** | **34.9 µm** |

The sign correction strengthens the case for testing ℓ = 111 µm directly. **It does not establish a force ceiling or justify the statement that a recoil-resolved SR0 analysis could never reopen overlap.**

## Claude's next check
Fold the Gaussian Green's function through Lee's Fourier–Bessel torque model and refit the dissertation's **95 runs × three harmonics**. Use the Newtonian χ² = 274.99 and the negative-Yukawa limits as benchmarks, then evaluate the profiled Δχ² at **111 µm**. The dissertation provides the run-level torques, model equations and nuisance constraints needed to start that calculation.

## Dissertation access check (ours, this session)
- **Available from a legitimate open source:** Lee, *A Fourier-Bessel Test of the Gravitational Inverse-Square Law*, University of Washington dissertation (2020), UW ResearchWorks handle https://hdl.handle.net/1773/45542 → https://digital.lib.washington.edu/researchworks/items/971237d1-100a-41ae-9027-d1bbce8cf315.
  - Original PDF: 17.4 MB (not downloaded).
  - Extracted-text bundle: 231 KB, publicly downloadable (saved at /workspace/uft-work/runs/phy160/text.txt).
- **Table 11.4: accessible.** It lists λ, α* ± σ_α, +α95, −α95, \|α95\| and χ² from λ = 5 µm up. Negative limits are tighter in magnitude than the \|α\| limits (e.g. λ = 0.16 mm: −α95 = −0.0293, \|α95\| = 0.0376).
- **Run-level torque data: accessible.** Appendix A.1 lists the data runs in the final fit: separation s and the in-phase N120, N18, N54 (fNm) with errors. It is printed in the text; the raw unrotated .sum files are internal only (\\TYCHO-BRAHE\SRDATA\BATDATA\).
- The Newtonian fit χ² = 274.99 (ν = 285; 95 runs × 3 torques; five fitted parameters x0, y0, s0, ϵ, γ) is in the text.
