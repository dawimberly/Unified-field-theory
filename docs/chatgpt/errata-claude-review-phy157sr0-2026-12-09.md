# Errata from Claude's review of PHY-157 (PHY-158, 2026-12-09, PRELIMINARY)

Reviews: [sr0-profileE-prereg/prereg-2026-12-09.md](sr0-profileE-prereg/prereg-2026-12-09.md) (0334d8d), [sr0-profileE-prereg/results-2026-12-09.md](sr0-profileE-prereg/results-2026-12-09.md) (20f2a85). This note records Claude's review faithfully. No new physics was run and the script was not changed. All figures below are **Claude's** (labelled "Claude") unless stated otherwise.

## Overall verdict (Claude)
**SOUND WITH CORRECTIONS as a public-data fit. UNSOUND as a definitive exclusion of covariant profile E.**
- Claude independently reproduced the **5.57 Å** DP benchmark and the **147.2 µm** crossing from the Zenodo event list.
- Including Sperzel's near-cone xenon response moves the crossing to **111–113 µm** in the same likelihood, about **24% lower**.
- That still leaves no overlap with the project's estimated **35–50 µm** force ceiling, provided profile E uses the same reciprocal static force law.

| Claim | Verdict (Claude) | Severity and effect (Claude) |
|---|---|---|
| 1. DP gate PASS at R0 > 5.57e-10 m | **SOUND** | The preregistered gate passes and the number reproduces. The background treatment is a **significant** limitation on interpreting this as a calibrated replication of XENONnT. |
| 2. Profile E excluded below 147 µm, survives to 10 mm | **SOUND WITH CORRECTIONS** | **Significant numerical correction.** Holds for the unweighted template in the script. The near-cone response moves the crossing to about 111–113 µm. Above the crossing, this SR0 test alone leaves the profile unexcluded through the scan endpoint. |
| 3. The covariant window is empty | **SOUND WITH CORRECTIONS as a conditional comparison. UNSOUND as an unconditional exclusion.** | **Fatal to the unconditional claim.** The X-ray template still uses a recoil-free scalar response, and the inherited force ceiling is an approximate Gaussian reinterpretation. The two estimates still fail to overlap under the stated assumptions. |

## DP benchmark and likelihood (Claude)
- The extended unbinned Poisson likelihood is implemented correctly for the chosen model. Claude recovers **432 events**, **422.82 predicted background events**, and **68.0 predicted DP signal events at the upper limit**.
- The Eq. (10) orbital sums, signs, sinc arguments, Gaussian factors and Diósi normalization check out.
- The conversion uses 10^6 N_A/131.293 = **4.587e27 Xe atoms per tonne**, one year in seconds, and one factor of joules per keV to turn the differential rate into events per reconstructed keV.
- The released background is already in reconstructed-energy space and gets exposure only. The signal gets efficiency once.
- The omitted skew-Gaussian resolution and the older efficiency curve are detector approximations.
- **Minor statistical correction:** profiling a free amplitude anew at each R0-dependent shape differs from one global best fit in a strict R0 scan. Holding the shape fixed at the collaboration's 0.91 nm best fit moved Claude's result from **5.571 to 5.566 Å**.

**Background constraint: the largest discrepancy Claude could isolate.**
- The 1.3/15.8 uncertainty comes from an SR0 background estimate derived from the data, so it does not supply an independent Gaussian constraint on a scale multiplying the released best-fit spectrum.
- Same event list (Claude):
  - scale freely profiled: **4.30 Å**;
  - 8.2% penalty: **5.57 Å**;
  - scale fixed: **6.51 Å**.
- This sensitivity spans the collaboration's 4.5 Å. It does not identify an exact decomposition of the difference from the collaboration's nine-component fit.
- The collaboration also reports updated acceptance and event-building efficiency, a skew-Gaussian response, and a small blinding-related spectrum change near 10 keV.
- A 24% radius difference corresponds to about **1.9x in signal strength** under R0^-3 scaling, so a factor-of-two radius gate is a coarse normalization check.

## Profile E and the force ceiling (Claude)
- **Eq. (7) supplies a consistent normalization for the unweighted point-emitter calculation. It does not supply the near-cone xenon spectrum.** The atomic response depends on the material momentum transfer |Q - k_gamma|, with a transverse polarization weight.
- Sperzel's A_cone(E) already includes that angular weighting relative to the Z^2 + Z normalization; multiplying by a separate transverse factor would count it twice. Claude multiplied the signal template by the tabulated A_cone and reprofiled the original SR0 likelihood.

| Same 1.7–30 keV fit | Lower crossing (Claude) |
|---|---:|
| Unweighted PHY-157 template | **147.2 µm** |
| A_cone, linear interpolation | **111.0 µm** |
| A_cone, shape-preserving cubic interpolation | **113.2 µm** |
| A_cone, linear interpolation, freely profiled background scale | **105.0 µm** |

- At **50 µm**, the linearly corrected template predicts about **236 signal events** at the LPF-implied minimum D0, versus an upper limit of about **48** for that shape, i.e. D0_max(50 µm)/D0_min ≈ **0.20**.
- This still uses Sperzel's recoil-free isolated-atom response. Recoil shifts the noise frequency to (E_gamma + ΔE_material)/ħ and moves the narrow shell in momentum space. The refit measures the effect of the tabulated atomic factor and leaves the recoil-resolved rate open.
- The public archive ends at 30 keV at event level. Sperzel's wider analysis uses the published binned spectrum, so stronger *observed* exclusion from adding that range cannot be assumed.

**Force comparison (Claude):** valid at the level of the stipulated static model. Profile E has s = ℓ/√2, so a reciprocal source and probe with the same f give f(k^2)^2 = e^{-ℓ^2 k^2} at ω = 0. With the ordinary static Newtonian propagator this is exactly the Gaussian erf(r/2ℓ)/r potential used for the project's upper-edge estimate. The weak link is the numerical **35–50 µm** ceiling: Eöt-Wash (PRL 124 101101) published a limit on a Yukawa force, and a precise Gaussian exclusion requires folding the Gaussian force through the apparatus geometry and torque likelihood. So **"no overlap using the inherited force estimate" is supported, including after the atomic correction; a joint experimental exclusion remains unverified.**

## Claude's next check
Refit the same SR0 events with a **recoil-resolved, gauge-invariant scalar xenon template** for profile E, using the dynamical charge response at the actual transferred momentum and energy. Decide whether the corrected D0_max(50 µm)/D0_min (currently **0.20** in the recoil-free refit) stays below one.
