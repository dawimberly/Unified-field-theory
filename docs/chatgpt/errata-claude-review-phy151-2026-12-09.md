# Errata from Claude's review of PHY-151 (PHY-152, 2026-12-09, PRELIMINARY)

Reviews: [xray-d0-edge-prereg-2026-12-09.md](xray-d0-edge-prereg-2026-12-09.md), [xray-d0-edge-results-2026-12-09.md](xray-d0-edge-results-2026-12-09.md), physics/phy151_xray_d0_edge.py. This note records Claude's review faithfully; labels: CITED (Claude's statement / paper quoted by Claude), DERIVED (checked by the script), ASSUMED, UNVERIFIED. No new physics compute except a small script fix.

## Headline
**YES.** The edge is **~6.2 nm** for the **frame-fixed, temporally white, mass-proportional Gaussian CQ model**.
- Claude reproduced **6.165 nm** via the DP conversion.
- Claude got **6.153 nm** independently from XENONnT's published mass-proportional CSL limit (arXiv 2506.05507): lambda/r_C^2 < 3.7e-3 s^-1 m^-2 at 95% CL, with lambda = c0 D0 m0^2/(4 pi^{3/2} l^3), r_C = l, D0_min = 2.592e11. XENONnT's supplement says its CSL and DP spectra are practically identical.
- Sweep: **5.13-8.14 nm at 95% CL** and **5.40-8.56 nm at 90% CL**. The quoted "5.1-8.6 nm" mixed the two confidence levels; corrected here.

## Ranked verdicts
1. **Fatal if generalized — UNSOUND** to covariant CQ gravity or treated as following from the LPF trade-off alone. The keV calculation requires a white temporal spectrum and the specified coupling to charged matter. Without those, PHY-151 establishes no X-ray edge.
2. **Cancellation and incoherent atoms — SOUND WITH CORRECTIONS.**
   - At 6.17 nm, k_gamma l ~ 31; at 0.5 nm it is only 2.53, so the "valid for l >~ 0.5 nm" threshold was too sharp.
   - Claude's finite-l check of the isolated-atom spectrum: at most **0.36%** difference over 1-140 keV.
   - Liquid-xenon interatomic coherence is unquantified: nearest neighbour 0.44 nm, k_gamma d ~ 2.2 at threshold.
3. **"~9 nm confirmed" — UNSOUND as independent confirmation.** It passes the prereg factor-3 rule, but only the l^5 scaling was right; the coefficient and the experimental input were wrong. The corrected edge remains 6.2 nm.
4. **LPF tension — SOUND WITH CORRECTIONS.**
   - The near-2 pi factor is explained as 8 pi m_bar/(rho a^3) = **6.444**: Helou uses a monoatomic simple-cubic rho a^3 for the nuclear mass; FCC has 4 sites per cell.
   - Chain: 99.041 pm x 0.39403 x 1.45184 x 0.47730 = **27.043 pm**. PHY-149's 1/A form-factor term explains the gap to 27.07 pm.
   - The old **0.15 nm is still unexplained**; it would need a factor of ~8 in the input to l^5.
   - Dai-Miao-Ma's 285.5 fm uses a one-sigma fitted Brownian PSD uncertainty (0.075 fm^2 s^-4/Hz, 40.37x smaller than 1.74^2). That does not bound an additional white component at a stated CL, so the **12.9 nm variant is a sensitivity case only**.
   - D0-induced LPF force noise at the X-ray crossing is ~1e-13 of the budget: negligible.
5. **Braccini et al. (arXiv 2611.38148) prior-art description — UNSOUND as PHY-151 wrote it. Corrected:**
   - They **DO** analyze Panda (Appendix H).
   - They include mass-density force diffusion in their acceleration formalism.
   - They use LPF 1.74 fm s^-2/sqrt(Hz) (App. H). LPF amplitude ratio 5.38e4; Kovachy ratio 1.99e23.
   - Fig 7 minimizes per observable separately and carries the DP X-ray shading onto the ultralocal curves. Their ~5 A comes from the XENONnT Diosi DP bound; 1.7 mm is the conservative force bound.
   - They do **NOT** compute PHY-147's joint squeeze, PHY-149's microscopic Au/Pt heating, or PHY-151's LPF x XENONnT edge. **PHY-151's specific contribution is that numerical edge for the chosen ultralocal family.**
   - (PHY-151 said: "no overlap with PHY-147's Panda/Pedalino squeeze" and "mentions heating only as the motivation for smearing". Both are withdrawn.)
6. **Minor — UNSOUND as written.**
   - "5.1-8.6 nm at 95%" is wrong; the 95% range ends at 8.14 nm.
   - The validation gates are V1 prefactor algebra, V2 radial integrals, V3 reproducing published bounds. They do not independently validate the mapping.
   - The script depended on a PHY-149 JSON at an absolute path. **Fixed** (see below).

## Normalisation (Claude confirmed)
- D0_max^X = (32 pi^2/3)(G/hbar) l^5/(c0 R_P^3) = (4 pi/3)(G/hbar) l^5/(c0 R_D^3), R_P = (8 pi)^{1/3} R_D = 2.929 R_D.
- Donadi Eq 4 and Majorana Eq 7 are Penrose-normalized. Piscicchia Eq 7 is 8 pi weaker and includes the incoherent electron term +N_e. Keep the published atomic template when converting.
- The c0 bracket is a model sensitivity choice. If c0 only redefines D0, transform kappa with it, since the edge depends on c0 kappa.

## Literature (Claude: checked against papers, none recalled)
- XENONnT: R_D > 4.5e-10 m (95%) and 4.9e-10 m (90%), Diosi normalization; DP fit converged near R0 = 0.91 nm, leading R0^-3 amplitude scaling.
- Majorana: original (4.94 +- 0.15)e-10 m; erratum (2.54 +- 0.03)e-10 m at 95% CL; Eq 7 confirms the Penrose coefficient.
- Donadi: R_P > 0.54e-10 m, posterior 0.95; Eq 4 nuclear-only rate.
- Helou 40.1 +- 0.5 fm from 5.2 fm s^-2/sqrt(Hz); Dai-Miao-Ma 285.5 fm. Claude reconstructed 40.127 fm and 285.598 fm.
- X-ray correction chain actually: 8.68 -> 3.42 -> 6.17 nm.

## What survives
A conditional, nonempty window from **~6 nm to the soft inherited 35-50 um upper edge**, without LVK, for the frame-fixed, temporally white, mass-proportional Gaussian CQ model. It gives a falsifiable joint noise floor: at fixed l, the LPF ceiling forces a minimum X-ray rate proportional to l^-5 (common-force regime). l is free. At the upper edge the minimum X-ray rate is ~3e-20 to 2e-19 of the current template limit.

## Script fix and CSL cross-check (DERIVED, this session)
- physics/phy151_xray_d0_edge.py no longer reads /workspace/uft-work/runs/phy149/results.json by absolute path. It tries a path relative to the script, then falls back to the embedded constant 2.707078512021374e-11 (PHY-149 approach A, mass reading, c=0, kappa=1/8, c0=1).
- Re-run: primary edge **6.1654 nm**, unchanged. Run from another directory (no runs/phy149): uses the embedded constant and gives the same value.
- Added a one-function CSL cross-check with Claude's relation lambda = c0 D0 m0^2/(4 pi^{3/2} l^3) and the XENONnT 3.7e-3 (95%) / 3.0e-3 (90%) limits. **It prints 6.132 nm (95%) and 6.395 nm (90%). Claude reported 6.153 nm.** The 0.3% gap was not reconciled (it would need a limit of about 3.65e-3, or a different m0); not tuned. Recorded as a small open discrepancy.

## Feasibility of Claude's detector-level fit (no compute)
- The published XENONnT collapse paper (PRL 136, 120201) states "The data that support the findings of this article are not publicly available. The data are available from the authors upon reasonable request." (checked in the published-version text, fetched this session).
- The XENONnT public-data portal (fetched) lists a 2025 light-dark-matter release and a XENON1T likelihood, not this collapse search. The supplementary signal-model details (xenon shell radii, alpha/beta) are in the arXiv supplement.
- Verdict: a full detector-level likelihood needs a data request to XENON. A spectrum-level reconstruction from the published figures/supplement is possible without it, but is not a detector-level likelihood.

## Next check (Claude)
Fit the finite-l Gaussian CQ spectrum to XENONnT SR0 using the liquid-xenon charge response, including interatomic interference, and solve for the crossing against kappa/D2_max. The published CSL fit is the normalization benchmark. OS26 p. 13 coupling-vs-kernel smearing is still queued.
