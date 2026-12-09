# PHY-151 preregistration: X-ray spontaneous-emission ceiling on Gaussian-smeared CQ D0 (2026-12-09)

**Status:** PREREGISTRATION, committed and pushed before any PHY-151 compute. Everything below is labelled CITED / DERIVED / ASSUMED / UNVERIFIED.
Branch hyperfield-stages. Follows the PHY-147 / PHY-149 SOP. Results will be PRELIMINARY.

## 1. The one question

With D0 >= kappa/D2_max (D2_max from LPF, as in PHY-147/PHY-149), does the X-ray spontaneous-emission bound on Diosi-Penrose-type collapse noise raise the lower edge of the Gaussian-smeared CQ window above PHY-149's 27-31 pm heating edge? If so, to what l?

## 2. Sources fetched this session (all CITED unless stated)

- Donadi et al., Nature Physics 17, 74 (2021), arXiv 2111.13490: DP emission Eq 4 (Penrose convention), bound R0 > 0.54e-10 m.
- Arnquist et al. (Majorana), PRL 129, 080401, arXiv 2202.01343: same rate formula; published 4.94e-10 m; **erratum PRL 130, 239902 corrects to R_DP > (2.54 +- 0.03)e-10 m** (found by search this session).
- Piscicchia et al., PRL 132, 250203 (2024), arXiv 2301.09920: general DP emission rate with electron-proton cancellation. Their Eq 7 (Diosi convention) is **8 pi smaller** than the Donadi/Majorana convention: dGamma/dE = G e^2 (Np^2 + Ne) / (12 pi^{5/2} eps0 c^3 R0^3 E). They state the Donadi paper (their [16]) used the Penrose convention, "differ by a factor 8 pi".
- XENONnT, Aprile et al., PRL 136, 120201 (2026), arXiv 2506.05507: **R0 > 4.9e-10 m (90% CL), 4.5e-10 m (95% CL)**, Diosi convention (their Supplement), 1-140 keV, includes electron-proton cancellation. Their text says the limit is "approximately a factor of five" better than Majorana, which is consistent with Majorana-corrected 2.54e-10 m (Penrose) = 0.87e-10 m (Diosi).
- Helou et al. arXiv 1606.03637 / update arXiv 2411.17588: sigma_DP >= 40.1 fm (S_a = 5.2 fm s^-2/sqrt(Hz), a = 4.0 A); update sigma_DP > 285.5 fm (budget Delta S_a,Brown = 0.075 fm^2 s^-4/Hz from the Brownian-noise uncertainty, not the total noise). 2411.17588 also quotes "sigma_DP > 4.94e5 fm" from X-ray emission; that is the original (pre-erratum) Majorana number.
- arXiv 2611.38148 (Braccini, Panella, Serafini, Bose, Oppenheim), read in part (text grep + the LPF, X-ray, smearing sections).
- PHY-149 script physics/phy149_d0_heating_edge.py: D2_max, composition, lattice sums (reused).

## 3. Mapping DP emission to CQ white D0 (DERIVED)

Master-equation convention of PHY-147/149 (E16: lambda = double integral of D0 dm dm). The DP kernel in that convention (Penrose, as in Donadi) is D_DP(r) = 4 pi G / (hbar r), i.e. D~_DP(k) = 16 pi^2 G / (hbar k^2).
Momentum diffusion of a point nucleus of mass m, smeared at scale s: d<p^2>/dt = 2 hbar^2 c0 integral d^3k/(2 pi)^3 k^2 D~(k) m^2 e^{-k^2 s^2}.
- DP: 4 sqrt(pi) hbar G m^2 / R0^3.
- White D0, Gaussian l: 3 hbar^2 c0 D0 m^2 / (8 pi^{3/2} l^5).
Emission per atom is dGamma/dw = [Z^2 e^2 / (6 pi^2 eps0 hbar c^3 w)] (1/m^2) d<p^2>/dt times the same atomic/cancellation structure in both models, because both couple to mass density. For DP this reproduces Donadi Eq 4 exactly (V1) and Piscicchia Eq 7 x 8 pi.
**Regime:** for l much larger than the photon wavelength / atomic orbit radii (Q ~ 1/l << k_gamma = E/(hbar c); true for l >~ 0.5 nm at E >= 1 keV), all charges in an atom get the same kick, the CQ spectrum has the DP shape at R0 >> orbit radii (the XENONnT best-fit shape), and the ratio of rates is the ratio of the d<p^2>/dt prefactors. Hence

D0_max^X(l) = (32 pi^2 / 3) (G / hbar) l^5 / (c0 R_b^3),   R_b in the **Penrose** convention.

So the stated l-dependence is l^5 (self-term, no lattice cutoff) for l >~ 0.5 nm. Below l ~ 0.2 nm (Q ~ k_gamma at 1 keV) the cancellation lifts and the prefactor changes by an O(1) to O(Z) factor; the solution is checked against this validity bound.
Edge: l_X^5 = 3 hbar c0 kappa R_b^3 / (32 pi^2 G D2_max).
**Convention rule:** XENONnT / Piscicchia (Diosi) bounds are converted R_b^P = (8 pi)^{1/3} R_b^D = 2.926 R_b^D. Donadi and Majorana (corrected) are taken as already Penrose (Donadi: stated by Piscicchia; Majorana: same rate formula, UNVERIFIED independently).

## 4. Brackets

- R_b^P: **primary = XENONnT 95% CL, 4.5e-10 m (Diosi) -> 1.317e-9 m (Penrose)**; also XENONnT 90% (4.9e-10 -> 1.434e-9), Majorana corrected 2.54e-10, Majorana original 4.94e-10 (reported only as the erroneous value), Donadi 0.54e-10.
- kappa = 1/8 (primary), 1/4. c0 = 0.5, 1 (primary), 2 (as PHY-149). c = 0 (primary), 0.2 (D2_max with LPF cross-correlation c as in PHY-149).
- Secondary variant (not the verdict): D2_max with the Helou-update budget (0.075 fm^2 s^-4/Hz) instead of the total measured 1.74^2 fm^2 s^-4/Hz; D0_min rises 40x and the edge by 40^{1/5} = 2.1.
- ASSUMED: atoms emit incoherently (as Donadi/Majorana/XENONnT); nucleus point-like (not edge-relevant); electron-nucleus cancellation structure identical to DP's (same mass-density coupling); Q << k at the solution.

## 5. Pass / fail rules (stated before any compute)

- **PASS (computation):** an X-ray lower edge is computed for kappa x c0 x c with R_b^P primary, with the stated l^5 dependence, and gates V1-V3 pass:
  - V1: the DP prefactor reproduces Donadi Eq 4 and Piscicchia Eq 7 x 8 pi to 1e-9.
  - V2: the DP heating prefactor 4 sqrt(pi) hbar G m^2/R0^3 reproduces the Donadi heating rate.
  - V3: Helou's printed formula (a (...)^{1/3}) reproduces 40.1 fm and 285.5 fm to 1%.
- **Answer to the question:** YES if the primary X-ray edge exceeds 31.1 pm (the largest PHY-149 approach-A edge at c0 = 1); otherwise NO. If YES, the number is the primary edge with the full bracket range.
- **Claude's ~9 nm** (his Gl^2/hbar DP scaling with sigma = 4.94e5 fm): CONFIRMED if the primary X-ray edge (kappa = 1/8, c0 = 1, c = 0, XENONnT 95%) lies within a factor of 3 of 9 nm, i.e. in [3, 27] nm; REFUTED if outside. The bracket spread will be reported separately.
- **Tension (Claude's LPF-alone ~0.15 nm vs PHY-149's 27 pm):** declared RESOLVED if a stepwise multiplicative chain (Claude's literal scaling -> conversion factor 3 c0/(32 pi^2) -> Helou normalisation / noise-budget replacement) reproduces PHY-149's 27.07 pm within 1.3x. If not, PHY-149 is flagged as possibly in error and the unexplained factor is reported. If PHY-149 is wrong, I will say so plainly.
- Prior art (arXiv 2611.38148): record what it computes versus PHY-147/149/151, including whether it includes heating or X-ray bounds, and which convention its R0 > 5 A (XENON) uses.

## 6. Disclosure

Before writing the rules above I did a hand derivation of the mapping and the edge. With the Majorana-corrected 2.54e-10 m treated as Penrose it gave ~2.3 nm; I then found that the strongest bound is XENONnT (Diosi convention), and with the 8 pi conversion the hand estimate is ~6 nm. The [3, 27] nm rule was fixed with those estimates in view; it is a test of the code and of Claude's scaling, not a blind prediction. No tuning: no parameter is adjusted after seeing results.

## 7. Not done / out of scope

No change to the tau_c working paper. OS26 p. 13 coupling-vs-kernel smearing is still queued. Cross-term corrections for l comparable to atomic size are not computed (the solution is far from that regime).
