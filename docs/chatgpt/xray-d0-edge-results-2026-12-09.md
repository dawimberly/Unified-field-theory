# PHY-151 results: X-ray ceiling on Gaussian-smeared CQ D0 (2026-12-09, PRELIMINARY)

Prereg: [xray-d0-edge-prereg-2026-12-09.md](xray-d0-edge-prereg-2026-12-09.md) (commit 6634048, pushed before compute). Script: physics/phy151_xray_d0_edge.py. Raw: /workspace/uft-work/runs/phy151/results.json (box only). Every value is labelled; all results PRELIMINARY.

## Verdict

**YES.** The X-ray spontaneous-emission bound raises the lower edge of the Gaussian-smeared CQ window from PHY-149's 27-31 pm to **l_X = 6.2 nm** (DERIVED; kappa = 1/8, c0 = 1, c = 0, XENONnT 95% CL), **198x** the 31.1 pm PHY-149 edge. Bracket range with the XENONnT bound: **5.1-8.6 nm** (kappa 1/8-1/4, c0 0.5-2, c 0-0.2, 95% and 90% CL). **Claude's ~9 nm is CONFIRMED by the prereg rule** (primary 6.2 nm is in [3, 27] nm; ratio 0.69). Updated window: **[~5-9 nm, 35-50 um]** (upper edge from PHY-147, unchanged), up from [~30 pm, 35-50 um]; it now sits within a factor ~1.6 of PHY-134's ~10 nm, without LVK.

## Gates (all PASS)

- V1 (DERIVED vs CITED): the derived DP emission prefactor 4 sqrt(pi)/(6 pi^2) = 0.119725 equals Donadi Eq 4 (2/(3 pi^{3/2})) and Piscicchia Eq 7 x 8 pi to 1e-16.
- V2 (DERIVED, numerical): DP diffusion 4 sqrt(pi) hbar G m^2/R0^3 and white-D0 diffusion 3 hbar^2 c0 D0 m^2/(8 pi^{3/2} l^5) reproduced by direct k-integrals to <1e-6.
- V3 (CITED formula, reconstructed from garbled text): sigma = a (2 hbar G rho/(3 sqrt(pi) M S_a))^{1/3} gives 40.13 fm (S_a = 5.2 fm s^-2/sqrt(Hz)) and 285.6 fm (Delta S_a,Brown = 0.075 fm^2 s^-4/Hz), matching 40.1 and 285.5 fm to 0.07% and 0.03%.

## The mapping (DERIVED) and l-dependence

D0_max^X(l) = (32 pi^2/3)(G/hbar) l^5/(c0 R_b^3), R_b in the **Penrose** convention. Edge: l_X^5 = 3 hbar c0 kappa R_b^3/(32 pi^2 G D2_max), i.e. l_X ~ R_b^{3/5} (c0 kappa)^{1/5} D2_max^{-1/5}. It is a nucleus self-term; the l^5 law holds for all l >~ 0.5 nm (Q ~ 1/l << k_gamma = E/(hbar c)); at the solution l k_gamma(1 keV) = 31, so the regime check passes (ASSUMED incoherent atoms, same cancellation structure as DP). There is no lattice cutoff, unlike LPF heating.
**Convention (CITED):** the strongest bound, XENONnT, is in the Diosi convention (their Supplement), which is 8 pi weaker than Donadi/Majorana (Piscicchia et al.). It converts as R_b^P = (8 pi)^{1/3} R_b^D = 2.926 R_b^D. Claude's literal scaling took 4.94e-10 m as the bound without conversion.

## Edges l_X (nm), kappa x c0 x c

| Bound (Penrose R_b) | kappa | c = 0, c0 = 0.5 / 1 / 2 | c = 0.2, c0 = 0.5 / 1 / 2 |
|---|---|---|---|
| **XENONnT 95% CL**, 4.5e-10 (Diosi) = 1.32e-9 (primary) | 1/8 | 5.37 / **6.17** / 7.08 | 5.13 / 5.90 / 6.77 |
| | 1/4 | 6.17 / 7.08 / 8.14 | 5.90 / 6.77 / 7.78 |
| XENONnT 90% CL, 4.9e-10 = 1.43e-9 | 1/8 | 5.65 / 6.49 / 7.45 | 5.40 / 6.21 / 7.13 |
| | 1/4 | 6.49 / 7.45 / 8.56 | 6.21 / 7.13 / 8.19 |
| Majorana corrected (erratum PRL 130, 239902), 2.54e-10 | 1/8 | 2.00 / 2.30 / 2.64 | 1.91 / 2.20 / 2.52 |
| | 1/4 | 2.30 / 2.64 / 3.03 | 2.20 / 2.52 / 2.90 |
| Majorana original (erroneous), 4.94e-10 | 1/8 | 2.98 / 3.42 / 3.93 | 2.85 / 3.27 / 3.76 |
| Donadi 2021, 0.54e-10 | 1/8 | 0.79 / 0.91 / 1.04 | 0.75 / 0.87 / 1.00 |

All use D2_max from the LPF total measured floor as in PHY-147/149 (4.823e-13 at c = 0, 6.029e-13 at c = 0.2). Even the weakest bound (Donadi, ~0.9 nm) lies above PHY-149's edge.
**Secondary variant (not the verdict):** if D2_max and the heating budget instead use the Helou-update Brownian-uncertainty budget (0.075 fm^2 s^-4/Hz, 40x smaller than the measured floor), the primary edge becomes 12.9 nm (x 40^{1/5} = 2.09).

## Tension: Claude's LPF-alone ~0.15 nm vs PHY-149's 27 pm: RESOLVED, PHY-149 is not in error

Chain on l (kappa = 1/8, c0 = 1, c = 0, D0_min = 2.59e11):

| Step | l |
|---|---|
| Claude's literal scaling, l^5 = D0_min hbar sigma^3/G with sigma = 285.5 fm | 0.0990 nm (he quoted ~0.15 nm; x1.51, his exact input is UNVERIFIED) |
| x conversion (3 c0/(32 pi^2))^{1/5} = 0.394 (the "O(10)" he did not track is actually 32 pi^2/3 = 105 in D0, 2.5 in l) | 39.0 pm |
| x Helou normalisation (the DP bound recomputed with the Penrose kernel on the same Au/Pt lattice is 1.86x higher in sigma than Helou's 285.5 fm; the rate differs by 6.46 ~ 2 pi) ^0.6 = 1.45 | 56.7 pm |
| x noise budget (285.5 fm used Delta S_a,Brown = 0.075 fm^2 s^-4/Hz, a Brownian-level uncertainty; PHY-147/149 use the total measured 1.74^2 fm^2 s^-4/Hz, 40x larger, sigma 3.43x smaller) ^0.6 = 0.477 | **27.04 pm** |
| PHY-149 approach A, point nuclei, same input | 27.07 pm (ratio 0.999) |

By the prereg rule (within 1.3x) the tension is resolved. Not independently resolved: the origin of Helou's 2 pi normalisation difference (their convention or approximations; irrelevant to PHY-149, which is DP-independent) and Claude's extra 1.5x.
Note that Claude's X-ray 9 nm figure survives for a different reason: two errors partly cancel: the missing conversion (x0.39) and the missing convention/bound choice (4.94e-10 treated as Penrose; XENONnT 4.5e-10 Diosi = 1.32e-9 Penrose, x1.80). Net 8.68 nm -> 3.42 nm -> 6.17 nm. Also **the "4.94e5 fm" he quoted is the pre-erratum Majorana number as repeated by arXiv 2411.17588; the corrected Majorana bound is 2.54e5 fm (Penrose), and the current best, XENONnT, is 4.5-4.9e5 fm in the Diosi convention (1.3-1.4e6 fm Penrose).**

## Prior art: arXiv 2611.38148 (Braccini, Panella, Serafini, Bose, Oppenheim) — read in part (text grep of the sections on smearing, X-ray, LPF; not a full read)

- Same framework: decoherence-diffusion trade-off, Gaussian smearing at R0 (their Eq 8), minimal noise floor given by the DP kernel D*. Same LPF inputs: 1.7 fm s^-2/sqrt(Hz), R = 28.5 mm, d = 376 mm, M = 1.928 kg (Eq 40-41).
- **It does not compute our squeeze** (D0_max from interferometers x D2_max from LPF vs kappa). It computes the distance of single experiments from the minimal noise floor: LPF is nu_dd ~ 5.4e4 above (amplitude, ~5 orders), and the 87Rb atomic-fountain decoherence is 1.99e23 above, using the DP kernel and the ultralocal kernel, as functions of R0/d (Fig 7). So no overlap with PHY-147's Panda/Pedalino squeeze; the LPF part uses the same inputs and agrees in sign (existing data do not reach the floor).
- **Bounds on R0:** uses X-ray emission (XENON, ref [91]) as "R0 >~ 5 A for the Gaussian kernel" and short-range gravity R0 <~ 1.7 mm, i.e. a window 5 A <~ R0 <~ 1.7 mm for the **DP** Gaussian smearing. It applies that DP bound to the smearing scale generally. It does not compute the ultra-local-D0 X-ray ceiling (the PHY-151 mapping, which for D0 at the trade-off minimum sets l >~ 6 nm, 12x higher than 5 A) and does not (in the parts I read) compute D0 momentum-diffusion heating of the LPF test mass (PHY-149).
- Mentions heating only as the motivation for smearing (refs [89,100]). Whether its LPF bound uses the total or Brownian-uncertainty noise: it uses the measured differential-acceleration PSD, so it matches PHY-147's total floor. UNVERIFIED beyond the sections read.
- Agreement/disagreement: consistent with PHY-147/149/151 on inputs and with PHY-151's direction (the X-ray bound is the binding lower constraint); its 5 A is a DP-kernel number and is not the same thing as the 6 nm CQ edge computed here.

## Answers to the prereg and open items

- Confirm Claude's ~9 nm: **CONFIRMED** (6.17 nm, ratio 0.69; whole XENONnT bracket 5.1-8.6 nm lies in [3, 27] nm). Deciding measurement: the XENONnT bound in the Diosi convention; if the true convention mapping differs by 8 pi the edge moves by 1.8x.
- The ~9 nm estimate was right by compensating errors, not by correct scaling; the corrected number is 6.2 nm.
- PHY-134's ~10 nm, without LVK: now within a factor 1.6 (secondary variant 12.9 nm brackets it).

## Assumptions and limits (PRELIMINARY)

ASSUMED: incoherent emission from atoms; XENONnT spectral shape (R0 >> orbit radii) equals the CQ shape for l >> 0.5 nm; Majorana/Donadi in the Penrose convention (stated for Donadi by Piscicchia; Majorana uses the same rate formula, not independently verified); the Gaussian-smeared ultra-local ansatz only; D2_max saturated at kappa/D0. UNVERIFIED: Helou's DP formula was reconstructed from garbled text (it reproduces both published numbers); Claude's exact inputs for 0.15 nm. OS26 p. 13 coupling-vs-kernel smearing is still queued. No tau_c paper change.

**SEE ERRATA (PHY-152):** [errata-claude-review-phy151-2026-12-09.md](errata-claude-review-phy151-2026-12-09.md) — edge ~6.2 nm only for the frame-fixed, temporally white, mass-proportional Gaussian CQ model; 95% sweep is 5.13-8.14 nm, 90% sweep 5.40-8.56 nm (the quoted 5.1-8.6 nm mixed CLs); "~9 nm confirmed" is not independent confirmation; Braccini et al. DO analyze Panda.
