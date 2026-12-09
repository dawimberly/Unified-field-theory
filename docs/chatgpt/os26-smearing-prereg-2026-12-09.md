# PHY-153 preregistration: does OS26 smear the coupling m-hat or only the D0 kernel? (2026-12-09)

**Status:** PREREGISTRATION, committed and pushed before the deep read of arXiv 2605.05375 (OS26) page 13 and the defining equations in this session. PRELIMINARY. Labels: CITED / DERIVED / ASSUMED / UNVERIFIED.

## 1. The one question
In OS26, does the smoothing of the Phi variance around p. 13 smear the coupling m-hat (the Lindblad/jump operators and the Newtonian drift both use m_l = rho_l, so D0 ~ e^{-k^2 l^2} and D2 can be white), or does it smear only the D0 decoherence kernel while the coupling stays local (so positivity forces D2(k) ~ e^{+k^2 l^2} and the exclusion returns, PHY-145-type, about -6 dex)? Third possibility: the paper leaves it as a free modelling choice.

## 2. Disclosure
PHY-147, PHY-149 and PHY-151 (window about [6 nm, 35-50 um]) all **assumed the COUPLING reading** (Gaussian-smeared m-hat in both the decoherence and the drift, D2 white and saturated at kappa/D0). PHY-145 used the opposite, local-coupling reading for OS26's n=0 ultra-local kernels. I read parts of OS26 in PHY-145, but I have not previously read p. 13 for this specific question. Claude's review also flagged that smearing m-hat in the rest frame breaks covariance.

## 3. Decision rule (fixed before the deep read)
- **COUPLING:** the paper's equations show the smeared mass density entering the Lindblad/jump operators and the Newtonian drift (or the backreaction term) together, or the paper explicitly states that the smoothing is of m-hat.
- **KERNEL-ONLY:** the equations smooth only D0(x,y) with m-hat local, or the paper states that D2 must grow at high k.
- **UNDETERMINED:** both are allowed, or it is not stated (free modelling choice).
- A mixed reading (jump operators smeared, drift local, or the reverse) is classified by what it forces on D2: it counts as COUPLING only if drift and jump share the same smoothing; otherwise KERNEL-ONLY-type.

## 4. Implications for the window
- COUPLING: PHY-147/149/151 window [~6 nm, 35-50 um] survives as a conditional window (for the frame-fixed, white, mass-proportional model).
- KERNEL-ONLY: the window dies; the exclusion returns at the PHY-145 level (about -6 dex at the relevant l, to be restated from PHY-145/147); the lower edge computed from D0_min = kappa/D2_max no longer applies because D2(k) ~ e^{+k^2 l^2} is not white.
- UNDETERMINED: window conditional on an assumption the paper does not make; to be reported as such, with the explicit assumption required.

## 5. Does positivity alone force a reading?
Prediction before the read (to be checked by derivation): **No.** The OS26 condition D0 >= 64 pi^2 G^2/D2 (condition 2a) is a statement about the kernels D0, D2 per mode. With a smeared coupling m_l, D0 and D2 enter multiplied by |rho~_l(k)|^2 (jump) and rho~_l(k) (drift), so the per-mode product is rescaled consistently and the white saturation D0 D2 = kappa is allowed. With a local coupling and smoothed D0 only, positivity forces D2(k) >= kappa/D0(k) ~ e^{+k^2 l^2}. Both are algebraically consistent; positivity selects D2 given the reading but does not by itself choose the reading. If the paper's derivation instead fixes the reading, that decides it.

## 6. Method
1. Fetch OS26 (arXiv abs/pdf); read p. 13 and the defining equations (master equation, positivity condition, covariance); quote with equation numbers.
2. Short derivation: master equation with local m-hat and smoothed D0, mode-by-mode trade-off giving D2(k); then smeared m-hat; then check covariance of each.
3. Cross-check against Braccini et al. arXiv 2611.38148 Eq 8.
4. Verdict per section 3. No tuning; no numerical window recomputation beyond restating PHY-145 / PHY-147 numbers (CITED from repo notes) if KERNEL-ONLY.
