# PHY-62: absolute photoemission references and the universal offset (v5.8)

Date: 2026-12-01 (America/Chicago). Supports paper v5.8, Sec. 4 "Absolute references".
Script: [`physics/ossiander_helium_allpass_check.py`](physics/ossiander_helium_allpass_check.py) (ALL PASS).

## What the absolute references assume

- **Ossiander et al., Nat. Phys. 13, 280 (2017)**, doi:10.1038/nphys3941. I read the full text in the
  author-hosted PDF (TUM group page). They measure Δτ = τ_SU − τ_d (helium, direct vs n=2 shake-up) at
  93.9, 97.2, 108.2 and 113.0 eV. They find agreement with a full two-electron TDSE "within the sub-attosecond
  standard error". Then they "employ the theoretical treatment to determine the absolute timing of
  photoemission from the relative measurement". The absolute direct delay (−4 to −6 as) comes from
  simulations in which "the arrival time of the attosecond pulse is known precisely".
  So the "absolute zero of time ... better than 1/25th of the atomic unit" is a **theory-anchored zero**.
  It assumes the TDSE is complete (no release term) and that agreement on a difference validates the
  absolute value.
- **Ossiander et al., Nature 561, 374 (2018)**, doi:10.1038/s41586-018-0503-6. **Abstract only.** The mediaTUM
  PDF is behind a bot check, which I did not bypass. The "atomic chronoscope" "references all measured timings to the
  moment of light-pulse arrival", and adsorbates "act as photoemitters with instantaneous response". The 2017
  paper proposes helium, with its ab initio delay, as the tracer for the absolute zero. Whether the 2018
  chronoscope is anchored that way is **unverified**.
- **Attoclock.** Torlina et al., Nat. Phys. 11, 503 (2015), calibrate the attoclock "using the hydrogen atom",
  where tunnelling is found to be instantaneous (abstract). Kheifets, J. Phys. B 53, 072001 (2020), reviews the
  evidence for zero tunnelling time (abstract). The paper's 10.3 as bound is the experiment minus the
  Coulomb TDSE, so it is the one absolute-type bound that does see a universal delay, under the assumed
  transfer to the laser-referenced offset.

## Verdict

- A **constant offset** (pure delay) cancels in Δτ and sits inside any theory-anchored reference. It is **not
  constrained** by Ossiander 2017/2018.
- An **energy-dependent all-pass** does not cancel. The shake-up electron is 40.8 eV slower, so S = τ_g(E_SU) −
  τ_g(E_d) > 0 is added to Δτ. From Table 1 (experiment − theory: +0.1, +0.4, +0.9, +0.9 as; standard errors
  0.99, 0.85, 1.01, 1.60 as; weighted mean 0.50 ± 0.52 as), neglecting the unquoted theory uncertainty and with E
  the kinetic energy:
  - the 95% profile bound (Δχ² = 2.71 from the best fit) excludes **8.86 as < τ_c < 1178 as**;
  - the sensitivity bound (mean set to zero) excludes **7.35 as < τ_c < 1542 as**.
  - The excluded region is a contiguous window, because at very large τ_c the delay is small at both energies.
  - The best fit is τ_c = 6.1 as (χ² 0.29 vs 1.34 at zero), which is not significant.
- This partly constrains the all-pass. The constraint is comparable to the attoclock 10.3 as ceiling, with
  different assumptions. It does **not** reach the motivating range: S = 0.1 zs at 0.35 as and 1.7–2.3 zs at
  0.90 as.

## Script output

```
kinetic energies direct: [69.3 72.6 83.6 88.4]  shake-up: [28.5 31.8 42.8 47.6]
residuals exp-theory (as): [0.1 0.4 0.9 0.9]  weighted mean 0.500 +- 0.515 as
chi2 at tc=0: 1.342 ; best fit tc=6.12 as, chi2=0.294
95% upper limit (dchi2=2.71 from best fit): tc < 8.86 as
95% sensitivity bound (mean set to zero, dchi2=2.71): tc < 7.35 as
max over the S curve: S peaks at 16.90 as for tc=56.7 as
tc= 0.35 as: S per line (as) = [0.0001  0.00011 0.00013 0.00014]
tc= 0.90 as: S per line (as) = [0.00167 0.00179 0.00216 0.00232]
tc= 1.00 as: S per line (as) = [0.0023  0.00245 0.00296 0.00318]
tc= 2.00 as: S per line (as) = [0.01818 0.01938 0.02333 0.02503]
tc= 5.00 as: S per line (as) = [0.26605 0.28142 0.32922 0.3483 ]
tc=10.30 as: S per line (as) = [1.85229 1.91225 2.04778 2.07834]
ALL PASS
excluded window (dchi2>2.71 from best fit): 8.86 as < tc < 1178 as
excluded window (sensitivity, mean zero): 7.35 as < tc < 1542 as
window contiguous: yes
```
