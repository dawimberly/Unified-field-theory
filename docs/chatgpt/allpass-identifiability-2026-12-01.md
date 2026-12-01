# Identifiability of the all-pass delay against atomic backgrounds (2026-12-01)

Script: [`physics/allpass_identifiability.py`](physics/allpass_identifiability.py) (NumPy only, deterministic seeds, prints ALL PASS; reuses `tg_allpass` from [`allpass_streaking_spec.py`](physics/allpass_streaking_spec.py)). Triggered by the second external GPT review of v5.2 (identifiability, “d_i = u + a_i”).

## Setup (paper convention, E = photoelectron kinetic energy)

Observable S(E) = d(E_lo) − d(E), d = u(E; τ_c) + a(E), u = all-pass delay 2τ_a/(1+(Eτ_a/ħ)²), τ_a = τ_c/2. The script reproduces the paper's Table 1 values (and the reviewer's recomputation) to 0.01 zs: 223.52/829.01, 297.96/876.80, 322.18/888.36 zs.

**Constant.** A clock offset cancels in S. A constant in S is the unknown atomic delay of the slow line a(E_lo). In an *absolute* measurement (attoclock-type) a constant would be degenerate with a clock offset. The fits below keep a free constant (conservative); a “tied” variant without it is also in the script.

**Atomic basis and provenance.**

| Term | Status | Source |
|---|---|---|
| Coulomb Wigner delay dσ_L/dE, σ_L = arg Γ(L+1−iZ/k) ≈ −ψ(L+1)Z/k → ψ(L+1)Z/k³ ∝ E^(−3/2) | **DERIVED** from a **FETCHED** definition | Dahlström et al., Chem. Phys. 414, 53 (2013), arXiv:1112.4144: “σ_L = arg[Γ(L+1−iZ/k)] is the Coulomb phase-shift”; numerical check in the script: log-log slope of dσ_0/dE between 1 and 10 keV = −1.489 (≈ −3/2 plus the O(y³) correction) |
| Coulomb–laser delay τ_cc ≈ φ_cc/ω, φ_cc^(soft) = arg[(2k²/ω)^(iZω/k³) Γ(2+iZω/k³)] → (Z/k³)[ln(2k²/ω)+ψ(2)] ∝ E^(−3/2)(a + b ln E) | **DERIVED** from **FETCHED** Eqs. (23), (45) | same paper: “it is the product Zω/k³ which determines the size”; τ_cc ≈ [φ_cc(κ>) − φ_cc(κ<)]/(2ω) |
| E^(−1/2) | **ASSUMED** | not a Coulomb-phase form: it is a size/r÷v-type delay. It is the paper's earlier one-parameter comparison form. **The paper's v5.2 statement that it “holds in a Coulomb-like regime” is not supported by the fetched source; v5.3 corrects this.** |
| E^(−1) | **UNVERIFIED** | generic short-range term, no derivation |
| constant | see above | slow-line atomic delay |

The review's suggestion “Coulomb-phase term ∝ E^(−1/2)·ln” does not match the fetched source: the Coulomb forms are E^(−3/2) and E^(−3/2) ln E. Real keV delays also contain the short-range part δ_L(k) of the phase shift (same source), which none of these bases covers.

## Results (noiseless data = u only, i.e. every atomic effect fitted away: the worst case for the signal)

σ_req = per-point σ at which background-only is rejected at Δχ² = 9 (k = 1: τ_c fixed or one extra parameter); k = 2 (Δχ² = 11.83, exact 2-dof 3σ) gives σ_req × 0.872. E_lo = 10, 50, 100 eV change σ_req by < 0.01 % in the free-constant fits (the slow line enters only through the free constant). `*` = absorbed (background has ≥ N parameters, or σ_req < 10 zs: > 7× tighter than the paper's tightest 3σ spec of 74.5 zs and ~1000× tighter than the ~10 as demonstrated).

σ_req (zs), E_lo = 10 eV, free constant + listed terms:

| τ_c | grid | const only | E^−1/2 | E^−1 | Coulomb pair | E^−1/2, E^−1 | E^−1/2 + Coulomb pair | all four |
|---|---|---|---|---|---|---|---|---|
| 0.35 as | N=6 (1–12.8 keV) | 94.2 | 20.3 | 33.5 | 9.4* | 5.6* | 4.1* | 0.1* |
| 0.35 as | N=12 (0.2–12.8 keV, through E_1/2) | 135.2 | 79.3 | 102.0 | 69.6 | 30.5 | 10.2 | 9.4* |
| 0.35 as | N=13 (dense 1–13 keV) | 126.8 | 29.2 | 47.9 | 13.0 | 8.6* | 6.3* | 1.0* |
| 0.90 as | N=6 | 185.3 | 27.9 | 14.3 | 9.6* | 13.9 | 1.2* | 0.3* |
| 0.90 as | N=12 | 370.3 | 130.1 | 205.8 | 82.9 | 48.9 | 42.3 | 6.5* |
| 0.90 as | N=13 | 238.5 | 38.4 | 19.0 | 12.8 | 18.5 | 1.8* | 1.4* |

Residual of the best background-only fit (rms / max, zs; 0.35 as, N=6): E^−1/2 24.9 / 38.3; E^−1 41.0 / 60.1; Coulomb pair 11.6 / 17.6; {E^−1/2, E^−1} 6.8 / 9.3; + Coulomb 5.1 / 7.6; all four 0.15 / 0.23. N=12: 68.7 / 103; 88.3 / 136; 60.3 / 90.2; 26.4 / 51.3; 8.8 / 14.4; 8.1 / 13.8.

“Tied” variant (no free constant, slow line at 100 eV obeys the asymptotic forms; 0.35 as): N=6 σ_req = 79.9 (E^−1/2), 36.0 (Coulomb pair), 14.5 (E^−1/2, E^−1) zs; N=12: 105.9, 95.2, 51.4 zs.

## Multi-channel (shared u, independent coefficients, same functional basis)

* Differences cancel u **exactly**: d_i − d_j = B(c_i − c_j). Regressing a difference onto [background, u] gives a u-coefficient of −7e−15; ∂(difference)/∂τ_c = 0, so the Fisher information on τ_c from differences is zero for any basis.
* A joint fit (shared τ_c, independent c_i) gains only √M: M = 3 gives σ_req = 120.6 zs vs 69.6 zs for one channel (Coulomb pair, N = 12, 0.35 as). Extra channels act as repeated measurements, not as extra constraints.
* With a Gaussian prior on each shape term (theory uncertainty X at 1 keV; ASSUMED model; generalised least squares), σ_req returns to the no-shape-background value only for X ≲ 0.03–0.1 as. For X ≥ 0.5 as it is already at the free-background value (e.g. N = 6, 0.35 as, Coulomb pair: 9.7 zs at X = 0.5 as, 54.5 zs at 0.1 as, 91.2 zs at 0.03 as, 94 zs as X → 0; the paper quotes demonstrated theory levels of ≲ 5 as and ~30 as). This assumes the theory error lies in the span of the basis, which is optimistic.

## Monte Carlo calibration of the free-n test (N = 6, 0.35 as, E_lo = 10 eV)

Statistic T = (RSS_power-law − RSS_all-pass)/σ², power law A(E_lo^−n − E^−n) with free n (grid incl. log limit), all-pass with τ_c free (0.02–3 as). The models are non-nested; the all-pass has one free parameter, the power law two. 4×10⁴ trials per σ, Gaussian noise; null truth = best-fit power law to the noiseless all-pass (n = 0, rms 87.5 zs).

| σ (zs) | null 99.73 % quantile of T | median T under all-pass | P(T > null quantile) |
|---|---|---|---|
| 45 | 3.98 | 22.6 | 0.98 |
| 62.3 | **7.25** (nominal 11.83) | **11.78** | **0.75** |
| 80 | 7.62 | 7.11 | 0.46 |
| 100 | 7.33 | 4.52 | 0.25 |

σ for 50 % / 84 % / 97.5 % power at the 3σ null threshold: **77.6 / 56.9 / 45.1 zs**. At the nominal Δχ² = 11.83 figure (62.3 zs) the median statistic under the all-pass (11.78) matches the nominal threshold, but the MC null threshold is lower (7.25), so power at the MC-calibrated 3σ level is 75 %; 50 % power needs the looser σ ≈ 78 zs. A separate check (N = 12, const + E^−1/2 background, τ_c scanned with amplitude fixed): the 99.73 % null quantile of the improvement from adding u(τ_c) is 7.64 (< 9), so Δχ² = 9 is not anti-conservative there.

## Verdict

* **Not closed, but strongly basis-dependent.** If the atomic term is confined to 2–3 smooth terms plus a free constant, a residual survives and a 3σ detection of τ_c = 0.35 as needs σ ≈ 6–100 zs per point (N = 6/13 grids: 6–48 zs; the N = 12 grid reaching down to 0.2 keV: 31–102 zs; 0.9 as: 10–206 zs). That is up to ~13× tighter than the paper's Table 1 (74.5–107 zs), which assumes a known atomic term.
* **Fully absorbed** if the background has ≥ N parameters (all four terms + constant on N ≤ 6 points) or the four-term set on the dense grids (σ_req ≲ 10 zs, i.e. > 7× below Table 1). Two high-energy lines or a handful of points through E_1/2 cannot discriminate against a flexible background.
* **What drives the answer:** (i) the number of background terms relative to N; (ii) whether the grid extends well below E_1/2 (the sigmoid in log E is the one feature power laws mimic poorly: N = 12 with 0.2–1 keV points keeps σ_req at 30–100 zs for ≤ 3 terms); (iii) the E^−1/2 and E^−1 terms are not Coulomb-phase forms; with only the derived Coulomb pair σ_req is 9–70 zs (0.35 as); (iv) the slow-line energy does not matter once a free constant is allowed.
* **Cross-channel comparison cannot help by itself** (exact cancellation); more channels help only through independent atomic constraints (calculation, a constrained model, or an absolute timing reference).
* Not tested: noise in the atomic fit coefficients beyond the Gaussian-prior model; short-range δ_L(k); resonances and Cooper minima; correlated systematics; non-Gaussian errors.
