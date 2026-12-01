# Verification Summary (`agy/sandbox-test`)

Summary of 5 results from the repository's `README.md`, `RESEARCH_STATUS.md`, and verification certificates, keeping derived calculations, model assumptions, and cited literature distinct.

## Summary of 5 Results

1. **L = 30 matched scalar collar pole existence (`DERIVED`)**
   - **Source file:** `experiments/matched_inverse_reconstruction_2026_10_30/local_pole_certificate.json` (and `experiments/matched_inverse_reconstruction_2026_10_30/local_pole_certificate.py`)
   - **Result:** An exact-rational (`Fraction` on a `10^30` grid) Rouché certificate for `A/C` in the `L_ref = 10` matched `L = 30` scalar kernel proves `zeros_inside = 1` inside a disk of radius `1/10000000000` (`1e-10`) centered near `q = -407.9744557683061 + 12.268491437532663 i`, with `rouche_error_upper = 1.1519056489224546e-17 < linear_term_lower = 5.84765297178397e-09` (`strict_margin = 5.847652960264913e-09`, `exact_inequality: true`). Schwarz reflection supplies the conjugate lower-half-plane pole.

2. **Complete first-sheet additional-zero counts for matched spin-2 kernels (`DERIVED`)**
   - **Source file:** `experiments/spin2_global_count_2026_10_30/results.json` (and `experiments/spin2_global_count_2026_10_30/REPORT.md`)
   - **Result:** Excluding the simple massless zero at `q = 0` (with `cut_boundary_zeros = 0`), the complete first-sheet additional-zero counts for the five explicitly `L_ref = 10` matched spin-2 kernels (`L = 3, 5, 10, 30, 100`) are `1, 1, 0, 2, 2`. Exact `Fraction` certificates supply:
     - `positive_real_root_brackets` isolating 1 positive real zero for `L = 3` (`[60.333030811894226, 60.33303083189423]`) and `L = 5` (`[82.44693907321196, 82.44693909321197]`);
     - `real_axis_Cauchy_Schwarz_certificates` excluding nonnegative real zeros for `L = 30` and `L = 100` (strictly negative discriminants `-3.939081414512882e-05` and `-0.0002129548820053154`), paired with `complex_local_certificates` (Rouché disks of radius `1e-9`, `strict_margin_decimal` `2.373977304936913e-10` and `2.851897022550649e-10`);
     - `uniform_exterior_certificates` excluding zeros for `|q| >= R` at `R = 4096, 6656, 13056, 38656, 128256` (`L = 3, 5, 10, 30, 100`).

3. **Scalar UV tail bounds and infinite-boundary dispersion/moment closures (`DERIVED`)**
   - **Source file:** `experiments/infinite_scalar_dispersion_2026_10_30/results.json` and `experiments/infinite_scalar_dispersion_2026_10_30/REPORT.md` (using global counts from `experiments/scalar_cut_boundary_2026_10_30/results.json`)
   - **Result:** Exact rational `exact_tail_certificates` establish `0 < rho(s) <= K / s^p` for `s >= R` (`R = 4096, 6656, 13056, 38656, 128256`), with `p = 1` for raw/reference (`L = 10`) kernels and `p = 5` for non-reference `L_ref = 10` matched scalar kernels (`L = 3, 5, 30, 100`). Using the complete scalar first-sheet counts (`1, 1, 1, 0, 0` raw; `3, 3, 1, 4, 2` matched), 30 once-subtracted reconstructions close within `6.02e-15` maximum normalized error, 27 absolute reconstructions close within `2.44e-14`, and 16 non-reference matched inverse moment checks (`n = 0, 1, 2, 3`) close within `4.29e-16` relative component discrepancy.

4. **Auxiliary-metric determinant scope and CEV non-equivalence (`ASSUMED`)**
   - **Source file:** `README.md` and `RESEARCH_STATUS.md`
   - **Result:** The audited calculations assume a free, minimally coupled, leading-`N` auxiliary-metric scalar determinant (`M = 1`) with stationary cosmological contacts and four-species Pauli–Villars spectra `z = [1, L, 2L, 5L + 1]` (`L = 3, 5, 10, 30, 100`) having vanishing first three signed moments (plus explicit `L_ref = 10` scalar/spin-2 matching polynomials where labeled). Equivalence to the constrained CEV path integral (with its clock fields and measure) is not established, and passing these identities does not establish physical unitarity, UV completion, experimental validity, or unification.

5. **Genocchi–Hermite divided-difference identity and standard complex-analysis theorems (`CITED`)**
   - **Source file:** `experiments/spin2_stieltjes_2026_10_30/REPORT.md` and `experiments/scalar_cut_boundary_2026_10_30/REPORT.md` (and `experiments/spin2_global_count_2026_10_30/REPORT.md`, `experiments/matched_inverse_reconstruction_2026_10_30/REPORT.md`, `experiments/infinite_scalar_dispersion_2026_10_30/REPORT.md`)
   - **Result:** The simplex-integral representation of a third divided difference (`sum_i c_i f(z_i) = (1/w_0) integral_simplex f'''(Z) d lambda`) used to establish the raw spin-2 Stieltjes representation and scalar above-threshold cut sign is cited from Carl de Boor, *Divided Differences*, Surveys in Approximation Theory 1 (2005), 46–69, eq. (52) (`https://ftp.cs.wisc.edu/Approx/dvdsurvey.pdf`). Rouché's theorem, the argument principle, Cauchy's residue theorem, and Schwarz reflection used in the local/global zero counts and dispersion formulas are cited from NIST DLMF Section 1.10 (`https://dlmf.nist.gov/1.10`).
