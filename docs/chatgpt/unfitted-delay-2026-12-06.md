# Can the model time unit be mapped to SI without a fit? (PHY-89, 2026-12-06)

Script [`physics/unfitted_delay.py`](physics/unfitted_delay.py), results [`physics/unfitted_delay_results.txt`](physics/unfitted_delay_results.txt).

**Verdict: no unique untuned map exists.** Every candidate map needs at least one free physical choice, and ΔD for a 3× pulse pair
(200 vs 600 as) changes by a factor of about 40 between the two most natural choices (0.049 as against 1.9 as). That is a legitimate
negative result: the model gives the *shape* (a fold-like power law), not a number in attoseconds.

## Inputs (sources fetched this session)
- **CITED (CODATA 2022, [NIST allascii.txt](https://physics.nist.gov/cuu/Constants/Table/allascii.txt), fetched 2026-12-06):**
  c = 299 792 458 m/s (exact); Bohr radius a₀ = 5.291 772 105 44×10⁻¹¹ m; reduced Compton wavelength = 3.861 592 6744×10⁻¹³ m;
  classical electron radius = 2.817 940 3205×10⁻¹⁵ m; m_e c² = 8.187 105 7880×10⁻¹⁴ J.
- **From committed repo files (the project's own results, DERIVED there):** delays at six ramp times, T = 80–800 code time units, with the
  fold-like fit β = 0.258 ± 0.024 (mid threshold; `spin_orbit_drive_results.txt`); knot energy 1.2025 and pinned barrier 0.1547 (grid B);
  rms knot size 2.185 L₀ (grid A).
- No recalled values. The attosecond window 0.35–0.9 as and the pulse durations 200 and 600 as are the paper's own numbers.

## Where the free choices enter (DERIVED structure)
The committed runs use code units with stiffness A = 1 and Skyrme coefficient B = 1, so the length unit is L₀ = √(B/A) and the energy
unit is √(AB). Two free dimensional parameters (A, B) and a time unit must be pinned:
1. **Length:** which physical length equals L₀. Nothing in the model selects it. (Choosing the knot's rms size, 2.185 L₀, instead of L₀
   changes every t₀ below by the same factor of 2.2, so it is a further free choice, not a fix.)
2. **Time:** t₀ = L₀/c holds if the field is Lorentz invariant with unit damping rate c/L₀ in the overdamped runs. This is ASSUMED. The
   overdamped exponent was computed with a friction that is not fixed by c; underdamped runs used η = 0.2 (ASSUMED), so the friction is a
   second free choice. Only the Lorentz-invariant choice is tried here.
3. **Pulse and drive:** P2 and P3 from the paper (pulse duration τ is the ramp time; time zero at the pulse centroid), and the committed drive
   depth 1.5 Ω_c (ASSUMED). The law is extrapolated beyond the fitted range T = 80–800 (ASSUMED).

Map (DERIVED given those choices): D(τ) = t₀·B·(3t₀/τ)^(−β), with B the prefactor of the delay law D = B r^(−β) fitted to the committed
model delays (B = 7.10 at the mid threshold, **FITTED** to model data, not to the attosecond window). D scales as t₀^(1−β), so the unit
matters.

## Result: ΔD for three physically motivated length choices
(t₀ = L₀/c; mid threshold β = 0.258; brackets show the threshold-bracket range β = 0.33…0.17. All **DERIVED given the ASSUMED choices**.)

| L₀ set equal to | L₀ (m) | t₀ (as) | D(200 as) | D(600 as) | **ΔD (3× pair)** | ΔD range over threshold bracket | model time covered |
|---|---|---|---|---|---|---|---|
| Bohr radius a₀ | 5.29×10⁻¹¹ | 0.1765 | 5.8 as | 7.7 as | **1.9 as** | 0.93–3.1 as | T = 1.1–3.4×10³ (fit: 80–800, mild extrapolation) |
| reduced Compton wavelength | 3.86×10⁻¹³ | 0.00129 | 0.15 as | 0.20 as | **0.049 as** | 0.016–0.11 as | T = 1.6–4.7×10⁵ (far outside the fit, UNVERIFIED) |
| classical electron radius | 2.82×10⁻¹⁵ | 9.4×10⁻⁶ | 0.0039 as | 0.0052 as | **0.0013 as** | 0.0003–0.004 as | T = 2–6×10⁷ (far outside the fit, UNVERIFIED) |

- The Compton and classical-radius rows extrapolate the power law by 2–5 orders of magnitude in T. Treat them as order-of-magnitude only.
- Side result (DERIVED, conditional on a further ASSUMED choice, knot rest energy = m_e c²): the committed phase-pinned barrier is 0.129 of the
  knot energy (grid B; 0.134 on grid C, not converged), i.e. about 66 keV, far above atomic energy scales. The orientation barrier would not be a
  small perturbation on atomic binding.

## Comparison with 0.35–0.9 as (made only after the derivation)
- Bohr radius: D(200 as) = 5.8 as, about 6–17× above the window. ΔD = 1.9 as is above the paper's own predicted span 0.107–0.398 as for the
  3× pair and at or above the 95 % residual bounds quoted in the paper (1.7 as for a 1/E form, 3.6 as for E^(−1/2)). Under these choices the model is
  already in tension with the existing helium residual (conditional on P2, P3 and the Lorentz-invariant time unit; not a refutation of the
  switch, because the mapping is not unique).
- Reduced Compton: D = 0.15–0.20 as, below the window, and ΔD = 0.049 as is below the paper's kill criterion |ΔD| < 0.1 as.
- Classical radius: far below any measurable level.
- Post-hoc only, **not a prediction (FITTED in spirit)**: D(200 as) = 0.35–0.9 as would need t₀ = 0.0040–0.014 as, L₀ = 1.2–4.3×10⁻¹² m
  (0.023–0.081 a₀). That is about 3–11 reduced Compton wavelengths; no independent physical scale picked here lands there, and the
  model gives no reason to choose one. Matching the window would therefore be a fit.

## What would have to change to get a real prediction
- A physical reason to fix L₀ (and friction) independently: a named material or field with measured DMI and Skyrme stiffness, or a derivation of
  the Skyrme coefficient from a microscopic theory. None exists in the repository, and none was sourced here.
- A converged barrier and exponent (grid A only for the dynamics; the barrier is not grid-converged, Sec. 7.6 of the spin–orbit note).
- A derived pulse-to-drive map (P2, P3, drive depth).

**Labels:** CITED: CODATA values, Sutcliffe normalisation. DERIVED: the scaling D ∝ t₀^(1−β), the table given the ASSUMED choices, the
barrier/knot-energy ratio. ASSUMED: L₀ options, t₀ = L₀/c, unit damping, P2/P3, drive depth 1.5 Ω_c, extrapolation. FITTED: B and β to the model's own delays.
UNVERIFIED: any physical identification of L₀; the Compton and classical-radius rows (far extrapolation). No outreach.
