# Polar-jet test, stage 2: magnetic-style field and Kerr-like dragging (2026-12-04)

Script: [`physics/polar_jet_field_test.py`](physics/polar_jet_field_test.py) (imports the stage-1 helpers from
[`physics/polar_jet_test.py`](physics/polar_jet_test.py)). Stage 1: [polar-jet-test-2026-12-04.md](polar-jet-test-2026-12-04.md).

Labels: **DERIVED** = computed here (this script, or algebra shown here); **ASSUMED** = model choice; **CITED** = from a
source fetched this session (URL given); **FITTED** = none used; **UNVERIFIED** = stated but not checked.
No parameter was tuned to get a result; every run in the grid below is reported.

## Plain verdict

**Honest negative for a jet.**

1. **No mass jet in any variant (DERIVED).** In all 27 coarse runs (field off/on, uniform or monopole field, spin 0/1/2,
   Lense–Thirring dragging, Kerr-like dragging profile) the radial mass flux is inward at every probed angle and shell;
   the largest "outward" j_r anywhere in the probe region is still negative (−5e-8 … −1.2e-2). Fields and dragging only
   change *how much* falls in at the poles vs the equator, by ≤0.6 % for ℓ = 0.
2. **A polar-favoured outward Poynting term exists, but only kinematically (DERIVED under ASSUMED ideal closure).** For
   a spinning (ℓ = 1) sink in a uniform axial field the rotational term S_rot = −v_φ B_φ B_p is outward and 1.75× stronger
   per steradian at the poles than at the equator. But:
   - it scales with spin as ≈ Ω_H^0.74 per unit inflow (and *decreases* in absolute terms from ℓ = 1 to ℓ = 2),
     not as Blandford–Znajek's Ω_H² (CITED);
   - it is **linear** in the field flux Φ (B_φ is made by the accretion charge current, not by field-line winding),
     not ∝ Φ² (CITED BZ2);
   - it is outward net over the polar caps only if B0 < 3q — i.e. only when the field is *weaker* than a free charge
     parameter. Above that the inward advective term (frozen field dragged in with the flow) wins. Direction depends on
     a free parameter, so it is not a prediction.
   - In the split-monopole geometry the same term is **equator-favoured** (pole/eq per sr ≈ 0.5–0.8).
3. **Dragging alone does nothing jet-like (DERIVED).** Lense–Thirring dragging on a non-rotating (ℓ = 0) fluid is
   exactly inert at first order (identical to the spin-off control to within time scatter); on a rotating (ℓ = 1) fluid it
   *reduces* inflow (Q8 18.26 → 12.22 as J 0 → 2) with no outflow. The Kerr-like v_φ ∝ sin^p θ profile reduces inflow by
   ≤ 4 % and makes it very slightly *more* polar (pol/eq 1.0061), the opposite of a jet.

So the repulsive-superfluid sink, coupled to a frozen poloidal field in the test-field limit, does **not** reproduce the
BZ mechanism. Getting BZ-like behaviour would require field lines that are wound up by the rotating "horizon" (B_φ ∝ ΩΦ),
which this frozen-field test cannot do by construction — see "Next test".

## Design (ASSUMED unless marked)

- Same axisymmetric defocusing Gross–Pitaevskii fluid as stage 1: ψ = f(ρ,z) e^{iℓφ}, units ħ = m = g = n0 = 1
  (c_s = ξ = μ = 1). Absorbing sink Γ = G0 exp(−(r/Rs)^4), G0 = 4, Rs = 1.5 (equatorial acoustic horizon r_h ≈ 1.88,
  DERIVED in stage 1); sponge reservoir for r > 18, box R = 40, sink ramp T_ramp = 20, run to T = 150, RK4,
  conservative half-grid differences. Static start state from fixed-μ imaginary-time 2D relaxation (relax_res column).
- Generalised centrifugal potential U = (ℓ − Ψ_c)²/(2ρ²) + Vx, azimuthal velocity v_φ = (ℓ − Ψ_c)/ρ. This is the exact
  axisymmetric reduction of ½(−i∇ − A)² for an azimuthal vector potential A_φ = Ψ_c/ρ (DERIVED).

| mode | Ψ_c | field / extra potential | parameter |
|---|---|---|---|
| none | 0 | — | — (field-off control) |
| uniform | bρ²/2 | B̂ = ẑ | b = qB0 |
| monopole (split) | b(1 − \|cos θ\|) | B̂ = sign(z) r̂/r² | b = qΦ/(2π) |
| lt | −ωρ² | Vx = −ω²ρ²/2, ω = 2J/(r²+rc²)^{3/2} | J (H = p²/2 + ωL_z) |
| drag | −ρ v_d | Vx = 0, v_d = V0 sin^p θ · rc²/(r²+rc²) | V0, p |

- **Lense–Thirring (CITED):** gravitomagnetic potential A = (G/(c r³)) S × r and the frame-dragging Coriolis term with
  2GJ/(c²r³), from https://en.wikipedia.org/wiki/Lense%E2%80%93Thirring_precession. The lt mode uses ω ∝ 2J/r³
  (softened at rc = 1.5, ASSUMED).
- **Correction to the brief's ansatz (DERIVED from the CITED potential):** A ∝ S×r/r³ gives an azimuthal dragging
  *velocity* ∝ sin θ / r², not sin²θ / r² (sin²θ/r appears in the Kerr metric component g_tφ, which is a different
  object). Both were run: drag p = 2 (the requested ansatz) and p = 1 (the LT velocity shape). The far-field fall-off used
  is 1/r² (rc²/(r²+rc²)).
- **Electromagnetic diagnostics (ASSUMED test-field regime, μ0 = 1):** the poloidal field is frozen (not evolved).
  Self toroidal field from steady Ampère, B_φ = qK, K = (1/ρ)∫0^ρ j_z ρ′dρ′. Ideal-conductor closure E = −v × B.
  Poynting flux split into
  - rotational (BZ-like) part per unit b: s_rot = −v_φ K B̂_p, physical S_rot = b · s_rot;
  - advective part per unit B0²: s_adv = v_p B̂² − B̂(v_p·B̂), physical S_adv = B0² · s_adv.
  The sink also absorbs charge; a neutralising, non-dynamical partner charge is ASSUMED.
- **Validity (DERIVED from CITED London depth):** λ_L = √(m/(μ0 n q²)) (https://en.wikipedia.org/wiki/London_penetration_depth)
  → λ_L = 1/(q√n) in these units. The frozen-field (no Meissner screening) approximation needs λ_L ≫ box = 40,
  i.e. q ≪ 0.025. The uniform b = 0.01, 0.02 runs therefore mean B0 ≫ 0.4–0.8 if q is near that limit — the field
  strength enters only through b in the matter dynamics.
- Diagnostics on shells r = 5, 8, 11, 14 (36 θ bins); polar cones θ < 30° or > 150°, equatorial band 60–120°
  (80–100° used where the staggered z-grid undersamples θ = 90°, as in stage 1). All numbers are averages over the last
  20 time units (t = 130–150). Ω_H := v_φ/ρ at the equatorial horizon (an analogue quantity, DERIVED).
- **Controls:** field-off = b = 0 rows (and `none`); spin-off = ℓ = 0 rows, lt J = 0, drag V0 = 0.

## Blandford–Znajek reference (CITED)

From Tchekhovskoy, Narayan & McKinney 2010, "Black Hole Spin and the Radio Loud/Quiet Dichotomy of AGN",
https://arxiv.org/abs/0911.2228 (fetched this session):
- original BZ 1977 (their ref. [15], Blandford & Znajek, MNRAS 179, 433 — cited via this paper; the ADS page timed out
  this session): P^BZ = k Φ_tot² a²/(16M²), valid for a ≪ 1;
- k = k_mono = 1/(6π) ≈ 0.054 (monopole), k_para ≈ 0.044 (paraboloidal);
- the power comes from P ∝ Ω(Ω_H − Ω) at the horizon ∝ Ω_H², i.e. B_φ ∝ ΩΦ from field lines rotating at Ω ≈ Ω_H/2;
- BZ2: P = k Φ_tot² Ω_H² (thin disk, accurate up to a ≈ 0.95); thick disks give steeper Ω_H^4 – Ω_H^6.

## Results (DERIVED, coarse grid h = 0.25, shell r = 8)

Q8 = inward mass flux through r = 8; "polar/eq inflow" = per-steradian inflow in polar cones ÷ equatorial band
(>1 means more polar *inflow*). P_rot8, P_adv8 = outward (+) power through r = 8 per unit b and per unit B0²
respectively; "caps" = the same through the two polar cones only. "max out j_r" = the largest outward-signed radial
mass flux anywhere on the probed shells (all negative = no outflow anywhere).

| run | Q8 | polar/eq inflow | P_rot8 (per b) | caps rot | per-sr rot pol / eq | P_adv8 (per B0²) | caps adv | Ω_H | max out j_r |
|---|---|---|---|---|---|---|---|---|---|
| drag_l0_b0_J0_V0.5_p1 | 27.3902 | 1.00151 | 0 | 0 | 0 / 0 | 0 | 0 | 0.104 | -1.18e-02 |
| drag_l0_b0_J0_V0.5_p2 | 27.4315 | 1.00167 | 0 | 0 | 0 / 0 | 0 | 0 | 0.103 | -1.18e-02 |
| drag_l0_b0_J0_V0_p2 | 27.6924 | 1.00023 | 0 | 0 | 0 / 0 | 0 | 0 | 0 | -1.20e-02 |
| drag_l0_b0_J0_V1_p1 | 26.3245 | 1.00545 | 0 | 0 | 0 / 0 | 0 | 0 | 0.207 | -1.14e-02 |
| drag_l0_b0_J0_V1_p2 | 26.5916 | 1.00606 | 0 | 0 | 0 / 0 | 0 | 0 | 0.207 | -1.15e-02 |
| lt_l0_b0_J2_V0_p2 | 27.7224 | 1.00023 | 0 | 0 | 0 / 0 | 0 | 0 | 0.288 | -1.20e-02 |
| lt_l1_b0_J0_V0_p2 | 18.2572 | 0.77186 | 0 | 0 | 0 / 0 | 0 | 0 | 0.284 | -7.95e-05 |
| lt_l1_b0_J1_V0_p2 | 15.0423 | 0.76833 | 0 | 0 | 0 / 0 | 0 | 0 | 0.428 | -6.55e-05 |
| lt_l1_b0_J2_V0_p2 | 12.2246 | 0.76460 | 0 | 0 | 0 / 0 | 0 | 0 | 0.572 | -5.33e-05 |
| monopole_l0_b0.25_J0_V0_p2 | 27.6451 | 1.00101 | -0.0325 | -0.0005015 | -0.000298 / -0.00389 | -1.415e-09 | -1.13e-09 | -0.0664 | -1.19e-02 |
| monopole_l0_b0.5_J0_V0_p2 | 27.3315 | 1.00337 | -0.06426 | -0.0009933 | -0.00059 / -0.00768 | -1.801e-09 | -1.06e-09 | -0.133 | -1.18e-02 |
| monopole_l0_b0_J0_V0_p2 | 27.6924 | 1.00023 | 0 | 0 | 0 / 0 | -1.283e-09 | -1.15e-09 | 0 | -1.20e-02 |
| monopole_l1_b0.25_J0_V0_p2 | 19.3799 | 0.77133 | 0.1472 | 0.0131 | 0.00778 / 0.0126 | 3.41e-08 | 4.92e-09 | 0.218 | -8.44e-05 |
| monopole_l1_b0.5_J0_V0_p2 | 20.3661 | 0.77194 | 0.1308 | 0.0135 | 0.00802 / 0.0103 | 3.56e-08 | 5.14e-09 | 0.152 | -8.87e-05 |
| monopole_l1_b0_J0_V0_p2 | 18.2572 | 0.77186 | 0.1599 | 0.01258 | 0.00747 / 0.0145 | 3.217e-08 | 4.67e-09 | 0.284 | -7.95e-05 |
| monopole_l2_b0.25_J0_V0_p2 | 7.8349 | 0.51143 | 0.116 | 0.005717 | 0.0034 / 0.0113 | 2.663e-08 | 4.29e-10 | 0.503 | -6.91e-08 |
| monopole_l2_b0.5_J0_V0_p2 | 9.1497 | 0.51299 | 0.1253 | 0.006629 | 0.00394 / 0.0119 | 3.076e-08 | 5.16e-10 | 0.436 | -8.08e-08 |
| monopole_l2_b0_J0_V0_p2 | 6.5771 | 0.51040 | 0.1046 | 0.004836 | 0.00287 / 0.0104 | 2.257e-08 | 3.57e-10 | 0.569 | -5.80e-08 |
| uniform_l0_b0.01_J0_V0_p2 | 27.6801 | 1.00100 | -1.418 | -0.07178 | -0.0426 / -0.109 | -18.5 | -0.47 | -0.005 | -1.20e-02 |
| uniform_l0_b0.02_J0_V0_p2 | 27.6781 | 1.00333 | -2.838 | -0.1438 | -0.0854 / -0.217 | -18.52 | -0.47 | -0.01 | -1.19e-02 |
| uniform_l0_b0_J0_V0_p2 | 27.6924 | 1.00023 | 0 | 0 | 0 / 0 | -18.5 | -0.47 | 0 | -1.20e-02 |
| uniform_l1_b0.01_J0_V0_p2 | 18.4091 | 0.77316 | 3.904 | 0.7162 | 0.425 / 0.183 | -12.54 | -0.248 | 0.279 | -8.06e-05 |
| uniform_l1_b0.02_J0_V0_p2 | 18.5452 | 0.77562 | 3.048 | 0.6889 | 0.409 / 0.112 | -12.58 | -0.249 | 0.274 | -8.20e-05 |
| uniform_l1_b0_J0_V0_p2 | 18.2572 | 0.77186 | 4.745 | 0.7431 | 0.441 / 0.252 | -12.49 | -0.247 | 0.284 | -7.95e-05 |
| uniform_l2_b0.01_J0_V0_p2 | 6.7319 | 0.51330 | 2.641 | 0.2842 | 0.169 / 0.155 | -4.808 | -0.0702 | 0.564 | -6.05e-08 |
| uniform_l2_b0.02_J0_V0_p2 | 6.8810 | 0.51691 | 2.407 | 0.2851 | 0.169 / 0.132 | -4.87 | -0.0712 | 0.559 | -6.33e-08 |
| uniform_l2_b0_J0_V0_p2 | 6.5771 | 0.51040 | 2.861 | 0.283 | 0.168 / 0.176 | -4.746 | -0.0691 | 0.569 | -5.80e-08 |

Rows with b = 0 give the *per-unit-b* rotational term in the b → 0 limit, i.e. the field-off control for the
physical S_rot = b·P_rot (which is exactly 0 at b = 0). lt and drag modes carry no EM field, so their Poynting columns
are 0 by construction; for them only the mass-flux map is meaningful.

### Derived comparisons

- **Spin scaling vs BZ2 (uniform field, b → 0):** P_rot8(ℓ=2)/P_rot8(ℓ=1) = 2.861/4.745 = **0.60** while Ω_H goes
  0.284 → 0.569 (×2.00). BZ2 at fixed Φ predicts ×4.0. Per unit inflow, (P/Q)(ℓ=2)/(P/Q)(ℓ=1) = **1.67**, i.e.
  ≈ Ω_H^**0.74**. Polar caps only: 0.283/0.743 = **0.38**. Monopole: 0.1046/0.1599 = **0.65**. Not BZ.
- **Field scaling vs BZ2 (ℓ = 1):** physical S_rot8 = b·P_rot8: uniform 0.0390 → 0.0610 for b 0.01 → 0.02 (×**1.56**);
  monopole 0.0368 → 0.0654 for b 0.25 → 0.5 (×**1.78**). Φ² would give ×4; this is ≤ linear (B_φ ∝ current, and the
  field slightly slows rotation: Ω_H 0.284 → 0.274 uniform, → 0.152 monopole).
- **Direction:** uniform ℓ = 1 per-steradian rot flux pole/eq = 0.441/0.252 = **1.75** (polar-favoured);
  monopole ℓ = 1 = 0.0075/0.0145 = **0.52** (equator-favoured). For ℓ = 0 the field itself drives counter-rotation
  (v_φ = −bρ/2) and S_rot is *inward* (uniform −1.42, −2.84 per b).
- **Net over polar caps, uniform ℓ = 1:** S_caps = qB0·0.743 − B0²·0.247 > 0 only if **B0 < 3.0 q** (0.247/0.743 = 0.33).
  With q ≪ 0.025 (validity) this needs B0 ≪ 0.075: a free-parameter-dependent sign, not a prediction. The advective
  term is itself an artifact of the frozen (non-evolving) field being "swept in" by the flow.
- **LT dragging:** ℓ = 0, J = 2: Q8 = 27.722 ± 0.23 vs spin-off control 27.692 ± 0.25, pol/eq 1.00023 in both —
  inert, as DERIVED (ωL_z on an L_z = 0 state vanishes and the ω² terms cancel exactly in U), even though the fluid is
  dragged (Ω_H = 0.288). ℓ = 1: J = 0, 1, 2 → Q8 = 18.26, 15.04, 12.22; Ω_H = 0.284, 0.428, 0.572; pol/eq = 0.772,
  0.768, 0.765 — dragging *suppresses* inflow and makes it slightly *less* polar; no outflow (max j_r ≈ −5e-5).
- **Kerr-like drag profile (ℓ = 0):** V0 = 1: Q8 = 26.59 (p = 2) / 26.32 (p = 1) vs 27.69 control (−4.0 % / −4.9 %);
  pol/eq = 1.0061 / 1.0055. V0 = 0.5: 27.43 / 27.39, 1.0017 / 1.0015. sin²θ vs sinθ makes ≤ 1 % difference. No outflow.

## Convergence (h = 0.25 vs h = 0.125)

DERIVED, last-20 averages at r = 8 (coarse → fine, relative change):

| run | Q8 | polar/eq | P_rot8 | caps rot | per-sr rot pol / eq | P_adv8 | r_h (eq) | Ω_H |
|---|---|---|---|---|---|---|---|---|
| uniform ℓ1 b0.02 | 18.545 → 18.612 (+0.36 %) | 0.7756 → 0.7758 | 3.048 → 3.057 (+0.30 %) | 0.6889 → 0.6887 | 0.409/0.112 → 0.409/0.113 | −12.58 → −12.62 (+0.34 %) | 1.879 → 1.963 | 0.274 → 0.256 (−6.6 %) |
| monopole ℓ1 b0.5 | 20.366 → 20.456 (+0.44 %) | 0.7719 → 0.7722 | 0.1308 → 0.1315 (+0.52 %) | 0.01351 → 0.01351 | 0.00802/0.01033 → 0.00803/0.01040 | ~1e-8 (noise, both) | 1.879 → 1.963 | 0.152 → 0.137 (−9.4 %) |
| drag ℓ0 V1 p2 | 26.592 → 26.697 (+0.39 %) | 1.0061 → 1.0059 | — | — | — | — | 1.879 → 1.963 | 0.207 → 0.193 (−6.6 %) |

Fluxes, flux ratios and Poynting terms are converged to ≲ 0.5 %; max outward j_r stays negative at h = 0.125
(−2e-5, −2e-5, −1.15e-2), so the no-outflow result is grid-robust. **Not converged:** the horizon radius (it moves by
one coarse cell, 1.879 → 1.963) and therefore Ω_H (v_φ/ρ evaluated there) shifts by 7–9 %. The Ω_H-based spin
exponent (≈ 0.74) inherits that uncertainty (spin ratios use Ω_H at the same grid, so the bias partly cancels;
UNVERIFIED at h = 0.125 for ℓ = 2). The BZ comparison is not sensitive to it: even a 10 % shift cannot turn ×0.60 into ×4.

## Limitations (ASSUMED / honest caveats)

- Frozen poloidal field: no field-line winding by the rotating flow, no flux accumulation on the horizon, no
  Meissner screening (valid only for λ_L ≫ box). This is precisely what removes the BZ B_φ ∝ ΩΦ, so the negative is a
  negative *for this test-field coupling*, not for every possible coupling.
- Ideal closure E = −v × B and steady Ampère for B_φ are diagnostics, not evolved Maxwell fields.
- Charge removed by the sink is assumed neutralised.
- "Horizon" and Ω_H are acoustic-analogue quantities in flat space (no metric, no ergoregion), see stage 1.
- One sink strength (G0 = 4), one sink size, one box; no parameter scan beyond the grid above.

## Next test

A self-consistent field: evolve A_φ (and the toroidal field) with the GP current as source — a minimal GP–Maxwell
(Ginzburg–Landau-type) solve in the axisymmetric box, or an ideal force-free/MHD analogue — so that field lines threading
the rotating sink can be wound up (B_φ ∝ ΩΦ) and Meissner screening (λ_L) is included. The decisive measurement is
whether net outward polar Poynting flux appears and scales as Ω_H²Φ² (BZ2, CITED above) with field-off and spin-off
controls and a 2-grid check, as here.
