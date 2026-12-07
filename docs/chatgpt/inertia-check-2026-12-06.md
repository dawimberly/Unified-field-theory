# Where does the 2–3× gap to Krusch–Speight's inertias come from? (PHY-103, 2026-12-06, PRELIMINARY)

> **Erratum 2026-12-07 (Claude review 2):** the leftover 10–15% gap between our KS-ansatz evaluation and Krusch–Speight Table 2 remains OPEN. See [claude-review-2-errata-2026-12-07.md](claude-review-2-errata-2026-12-07.md).

**One question.** Our Q=1 inertias (κ=0, M=1 control: a=215, b=122 in KS integral units; κ=0.5: a≈257–289, b≈157–174) are 0.5×/0.33× of Krusch–Speight (KS, hep-th/0503067, re-fetched this session) Table 2 (λ=1, Q=1: M\*=275.0, a\*=418.8, b\*=369.7). Script `physics/inertia_check.py`, output `physics/inertia_check_results.txt`. All numbers below are DERIVED from that output unless labelled. Labels: DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED. No paper edit.

## Verdict (PRELIMINARY)
Not a factor-of-2 bug; not the cube box at M=1. The gap is **physical + ansatz**: KS's numbers are for a *massless* model (no Zeeman term) and for the rational-map *ansatz*, whose slowly-decaying tail carries much of the inertia, especially b. Our M=1 knot is compact (⟨r²⟩^½ = 2.07). Removing the mass term moves our relaxed knot only part of the way (a: 217→284, b: 124→173 as M: 1→0.03), and what remains (a 0.68×, b 0.47× of KS) is, by my tests, the shape/tail difference between the true minimiser and the KS ansatz (the ansatz in my code reproduces 0.90×/0.85× of KS; at r<3.5 it is already fatter than the relaxed knot: a 314 vs 271, b 188 vs 154) plus truncation of the relaxed knot's power-law tail at the ±6.5 boundary (UNVERIFIED size).

## (i) Normalisation — passes, not the cause
- CITED: KS define a, b as *twice* the kinetic energies at unit angular velocity (their a\*/2, b\*/2 are kinetic energies), with T from eq. 5.1 (λ=1). Ours: a = ∫[|ṅ|²+Σ|ṅ×∂ᵢn|²] = 2T. Same convention (DERIVED from the formulas, NORM-free).
- DERIVED: translation mass: the integral code satisfies the algebraic identity ⟨∫(|∂ₓn|²+Σ|∂ₓn×∂ᵢn|²)⟩ = (E2+2E4)/3 exactly on all saved fields (e.g. 273.320 = 273.320). For a scale-invariant model (E2=E4) this gives M_trans = E, so the normalisation reproduces the correct mass.
- DERIVED: generator vs *interpolated finite rotation* of the field (cubic interpolation, ε=0.01 rad): L2 difference 3.1% (A), 3.0% (A, κ=0.5), 2.0% (C), b agrees to 3.4%/2.7%/1.1%. So the generators are right to a few %, not a factor 2.
- DERIVED: KS's own ansatz (same Hopf image of the hedgehog, f(r) optimised) evaluated in continuum axial quadrature gives M_KS = 274.7 vs KS M\*=275.0 (CITED): my energy and normalisation reproduce KS. (A first attempt on the cubic lattice collapsed to a lattice-scale knot and is inconclusive; kept in the results file.)

## (ii) Tail / box tests
1. **KS ansatz, mask dependence (DERIVED, box ρ<12, |z|<12):** a(r<3.5)=323, a(r<6)=358, a(r<8)=369, a(all)=376; b(r<3.5)=192, b(r<6)=258, b(r<8)=279, b(all)=294. Targets a\*=418.8, b\*=369.7. b is much more tail-dominated than a (b/a rises 0.59→0.78 with radius; KS 0.883) and is still growing at the box edge; the optimised profile falls roughly as 1/r² between r=4 and 8 (f=0.26→0.06, DERIVED), i.e. a power-law tail, truncated at the box edge. **Far box (ρ,|z|<40, hh=0.08, 1500 evals, profile knots to r=40):** M_KS=272.5 (KS 275.0), a=378.4, b=313.2, converged in the box (r<20: 377.9/312.2; r<30: identical). So the massless KS-ansatz values in my code are **a 0.90×, b 0.85× of KS Table 2** (a\*=418.8, b\*=369.7), box-converged; the leftover 10–15% is UNRESOLVED (candidates, all UNVERIFIED: my f(r) is a 15-knot Pchip fit, not KS's ODE solution, and the optimiser stopped at the eval cap with an energy 1% below KS's; the f tail strongly drives b).
2. **Relaxed κ=0 minimiser vs M in a bigger box with a spherical Dirichlet boundary (N=71, h=0.2, boundary r≥6.5, residual <2e-5 each, DERIVED):**

| M | E_total (Sutcliffe units) | ⟨r²⟩^½ | a (all) | b (all) | a (r<3.5) | b (r<3.5) |
|---|---|---|---|---|---|---|
| 1 | 1.2644 | 2.07 | 217.4 | 124.2 | 214.5 | 119.7 |
| 0.3 | 1.2241 | 2.35 | 258.4 | 153.9 | 250.3 | 141.7 |
| 0.1 | 1.2095 | 2.46 | 276.3 | 167.7 | 265.0 | 150.6 |
| 0.03 | 1.2040 | 2.51 | 283.6 | 173.4 | 270.8 | 154.1 |
| KS (CITED) | – | – | 418.8 | 369.7 | | |

- M=1 in the big spherical box gives a=217.4, b=124.2 vs 215.0, 122.1 in the old cube (A): **the box is not the cause at M=1** (+1–2%).
- E at M=0.03 is 1.2040, matching the CITED massless minimum ≈1.204 (Sutcliffe 0705.1468 as used in earlier tasks), so the relaxation is sound. Its gradient energy (E2+E4)/2 = 249 is *below* KS M\*=275.0 as it should be (KS is an ansatz energy).
- Remaining gap at M→0 in a ±6.5 box: a 0.68×, b 0.47× of KS. Of this, the box truncation is UNVERIFIED (the KS ansatz alone gains +14% in b between r<6 and the box edge at ρ<12); ansatz-vs-minimiser shape is the rest (the KS ansatz at r<3.5 has a=323/b=192 vs relaxed 271/154, i.e. the ansatz knot is genuinely bigger/fatter: its profile has a long 1/r tail whereas the relaxed knot is more compact (UNVERIFIED that this is the only difference)). I did not separate those two further.
3. **Mask on the saved κ=0.5, M=1 fields (spherical radial mask, DERIVED):** masking *lowers* the inertia (removes cube-corner tail): grid C: a 288.7→283.0 (r<3.5) →264.1 (r<2.5); b 174.2→163.4→128.9. Grid A: a 257.2→252.5→237.1; b 156.9→148.2→119.8. So the cube artefact goes the *wrong* way to explain the gap (full-box a, b are if anything too large).

## (iii) Convergence
- Big-box M=1 relaxations hit tol 2e-5 in ≤1 chunk. The saved κ=0.5 grid-A field has max tangential gradient 2.7e-3 (as noted in PHY-102); 3000 more iterations moved E by −7.5e-6, a by −1.6%, b by +0.01% (DERIVED; residual only fell to 1.4e-3, so not fully converged but inertias are stable to ~2%). Not the cause.

## How much would PHY-100's J=½ numbers move?
Re-solving PHY-100's rotor with the masked a, b and masked DMI tensor (DERIVED; full-box = PHY-100 values). Grid C, r<3.5 / r<2.5 vs full:

| ħ̃ | w(J=½) full | r<3.5 | r<2.5 | gap_odd full | r<3.5 | r<2.5 | split full | r<2.5 |
|---|---|---|---|---|---|---|---|---|
| 0.25 | 0.883 | 0.954 | 0.981 | 0.0388 | 0.0241 | 0.0177 | +0.0021 | +0.0133 |
| 0.5 | 0.9905 | 0.9968 | 0.9988 | 0.0388 | 0.0235 | 0.0173 | +0.056 | +0.092 |
| 1.0 | 0.9994 | 0.9998 | 0.9999 | 0.0380 | 0.0232 | 0.0172 | +0.319 | +0.413 |

Grid A behaves the same (0.917→0.969→0.987 at ħ̃=0.25). Direction: **smaller (masked) inertias push the ground state *more* J=½-pure**, shrink the lowest gap (≈0.039→0.017–0.024, a 40–55% drop), and raise the fermion–boson splitting. The qualitative PHY-100 conclusion (J=½ >99% for ħ̃≳0.5) is unchanged and even strengthened. Going the other way, if the true inertias were KS-sized (×2–3 larger a, b), the rotor gets *softer*: a larger by 1.5–3× would lower rotational gaps and mix J=3/2 more at fixed ħ̃ (ASSUMED scaling: free-rotor gap ∝ 1/I; not re-solved). PHY-101's bound (ħ̃ and mass cap) scales the same way, so a 2× bigger I would loosen the J=3/2 gap bound by ~2× (UNVERIFIED, not re-run).

## Honest negatives / limits
- KS's own massless inertia was reproduced only to 90% (a 378.4 vs 418.8) and 85% (b 313.2 vs 369.7), box-converged; the 10–15% remainder is unexplained (profile parametrisation / tail is the leading suspect, UNVERIFIED).
- No full re-solve of PHY-100 with a redone κ=0.5 minimiser at large box; the κ=0.5 M=1 minimiser itself in a big spherical box was not recomputed.
- Mass-term M=1 is an ASSUMED stabiliser; any rigid-rotor results using a, b are specific to it.
