# One medium, knobs fixed once: does it pass more than one test? (PHY-76, 2026-12-05)

- **Builds on:** [phase-switch-tau-c](phase-switch-tau-c-2026-12-04.md) (PHY-71), [string-net-photon-test](string-net-photon-test-2026-12-04.md) + errata (PHY-72), [stringnet-rank2-ep-test](stringnet-rank2-ep-test-2026-12-04.md) (PHY-73), [protophoton-selection-rule](protophoton-selection-rule-2026-12-04.md) (PHY-74), [hopfion-spin-half](hopfion-spin-half-2026-12-04.md) (PHY-75).
- **Script:** [physics/single_medium_battery.py](physics/single_medium_battery.py); **tables:** [physics/single_medium_battery_results.txt](physics/single_medium_battery_results.txt).
- **Labels:** DERIVED (computed or proved here, conditional on the stated medium), CITED (from a source fetched 2026-12-05, §8), ASSUMED (a modelling choice), FITTED (a value picked to match a target), UNVERIFIED, REPO (carried from an earlier committed note).
- **Why this test:** every test from last night added its own medium features (compact U(1) links for the photon, an S² Faddeev–Skyrme field for knots, a free μ/F for τ_c). Here we write down **one** medium, fix its knobs **once**, and run all four tests against it with no retuning.

## 0. Bottom line (plain words)

**The fixed medium passes none of the four tests.** It doesn't fail at random. It fails for one structural reason. The photon needs the internal arrow n to be **scrambled**, with no condensate. The knots need n to be **lined up**, which takes a condensate. So the photon and the knots live in **different phases** of the same medium, and no single knob setting gives both (DERIVED §3a, supported by the lattice run). The other two tests fail on their own: the release time comes out **0.146 as**, 2.4× below the window, even with the one allowed fit, and the medium has **no spin-2 mode**. The earlier "allowed, not forced" passes each relied on structure this medium does not have.

## 1. The one global fit, stated before any test

Only one knob may be set with a target in view. **FITTED (declared up front): the release-region size R = a₀ = ξ/α**, the Bohr radius, built from the inputs. Atom-scale R was already known from PHY-71 to be near the τ_c window, so a hit here would **not** count as a prediction. No other knob is fitted. The emergent gauge coupling is **not** fitted to α: the photon test fails before the coupling matters (§3a).

## 2. The medium and its knobs

**Medium (ASSUMED).** A two-component defocusing Bose condensate ψ = (ψ₁, ψ₂):

  iħ ∂ₜψ_a = [−ħ²∇²/2m + Σ_b g_ab |ψ_b|² − μ] ψ_a,  g₁₁ = g₂₂ = g₁₂ = g.

- **Internal direction (DERIVED map, CITED construction):** n = ψ†σψ/|ψ|² ∈ S² (the CP¹/Hopf map).
- **Emergent U(1) field:** a = Im(ψ̂†∇ψ̂). This is the Babaev–Faddeev–Niemi mapping of a two-condensate GP/GL functional onto an O(3) σ-model (CITED cond-mat/0106152). It is also the CP¹ field of Motrunich–Vishwanath (CITED cond-mat/0311222).
- **Time reversal:** T: ψ → ψ* is a symmetry (the GP equations are real-coefficient). With g₁₂ = g the medium is also SU(2)-symmetric, so ψ → iσ_yψ* is a symmetry too.
- **Inputs (CITED, NIST CODATA 2022, fetched 2026-12-05):**
  - c = 299 792 458 m/s (exact);
  - ħ = 1.054 571 817×10⁻³⁴ J s (exact);
  - α = 7.297 352 5643(11)×10⁻³;
  - m_e = 9.109 383 7139(28)×10⁻³¹ kg;
  - e = 1.602 176 634×10⁻¹⁹ C (exact).
  - Cross-checks: a₀ = 5.291 772 105 44(82)×10⁻¹¹ m and m_ec² = 0.510 998 950 69(16) MeV.

| knob | value | how fixed | label |
|---|---|---|---|
| boson mass m | m_e | identification | ASSUMED |
| sound speed c_s = √(gρ/m) | c | so the medium's light cone is c | ASSUMED |
| healing length ξ = ħ/(m c_s) | 3.8616×10⁻¹³ m (reduced Compton length) | from the two above | DERIVED |
| stiffness / chemical potential μ = gρ = m c_s² | 510 998.95 eV (= m_ec², matches NIST to 3×10⁻¹²) | from the above | DERIVED |
| time unit ħ/μ = ξ/c | 1.2881×10⁻³ as | from the above | DERIVED |
| interaction ratio g₁₂/g | 1 | the only value where n is a full isotropic S² (g₁₂ < g pins n to a circle, g₁₂ > g phase-separates) | ASSUMED |
| damping γ | 0 | conservative medium, no added knob (so the noise term 2γT also vanishes) | ASSUMED |
| region size R | a₀ = ξ/α = 137.036 ξ = 5.29177×10⁻¹¹ m (matches NIST a₀ to 6×10⁻¹⁰) | **the one global fit** | FITTED |
| lattice / cutoff | ξ (continuum runs: dx = ξ/2) | numerical resolution, results converge in ξ units | ASSUMED |

The density ρ enters only through gρ = μ in the mean-field tests. The gas parameter ρξ³ (quantum depletion) is not needed for any test here and is not set.

## 3. The battery (same parameters everywhere)

### 3a. Photon: does the emergent U(1) give a massless transverse mode? → **FAIL (forced)**

1. **The emergent "magnetic field" is the superflow's vorticity, not a new field (DERIVED).** In the condensate ψ = √ρ e^{iχ} ψ̂, the superfluid velocity is v = ∇χ + a. Therefore ∇×v = ∇×a, the Mermin–Ho relation. Numerically, on the hopfion texture, ∇×a = **0.50000** n·(∂n×∂n) with a relative residual of **0.21 %** (`mh` stage). The field strength of a is fixed by the n texture. It has no independent transverse degrees of freedom.
2. **A condensate means the arrow is ordered, which means the photon is Higgsed (DERIVED).** If ⟨ψ⟩ ≠ 0, then ⟨n⟩ ≠ 0. The CP¹ gauge field then gets the mass term ρ(∇χ + a)², the Anderson–Higgs mechanism, and no gapless photon survives. A Coulomb phase needs ⟨ψ⟩ = 0, which means no condensate.
3. **At T = 0 this medium is forced into the ordered phase (CITED + DERIVED).** Eisenberg–Lieb proved rigorously that bosons with no explicit spin-dependent forces always have a fully polarized ground state (cond-mat/0207042, PRL 89, 220403). The g₁₂ = g medium is exactly that case. So the fixed medium sits on the ordered side, and the photon is absent.
4. **Linear spectrum (DERIVED, `bogo`).** The fixed medium has exactly two modes:
   - density sound, ω = √(ε_k(ε_k + 2μ)), with speed c;
   - the pseudospin magnon, ω = ħk²/2m.
   The magnon is quadratic, so it is not light-like. There is no transverse vector mode.
5. **Lattice check (DERIVED, `mc`).** This is the 3D classical O(3) model on a simple cubic lattice with hedgehogs (= monopoles of a) suppressed exactly, the MV proxy for the CP¹ medium. Diagnostics:
   - A_T: the transverse skyrmion-flux correlator at the two smallest momenta.
   - A_L: the longitudinal correlator.
   - m: the magnetization.
   - A Coulomb phase would show m → 0, A_T(k → 0) finite and flat (A_T(k₂)/A_T(k₁) ≈ 1), and A_L = 0.

   
| L | K | supp | acc | m | nh | A_T(k₁) | A_T(k₂) | A_L(k₁) | ratio | e²_eff |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 0.05 | 1 | 0.75 | 0.245 | 0.0 | 0.00949 | 0.02276 | ~0 | 2.40 | 0.375 |
| 8 | 0.20 | 1 | 0.73 | 0.288 | 0.0 | 0.00745 | 0.01802 | ~0 | 2.42 | 0.294 |
| 8 | 0.40 | 1 | 0.70 | 0.376 | 0.0 | 0.00445 | 0.01168 | ~0 | 2.63 | 0.176 |
| 8 | 0.60 | 1 | 0.65 | 0.484 | 0.0 | 0.00231 | 0.00650 | ~0 | 2.81 | 0.091 |
| 8 | 0.80 | 1 | 0.59 | 0.610 | 0.0 | 0.00100 | 0.00282 | ~0 | 2.84 | 0.039 |
| 8 | 1.00 | 1 | 0.52 | 0.711 | 0.0 | 0.00039 | 0.00115 | ~0 | 2.99 | 0.015 |
| 8 | 1.30 | 1 | 0.45 | 0.796 | 0.0 | 0.00015 | 0.00043 | ~0 | 2.92 | 0.006 |
| 8 | 1.60 | 1 | 0.40 | 0.841 | 0.0 | 0.00008 | 0.00023 | ~0 | 2.84 | 0.003 |
| 12 | 0.05 | 1 | 0.75 | 0.216 | 0.0 | 0.00539 | 0.01532 | ~0 | 2.84 | 0.213 |
| 12 | 0.20 | 1 | 0.73 | 0.265 | 0.0 | 0.00413 | 0.01136 | ~0 | 2.75 | 0.163 |
| 12 | 0.40 | 1 | 0.70 | 0.344 | 0.0 | 0.00253 | 0.00735 | ~0 | 2.90 | 0.100 |
| 12 | 0.60 | 1 | 0.65 | 0.465 | 0.0 | 0.00121 | 0.00386 | ~0 | 3.20 | 0.048 |
| 12 | 0.80 | 1 | 0.59 | 0.595 | 0.0 | 0.00050 | 0.00160 | ~0 | 3.22 | 0.020 |
| 12 | 1.00 | 1 | 0.52 | 0.698 | 0.0 | 0.00020 | 0.00066 | ~0 | 3.26 | 0.008 |
| 12 | 1.30 | 1 | 0.45 | 0.786 | 0.0 | 0.00008 | 0.00026 | ~0 | 3.27 | 0.003 |
| 12 | 1.60 | 1 | 0.40 | 0.834 | 0.0 | 0.00004 | 0.00014 | ~0 | 3.28 | 0.002 |
| 16 | 0.05 | 1 | 0.75 | 0.196 | 0.0 | 0.00407 | 0.01101 | ~0 | 2.71 | 0.161 |
| 16 | 0.40 | 1 | 0.70 | 0.333 | 0.0 | 0.00157 | 0.00487 | ~0 | 3.10 | 0.062 |
| 16 | 0.80 | 1 | 0.59 | 0.587 | 0.0 | 0.00030 | 0.00103 | ~0 | 3.46 | 0.012 |
| 16 | 1.60 | 1 | 0.40 | 0.830 | 0.0 | 0.00002 | 0.00009 | ~0 | 3.57 | 0.001 |
| 12 | 0.20 | 0 | 0.92 | 0.028 | 528.1 | 0.05362 | 0.05234 | 0.0546 | 0.98 | 2.117 |
| 12 | 1.00 | 0 | 0.53 | 0.692 | 3.8 | 0.00059 | 0.00102 | 0.000383 | 1.74 | 0.023 |

12 000 Metropolis sweeps after 4 000 thermalization, measurements every 5 sweeps, jackknife errors in the results file. A_L with suppression is numerically zero (≲ 10⁻³²). Finite-size check at the weakest coupling: m(K = 0.05) = 0.245, 0.216, 0.196 at L = 8, 12, 16, so m√N grows (5.55, 8.98, 12.54) instead of staying flat as a disordered paramagnet would. The ratio A_T(k₂)/A_T(k₁) moves toward 4 as L or K increases (3.57 at L = 16, K = 1.60), the Higgs/gradient scaling, not the Coulomb value 1.

   The scan finished in full (L = 8 and 12 at every K, L = 16 at K = 0.05, 0.40, 0.80, 1.60, plus two unsuppressed controls). With hedgehogs suppressed, the arrow stays **ordered at every coupling, down to K = 0.05**. The flux correlator falls toward zero like k² (Higgs-like), not flat, so there is no Coulomb phase. With hedgehogs allowed, the disordered phase has A_L ≠ 0: monopoles proliferate and there is again no photon. This matches the published result (CITED MV §III: "with full hedgehog suppression on the simple cubic lattice an ordered phase was found even at zero spin coupling"). MV could get a disordered photon phase P* only by adding structure: a **decorated** lattice plus allowing isolated neutral hedgehog pairs. That is extra engineering, not this medium.
6. **Photon speed vs sound/stiffness:** not applicable, since there is no photon. Even in an engineered Coulomb phase, the photon speed would be set by the spin-sector stiffness ratio, not by c_s. In this medium the spin sector is quadratic (ferromagnetic, first order in time), so no Lorentz-like photon speed is inherited (DERIVED). Our 3D Euclidean lattice is a proxy. A 3+1D (4D Euclidean) run was not done (UNVERIFIED), but points 1–3 do not depend on it.

### 3b. Spin ½: does T-symmetry force θ = π or the fermionic Finkelstein–Rubinstein sign? Can a hopfion bind a monopole? → **FAIL (forced bosonic)**

1. **The hopfion exists as a texture (DERIVED).** The ansatz has Hopf charge |Q| = **1.0000000** (and 2.0000000 for Q = 2). Its hedgehog (monopole) charge is **0 in every cube**. Control: a single hedgehog of n gives exactly one cube with |charge| 1.
2. **It is not stable in this medium (DERIVED, `hopf`).** Gradient flow of the full two-component GP energy at the fixed knobs unwinds Q = 1 → 0 at τ = **1.5, 6.0 and 28.0 ħ/μ** for initial sizes R₀ = 2, 4 and 8 ξ. The local density first drops to **0.047, 0.0044 and 0.0020** of the bulk, so Q can change through a density zero. This is Derrick scaling (CITED Derrick 1964): with only gradient and potential terms, a static 3D texture has no stable size. It matches Jäykkä–Speight (CITED 1106.5679), who found the BFN knots "shrink and disappear" once the supercurrent coupling is kept. PHY-75's knots used a separate Faddeev–Skyrme field with an added Skyrme term (REPO). This medium doesn't generate one.
3. **The Finkelstein–Rubinstein sign is forced to +, so knots are bosons (DERIVED).** The medium's fields are ψ: ℝ³ → ℂ² with ψ → const at infinity. ℂ² is contractible, so the configuration space is contractible and every loop in it is contractible: the 2π rotation and the exchange alike. The wavefunction must return with sign +1. The fermionic option for odd Q (CITED Krusch–Speight hep-th/0503067) exists only in the σ-model limit, where density zeros are forbidden. Point 2 shows the medium uses exactly those zeros. Equivalently: the ψ quanta are bosons whose two-component index is internal, not spatial, so every state has integer J.
4. **T-symmetry does not force θ = π. With this medium's charges it forces θ = 0 (CITED + DERIVED).** Wang–Senthil (CITED 1505.03520, PRX 6, 011034): "time reversal restricts the allowed values to θ = nπ". Of their 7 T-symmetric U(1) families, the single θ = π family (E_fT M_f)_θ needs the elementary electric charge to be a **Kramers fermion**. Here the emergent electric charges are the ψ quanta, which are bosons (E_b, or E_bT with the iσ_y choice of T). Both belong to θ = 0 families. So T-symmetry restricts θ to a binary choice, and the medium's own content picks θ = 0. Spin ½ is **forbidden, not just unforced**.
5. **Hopfion–monopole binding (DERIVED).**
   - The hopfion carries zero monopole charge (point 1), so any pairing with a monopole is a loose bound state at best, with no topological binding.
   - In the condensed phase a monopole can't be free. Lifting a hedgehog of n to ℂ² forces ψ₁ = 0 along a line (|ψ₁| = 1.6×10⁻⁷ on the −z axis), while ψ₂ has |ψ₂| = 1.000 and phase winding **1.0** there. The Dirac string becomes a physical vortex line: kinetic energy per length is **7.33** in a tube below vs **0.116** above (ħ = m = ξ = 1 units). This follows from the nontrivial Hopf bundle (first Chern number 1): there is no smooth lift.
   - So the monopole is confined at the end of a string, with energy ∝ length. Goldhaber's J = eg/4π = ½ (REPO PHY-75) needs a *free* monopole plus a charge. Free monopoles exist only in a Coulomb phase, and §3a shows this medium has none.

### 3c. Release delay τ_c with the fixed knobs (target 0.35–0.9 as) → **FAIL**

PHY-71's second-order switch was run in the fixed medium: γ = 0, μ = m_ec², c_s = c, 3D spherical region R = a₀ (`tau`). The two-component quench at g₁₂ = g reduces exactly to the one-component problem for a fixed spinor (DERIVED), so PHY-71's machinery applies directly.

- **Validation against PHY-71's 2D periodic γ = 0 runs:** t½ = 2.69, 8.36 and 13.20 vs PHY-71's 2.81, 8.40 and 13.21 (R = 4, 8, 12 ξ).
- **3D:** t½ = **0.826 R/c_s** for R ≥ 16 ξ (F′ = 0.743, 0.833, 0.823, 0.820, 0.826 for R = 8, 16, 32, 64, 137 ξ). The density simply drains out at the sound speed.
- **At R = a₀:** t½ = 113.13 ξ/c = **0.1457 as**. It is the same for drive depth −0.5, −1 and −2 (0.14564–0.14574 as), so it is drive-independent with no hidden knob.
- **Window check:** this is **2.40× below** the 0.35 as edge. Hitting the window would need F′ = 1.98–5.10 at R = a₀, or R = 2.4–6.2 a₀ at F′ = 0.826. That would be a second fit, which the rules don't allow. Taking R = diameter 2a₀ still gives 0.29 as, also outside.
- **Without the fit (R = ξ):** t½ = 6.3×10⁻⁴ as, about 550× below.
- **FAIL**, even with the one allowed fit spent here.

### 3d. Gravity: any massless spin-2 mode? → **FAIL**

- **Linear modes (DERIVED, `bogo`):** ψ₁ and ψ₂ are spatial scalars, so every linear mode has helicity 0. The two modes are sound (speed c) and the quadratic magnon. There is no spin-2 mode, massless or massive.
- **Composites (CITED):**
  - Weinberg–Witten (Phys. Lett. B 96, 59, 1980, via the fetched summary page): a massless j > 1 particle can't carry a Lorentz-covariant conserved stress tensor, so a Lorentz-invariant completion can't make a composite graviton.
  - If the medium is not Lorentz-invariant (it has a rest frame), WW is evaded. But then GW170817 + GRB 170817A require −3×10⁻¹⁵ < (c_g − c)/c < +7×10⁻¹⁶ (CITED 1710.05834).
  - Nothing in this medium produces a spin-2 mode at all, let alone one locked to c at that level.
- **Analog metric:** density sound does see an acoustic metric, but the magnon does not share it (it isn't even linear). So the "effective metric" isn't universal, and it has no Einstein dynamics (DERIVED).

## 4. Scorecard

| test | result | what decided it | labels |
|---|---|---|---|
| (a) photon | **FAIL** (forced) | condensate ⇒ ordered n ⇒ Higgs. Eisenberg–Lieb: T = 0 ground state is polarized. Mermin–Ho: curl a = ½ n·(∂n×∂n), so no independent field. Lattice: ordered at every K with hedgehogs suppressed; monopoles proliferate without suppression | DERIVED, CITED (BFN, MV, EL) |
| (b) spin ½ | **FAIL** (forced bosonic) | hopfion unwinds (τ = 1.5–28 ħ/μ). Configuration space contractible ⇒ FR sign +. Bosonic electric charges ⇒ θ = 0 (Wang–Senthil). Monopoles confined on physical strings; hopfion monopole charge 0 | DERIVED, CITED (Derrick, Jäykkä–Speight, Krusch–Speight, Wang–Senthil) |
| (c) τ_c | **FAIL** | 0.1457 as at R = a₀ (the one fit), drive-independent, 2.4× below the window. 6.3×10⁻⁴ as without the fit | DERIVED, FITTED (R only) |
| (d) gravity | **FAIL** | helicity-0 modes only. WW (if Lorentz) or GW170817 (if not) | DERIVED, CITED (WW, LVC+Fermi+INTEGRAL) |
| consistency: medium light cone | PASS by construction | c_s = c is an input; the magnon does not obey it | ASSUMED |

**Count: 0 of 4 pass.** Last night's partial passes came from extra structure, and each test needed a different piece:
- photon: a disordered, monopole-suppressed phase on an engineered lattice;
- knots: an ordered phase plus an added Skyrme term;
- spin ½: fermionic Kramers charges (θ = π);
- τ_c: a length 2.4–6.2 a₀.

The first two pull in **opposite** directions on the same order parameter.

## 5. What this tells us (and what would have to change)

- **The core obstruction (DERIVED):** in a medium where n is built from a condensate, "n lined up" (knots possible) and "n scrambled with monopoles suppressed" (photon possible) are two different phases. A unified medium would need a *photon* that survives in the ordered phase. That means a gauge field that isn't the CP¹ composite: an independent compact U(1) sector like PHY-72's string-net, which this medium doesn't contain.
- **Spin ½** would need the elementary charges themselves to be emergent Kramers fermions (Wang–Senthil's θ = π family). That is a different microscopic medium (fermionic partons in a topological band), not a two-component Bose fluid.
- **τ_c** remains a length-scale question. Even with the only atom-scale length the inputs provide, the drain time is 0.146 as.
- **What was not done (UNVERIFIED):**
  - a 4D Euclidean (3+1D) lattice run;
  - the MV decorated-lattice construction, which would test the engineered photon phase rather than this medium;
  - real-time (rather than gradient-flow) hopfion dynamics, where a moving ring-like knot might live longer but would still not be a static particle.

## 6. Reproduce

```
cd docs/chatgpt/physics
python3 single_medium_battery.py consts   # constants and fixed knobs
python3 single_medium_battery.py bogo     # (d) linear spectrum, seconds
python3 single_medium_battery.py mh       # Mermin-Ho check, seconds
python3 single_medium_battery.py tau      # (c) ~4 min
python3 single_medium_battery.py hopf     # (b) ~5 min (80^3 grid)
python3 single_medium_battery.py mc       # (a) ~1 h (L = 8, 12, 16; 12 000 sweeps)
python3 single_medium_battery.py report   # writes single_medium_battery_results.txt
```
Checkpoints go to `$SMB_OUT` (default /workspace/phy76/runs). Seeds are fixed. NumPy only.

## 7. Claim ledger

- **DERIVED:** Mermin–Ho coefficient 0.50000; Higgs-in-ordered-phase; two-mode spectrum (sound c, magnon k²/2m); hopfion Q and hedgehog charges; gradient-flow unwinding times; contractible configuration space ⇒ bosonic FR sign; Dirac-string confinement (kinetic 7.33 vs 0.116 per length); τ½ = 0.826 R/c_s and 0.1457 as at R = a₀; reduction of the two-component quench to PHY-71; lattice phase table.
- **CITED (fetched 2026-12-05):** NIST constants; BFN mapping; MV hedgehog-suppressed O(3) (ordered at zero coupling on the simple cubic lattice; P* needs a decorated lattice); Eisenberg–Lieb polarization theorem; Wang–Senthil θ = nπ and the (E_fT M_f)_θ requirement; Krusch–Speight odd-Q fermionic option; Jäykkä–Speight knot destabilization; Derrick scaling; Weinberg–Witten; GW170817 speed bound.
- **ASSUMED:** m = m_e, c_s = c, g₁₂ = g, γ = 0, T: ψ → ψ*, symmetric quench drive (with sensitivity shown).
- **FITTED:** R = a₀ (one global fit, declared in §1).
- **UNVERIFIED:** 3+1D lattice, engineered photon phase, real-time knot lifetimes.

## 8. Sources (all fetched 2026-12-05)

- NIST CODATA 2022 values, https://physics.nist.gov/cgi-bin/cuu/Value?c, ?hbar, ?alph, ?me, ?e, ?bohrrada0, ?mec2mev.
- E. Babaev, L. D. Faddeev, A. J. Niemi, "Hidden symmetry and knot solitons in a charged two-condensate Bose system", PRB 65, 100512 (2002), arXiv:cond-mat/0106152.
- O. I. Motrunich, A. Vishwanath, "Emergent photons and new transitions in the O(3) sigma model with hedgehog suppression", arXiv:cond-mat/0311222 (full text read: §III, simple-cubic full suppression orders even at zero coupling; decorated lattice + neutral pairs give P*).
- E. Eisenberg, E. H. Lieb, "Polarization of interacting bosons with spin", PRL 89, 220403 (2002), arXiv:cond-mat/0207042.
- C. Wang, T. Senthil, "Time-reversal symmetric U(1) quantum spin liquids", PRX 6, 011034 (2016), arXiv:1505.03520 (full text read: Eq. 6 and Table I, §V).
- S. Krusch, M. Speight, "Fermionic quantization of Hopf solitons", CMP 264, 391 (2006), arXiv:hep-th/0503067.
- J. Jäykkä, J. M. Speight, "Supercurrent coupling destabilizes knot solitons", PRD 84, 125035 (2011), arXiv:1106.5679.
- G. H. Derrick, J. Math. Phys. 5, 1252 (1964), via https://en.wikipedia.org/wiki/Derrick%27s_theorem.
- S. Weinberg, E. Witten, "Limits on massless particles", Phys. Lett. B 96, 59 (1980), via https://en.wikipedia.org/wiki/Weinberg%E2%80%93Witten_theorem.
- LIGO/Virgo/Fermi GBM/INTEGRAL, "Gravitational waves and gamma-rays from a binary neutron star merger: GW170817 and GRB 170817A", ApJL 848, L13 (2017), arXiv:1710.05834.
