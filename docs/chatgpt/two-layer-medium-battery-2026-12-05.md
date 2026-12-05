# Two-layer medium: knots, light and a stretchy layer, kept apart. Do the four tests pass? (PHY-81, 2026-12-05)

- **Builds on:** [single-medium battery](single-medium-battery-2026-12-05.md) (PHY-76, 0 of 4), [medium effective dimension](medium-effective-dimension-2026-12-05.md) (PHY-78), [stringnet-rank2-ep-test](stringnet-rank2-ep-test-2026-12-04.md) (PHY-73), [hopfion-spin-half](hopfion-spin-half-2026-12-04.md) (PHY-75).
- **Script:** [physics/two_layer_medium_battery.py](physics/two_layer_medium_battery.py). **Tables:** [physics/two_layer_medium_battery_results.txt](physics/two_layer_medium_battery_results.txt).
- **Labels:** DERIVED (computed or proved here, given the stated medium), CITED (from a source fetched 2026-12-05, §8), ASSUMED (a modelling choice), FITTED (a value picked to match a target), UNVERIFIED, REPO (carried over from an earlier committed note).
- **Why this test:** PHY-76 found one structural clash. Knots need the internal arrow n **ordered**. The photon needs a gauge field that is **not** Higgsed by that order. Gravity needs a **spin-2** sector the medium didn't have. The obvious fix is separate sectors: one layer per job, coupled through standard, gauge-invariant terms. This note runs that medium through the **same four checks**, with the same single fit (R = a₀) and no new fit parameters.

## 0. Bottom line (plain words)

**Score: 2 of 4 pass, but only as "allowed", not "forced". Strict score (forced, no extra choices): 0 of 4.**

- **Photon: PASS (allowed).** A separate gauge layer keeps a gapless photon with two polarizations next to an ordered knot layer, and a knot sitting in it doesn't change that. This holds only because the knots carry **no electric charge**. If the knot field is charged, the photon gets a mass right away (lattice: Higgs mass M² ≈ 1.4–1.5 in lattice units). So the decoupling that saves light also makes the knots **invisible to light** at long range: no charge, no dipole, only a contact-range toroidal (anapole) moment. A too-strong mixing between the layers (ε = 0.5 with no Skyrme term) also breaks things. Knot order is lost, hedgehogs bind gauge monopoles, and the monopole density rises about 28×.
- **Spin ½: PASS (allowed, not forced).** Knots *may* be quantized as fermions (odd Hopf charge), but nothing in the medium forces it. The gauge layer does force a fermion, the charge–monopole bound state with J = ½, once a gapped charged boson is added. That fermion is not a knot, though, and θ = π is still only a choice.
- **τ_c: FAIL.** The release machinery is unchanged, and the new layers add **exactly zero** to a uniform release (plus a gravity term of size 1.75×10⁻⁴⁵). The result is **0.1457 as**, 2.4× below the window, the same as PHY-76.
- **Gravity: FAIL under no-tuning.** A massless helicity-2 mode with linear dispersion *can* be built (Gu–Wen type), and Weinberg–Witten is evaded. But three things are only reached by tuning or extra engineering:
  - matching the graviton speed to light to 10⁻¹⁵, which needs a separate stiffness tuned per layer;
  - universal coupling;
  - removing the helicity-0 partner, which otherwise has **negative** stiffness (−½k² vs +½k² for helicity 2).

## 1. The one fit and the knobs

- **FITTED (same as PHY-76, declared up front):** release-region size R = a₀ = ξ/α. No other knob is fitted.
- **Inputs (CITED, NIST CODATA 2022, fetched 2026-12-05):** c = 299 792 458 m/s; ħ = 1.054 571 817×10⁻³⁴ J s; α = 7.297 352 5643(11)×10⁻³; m_e = 9.109 383 7139(28)×10⁻³¹ kg; e = 1.602 176 634×10⁻¹⁹ C; G = 6.674 30(15)×10⁻¹¹ m³ kg⁻¹ s⁻²; cross-check a₀ = 5.291 772 105 44(82)×10⁻¹¹ m (ours agrees to 6×10⁻¹⁰).
- **CITED thresholds and bounds:**
  - compact U(1) (Wilson action) transition at β_c = 1.0111331(21) (Arnold–Bunk–Lippert–Schilling, hep-lat/0210010, Eq. 3);
  - GW170817: −3×10⁻¹⁵ < (c_g − c)/c < +7×10⁻¹⁶ (1710.05834);
  - Cassini: γ − 1 = (2.1 ± 2.3)×10⁻⁵ (Bertotti–Iess–Tortora, Nature 425, 374).

## 2. The medium (ASSUMED construction, standard pieces)

| sector | what it is | knob | label |
|---|---|---|---|
| (A) knot layer | ordered CP¹/O(3) arrow n (two-component condensate in the σ-model limit, BFN map as in PHY-76) **plus a Faddeev–Skyrme term κ_S** so hopfions have a stable size (Faddeev–Niemi). Released by PHY-71/76's quench with c_s = c, μ = m_ec² | J (stiffness), κ_S | ASSUMED (κ_S is added, not generated: §3b) |
| (B) gauge layer | independent compact U(1), Wilson action, held in its **Coulomb phase** β > β_c | β = 1.3 (lattice) | ASSUMED phase choice |
| (C) metric layer | symmetric-tensor gauge field h_ij with linearized-diffeo gauge symmetry and an energetic scalar constraint (Gu–Wen lattice-boson construction) | its stiffnesses g, J_h | ASSUMED |
| A–B coupling | **kinetic mixing** of the photon field strength F with the knot layer's CP¹ field strength f = ½ n·(∂n×∂n) (Holdom's two-U(1) mixing form). Lattice: S_mix = −ε Σ_p sin θ_p Ω_p(n), with Ω_p the Berg–Lüscher solid angle of n around plaquette p. Gauge-invariant, and the knot layer stays **neutral** | ε | ASSUMED form, CITED type |
| leak control | **minimal charge** coupling of the CP¹ spinor z to the photon link, −J Σ 2Re(z_x† e^{iθ} z_{x+μ}) | J | control only |
| (A,B)–C | h_ij T^ij with strength √(8πG) for every layer | — | ASSUMED universal (§3d shows nothing forces it) |

## 3. The battery

### 3a. Photon: does a gapless two-polarization photon survive with knots present? → **PASS (allowed; protected once chosen)**

**Argument (DERIVED):**
- A photon mass needs a term in A with no derivative. Gauge invariance forbids that unless a **charged** field condenses (the Higgs mechanism, PHY-76 §3a).
- Kinetic mixing involves only F = dA, so it cannot give the photon a mass.
- So with a neutral knot layer, the photon stays gapless as long as layer B is in its Coulomb phase. In 3+1D that phase has d − 2 = 2 polarizations.

**Lattice check (DERIVED, `mc`).** 4D Euclidean compact U(1) on 6⁴ and 8⁴ lattices (also 12³×4 for the knot), Metropolis, 3000 sweeps after 500 thermalization (1500/300 on 8⁴), fixed seeds, 10-block errors.

Diagnostics:
- **A_T:** the connected transverse field-strength correlator ⟨|F_{μν}(k)|²⟩/V, with k along μ, at k₁ = 2π/L and k₂ = 4π/L.
  - Coulomb phase: A_T is flat (ratio 1, value 1/β_R).
  - Higgs phase: the ratio rises toward k̂₂²/k̂₁² (3.00 at L = 6, 3.41 at L = 8).
- **ρ_mono:** DeGrand–Toussaint monopole density.
- **A_L:** the field-strength correlator in planes ⊥ k. It is nonzero only when monopoles (Bianchi violations) are present.
- **m:** magnetization of n.
- **ρ_hh:** hedgehog density of n.

Validation: free field at β = 4 gives A_T = 0.267/0.256 against 1/β = 0.25, ratio 0.99/1.04. The raw plaquette sum around every cube is ≤ 9×10⁻¹⁴.

| run | lattice | ε | κ_S | m | ρ_mono | A_L(k₁) | A_T(k₁) | ratio | reading |
|---|---|---|---|---|---|---|---|---|---|
| U(1), β = 0.8 | 6⁴ | – | – | – | 0.2451 | 1.83 | 1.895 | 0.994 | confined control (monopole plasma) |
| U(1), β = 1.3 | 6⁴ / 8⁴ | – | – | – | 0.0022 / 0.0021 | 0.015 | 1.008 / 1.022 | 1.014 / 0.996 | Coulomb control |
| two-layer, J = 1 | 6⁴ | 0 | 0 | 0.822 | 0.0020 | 0.014 | 1.058 | 0.953(28) | ordered knots **and** a Coulomb photon |
| two-layer | 6⁴ | 0.1 / 0.2 / 0.3 | 0 | 0.821 / 0.817 / 0.807 | 0.0021–0.0022 | 0.014–0.015 | 1.00–1.02 | 1.002 / 0.970 / 1.027 | both survive; hedgehogs appear at 0.3 (ρ_hh = 0.0015) |
| two-layer | 6⁴ / 8⁴ | **0.5** | 0 | **0.021 / 0.023** | **0.059 / 0.051** | **0.35 / 0.33** | 1.18 / 1.10 | 0.92 / 0.93 | **leak:** knot order lost (ρ_hh = 0.55), monopoles up ~28×; see below |
| two-layer | 6⁴ | 1.0 | 0 | 0.035 | 0.101 | 0.36 | 0.586 | 1.045 | worse |
| two-layer + Skyrme | 6⁴ | 0.5 | 0.05 | 0.814 | 0.0021 | 0.014 | 1.046 | 0.947(24) | order and photon restored |
| two-layer + Skyrme | 6⁴ / 8⁴ | 0.5 | 0.2 | 0.846 / 0.843 | 0.0021 | 0.015 | 0.989 / 0.935 | 1.012(24) / 1.109(50) | restored (8⁴ is 2σ above 1, far from 3.41) |
| static Q = 1 hopfion in layer A | 12³×4 | 0 / 0.5 / 1.0 | – | (fixed) | 0.0021 | 0.015 | 0.95 / 0.92 / 0.97 | 1.040 / 1.081 / 1.036 | **knot present, photon unchanged** |
| **leak control:** charged CP¹, ordered (J = 1) | 6⁴ / 8⁴ | – | – | 0.683 / 0.680 | 0.0002 | 0.001 | **0.391 / 0.283** | **1.666 / 1.990** | **Higgs:** M² = 1.50 / 1.39 from the ratio, consistent across L |
| charged CP¹, disordered (J = 0.15) | 6⁴ | – | – | 0.026 | 0.0021 | 0.015 | 1.020 | 0.974 | gapped charges leave the photon intact |

**What the knot does to the photon (DERIVED):**
1. **Static field only.** With a hopfion in layer A, the photon's fluctuation correlator, monopole density and A_L all match the knot-free run within errors. The knot only induces a static field: ⟨F_p⟩ = s Ω_p with s = 0.3635(25) at ε = 0.5 and 0.6650(34) at ε = 1.0. The linear-response value is ε/β = 0.3846 and 0.7692. The shortfall (5% and 14%) is the sin θ nonlinearity plus fluctuation renormalization.
2. **The knot is neutral and has no dipole** (`knot` stage, continuum grid, Q = ±1, 2, R₀ = 2–4).
   - The CP¹ field B_f is divergence-free, so the knot's charge (∝ ∮ of the induced current) is 0.
   - The net flux ∫B_f is ≤ 7×10⁻⁷ for R₀ ≤ 3 and 9×10⁻⁴ at R₀ = 4 (the knot touches the grid edge), against ∫B_f² ≈ 140–550 on the same grids. So the magnetic dipole ε∫B_f is 0.
   - The only moment that survives is the **toroidal (anapole) moment** t = ½∫ r×B_f = −20.38 R₀² (Q = ±1) and −22.26 R₀² (Q = 2), along the knot axis. In this ansatz it doesn't flip with the sign of Q: mirror images share it.
   - A toroidal moment makes no field outside the knot. **Light sees the knot only on contact.** If knots are meant to be charged particles (electrons), this medium doesn't do it.
3. **Integrating out the photon gives the knot a *negative* Skyrme term (DERIVED).** With F ≈ θ, S = (β/2)Σθ² − εΣθΩ. Minimizing over θ (Ω is closed when there are no hedgehogs) gives θ = εΩ/β and S_eff = −(ε²/2β) Σ Ω². The coupling to light **weakens** the knot's size stabilization (Derrick). In the Gaussian estimate the knot layer needs κ_S > ε²/(2β) (= 0.096 at ε = 0.5). On the lattice κ_S = 0.05 was already enough, so the true threshold is lower than this estimate (UNVERIFIED where exactly). Without κ_S, ε = 0.5 tips the layer into a hedgehog-rich disordered state. The hedgehogs (Ω-flux 4π) then drag gauge monopoles with them. This is the **"coupling destroys the decoupling" leak**, and it is real.

**Forced or allowed?** Gaplessness is forced by gauge invariance *once* three choices are made: (i) the knot layer is neutral, (ii) β > β_c, (iii) ε is small or κ_S is present. All three are choices. **Allowed.**

**Caveat (ASSUMED):** the photon speed (layer B stiffness ratio) and the knot layer's light cone (c_s = c) are independent knobs, set equal by hand. This is the same issue as 3d below.

### 3b. Spin ½: is the FR sign or θ = π achievable, and is it forced or merely allowed? → **PASS (allowed, not forced)**

1. **Knots (CITED + DERIVED).**
   - In the σ-model layer, density zeros are forbidden, which is the condition PHY-76 lacked. Krusch–Speight then show Hopf solitons **can** be quantized as fermions when Q is odd (hep-th/0503067: "can be quantized as fermions if their Hopf charge is odd").
   - It is a **choice of quantization**: bosonic quantization is equally consistent.
   - Layers B and C add nothing that fixes the choice. Kinetic mixing is quadratic in F and carries no ε-tensor, so it contains no Wess–Zumino/Hopf-type term.
   - **Allowed, not forced.**
2. **The gauge layer has fermions, but they aren't knots (CITED).**
   - Compact U(1) in its Coulomb phase has gapped magnetic monopoles (DeGrand–Toussaint; our ρ_mono = 0.0021 > 0).
   - Add a gapped charged boson. Our J = 0.15 run shows such matter leaves the photon intact.
   - The charge–monopole composite then "may bear net half-integer spin", and composites obey the usual spin–statistics link (Goldhaber, PRL 36, 1122). With minimal Dirac charges, J = eg/4π = ½.
   - So a **fermion is forced to exist** once a gapped charged boson is included. Including that boson is itself an ASSUMED choice, and the fermion is a dyon, not a hopfion.
3. **θ = π (CITED, Wang–Senthil).** Time reversal allows only θ = 0 or π. The θ = π family (E_fT M_f)_θ needs Kramers-fermion charges (Table I). Nothing in layers A–C forces that matter content. With the neutral coupling, θ is not even tied to the knots. **Allowed, not forced.**

Strict reading ("a knot is forced to be a fermion"): **FAIL**. Lenient reading ("spin ½ is achievable in the medium"): **PASS**. It counts as an allowed pass.

### 3c. Release delay τ_c (target 0.35–0.9 as) → **FAIL**

- **Same machinery (REPO PHY-71/76, re-run here unchanged, `tau`):** 3D radial quench, γ = 0, c_s = c, R = a₀ (the one fit). Result: t½ = 113.13 ξ/c = **0.14572 as**, F′ = 0.8255, **2.4× below** the window. This reproduces PHY-76's 0.1457.
- **Coupling to the new layers changes nothing (DERIVED).**
  - A release of a uniform region keeps n uniform, so f = ½ n·(∂n×∂n) = 0 identically.
  - The Skyrme term (∝ f²) and the photon mixing (∝ f) are therefore **exactly zero** during the release.
  - The metric layer couples at strength √(8πG). The dimensionless size is α_G = G m_e²/(ħc) = **1.75×10⁻⁴⁵** (from the fetched CODATA G).
- No new length scale appears. Reaching the window would still need R = 2.4–6.2 a₀, a second fit the rules don't allow.

### 3d. Gravity: a massless spin-2 mode coupling universally, consistent with WW and GW170817? → **FAIL under no-tuning**

**Polarization count (DERIVED, `grav`, k along z, helicity from rotation about k):**

| tensor-layer model | gapless modes | helicities | Fierz–Pauli stiffness (per k², normalized) |
|---|---|---|---|
| elastic solid (displacement u_i) | 3 | 0, ±1 | – |
| symmetric tensor, no gauge | 6 | 0, 0, ±1, ±2 | – |
| scalar-charge rank-2 (Pretko type, A_ij → A_ij + ∂_i∂_jλ) | 5 | 0, ±1, ±2 | – |
| linearized-diffeo gauge only (vector charge) | 3 | 0, ±2 | **−0.5**, +0.5, +0.5 |
| linearized diffeo + scalar constraint (Gu–Wen type) | **2** | **±2** | +0.5, +0.5 |

What the table shows:
- **An ordinary elastic layer has no helicity-2 mode at all.** "Stretchy" isn't enough. Gravity needs a *tensor gauge* layer.
- The Fierz–Pauli (linearized Einstein) potential is gauge-invariant to machine precision (0.0). With the vector gauge symmetry alone, its helicity-0 transverse-trace mode has **negative stiffness (−½k²)**, the conformal-mode problem. A medium with that layer is unstable unless a scalar constraint removes the mode.
- Gu–Wen impose the constraint energetically, (δ_ij∂² − ∂_i∂_j)θ_ij = 0 (CITED gr-qc/0606100), and obtain **only helicity ±2, linear dispersion ω ∼ √(gJ)|k|**.
- Xu's earlier rank-2 boson liquid has **ω ∼ k²** soft gravitons (CITED cond-mat/0602443). That would fail GW170817 outright.

**Weinberg–Witten (CITED):** WW forbids massless j > 1 particles when there is a Lorentz-covariant energy-momentum tensor. Gu–Wen: "the energy-momentum tensor in our model is not invariant under the linearized diffeomorphism (although the action is invariant). This is the reason why emergent gravitons are possible." **Evaded, the same way GR evades it.**

**The tuning wall (CITED + DERIVED):**
1. **Speed.** The graviton speed √(gJ) (layer C) and the photon speed (layer B) come from different layers' stiffnesses. Nothing in the construction equates them. GW170817 needs them equal to −3×10⁻¹⁵ … +7×10⁻¹⁶. Interactions can drive the speeds together (Chadha–Nielsen), but "the differences normally vanish only logarithmically, so that an exponentially large energy trajectory is required", and "the largest velocity difference should be in [the] system with the weakest interaction", which is gravity (Anber–Donoghue 1102.0789). **Tuned, not derived.**
2. **Universality.** Each layer couples to h_ij with its own constant. Weinberg's universality argument assumes Lorentz invariance, which this medium only has as an emergent symmetry. Gu–Wen themselves say the right nonlinear interactions might come "by fine tuning the lattice model". **Not forced.**
3. **Helicity 0.** If the scalar constraint is relaxed, the helicity-0 mode either destabilizes the medium (negative stiffness) or, given a positive stiffness, mediates an extra scalar force. Cassini's γ − 1 = (2.1 ± 2.3)×10⁻⁵ then bounds it. The constraint is itself engineering (ASSUMED).

**Result:** a massless spin-2 mode is **allowed** (WW evaded), but universal coupling and c_g = c are **not forced** and need tuning the rules forbid → **FAIL**.

## 4. Scorecard

| test | result | forced or allowed | one-line reason | labels |
|---|---|---|---|---|
| (1) photon | **PASS** | allowed (protected once chosen) | separate Coulomb-phase U(1) + neutral mixing: flat A_T (ratio 0.95–1.08) with ordered n or a static knot; a charged knot layer Higgses it (M² ≈ 1.4–1.5); strong ε without κ_S leaks (monopoles ~28×) | DERIVED, CITED |
| (2) spin ½ | **PASS** | allowed, not forced | odd-Q fermionic FR quantization allowed in the σ-model layer; dyon fermions forced only if charged bosons are added; θ = π a free choice | CITED, DERIVED |
| (3) τ_c | **FAIL** | – | 0.1457 as at R = a₀ (unchanged; new layers contribute exactly 0, gravity 1.75×10⁻⁴⁵) | DERIVED, FITTED (R only) |
| (4) gravity | **FAIL** | spin-2 allowed; universality and c_g = c need tuning | Gu–Wen-type tensor layer gives ±2 with ω ∝ k and evades WW; GW170817 speed match and universal coupling are not produced by the medium; helicity-0 partner has stiffness −½k² unless constrained | DERIVED, CITED |

**Count: 2 of 4 (both "allowed"); 0 of 4 forced.** Compared with PHY-76 (0/4, two of them forced failures), separating the layers turns the photon and spin-½ failures into allowed passes. It does **not** make anything forced. It also moves the old clash rather than removing it: knots that don't Higgs the photon are knots light can't see.

## 5. What this tells us

- **The layers work as plumbing, not as unification (DERIVED).** Every pass came from giving a job its own sector and keeping the sectors apart. That is the standard-model-style "add a field per force" outcome, not a single medium explaining several forces.
- **The new clash (DERIVED):** charge vs knot. A knot is a texture of an *ordered* field. If that field carries the photon's charge, order means Higgs (leak-control runs). If it doesn't, the knot is neutral, with only a contact-range anapole moment.
- **Possible ways out (all UNVERIFIED, not tested here):**
  - the knot carries charge through a **topological** coupling (a Goldstone–Wilczek-type current) rather than minimal coupling;
  - the knot binds a gauge-layer monopole/dyon. Not possible here: the knot has zero hedgehog charge, so there is no topological binding, PHY-76 §3b.5.
- **The speed-matching problem is generic.** Any multi-layer medium has one stiffness per layer, so one "speed of light" per layer. GW170817 makes the graviton/photon pair the hardest to match, and Anber–Donoghue's RG argument says it is the slowest to converge.

## 6. Reproduce

```
cd docs/chatgpt/physics
python3 two_layer_medium_battery.py consts   # constants
python3 two_layer_medium_battery.py grav     # polarisation / helicity / Fierz-Pauli stiffness, < 1 s
python3 two_layer_medium_battery.py knot     # hopfion charge, flux, toroidal moment, ~5 s
python3 two_layer_medium_battery.py tau      # PHY-76 release machinery at R = a0, ~1 min (imports single_medium_battery.py)
python3 two_layer_medium_battery.py mc       # 20 lattice runs, 7 processes, ~15 min on 8 cores
python3 two_layer_medium_battery.py report   # writes two_layer_medium_battery_results.txt
```
Checkpoints go to `$TLM_OUT` (default /workspace/phy81/runs). Seeds are fixed per run tag. NumPy only.

The κ_S and ε-scan runs (ε = 0.1–0.3; κ_S = 0.05, 0.2) were added **after** the ε = 0.5 run disordered, to locate the leak. They test stability; they don't fit any target. An earlier pass of the first 13 runs used Python's randomized `hash()` for seeds. It gave the same physics (e.g. ε = 0.5: m = 0.016, ρ_mono = 0.044), and all of it was re-run with deterministic seeds for the tables here.

## 7. Claim ledger

- **DERIVED:**
  - gauge invariance ⇒ no photon mass without a charged condensate;
  - lattice table §3a (Coulomb with ordered n and with a static knot; Higgs leak M² ≈ 1.4–1.5 when charged; mixing leak at ε = 0.5, κ_S = 0; restoration with κ_S ≥ 0.05);
  - induced field slope 0.3635/0.6650 vs ε/β;
  - knot charge 0, dipole 0, toroidal moment −20.38 R₀² (Q = ±1);
  - S_eff = −(ε²/2β)ΣΩ² (negative Skyrme shift);
  - τ_c = 0.14572 as with exactly zero layer correction, α_G = 1.75×10⁻⁴⁵;
  - polarization/helicity table and Fierz–Pauli stiffness ±½.
- **CITED (fetched 2026-12-05):** CODATA constants and G; β_c = 1.0111331(21); Holdom kinetic mixing; Faddeev–Niemi knots; BFN; Jäykkä–Speight; Krusch–Speight; Wang–Senthil; Goldhaber; DeGrand–Toussaint; Weinberg–Witten; Gu–Wen; Xu; Pretko; Chadha–Nielsen; Anber–Donoghue; GW170817 bound; Cassini γ.
- **ASSUMED:**
  - the three-sector construction, including κ_S added by hand and the Gu–Wen-type scalar constraint;
  - a neutral knot layer;
  - β = 1.3 and J = 1 (lattice units);
  - c_s = c for layer A, and equal light cones for all layers;
  - universal h·T coupling.
- **FITTED:** R = a₀ (one global fit, as in PHY-76).
- **UNVERIFIED:**
  - the exact κ_S threshold;
  - dynamic knots in the MC (only a static knot was tested);
  - real-time (Minkowski) dynamics;
  - a lattice simulation of the tensor layer itself (only its linear k-space structure was checked);
  - topological-charge routes for the knot.

## 8. Sources (all fetched 2026-12-05)

- NIST CODATA 2022: https://physics.nist.gov/cgi-bin/cuu/Value?c, ?hbar, ?alph, ?me, ?e, ?bg, ?bohrrada0, ?mec2mev.
- G. Arnold, B. Bunk, Th. Lippert, K. Schilling, "Compact QED under scrutiny: it's first order", arXiv:hep-lat/0210010 (full text: β_T = 1.0111331(21), Eq. 3).
- B. Holdom, "Two U(1)'s and ε charge shifts", Phys. Lett. B 166, 196 (1986), INSPIRE record + abstract.
- L. Faddeev, A. J. Niemi, "Knots and particles", Nature 387, 58 (1997), arXiv:hep-th/9610193.
- E. Babaev, L. D. Faddeev, A. J. Niemi, arXiv:cond-mat/0106152. J. Jäykkä, J. M. Speight, arXiv:1106.5679.
- S. Krusch, J. M. Speight, "Fermionic quantization of Hopf solitons", arXiv:hep-th/0503067.
- C. Wang, T. Senthil, "Time-reversal symmetric U(1) quantum spin liquids", PRX 6, 011034, arXiv:1505.03520 (full text, Table I).
- A. S. Goldhaber, "Spin and statistics connection for charge-monopole composites", PRL 36, 1122 (1976), INSPIRE abstract.
- T. A. DeGrand, D. Toussaint, "Topological excitations and Monte Carlo simulation of abelian gauge theory", PRD 22, 2478 (1980), INSPIRE abstract.
- E. Eisenberg, E. H. Lieb, arXiv:cond-mat/0207042 (context from PHY-76).
- S. Weinberg, E. Witten, "Limits on massless particles", PLB 96, 59 (1980), INSPIRE abstract.
- Z.-C. Gu, X.-G. Wen, "A lattice bosonic model as a quantum theory of gravity", arXiv:gr-qc/0606100 (full text).
- C. Xu, "Novel algebraic boson liquid phase with soft graviton excitations", arXiv:cond-mat/0602443.
- M. Pretko, "Emergent gravity of fractons: Mach's principle revisited", arXiv:1702.07613.
- S. Chadha, H. B. Nielsen, "Lorentz invariance as a low-energy phenomenon", Nucl. Phys. B 217, 125 (1983), INSPIRE abstract.
- M. M. Anber, J. F. Donoghue, "The emergence of a universal limiting speed", arXiv:1102.0789.
- LIGO/Virgo/Fermi GBM/INTEGRAL, GW170817 and GRB 170817A, arXiv:1710.05834.
- B. Bertotti, L. Iess, P. Tortora, "A test of general relativity using radio links with the Cassini spacecraft", Nature 425, 374 (2003), nature.com abstract.
