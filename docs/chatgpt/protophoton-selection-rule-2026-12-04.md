# Dan's "protophoton" idea vs the photon selection rule (PHY-72, 2026-12-04)

**Hypothesis (Dan's):** photons are pre-formed knotted or looped excitations held inside composites, like popcorn kernels. They need rotational energy to break free.

**Question tested:** does the repo's medium/knot framework *naturally* reproduce the single-photon selection rule? The rule says one photon carries one unit of angular momentum (ħ), electric-dipole emission needs Δl = ±1, and ΔL = 0 one-photon decays are forbidden or strongly suppressed (H 2s). If the framework does reproduce it, does that count as evidence for pre-formed photons?

**Short answer**
- **Consistency: yes.** The emergent transverse photon (compact U(1) in its Coulomb phase, see [string-net photon test](string-net-photon-test-2026-12-04.md)) reproduces the rule exactly on the lattice. There is no l = 0 radiation, a rotating dipole gives ⟨m⟩ = 0.9999 ħ per photon, and l = 2 is suppressed as ≈ 0.45 (ka)^2.11.
- **Not from the knot.** The rule comes from the photon field being transverse and spin-1. It would hold for *any* such field coupled to a small source. Knot release does not produce it.
- **Linked-flux-loop version: ruled out.** A released Hopf link carries net photon helicity N₊ − N₋ = Lk·Φ², with zero total angular momentum. With the compact-U(1) flux quantum that is π/α ≈ **430.5 ħ of net helicity per link**, carried by ≳ 2700 photons in our geometry, so one link is not one photon. One link per photon would need α = π. Single-photon atomic emission rules this version out.
- **A distinguishing prediction would have to come from release *dynamics*.** That means a finite onset delay, a threshold (gate tension or angle), or a non-exponential start. None of these is fixed yet without tuning (see [phase switch](phase-switch-tau-c-2026-12-04.md)).

Labels: **DERIVED** (computed here, conditional on stated inputs), **ASSUMED** (model premise), **CITED** (fetched this session, 2026-12-04), **FITTED**, **UNVERIFIED**.

Scripts: [physics/protophoton_selection_rule.py](physics/protophoton_selection_rule.py) (lattice and knot runs) and [physics/protophoton_selection_report.py](physics/protophoton_selection_report.py) (tables). Output is in [physics/protophoton_selection_results.txt](physics/protophoton_selection_results.txt). Checkpoints are in /tmp/proto. Total run time is about 7 min on 1 core.

---

## 1. Sources (CITED, fetched 2026-12-04)

| quantity | value | source |
|---|---|---|
| H 2p→1s (E1, 2p ²P°₁/₂) A | 6.2648×10⁸ s⁻¹ (2p ²P°₃/₂: 6.2647×10⁸) | NIST ASD, H I lines 121–122 nm |
| H 2s→1s one-photon M1 A | 2.495×10⁻⁶ s⁻¹ | NIST ASD (same query, "M1" line) |
| Lyman-α vacuum wavelength (2p₁/₂) | 121.5673644608 nm | NIST ASD |
| H 2s→1s two-photon rate | 8.2284 s⁻¹ (theory) | Tung, Salamo & Chan, Phys. Rev. A 30, 1175 (1984), abstract |
| same, earlier theory | 8.2283 Z⁶ s⁻¹ (Klarsfeld), 8.226 Z⁶ s⁻¹ (Shapiro & Breit, Phys. Rev. 113, 179 (1959)) | O'Connell, PhD thesis, Stirling (1975), and PR abstract |
| first observation of H 2s two-photon decay | observed, lifetime "consistent with the predicted value", angular distribution "does not disagree" with the predicted factor | O'Connell thesis abstract (1975). Krüger & Oed, Phys. Lett. A (1975), doi:10.1016/0375-9601(75)90187-5, measured value: **UNVERIFIED** (abstract paywalled) |
| fine-structure constant α | 7.2973525643×10⁻³ | CODATA 2022 (NIST) |
| Bohr radius a₀ | 5.29177210544×10⁻¹¹ m | CODATA 2022 (NIST) |
| knotted light fields exist as free Maxwell solutions | — | Irvine & Bouwmeester, Nature Phys. 4, 716 (2008); Kedia, Bialynicki-Birula, Peralta-Salas & Irvine, PRL 111, 150404 (2013), abstract |
| helicity = linking of flux tubes | — | Moffatt, J. Fluid Mech. 35, 117 (1969) (metadata only) |
| topological (Hopf-index) EM theory | — | Rañada, Lett. Math. Phys. 18, 97 (1989) (metadata only) |
| EM helicity paper | — | Trueba & Rañada, Eur. J. Phys. 17, 141 (1996) (metadata only; PDF blocked, so the N_R − N_L normalization is **DERIVED** below, not taken from it) |
| quantum jumps are continuous and coherent, and agree with quantum trajectory theory "essentially without adjustable parameters" | — | Minev et al., Nature 570, 200 (2019), abstract |
| photon antibunching in resonance fluorescence | — | Kimble, Dagenais & Mandel, PRL 39, 691 (1977) (metadata only) |

Not fetched this session, so standard textbook results are re-derived instead of cited: the vector-spherical-harmonic multipole expansion and the per-channel angular momentum dL_z/dt = (m/ω)·P. The lattice checks these numerically (§3).

---

## 2. Analytic part (DERIVED)

### 2a. Where ΔL = ±1 comes from
- A massless spin-1 *transverse* field has radiation multipoles only for l ≥ 1. The transverse vector harmonics are **X**_lm ∝ **L**Y_lm, and **L**Y₀₀ = 0, so **there is no l = 0 radiation of any kind**. A spherically symmetric ("breathing") source cannot radiate at all. That follows from Gauss's law plus transversality, not from any property of the source.
- A multipole photon in channel (l, m) carries J_z = mħ and energy ħω. One photon therefore changes the source's angular momentum by j = l ≥ 1 with |m| ≤ l. In the small-source limit ka ≪ 1, the E-l amplitude scales as (ka)^l, so l = 1 dominates and l = 2 costs (ka)². Parity (E-l has parity (−1)^l) then turns J-conservation into the one-electron rule Δl = ±1.
- **None of this uses the source's internal structure.** Any small source coupled to a transverse spin-1 field obeys it. That includes a QED electron, a classical antenna, or a "knot". So reproducing it is a **consistency check, not evidence** for pre-formed photons.
- **A correction to how we framed this earlier in chat.** "H 2s is stuck because it has no rotation to give up" is not quite right. 2s₁/₂ → 1s₁/₂ is J = ½ → ½, and one photon with j = 1 *is* allowed by angular momentum (½ ⊗ 1 ∋ ½) as M1. What blocks E1 is **parity**, and the nonrelativistic M1 matrix element vanishes because the radial wavefunctions are orthogonal. That is why NIST lists the M1 rate as 2.495×10⁻⁶ s⁻¹ (CITED), i.e. 4.0×10⁻¹⁵ of the 2p E1 rate. The two-photon channel (8.2284 s⁻¹, 1.3×10⁻⁸ of E1) wins, giving a 2s lifetime of 0.12 s against 1.596 ns for 2p (DERIVED from CITED rates).

### 2b. What a released knot carries
Take a closed flux configuration of the emergent photon field: two flux loops of flux Φ with linking number Lk, initially static (E = 0).
- Magnetic helicity is ∫**A**·**B** = 2 Lk Φ² (Moffatt linking; self-helicity is 0 for untwisted planar loops). The free-field conserved EM helicity is 𝓗 = ½∫(**A**·**B** + **C**·**E**) = Lk Φ² because E = C = 0 at t = 0.
- Expand in circular modes (Heaviside–Lorentz, ħ = c = 1, i**k̂**×**ε**_λ = λ**ε**_λ). Then **A**_λ = λ**B**_λ/k, energy U = Σ_λ∫|B_λ|²/2, photon number N_λ = ∫|B_λ|²/(2k), and **𝓗 = N₊ − N₋** (in ħ). This is exact, and checked numerically below to 1 part in 10⁵.
- Total photon number is N₊ + N₋ ≥ |𝓗|. It depends on the knot's *shape* (w/R₀), not its size, because Maxwell's equations are scale-free. It is **not fixed by the Hopf charge**.
- **Total angular momentum.** **J** = ∫**x**×(**E**×**B**) = 0 for a static start. So releasing a knot sends out photons with ±1 ħ helicity *each*, because that is what the field allows. The *net* angular momentum of the burst is 0, and the net helicity is Lk·Φ². **A knot release does not make a source change its J by 1.**
- **Flux quantization.** In compact U(1) (the medium that gave us photons), the minimal flux is Φ₀ = 2π/e (ħ = 1). With e² = 4πα (HL), Φ₀² = π/α = **430.51** (DERIVED with CITED α). So one minimal Hopf link releases **430.5 ħ of net helicity**. Making one link equal one net photon needs Φ² = 1, i.e. e² = 4π², i.e. **α = π**. That is 430× the measured value and far above the α ≲ 0.19 cap the string-net test found.

---

## 3. Numerical part (DERIVED; lattice = linearized Coulomb phase of compact U(1) = Yee/Maxwell lattice)

**Set-up (ASSUMED):**
- Lattice: N = 128³, h = 1, c = 1, dt = 0.5, with a graded sponge (24 cells).
- Driving current: J = Re[j(x)e^{−iωt}] with a Gaussian blob of width s = 1.5 and λ = 16 cells (kh = 0.395); λ = 24 and 32 were used as lattice checks.
- Fields are Fourier-filtered at ω over the last 3 periods. They are sampled on a sphere R = 20 (24 × 48 Gauss–Legendre points), and r̂·**E**, r̂·**B** are projected onto Y_lm, l ≤ 6.
- E/M multipole power is |c_lm|²/(l(l+1)|h_l(kR)|²), using exact spherical Hankel functions so near-zone terms are included.
- ⟨m⟩ per photon (= L_z·ω/P) is computed two ways: from the m-weighted multipoles, and directly from the Maxwell-stress angular-momentum flux through the sphere.

### 3a. Sources with defined angular structure (λ = 16; fractions of radiated power)

| source (what ΔL it has) | E1 | M1 | E2 | l ≥ 3 | ⟨m⟩ multipoles | ⟨m⟩ direct flux | P / ∫j² |
|---|---|---|---|---|---|---|---|
| z-dipole (ΔL = 1, m = 0) | 1.000 | 1.4e-10 | 4.3e-09 | 3.7e-05 | 0.0000 | 0.0000 | 0.436 |
| rotating dipole (ΔL = 1, m = +1) | 1.000 | 1.5e-10 | 4.8e-09 | 4.3e-05 | **+0.9998** | **+0.9993** | 0.444 |
| current loop (M1, m = 0) | 1.2e-10 | 1.000 | 1.2e-13 | 5.2e-05 | 0.0000 | 0.0000 | 0.158 |
| linear quadrupole (ΔL = 2), ka = 0.79 | 2.4e-12 | 6e-16 | 1.000 | 5.0e-04 | 0.0000 | 0.0000 | 0.122 |
| **breathing (ΔL = 0)** | 1.7e-12 | 2.5e-16 | 6.8e-06 | 1.000 (all l = 4) | 0 | 0 | **2.4e-07** |

- **ΔL = 0 is forbidden (DERIVED).** The radial "breathing" current radiates 5.6×10⁻⁷ as efficiently as the dipole per unit ∫j². All of that residue sits in l = 4, the cubic-lattice harmonic.
  - It falls steeply as the wavelength is resolved better: 5.6e-07 at kh = 0.395, 4.9e-08 at 0.262 and 2.8e-09 at 0.197 (local exponent ≈ 6–10 in kh). So it is a lattice artifact that goes to 0 in the continuum.
  - The l = 0 coefficient of r̂·**E** is at round-off (≤ 1.6e-07; ≤ 3.6e-05 for the quadrupole source, which leaves a small static charge from the ramp).
- **One photon = one ħ (DERIVED).** For the m = +1 source, ⟨m⟩ = 0.9998 (multipoles) / 0.9993 (direct stress flux) at λ = 16, and 0.9999 / 0.9996 at λ = 24.
- **Calibration check.** Direct Poynting power ÷ multipole sum is constant to ±4% across sources (191–207). The scatter comes from lattice anisotropy; the fractions are unaffected.

### 3b. How strongly l ≥ 2 is suppressed: dipole displaced by a from the origin (λ = 16)

| ka | non-E1 / E1 | M1 / E1 | l=2 / E1 | (non-E1/E1)/(ka)² |
|---|---|---|---|---|
| 0.197 | 1.51e-02 | 9.37e-03 | 5.69e-03 | 0.388 |
| 0.395 | 6.21e-02 | 3.84e-02 | 2.35e-02 | 0.399 |
| 0.789 | 2.81e-01 | 1.69e-01 | 1.08e-01 | 0.451 |
| 1.184 | 7.92e-01 | 4.58e-01 | 3.10e-01 | 0.565 |
| 1.578 | 2.05 | 1.11 | 0.823 | 0.823 |
| 2.368 | 30.6 | 12.8 | 12.9 | 5.46 |

- **Fit (FITTED, descriptive) on the three smallest ka:** non-E1/E1 ≈ 0.455·(ka)^2.11. That is the expected (ka)² law, and it steepens as ka → 1.
- **Hydrogen scale (DERIVED from CITED λ_Lyα and a₀):** k·a₀ = 2.735×10⁻³, (ka₀)² = 7.5×10⁻⁶. This is an order-of-magnitude scale only, because the coefficient depends on the source shape.

### 3c. Knot release (spectral free Maxwell, periodic 12³ box, 128³)

Set-up: Gaussian flux tubes with w = 0.35, ring radius R₀ = 2 and Φ = 1, divergence-cleaned, with E = 0 at t = 0.

| configuration | ∫A·B / 2Φ² | 𝓗 = Lk Φ² | N₊ − N₋ | N₊ + N₋ (Φ²) | net helicity fraction | J_z |
|---|---|---|---|---|---|---|
| Hopf link, Lk = +1 | +1.0000 | +1.0000 | +1.0000 | 6.221 | +0.161 | 0 |
| Hopf link, Lk = −1 (mirror) | −1.0000 | −1.0000 | −1.0000 | 6.221 | −0.161 | 0 |
| unlinked pair (control) | −0.051 | −0.051 | −0.051 | 4.259 | −0.012 | 0 |
| single ring (control) | 0.0000 | 0 | 0 | 3.110 | 0 | 0 |

- Moffatt's linking law and 𝓗 = N₊ − N₋ both hold to 1e-5.
- The unlinked control's −0.05 is a finite-box tail and image overlap (ring separation 6.4 in a 12-wide periodic box).
- **With the quantized flux Φ₀² = π/α:** one Hopf link gives 430.5 ħ of net helicity and about 2700 photons in this geometry, with 84% of those photons cancelling in helicity pairs.

**What was not done (honest scope):**
- I did not release a GP/Faddeev hopfion into the photon field. The repo has no consistent coupling between the GP hopfion's n-field and the compact-U(1) photon, and PHY-69 stages 3–4 showed that tying the fluid to the photon needs tuning, while the fluid's own vortex strings gap the photon.
- So "knot release" here means a knot *of the photon field itself*: knotted flux, which compact U(1) does have. For any other knot coupled with charge e, the radiated net helicity is still Q·Φ², so the photon-count conclusion of 2b carries over (DERIVED as a scaling; not simulated).

---

## 4. Generic vs specific, and what could distinguish them

**Generic (any transverse spin-1 field; gives no support to "pre-formed"):**
- ±ħ per photon;
- no l = 0 radiation;
- Δl = ±1 dominance with (ka)² suppression of l = 2;
- the 2s metastability pattern (parity plus radial orthogonality).

Standard QED, where the photon is created at emission, gives all of these with the same numbers.

**Specific to the knot picture, and its status:**

| candidate signature | status |
|---|---|
| a knot of quantized photon flux released as "the photon" | **Ruled out.** It carries 430.5 ħ of net helicity and ≳ 10³ photons per link (DERIVED). Lyman-α decay emits a single 10.2 eV photon, and resonance fluorescence is antibunched, i.e. one photon at a time (Kimble–Dagenais–Mandel 1977, CITED by title only). Rescue needs α = π. |
| a knot with sub-quantum flux (Φ² = 1 per photon) | It is then just a single-photon wavepacket with no topological protection. That is empirically the same as a QED dressed state (a polariton-like "protophoton"). Nothing to test. |
| finite release time before emission starts (ties to τ_c) | **Open.** QED gives exponential decay from t ≈ 0. A knot release needs at least the light-crossing time of the knot. If the size is ~2–5 a₀ (c·τ_c = 1.98–5.10 a₀ for τ_c = 0.35–0.9 as, DERIVED with exact c and CITED a₀), the onset delay is attoseconds, unresolvable against ns lifetimes. Still **FITTED**: nothing sets the knot size (see the phase-switch note). |
| threshold ("gate tension") below which no photon releases | **Disfavored for spontaneous emission.** Spontaneous emission happens with no drive at all (the 2s→1s M1 and two-photon channels proceed spontaneously at their standard rates). A threshold could only apply to *stimulated* or photoemission channels, i.e. the attosecond-delay data, not to the selection rule. |
| continuous, finite-duration "jump" | Seen (Minev et al. 2019), but it matches standard quantum trajectory theory "essentially without adjustable parameters". Not distinguishing unless the knot model predicts a different duration. |

## 5. Verdict
1. **Does knot release give ΔL = ±1 and forbid ΔL = 0?** The *photon field* the medium produces does, exactly (lattice: ⟨m⟩ = 0.9998 ħ per photon, ΔL = 0 radiation ≤ 6×10⁻⁷ and going to 0 in the continuum, l = 2 ∝ (ka)^2.1). The *knot* adds nothing to it. A static knot releases zero net angular momentum and Lk·Φ² of helicity, spread over many photons.
2. **Honest negative:** the most literal "protophoton = linked flux loop" picture is ruled out by single-photon emission unless α = π.
3. **What survives:** "protophoton" as a pre-formed single-quantum excitation, which so far is observationally identical to QED. It only becomes testable if release *dynamics* (onset delay, threshold, hysteresis) are predicted without fitted scales. That is the same open problem as τ_c.
