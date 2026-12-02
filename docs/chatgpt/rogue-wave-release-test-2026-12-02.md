# Rogue-wave release test: could a knot "release" be a rogue wave? (2026-12-02)

Script: [physics/rogue_wave_release_test.py](physics/rogue_wave_release_test.py) (numpy only, fixed seed, about 35 s). Labels: **DERIVED** (computed here), **ASSUMED** (model premise), **CITED** (source fetched 2026-12-02, quoted below, or cited in the repo where noted), **FITTED** (a number set to reproduce τ_c), **UNVERIFIED**.

## Plain summary

A rogue wave is a giant wave that rises out of a calm sea, peaks at about three times the normal height, and then fades away. The math for it needs a fluid whose parts *pull together*. Your superfluid vacuum, as written in the repo, *pushes apart*, so the computer runs show that its calm state stays calm and no rogue waves form. If you simply flip the vacuum to "pull together," light itself would become unstable within a fraction of a nanometre of travel, which is ruled out. There is one honest way in that needs no flip: a swirling vortex line inside a push-apart superfluid wiggles according to the *pull-together* rogue-wave equation, and a knotted particle is a knotted vortex line. So a rogue-like wiggle running around the knot is real physics. Two catches remain. A rogue wave on its own is perfectly symmetric in time (it rises and falls the same way), so it cannot give your one-way lock/unlock behaviour. The one-way step has to come from the knot actually cutting and re-joining (a reconnection). Also, its timing depends on the knot's size, which we would have to pick by hand to land on 0.35–0.9 attoseconds. **Verdict: viable with a new assumption, and it explains the shape of a release but does not predict τ_c.**

## 1. Sources (all fetched 2026-12-02; open access)

- **Peregrine soliton** (Wikipedia, citing Peregrine 1983, J. Austral. Math. Soc. B 25, 16): normalized focusing NLS iψ_τ + ½ψ_ξξ + |ψ|²ψ = 0 with solution ψ = [1 − 4(1+2iτ)/(1+4ξ²+4τ²)] e^{iτ}. "At the point of maximum compression, the amplitude is three times the level of the continuous background." It "may appear from nowhere and disappear without a trace." Also: "the limiting case of the space-periodic Akhmediev breather" and "of the time-periodic Kuznetsov–Ma breather when the period tends to infinity." Optical (Kibler et al. 2010), water-tank (Chabchoub et al. 2011) and plasma (Bailung et al. 2011) observations are listed there.
- **Akhmediev breather and MI gain** (Chin, Ashour, Belić, [arXiv:1607.04504](https://arxiv.org/abs/1607.04504), Eq. 1–7, and [arXiv:1510.08586](https://arxiv.org/abs/1510.08586), Eq. 2–9): ψ = [1 + (2(1−2a)cosh λt + iλ sinh λt)/(√(2a) cos Ωx − cosh λt)] e^{it}, Ω = 2√(1−2a), λ = √(8a(1−2a)) = Ω√(1−(Ω/2)²); peak |ψ|_max = 1 + 2√(2a), which "smoothly matches the Peregrine's peak height of 3" at a = ½. On defocusing: "In the repulsive (defocusing) case of g = +1, all elementary excitations are stable. In the attractive (focusing) case of g = −1, all k-modes … are unstable if E_k + 2U < 0." The 1510.08586 title names the "Fermi-Pasta-Ulam recurrence" of the breather.
- **Modulational (Benjamin–Feir) instability** (Wikipedia): gain exists only for ω_m² < −2γP/β₂, "the requirement for anomalous dispersion (such that γβ₂ is negative)"; "Modulation instability is a possible mechanism for the generation of rogue waves."
- **NLS in more than 1D** (Wikipedia NLS): "In more than one dimension, the equation is not integrable, it allows for a collapse and wave turbulence." Malomed, [arXiv:1603.04097](https://arxiv.org/abs/1603.04097): 2D and 3D solitons "are vulnerable to the instability induced by the occurrence of the critical and supercritical collapse, respectively."
- **Vortex filaments ⇒ focusing NLS** (Salman, [arXiv:1307.7531](https://arxiv.org/abs/1307.7531), PRL 111, 165301): under the local induction approximation (LIA), dr/dt = (Γ/4π) ln(R/a₀) r′×r″ ≡ βκ**b**, and "it was shown [Hasimoto 1972] that Eq. (2) can be mapped onto a 1D nonlinear Schrödinger equation of a self-focusing type", β⁻¹ iφ_t = −φ_ss − ½|φ|²φ, φ = κ exp(i∫τ ds). The breathers' "key emergent attributes carry over to vortex dynamics governed by the Biot-Savart law and to quantized vortices described by the Gross-Pitaevskii equation," and "can lead to self-reconnections." The equation is invariant under a Galilean shift s → s − 2τ₀t.
- **Rogue waves in BECs.** Bludov, Konotop & Akhmediev, "Matter rogue waves," PRA 80, 033610 (2009), abstract (APS page): rogue waves in BECs "loaded into a parabolic trap or embedded in an optical lattice. In the latter case, rogue waves can be observed in condensates with positive scattering length." Romero-Ros et al., [arXiv:2304.05951](https://arxiv.org/abs/2304.05951) (PRL 132, 033402, 2024): Peregrine soliton in an ⁸⁷Rb BEC "where all inter-atomic interactions are repulsive"; a ~15% minority component in an immiscible two-component mixture gets "an effective self-focusing description"; with a single component "no PS is observed."
- **Attractive BEC collapse / Feshbach tuning** (Donley et al., [cond-mat/0105019](https://arxiv.org/abs/cond-mat/0105019), Nature 412, 295): "switching the interactions from repulsive to attractive by tuning an externally-applied magnetic field" near a Feshbach resonance gives "a wealth of detailed information on the violent collapse process"; stability needs N₀ < N_cr = k a_ho/|a|. Feshbach review: Chin, Grimm, Julienne & Tiesinga, [arXiv:0812.1496](https://arxiv.org/abs/0812.1496) (RMP 82, 1225).
- **Heavy-tailed statistics** (Solli, Ropers, Koonath & Jalali, Nature 450, 1054 (2007), abstract): rogue waves appear as "rare outcomes from an almost identically prepared initial population," modelled by the generalized NLS, arising "owing to power transfer seeded by a small noise perturbation."
- **Constant:** m_e c² = 0.510 998 950 69(16) MeV (NIST CODATA).
- **Repo inputs (CITED in repo, fetched 2026-12-01):** healing length ξ < 2.3×10⁻³² m (LHAASO, [superfluid-superconducting-spacetime.md](superfluid-superconducting-spacetime.md)); circulation quantum κ = h/m; GP knot-untying time ≈ 0.6 (r₀/ξ)² ξ/c_s (Kleckner–Kauffman–Irvine, [hopfion tests](hopfion-knot-locking-tests.md)).

Dropped as unverifiable this session: the Benjamin–Feir index as a rogue-probability predictor (only a reference title seen), and a Townes critical-norm number for 2D collapse.

## 2. Results

### (a) Defocusing is stable, focusing is not — DERIVED
Plane wave |ψ| = 1 plus 10⁻⁶ noise, evolved to t = 12:

| Model | Perturbation growth | Max \|ψ\| |
|---|---|---|
| Defocusing (repo GP) | ×1.67 (bounded) | 1.000 |
| Focusing | ×9.65×10³ | rising |

The fitted focusing growth rates match the cited gain λ(k) = k√(1−k²/4) to within 0.014 across the band (k = 0.4–1.8). The peak is λ = 0.9998 at k = √2, against 1 in theory.

### (b) Peregrine and Akhmediev checks — DERIVED
- Peregrine evolved numerically from t = −4 to 0 reaches a peak of **3.00000**, with a maximum deviation from the exact solution of 2.6×10⁻⁵.
- **Time symmetry:** exactly, ψ(x,−t) = conj ψ(x,t), so |ψ| rises and falls identically. Numerically ||ψ(+4)| − |ψ(−4)|| ≤ 5.5×10⁻⁴, which is just MI-amplified grid error.
- Akhmediev breather with a = 0.4: the numerical peak is 2.7889, matching 1 + 2√(2a) = 2.7889.
- **Onset vs trigger strength:** every 100× weaker seed delays the first peak by 4.61, 4.60, against ln(100)/λ_max = 4.61. Release onset is *gradual and logarithmic* in trigger strength.

### (c) Dan's knobs mapped onto NLS — DERIVED mapping
| Dan's knob | NLS counterpart | Status |
|---|---|---|
| Amplitude | background density n₀ (U = \|g\|n₀) | ✅ sets MI rate U/ħ and Peregrine width |
| Strength | seed size ε (or \|g\|) | ✅ onset ∝ ln(1/ε)/λ |
| Frequency | modulation wavenumber k | ✅ a real gate: only \|k\| < 2√(mU)/ħ grows |
| Angle of incidence | 2D wavevector | ❌ isotropic NLS gain depends on \|k\| only; needs anisotropic dispersion (new). On a vortex, torsion is a Galilean shift: it changes speed, not growth |
| Tension gate (carabiner) | threshold | ⚠️ partial. 1D MI has no amplitude threshold. 2D/3D collapse has a norm threshold but runs away rather than gating. On a vortex, reconnection when strands come within ~ξ is the closest match |
| Spread | noise bandwidth | ✅ noise outside the MI band does not grow |
| Gradual, finite release | MI growth + rational Peregrine rise | ✅ |
| Lock/unlock hysteresis | none in integrable 1D NLS | ❌ breathers recur (Fermi–Pasta–Ulam); needs dissipation or a topology change |

### (d) Time scales — DERIVED / FITTED
- Any focusing NLS gives a Peregrine/MI time ≈ ħ/U. Matching τ_c needs **U = 731–1881 eV (FITTED)**, with MI length 4.5–7.2×10⁻¹² m for m = m_e and cτ = 0.10–0.27 nm. That is dimensionally sensible but *empty*: one number in, one number out.
- **Vacuum focusing is EXCLUDED (DERIVED).** If the photon is the fluid's phonon, focusing means c_s² = gn/m < 0, so long-wavelength light is unstable. This holds for *any* U<0. At the τ_c-matched U, light would e-fold every 0.10–0.27 nm of travel.
- 2D numerics (DERIVED): a focusing Gaussian with norm 14.1 passes 8× its starting peak by t = 0.25 (this is resolution-limited collapse). At norm 1.57 it spreads, and the defocusing case always spreads. A vacuum-wide focusing region would collapse, not ring (CITED Malomed).
- **Vortex route (Hasimoto):** the max MI rate on a filament is βκ₀²/2 (DERIVED by rescaling Salman's Eq. 4). With Γ = h/m and κ₀ ≈ 1/r₀ (ASSUMED), t_MI = 2√2 (r₀/ξ)²/ln(r₀/ξ) · ξ/c_s. That is the same r₀² scaling as the repo's GP untying time (ratio 4.71/ln(r₀/ξ)). Hitting τ_c with ξ = 2.3×10⁻³² m and c_s = c needs **r₀ ≈ 4.7–7.6×10⁻²¹ m, chosen by hand (FITTED)**. It reproduces the earlier finding that τ_c is not fixed by the fluid.

## 3. The key physics questions

1. **Can scalar 1D NLS describe a hopfion?** No. A Hopf charge needs a map ℝ³ → S², so at least a two-component field in 3D (Faddeev–Skyrme, or two-component GP via the Babaev–Faddeev–Niemi map already in the repo). Scalar 1D NLS enters only through reductions. One is the Hasimoto map of the knot's core line, which holds under the LIA (CITED for helical lines; **UNVERIFIED** for a closed knot, where nonlocal Biot–Savart terms matter). The other is a quasi-1D minority component of a two-component mixture (Romero-Ros et al.). Notably, that experiment's *all-repulsive* two-component route to effective focusing is the same multi-component structure a hopfion needs. Whether it survives in 3D without collapse is **UNVERIFIED**.
2. **Symmetry vs hysteresis.** It conflicts (DERIVED). The Peregrine event is exactly time-symmetric, and integrable breathers return to the background. Asymmetric lock/unlock must come from somewhere else. The natural candidate is the breather-triggered *self-reconnection* that Salman reports. The repo already finds GP untie:retie jumps of 9.6:1 per reconnection. So the picture becomes "rogue wiggle (symmetric) → reconnection (one-way)."
3. **Would focusing destabilize the vacuum?** Yes, if it is vacuum-wide. It brings 2D critical and 3D supercritical collapse (CITED, reproduced in 2D), and imaginary sound speed for light (DERIVED). Focusing must be confined to the matter/knot sector, *or* come for free from vortex-line geometry (Hasimoto), which leaves the bulk repulsive and stable.
4. **Observables and the paper's bounds.**
   - A rogue-triggered release would make τ a *random* variable with heavy tails, the generic rogue-wave signature (CITED Solli et al.).
   - With an exponential spread (ASSUMED shape) and an 800 nm driver (ASSUMED), RABBITT sideband contrast drops by only 1.4×10⁻⁶ to 9.0×10⁻⁶ (DERIVED). Streaking sees the *mean* delay, the same as a fixed τ_c. Heavy tails would show only in single-event timing, which is not measured today.
   - Each event is a pure time shift (|H| = 1), so yields are unchanged. The paper's minimum-phase suppression/diversion bounds (48–125 zs) therefore do not apply, *unless* some knots fail to release, which is diversion (|H| < 1) and is bounded.
   - The mean must still sit in the 0.35–0.9 as window. The all-pass tests in the paper (including the 8.9 as–1.2 fs Ossiander exclusion) constrain it exactly as they constrain a fixed delay. **Consistent, but not independently testable with current data.**

## 4. Verdict

- **Scalar focusing NLS / attractive vacuum: EXCLUDED** (light instability; collapse).
- **Rogue-wave release on a knotted vortex (Hasimoto) + reconnection as the one-way step: VIABLE WITH A NEW ASSUMPTION.** The assumptions are that particles are vortex knots in a repulsive superfluid vacuum, that LIA-type breather dynamics persist on a closed knot, and that the knot size r₀ is a free parameter. It reproduces Dan's *qualitative* knobs: gradual onset, frequency gate, strength as log delay, and spread. It does not reproduce angle dependence (no counterpart) or hysteresis (that comes from reconnection, not from the rogue wave).
- **It does not predict τ_c.** The time scale is FITTED through r₀ (or U), exactly as in the earlier untying test.

## 5. Next tests

1. GP simulation of a trefoil vortex knot seeded with a Kelvin-wave modulation. Does a breather form on a *closed* knot, and does it trigger reconnection earlier than unseeded untying? (This tests the UNVERIFIED LIA step.)
2. Measure the asymmetry: the untie vs retie probability after a breather-triggered reconnection, against the repo's 9.6:1.
3. Two-component (Babaev-type) GP in 3D with an immiscible minority inside the knot core. Is there effective focusing without collapse?
4. Statistics: the distribution of reconnection times under noise. Is it heavy-tailed? What spread/mean ratio would an ensemble-averaged streaking trace tolerate?
5. Look for an independent fix of r₀ (or U). Without one, this track cannot predict τ_c.
