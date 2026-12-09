# PHY-143 prereg: can a power-law decoherence kernel D0 allow an UNSMEARED Newton drift with finite diffusion? (2026-12-08)

Status: PREREGISTRATION, written and committed before any computation. Results go in `powerlaw-d0-results-2026-12-08.md`.
Proposed by Claude review 3 (errata-claude-review-3-2026-12-08.md, Significant 1): the PHY-137 Eöt-Wash upper edge ℓ_max ≈ 35–50 µm exists only because a Gaussian kernel was ASSUMED to force the Newton drift to be smeared.

## Sources fetched this session (2026-12-08, 21:54 CST; PDFs + pdftotext in /workspace/uft-work/runs/phy143/)
- OS26 = Oppenheim & Sajjad, arXiv 2605.05375 ("Stochastic degrees of freedom in postquantum classical gravity").
- OSSW = Oppenheim, Sparaciari, Šoda, Weller-Davies, arXiv 2203.01982.

Equations used (quoted from the fetched text):
- OS26 Eq 5 + text below it (CITED): back-reaction coupling "D1 = 8πG_N"; "we will stick to a local diffusion matrix of the form D2(x,x′) := D2 δ⁴(x−x′) for reasons of general covariance"; saturating choice D2 = D1 D0⁻¹ D1; trade-off "D0 ≥ 64π²G_N² D2⁻¹". OS26 §"Positivity/General covariance" condition 2(a): "the noise kernel is ultra-local".
- OS26 p.13 (CITED): the Φ variance "⟨Φ(t)Φ(t)⟩ ∼ δ(0) and therefore would need smearing with a smooth function".
- OSSW Eq 23 (CITED): D1^br D0⁻¹ D1^br† ⪯ 2 D2; Eq 30: the same as a matrix-kernel inequality for fields (requires "the Hamiltonian remains unchanged to arbitrarily small distances").
- OSSW Eq 38 (CITED): Newtonian limit requires ⟨D1,πΦ⟩ = −⟨m̂(x)⟩, i.e. a LOCAL back-reaction (unsmeared Newton drift); App D: D1^br = ½ δ δ(x,y), giving saturating D2 = ⅛ D0⁻¹ (Eq D10–D11).
- OSSW Eq 42 (CITED): σ_F² = (2G²/T)∫d³x d³y d³x′ d³y′ m(x)m(y) (x−x′)·(y−y′)/(|x−x′|³|y−y′|³) ⟨D2(x′,y′)⟩.
- OSSW Eq E16 (CITED): λ = ∫d³x d³y D0(x,y)(m_L−m_R)(x)(m_L−m_R)(y).

Disclosure: while fetching, I read OSSW App D2 and App F (Eq D7–D11, F15–F18), which already treat one power-law pair (Diósi–Penrose D0 ∝ 1/|x−y| with local back-reaction). The rule below is written with that known. The calculation has not been run.

## Question (one)
With a LOCAL (unsmeared, point-like 1/r) Newton drift, so that D1 is ∝ δ(x−y) and the Newton force kernel is exactly 1/k² with no form factor, does there exist a translation-invariant PSD decoherence kernel D0 such that the kernel trade-off (OSSW Eq 30 / OS26 D0 ≥ 64π²G²D2⁻¹) holds AND both observables are finite: the diffusion-induced force noise σ_F² (OSSW Eq 42) and the decoherence rate λ (OSSW Eq E16)?

## Kernel family (one exponent n)
In k-space, D̃0(k) = A·k^(−2n), so D0(x,y) ∝ |x−y|^(2n−3) in real space for 0 < n < 3/2 (n = 1 is Diósi–Penrose; n = 0 is the ultra-local δ kernel of OS26). The saturating diffusion is D̃2(k) = 1/(8 D̃0(k)) ∝ k^(2n). The Gaussian D̃0 = A e^(−k²ℓ²) is the PHY-136/137 reference case.

## Observable integrals that must be finite (Fourier form of OSSW Eq 42 and E16)
- σ_F² = (2G²/T)(4π)² ∫d³k/(2π)³ |m̃_B(k)|² D̃2(k)/k²  (test/torsion mass B).
- λ = ∫d³k/(2π)³ D̃0(k) |Δm̃_A(k)|²  (superposed mass A, Δm = m_L − m_R).
I also derive one kernel-independent bound (Cauchy–Schwarz on the per-mode trade-off) on λ·σ_F², valid for EVERY D0, not only the family.

## UV/IR cutoff rule (stated in advance)
Finiteness may depend on the mass-density form factor m̃(k) at large k.
- Branch M (matter regulator, PRIMARY, as in OSSW F15–F18 which use a nucleon radius r_N ∼ 1e-15 m): m̂ is a sum of constituents of finite radius r_N (homogeneous spheres, ASSUMED). A cutoff counts as acceptable only if it is a property of the matter (scale ≤ 1 nm, ≪ Eöt-Wash range). It may NOT be a smearing of D1 at a scale ≥ 1 µm.
- Branch P (point constituents, m̂ = Σ m δ(x−x_i)): no form factor at all.
The verdict is given under both branches. The headline is Branch M.

## PASS / FAIL rule
- PASS: in the primary branch there is at least one n with the trade-off satisfied by an unsmeared 1/k² drift and both σ_F² and λ finite, AND for that kernel the source's own experimental squeeze (OSSW F16–F18 inputs: σ_a ∼ 1e-7 m s⁻², T ∼ 1e2 s, N ∼ 1e26, r_N ∼ 1e-15 m, M_λ ∼ 1e-24 kg, R_λ ∼ 1e-9 m, λ ≲ 10 s⁻¹) leaves an allowed amplitude. Then the Eöt-Wash upper edge is Gaussian-specific (or specific to kernels with D̃0 decaying faster than a power law), not general.
- FAIL: for every n (or, better, by the kernel-independent bound for every D0) finiteness forces D1 to be smeared, so the upper edge is general and the window stays ≈ 10 nm to 35–50 µm.
- A recomputed number that differs from the source's quoted value by more than 2 orders of magnitude is reported, and the source value is not used.
No tuning: n is scanned only over the coarse set {−0.5, 0, 0.5, 1, 1.5, 2}, plus the Gaussian.
