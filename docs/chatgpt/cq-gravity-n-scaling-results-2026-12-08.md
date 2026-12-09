> **SEE ERRATA:** [errata-claude-review-3-2026-12-08.md](errata-claude-review-3-2026-12-08.md) (Claude review 3, 2026-12-08). PHY-135: SOUND WITH CORRECTIONS (clarify the smearing convention).

**OPEN (PRELIMINARY): CQ gravity's own master equation gives p = 0 for a rigid body of N point masses throughout 10.6 nm < ℓ < 1 mm, on both the decoherence and diffusion sides. The allowed window stays (10.6 nm, 1 mm]. The earlier N^{2/3} came from a different setup: a heuristic wavepacket-volume count in Grudka et al. 2024, not a lattice sum.**

# PHY-135 results: extra N^p for rigid bodies in CQ gravity (2026-12-08, PRELIMINARY)

Prereg: `cq-gravity-n-scaling-prereg-2026-12-08.md` (commit a0c829e, pushed before any computation). Code: `physics/cq_n_scaling.py` (lattice check), `physics/cq_n_scaling_apply.py` (applies X to the PHY-134 floors). Raw: `/workspace/uft-work/runs/phy135/` (source PDFs and text, lattice.json/log, apply.json/log).

## What the published equations fix (CITED, fetched this session)
- Coupling operator: the mass density m̂(x). Sources: OSSW23 Eq 35, H_I = ∫Φ m; OS26 Eq 92, dust T00 = m(x); LORW23, which takes the point-particle limit as a sum of δ's.
- Decoherence: λ = ½∫dxdy D0(x,y)⟨L†(y)L(x)⟩ with L = m̂ (OSSW23 Eq 43, App. E; m̂ = mψ†ψ). OS26's scalar-channel term is local, ((α−β)/8)(Δm)² (Eq 94), and OS26 notes that coincident-point δ(0) quantities need smearing. So the theory fixes the *structure*: a two-point function of the mass density, Σ_ij m_i m_j K(x_i − x_j). It leaves only the regulator ℓ free, which is the variable PHY-134 scans.
- Consequence (DERIVED): for a rigid body the decoherence rate is Γ = κ[I(0) − I(Δx)], with I(s) = Σ_ij m_i m_j K_ℓ(x_i − x_j + s). Diffusion and localisation heating use the structure factor S(k) = |Σ m_i e^{ik·x_i}|² in place of M²|F(kR)|².

## Derived excess X = point-mass / smooth-density (DERIVED; p = d ln X/d ln N at fixed spacing a)
Write S(k) = M²|F(kR)|² + (Bragg peaks at reciprocal vectors |G| ≥ 2π/a) + η N m², where η is the incoherent (disorder) fraction. η = 1 for an ideal gas or for ℓ ≪ a; η = 0 for a perfect lattice.

| Quantity | ℓ ≪ a | a ≪ ℓ ≪ R | ℓ ≫ R |
|---|---|---|---|
| Decoherence, Δx ≫ R, ℓ | X = a³/(8π^{3/2}ℓ³) → **p = 0** (p = −1 at fixed M, R) | X = 1 + η a³/(8π^{3/2}ℓ³) + O(e^{−(2πℓ/a)²}) → **p = 0** | X = 1 + η/N → **p = 0** |
| D2 force noise ⟨1/r⟩ | X = 1 + 5R/(6√π N ℓ) → **p = 0** | X = 1 + η·5R/(6√π N ℓ) → **p = 0** | X = 1 + η/N → **p = 0** |
| D0 localisation heating J₂ | X = R⁴/(6Nℓ⁴) = a³R/(8πℓ⁴) ∝ N^{1/3} → **p = +1/3** | X = 1 + η a³R/(8πℓ⁴) → p = 0 unless R > 8πℓ⁴/(η a³) | X = 1 + η/N → **p = 0** |

- The only p > 0 is in the D0-heating channel and only where the body is granular on scale ℓ (ℓ ≪ a, or a disordered body with R > 8πℓ⁴/(ηa³)). With a ≈ 0.25–0.31 nm (DERIVED from M, R and the ASSUMED mean atomic masses), the size threshold is R > 2 cm/η at ℓ = 10.6 nm, rising as ℓ⁴ (about 200 m/η at 100 nm).
- ℓ* = 10.6 nm is 34–42 times a for every body, so the whole tested range is in the a ≪ ℓ regime.

## Numerical check (lattice of point masses; pass criterion: within 10 %)
I compared simple-cubic lattices and Poisson (η = 1) gases of N = 257–7238 equal point masses with the smooth sphere. All comparisons used direct pair sums of K_ℓ, of erf(r/2ℓ)/r, and of −∇²K_ℓ/3.
- ℓ = 0.1a: X_dec = 22.8–23.5 (formula exact for the lattice; Poisson within 4.4 %); X_J2 = 1571–4775 (within 0.3 %). Fitted p: J₂ +0.333, decoherence −0.01, ⟨1/r⟩ −0.01.
- ℓ = a and 3a: lattice X = 1.000–1.012, all p within ±0.001. Poisson X_J2 = 1.20–1.53 (formula within 4 %); fitted p for J₂ = +0.075 (crossover), decoherence +0.001.
- ℓ = 5R: X = 1.000, p = 0.000.
- ℓ = 0.3a, lattice: this is a crossover point where Bragg terms are not yet suppressed (X_J2 = 13–34, fitted p ≈ +0.30). No regime formula applies, so it is reported but not used.
- The check passed. One coding slip in the printed ⟨1/r⟩ prediction for ℓ ≪ a was fixed before the final run; the fixed predictions match within 3 %.

## Applied to PHY-134 (derived X, not N^p by hand)
| η (ASSUMED) | allowed ℓ > ℓ* | tightest point | largest X used |
|---|---|---|---|
| 0 (perfect lattice) | 20/20, (10.6 nm, 1 mm] | 17.8 nm, Pedalino vs LVK, margin 0.66 decades | 1 |
| 0.03 (realistic upper value for an amorphous or alloy body, ASSUMED) | 20/20 | same, 0.66 | X_J2(LPF) = 1.01 at 17.8 nm |
| 1 (complete disorder, most closing) | 20/20 | same, 0.66 | X_J2(LPF) = 1.18 at 17.8 nm; X_dec(Pedalino) = 1.0001 |

The binding decoherence floor (Pedalino, N = 7.5e3, R = 4 nm < ℓ) has X − 1 ≤ η/N ≈ 1e-4. Margins at larger ℓ are unchanged: 3.6 decades at 178 nm, 5.6 at 17.8 µm and 6.6 at 178 µm (LPF D0-heating floor vs LVK).

## Verdict
**OPEN.** Under the prereg definition (fixed spacing a), p = 0 everywhere in 10.6 nm < ℓ < 1 mm for decoherence and for D2 diffusion. The D0-heating channel reaches p = +1/3 only for ℓ ≪ a, which is outside the range, or for disordered bodies larger than about 2 cm/η at ℓ = 10.6 nm; even there X ≤ 1.18 for LPF. The open sub-window is the whole range (10.6 nm, 1 mm]. It is not "undetermined by theory": once ℓ is fixed, the published coupling (m̂(x)) and local kernel fix X. The remaining freedom is ℓ itself, which PHY-130/134 already scan.

## Where N^{2/3} came from (CITED)
- Grudka, Morris, Oppenheim, Russo, Sajjad, arXiv:2402.17844, p. 11 (Sec. on bounds) say: "the decoherence rate goes as D0 N^{2/3} M²/V when we take V ∼ 10^−15·10^−7·10^−7 m³ … the nucleons … part of a rigid spherical structure … localised within a volume V = N^{1/3}d × N^{1/3}d × r. In [OSSW23], D0 N^{1/3} M²/V was used, which is reasonable for long molecules, but if the molecule is spherically packed, then N^{2/3} seems more reasonable."
- Oppenheim and Panella (arXiv:2511.10738, footnote 1) kept N^{2/3} but switched to V = d³, calling the d²r choice "unrealistic".
- It is a volume-counting heuristic. The volume is the wavepacket region over which ⟨m⟩ is spread, with nucleon-size (10^−15 m) localisation along one axis. It is not the master equation evaluated on a rigid body.
- Evaluated properly in that nucleon-scale regime (ℓ ≈ 1 fm ≪ a), the excess is (a/ℓ)³/(8π^{3/2}) with no N power (p = 0 at fixed a, p = −1 at fixed M, V). So N^{2/3} is not reproduced in any regime. It came from a different setup, plus a heuristic. (PHY-130 v2 also found the arithmetic slip 1e-37 vs 1e-29 m³ in the same paragraph.)
- Using N^{2/3} in PHY-130/134 sensitivities was therefore not justified by the theory. The PHY-134 "G_N23 → PASS" sensitivity should be read as unsupported.

## Caveats
- Electrons are neglected and nuclei are treated as point masses. Nucleon structure (fm) and nuclear zero-point motion (≈ 5–10 pm) are both ≪ ℓ, so they are irrelevant here.
- Thermal density fluctuations and alloy or isotope mass disorder are covered by η ≤ 1. Crystalline Bragg terms are suppressed by e^{−(2πℓ/a)²}, which is effectively 0 at ℓ ≥ 10 nm.
- This assumes the regulator smears the kernel (the PHY-130/134 convention). If instead a theory smeared each constituent by its own wavefunction, the regime would again be ℓ ≈ wavepacket size; for ℓ > a nothing changes.
- The lattice check is small (N ≤ 7e3) and coarse. No independent review yet. PRELIMINARY.
