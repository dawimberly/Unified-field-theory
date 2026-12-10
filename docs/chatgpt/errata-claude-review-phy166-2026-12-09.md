# Errata from Claude's review of PHY-166 (PHY-167, 2026-12-09, PRELIMINARY)

Reviews: [oppenheim-length-scale-prereg/prereg-2026-12-09.md](oppenheim-length-scale-prereg/prereg-2026-12-09.md) (dfe7602), [oppenheim-length-scale-prereg/results-2026-12-09.md](oppenheim-length-scale-prereg/results-2026-12-09.md) (fcdbd17). Records Claude's review faithfully. Figures marked "(Claude)" are Claude's. No new physics; only the numerology arithmetic was rechecked.

## Overall verdict (Claude)
**PHY-166's preregistered FAIL is SOUND.** The cited theory supplies no matter-smearing length ℓ, and the trade-off supplies no equation that selects one. Dimensional transmutation remains a possible way for a completed theory to generate a scale. The cited papers do not derive that scale or identify it with the repo's Gaussian regulator.

## Per-claim verdicts (Claude)
| Item | Verdict (Claude) | Finding (Claude) |
|---|---|---|
| (a) Condition 2(a) and absence of a length | **SOUND for the bare matter-smearing scale. UNSOUND as a claim that OS26 contains no scale or only one coupling.** | After Eq. (5), OS26 explicitly chooses D2(x,x′) = D2 δ⁴(x−x′). Condition 2(a) is ultralocality. Eq. (7) has two dimensionless parameters, α and β, and Eq. (5) permits a cosmological constant. In 2302.07283, saturation removes the independence of D0 and D2, but the DeWitt parameter β still appears. OS26's Eq. (99) reduces to a Newtonian 1/k² source response in the static limit, with α and β cancelling. |
| (b) Running and dimensional transmutation | **SOUND that the cited work leaves the scale undetermined** | 2402.17844 explicitly anticipates dimensional transmutation. Its proposed running is based on an analogy to quadratic gravity, and it leaves matter renormalisation and preservation of the trade-off under RG flow open. Even a known beta function generally leaves an integration constant fixed by matching. A completed theory could fix it with an independent physical condition. The cited Newtonian matching and experimental inequalities do not. OS26's ℓ ≳ 100 m is a conditional cutoff from integrated stochastic GW energy under scale-independent assumptions. |
| (c) Dimensional analysis and the inverse square root | **SOUND on dimensions. UNSOUND on the reported numerical compatibility.** | Claude recomputed ℓ_P = 1.6163×10⁻³⁵ m. The 6 nm, 35 µm and 50 µm values are 3.71×10²⁶, 2.17×10³⁰ and 3.09×10³⁰ ℓ_P. Dimensions permit ℓ = ℓ_P F(dimensionless couplings) and leave F arbitrary. Under the assumed F = D_γ^(−1/2), 6 nm requires D_γ = 7.26×10⁻⁵⁴, **above** the quoted 10⁻⁵⁴ ceiling. Identifying the older D_G interval with D_γ for illustration, it maps to 16.2 nm–511 µm. The script's arithmetic is correct; the results text misreads it. |
| (d) Gaussianity, Lorentz invariance and causality | **SOUND for the formal local background covariance and the absence of Gaussian smearing. UNSOUND for the blanket claims about nonlocality and light-cone support.** | OS26 explicitly uses Gaussian white noise in its Langevin construction. Gaussianity of the noise law and the shape of its spatial covariance are different properties. Appendix C itself distinguishes a preferred-frame option from a Lorentz-invariant timelike-momentum restriction. In 2402.17844, the statement after Eq. (21) is □G = 0 outside the light cone. The displayed G is nonzero at spacelike separation. OS26's retarded prescription applies to the response. The two-point covariance is built from retarded and advanced factors and can correlate spacelike points. |

## Errors ranked by impact (Claude)
1. **Fatal to the secondary causality claim.** Dropping the □ turns a wave-equation statement into a support statement. This changes the conclusion about the covariance. It leaves the preregistered FAIL intact. **"Light-cone confined" is retracted.**
2. **Significant. The bounds apply to different quantities and sectors.** 2402.17844 quotes the rough 10⁻⁶³ ≲ D_G ≲ 10⁻⁵⁴ interval. OS26 v2 gives the tensor channel the LVK upper bound 3.3×10⁻⁶⁷. Its final summary assigns the approximate 10⁻⁷¹ matter-wave floor to the scalar channel. Earlier prose in OS26 suggests a shared window, but its final summary and cited source distinguish the two. Transferring the floor takes an additional scalar–tensor relation.
3. **Significant. PHY-166 mixes trade-off normalisations.** OS26 writes D0 ⪰ D1 D2⁻¹ D1 in the stated convention and chooses equality. The line with 2D2 ⪰ D1 D0⁻¹ D1 is inequivalent with the same definitions. The inequality bounds the coefficients. Saturation relates them and leaves a free amplitude.
4. **Significant for the quoted window, minor for the verdict.** The repo's frame-fixed window combines a model-dependent XENONnT lower edge with a 35–50 µm Eöt-Wash proxy. The force refit failed its benchmark, so that upper edge is still provisional. The inverse-square-root arithmetic error independently removes the claimed compatibility of the 6 nm endpoint with the older coupling interval.

## Single next check (Claude)
Match the renormalised response and noise seen by a conserved matter source to the measured Newtonian G. Ask whether that matching fixes an RG-invariant crossover in the matter kernel or leaves an independent renormalisation condition. This directly tests the one remaining route from the cited theory to a predicted length.

## Our arithmetic recheck (re-read from /workspace/uft-work/runs/phy166/results.json, no new physics)
| Quantity | Script value | Claude | Match |
|---|---|---|---|
| ℓ_P | 1.616255e-35 m | 1.6163e-35 m | yes |
| 6 nm / ℓ_P | 3.712e26 | 3.71e26 | yes |
| 35 µm / ℓ_P | 2.165e30 | 2.17e30 | yes |
| 50 µm / ℓ_P | 3.094e30 | 3.09e30 | yes |
| D_γ for ℓ = 6 nm under ℓ = ℓ_P D_γ^(−1/2) | **7.256e-54** | 7.26e-54 | yes; it is **7.26× above** the quoted 1e-54 ceiling |
| ℓ = ℓ_P D^(−1/2) at D = 1e-54 | 1.616e-8 m = 16.2 nm | 16.2 nm | yes |
| ℓ = ℓ_P D^(−1/2) at D = 1e-63 | 5.111e-4 m = 511 µm | 511 µm | yes |

**Confirmed:** the script is right and the PHY-166 results text was wrong. The claimed "both lie inside [1e-63, 1e-54]" is retracted. Under the assumed inverse-square-root relation, the older D_G interval maps to ℓ ∈ [16.2 nm, 511 µm], which covers the repo window but is wide, and it is not derived by any paper.

## Effect on PHY-166
- **FAIL stands** (free, only bounded).
- Retracted from the results note and INDEX:
  - "light-cone confined";
  - "only one coupling";
  - "1e-71 to 1e-67" as an OS26 tensor window;
  - the numerology compatibility claim.
- A dated correction section is appended to the PHY-166 results note, and its verdict is not rewritten.
