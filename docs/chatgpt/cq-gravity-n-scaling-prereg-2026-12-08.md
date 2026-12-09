# PHY-135 pre-registration: does CQ gravity's own master equation give an extra N^p for a rigid body of N point masses? (2026-12-08, PRELIMINARY)

Committed before any derivation script or lattice computation is run.

## Question
PHY-134 found the ℓ verdict turns on an extra factor N^p (p ≥ ≈0.30 closes all ℓ > ℓ* = 10.6 nm; p = 0 leaves (10.6 nm, 1 mm] open). Does Oppenheim's postquantum-classical (CQ) gravity, in its published master equation, give p > 0 for a rigid body of N point masses? If so, what is p and in which ℓ range relative to interparticle spacing a and body size R?

## Sources fetched this session (raw text in /workspace/uft-work/runs/phy135/)
| Tag | Source | What it fixes (CITED) |
|---|---|---|
| OSSW23 | Oppenheim, Sparaciari, Šoda, Weller-Davies, arXiv:2203.01982 | H_I = ∫Φ m(x) (Eq 35); decoherence λ = ½∫dxdy D0(x,y)⟨L†(y)L(x)⟩ with L = m̂(x) (Eq 43, App. E); m̂(x) = m ψ†ψ (point particles in a Fock space); composite test masses treated as N atoms of radius r_N (App. F, Eq 44–47) |
| OS26 | Oppenheim and Sajjad, arXiv:2605.05375 | dust T00 = m(x); decoherence term ((α−β)/8)(Δm)² local in x (Eq 92–94); C = D0/8 in units of (4πG)², Eq 100–102 (D·C ≥ 25/18 scalar); notes δ(0) needs smearing |
| GMORS24 | Grudka, Morris, Oppenheim, Russo, Sajjad, arXiv:2402.17844, p. 11 | the N^{2/3}: "decoherence rate goes as D0 N^{2/3} M²/V … V ∼ 10^−15·10^−7·10^−7 m³ … nucleons part of a rigid spherical structure … V = N^{1/3}d × N^{1/3}d × r. In [OSSW23] D0 N^{1/3} M²/V was used … if spherically packed N^{2/3} seems more reasonable" |
| OP25 | Oppenheim and Panella, arXiv:2511.10738, footnote 1 | τ = D2 c³ V/(2G² N^{2/3} M²), V = d³ (drops GMORS24's d²r as "unrealistic"), N^{2/3} kept, citing GMORS24/OSSW23 |
| LORW23 | Layton, Oppenheim, Russo, Weller-Davies, arXiv:2307.02557 | matter = non-relativistic field with mass density operator m̂(x); "point-particle limit by writing the mass density operator as a sum of delta functions" |

## Model fixed now
- Coupling operator: m̂(x) (CITED, all five sources). For a rigid body: m(x) = Σ_i m_i δ(x − x_i), N constituents (nuclei; electrons neglected, ASSUMED), rigid relative positions.
- Kernel: OS26's local (Δm)² term regulated by the PHY-130 Gaussian smearing, kernel K_ℓ with Fourier transform e^{−k²ℓ²} (equivalently m smeared by δ_ℓ with FT e^{−k²ℓ²/2}). ℓ is the only free regulator (ASSUMED, as in PHY-130/134).
- Decoherence of a centre-of-mass superposition Δx: Γ = κ[I(0) − I(Δx)], I(s) = Σ_ij m_i m_j K_ℓ(x_i − x_j + s) (DERIVED from OSSW23 Eq 43 with L = m̂, rigid body, two-point function ⟨m m⟩ in each branch).
- Diffusion side (tradeoff): the same structure factor S(k) = |Σ_i m_i e^{ik·x_i}|² replaces M²|F(kR)|² in ⟨1/r⟩_ℓ (D2 force noise) and in J₂ (D0 localisation heating), as in PHY-134.
- Smooth reference: uniform sphere, same M and R (PHY-130/134 functional).

## Definition of p
Excess X = (point-mass result)/(smooth-density result). p = d ln X / d ln N with constituent spacing a and constituent mass fixed (real materials; R grows as N^{1/3}). Reported also at fixed M and R (a shrinks) as a sensitivity. Regimes: ℓ ≪ a; a ≪ ℓ ≪ R; ℓ ≫ R. Δx ≫ R and Δx ≪ ℓ (heating) both reported.

## Decision rule (Dan's, fixed now)
- CLOSED: X ≥ N^{0.30} (i.e. p ≥ 0.30) for every body in PHY-134 throughout 10.6 nm < ℓ < 1 mm → classical gravity ruled out at all ℓ.
- OPEN: p < 0.30 anywhere in that range → report the open sub-window, computed by applying the derived X (not N^p by hand) to the PHY-134 floors and ceilings.
- UNDETERMINED BY THEORY: if the published equations do not fix X, name the modelling choice that decides it.
- The diffusion side is checked the same way (an excess that raises ceilings can only reopen, not close).
- If X has a term that is not a pure power of N (e.g. a disorder or incoherent term), it is applied directly to the PHY-134 floors with its own body parameters; any material parameter it needs is ASSUMED at its physical upper bound (complete mass disorder, η = 1) as the most closing case, plus a realistic value as a sensitivity. No tuning.

## Numerical check (fixed now)
Simple-cubic lattice of equal point masses inside a sphere, R/a = 4…12 (N up to ~7e3), direct pair sums of K_ℓ, of erf(r/2ℓ)/r (⟨1/r⟩), and of −∇²K_ℓ/3 (J₂), for ℓ/a = 0.1, 0.3, 1, 3 and ℓ ≫ R; compared to the smooth-sphere integrals. Pass criterion for the check: analytic regime formulas reproduced within 10 %. One run with random displacements (disorder) to measure the incoherent term.

## Disclosure
While reading the sources I sketched by hand (nothing run) that for ℓ ≫ a the lattice sum should reduce to the smooth density (Poisson summation), so X → 1 there; and that GMORS24's N^{2/3} is a volume heuristic about wavepacket size, not a lattice sum. This rule was written knowing that expectation; the computation decides.

Labels: DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED. All results PRELIMINARY.
