# Can Dan's knots carry spin ½? (PHY-73, 2026-12-04)

Script: [physics/hopfion_spin_half.py](physics/hopfion_spin_half.py) · raw output: [physics/hopfion_spin_half_results.txt](physics/hopfion_spin_half_results.txt) (numpy only, deterministic, runtime about 1 min).
Labels: **DERIVED**, **ASSUMED**, **CITED** (fetched 2026-12-04 from INSPIRE-HEP records and arXiv PDFs, listed at the end), **FITTED**, **UNVERIFIED**.
Nothing was tuned. The script has no free parameters that change any reported number. Geometry (tube radius, torus radius, grid) only affects discretization error, and that error shrinks with resolution.

## Plain summary

The unification checklist needs three kinds of spin from one medium. Spin 1 (the photon) came out of the string-net. Spin 2 failed in the rank-2 test. Spin ½ is what matter is made of, and it was the open item. The surprising textbook fact is that a medium built only from spinless (bosonic) fields *can* produce spin-½ fermions, through topology. We checked the three known routes against what is actually in the repo:

1. **The plain superfluid (single-component GP fluid) cannot do it.** Its vortex rings and knots can only be bosons. This is a topology statement, so no parameter choice changes it. **Honest negative.**
2. **Hopf-soliton knots (the S² "Faddeev–Skyrme" field used in the repo's knot runs) can be spin ½, but only if their Hopf charge Q is odd, and only if you choose that.** Each odd-Q sector allows two consistent quantum theories, boson or fermion. That makes spin ½ **allowed, not predicted**: a free yes/no switch. Even-Q knots are always bosons.
3. **A charge bound to a monopole is forced to have spin ½.** Both objects already exist in the string-net from stage 2. The field around such a pair stores exactly ½ unit of angular momentum. That number is fixed by the same compactness that quantizes charge, and we reproduced it to 6 digits. This is the one route with **no free choice**. The catch is that the spin-½ object carries magnetic charge, and electrons don't. Getting a spin-½ fermion with *pure electric* charge needs the medium to sit in a "θ = π" phase. That is a second, discrete property of the medium, which time-reversal symmetry allows but does not pick. Today's string-net runs are at θ = 0. Also, the knots themselves are electrically neutral (stage 2), so this route gives spin ½ to dyons, not to knots.

The numerical part made the knot mechanism concrete. A 2π rotation of a twisted skyrmion, or an exchange of two of them, is a closed history in spacetime with a Hopf invariant H. We computed it directly. A 2π rotation gives **H = 1.0000**, and one exchange of two identical skyrmions also gives **H = 1.0000**. The exchange sign therefore always matches the rotation sign, which is the spin–statistics connection, here derived rather than assumed. A degree-n object rotated by 2π gives **H = n²**: 4.0000 for n = 2 and 8.998 for n = 3, converging to 9. So with the fermionic choice, odd objects are fermions and even objects are bosons.

## 1. What order parameter does the repo actually use?

- **DERIVED (repo inspection)**: The "fluid" in every superfluid run (emergent_em_test.py, polar_jet_test.py, the rogue-wave and PHY-71 phase-switch runs) is a **single complex scalar ψ**, the defocusing GP equation. Its order-parameter space is the circle **S¹ = U(1)**.
- **DERIVED (repo inspection)**: Every hopfion run (hopfion_nucleation_3d.py, hopfion_knot_tests.py, the A_{1,1} validation) uses a **unit 3-vector field n ∈ S²** (Faddeev–Skyrme, CITED Sutcliffe 0705.1468 in that note). This is equivalent to a normalized two-component (CP¹) field.
- **DERIVED**: These are two *different* models. No script in the repo derives the S² field from the GP fluid. A single-component GP fluid has vortex lines and rings but **no true Hopf solitons**, because a Hopf invariant needs an S² target. Calling the knots "knots in the fluid" therefore rests on an **ASSUMED** extra ingredient: a two-component or spinor condensate whose pseudo-spin n = z†σz lives on S². The two-component Bogoliubov check in emergent-gravity-three-routes.md shows such a medium is easy to write down, but nothing so far *requires* it.

## 2. Homotopy: forced, allowed or forbidden?

Finkelstein–Rubinstein (CITED, J. Math. Phys. 9, 1762 (1968), abstract): even with canonical *commutation* relations, "a rotating kink can have half-odd angular momentum, if double-valued state functionals are admitted", and "the observed relation between spin and (exchange) statistics follows from continuity alone". The condition is that the configuration space of a fixed-charge sector has a non-contractible loop, i.e. a Z₂ in π₁, and that the 2π-rotation loop is that non-contractible one.

| medium / target | π₁ of configuration space | spin ½ possible? | status |
|---|---|---|---|
| single-component GP fluid, S¹ | π₄(S¹) = 0 (S¹ has contractible universal cover ℝ, so π_k(S¹) = 0 for k ≥ 2) | **No.** Every vortex ring or knot is a boson | **DERIVED (forbidden)** |
| Faddeev–Skyrme hopfions, S² (3+1D) | **Z₂ for every Hopf-charge component** (Krusch–Speight: π₁((S²)^{S³}_*) = π₄(SU(2)) = Z₂ for all components, and π₄(S²) = Z₂ for the vacuum sector) | **Allowed iff Q is odd.** The 2π loop is non-contractible iff Q is odd (Krusch–Speight, via Giulini) | **CITED** |
| 2+1D O(3) model + Hopf term θ | richer, admits any phase e^{iθ} | any spin θn²/2π, so fermions only at θ = π | **CITED** (Wilczek–Zee abstract), numbers **DERIVED** in §3 |
| Skyrmions, SU(2) (3+1D) | Z₂ (π₄(SU(2)) = Z₂, CITED Krusch–Speight) | allowed. Witten's WZ term with odd N_c *selects* fermions | Witten NPB 223, 433 fetched (title/abstract only). The odd-N_c selection statement is **UNVERIFIED** from fetched text |

Krusch–Speight (CITED, hep-th/0503067 §4): "Hopf solitons can be quantized as fermions if their Hopf charge is odd." The fermionic theory is obtained by choosing wavefunctions odd under the deck transformation ("In order to allow for fermionic solitons, we must consistently choose the latter possibility"). The even choice is equally consistent.

**Verdict for knots (DERIVED from the CITED structure):** for S² hopfions, spin ½ is **allowed, not forced**, and only for odd Q. The boson-vs-fermion choice is a **free discrete parameter (one bit)**. By the no-tuning rule, choosing "fermion" is a **FITTED** choice of the quantization, not a prediction. The repo's Q = 1 hopfion would be a fermion in the Π-odd theory and a boson in the Π-even theory. For the plain GP fluid, spin ½ is **forbidden**.

**UNVERIFIED by us:** we did not numerically reproduce the 3+1D Z₂ (no local integral formula exists for that invariant). We rely on the cited proof.

## 3. Numerical check: the Hopf invariant of rotation and exchange histories (DERIVED)

**Method.** A 2+1D history of a baby skyrmion field n(x, y, t) that closes in time (the configuration at t = 2π equals the one at t = 0) is a map from a solid torus to S², with n = vacuum at the tube edge. We embed the (x, y, t) slab in 3D with time as the toroidal angle. That gives an ordinary 3D field whose Hopf charge H is the linking invariant of the history. We computed H with the repo's own spectral Whitehead integral `hopf_charge` (hopfion_nucleation_3d.py), which was already validated on A_{1,1} → 1.000. With a Hopf term θ·H in the action, a history picks up the phase e^{iθH} (CITED Wilczek–Zee: "the linking-number interpretation of the Hopf invariant"; normalization S_Hopf = θH is **ASSUMED**, the standard one). Skyrmions use the compact linear profile f = π(1 − r/L) (CITED-style, Sutcliffe 0705.1468). Same-time disks never overlap; the script checks this.

| history | H, N = 96 | H, N = 128 | H, N = 160 | integer rule |
|---|---|---|---|---|
| control: untwisted n = 1 ring | +0.0000 | +0.0000 | +0.0000 | 0 |
| n = 1 rotated by 2π | **+1.0000** | +1.0000 | +1.0000 | 1 |
| n = 1 rotated by 4π | +2.0000 | +2.0000 | +2.0000 | 2 |
| n = 1 rotated by −2π | −1.0000 | −1.0000 | −1.0000 | −1 |
| n = 2 rotated by 2π | +3.9995 | +3.9998 | +3.9999 | 4 |
| n = 3 rotated by 2π | +8.9881 | +8.9963 | +8.9983 | 9 |
| control: two static unlinked n = 1 rings | +0.0000 | −0.0000 | −0.0000 | 0 |
| **one exchange** of two n = 1 (half orbit, lab-fixed orientation) | **+0.9999** | +1.0000 | +1.0000 | 1 |
| two exchanges (full orbit, lab-fixed) | +1.9999 | +2.0001 | +2.0000 | 2 |
| rigid 2π rotation of the n = 1+1 pair (co-rotating) | +4.0003 | +4.0002 | +4.0000 | 4 = 1 + 1 + 2 |

**DERIVED conclusions:**
- **Rotation:** a 2π rotation of a degree-n object has H = n². The phase is e^{iθn²}, so its spin is s = θn²/2π (mod 1). At θ = π: n odd → s = ½ (fermion-like), n even → integer.
- **Spin–statistics:** one exchange of two identical n = 1 objects has H = 1, exactly the 2π-rotation value. The exchange phase therefore equals the rotation phase e^{iθ} for every θ. This is the Finkelstein–Rubinstein connection, here as a computed invariant. It also passes the bookkeeping check: rigid rotation of the pair = 2 self-rotations + 2 exchanges = 1 + 1 + 2 = 4 = (1+1)².
- **Pattern match to 3+1D:** the twisted tube with n = 1, k = 1 *is* the Faddeev Q = 1 hopfion, and a degree-n tube with one twist has Q = n². The odd/even pattern (odd → spinorial, even → not) mirrors the Krusch–Speight rule.
- **What it does not fix:** in 2+1D θ is a **continuous free parameter**. The computation shows *how* spin ½ arises when θ = π, not that the medium sets θ = π. Choosing θ = π would be **FITTED**. Real space is 3+1D, where there is no continuous θ, only the Z₂ choice of §2 (CITED Wilczek–Zee abstract: "for 3+1 dimensions the usual spin-statistics relation is demonstrated").

## 4. Route via charge + monopole: spin ½ forced by Dirac quantization

**DERIVED (numerical, Part B):** the electromagnetic field of a point charge e and a point monopole g (Heaviside–Lorentz, ħ = c = 1) stores angular momentum J = ∫ r × (E × B) d³x. Integrated in prolate-spheroidal coordinates (both point singularities removed), we get **J/(eg/4π) = 1.000000** at separations d = 0.5, 1, 2 and at two quadrature orders. So J does not depend on separation; it is topological.

**DERIVED (from stage 2):** on the compact-U(1) lattice, a DeGrand–Toussaint monopole carries magnetic flux 2π in units where the elementary charge is 1. That is **eg = 2π (Dirac minimum), fixed by compactness, not chosen**. Hence **J = eg/4π = ½**.

**CITED (Goldhaber, PRL 36, 1122 (1976), abstract):** "An object composed of a spinless electrically charged particle and a spinless magnetically charged particle may bear net half-integer spin … this symmetry condition implies the usual connection between spin and statistics." The composite of two bosons is a fermion.

**Does today's string-net have both ingredients?** Yes (DERIVED, stage 2 note): string ends act as Coulomb charges (static Wilson-loop charges; dynamical charged matter in the stage-4 Higgs runs), and DeGrand–Toussaint monopoles appear as massive particles in the Coulomb phase (CITED Hermele–Fisher–Balents cond-mat/0305401: "gapped … 'electric' gauge charge, a gapped topological point defect or 'magnetic' monopole, and a gapless 'photon'"). So **spin-½ fermions exist in that medium as charge–monopole bound states, with no tuning (DERIVED).** Whether they are bound (i.e. stable) is a dynamical question we did not compute (**UNVERIFIED**).

**The catch (honest negative for "electron = this"):** that fermion carries **one unit of magnetic charge**. The electron has none.

**The electron-like version needs θ = π.** Wang & Senthil (CITED, PRX 6, 011034, arXiv:1505.03520):
- Emergent E and M particles "can thus be either bosons or fermions," but in a strictly 3D boson system "E and M cannot simultaneously be fermionic."
- Time reversal restricts θ = nπ.
- At θ = π the elementary dyons are (±½, 1) and must be bosons. Their bound state, with q_e = 1 and q_m = 0, the *pure electric charge*, "is a fermion with T² = −1, i.e. a Kramers doublet … the angular momentum of the U(1) gauge field … is quantized to be 1/2."

So a bosonic U(1) medium at θ = π has electrically charged, magnetically neutral, Kramers-doublet fermions: the closest thing to an electron on this list. But **θ = 0 vs θ = π is again a discrete property of the phase, not predicted.** Our Wilson-action string-net runs are θ = 0 (DERIVED: no θ term in the action). Without time reversal, Wang–Senthil note, θ can be tuned continuously and statistics no longer distinguish phases.

**Spin from isospin** (Jackiw–Rebbi PRL 36, 1116; Hasenfratz–'t Hooft PRL 36, 1119; CITED abstracts) works the same way, but needs a **non-abelian SU(2)** monopole and an isospin-carrying boson. Today's medium has only U(1), so this route needs a new ingredient (**ASSUMED / not available**).

**Majorana vortices** (Ivanov PRL 86, 268, cond-mat/0005069, CITED abstract: half-quantum vortices in a p-wave superconductor host a zero-energy Majorana fermion) need a *fermionic* condensate to begin with. That is circular for a bosonic medium, so it is **not a route** here.

## 5. Verdict

| question | answer | label |
|---|---|---|
| Target space in repo | GP fluid: S¹ (single complex scalar). Knot runs: S² (Faddeev–Skyrme), a separate model not derived from the fluid | DERIVED |
| Spin ½ for GP vortex rings/knots | **Forbidden** (π₄(S¹) = 0) | DERIVED |
| Spin ½ for S² hopfions | **Allowed, odd Q only, by free Z₂ choice.** Not predicted | CITED + DERIVED |
| Spin–statistics for knots | Exchange phase = 2π-rotation phase (H = 1 for both) | DERIVED (numerical) |
| Spin ½ for charge–monopole composites in the string-net | **Forced**, J = ½ from eg = 2π. But the fermion is magnetically charged | DERIVED + CITED |
| Electron-like (pure charge) fermion | Needs θ = π phase: allowed by time reversal, not selected | CITED, choice = FITTED if made |
| Any tuning | None in the computations. Fermionic quantization or θ = π would each be a one-bit choice | — |

**Strongest route:** the charge–monopole / θ = π route, because Dirac quantization fixes the ½ with no knob. It turns "spin ½" into the question "why is the medium at θ = π?", which is a single discrete property rather than a continuous fit. It does **not** give spin ½ to Dan's knots themselves, which are neutral. Making it about knots would need a knot that binds or carries both charge and monopole, which stage 2 says a closed knot can't (charges are string *ends*).

**Next test if wanted:** add a θ-term (Witten effect) to the compact-U(1) lattice and check, without tuning, whether any microscopic ingredient of the medium (for example a time-reversal-symmetric two-component condensate) pins θ = π. Also check whether a hopfion in a two-component condensate coupled to the emergent U(1) can bind a monopole.

## Sources fetched this session (2026-12-04)

- Finkelstein, D. & Rubinstein, J., "Connection between spin, statistics, and kinks," J. Math. Phys. 9, 1762–1779 (1968). INSPIRE record and abstract.
- Wilczek, F. & Zee, A., "Linking Numbers, Spin, and Statistics of Solitons," Phys. Rev. Lett. 51, 2250–2252 (1983). INSPIRE record and abstract.
- Witten, E., "Current Algebra, Baryons, and Quark Confinement," Nucl. Phys. B 223, 433–444 (1983), and "Global Aspects of Current Algebra," Nucl. Phys. B 223, 422–432 (1983). INSPIRE records and abstracts only.
- Krusch, S. & Speight, J. M., "Fermionic quantization of Hopf solitons," Commun. Math. Phys. 264, 391–410 (2006), arXiv:hep-th/0503067. Full PDF read (§2, §4).
- Jackiw, R. & Rebbi, C., "Spin from Isospin in a Gauge Theory," Phys. Rev. Lett. 36, 1116 (1976). Abstract.
- Hasenfratz, P. & 't Hooft, G., "A Fermion-Boson Puzzle in a Gauge Theory," Phys. Rev. Lett. 36, 1119 (1976). Abstract.
- Goldhaber, A. S., "Spin and Statistics Connection for Charge-Monopole Composites," Phys. Rev. Lett. 36, 1122–1125 (1976). Abstract.
- Wang, C. & Senthil, T., "Time-Reversal Symmetric U(1) Quantum Spin Liquids," Phys. Rev. X 6, 011034 (2016), arXiv:1505.03520. Full PDF read (§III B, θ = π dyon bound state, §XII).
- Hermele, M., Fisher, M. P. A. & Balents, L., "Pyrochlore photons," Phys. Rev. B 69, 064404 (2004), arXiv:cond-mat/0305401. Abstract.
- Ivanov, D. A., "Non-abelian statistics of half-quantum vortices in p-wave superconductors," Phys. Rev. Lett. 86, 268 (2001), arXiv:cond-mat/0005069. Abstract.
