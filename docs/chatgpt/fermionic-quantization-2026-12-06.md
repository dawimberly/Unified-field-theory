# Can the DMI + Zeeman hopfion be quantized as a fermion? (PHY-99, 2026-12-06, PRELIMINARY)

> **Erratum 2026-12-07 (Claude review 2):** The Π-odd FR sector is ASSUMED (imposed; no Hopf term); results are DERIVED given that choice. Open: ħ̃ω_rot ≈ 0.18 at ħ̃ = 0.5 exceeds the relaxed barrier 0.142–0.161, so the single-well/adiabatic language is shaky. See [claude-review-2-errata-2026-12-07.md](claude-review-2-errata-2026-12-07.md).

Script: [`physics/fermionic_symmetry_check.py`](physics/fermionic_symmetry_check.py), results
[`physics/fermionic_symmetry_check_results.txt`](physics/fermionic_symmetry_check_results.txt). Model: as in
[`spin-orbit-locking-2026-12-06.md`](spin-orbit-locking-2026-12-06.md) (Skyrme–Faddeev + isotropic DMI κ = 0.5 + Zeeman M = 1).
Read-only apart from one quick numerical symmetry check on the saved relaxed minimisers. No tuning. No paper edit.

**Question (one).** Following Krusch & Speight (KS), hep-th/0503067v2 (arXiv PDF fetched this session), can our Q = 1 hopfion
be consistently quantized as a fermion by Finkelstein–Rubinstein (FR) constraints, and what happens when DMI and Zeeman
break the symmetries?

## Verdict (PRELIMINARY)

**Fermion: allowed. "Spin-1/2" as a conserved label: not valid once DMI is on. Open: the size of the effect.**
- The Π-odd (fermionic) quantization is a statement about the topology of the configuration space. DMI and Zeeman are
  potentials, so they do not change that topology: the fermionic quantization stays consistent (DERIVED from CITED).
- But with DMI only the *diagonal* rotation (space and isospin together, about z) is still a symmetry. Spatial spin J and
  isospin I₃ are no longer separately conserved. Both are still half-odd (Π-odd), so only J₃ + I₃, which is an integer, is
  conserved. The fermion shows up as a sign structure, not as a good spin-1/2 quantum number (DERIVED).
- Zeeman alone changes nothing: with κ = 0 the KS ground state applies, |L, L₃, K₃⟩ = |½, −½, ½⟩, J = ½, |I₃| = ½ (CITED).

## 1. What KS say (CITED; every item below was read in the fetched PDF this session, none recalled)

- Config space of based maps S³ → S²: Q-sector Q_Q has π₁(Q_Q) = Z₂ because π₁(M) finite makes ρ_* : π₁((S³)^M) → π₁((S²)^M_*)
  an isomorphism (Corollary 3, from the short exact sequence of Theorem 2). Wave functions live on the double cover with
  Π* Ψ = −Ψ (Π = deck transformation) (Sec. 4).
- Spinoriality: the 2π spatial-rotation loop is non-contractible iff Q is odd, by the Skyrme result of Giulini [14 in KS], so
  Π-odd quantization "does indeed produce a consistent fermionic quantization" for odd Q (Sec. 4). Equivalence of Π-odd with
  odd exchange statistics is credited to Finkelstein–Rubinstein [12 in KS]; I did not fetch that reference.
- Loop L(α, β)n (spatial rotation α about z, then target rotation β about e₃) is contractible iff
  **N = Q(Qα − β)/2π is even** (eq. 4.5, from the Skyrme formula of [20 in KS]; KS note a "slight subtlety with the choice of
  the sign of β"). Constraint: e^{−iα L̂₃} e^{−iβ K̂₃} Ψ = (−1)^N Ψ (4.4).
- Axial symmetry (α, nα) for all α gives (L̂₃ + n K̂₃)Ψ = 0 (4.7). J² = L², I₃² = K₃² (body-fixed vs space-fixed).
- Table 1, Q = 1: shape unknot, symmetry (1,1), FR = 1, **ground state |½, −½, ½⟩**, excited (1) |3/2, −½, ½⟩, excited (2)
  |3/2, −3/2, 3/2⟩ (λ = 1/4, E = 135.2 in their units). Q = 1 moduli space is SO(3) (n = 1).
- KS footnote 2: the collective-coordinate approximation breaks down with centrifugal effects; a mass term for n cures it.
  Our Zeeman term M(1 − n₃)/2 is such a mass term (CITED footnote; relevance ASSUMED).
- Caveat in KS itself: the symmetries of classical minima were checked numerically only for axial cases; the Faddeev–Hopf
  model there has no DMI or Zeeman term. So nothing in KS covers our model directly.

## 2. Does DMI / Zeeman break what the FR argument needs?

| Needed ingredient | Status with DMI + Zeeman |
|---|---|
| Config space = based maps n: S³ → S², n(∞) = e₃, Q = 1 | Unchanged. The energy only adds potential terms; boundary condition kept (Zeeman makes n → e₃ exponentially). DERIVED |
| π₁(Q₁) = Z₂ | Unchanged (topological, independent of H). CITED + DERIVED |
| Spatial 2π loop L(2π, 0): N = Q² = 1, odd, non-contractible | Unchanged; it is a loop in config space whether or not it is a symmetry. DERIVED from (4.5) |
| Isorotation 2π loop L(0, 2π): N = −Q = −1, odd | Unchanged, non-contractible. DERIVED |
| Diagonal loop L(2π, 2π): N = Q(Q − 1) = 0, even for every integer Q | Contractible. This is the loop the symmetry of our H generates. Same parity for β → −β, since Q(Q + 1) is also even, so the sign subtlety does not matter here. DERIVED |
| Symmetry group of H | κ = 0: SO(3)_space × SO(2)_iso (as KS). With DMI: diagonal SO(2) about z only (PHY-87), plus translations; parity and time reversal broken (chirality). DERIVED |
| Symmetry group of the minimiser | Axial: invariant under the (α, α) rotation, i.e. KS (1,1) with n = 1, so (4.7) still gives L₃ = −K₃ (body-fixed). Numerics below. DERIVED for the ansatz; UNVERIFIED for the true relaxed minimiser beyond C₄ |
| Moduli space of exact zero modes | Lost. KS's moduli space G/K ≅ SO(3) (3 orientation modes: phase c plus two axis tilts) is no longer flat. DMI turns it into a potential V on SO(3). DERIVED |

**Numerical check (DERIVED on saved fields; PRELIMINARY).** Saved relaxed minimisers (grids A and C, κ = 0.5; κ = 0 control).
Lattice-exact C₄ and C₂ rotations about z:
- Invariance under spatial rotation by θ with internal rotation β = +θ: relative distance 1×10⁻¹⁶ (κ = 0), 6×10⁻¹⁶ (A, κ = 0.5)
  and 4×10⁻¹⁶ (C, κ = 0.5), for θ = 90° and 180°. With β = 0, or β = −θ at 90°: distance 1.1–1.5. So the minimiser is exactly
  invariant under the diagonal rotation and under no other combination tested.
  This is not a proof of axial symmetry: the relaxation flow preserves a symmetry it starts with, and I did not test stability
  against symmetry-breaking perturbations. It also does not resolve the 17 % generator residual of PHY-93 (a finite-difference
  generator measure); its cause stays UNVERIFIED.
- Tilt modes are lifted: rigid spatial-only rotation of the κ = 0.5 knot about x costs E − E₀ = +0.050 (A) and +0.057 (C) at 90°,
  and +0.101 and +0.113 at 180°, in Sutcliffe units (E(Q=1) ≈ 1.19). The 180° value is twice the 90° one, a pure first harmonic.
  κ = 0: exactly 0 (zero mode). These are rigid, unrelaxed values, hence upper bounds on relaxed barriers.
- Phase mode: from PHY-87, E(c) = E₀ + A(1 − cos(c − c₀)), barrier 2A = 0.184 at κ = 0.5 (rigid, grid A; relaxed 47–73 % of
  rigid at 60°). Matching internal rotation about x was not tested (it moves the vacuum off e₃).

## 3. What spin / isospin does the lowest state get?

**Limit κ → 0 (Zeeman only, symmetries as KS): CITED.** J = ½, I₃ = ±½, |L, L₃, K₃⟩ = |½, −½, ½⟩.

**κ = 0.5 (DERIVED structure, not solved).**
- The collective space is SO(3) (G/K with K the (α, α) stabiliser). Π-odd wave functions are functions on SU(2) odd under
  g → −g, i.e. only half-odd L = ½, 3/2, 5/2, … appear. Spin is half-odd in every component. DERIVED from KS's collective
  analysis (CITED Sec. 5) plus Π-oddness.
- The DMI potential is a first harmonic in c and in tilt (checked above), so it mixes neighbouring L and conserves only
  J₃ + I₃ (left diagonal action). The lowest state is then a pinned (librating) state of a rotor on SU(2) in this potential,
  containing L = ½, 3/2, … components, not a pure J = ½ state.
- (2π, 2π) loop contractible ⇒ the conserved J₃ + I₃ is an integer (DERIVED, eq. 4.5). **ASSUMED** lowest value 0 (no argument given
  beyond time-reversal-like symmetry of the lowest level; UNVERIFIED).
- Physical reading: the Π-odd character shows up as an antiperiodic (Bloch phase π) boundary condition on the 2π phase slip
  of c, which is the same non-contractible loop whose barrier PHY-87 Sec. 6.1 computed. The fermion is the antisymmetric
  combination of the two Π-related lifts of the pinned knot. Its energy above the bosonic combination is a tunnelling splitting
  that depends on the unmeasured rotor inertia (UNVERIFIED, not computed).
- Exchange statistics: the swap of two well-separated Q = 1 knots with aligned axes and equal phase c is generated by the
  diagonal (π, π) rotation, which remains a symmetry. For Q = 2, k = 1, q = 2: N = Q(Q − k)/q = 1, odd, so Π-odd gives a sign −1
  under exchange (DERIVED from CITED (4.5); equivalence to exchange statistics rests on FR [12 in KS], not re-derived; the
  step that the swap equals (π, π) is ASSUMED for well-separated knots).

## 4. Caveats and honest negatives

- **No full FR quantization of our Hamiltonian was done.** The rotor-in-potential spectrum was not computed: inertia a, b of
  the DMI knot, the tunnelling splitting and the level mixing are all open (UNVERIFIED).
- "Fermion allowed" is kinematic: it says the Π-odd sector is consistent and that no symmetry of ours forbids it. It does not show
  the knot carries a physical electron-like spin. In a DMI system physical rotations are the diagonal ones (N = 0, even),
  so a lab rotation by 2π gives +1 on every state: the knot looks like a boson under whole-system rotation even while it is Π-odd.
  Whether that counts as "spin-½" depends on whether space and isospin rotate separately in the intended physics (ASSUMED
  open; this is the real interpretive question).
- The knot's charge/statistics link from PHY-95 to PHY-98 is untouched: this note does not show that a bound fermion's charge is
  tied to Q (RHV's spectral flow), which remains open.
- Grid and box: topology holds only approximately on the lattice (PHY-87 Sec. 6.1). Saved minimisers are not fully converged
  (residual ≈ 10⁻³).
- KS caveats: collective-coordinate quantization can mislead if the moduli-space topology mismatches the full config space (KS
  Conclusion); with DMI there is no exact moduli space at all.

## 5. Labels

CITED: KS hep-th/0503067v2 (Cor. 3, eq. 4.4–4.7, Table 1, Sec. 5, footnote 2); Giulini and FR via KS only. DERIVED: topology
argument, loop parities from (4.5), residual-symmetry table, tilt/C₄/C₂ numbers. ASSUMED: mass term role, exchange = (π, π),
J₃ + I₃ = 0 lowest. FITTED: none. UNVERIFIED: relaxed-minimiser axial symmetry beyond C₄, inertia/tunnelling, equivalence to
exchange statistics for DMI. No outreach.
