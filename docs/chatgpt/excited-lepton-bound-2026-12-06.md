# Excited-electron limits vs the rotor's J = 3/2 level: bound on ħ̃ (PHY-101 part 1, 2026-12-06, PRELIMINARY)

Script [`physics/excited_lepton_bound.py`](physics/excited_lepton_bound.py), results [`physics/excited_lepton_bound_results.txt`](physics/excited_lepton_bound_results.txt).
Builds on PHY-100 ([`rotor-spectrum-2026-12-06.md`](rotor-spectrum-2026-12-06.md), 0fbb653). One question: if the knot is the electron and its J = 3/2 rotor
excitation is an excited electron e*, what lower bound do collider limits put on ħ̃?

## Result (PRELIMINARY): there is no allowed ħ̃. The bound cannot be met at any value.

- **Why.** In the rigid-rotor spectrum the J = 3/2 level sits at most **(E₃/₂ − E₁/₂)/E₁/₂ ≈ 3.3** above the ground state in units of the ground-state mass (grid C 3.28, grid A 3.30,
  reached as ħ̃ → ∞ where the rotational energy dominates the mass; smaller at every finite ħ̃). With M_gs = m_e that gives **m* ≤ 4.3 m_e ≈ 2.2 MeV**
  (m* − m_e ≤ 1.68 MeV). The collider limits require (m* − m_e)/m_e ≥ 2.0×10⁵ (LEP) or ≥ 1.1×10⁷ (CMS). The model falls short by factors of **6×10⁴ and 3×10⁶**
  (DERIVED within the model; both grids).
- **So the "bound" is empty:** ħ̃ → ∞ is the formal limit, and there the rigid rotor is invalid (below). **The knot-as-electron with a rotor-excitation e* is excluded by
  the e* limits at every ħ̃ (within this model), unless the J = 3/2 state is absent or decoupled.** This is a real negative, not a rigid-rotor artefact of one ħ̃.

## Sources fetched this session (CITED)

| Quantity | Value | Source | Assumptions |
|---|---|---|---|
| m_e | 0.51099895069(16) MeV | PDG 2026 listing "e MASS" (MOHR 25 = 2022 CODATA), pdg.lbl.gov/2026/listings/rpp2026-list-electron.pdf | – |
| e* pair production | m_e* > 103.2 GeV, 95 % CL | PDG 2026 listing, "Limits for Excited e from Pair Production" (Int. J. Mod. Phys. A 41, 2630011; page created 6/1/2026), ABBIENDI 02G, OPAL, e⁺e⁻ → e*e* | depends only on electroweak charge, but assumes e* → eγ dominant and f = f′ ("homodoublet"); LEP kinematic reach ends near √s/2, so it stops at ~103 GeV |
| e* single production | m_e* > 5600 GeV, 95 % CL | same PDG listing, SIRUNYAN 20AJ = CMS, arXiv:2001.04521 (CMS-EXO-18-013), pp → ee*X, 2e2j, 13 TeV, 77.4 fb⁻¹ | **model-dependent**: contact-interaction production, Λ = m_e*, f = f′ = 1, spin-½ excited electron, contact-interaction decay included. Limits on Λ itself 11 TeV (f = 1, near m_e* ≈ 2 TeV) per that paper |
| Other PDG 2026 values (not used) | ATLAS 19AZ > 4800 GeV; CMS 19Z > 3900 GeV; e⁺e⁻ → γγ > 356 GeV (λγ = 1) | PDG 2026 listing | all coupling- and benchmark-dependent |

PDG 2026 (created 6/1/2026) still lists CMS 20AJ as the best single-production limit; a quick search found no newer e* analysis (not exhaustive: UNVERIFIED).
Model dependence in plain words: the 5.6 TeV figure assumes unit couplings and Λ = m_e*; with different couplings or Λ the excluded mass changes (the CMS paper
shows the Λ–mass plane, and for f = f′ = 0.1 the limit on Λ changes). The 103.2 GeV figure is the least model-dependent one and is used as the primary requirement.
A spin-3/2 e* from a rotor level is not the spin-½ benchmark either; its production and decay rates are unknown, so these are conservative reference points, not exact exclusions (ASSUMED).

## Mapping (DERIVED / ASSUMED)

- **Ground-state mass** M_gs(ħ̃) = E_total + [E₀(Π-odd) − V(1)], i.e. the static energy of the knot (κ = 0.5 relaxed, E = 1.2097 on grid C, 1.1896 on grid A, model units)
  plus the fermionic zero-point rotational energy; V(1) is the DMI energy already inside E_total. ASSUMED: this is the electron's whole rest energy.
- **Energy unit** E_u = m_e/M_gs. **J = 3/2 level** = lowest Π-odd level with J = 3/2 weight > 0.5. m* = m_e + (E₃/₂ − E₀)·E_u.

Grid C (a = 1.293, b = 0.780):

| ħ̃ | E_rot/E_static | J=½ purity | M_gs | (m*−m_e)/m_e | E_u (MeV) | m* (MeV) |
|---|---|---|---|---|---|---|
| 0.25 | 0.07 | 0.883 | 1.29 | 0.07 | 0.396 | 0.55 |
| 0.5 | 0.13 | 0.9905 | 1.37 | 0.22 | 0.374 | 0.62 |
| 1.0 | 0.35 | 0.9994 | 1.63 | 0.72 | 0.313 | 0.88 |
| 2.0 | 1.23 | 1.0000 | 2.70 | 1.73 | 0.190 | 1.39 |
| 5 | 7.4 | 1.0000 | 10.1 | 2.87 | 0.050 | 1.98 |
| 100 | 2.9×10³ | 1.0000 | 3.5×10³ | 3.28 | 1.4×10⁻⁴ | 2.19 |

Grid A is within 5 % in every column.

## J = 1/2 purity and rigid-rotor validity at the "bound"

- **Purity:** → 1 for ħ̃ ≳ 1.5 (≥ 0.9999). So where the bound pushes ħ̃, the state is essentially pure J = 1/2.
- **Rigid-rotor validity (criterion ASSUMED: rotational energy < static energy).** It fails for ħ̃ ≳ 1.8 (E_rot = E_static at ħ̃ ≈ 1.77 on grid C, ≈ 1.7 on grid A). The formal bound ħ̃ → ∞
  lies deep inside the broken region (E_rot/E_static ~10³ at ħ̃ = 100). There the knot would be rotationally deformed and the rigid-orbit assumption of PHY-99/100 is void.
  So the bound lands where the model breaks down, in addition to being unsatisfiable.
- **Largest m* reachable inside the valid regime** (ħ̃ ≲ 1.8): ≈ 1.3 MeV.

## Caveats and honest limits

- The result is robust to the details: the cap 3.3 is a property of the rotor ladder (k = ±1/2 band, a and b), independent of ħ̃, the DMI pinning and the grid (A vs C within 1 %).
- It assumes the electron mass is entirely E_static + rotational zero-point. A different mass origin (for instance an added Higgs-like term) or additional internal structure (vibrational modes, relaxation
  stiffening the rotor) could change the J = 3/2 energy; none is in the model (UNVERIFIED).
- Inertia is 2–3× below Krusch–Speight's Table 2 values (unresolved, PHY-100). A 3× larger inertia only lowers excitation energies, so it cannot rescue the bound.
- The collider limits assume e* is spin-½ and decays to eγ or contact products; the model's couplings and spin-3/2 decay modes are unknown. The mass window between ~2.2 MeV and 103 GeV that this model actually predicts is not covered by
  any limit I fetched; whether such a ~MeV charged spin-3/2 state is excluded by other (atomic, e⁺e⁻, g − 2) data is UNVERIFIED and was not checked.
- Escape routes (ASSUMED, none tested): the J = 3/2 state is forbidden by an extra constraint, or never produced; the electron is not the Q = 1 knot; the knot's size/energy scale is fixed by a different mechanism.
- Size check not done: mapping the knot radius (≈ 2.2 L_u) to the electron's measured compactness would give a much larger ħ̃ requirement; no size limit was fetched, so no number is claimed here.

Labels: CITED: PDG 2026 listing values, CMS 20AJ. DERIVED: ladder cap and mapping. ASSUMED: electron identification, mass mapping, validity criterion, spin-½ benchmark as reference. FITTED: none. UNVERIFIED: other constraints on an MeV spin-3/2 state, newer e* analyses, relaxed rotor stiffness. No τ_c paper edit.
