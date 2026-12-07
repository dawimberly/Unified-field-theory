# Mapping the hopfion model onto a real chiral magnet (FeGe) with no tuning (PHY-108, 2026-12-06, PRELIMINARY)

**One question.** If the model (Skyrme–Faddeev-type, DMI κ=0.5, Zeeman M=1, plus PHY-87's lock/release under a rotating DMI frame) is mapped onto a real hopfion-hosting chiral magnet, what SI numbers come out? Script `physics/chiral_magnet_mapping.py`, output `physics/chiral_magnet_mapping_results.txt`. Labels: DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED. No paper edit.

## Inputs (CITED, fetched this session)
- **FeGe**: A = 4.75 pJ/m, D = 0.853 mJ/m², Ms = 384 kA/m. Source: Zheng et al., *Hopfion rings in a cubic chiral magnet*, Nature 623, 718 (2023), Methods (PMC10665190). The same paper gives L_D = 4πA/D and the energy E = ∫[A|∇m|² + D m·∇×m − Ms m·B (+demag)]. Its hopfion rings were seen in 180-nm-thick plates, in images ~450×450 nm², at fields ~150–450 mT (rings at 200 mT) and T = 95–200 K.
- **Gilbert damping α** (FeGe; from a publisher-page search excerpt of Turgut et al., J. Appl. Phys. 122, 183902 (2017)): 0.066 ± 0.003 for a single crystal at 264 K; it also quotes 0.021 for sputtered films and 0.0036 for FeGe/MgO films at 310 K. The same source gives measured FeGe skyrmion resonances: CW 2–4 GHz, CCW 1–2 GHz (simulated 1.925, 2.55, 3.55 GHz).
- **Ir/Co/Pt hopfions** (Kent et al., Nat. Commun. 12, 1562 (2021)): seen in 400-nm-diameter, 95-nm-thick disks. I did not find A, D, Ms for that stack this session, so it is not mapped (honest negative).
- **Constants (NIST CODATA):** γ_e = 1.76085962784×10¹¹ s⁻¹T⁻¹; k_B and e (exact).

## Term-by-term map (DERIVED unless labelled)
| model term | micromagnetic counterpart | status |
|---|---|---|
| ∂ᵢn·∂ᵢn | A\|∇m\|² | measured (A) |
| κ n·∇×n | D m·∇×m (bulk, Bloch) | measured (D) → fixes L |
| M(1−n₃)/2 | Zeeman Ms B(1−m₃) | fixes B (no freedom left) |
| ½\|∂ᵢn×∂ⱼn\|² (Skyrme–Faddeev quartic) | **none in FeGe**; real hopfions are stabilised by DMI + confinement/demag/anisotropy | **ASSUMED**: it would need C4 = A L²/2 = 1.8×10⁻²⁹ J·m |
| second-order (Lorentz) dynamics, rotor | first-order Landau–Lifshitz–Gilbert precession | mismatch, ASSUMED maps below |
| PHY-87 overdamped G-metric flow | Gilbert-damped part of LLG | ASSUMED (G≈1, long wavelength) |

Matching r = L x gives **L = κA/D**, **B = (M/κ²) B_D** with B_D = D²/(2MsA), E_unit = A L (unnormalised), **E_SI = E_norm·A L/NORM**, and **t_unit = Ms L²/(γA)** (from B_eff = −(1/Ms)δE/δm). The overdamped limit gives t_SI = τ_model (1+α²) t_unit/α.

## SI predictions (FeGe, κ=0.5, M=1)
| quantity | model value | SI | label |
|---|---|---|---|
| length unit L | 1 | **2.78 nm** (L_D = 70.0 nm = 25.1 L) | DERIVED |
| required field | M = 1 | **0.80 T** (= 4 B_D; B_D = 0.20 T) | DERIVED |
| model vacuum-stability bound κ² < M | – | ⇔ B > B_D (the conical-saturation field) | DERIVED (nice consistency) |
| energy unit (NORM) | 1 | 36.9 eV = 4.3×10⁵ K | DERIVED |
| knot size | ⟨r²⟩^½ 2.19–2.23; n₃<0 torus outer ρ 1.9–2.0 | **rms 6.1–6.2 nm; core-torus diameter ≈ 11 nm, height ≈ 5.6–5.8 nm; n₃=−1 ring radius 3.1–3.3 nm** | DERIVED (grids A, C) |
| knot energy | 1.19–1.21 | 44 eV (5×10⁵ K) | DERIVED |
| rigid phase-slip barrier | 0.184 | **6.8 eV = 7.9×10⁴ K** | DERIVED |
| relaxed barrier (string) | 0.169 (A) / 0.155 (B) | **6.2 / 5.7 eV = 7.2 / 6.6×10⁴ K** | DERIVED |
| barrier / k_BT at 95, 180, 200 K | – | 700, 370, 330: **no thermal release** | DERIVED |
| magnon band bottom (LLG, k=κ/2) | (M−κ²)/2 = 0.375 | **16.8 GHz** = γ(B−B_D)/2π | DERIVED |
| uniform (Kittel/Larmor, no demag) | M/2 | 22.4 GHz = γB/2π | DERIVED |
| relativistic gap 0.433 (c=1) | 0.433 | 16.8 GHz (Hessian map 2ω²/t_unit, equals the LLG gap exactly for the vacuum) or 19.4 GHz (naive ω/t_unit) | ASSUMED map |
| rotor ω ≈ 0.36 (PHY-105) | 0.36 | **11.6 GHz** (Hessian map) to 16.1 GHz (naive); both below the 16.8 GHz band | ASSUMED, UNVERIFIED |
| release threshold, rotating DMI frame | Ω_c = 0.390 | **1.15 GHz** (α=0.066), 0.37 GHz (α=0.021), 0.063 GHz (α=0.0036) frame-rotation frequency Ω/2π; Larmor-equivalent ΔB = Ω/γ = 41 / 13 / 2.2 mT | ASSUMED (overdamped) |
| model time unit (overdamped) | 1 | 54 / 170 / 990 ps for those α | ASSUMED |
| slowest PHY-87 ramp | 0.00375 Ω_c(est) per unit | 4×10¹⁷ / 4×10¹⁶ / 1×10¹⁵ rad/s² | ASSUMED |
| release-delay exponent β | 0.26 ± 0.02 (+0.07/−0.09) | unit-free | FITTED (PHY-87) |

The brief's "~0.3 of rigid" for the relaxed barrier is not what the repo says. PHY-87 §6 has 0.92 (grid A) and 0.84 (grid B) of the rigid barrier, and I used those.

## Matches and clashes with measurement
- **Size: clash (×10–40).** Our knot is ~11 nm across. FeGe hopfion rings are L_D-scale or larger (L_D = 70 nm; rings imaged in ~450 nm fields), and Kent's hopfions sit in 400-nm disks. The reason is DERIVED: our size is set by the quartic Skyrme–Faddeev term (Derrick balance E2 ↔ E4), not by DMI. With FeGe's own constants, L_D/L = 4π/κ ≈ 25.
- **Field: clash.** We need 0.80 T = 4 B_D. FeGe rings are seen at ~0.2 T, and with demag the plate saturation is B_D + μ0Ms ≈ 0.68 T (B_c formula CITED from the 2026 Nature Physics laser-nucleation paper's search excerpt). So 0.8 T is in the field-polarised regime, where real FeGe has no stable hopfions without the quartic term. The model's vacuum-stability bound coinciding with B_D is a genuine structural match.
- **Frequencies: same band but not comparable.** Our magnon gap of 16.8 GHz is just γ(B−B_D), standard ferromagnet physics, not a test of the model. Our rotor at 11.6–16.1 GHz lies well above the measured FeGe skyrmion modes (1–4 GHz), which occur at much lower field and size. No hopfion resonance measurement was found this session (UNVERIFIED gap in the literature check).
- **Energy scale:** barriers of 6–7 eV (≈330× k_BT at 200 K) mean the lock is thermally rigid. Real FeGe hopfion rings nucleate with thermal help at 180–200 K (CITED, Zheng). Real barriers for those rearrangements are therefore far below ours, but they are a different process (nucleation, not phase slip), so this is a weak clash.

## What is actually testable
1. **Not testable as is:** size, barrier and rotor depend on the quartic term, which has no measured counterpart in FeGe. A material with a genuine fourth-order (higher-order exchange / frustrated) term and a measured coefficient would be needed. Then L would be set by C4 and A rather than D.
2. **Testable in principle:**
   - The structural statements: vacuum stability ⇔ B > B_D, and that the rotor sits below the magnon band (ω_rotor < γ(B−B_D)), so it would show up as a sharp in-gap resonance.
   - The unit-free release-delay exponent β ≈ 0.26 (fold-like, not 1/2) for any driven depinning of a locked texture.
3. **No lab drive exists for PHY-87's rotating DMI frame.** DMI is tied to the lattice, and rotating the crystal rotates space and spin together, which is a symmetry: no torque (DERIVED from the model's isotropy). The nearest real knob is the Larmor equivalent (a field step of a few to ~40 mT along the axis, for the α range above). Whether that reproduces the release is UNVERIFIED, because in LLG a uniform field mostly drives precession rather than the overdamped climb we simulated.

## Honest negatives and caveats
- Model ≠ chiral magnet: the quartic term is ASSUMED, demag and anisotropy are absent, and the dynamics differ (second-order and overdamped model flows vs first-order LLG). Every frequency or rate conversion is an ASSUMED map. The two rotor numbers show the spread (11.6–16.1 GHz).
- The α values come from a search-result excerpt of the publisher page (not the full text). The FeGe constants come from one source (Zheng 2023 Methods); other FeGe parameter sets exist and were not fetched.
- Ir/Co/Pt was not mapped (no A, D, Ms fetched).
