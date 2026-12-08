# PHY-119 phase 1: glueballs as Faddeev–Skyrme knots — prior work, data, and one pre-stated test (2026-12-07, PRELIMINARY)

**Question.** If the magnet terms (DMI κ, Zeeman M) are dropped and we use the Lorentz-invariant Faddeev–Skyrme (Faddeev–Niemi) model, do its *dimensionless* soliton energy ratios match pure-gauge lattice glueball mass ratios? Phase 1 = literature, data, and test design only. No relaxation runs were done (CPU busy with PHY-118). Every number below was read this session from the linked source (arXiv PDF/abstract). Labels: CITED, DERIVED (simple arithmetic on cited numbers), ASSUMED, UNVERIFIED.

## 1. Prior work (all fetched this session)

| Work | What it did | Status for us |
|---|---|---|
| Faddeev & Niemi, *Knots and particles*, Nature 387 (1997) 58, [hep-th/9610193](https://arxiv.org/abs/hep-th/9610193) | Numerical indications that unknot and trefoil are stable solitons of the model. | CITED. Origin of the idea. |
| Faddeev & Niemi, *Partially dual variables in SU(2) YM*, [hep-th/9807069](https://arxiv.org/abs/hep-th/9807069) | Proposes that the IR limit of **SU(2)** Yang–Mills contains the model, so knots = massive glueball-like solitons. | CITED. Fixes the gauge group as SU(2). |
| Battye & Sutcliffe, [hep-th/9808129](https://arxiv.org/abs/hep-th/9808129) (PRL 81, 4798), [hep-th/9811077](https://arxiv.org/abs/hep-th/9811077) | Minimal solitons Q = 1..8: twisted tori up to Q = 5, then links, and a Q = 7 trefoil. | CITED. Superseded numerically by Sutcliffe 2007. |
| Ward, [hep-th/9811176](https://arxiv.org/abs/hep-th/9811176) | Conjectured bound E ≥ Q^{3/4} (in Sutcliffe normalization). | CITED. |
| Sutcliffe, *Knots in the Skyrme–Faddeev model*, Proc. R. Soc. A 463 (2007) 3001, [0705.1468](https://arxiv.org/abs/0705.1468) | Energy table Q = 1..16 (Table 2). States that relative energies are accurate to about 0.1%. Proven bound E ≥ c Q^{3/4} with c = (3/16)^{3/8} ≈ 0.534 (Vakulenko–Kapitanskii, refs [12, 9] there). The 3/4 power is optimal. Minima sit about 20% above Ward's c = 1. | CITED. **This is our knot energy table.** |
| Buniy & Kephart, *A model of glueballs*, [hep-ph/0209339](https://arxiv.org/abs/hep-ph/0209339) (also [hep-ph/0408027](https://arxiv.org/abs/hep-ph/0408027)) | **Ropelength** of ideal tight knots, not field-theory energies. Fitted to **PDG** f_J states: E(G) = (23.4 ± 46.1) + (59.1 ± 2.1) ε(K) MeV, χ² = 9.1. Lightest glueball = f0(600) ↔ the 2²₁ link, f0(980) ↔ trefoil. | CITED. Not a Faddeev–Skyrme calculation. It assigns f0(600)/f0(980) as glueballs, but pure-gauge lattice puts the lightest 0++ at about 1.65–1.73 GeV (below). **In tension with the lattice.** |
| Kondo, Ono, Shibata, Shinohara, Murakami, [hep-th/0604006](https://arxiv.org/abs/hep-th/0604006) | Rigid-rotor quantization of the Q = 1, 2 knots. **Two** parameters fitted to the lattice 0++ and 2++ (M2/M0 = 1.46 ± 0.09). | CITED. Uses 2 inputs, so its predictions are only for other states. |
| Amari, Nitta, Sasaki, Shigaki, Yano, Yasui, *Glueballonia as Hopfions*, PLB (2025), [2503.16810](https://arxiv.org/abs/2503.16810) | Axial Q = 1, 2 hopfions, rigid-rotor spectrum E = M_cl + J(J+1)/(2V11) + (K3²/2)(1/U33 − ℓ²/V11) [sign of the K3 term DERIVED by reproducing their table; the PDF text is garbled]. Inertia (Table S1): Q1(1,1) M* = 274.79, V11 = 372.17, U33 = 227.78. Q2(2,1): 447.20 / 968.33 / 267.72. Q2(1,2): 508.16 / 1203.1 / 398.09. Fitted κ/e to f0(1500) and κe³ to f_J(2220), both **PDG** states. Predicts a Q = 1 J = 2 "triplet" (2231/2306/2531 MeV), Q = 2 scalars at 2477 and 2814 MeV. | CITED. **Closest prior work.** It has already compared the Q=2/Q=1 ratio, but to PDG states (quark-contaminated), not pure-gauge lattice. |
| Critiques: Gies, [hep-th/0102026](https://arxiv.org/abs/hep-th/0102026); Evslin & Giacomelli, [1010.1702](https://arxiv.org/abs/1010.1702); Niemi & Wereszczynski, [1011.6667](https://arxiv.org/abs/1011.6667) | Gies: the one-loop effective action needs extra higher-derivative terms for stable knots. Evslin–Giacomelli: the FN reformulation is **not equivalent** to YM (it violates Gauss's law, so it is YM plus an external charge). | CITED. The model is at best an effective ansatz, not derived from YM. |

**What's settled.** (a) Knot solitons exist and their energies are known to about 0.1% (relative) for Q ≤ 16 (Sutcliffe 2007). (b) The "knots = glueballs" idea has been tried three ways: ropelength vs PDG (Buniy–Kephart), rotor with 2 lattice inputs (Kondo 2006), rotor vs PDG (Amari 2025). (c) Equivalence of the model to YM is **not** established (Evslin–Giacomelli). Not done, as far as I found this session (UNVERIFIED, not an exhaustive search): a **parameter-free** comparison of the Faddeev–Skyrme energy ratios with the **pure-gauge SU(2)** continuum lattice spectrum, including a check for predicted states that the lattice does not see.

## 2. Knot energies (CITED: Sutcliffe 2007, Table 2, minimal-energy solution per Q; ratio DERIVED)

| Q | type | E | E/Q^{3/4} | E_Q/E_1 |
|---|---|---|---|---|
| 1 | A1,1 | 1.204 | 1.204 | 1.000 |
| 2 | A2,1 | 1.967 | 1.170 | 1.634 |
| 3 | Ã3,1 | 2.754 | 1.208 | 2.287 |
| 4 | A2,2 | 3.445 | 1.218 | 2.861 |
| 5 | L(1,2) link | 4.095 | 1.225 | 3.401 |
| 6 | L(2,2) link | 4.650 | 1.213 | 3.862 |
| 7 | K3,2 trefoil | 5.242 | 1.218 | 4.354 |
| 8 | L(3,3) link | 5.821 | 1.224 | 4.835 |

Cross-check: Amari's axial Q=2/Q=1 = 447.20/274.79 = 1.627, against Sutcliffe's 1.634 (0.4% apart). Other Q=2 solution, A1,2: 1.849. Higher Q (9–16) are in the source. The ratios are **parameter-free**: the static energy has one scale (κ/e), so E_Q/E_1 involves no fitted constant. This fits Dan's "constants should emerge" rule.

## 3. Lattice glueball ratios to the 0++ ground state (CITED masses; ratios and errors DERIVED, statistical only, uncorrelated)

| state | **SU(2)** A&T 2021 | SU(3) A&T 2021 | SU(3) M&P 1999 | SU(3) Chen 2006 |
|---|---|---|---|---|
| 0++ (√σ or r0 units) | 3.781(23) | 3.405(21) | 4.21(11) | 4.16(11) |
| 0++* / 0++ | **1.620 ± 0.014** | 1.720 ± 0.016 | 1.544 ± 0.112 (†) | — |
| 2++ / 0++ | **1.415 ± 0.010** | 1.437 ± 0.011 | 1.390 ± 0.037 | 1.399 ± 0.039 |
| 2++* / 0++ | 1.910 ± 0.020 (+) | 1.994 ± 0.017 | — | — |
| A1++ 3rd level / 0++ | 1.994 ± 0.029 (J not identified; sits at the 2-glueball threshold 2.0) | — | — | — |
| 0−+ / 0++ | 1.591 | 1.549 | 1.504 | 1.502 |

Sources: Athenodorou & Teper, SU(N) 3+1, [2106.00364](https://arxiv.org/abs/2106.00364), Tables 23 and 34 (SU(2) and SU(3), M/√σ). Athenodorou & Teper SU(3), [2007.06422](https://arxiv.org/abs/2007.06422), Table 17 (same SU(3) numbers). Morningstar & Peardon, [hep-lat/9901004](https://arxiv.org/abs/hep-lat/9901004), Table VII (r0 m_G). Chen et al., [hep-lat/0510074](https://arxiv.org/abs/hep-lat/0510074), Table VIII. SU(2) lattice J=2 levels below 2 m0, from Table 23: E++ 5.343, T2++ 5.353 (gs), then E++ 6.967 and T2++ 7.218 (ex1). **Nothing in E or T2 between 5.35 and 6.97.**

**J^PC caveat.** A classical soliton energy is a J=0 number. It does not fix J, P or C. Spins need rigid-rotor quantization, which brings in a second scale (ħ e² in effect), so **one fitted parameter**. C = −1 states and 0−+ have no natural assignment in the model (Amari use P = (−1)^J only). So only the ++ towers can be compared.

## 4. Quick eyeball comparison (PRELIMINARY, done before the formal test, so this part is **not blind**)

- **J=0, parameter-free:** Q2/Q1 = 1.634 against SU(2) 0++*/0++ = 1.620 ± 0.014. That is **+0.9%, 1.0σ**, a striking match. Against SU(3) 1.720 ± 0.016 it is **−5%, 5σ** (lattice errors only). M&P SU(3) 1.54 ± 0.11 is consistent with both. Q3/Q1 = 2.287 lies above the 2-glueball threshold, where SU(2) has no identified 0++ (the A1++ level at 1.99 is ambiguous). So the next J=0 check can't be made.
- **J=2, one parameter (Amari's published rotor, U33/V11 from their Table S1):** fixing Δ = m(2++) − m(0++) to the lattice, the same Q=1 rotor predicts K3 = 1 and K3 = 2 partners at m0 + 1.106Δ and m0 + 1.423Δ. These ratios are parameter-free given the rule. That gives **1.459 and 1.590 m0 in SU(2)** (1.483 and 1.622 in SU(3)). The lattice has **no J=2 state** between 1.415 and 1.84 m0 (SU(2)) or between 1.437 and 1.98 m0 (SU(3)). The Q=2 (1,2) scalar at 1.849 m0 also has no SU(2) A1++ partner (nearest are 1.620 and 1.994). The Q=2 (2,1) J=2 levels come out at about 1.78 m0, against the lattice 2++* at 1.84 (E) and 1.91 (T2).
- **Reading:** the cleanest parameter-free number (Q2/Q1) matches SU(2) to 1%. But the published quantized model predicts **extra 2++ states that the lattice does not see**. Rescuing it needs an extra selection rule, e.g. that K3 ≠ 0 states are colour-nonsinglet and unphysical (my conjecture, UNVERIFIED). That is the kind of added complication Dan's rule treats as a warning sign.

## 5. The ONE test for phase 2 (pre-stated here, before any phase-2 computation)

**Rule (fixed now, ASSUMED):**
- Gauge group SU(2) (the FN derivation is SU(2)). SU(3) is reported as secondary only and cannot rescue a fail.
- Lattice data: Athenodorou–Teper 2021 SU(2) continuum J=0++ and 2++ levels **below 2 m0** (the two-glueball threshold).
- Model: Faddeev–Skyrme axial hopfions Q = 1 (1,1) and Q = 2 (2,1), (1,2), rigid-rotor formula as published (Amari 2025, eq. 4). All (J, |K3|) with |ℓK3| ≤ J, P = (−1)^J.
- **One** parameter, the rotor scale, fitted to SU(2) m(2++)/m(0++) = 1.415. The 0++ ground state = Q=1 (1,1) J=0 sets the unit. Everything else is a prediction.
- Inertia tensors and masses are **recomputed by us** (independent check of Amari Table S1), and the J=0 ratio is cross-checked against Sutcliffe.

**PASS:** every predicted 0+/2+ level below 2 m0 has a lattice level of the same J within max(3%, 2σ), **and** every lattice 0++/2++ level below 2 m0 is matched. **FAIL:** any predicted level with no lattice partner within 5%, or any unmatched lattice level. No alternative selection rule (K3 = 0 only, dropping (1,2), switching to SU(3)) can turn a FAIL into a PASS within this test. Such a rule would be a new, separately pre-stated hypothesis.

**Look-elsewhere.** About 6 predicted levels against 4 lattice levels in a window 1.0–2.0 m0. With a ±3% window, a random level hits some lattice level with probability of roughly 4 × 0.06/1.0 ≈ 0.25. So one isolated match (like the 0.9% Q2/Q1 hit) is weak evidence on its own: chance odds are about 1 in 4 for a ±3% window, about 1 in 8 for ±1.5%. A clean PASS of all levels would be meaningful. A single missing predicted state is decisive the other way, because the lattice spectrum in that window is well resolved (errors under 1%).

**What's new versus prior work:** parameter-free plus one-parameter comparison against **pure-gauge SU(2) continuum lattice** (not PDG states as in Buniy–Kephart and Amari, not 2 fitted inputs as in Kondo). Field-theory energies, not ropelength. An explicit **missing-state** criterion. An independent recomputation of the inertia tensors.

**Expected outcome from section 4 (PRELIMINARY):** FAIL under the published rule, because of the K3 = 1, 2 partners at 1.46 and 1.59 m0. Phase 2 confirms or refutes that with our own numbers. Either way it ends in a clear result. If it fails, the only open avenue is the conjectured colour-singlet selection rule (K3 = 0). That would be a separate, pre-stated test, and it has to explain the Q2/Q1 1% match without new parameters.

## 6. Phase-2 compute estimate

- J=0 ratios: **no compute needed.** Sutcliffe's published 3D energies (0.1% relative) suffice.
- Rotor test: an axially symmetric 2D (ρ, z) relaxation for Q = 1 (1,1), Q = 2 (2,1) and (1,2), on a grid of about 75 × 150 at spacing 0.1 (as in Amari), plus inertia integrals V11 and U33. On one core in numpy, that's a few minutes per solution, so **about 15–30 min total** including a grid-halving check. No 3D runs needed. It can run niced alongside PHY-118, or after it.
- Scripts would go in physics/phy119_*.py.

## Labels summary
- CITED: all energies, inertia tensors and lattice masses (URLs above).
- DERIVED: ratios, errors, rotor partner positions (simple arithmetic).
- ASSUMED: identification rule in section 5 (SU(2), axial rotor, the threshold window).
- UNVERIFIED: the "not done before" claim (search not exhaustive); the colour-singlet K3 rule.
- PRELIMINARY: section 4 eyeball.
