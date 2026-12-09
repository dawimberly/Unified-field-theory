> **SEE ERRATA (review 4):** [errata-claude-review-4-2026-12-08.md](errata-claude-review-4-2026-12-08.md) (Claude review 4, PHY-142, 2026-12-08). **τ_c 0.35–0.9 as: UNSOUND as a window** (upper edge ħ/E_e at V = 0.50 by construction, soft with V; lower edge bounds the angle term, not τ_c; "independent" is wrong). The 21–113 zs coherent-kernel ceilings sit 3–40× below the range. E₀ ≈ 951 eV (PHY-91) in the 731–1881 eV band is post-hoc numerology: do not use.

# PHY-122: is there a measured energy gap that sets τ_c via τ_c = ħ/ΔE? (2026-12-07, PRELIMINARY)

Run under [METHODS.md](METHODS.md). Papers plus arithmetic, no simulation. Every external value was fetched this session (URLs given). Labels: CITED, DERIVED, ASSUMED, FITTED (none), UNVERIFIED.

**Verdict: FAIL. No anchor.** No connected, universal, measured energy gap lands in the τ_c range without an extra factor, and the attoclock data exclude the other end (τ_c ≳ 220 as, ΔE ≲ 3 eV) by a wide margin. Recommendation at the end.

## 1. Where τ_c came from in the repo (read only; τ_c paper not touched)
Sources: [README](../../README.md), [published-data-tests-2026-11-30.md](published-data-tests-2026-11-30.md), [chronon-release-time-link.md](chronon-release-time-link.md), [tau-c-mechanism-search-2026-12-01.md](tau-c-mechanism-search-2026-12-01.md), [cross-track-synthesis-2026-12-01.md](cross-track-synthesis-2026-12-01.md). All quoted as the repo states them (REPO, not re-derived here).

| Number | What it is | Derived from | Tied to an energy? |
|---|---|---|---|
| **0.9 as** (upper edge of 0.35–0.9 as) | ceiling on τ_c from H₂ photoemission (Grundmann et al. 2020, "fork A") | a visibility benchmark V_obs = 0.50, giving τ ≲ (ħ/E_e)·√(1/V−1) with E_e = 735 eV, the electron energy in that experiment | **Yes, by construction.** The repo itself calls it circular (√(1/V−1) = 1 at V = 0.50, so τ = ħ/E_e exactly) |
| **0.35 as** (lower edge) | 95% bound |d| < 350 zs on an *angle-dependent* slope term in H₂ (T5, earlier 425 zs) | a fit residual against a correlated TDSE | No. It is a bound on a different quantity, not a value or floor for isotropic τ_c. It coincides with 2a₀/c = 353 zs, which the repo's own search labels numerology |
| **10.3 as** (attoclock ceiling) | 95% upper bound on a universal τ_c | Sainadh et al. hydrogen attoclock, experiment minus TDSE = −10.6 ± 4.3 as (−1.48 ± 0.60°, vector-extracted, 1° ≡ 7.13 as), with a 10% intensity-scale systematic | No. It is an absolute bound, the only one on a universal τ_c |
| **21–113 zs** | upper bounds on τ_c *if* the release is a coherent minimum-phase kernel | causality (Hilbert relation) plus absolute keV attenuation and ionization data: suppression 1/(1+x²), x = Eτ_c/ħ at 1.5–14 keV | Only through the keV energies of the data. It is an exclusion, not a prediction |

So **none of the four was obtained from an energy gap as a prediction**; one (0.9 as) is ħ/E_e by construction. The repo's earlier mechanism search (PHY-58) had already found that no known mechanism predicts a universal τ_c in the motivating range, and that 13 of 275 simple combinations hit the range, so numerology is worthless. I read that note first, so this run is partly a re-check, and the pre-registration below was written knowing it.

## 2. Required ΔE (DERIVED; ħ = 6.582 119 569×10⁻¹⁶ eV·s, CODATA, [NIST](https://physics.nist.gov/cgi-bin/cuu/Value?hbarev))
**ONE variant chosen before comparing: τ_c = ħ/ΔE.** (h/ΔE would need ΔE a factor 2π larger and ħ/2ΔE a factor 2 smaller; not used. Windows for those would be 4.6–11.8 keV and 366–940 eV.)

| τ_c | ΔE = ħ/τ_c |
|---|---|
| 0.9 as | 731.3 eV |
| 0.35 as | 1880.6 eV |
| **Target window** | **731–1881 eV** |
| 10.3 as (attoclock ceiling) | 63.9 eV (any ΔE below this gives τ_c above the ceiling) |
| 220 as (PHY-121 pass level) | 2.99 eV |
| 21 zs / 113 zs | 31.3 keV / 5.82 keV |

## 3. Pre-registration (written before looking at matches)
**Physical link (stated first):** τ_c is the lock/release time of a bound electron, so a connected gap is one that belongs to the release of an electron from a bound state in the experiments that bound τ_c (attoclock, photoionization), or a universal constant of the electron itself.
**Candidates, fixed in advance (N = 13):** outer-shell ionization energies of the target atoms H, He, Ne, Ar; core levels Ar K and Ne K; Rydberg, Hartree; α·m_ec² and m_ec²; plus three scale classes noted qualitatively (Lamb-shift and Uehling scale, phonon, plasmon).
**Match rule:** PASS only if a **single measured** gap (i) is inside 731–1881 eV with **no extra O(1) factor**, (ii) is **universal** (same for every atom, as the hypothesis A1 requires), and (iii) is physically connected as defined above. FAIL if nothing satisfies all three, or the only hits come from scanning unrelated levels.
**Look-elsewhere (DERIVED):** the window is ln(1881/731) = 0.944 e-folds wide. Natural scales span 10⁻³ eV to 511 keV, ln(5.1×10⁸) = 20.0 e-folds, so a random scale lands in it with p = 0.047. With N = 13, P(at least one hit by chance) = 1 − (1 − 0.047)¹³ = 0.46. Scanning all core levels is far worse (below).

## 4. Candidate table (energies CITED from the [LBNL X-ray Data Booklet Table 1-1](https://xdb.lbl.gov/Section1/Table_1-1.pdf) and [NIST CODATA](https://physics.nist.gov/cgi-bin/cuu/Value?rydhcev); τ = ħ/ΔE DERIVED)
| Candidate | ΔE | τ = ħ/ΔE | In window? | Allowed by attoclock (τ ≤ 10.3 as)? | Universal? | Result |
|---|---|---|---|---|---|---|
| H 1s ionization | 13.6 eV | 48.4 as | no | **no (4.7× over)** | no | miss |
| He ionization | 24.6 eV | 26.8 as | no | **no** | no | miss |
| Ne outer (2p, L3 column) | 21.6 eV | 30.5 as | no | **no** | no | miss |
| Ar outer (3p) | 15.7 eV | 41.9 as | no | **no** | no | miss |
| Rydberg | 13.6057 eV | 48.4 as | no | **no** | yes | miss |
| Hartree (2 Ry) | 27.211 eV | 24.2 as | no | **no** | yes | miss |
| Ar K edge | 3205.9 eV | 0.205 as | no (above the window) | yes | no | miss |
| Ne K edge | 870.2 eV | 0.756 as | **yes** | yes | no, and not a gap in any cited attoclock/streaking target | fails (ii) and (iii) |
| α·m_ec² (CODATA m_ec² = 510 998.95 eV, 1/α = 137.036) | 3728.9 eV | 0.176 as | no (above window) | yes | yes | miss |
| m_ec² | 510 999 eV | 1.29 zs | no | yes | yes | miss, untestable |
| α·m_ec²/2 | 1864.5 eV | 0.353 as | yes | yes | yes | **needs the extra factor ½** (it is the 2a₀/c coincidence), so fails rule (i) |
| Lamb shift / Uehling, phonon (meV), plasmon (~10 eV) | ≪ 1 eV to ~25 eV | ≫ 25 as | no | no | no | miss (not fetched; far from the window by orders of magnitude; UNVERIFIED values) |

**Core-level scan (to show the look-elsewhere problem).** Parsing every binding energy in the same booklet table (1169 values, Z = 1–92; DERIVED, rough parse), **163 (14%) lie inside 731–1881 eV**, including K edges Ne–Si and many L/M levels. A hit there would be meaningless: nothing selects which atom or shell.

**Result of the pre-registered rule: no candidate satisfies (i)–(iii). PASS is not met.**

## 5. What the attoclock and photoionization literature measured (fetched this session)
- **Hydrogen, Sainadh et al.** ([1707.05445](https://arxiv.org/abs/1707.05445), Nature 2019): offsets "in excellent agreement" with 3D TDSE using the Coulomb potential; a short-range Yukawa potential with the same pulses gives "zero offset angles for all intensities". "The offset angle … originates entirely from electron scattering by the long-range Coulomb potential with no contribution from tunnelling time delay … tunnelling is instantaneous within our experimental and numerical uncertainty." Quoted limit: 1.8 as. Caution: that 1.8 as comes from the Yukawa simulation's residual offset (≤ 0.25°); the measured angle is ±1.42° on a 10.87° offset. The repo's 10.3 as is the more conservative data bound on an added universal delay.
- **Hydrogen theory, Torlina et al.** ([1402.5620](https://arxiv.org/abs/1402.5620), Nat. Phys. 2015): "in the hydrogen atom, optical tunnelling is instantaneous"; with a zero-range or Yukawa potential "the offset angle is zero at all intensities, and hence the attoclock measures no tunnelling delays".
- **Helium, Landsman et al.** ([1301.2766](https://arxiv.org/abs/1301.2766), Optica 2014): reports "a real and not instantaneous tunneling delay" of about 40 as in a narrow intensity range (3.3–4.8×10¹⁴ W/cm²), after a model-dependent (TIPIS) Coulomb correction. Contested: Sainadh notes earlier multi-electron results disagree with hydrogen. (A later review I did not fetch; no claim made about it.)
- **Photoionization delays, Isinger et al.** ([1709.01780](https://arxiv.org/abs/1709.01780), Science 2017): delays of "tens of attoseconds", described as the sum of the **Wigner delay** (group delay of the scattering phase) and the **Coulomb-laser (continuum–continuum) delay**; with shake-up states separated, neon 2s–2p differences agree with theory, resolving a seven-year-old discrepancy. (Schultze et al. 2010 is the earlier measurement they refer to; I did not fetch it.)
- **Reading (DERIVED from these):** the delays that are seen are fully accounted for by standard physics: the Coulomb phase and the Wigner scattering phase, both energy- and atom-dependent. The hydrogen attoclock, the cleanest case, is consistent with an extra universal delay of zero, bounded at ~10 as. Nothing shows a residual universal delay.

## 6. The flip side: τ_c ≳ 220 as, ΔE ≲ 3 eV (DERIVED)
A universal delay would shift the attoclock offset by τ_c ÷ 7.13 as/° (Sainadh Fig. 1 caption). τ_c = 220 as would shift it by 31°, against a measured offset of 10.9° and experiment–TDSE agreement within about 1.4°. Even the 10.3 as ceiling is about 1.4°. So **ΔE ≲ 3 eV is excluded by about 20×** (220/10.3). More generally, every ΔE below 63.9 eV is excluded, including all chemistry, optical, plasmon, phonon and ionization energies. For example ħ/13.6 eV = 48.4 as would shift the offset by 6.8°, versus −1.48 ± 0.60° observed. The assumption behind this (repo A1–A4, a universal delay appears as an attoclock offset) is ASSUMED.

## 7. Verdict
**FAIL.** No measured gap that is universal, connected and unscaled falls in 731–1881 eV. The only in-window items are non-universal (Ne K, and hundreds of core levels) or need a factor ½ (α m_ec²/2 = the 2a₀/c coincidence). Chance alone gives a 46% hit rate over 13 fair candidates, and 14% over core levels. The other end, a chemistry-scale gap (≲ 3 eV), is excluded ≈ 20× by the hydrogen attoclock, and all ionization-energy gaps are excluded 2.6–4.7×. τ_c has no energy anchor: the 0.9 as edge is ħ/E_e by construction, the others are bounds.

**Recommendation:** stop treating τ_c as a **vacuum property or constant of nature**. Keep it, if at all, as an ASSUMED free parameter with only upper bounds (10.3 as attoclock; 21–113 zs for the coherent reading). A universal delay is not needed to explain any datum (§5).

**Repo claims that depend on τ_c being a real universal quantity, and are affected:**
- README core claim and [ROADMAP](../ROADMAP.md) track "finite universal release time τ_c" (becomes an upper-bound-only hypothesis).
- The bounds working paper (PHY-57) stays valid as bounds, but its framing as a property to be measured loses its motivation (paper NOT edited here).
- [precision-requirements](precision-requirements-2026-11-30.md), [all-pass spec](all-pass-precision-requirements-2026-12-01.md) and the [experiment proposal](release-delay-experiment-proposal.md): the 0.213 as attoclock spec is then a null test, not a search for an expected value.
- [phase-switch-tau-c-2026-12-04.md](phase-switch-tau-c-2026-12-04.md), the τ_c pointers in [collapse-sources-gravity](collapse-sources-gravity-2026-12-04.md) and [collapse-gravity-bounds](collapse-gravity-bounds-2026-12-07.md) (already FAIL in PHY-121), and the lock/release notes (hysteresis pendulum, rotor, shear-thickening, medium-damping) wherever they quote τ_c as an input. The magnet-lattice lock/release results do not depend on it (the lattice supplies its own time scale).

Not affected: the H₂ and attoclock data tests (T1–T5) and the causality/keV bounds, which are bounds that hold regardless of any anchor.

Labels: CITED (all literature quotes, energies, ħ, α, m_e c² with URLs), DERIVED (ΔE and τ conversions, look-elsewhere probabilities, offset-angle shifts, core-level count), ASSUMED (the link definition, universality, attoclock transfer), UNVERIFIED (qualitative scale classes, Landsman 40 as beyond the abstract and one passage, Schultze 2010 not fetched). PRELIMINARY.
