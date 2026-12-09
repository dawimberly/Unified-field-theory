# Errata from Claude's review of PHY-155 (PHY-156, 2026-12-09, PRELIMINARY)

Reviews: [covariant-formfactor-prereg-2026-12-09.md](covariant-formfactor-prereg-2026-12-09.md), [covariant-formfactor-results-2026-12-09.md](covariant-formfactor-results-2026-12-09.md) (PHY-155 results commit 7178c88). This note records Claude's review faithfully, then our own checks of three follow-ups: the script bug, the Sperzel reference, and the public XENONnT SR0 data. Labels: CITED (Claude's statement or a source fetched this session), DERIVED (our rerun), ASSUMED, UNVERIFIED.

## Headline (CITED, Claude)
- PHY-155 shows a **kinematic obstruction, not a universal exclusion.**
- A Lorentz-invariant f(p^2) that keeps a band of static Newtonian momenta also keeps that band at arbitrarily large boosts, arbitrarily close to the light cone. The X-ray process can sample that band.
- But PHY-155's point-nucleus integral and single-energy thresholds **do not establish a XENONnT confidence limit**, and do not prove that all covariant CQ gravity is excluded.
- **"Covariant CQ gravity, smeared or not, is excluded" is UNSOUND at that breadth.**
- There is stronger, model-specific evidence from a separate calculation by Sperzel (see "Sperzel reference check" below).

## Ranked errors (CITED, Claude)
1. **Fatal to the exclusion claim — UNSOUND:** "A DP template limit can be imposed separately at 1, 10 and 100 keV." XENONnT fit a spectrum across 1-140 keV. The quoted micrometre and millimetre crossings are **toy-model comparisons**; they do not establish window closure.
2. **Fatal to the universal numerical bound — wrong:** "f(0)=1 implies |f| >= 1/2 up to p^2 = 1/l^2 for every matched profile, hence a universal 0.752 (k_gamma l)^3 enhancement." Claude's numbers for the shell (DERIVED by Claude, recorded):
   - The point-nucleus integral is **SOUND within its approximation**: for z = Q^2 - k_gamma^2 the radial Jacobian gives 2 pi (z + k_gamma^2)^{3/2} dz.
   - For an **exact Gaussian** over the whole spacelike axis z >= 0: lower bound 0.752 (k_gamma l)^3 = **2.30e4** at 1 keV, l = 6.17 nm.
   - Restricting to 0 <= z <= 1/l^2: **1.45e4** for that Gaussian.
   - A lower bound based only on |f| >= 1/2 over that interval: **5.75e3**.
   - These are bounds on the **unweighted** moment.
3. **Significant — SOUND WITH CORRECTIONS:** "The X-ray calculation can use omega = c k_gamma and an unweighted point-nucleus integral throughout the shell."
   - That approximation locates an accessible shell. Xenon's charge response, transverse projection, recoil and excitation energies matter for the rate.
   - Real weight: Q^2 sin^2(angle(Q, k_gamma)) S_Xe(|Q - k_gamma|).
   - Sperzel's isolated-xenon calculation gives a near-cone atomic factor of about **0.002 at 1 keV** and **0.258 at 10 keV** relative to its incoherent charge normalization. PHY-151's Q << k_gamma template cannot be carried over unchanged.
   - Recoil moves the shell: at 100 keV and 6.17 nm the energy shift for 1/l^2 is about **0.005 eV**, versus about **0.082 eV** for elastic xenon recoil at a right angle.
4. **Significant — UNSOUND:** "Bochner positivity and the scalar Schur inequality establish a covariant CQ completion with white D2." They check a covariance and a stationary scalar positivity block. The causal, trace-preserving hybrid evolution and physical tensor sectors remain unverified.
5. **Significant — UNSOUND (script bug):** "The script implements the stated cut-plane form factor." It squares the timelike power spectrum a second time. Correcting it raises the toy crossings; the spacelike obstruction is intact. (Fixed and rerun below.)
6. **Minor:** "The static moment converges iff f = o(k^-5/2)", and "matching it preserves all slow-observable results." Recorded as Claude flagged them; no further detail given.

## Which momenta each observable samples (CITED, Claude)
| Observable | What the calculation samples |
|---|---|
| LPF acceleration and PHY-149 rigid-body force diffusion | Low readout frequencies, spatial weights set by the test mass and its structure. Quasi-static spacelike approximation appropriate. |
| Microscopic heating | Noise at the material's transition frequencies, including recoil and internal modes. The LPF readout bandwidth does not bound those frequencies. |
| Panda and Pedalino contrast | Time filter set by the branch histories. Quasi-static reasonable for slow centre-of-mass dephasing; finite duration, motion and internal transitions rule out a hard 100 Hz cutoff on the full response. |
| Static Newtonian force | omega = 0 in the static frame. Uniform motion keeps the transfer spacelike. Radiative gravity is a separate observable. |

PHY-155 said heating and interferometers are slow and do not need (c). Claude narrows this: heating probes material transition frequencies, and the interferometers have no hard cutoff. LPF/rigid-body force diffusion and the static force remain spacelike.

## Analyticity, positivity, literature (CITED, Claude)
- **Entire + retarded implies polynomial — SOUND** with the tempered-response assumption. At fixed k, an entire f(k^2 - omega^2/c^2) has an even real-frequency boundary value, so its inverse transform is even in time. A tempered retarded kernel with that symmetry has support only at t = 0, so its transform is a polynomial. This avoids assuming a uniform upper-half-plane bound down to the real axis. It applies to a retarded transfer kernel, a different causality question from Feynman amplitudes.
- **Cut-plane example — SOUND as a scalar response.** (1 + s sqrt z)^-8 (principal root) gives a bounded analytic transfer in the upper omega half-plane; on the timelike boundary its power is (1 + s^2|z|)^-8. The script assigns that power to the amplitude and squares it again.
- **Phragmen-Lindelof claim — UNVERIFIED as stated.** Harnack gives a narrower result: for bounded, zero-free analytic f on the slit plane, map z = w^2 to the right half-plane and apply Harnack to -log|f(w^2)|; along w = k > 0 it grows at most linearly, giving a lower bound e^{-Ck}. No pointwise lower bound for functions with zeros.
- **Bochner and memory — SOUND WITH CORRECTIONS.** Bounded nonnegative D0|f|^2 defines a positive tempered covariance by Bochner-Schwartz. The timelike-growing Gaussian fails the temperedness check. Shared f cancels algebraically from the scalar spectral Schur inequality, but a nonconstant invariant f makes the effective matter kernel time-nonlocal even with white bare D2. omega_gamma l/c ~ 31.3 at 1 keV is correct, but it is a dimensionless scale, not a proof of a single memory time. A causal coloured CQ model needs positivity and normalization for its history evolution.
- **Tomboulis, Modesto, Biswas et al. — SOUND WITH CORRECTIONS.** Tomboulis imposes polynomial behaviour along the real axis on an entire kinetic form factor; Modesto imposes matched asymptotics in cones around both real directions. Their inverse kinetic factors can fall along both real directions while remaining entire; they are distinct from PHY-155's finite complex poles and timelike branch cut. Biswas et al. explicitly use an exponential kinetic example for the static potential, so the literature does not uniformly reject exponentials. These papers address gravitational kinetic operators and propagators, not a retarded CQ matter vertex with a verified keV response. Gundhi, Diosi and Carlesso give a relativistic coloured collapse construction, not the reciprocal CQ gravity completion.

## What survives (CITED, Claude)
- The frame-fixed, time-local Gaussian keeps its conditional **~6.2 nm** edge.
- Sperzel's preprint reports a scalar exclusion margin of at least **1.1e8** for a specified linearized Gaussian class using conserved sources and a near-cone spectrum; its tensor result carries extra assumptions about the keV propagator and the atom's total stress.
- Narrower cross-check: applying Sperzel's published recoil-free scalar template limit to PHY-155's explicit D0|f|^2 noise gives a crossing of about **0.92 mm** even for profile E (the weakest of PHY-155's tested profiles in that calculation), above 50 um. Claude used the preprint's conversion and likelihood limit and did not independently refit SR0. It supports closure for those modeled profiles under that conversion, while leaving the universal claim open.

## Claude's next check (CITED)
Compute the gauge-invariant, recoil-resolved xenon emission template for one explicitly specified covariant CQ kernel, including conserved matter and electromagnetic stress; benchmark the detector pipeline against the published DP limit; then profile against SR0.

---

## Our checks (PHY-156)

### 1. Script bug fixed (DERIVED)
- **Bug:** in physics/phy155_covariant_formfactor.py, family D = (1 + s sqrt z)^-8 stored the timelike **power** (1 + s^2|z|)^-8 as the amplitude, and Icov squares g again, giving (1 + s^2|z|)^-16 on timelike p.
- **Fix:** timelike branch now stores the amplitude (1 + s^2|z|)^-4, so g^2 = (1 + s^2|z|)^-8. Scan ceiling raised from 1 mm to 10 mm (65 points, ~8 per decade). No other change; nothing tuned.
- **Enhancement I_cov/I_fixed at l = 6.17 nm, profile D:**

| E | PHY-155 (buggy) | PHY-156 (fixed) | Claude |
|---|---|---|---|
| 1 keV | 6.95e4 | **1.38e5** | 1.38e5 |
| 10 keV | 6.97e7 | 1.39e8 | |
| 100 keV | 6.97e10 | 1.39e11 | |

- **Toy crossings, profile D (bisection to 1e-4 relative; /workspace/uft-work/runs/phy156/bisection.py):**

| E | PHY-155 (buggy, 1 mm grid) | PHY-156 fixed (bisection) | Claude |
|---|---|---|---|
| 1 keV | 1.78 um | **2.30 um** | 2.30 um |
| 10 keV | 56.2 um | **72.7 um** | 72.8 um |
| 100 keV | none found (ceiling 1 mm) | **2.30 mm** | 2.30 mm |

- Agrees with Claude to <= 0.15%. Other families unchanged: B, C at 1.78 um / 56.2 um / 1.78 mm; E at 1.0 um / 31.6 um / 1.0 mm. The 1 mm ceiling in PHY-155 hid the 100 keV crossings of B and C.
- Per Claude's error 1, all of these remain **toy single-energy comparisons**, not XENONnT limits.

### 2. Sperzel reference check (CITED, fetched this session)
- arXiv:2611.00594 **on arxiv.org is a different paper**: "Beyond Sensitive APIs: Detecting Access Control Flaws at Sensitive Callsites in Android Firmware" (Haotian Deng et al., cs.CR, 31 Oct 2026).
- The paper Claude cites is on **Hexagon**: https://hexagonmath.org/2611.00594v1 (PDF https://hexagonmath.org/pdf/2611.00594v1). It resolves (HTTP 200).
  - Title: **"Spontaneous X-rays Exclude Gaussian Covariant Classical-Quantum Gravity"**. Contributor: **Marc Sperzel**. Version 1, Nov 19, 2026, CC BY 4.0, quant-ph. The page labels it "Primarily AI-generated text".
  - Headline claim (abstract, paraphrased/quoted): "The covariant diffusion makes the conformal mode dynamical"; for translation-invariant kernels and every diffusion weight Lorentz invariant in the scalar sector, "the trade-off forces matter noise s >= (2/3)|f|/p^2 on a conserved near-null source, in units of the Diosi-Penrose kernel." Where Newton's law is tested |f| = 1 and int s dp^2 >= 9.2, "against a limit of 7.7e-8 from our likelihood fit to the published XENONnT spectrum: an exclusion by >= 1.1e8 (median expected 6.6e7). A frame in the scalar weight evades it."
  - Tensor argument: GR's response to a conserved near-null source has a light-cone pole, purely tensor; margin **1.7e9 (median expected 9.8e8) "is an estimate, not a bound"**; assumes GR's tensor propagator at keV momenta.
  - Provenance statement: "The calculations and the text were produced by AI systems (Claude, Anthropic) directed by the author." And: "The limit on spontaneous X-ray emission comes from a likelihood fit to the published XENONnT spectrum made for this paper; it is not a number published by the collaboration."
- **UNVERIFIED:** we skimmed the abstract only; the 1.1e8 scalar margin and 0.92 mm crossing are not independently checked.

### 3. Is the XENONnT SR0 data public? (CITED, fetched this session)
- Earlier (PHY-152) we said the XENONnT collapse paper's data are not public. The collaboration page https://xenonexperiment.org/public-data/ lists releases by paper. It has **no release for the collapse paper** (arXiv 2506.05507, PRL 136 120201 (2026)).
- It does list **"Search for New Physics in Electronic Recoil Data from XENONnT"** (PRL 129, 161805 (2022), arXiv 2207.11330), SR0: Zenodo record 7992017 (zenodo.zip). Contents:
  - data_unbinned_1to30kev.txt: 433 unbinned ER event energies, 1.70-30.0 keV.
  - bkg_model.txt: best-fit background model B0, 0.05-29.95 keV, events/(t yr keV).
  - efficiency.txt: total efficiency, 0.10-29.9 keV.
  - bdm_limits.txt, sa_limits.txt: published limits.
  - readme.txt.
  - **No likelihood code.** The XENONnT GitHub org has general frameworks (Xephyr likelihood framework, alea toy-MC inference) and releases for other searches (light WIMP, CEvNS, solar pp), none for the SR0 ER new-physics fit or the collapse paper.
- **So both statements are partly right:** the collapse-paper data release is absent, but the underlying SR0 ER spectrum (to 30 keV), efficiency and background model **are public** via the 2022 release. Nothing public above 30 keV, and no released likelihood.
- **Feasibility of an independent SR0 fit (verdict):** Feasible as an approximate unbinned likelihood fit over ~1.7-30 keV: Poisson process with background from bkg_model, signal = efficiency x our template, one signal-strength parameter and a few background normalizations. It cannot reach 30-140 keV, where the covariant spectrum rises (E^2 shape), so it will be weaker than a 1-140 keV fit, and the background-component systematics and exposure are not in the zip and must come from the papers. Benchmark first against the published DP limit. Treat any resulting limit as approximate until the detector-response inputs are checked.
