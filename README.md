# Unified-field-theory: research notebook

An exploratory research notebook, not a demonstrated unified theory. **Start with the [Roadmap](docs/ROADMAP.md)**: one core claim first, then five clearly separated optional side tracks.

**How we run tests:** see [methods](docs/chatgpt/METHODS.md) (one sharp question, pre-stated pass/fail rule, independent review, then refine).

## Core claim: finite particle-to-wave release time τ_c

**Hypothesis (ASSUMED).** A bound electron is released over a finite, universal time τ_c, with lock/unlock hysteresis, rather than instantly. The idea grew out of the original angle-of-incidence idea. Published H₂ data motivate a range **τ_c ≈ 0.35–0.9 as** (ceilings, not a lower bound on isotropic τ_c). The only real ceiling on a universal τ_c is the attoclock (10.3 as at 95 %). No anomaly has been seen.

As of 2026-12-01, causality (the Hilbert relation between photoionization delay and cross section), combined with absolute keV X-ray attenuation and ionization data, **excludes the coherent minimum-phase reading** that the keV proposal assumed, for any τ_c above ~21–113 zs (attenuation: τ_c < 48–69 zs). What survive are a global clock offset (a pure time translation), a causal all-pass *delay*, and a contrived two-population kernel. The cheapest magnitude test is the attoclock; the attoclock sign no longer distinguishes the two principal survivors. The two-line keV scan is the only discriminator.

1. [Roadmap and track status](docs/ROADMAP.md)
2. [Cross-track synthesis 2026-12-01](docs/chatgpt/cross-track-synthesis-2026-12-01.md) and its [script](docs/chatgpt/physics/cross_track_synthesis.py)
3. Evidence and bounds:
   - [published-data tests](docs/chatgpt/published-data-tests-2026-11-30.md)
   - [precision requirements (attoclock; keV half superseded)](docs/chatgpt/precision-requirements-2026-11-30.md)
   - [all-pass / clock-offset precision requirements, 2026-12-01](docs/chatgpt/all-pass-precision-requirements-2026-12-01.md) (revised the same day: causal all-pass is a delay)
4. [Working paper (PHY-57)](docs/paper/release_time_bounds.pdf) ([source](docs/paper/release_time_bounds.tex)): causality and absolute photoionization bounds on $\tau_c$. Revised the same day for sign convention and motivating-range framing. Not submitted.
5. [Proposed experiment](docs/chatgpt/release-delay-experiment-proposal.md) (see its 2026-12-01 banner; live keV curve is the all-pass note)
6. Origin:
   - [angle-of-incidence](docs/chatgpt/angle-of-incidence.md)
   - [lock / release model](docs/chatgpt/do-si-do-deep-dive.md) ("do-si-do" was only a metaphor for hopfion knot locking)
   - [H₂ Stage 52 audit](docs/hyperfield/STAGE52_grundmann_504_audit.md)

## Side tracks (separate, optional, independent of the core)

| Track | Status | Entry point |
|---|---|---|
| (a) Superfluid / superconducting spacetime | constrained; as a source of τ_c it **failed** (excluded by ≥10²²) | [superfluid-superconducting-spacetime.md](docs/chatgpt/superfluid-superconducting-spacetime.md) |
| (b) Hopfion knot locking | **failed at the classical level** as a particle-spectrum model | [hopfion-knot-locking-tests.md](docs/chatgpt/hopfion-knot-locking-tests.md) |
| (c) Spin-2 / induced gravity (FFZ, CEV; ζ-values) | alive as a mathematical benchmark; no physical claim | [RESEARCH_STATUS.md](RESEARCH_STATUS.md), and the section below |
| (d) Lock energy vs dark energy | first pass **failed** (10⁵–10⁷ off); full write-up queued | [synthesis §2](docs/chatgpt/cross-track-synthesis-2026-12-01.md#2-pairwise-interrelation-map) |
| (e) Solved-math audit (RH, Navier–Stokes) | closed; no dependency | [solved-math-2026-audit.md](docs/chatgpt/solved-math-2026-audit.md) |

The full chronological index is at [docs/chatgpt/INDEX.md](docs/chatgpt/INDEX.md).

---

# Side track (c): quantum-to-Einstein gravity program (previous README, unchanged below)

An exploratory research notebook, not a demonstrated unified theory. Start with [RESEARCH_STATUS.md](RESEARCH_STATUS.md) for current results, limits, and next calculations.

## November 21 FFZ benchmark

[Review packet for the interacting Newton matching calculation](bots/gpt/research_batches/2026-11-21-ffz/README.md). It includes the current pole checks and the unresolved FFff graphs and counterterms.

## Reproduce the current checks

Requires Python 3.10+ and NumPy/SciPy.

```sh
python -m pip install -r requirements.txt
python scripts/run_checks.py
```

Scripts write results under experiments/ relative to the repository, independent of the working directory. Existing reports describe the original exploratory runs; scripts are the executable reproduction source. See each report for conventions and scope.

## Contents

- `scripts/`: full scalar-response scan, source projection, metric tensor/contact Ward check, continuum spectral check.
- `experiments/`: calculation reports and numerical results.
- [RESEARCH_STATUS.md](RESEARCH_STATUS.md): verified checks, assumptions, unresolved issues, next work.
- [docs/POSSIBILITY_CLOUD_ORIGINAL.md](docs/POSSIBILITY_CLOUD_ORIGINAL.md): earlier qualitative Possibility Cloud proposal, preserved verbatim. Its claims are hypotheses, not established conclusions of the current calculations.

Current numerical work concerns a free, leading-N, auxiliary-metric scalar determinant. Equivalence to constrained CEV is not established here. Passing numerical identities does not prove physical unitarity, UV completion, experimental validity, novelty, or unification.

## November 1 field and dimension follow-up

[Latest discussion, reports, and computation archive links](bots/gpt/research_batches/2026-11-01/README.md). The field model is a separate exploratory line from the CEV calculations. Its best tested configuration is not a certified full equilibrium. Raw-file transfer coverage is explicitly documented in the batch.
