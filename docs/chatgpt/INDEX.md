# ChatGPT Physics research index

**Conversation date range** 2025-03-30 to 2026-11-29 (recovered records)

**UNVERIFIED** This index catalogs the recovered Hopfion capture rule, field-stability and induced-gravity research. **ASSUMED** The original hypotheses remain working premises where the archive treated them as such. **UNVERIFIED** Missing conversation dates, provisional claims and incomplete citation locations remain open.

## Latest checkpoint — November 29, 2026

- [Correlated and entangled trial states for normalized flips](correlated-entangled-trial-exploration-2026-11-29.md) — **DERIVED** Independent product remains strongest explicit upper bound; soft-correction series through O(ε⁴); expander/regular superpositions suppress single-edge coherence; backbone and projection routes trade isolation for higher energy or vanishing flip density. Coupled-cluster, DMRG and algebraic quantum-expander routes identified but not yet quantitatively realised. Correlated ground-state connectivity remains **UNVERIFIED**.
- [Normalized flips: first verdict](normalized-flips-first-verdict-2026-11-28.md) — **DERIVED** Bounded ground-state mean degree, extensive lowering below bare fragments, and vanishing bare-fragment weight. Independent sparse links still leave isolated pieces.
- [Fixed-flip thermodynamic obstruction](fixed-flip-thermodynamic-obstruction-2026-11-28.md) — **DERIVED** Matching bounds give energy proportional to $-N^{5/3}$ and mean degree proportional to $N^{1/3}$ at fixed flip strength. **ASSUMED** The subsequently authorized family uses $t_N=\tau/\sqrt{N-1}$.
- [Global degree-sensitive bound](global-degree-bound-2026-11-28.md) — **DERIVED** Fragment vacua are global zero-flip minimizers under explicit sufficient penalty conditions, including the unit-parameter example.

**Next calculation:** small-F DMRG or exact inter-edge qubit diagonalisation for the energy–isolation Pareto front; local-doubles variational CC; or a shallow algebraic-quantum-expander circuit trial on F=4–6. No connected three-dimensional phase, spin-two sector, gravitational constraint algebra, or Einstein limit is established.

The November 27–29 reports below are archived checkpoints in their original form. Statements about pending tasks, repository writes, and checks describe their original runs; later checkpoints supersede earlier open dependencies.

### Added checkpoint archive

- [Correlated and entangled trial states for normalized flips](correlated-entangled-trial-exploration-2026-11-29.md)
- [Candidate 0: a release channel derived from the field action](candidate0-derived-release-channel-2026-11-27.md)
- [Candidate 0: phase waves around a retained texture](candidate0-phase-radiation-checkpoint-2026-11-27.md)
- [Playing with emergent clocks, transverse geometry and knots](clock-tensor-knot-toys-2026-11-27.md)
- [Bounded emergence test: finite penalty and matter preservation](constraint-emergence-bounded-verdict-2026-11-27.md)
- [Do-si-do: targeted prior-work and distinguishability audit](do-si-do-prior-work-audit-2026-11-27.md)
- [Exponential-clock domain: a successful fixed-resolution construction](exponential-clock-domain-progress-2026-11-27.md)
- [Fixed all-edge flips: thermodynamic obstruction and exact leading scaling](fixed-flip-thermodynamic-obstruction-2026-11-28.md)
- [Fragment vacuum: one-flip gaps with matter](fragment-matter-gap-checkpoint-2026-11-28.md)
- [Global degree-sensitive fragmentation bound](global-degree-bound-2026-11-28.md)
- [Graph-flip perturbation: geometry selection remains unsuccessful](graph-flip-selection-2026-11-28.md)
- [Exact second-order fragmentation bound for Candidate A](graph-fragmentation-bound-2026-11-28.md)
- [Correct edge-flip resolvent with scalar matter](graph-matter-flip-resolvent-2026-11-28.md)
- [Gravitational clock transfer: ordered spectral-tail criterion](gravitational-transfer-verdict-2026-11-28.md)
- [Interacting clocks, a local mediator, and particle-release timing](interacting-clocks-and-local-mediator-2026-11-27.md)
- [Metric sources: matching beyond the two-point response](metric-source-matching-2026-11-27.md)
- [Explicit microscopic candidates: first discriminating screen](microscopic-candidates-first-screen-2026-11-27.md)
- [Multi-flip isolation: exact gap within the bipartite regular sector](multiflip-bipartite-gap-2026-11-28.md)
- [Noncommuting exponential clocks: exact common-domain thresholds](noncommuting-clock-domain-threshold-2026-11-28.md)
- [Nonlinear metric matching and the model-definition boundary](nonlinear-metric-and-model-boundary-2026-11-27.md)
- [Normalized flips: bounded coordination, extensive dressing, and a connectivity limit](normalized-flips-first-verdict-2026-11-28.md)
- [Finite relational clock candidate](relational-clock-candidate-2026-11-27.md)
- [Scalar obstruction and the missing tensor constraint](scalar-obstruction-and-tensor-constraint-2026-11-27.md)
- [Scalar vacuum does not rescue bipartite geometry selection](scalar-vacuum-fragmentation-2026-11-28.md)
- [Tensor spectrum and the existing metric-constraint route](tensor-spectrum-and-metric-constraint-2026-11-27.md)
- [Scalar fragmentation theorem without bipartiteness](trianglefree-scalar-bound-2026-11-28.md)
- [Weighted shear, partial-cone clocks, and the sharp-edge obstruction](weighted-shear-and-edge-obstruction-2026-11-27.md)
- [X17 continuation: consistent currents and a microscopic release baseline](x17-current-and-release-checkpoint-2026-11-27.md)
- [X17 versus finite release and a fifth dimension](x17-release-and-5d-audit-2026-11-27.md)

### Reproducible checks

- [Global graph bound](physics/check_global_bound.py)
- [Fixed-flip scaling](physics/check_flip_scaling.py)
- [Normalized sparse links](physics/check_normalized_links.py)

Run from `docs/chatgpt/` with Python, NumPy and SciPy. Earlier check scripts retain their original relative directory structure under `outputs/`; their historical numerical results have not been rerun in this synchronization.

## Previous checkpoints — November 27, 2026

- [Clock-domain audit](clock-domain-audit-2026-11-27.md) — **DERIVED** Resolvent recovery criterion, counterexamples to a general domain argument, and conditional dependency map; 235 numerical assertions previously passed.
- [Positive-shear domain follow-up](positive-shear-domain-followup-2026-11-27.md) — **DERIVED** A free null-mode benchmark has a vacuum-term obstruction; subtraction supplies a dense domain in that benchmark, with 38 numerical assertions previously passed. **UNVERIFIED** A dense domain or counterexample for the full nonlinear gravitational clock remains open.

These additions audit Chandrasekaran, arXiv:2611.34924v1; they do not establish a solution to quantum gravity or microscopic emergence. Both reports include their reproducible Python checks. Counts record the original local runs, not new runs during this repository update.

## Topics

(See previous version for the full topics list; unchanged.)

## Source limits

- **UNVERIFIED** The export draws on the Physics checkpoint files, the local experiment reports, the master document and recovered conversation excerpts.
- **UNVERIFIED** Full historical coverage could not be established. A source block can contain older values later corrected by a linked checkpoint. Code blocks retain original executable notation. Standalone source equations are converted where the syntax is recoverable, with executable source notation retained inside code blocks.
- **UNVERIFIED** Original external reviews, citations without exact paper locations and numerical checks carried forward from the archive retain their source caveats.

## Claim labels

- `CITED` identifies claims on lines naming their paper, book, article or reference source. Known equation locations are retained; missing locations read “eq./page UNVERIFIED”.
- **DERIVED** identifies calculations conditional on their stated inputs. Archived numerical checks are historical reports, not newly rerun physics tests.
- **ASSUMED** identifies model premises carried forward from prior checkpoints.
- **UNVERIFIED** identifies open claims, missing locations, or results not yet confirmed by independent calculation.
