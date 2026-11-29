# ChatGPT Physics research index

**Conversation date range** 2025-03-30 to 2026-11-29 (recovered records)

**UNVERIFIED** This index catalogs the recovered Hopfion capture rule, field-stability and induced-gravity research. **ASSUMED** The original hypotheses remain working premises where the archive treated them as such. **UNVERIFIED** Missing conversation dates, provisional claims and incomplete citation locations remain open.

## Latest checkpoint — November 29, 2026

- [Large-F isolation scaling and the variational decision point](large-F-isolation-scaling-2026-11-29.md) — **DERIVED** Independent product and mean-field soft penalty both face a logarithmic energy-density barrier to drive isolation to zero at fixed O(1) mean degree. Soft-correction series known through O(ε⁸). F=4 exact soft-penalty trade-off quantified. No construction yet meets α=O(1), e ≤ e_product + o(1), and p_isol → 0 simultaneously. Decision point: decisive large-F construction or no-go obstruction.
- [Correlated and entangled trial states for normalized flips](correlated-entangled-trial-exploration-2026-11-29.md) — **DERIVED** Independent product remains strongest explicit upper bound among product and simple entangled constructions; expander/regular superpositions suppress single-edge coherence; soft-correction and stabilizer routes explored.
- [Normalized flips: first verdict](normalized-flips-first-verdict-2026-11-28.md) — **DERIVED** Bounded ground-state mean degree, extensive lowering below bare fragments, and vanishing bare-fragment weight. Independent sparse links still leave isolated pieces.
- [Fixed-flip thermodynamic obstruction](fixed-flip-thermodynamic-obstruction-2026-11-28.md) — **DERIVED** Matching bounds give energy proportional to $-N^{5/3}$ and mean degree proportional to $N^{1/3}$ at fixed flip strength. **ASSUMED** The subsequently authorized family uses $t_N=\tau/\sqrt{N-1}$.

**Next calculation:** Force the binary — either a controlled large-F trial state with α=O(1), vanishing isolation and energy density competitive with the independent product, or a no-go showing that any such state lies a fixed positive distance above the product bound. No connected three-dimensional phase, spin-two sector, gravitational constraint algebra, or Einstein limit is established.

The November 27–29 reports below are archived checkpoints in their original form. Statements about pending tasks, repository writes, and checks describe their original runs; later checkpoints supersede earlier open dependencies.

### Added checkpoint archive

- [Large-F isolation scaling and the variational decision point](large-F-isolation-scaling-2026-11-29.md)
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

See archive list above and prior INDEX versions for the full November 27 set.

## Claim labels

- `CITED` identifies claims naming their paper or reference source.
- **DERIVED** identifies calculations conditional on their stated inputs.
- **ASSUMED** identifies model premises carried forward from prior checkpoints.
- **UNVERIFIED** identifies open claims or results not yet confirmed by independent calculation.
