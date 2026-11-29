# ChatGPT Physics research index

**Conversation date range** 2025-03-30 to 2026-11-29 (recovered records)

**UNVERIFIED** This index catalogs the recovered Hopfion capture rule, field-stability and induced-gravity research. **ASSUMED** The original hypotheses remain working premises where the archive treated them as such. **UNVERIFIED** Missing conversation dates, provisional claims and incomplete citation locations remain open.

## Latest checkpoint — November 29, 2026

- [Isolation no-go with arbitrary scalars and fixed interiors](scalar-relaxed-isolation-nogo-2026-11-29.md) — **DERIVED** At unit parameters and W>=0, arbitrary graph-dependent scalar states and graph–scalar entanglement obey a positive isolation-energy gap with fixed interiors: p_isol tending to zero implies liminf(e-e_product)>=2/14175. One 454-by-454 algebraic matrix and 454 exact rational row inequalities certify the star bound. **UNVERIFIED** Interior relaxation and other parameters remain open.

- [Isolation no-go in the fixed-interior, fixed-scalar sector](isolation-nogo-fixed-sector-2026-11-29.md) — **DERIVED** At unit parameters, every state with fixed $K_{6,6}$ interiors and fixed fragment scalar vacuum satisfies $e-e_{\rm product}\ge271/45360+(23/120)p_{\rm isol}-\sqrt{p_{\rm isol}(1-p_{\rm isol})}/\sqrt{12}$. Hence $p_{\rm isol}\to0$ implies $\liminf(e-e_{\rm product})\ge0.005974\ldots$. Construction (A) is ruled out inside this sector. The new checkpoint above removes the fixed-scalar restriction; interior relaxation remains open.
- [Large-F isolation scaling and the variational decision point](large-F-isolation-scaling-2026-11-29.md) — **DERIVED** Logarithmic barrier for product and mean-field soft penalty; soft-correction series through $O(\varepsilon^8)$; F=4 exact trade-off. Binary decision point formulated.
- [Correlated and entangled trial states for normalized flips](correlated-entangled-trial-exploration-2026-11-29.md) — Independent product strongest explicit upper bound among simple entangled constructions; expander and stabilizer routes examined.
- [Normalized flips: first verdict](normalized-flips-first-verdict-2026-11-28.md) — Bounded mean degree, extensive lowering, vanishing bare-fragment weight; residual isolation under independent links.

**Next calculation:** Quantify the effect of relaxing fragment interiors. **DERIVED** The fixed-interior no-go now permits arbitrary scalar relaxation and graph–scalar entanglement at unit parameters. Exact verification uses one 454-by-454 matrix with 454 row checks; independent second-system verification remains **UNVERIFIED**. No spin-two sector, constraint algebra, emergent dimension or Einstein limit is established.

### Added checkpoint archive

- [Isolation no-go with arbitrary scalars and fixed interiors](scalar-relaxed-isolation-nogo-2026-11-29.md)

- [Isolation no-go in the fixed-interior, fixed-scalar sector](isolation-nogo-fixed-sector-2026-11-29.md)
- [Large-F isolation scaling and the variational decision point](large-F-isolation-scaling-2026-11-29.md)
- [Correlated and entangled trial states for normalized flips](correlated-entangled-trial-exploration-2026-11-29.md)
- [Normalized flips: first verdict](normalized-flips-first-verdict-2026-11-28.md)
- [Fixed-flip thermodynamic obstruction](fixed-flip-thermodynamic-obstruction-2026-11-28.md)
- [Global degree-sensitive bound](global-degree-bound-2026-11-28.md)

(Full archive list retained in repository history.)

### Reproducible checks

- [Exact scalar-relaxed star verifier](physics/verify_scalar_relaxed.mjs) and [integer witness](physics/scalar-relaxed-isolation-witness.json) — **DERIVED** 454 BigInt integer rows and 454 reduced-rational rows passed in the JavaScript tool runtime; Node CLI execution and independent second-CAS verification remain **UNVERIFIED**.

- [Global graph bound](physics/check_global_bound.py)
- [Fixed-flip scaling](physics/check_flip_scaling.py)
- [Normalized sparse links](physics/check_normalized_links.py)

## Claim labels

- **DERIVED** — calculations conditional on stated inputs, including the present no-go.
- **ASSUMED** — model premises (unit parameters, fixed interiors, fixed scalar vacuum).
- **UNVERIFIED** — extension beyond the fixed sector; gravitational emergence claims.
