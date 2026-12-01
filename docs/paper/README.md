# Working paper: causality and absolute photoionization bounds on τ_c

**PHY-57** (1 December 2026; revised the same day). Author: Dan Wimberly (independent researcher, San Antonio, Texas).

- Source: [`release_time_bounds.tex`](release_time_bounds.tex), [`refs.bib`](refs.bib)
- Figures: [`figures/`](figures/)
- Compiled PDF: [`release_time_bounds.pdf`](release_time_bounds.pdf) (letter; this revision is 9 pages)

This is a working paper, not a journal or arXiv submission. Every numerical claim is taken from the committed 30 November and 1 December 2026 analyses in this repository, or from sources cited with DOI or arXiv id.

The same-day revision corrects a sign-convention inconsistency in the first draft (commit `af3a1fe`): one convention (time factor e^{−iEt/ħ}, causal ⇒ analytic in the upper half-plane, τ_g = +ħ ∂φ/∂E) is used throughout, the causal all-pass is restated as a delay, the 0.35–0.9 as interval is restated as a motivating range rather than a window, the incoherent branch is restated as a global clock offset, and the Margolus–Levitin thresholds are reported using the photon energy. Magnitudes were unchanged.

## Compile

Tectonic 0.17 (or a current TeX Live with `biblatex`) is sufficient:

```bash
tectonic release_time_bounds.tex
```

or `./compile.sh`.
