# Working paper: causality and absolute photoionization bounds on τ_c

**PHY-57**, working paper **v4**, 1 December 2026. Author: Dan Wimberly (independent researcher, San Antonio, Texas).

- Source: [`release_time_bounds.tex`](release_time_bounds.tex), [`refs.bib`](refs.bib)
- Figures: [`figures/`](figures/)
- Compiled PDF: [`release_time_bounds.pdf`](release_time_bounds.pdf) (letter; 9 pages)
- The title page carries the label **Working paper v4, 1 December 2026** and **Source commit e9096782b2b72838f4a74411609f0cf543221c3b** (the commit that contains this source tree: tex, bib, figures, and scripts). A follow-up commit stamps that hash into the PDF.

This is a working paper, not a journal or arXiv submission. Every numerical claim is taken from the committed 30 November and 1 December 2026 analyses in this repository, or from sources cited with DOI or arXiv id.

## Revision history

- **v1** (`af3a1fe`, 1 December 2026): first draft.
- **v2** (`3a96327`, 1 December 2026): one sign convention throughout; causal all-pass restated as a delay; 0.35–0.9 as restated as a motivating range; incoherent branch restated as a global clock offset; Margolus–Levitin thresholds reported using the photon energy. Magnitudes unchanged.
- **v3** (`ae4db44`, 1 December 2026): Wigner causality bound marked inapplicable to a delay; keV shape test quantified as theory-limited; Lorentzian vs E^{−1/2} discrimination; two-population deficit 2p−p² derived; abstract shortened; bibliographic notes cleaned.
- **v4** (`e909678`, 1 December 2026; PDF stamped in the follow-up commit): p in the two-population kernel identified as an amplitude weight (delayed flux ~p², not p); Δχ² = 9 sigma convention stated and matched to the script; “tens to hundreds of attoseconds” softened to match the citations; recommended slow line 50–100 eV; version label and source-commit stamp on the title page.

## Compile

Tectonic 0.17 (or a current TeX Live with `biblatex`) is sufficient:

```bash
tectonic release_time_bounds.tex
```

or `./compile.sh`.
