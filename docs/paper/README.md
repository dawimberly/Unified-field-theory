# Working paper: causality and absolute photoionization bounds on τ_c

**PHY-57**, working paper **v5.2**, 1 December 2026. Author: Dan Wimberly (independent researcher, San Antonio, Texas).

- Source: [`release_time_bounds.tex`](release_time_bounds.tex), [`refs.bib`](refs.bib)
- Figures: [`figures/`](figures/)
- Compiled PDF: [`release_time_bounds.pdf`](release_time_bounds.pdf) (letter; 10 pages)
- The title page carries the label **Working paper v5.2, 1 December 2026** and **Built from source commit ab2a2edb37959b8ab1733b724465e215915ae1cc**. That hash is the source commit (tex, bib, figures, and scripts); a PDF cannot contain the hash of the commit that adds it, so the commit that adds the PDF is the next one and its hash is not printed.

This is a working paper, not a journal or arXiv submission. Every numerical claim is taken from the committed 30 November and 1 December 2026 analyses in this repository, or from sources cited with DOI or arXiv id.

## Revision history

- **v1** (`af3a1fe`, 1 December 2026): first draft.
- **v2** (`3a96327`, 1 December 2026): one sign convention throughout; causal all-pass restated as a delay; 0.35–0.9 as restated as a motivating range; incoherent branch restated as a global clock offset; Margolus–Levitin thresholds reported using the photon energy. Magnitudes unchanged.
- **v3** (`ae4db44`, 1 December 2026): Wigner causality bound marked inapplicable to a delay; keV shape test quantified as theory-limited; Lorentzian vs E^{−1/2} discrimination; two-population deficit 2p−p² derived; abstract shortened; bibliographic notes cleaned.
- **v4** (`e909678`, 1 December 2026; PDF stamped in the follow-up commit): p in the two-population kernel identified as an amplitude weight (delayed flux ~p², not p); Δχ² = 9 sigma convention stated and matched to the script; “tens to hundreds of attoseconds” softened to match the citations; recommended slow line 50–100 eV; version label and source-commit stamp on the title page.
- **v5** (`4d94830`, 1 December 2026; PDF stamped in the follow-up commit): free-index A E^{−n} shape test uses the exact two-parameter 3σ threshold Δχ² = 11.83 (σ ≲ 62 zs), replacing the lenient Δχ² = 9 (71 zs, only ≈2.5σ at 2 dof); the one-parameter E^{−1/2} figure stays σ ≲ 90 zs; footnote on the all-pass's own fitted τ_c; title-page label reads “Built from source commit”; ω = E/ħ defined in the σ_t line of Sec. 3.2 (leading order 46.6 zs, exact 5% case 47.8 zs, quoted as 48 zs); errata-style narrative removed from Sec. 2 (the v1 draft mixed the opposite derivative with a kernel in the opposite half-plane convention, which flipped the sign of the all-pass; the form (1−ix)/(1+ix) used in v1 had a pole in the upper half-plane and was not causal in the paper's convention; magnitudes were unaffected); bibliography set in `\small` to keep 9 pages.
- **v5.1** (`4f0a1db`, 1 December 2026; PDF stamped in the follow-up commit): cosmetic. The σ ≲ 62 zs sentence and its footnote now sit together on one page (`needspace` before the free-index sentence); the slow-line sentence in Sec. 7 no longer asserts a near-edge, two-colour or mixed-gas scheme as available (“for example”; two-colour XFEL pulse pairs with angular streaking cited from Guo et al., Nat. Photon. 18, 691 (2024), DOI 10.1038/s41566-024-01419-w, verified this session; no scheme is demonstrated for a 50–100 eV line paired with a 9–13 keV line); the abstract states the 50–100 eV slow line. No numbers changed.
- **v5.2** (`ab2a2ed`, 1 December 2026; PDF stamped in the follow-up commit): revised after an external review of v5.1 by a GPT model (relayed by Dan); each claim was audited in [`gpt_review_v51_audit.py`](../chatgpt/physics/gpt_review_v51_audit.py). Changes: (i) Sec. 3.2 “any normalized positive kernel” bound qualified to kernels with all time scales ≪ ħ/E; two-spike counterexample (p = 0.001, T = 350 as: mean 0.35 as, SD 11.06 as, loss ≤ 0.40 %) added to Sec. 6; (ii) energy-variable caveat: bounds scale as 1/E′, motivating range excluded only for E′ ≳ 0.43 keV (0.35 as) or 0.17 keV (0.9 as) at 5 %, “only strengthens” kept only for E′ ≥ E_kin; (iii) Margolus–Levitin identification ⟨H−E₀⟩ = hν tagged assumed (isolated system, time-independent H) and the conclusion made conditional; (iv) 21 zs photodiode bound made conditional on the PTB calibration claim (Krumrey 2009) extending to 5 keV, documented-range figure ≈ 47 zs (Scholze 1998, 1.5 keV); abstract range now 47–113 zs; (v) attoclock 10.3 as called a 95 % sensitivity bound under an assumed direct transfer to the laser-referenced offset, in the abstract and body; (vi) one-liners: |H| = 1 forces σ_t = 0 and the all-pass impulse response; lossless one-port realization of the all-pass; oscillating, possibly negative delay of the two-spike kernel (attoclock “advance” argument limited to delay-type kernels); identifiability d_atomic + d_universal with multi-atom/shell comparisons at fixed E as a handle. No result or number from v5.1 changed except the abstract's lower bound 21 → 47 zs. 10 pages.

## Compile

Tectonic 0.17 (or a current TeX Live with `biblatex`) is sufficient:

```bash
tectonic release_time_bounds.tex
```

or `./compile.sh`.
