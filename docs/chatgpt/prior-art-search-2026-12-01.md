# PHY-61: prior-art and novelty search for paper v5.7

Date: 2026-12-01 (America/Chicago). Paper: `docs/paper/release_time_bounds.tex` v5.7
("Causality and absolute photoionization bounds on a universal photoemission release time").
The paper was NOT edited. This note is a search record plus judgement, not a proof of absence.

## 0. How the search was done, and its limits

Legal sources only: arXiv HTML listing search, OpenAlex, Crossref, PubMed/PMC, publisher abstract
pages (nature.com), Google-Scholar-style web search. No Sci-Hub or mirrors.

Limits (be honest about these):
- arXiv export API returned 403 from the box. arXiv listing search is AND-matching and weak, so
  multi-word queries often return nothing. Semantic Scholar returned 429 (rate limit).
- The Ossiander thesis/PDF on mediaTUM is behind an Anubis bot check. I did NOT bypass it.
- Most items below were read at **abstract level only** (listed in section 8).
- "Not found" means "not found by these tools". It is not a guarantee. Section 9 lists what to
  check by hand before claiming novelty in print.

Verdict scale: **new** / **partly new** / **already done**.

## 1. Claim 1: zeptosecond bound on a universal release delay from absolute cross-section, attenuation, gas-monitor or detector-yield data, with a minimum-phase kernel giving |H|^2 suppression

Verdict: **new** (within the limits above). The idea that a causal finite-response kernel must show up as
amplitude suppression in energy-domain data is textbook linear-response logic. What is new is the
application, the specific data (XERT/XCOM/FFAST, gas-monitor, Scholze), and the numbers.

| Closest work | Link | Overlap |
|---|---|---|
| Lawrence & Beams, "The Element of Time in the Photoelectric Effect", Phys. Rev. 32, 478 (1928) | doi:10.1103/PhysRev.32.478 | Oldest upper bound on photoemission lag (ns scale, direct time-domain). Same question, 8-9 orders of magnitude weaker, no spectral argument. Body not read. |
| Ossiander et al., "Absolute timing of the photoelectric effect", Nature 561, 374 (2018) | doi:10.1038/s41586-018-0503-6 | Absolute timing against light-pulse arrival. Adsorbate atoms act as "instantaneous" emitters, W core timing matches semiclassical modelling. Attosecond-class resolution, time-domain, soft XUV (about 100 eV). No cross-section argument. |
| Ossiander et al., "Attosecond correlation dynamics", Nat. Phys. 13, 280 (2017) | doi:10.1038/nphys3941 | Claims the absolute zero of time in He photoemission to better than 1/25 a.u. (about 1 as), anchored to ab initio theory. Closest to a numerical bound on a universal offset, but theory-anchored and not model-independent. |
| Grundmann et al., "Zeptosecond birth time delay in molecular photoionization", Science 370, 339 (2020) | doi:10.1126/science.abb9318 | The only zs-level photoemission timing. It measures the photon-travel delay between the two H2 centres, not a universal release delay. Shows zs scales are accessible. |
| Schultze et al., "Delay in photoemission", Science 328, 1658 (2010); Klünder et al., PRL 106, 143002 (2011) | doi:10.1126/science.1189401, doi:10.1103/PhysRevLett.106.143002 | Establish the "instantaneous" assumption that is implicitly used in all later delay work. No test of it. |

I found no paper using attenuation or cross-section data (XCOM, FFAST, XERT) or a gas-monitor yield to
bound a release delay.

Caveat: the bound is as strong as the assumed kernel family (minimum-phase, |H|<=1). Prior work did not
make this assumption, so it is not a like-for-like comparison with Ossiander's attosecond figures. Those
probe a delay at tens of eV. This paper probes the keV region.

## 2. Claim 2: TRK sum rule + Kramers-Kronig + measured f1 to constrain the kernel

Verdict: **new as an application. The tools are already done** (standard).

| Closest work | Link | Overlap |
|---|---|---|
| Altarelli, Dexter, Nussenzveig, Smith, "Superconvergence and sum rules for the optical constants", PRB 6, 4502 (1972) | doi:10.1103/PhysRevB.6.4502 | The standard source for TRK/f-sum plus KK superconvergence relations. Not cited in the paper. Used for the optical constants, not for a time kernel. |
| Toll, "Causality and the dispersion relation: logical foundations", Phys. Rev. 104, 1760 (1956) | doi:10.1103/PhysRev.104.1760 | Causality is equivalent to the dispersion relation. This is the formal base for the paper's kernel argument. Not cited. |
| Nussenzveig, "Time delay in quantum scattering", PRD 6, 1534 (1972); de Carvalho & Nussenzveig, "Time delay", Phys. Rep. 364, 83 (2002) | doi:10.1103/PhysRevD.6.1534 (Phys. Rep. DOI not verified here) | Causality, dispersion and delay for scattering. They are the classical home of "causality bounds on delays". Wigner 1955 is already cited. |
| Smith, "Lifetime matrix in collision theory", Phys. Rev. 118, 349 (1960) | doi:10.1103/PhysRev.118.349 | Defines the Wigner-Smith delay. Ossiander 2017 cites it. |
| Henke, Gullikson, Davis (1993) | already in refs.bib | KK-derived f1 from f2. The paper already uses it. |

I found no paper that uses TRK + KK + measured f1 to constrain a time-domain release kernel.
The link "|H|<=1 removes oscillator strength, so compensation must come from outside the kernel" is not in
anything I found. Check it by hand against Nussenzveig's book (not read).

## 3. Claim 3: all-pass (phase-only) universal delay and its identifiability in RABBITT/streaking

Verdict: **partly new / partly already done.** That relative measurements cannot see a common offset is
well known. The paper's framing "invisible to a purely relative measurement" is true for RABBITT and streaking
as such. But absolute references exist, and the paper must cite them and say why they do not close the gap.

| Closest work | Link | Overlap |
|---|---|---|
| Ossiander 2017 (above) | doi:10.1038/nphys3941 | Explicitly claims the absolute zero of time in the photoelectric effect to < 1/25 a.u. This conflicts directly with "invisible", unless the answer is "only with theory input that assumes no universal delay". The abstract says "sub-attosecond agreement with ab initio modelling", so the anchor is theory. The full text was not read. **Must be read.** |
| Ossiander 2018 (above) | doi:10.1038/s41586-018-0503-6 | The "atomic chronoscope" references all timings to light-pulse arrival. A genuinely absolute reference, but it relies on the pulse arrival-time calibration and a model. |
| Grundmann 2020 (above) | doi:10.1126/science.abb9318 | Uses two-centre interference as an internal clock (a geometric reference). Gives a birth-time difference, not a universal offset. |
| Torlina et al., "Interpreting attoclock measurements of tunnelling times", Nat. Phys. 11, 503 (2015); Eckle 2008; Landsman 2014; Camus 2017 | arXiv:1402.5620, doi:10.1038/nphys3340; doi:10.1126/science.1163439; doi:10.1364/OPTICA.1.000343; doi:10.1103/PhysRevLett.119.023201 | The attoclock's absolute zero depends on theory (Coulomb corrections). The debate is exactly about which zero is right. Kheifets (arXiv:1910.08891) argues for zero tunnelling time. Same identifiability problem in strong-field form. |
| Locher et al., arXiv:1403.5449 (Optica 2015); Gallmann et al., Struct. Dyn. 4, 061502 (2017) | doi:10.1063/1.4997175 | Photoemission delays from surfaces are measured relative to a gas reference. The review (open access, PMC5732014) defines delay parameters and notes the relative nature. |
| Pazourek et al., RMP 87, 765 (2015); Dahlström et al., J. Phys. B 45, 183001 (2012); Nagele et al. 2011; Maquet et al. 2014 | doi:10.1103/RevModPhys.87.765; doi:10.1088/0953-4075/45/18/183001; doi:10.1088/0953-4075/44/8/081001; doi:10.1088/0953-4075/47/20/204004 | Reviews of what the measured delay is (Wigner + CC delay) and how it is extracted. Pazourek and Dahlström 2013 are already cited. Dahlström 2012, Nagele 2011 and Maquet 2014 are not. |

I found no paper that treats a phase-only universal delay as a named object and then asks about its
identifiability. The explicit "all-pass" formulation looks new. The underlying observation (a common offset
cancels in differences) is trivial and surely implicit in several of the above.

## 4. Claim 4: Friedrichs/Fano-Anderson model for release delay, its exclusion by hydrogen spectroscopy, the renormalized contact + Coulomb treatment, and electronic vs muonic r_p

Verdict: **partly new**. Model ingredients are all standard. The mapping to a release-delay mode and the
quantitative exclusion look new. The electronic-vs-muonic logic and the "short-range new electron force"
constraint exist in the new-physics literature; the paper must credit it.

| Closest work | Link | Overlap |
|---|---|---|
| Friedrichs 1948, doi:10.1002/cpa.3160010404; Fano 1961, doi:10.1103/PhysRev.124.1866; Anderson 1961, doi:10.1103/PhysRev.124.41 | (as listed) | The model class itself. Fano is the standard for resonance-induced photoemission phase/delay. Not cited in the paper. |
| Gruson et al., "Attosecond dynamics through a Fano resonance: monitoring the birth of a photoelectron", Science 354, 734 (2016) | arXiv:1903.11698, doi:10.1126/science.aah5188 | Fano/autoionisation build-up timed experimentally. Delay from a discrete state coupled to a continuum, but resonant and real, not a universal non-resonant release mode. Also Argenti et al., PRA 95, 043426 (2017), doi:10.1103/PhysRevA.95.043426; Sabbar et al. PRL 115, 133001. |
| Phillips, Beane, Cohen (hep-th/9706070); Kong & Ravndal (1999) | arXiv:hep-th/9706070 | Renormalized delta + Coulomb treatment (the log counterterm). Both are already cited. The technique is established. Not new. |
| Karshenboim, PRL 104, 220406 (2010); Jaeckel & Roy, PRD 82, 125020 (2010) | arXiv:1005.4859; arXiv:1008.3536 | Hydrogen/simple-atom constraints on new short-range electron interactions. Same experimental logic (an anomalous s-level shift scaling with |psi(0)|^2). |
| Barger et al., PRL 106, 153001 (2011); Tucker-Smith & Yavin, PRD 83, 101702 (2011); Batell, McKeen, Pospelov, PRL 107, 011803 (2011); Carlson-Freid arXiv:1506.06631; Liu-McKeen-Miller arXiv:1605.04612 | arXiv:1011.3519; arXiv:1011.4922; arXiv:1103.0721 | The electronic-vs-muonic r_p comparison used to constrain (or motivate) lepton-specific forces. They are mostly muon-specific. The paper inverts the logic to an electron-specific contact term. |
| Delaunay, Ozeri, Perez, Soreq, PRD 96, 093001 (2017); Carlson, Prog. Part. Nucl. Phys. 82, 59 (2015); Gao & Vanderhaeghen, RMP 94, 015002 (2022) | doi:10.1103/PhysRevD.96.093001; arXiv:1502.05314; arXiv:2105.00571 | Atomic precision-frontier constraints and the standard reviews of the r_p puzzle. The paper's r_p inputs (Antognini 2013, Grinin 2020) are already cited. |

I found no paper using a Friedrichs/Fano-Anderson mode as a model of electron release delay.
That a contact shift mimics the proton-size term (it goes as |psi_ns(0)|^2) is textbook and is the reason
the old new-physics papers could use r_p at all. The new part is the specific bound on the mode's coupling.
Caveat: the paper's bound should be compared with the e-p contact limits from high-energy e-p scattering and
the Karshenboim/Jaeckel-Roy-type limits. I did not do that comparison.

## 5. Claim 5: existing "finite photoemission time" or "ionization time" hypotheses tested against cross sections

Verdict: **partly done (upper-bound-type) / the cross-section test is new.**

| Closest work | Link | Overlap |
|---|---|---|
| Lawrence & Beams 1928 | doi:10.1103/PhysRev.32.478 | Direct test of a finite emission time, upper limit. |
| Ossiander 2017 / 2018 | doi:10.1038/nphys3941; doi:10.1038/s41586-018-0503-6 | Absolute timing, adsorbates are "instantaneous". |
| Eckle 2008; Torlina 2015; Camus 2017; Kheifets 2019 (arXiv:1910.08891) | see Claim 3 | The tunnelling-time / zero-tunnelling-time debate is the closest live "finite ionization time" hypothesis. It is tested in the time domain, not against cross sections. |
| Trabert et al., arXiv:2005.09584 (H2 tunnel ionization, Wigner delay and birth position) | arXiv:2005.09584 | Delay attributed to the electron's birth position. A spatial rather than a universal explanation. |

I found no "chronon"-type or finite-release-time hypothesis tested against X-ray cross sections.
OpenAlex also returned some fringe photon-absorption time-lag papers (Roychoudhuri). I judged them
irrelevant and did not read them.

## 6. Overall assessment of novelty

Genuinely new, as far as this search can tell:
1. Using absolute X-ray attenuation and cross-section data and detector/gas-monitor yield to bound a universal
   release delay (zs scale), together with the explicit |H|^2 suppression argument.
2. Using TRK and KK with measured f1 to show the kernel cannot be hidden by compensation.
3. Showing that the prediction of a Friedrichs/Fano-Anderson release mode is excluded by electronic hydrogen
   spectroscopy versus muonic r_p (the new part is the application and the numbers).

Not new, and to be credited rather than claimed: the KK and sum-rule machinery; Wigner/Smith delay and
causality; the renormalized contact + Coulomb method; the r_p lepton-comparison logic; the statement that
relative measurements cancel a common offset.

Real exposure points:
- **Ossiander 2017/2018 claim absolute timing.** The paper says a universal delay "would be invisible to a
  purely relative measurement" (about line 56, citing Ossiander2017, Sainadh2019, Driver2024) and that helium
  direct vs shake-up cancels it (about line 182). It needs a sentence stating what the absolute references
  assume (theory input, pulse-arrival calibration) and why they cannot bound an all-pass offset
  independently. A referee will raise this. I could not read the full text, so I do not know whether the
  authors address a hypothetical universal offset.
- The zs bounds assume a minimum-phase kernel with |H|<=1. A non-minimum-phase or gain kernel is not
  covered, so "universal bound" should be worded as "within this kernel class".
- The e-p contact comparison with other limits is missing (see Claim 4 caveat).

## 7. arXiv category

Primary **physics.atom-ph** (Atomic Physics). It covers photoionization, attosecond delays and hydrogen
spectroscopy. Reasonable cross-lists: **physics.optics** (X-ray optics, KK, refractive index) and
**quant-ph** (causality and kernel arguments). `hep-ph` is not warranted unless the r_p section is
expanded. I did not check Dan's arXiv endorsement status for physics.atom-ph. That is something to check
before any submission, and nothing here was submitted.

## 8. Missing citations (candidates; not applied)

Strongly recommended:
- Ossiander 2018 (Nature 561, 374), doi:10.1038/s41586-018-0503-6.
- Schultze 2010 (Science 328, 1658), doi:10.1126/science.1189401, and Klünder 2011, doi:10.1103/PhysRevLett.106.143002.
- Altarelli et al. 1972 (PRB 6, 4502), doi:10.1103/PhysRevB.6.4502.
- Toll 1956, doi:10.1103/PhysRev.104.1760. Smith 1960, doi:10.1103/PhysRev.118.349. Nussenzveig 1972,
  doi:10.1103/PhysRevD.6.1534. de Carvalho & Nussenzveig, Phys. Rep. 364, 83 (2002) (check DOI).
- Fano 1961, doi:10.1103/PhysRev.124.1866. Friedrichs 1948, doi:10.1002/cpa.3160010404. Anderson 1961,
  doi:10.1103/PhysRev.124.41.
- Gruson 2016, doi:10.1126/science.aah5188 (arXiv:1903.11698). Argenti 2017, doi:10.1103/PhysRevA.95.043426.
- Karshenboim 2010 (arXiv:1005.4859), Jaeckel & Roy 2010 (arXiv:1008.3536), Delaunay et al. 2017
  (doi:10.1103/PhysRevD.96.093001), and one of Carlson 2015 (arXiv:1502.05314) / Gao & Vanderhaeghen 2022
  (arXiv:2105.00571).

Useful:
- Lawrence & Beams 1928, doi:10.1103/PhysRev.32.478 (historical bound).
- Gallmann et al. 2017 (doi:10.1063/1.4997175), Dahlström 2012 (doi:10.1088/0953-4075/45/18/183001),
  Nagele 2011 (doi:10.1088/0953-4075/44/8/081001), Maquet 2014 (doi:10.1088/0953-4075/47/20/204004).
- Torlina 2015 (arXiv:1402.5620) and Kheifets 2019 (arXiv:1910.08891) for the attoclock-zero identifiability analogy.
- Batell-McKeen-Pospelov 2011 (arXiv:1103.0721), Barger 2011 (arXiv:1011.3519), Tucker-Smith & Yavin 2011
  (arXiv:1011.4922) for the electron-vs-muon logic.

## 9. Access level and what to check by hand

Read at abstract level only (nothing beyond that was read): Ossiander 2017 (also its reference list),
Ossiander 2018 (also its reference list), Locher 2015, Gruson 2016, Gallmann 2017 (PubMed abstract; the paper is
open on PMC5732014 but I did not read it), Torlina 2015, Kheifets 2019, Trabert 2020, Grundmann 2020,
Karshenboim 2010, Jaeckel & Roy 2010, Barger 2011, Tucker-Smith & Yavin 2011, Batell et al. 2011, Carlson 2015,
Gao & Vanderhaeghen 2022, Delaunay 2017, Phillips-Beane-Cohen 1998.

Not read at all (cited from bibliographic records only): Lawrence & Beams 1928 (the ns figure comes
from secondary snippets), Altarelli 1972, Toll 1956, Smith 1960, Nussenzveig 1972, de Carvalho & Nussenzveig 2002,
Fano 1961, Friedrichs 1948, Anderson 1961, Eckle 2008, Landsman 2014, Camus 2017, Dahlström 2012, Nagele 2011,
Maquet 2014.

Could not access: the Ossiander thesis and PDF on mediaTUM (bot check, not bypassed). The arXiv API (403),
and Semantic Scholar (429).

Check by hand before publishing a novelty claim: (a) the Ossiander 2017/2018 full text on whether a universal
offset is addressed; (b) Google Scholar for "photoemission" + "Kramers-Kronig" + "time delay bound";
(c) the high-energy e-p contact-interaction limits against the paper's lambda; (d) Frugiuele/Peset-type EFT
work on short-range electron interactions in hydrogen (I could not locate it with these tools); (e) the
Nussenzveig book on causality + sum rules.
