# Chronon–graviton pairing: polarization content and detector geometry

**Date** 2026-11-30 (America/Chicago). **Status** proposal plus restricted checks. **Script** [`physics/check_gw_polarization_rank.py`](physics/check_gw_polarization_rank.py) (NumPy only, fixed seed, about 3 s).

Labels: **DERIVED** follows from stated inputs by algebra or the check script. **ASSUMED** is a modelling choice or reading of the idea. **CITED** is quoted from a source fetched on 2026-11-30, with its location. **UNVERIFIED** is not established here.

Nothing here establishes spin-2 emergence, a quantum-gravity result, a graviton pole or residue, gravitational constraint algebra, an emergent dimension or an Einstein limit.

## 0. The idea (ASSUMED)

Dan's proposal: the two properties of a gravitational wave come from pairing a time quantum (a "chronon", a minimum time step) with a graviton, instead of being the two transverse polarizations of one spin-2 wave. A second question: LIGO is an interferometer like the two-slit experiment, so would a "tic-tac-toe" grid of slits, or arms in many directions, reveal more?

The most testable form of this is the question of which polarization modes a chronon would add, and which detector geometries could see them.

## 1. Sources (CITED, all fetched 2026-11-30)

| # | Source | What is used | Location |
|---|---|---|---|
| S1 | Eardley, Lee & Lightman, *Phys. Rev. D* **8**, 3308 (1973), doi:10.1103/PhysRevD.8.3308 (APS abstract page; full text paywalled, not read) | "There are six possible modes of polarization, which can be completely resolved by feasible experiments." | Abstract |
| S2 | C. M. Will, "The Confrontation between General Relativity and Experiment", *Living Rev. Relativ.* 17 (2014) 4, arXiv:1403.7377 | Six-mode matrix $S^{jk}$; breathing and longitudinal definitions; massive-scalar longitudinal suppression; interferometer degeneracy; H/L alignment; Cassini $\omega>40{,}000$; $\zeta=1/(4+2\omega_0)$ | Sec. 7.2.2, Eq. (128), Fig. 10; Sec. 4.1.2 (Cassini); Table 6; Eq. (99) |
| S3 | Isi & Weinstein, arXiv:1710.03794 (LIGO-P1700276) | Polarization tensors and detector tensor; full b–l degeneracy; "five or more different orientations" needed | Eqs. (2)–(10); Sec. II B; Sec. IV |
| S4 | LIGO/Virgo, GW170814, *PRL* 119, 141101 (2017), arXiv:1709.09660 | Bayes factors >200 (tensor vs vector), >1000 (tensor vs scalar) | Sec. VII "Gravitational-wave polarizations", p. 141101-6 |
| S5 | LVK, GWTC-3 Tests of GR, arXiv:2112.06861 | Table IX (L=1) and Table X (L=2) polarization Bayes factors; dispersion Eq. (9) and Table VII; $m_g\le2.42\times10^{-23}$ eV/$c^2$ | Sec. VI, Sec. VII, Tables VII, IX, X; abstract |
| S6 | LVK, O3 isotropic background, arXiv:2101.12130 | 95% limits on $\Omega_{\rm GW}(25\,{\rm Hz})$ per polarization; non-GR/GR $\log_{10}$ Bayes factor $-0.2$ | Sec. IV B, Table III |
| S7 | LVK + Fermi + INTEGRAL, GW170817/GRB170817A, *ApJL* 848, L13 (2017), arXiv:1710.05834 | $-3\times10^{-15}\le\Delta v/v_{\rm EM}\le+7\times10^{-16}$ | Abstract; Sec. 4.1 |
| S8 | NANOGrav 12.5-yr non-Einsteinian polarizations, arXiv:2109.14706 | ST vs TT odds ≈20:1, reduced with ephemeris modelling or without J0030+0451; $A^{95\%}_{ST}=(1.4\pm0.03)\times10^{-15}$; PTA longitudinal response about 3 orders of magnitude better | Abstract; Sec. 1 |
| S9 | NANOGrav 15-yr GWB, arXiv:2306.16213 | Hellings–Downs evidence, $p\approx10^{-3}$ (≈3σ) and 3.5–4σ frequentist | Abstract |
| S10 | Farias & Recami, "Introduction of a quantum of time ('chronon')", arXiv:quant-ph/9706059 | Caldirola chronon $\theta_0=\tau_0/2=\tfrac{2}{3}ke^2/(m_0c^3)\simeq6.266\times10^{-24}$ s; muon/tau as excited electron levels | Eq. (13), Sec. 2.3; Sec. 3.1 |
| S11 | NIST CODATA 2022, physics.nist.gov/cuu/Constants/Table/allascii.txt | $t_P=5.391247(60)\times10^{-44}$ s; $E_P=1.220890(14)\times10^{19}$ GeV; $\ell_P=1.616255(18)\times10^{-35}$ m; $\hbar$, $h$, $\alpha$, $m_e$, $m_\mu$ | Table rows |
| S12 | T. Jacobson, "Einstein-æther gravity: a status report", arXiv:0801.1547 | Five massless modes (two spin-2, two spin-1, one spin-0); speeds (4.1)–(4.3); spin-0 polarization (4.6) | Sec. 4 |
| S13 | LALSuite dev docs, "Detector Constants" (`LAL_*_DETECTOR_*` macros) and Bilby `H1/L1/V1/K1.interferometer` files (github.com/bilby-dev/bilby) | Vertex latitude/longitude, arm azimuths and altitudes | Macro values; file entries |
| S14 | ET design comparison, arXiv:2303.15923; Cosmic Explorer Horizon Study, arXiv:2109.09882; LISA L3 proposal, arXiv:1702.00786 | ET triangle of three nested detectors (with polarization resolution and null stream); CE 40 km + 20 km US detectors; LISA triangle with 2.5 million km arms | ET Sec. 1; CE Sec. 1 Executive Summary; LISA Sec. 1 |

Key quotes:

- S2, Sec. 7.2.2: "Three modes (A+, A×, and AS) are transverse … one representing a monopolar 'breathing' deformation. Three modes are longitudinal …" and "In massive scalar-tensor theories, the longitudinal mode (d) can also be present, but is suppressed relative to (c) by a factor (λ/λC)²."
- S2, p. 80: "Note that the scalar and longitudinal pattern functions are degenerate and thus no array of laser interferometers can measure these two modes separately." Also: "the two LIGO observatories … have been constructed to have their respective arms as parallel as possible … it minimizes their ability to detect two modes of polarization."
- S3, Sec. II B: "the breathing and longitudinal modes are fully degenerate to networks of quadrupolar antennas." Sec. IV: "instruments at five or more different orientations would be needed to break all degeneracies between the five independent (as seen by differential-arm detectors) polarizations."
- S4: "We find Bayes' factors of more than 200 and 1000 in favor of the purely tensor polarization against purely vector and purely scalar, respectively."
- S5, Sec. VII: "The pure–scalar, pure–vector and vector–scalar hypotheses are significantly disfavored, while any mixed hypothesis involving tensor modes (i.e., tensor–scalar, tensor–vector, and tensor–vector–scalar) cannot be ruled out conclusively."

**Coincidence/terminology flag (DERIVED from S10, S11).** Caldirola's chronon is not the Planck time. It is an electron-scale interval, $6.266\times10^{-24}$ s, about $1.2\times10^{20}\,t_P$. Its energy $\hbar/\theta_0=105.04$ MeV equals $\tfrac32 m_ec^2/\alpha=105.04$ MeV identically, which happens to lie within 0.6% of $m_\mu c^2=105.658$ MeV. That is the known numerical coincidence behind Caldirola's muon result (S10, Sec. 3.1). It is not evidence for a gravitational time quantum. Below, "chronon" means a generic time quantum $\tau_c$, with $\tau_c=t_P$ as the main case.

## 2. Mapping the idea onto polarization content

A metric theory's wave is fully described by the six electric Riemann components $R_{0i0j}$ (S2, Eq. 128):

$$S^{jk}=\begin{pmatrix}A_S+A_+&A_\times&A_{V1}\\A_\times&A_S-A_+&A_{V2}\\A_{V1}&A_{V2}&A_L\end{pmatrix}.$$

So whatever a chronon is, its effect on test masses has to show up as some mix of these six. Each reading of the idea predicts a definite subset.

| Reading (ASSUMED) | Predicted modes | Main existing constraint |
|---|---|---|
| **R0.** The "pairing" is a two-particle state of graviton + chronon | **DERIVED** For a scalar chronon, spin $0\otimes2=2$, and for collinear massless quanta the helicities add, $0+(\pm2)=\pm2$. **No new polarization**: still only + and ×. A vector chronon gives $1\otimes2=1\oplus2\oplus3$, but a metric theory has no slot for a spin-3 strain, since $S^{jk}$ has only 6 components. Its spin-3 part would be invisible to geodesic deviation. | None specific. It reduces to GR's two modes plus whatever R1–R3 add. |
| **R1.** The chronon is a **massless scalar clock field** coupled to the metric (scalar-tensor type) | Breathing $A_S$ in addition to $+,\times$ | Cassini $\omega>40{,}000$ (S2) gives scalar amplitude factor $\zeta=1/(4+2\omega_0)<1.25\times10^{-5}$ (DERIVED from S2, Table 6, Eq. 99). Black holes have $s_{\rm BH}=1/2$ (S2), so $S_\pm=0$ and binary black holes emit no leading-order scalar wave, while neutron stars ($s\sim0.2$) do. |
| **R2.** The chronon is a **massive scalar**, $m c^2=\hbar/\tau_c$ | Breathing plus longitudinal, with $A_L/A_S\sim(\lambda/\lambda_C)^2=(f_c/f)^2$ (S2), where $f_c=1/(2\pi\tau_c)$ is the threshold below which the mode cannot be radiated | See the mass window below |
| **R3.** The chronon carries a **direction** (a unit timelike "time-flow" vector, i.e. Einstein-æther type) | All five interferometer-visible classes: two spin-2, two spin-1 (vector $V1,V2$), one spin-0 with $h_{11}=h_{22}$ **and** $h_{33}\ne0$ (breathing plus longitudinal, S12, Eq. 4.6). There is a preferred frame, so it is Lorentz-violating. | Spin-2 speed² $=1/(1-c_{13})$ (S12, Eq. 4.1). With S7 at linear order, $c_T-1\approx c_{13}/2$, so $-6\times10^{-15}\le c_{13}\le1.4\times10^{-15}$ (**DERIVED**, ignoring the æther-frame vs. CMB-frame distinction; the S12 status report predates GW170817). |
| **R4.** The chronon is just **discreteness of the time step**, with no new field | No new polarization. Modified dispersion $E^2=p^2c^2+A_\alpha p^\alpha c^\alpha$ (S5, Eq. 9), with $A_\alpha\sim E_P^{2-\alpha}$ (ASSUMED Planck scaling) | GWTC-3 Table VII (below) |

**Mass window (DERIVED, S11 constants).** A scalar of mass $m=\hbar/(\tau_c c^2)$ propagates as a wave only for $f>f_c=1/(2\pi\tau_c)$:

| $\tau_c$ | $mc^2$ | $f_c$ | Range $c\tau_c$ | Visible to |
|---|---|---|---|---|
| $t_P=5.391\times10^{-44}$ s | $1.2209\times10^{28}$ eV ($=E_P$, check: $\hbar/t_P=E_P$ to $3\times10^{-9}$) | $2.95\times10^{42}$ Hz | $\ell_P=1.62\times10^{-35}$ m | nothing |
| Caldirola $6.266\times10^{-24}$ s | 105.04 MeV | $2.54\times10^{22}$ Hz | $1.88\times10^{-15}$ m | nothing |
| ≥ $1.6\times10^{-3}$ s | ≤ $4.1\times10^{-13}$ eV | ≤ 100 Hz | ≥ $4.8\times10^5$ m | LIGO/Virgo/KAGRA/ET/CE |
| ≥ 159 s | ≤ $4.1\times10^{-18}$ eV | ≤ 1 mHz | | LISA |
| ≥ $5.0\times10^6$ s | ≤ $1.3\times10^{-22}$ eV | ≤ 1 yr⁻¹ | | PTAs |

**Honest negative (DERIVED).** If the chronon is a Planck-time object, or Caldirola's electron chronon, its scalar is far too heavy to be radiated at any detector frequency. R2 then predicts **no** extra polarization in any GW band. Only a macroscopic $\tau_c$, milliseconds or longer, gives an observable scalar mode. That is no longer a "Planck-like time scale".

**Same bound for a massive graviton (DERIVED, S5).** If the pairing gave the graviton itself a mass $\hbar/\tau_c$, then $m_g\le2.42\times10^{-23}$ eV/$c^2$ requires $\tau_c\ge2.7\times10^7$ s (about 0.86 yr). So the pairing must leave the tensor mode massless.

**Dispersion (DERIVED, S5 Table VII, $E_P$ from S11).** With Planck scaling, $A_3\sim1/E_P=8.2\times10^{-29}$ eV⁻¹, while GWTC-3 gives $A_3<0.66\times10^{-8}$ eV⁻¹ ($A>0$) and $|A_3|<2.33\times10^{-8}$ eV⁻¹ ($A<0$). The bound is weaker than the expected Planck effect by a factor of $8\times10^{19}$ to $3\times10^{20}$. For $\alpha=4$, the expected $A_4\sim E_P^{-2}=6.7\times10^{-57}$ eV⁻² is below the bound by about $4\times10^{59}$. The speed bound (S7) of $\sim10^{-15}$ compares with a linear Planck-time estimate $2\pi f t_P=3.4\times10^{-41}$ at 100 Hz. **GW timing cannot see a Planck-scale time step.** A time quantum is therefore not excluded by these limits, but it is also not tested by them.

## 3. Geometry: LIGO as a "two-slit" device, and the tic-tac-toe question

A small detector reads one number per time sample, $h_I=D_I^{ab}h_{ab}$ (S3, Eq. 9). For a source in direction $\hat n$, the $N\times6$ response matrix $F_{IA}=D_I:e^A(\hat n,\psi)$ maps the six mode amplitudes to the $N$ outputs. Separating $k$ modes needs the corresponding $N\times k$ submatrix to have full column rank $k$, and a small condition number for a noise-robust inversion.

**Theorem 1, interferometer degeneracy (DERIVED; agrees with S2 and S3).** $e^b+e^l=w_xw_x+w_yw_y+w_zw_z=\mathbb 1$, so $F_b+F_l=\operatorname{tr}D$. Every differential-arm detector has $D=(d_xd_x-d_yd_y)/2$, which is traceless, so $F_b=-F_l$ for every detector, every sky direction and every polarization angle. No network of L-shaped interferometers, of any size or layout, can separate breathing from longitudinal. Its maximum rank is **5**. The script confirms $|F_b+F_l|<10^{-15}$ for H1, L1, V1 and K1 over 20,000 sky points.

**Theorem 2, coplanar arms (DERIVED).** Arms all lying in one plane $P$ give readout tensors confined to the 3-dimensional space of in-plane symmetric tensors, or to its 2-dimensional traceless part for differential readout. However many arms there are (a 9-arm compass rose, 36 L-pairs, an ET-style triangle), the span is **3** for single-arm readout and **2** for differential readout. More "slits" in one plane add redundancy and sensitivity, not new polarizations. ET's triangle (S14) resolves $+$ and $\times$ and gives a null stream, consistent with span 2.

**Theorem 3, tic-tac-toe in 3D (DERIVED).** Take nine arms pointing from a vertex to the 3×3 grid points $(i,j,1)$, $i,j\in\{-1,0,1\}$. For single-arm (non-differential) readout, $D=uu^{\rm T}$. The components $(x^2,y^2,z^2,xy,xz,yz)$ evaluated on these nine directions are, up to positive row scalings, the monomials $(i^2,j^2,1,ij,i,j)$ on $\{-1,0,1\}^2$. These are linearly independent, giving rank **6**. So all six modes, **including breathing vs. longitudinal**, are separable for every source direction. With differential pairs of the same nine arms, the rank drops to 5 by Theorem 1.

**Network results (DERIVED, script; 20,000 isotropic sky points with random $\psi$; real H1/L1/V1/K1 geometry from S13, LAL and Bilby tables agreeing to $2\times10^{-8}$).** "Resolvable" means full column rank. Condition numbers are percentiles p10/median/p90 in the S3 tensor basis, assuming equal white noise per readout.

| Configuration | Readout-tensor span | Rank of $N\times6$ | +,× | +,×,b | +,×,vx,vy | +,×,V,b | all 6 |
|---|---|---|---|---|---|---|---|
| H1+L1 | 2 | 2 | 2.4 / 6.4 / 25 | ✗ | ✗ | ✗ | ✗ |
| H1+L1+V1 | 3 | 3 | 1.6 / 3.1 / 7.4 | 4.6 / 9.8 / 49 | ✗ | ✗ | ✗ |
| H1+L1+V1+K1 | 4 | 4 | 1.5 / 2.3 / 4.7 | 2.5 / 4.4 / 10 | 5.8 / 8.2 / 37 | ✗ | ✗ |
| 9 coplanar single arms (20° steps) | 3 | 3 | med 1.6 | med 4.2 | ✗ | ✗ | ✗ |
| 36 coplanar L-pairs / ET-like triangle | 2 | 2 | med 1.24 | ✗ | ✗ | ✗ | ✗ |
| Nine L-shaped sites on a 3×3 latitude/longitude grid (Earth curvature supplies orientations) | 5 | 5 | med 1.37 | med 2.15 | med 2.16 | med 3.02 | ✗ (b = −l) |
| Tic-tac-toe, 36 differential pairs (3D) | 5 | 5 | med 1.37 | med 2.15 | med 1.91 | med 2.72 | ✗ (b = −l) |
| **Tic-tac-toe, 9 single arms (3D)** | **6** | **6** | 1.13 / 1.30 / 1.52 | 1.65 / 2.03 / 2.32 | 1.58 / 1.82 / 1.94 | 2.22 / 2.42 / 2.44 | **2.51 / 2.81 / 3.28** |

The H1–L1 normalized tensor overlap is $-0.891$ (DERIVED). That near (anti-)alignment is why HLV's tensor+breathing inversion has a median condition number of about 10 and a long tail. It is Will's point (S2) made quantitative.

What the tic-tac-toe idea adds (DERIVED, with ASSUMED idealization):
1. Pointing arms in many directions in 3D, rather than in one plane, raises the span from 2 to 5. This is what a global network does through Earth's curvature. Five well-separated L-shaped sites are the minimum (S3); current HLVK has 4.
2. **The genuinely new ingredient is single-arm readout**, not the number of arms. A single-arm measurement compares a light travel time against a clock, so it is not differential. That readout sees the trace part, $\operatorname{tr}D=1$, and lifts the breathing/longitudinal degeneracy. Physical versions already exist: pulsar timing arrays (each pulsar–Earth line is a one-way arm referenced to a pulsar clock; S8 notes enhanced PTA response to longitudinal modes) and spacecraft Doppler tracking. A metre-to-kilometre single-arm ground detector would be dominated by laser frequency noise, which is exactly what the differential design cancels (UNVERIFIED engineering; not quantified here).
3. It is a fitting coincidence (interpretive, ASSUMED) that the readout which can see a "chronon" scalar's full content is precisely the one that uses a **clock**.

Limits of this section: the long-wavelength (small-detector) limit only; no noise curves, Earth rotation or time-of-flight information; for a single transient the source direction is taken as known. Without that, S2 counts 8 unknowns against 6 measurables. The condition numbers depend on the mode normalization ($e^l$ has norm 1, the others $\sqrt2$).

## 4. Assessment

**Already ruled out or strongly disfavoured (CITED).**
- *Pure* scalar polarization for compact-binary transients: GW170814 Bayes factor >1000 for tensor over scalar (S4). GWTC-3 combined $\log_{10}\mathcal B^S_T=-4.24\pm0.30$ (S5, Table IX).
- Pure vector: GW170814 >200 (S4); GWTC-3 $\log_{10}\mathcal B^V_T=-1.70\pm0.30$ (S5).
- A Lorentz-violating vector chronon (R3) must have its spin-2 sector move at $c$ to about $10^{-15}$ (S7 → $c_{13}$ bound above).
- A τ_c-generated graviton mass needs $\tau_c\gtrsim0.86$ yr (S5).

**Still allowed (CITED/DERIVED).**
- A breathing component *riding on* the tensor signal. GWTC-3 mixed tensor–scalar $\log_{10}\mathcal B^{TS}_T=+0.20\pm0.30$ (L=1) and $0.01\pm0.03$ in O2 (L=2, Table X) "cannot be ruled out conclusively" (S5). The test is not quantitatively sensitive to a small $h_b/h_+$ admixture. These papers give no direct amplitude-ratio limit for transients (UNVERIFIED: a published ratio bound for transients was not located this session).
- For a universally coupled massless scalar (R1), the solar-system bound implies a scalar wave amplitude factor $\zeta<1.25\times10^{-5}$ (DERIVED from S2). So $|h_b/h_T|\lesssim10^{-5}$ times source-dependent sensitivity factors, and zero at leading order for binary black holes. This is an order-of-magnitude statement, UNVERIFIED in its prefactors.
- Stochastic backgrounds: $\Omega^{S}_{\rm GW}(25\,{\rm Hz})\le2.1\times10^{-8}$, $\Omega^V\le7.9\times10^{-9}$, $\Omega^T\le6.4\times10^{-9}$ (95%, S6). The non-GR/GR $\log_{10}\mathcal B=-0.2$, i.e. no evidence. For PTAs: $A^{95\%}_{ST}=(1.4\pm0.03)\times10^{-15}$. A 12.5-yr ST preference of about 20:1 is not robust to ephemeris modelling or removal of J0030+0451 (S8). The 15-yr data show Hellings–Downs (tensor) correlations at about 3–4σ (S9).
- A Planck-time step itself: untouched by all GW limits, by 20–60 orders of magnitude (Sec. 2).

**Future tests (CITED capabilities; sensitivities UNVERIFIED here).** ET (triangle, S14) adds $+,\times$ resolution and a null stream at one site but no new polarization rank (Theorem 2). ET plus CE (L-shaped US sites, S14) plus HLVK-India would give five or more orientations, enough to separate all five interferometer-visible modes (Theorem 1, S3). LISA's 2.5 million km triangle (S14) works beyond the long-wavelength limit at high frequencies, where S2 cites dedicated polarization studies. PTAs are the existing "single-arm" detectors that respond to the longitudinal mode (S8).

**The one distinguishing prediction (ASSUMED reading R2, DERIVED consequence).** If the time quantum is physical and sets a scalar's mass by $mc^2=\hbar/\tau_c$, then a single number $\tau_c$ fixes three things together:
1. A **breathing mode that switches on only above** $f_c=1/(2\pi\tau_c)$.
2. A **longitudinal admixture** $A_L/A_S\sim(f_c/f)^2$ (S2). Interferometers cannot see it separately (Theorem 1), so it requires a clock-referenced (PTA or single-arm) measurement.
3. A **frequency-dependent delay** of that scalar component relative to the tensor signal.

Seeing all three lock to one $\tau_c$ would distinguish "time-quantum scalar" from a generic extra field.

**Honest caveats.**
- (i) Structurally this is massive scalar-tensor gravity with $m$ relabelled as $\hbar/\tau_c$. The chronon adds distinct content only if $\tau_c$ is fixed independently.
- (ii) The natural choices, $t_P$ or Caldirola's $\theta_0$, put $f_c$ at $10^{42}$ or $10^{22}$ Hz, so the prediction becomes "no extra polarization anywhere". The idea is then not excluded but not testable by gravitational waves.
- (iii) The pairing reading R0 yields no new mode at all.
- (iv) None of this derives the two tensor polarizations *from* a chronon. GR's spin-2 + and × remain an input.

## Open

- A Lagrangian for how a chronon couples to $h_{\mu\nu}$, with its source sensitivities (needed for any amplitude prediction). UNVERIFIED.
- A direct published bound on $h_b/h_+$ for a tensor-plus-breathing admixture in transients. Not located this session.
- Detector noise curves for single-arm readout. Earth rotation and time-of-flight information, which raise the effective rank for long-lived signals.
- Whether the Unified-field-theory graph model's discrete time step maps onto R2, R3 or R4. Not addressed. No spin-2, constraint algebra, emergent dimension or Einstein limit has been established.
