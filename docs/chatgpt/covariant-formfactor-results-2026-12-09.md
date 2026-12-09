# PHY-155 results: Lorentz-invariant form factor f(p^2) on the matter vertex (2026-12-09, PRELIMINARY)

> **SEE ERRATA (PHY-156):** [errata-claude-review-phy155-2026-12-09.md](errata-claude-review-phy155-2026-12-09.md) (Claude review of PHY-155, 2026-12-09). PHY-155 shows a **kinematic obstruction, not a universal exclusion**: "covariant CQ gravity, smeared or unsmeared, is excluded" is UNSOUND at that breadth. The single-energy 1/10/100 keV crossings are toy comparisons (XENONnT fits 1-140 keV); the universal 0.752 (k_gamma l)^3 bound does not hold for every matched profile; the cut-plane profile D squared its timelike power twice (fixed: 1 keV ratio 1.38e5; toy crossings 2.30 um, 72.7 um, 2.30 mm).

Prereg: [covariant-formfactor-prereg-2026-12-09.md](covariant-formfactor-prereg-2026-12-09.md) (commit d4fdad5, pushed before the derivation). Script: physics/phy155_covariant_formfactor.py (raw: /workspace/uft-work/runs/phy155/results.json). Literature fetched this session: Tomboulis hep-th/9702146, Modesto arXiv 1107.2403, Biswas et al. arXiv 1110.5249, Wikipedia "Paley-Wiener theorem" (Schwartz/Hormander statement). All values labelled; PRELIMINARY.

## Verdict: **NO**

No Lorentz-invariant f(p^2) rescues the shared-coupling window, by prereg clause (ii): **(c) fails for every f(p^2) and the XENONnT X-ray observable, already used in PHY-151, requires it.** Conditions (a), (b), (d) and even causality can be met (explicit examples below); the failure is (c), and it is not a technicality: it moves the lower edge from 6.2 nm to >= ~1-2 um and probably closes the window.

## The key argument (DERIVED)
1. **F(0) = 1 on the whole light cone.** The Newtonian limit needs f -> 1 as p^2 -> 0 (and f is only a function of p^2), so f = 1 on every null momentum p^2 = 0, at arbitrarily large k and omega. Statically, f(k^2) damps with scale l, so |f| >= 1/2 on the whole near-null band 0 <= p^2 <~ 1/l^2 (spacelike side), whatever f does on timelike p.
2. **The X-ray observable samples that band.** White-in-time noise has all frequencies at each Q. The acceleration (Larmor) spectrum of a localized nucleus at the photon frequency omega_gamma = c k_gamma picks the noise mode (Q, omega_gamma) with any Q (the localized nucleus absorbs the momentum): p^2 = Q^2 - k_gamma^2. The X-ray moment is
   I_cov(E) = int d^3Q Q^2 |f(Q^2 - k_gamma^2)|^2 = 2 pi int_{-k_gamma^2}^{inf} (z + k_gamma^2)^{3/2} |f(z)|^2 dz,
   against the frame-fixed moment I_fixed = int d^3Q Q^2 e^{-l^2 Q^2} = 3 pi^{3/2}/(2 l^5). With k_gamma l >> 1 (31 at 1 keV, l = 6.17 nm) the integrand near z in [0, 1/l^2] (Q ~ k_gamma, |f| ~ 1) contributes at least 2 pi k_gamma^3 int_0^{z_h}|f|^2 dz. For |f|^2 = e^{-l^2 z}: **ratio >= (4/(3 sqrt(pi))) (k_gamma l)^3 = 0.752 (k_gamma l)^3 = 2.3e4 at 1 keV**, with no assumption about timelike f. It grows as E^3.
3. **Consequence:** D0_max^X,cov = 16 pi^{7/2} G/(hbar c0 R_b^3 I_cov) ~ l^2/k_gamma^3 instead of ~ l^5. The lower edge solves D0_max^X,cov(l) = D0_min = kappa/D2_max, so it moves up by orders of magnitude (below).
This is the Dan/Claude near-null obstruction, now shown to be required by the observable and independent of the timelike behaviour of f.

## Which observables need (c)  (DERIVED)
| Observable | (k, omega) sampled | (c) needed? |
|---|---|---|
| LPF force noise / D2 ceiling, D0-heating of the test mass (PHY-147/149) | any Q, omega <~ 1 Hz (omega/c <~ 3e-9 m^-1), p^2 = Q^2 spacelike | no |
| Panda / Pedalino interferometer decoherence (PHY-145/147) | omega of the centre-of-mass motion, <~ 1e2 Hz, p^2 = Q^2 | no |
| Matter-matter Newtonian force at 6 nm - 50 um (worldline momentum transfer, p . u = 0 for uniform motion) | p^2 > 0 spacelike always | no |
| **XENONnT X-ray emission (PHY-151)** | **omega = c k_gamma (1-140 keV), any Q: p^2 = Q^2 - k_gamma^2, including timelike and near-null** | **yes** |
So (c) is needed by exactly one used observable, and it is the one that sets the 6 nm edge. Only static and slow observables were safe.

## Sub-questions
- **Can a function of p^2 alone be bounded on timelike p and decay on spacelike p? Yes.** Script, max |f| on timelike p = 1 for: B = exp(-s^4 z^2) (entire, even); C = (1 + s^4 z^2)^-3 (Lee-Wick-type complex poles, |f| ~ k^-12 statically); D = (1 + s sqrt z)^-8 (cut along timelike z, |f|^2 = (1 + s^2|z|)^-8 on timelike p, ~ k^-8 statically); E = theta(z) exp(-s^2 z) (zero on timelike). Static scale matched in each case so the frame-fixed static moment (and hence LPF/interferometer/heating results) is identical (s/l = 0.68, 0.54, 0.16, 0.71).
- **Required static decay (a):** point-nucleus moment int d^3k k^2|f|^2 converges iff |f| = o(k^-5/2); a Gaussian is not required for convergence, only for the O(1) coefficients.
- **Literature (CITED, fetched):** Tomboulis (hep-th/9702146): "Our basic requirement will be that h(z) ... exhibit at most polynomial behavior along the real axis"; polynomial h "will always" introduce massive ghosts; and "Actions with general nonlocal kernels are, of course, known to lead to problems with causality." Modesto (1107.2403): entire h_i with "(ii) |h_i(z)| has the same asymptotic behavior along the real axis at +-infinity" and "(iii) ... |h_i(z)| -> |z|^gamma, gamma >= 2" in a conic region around the real axis (Theta = pi/(4 gamma + 4)), not exp(-p^2). So infinite-derivative gravity itself avoids exp(-l^2 p^2) because it grows on real timelike momenta; the standard fix gives polynomial behaviour along both real directions, i.e. 1/h has |z|^-gamma decay on both timelike and spacelike p, which is my family C/D type. These fixes do not touch the light cone: they all have h(0) = 1.
- **Analyticity / causality (DERIVED; theorem cited from Paley-Wiener-Schwartz as listed in the fetched Wikipedia page, Hormander Thm 7.3.1):** a retarded response has a Fourier-Laplace transform analytic and polynomially bounded in Im omega > 0. For f(k^2 - omega^2/c^2) even in omega: if f is **entire** and causal, h(omega) is entire in omega and polynomially bounded in the upper half plane; evenness extends the bound to the lower half plane, so h is a polynomial (Liouville), i.e. f is a polynomial in p^2 and cannot decay statically. So **entire f (B, and exp(-l^2 p^2/2)) cannot be causal retarded vertices**, and C has complex poles in the upper half omega plane (Lee-Wick acausality). The cut-plane family D is analytic in the open upper half plane (z never reaches the negative real axis there), bounded, and gives (a)+(b)+causality+(d). By Phragmen-Lindelof-type results (not fetched, UNVERIFIED this session) the static decay of such functions cannot be faster than e^{-c k}, which is still far faster than needed. None of this affects the verdict, which is (c).
- **(d) positivity:** D0|f(p^2)|^2 >= 0 for any f, so by Bochner the spacetime kernel is positive-definite and Lorentz invariant; with the same f at the Lindblad and drift vertices the PHY-153/154 Schur condition holds pointwise in (k, omega) (it cancels), i.e. D0 D2 >= D1^2 with white D2. Caveat (DERIVED): |f(k^2 - omega^2/c^2)|^2 depends on omega, so the kernel is not time-local; the Markovian step of OS26/PHY-153 no longer applies, memory time l/c = 2e-17 s at 6 nm versus X-ray omega_gamma l/c = k_gamma l = 31 at 1 keV: the Markov assumption fails exactly for the X-ray observable and is fine for the static ones. The tensor/support caveats of PHY-154 remain.
- **Frame-fixed f (p^2 plus a fixed timelike vector u), not counted as YES:** f depends on k^2 and omega^2 separately. The PHY-147/151 model is f = exp(-k^2 l^2/2) (omega-independent), which has no light-cone obstruction. Any omega dependence changes the X-ray edge: e.g. a rest-frame f(k^2 + omega^2/c^2) suppresses the X-ray shell by e^{-l^2 k_gamma^2} and would remove the X-ray ceiling entirely. So PHY-151's 6.2 nm edge needs the unstated assumption that the smearing is omega-independent (time-local).

## Numbers (DERIVED; X-ray moment at l = 6.17 nm, matched static moment, XENONnT 95%, kappa = 1/8, c = 0, c0 = 1)
| f | ratio I_cov/I_fixed, 1 keV | 10 keV | 100 keV | spacelike near-null shell only (1 keV) |
|---|---|---|---|---|
| A: exp(-l^2 p^2/2) (Claude) | exp(k_gamma^2 l^2) = 1e425 | | | |
| B exp(-s^4 z^2) | 6.3e4 | 6.3e7 | 6.3e10 | 3.1e4 |
| C (1 + s^4 z^2)^-3 | 6.0e4 | 6.0e7 | 6.0e10 | 3.0e4 |
| D (1 + s sqrt z)^-8 | 7.0e4 | 7.0e7 | 7.0e10 | 8.7e3 |
| E theta(z) exp(-s^2 z) | 2.3e4 | 2.3e7 | 2.3e10 | 2.3e4 (= 0.752 (k l)^3) |

**Edges (D0_max^X,cov(l, E) >= D0_min; ESTIMATE, one-energy template-equivalent criterion, l grid ~8 per decade so +-15%)**
- A (exp(-l^2 p^2/2)): **no window at any l, at any E** (best D0_max/D0_min = 2.7e-8 at 1 keV).
- B, C, D, E at 1 keV: lower edge **~1-2 um** (1.0 um for E, 1.8 um for B, C, D), up from 6.2 nm.
- At 10 keV: lower edge ~30-56 um, i.e. **at or above the 35-50 um upper edge**; at 100 keV: ~1 mm, **closed** (B, C, D).
- Edge scaling: l_edge ~ (D0_min k_gamma^3)^{1/2}, i.e. E^{3/2}.
Because the covariant spectrum rises as E^2 instead of the DP template shape, the real constraint needs a spectral fit; at 1 keV alone it is **>= 2.2 orders (~160x) above 6.2 nm**, and with the higher-energy data it likely closes the window.

## Consequence for PHY-147 / 149 / 151
- The frame-fixed window [~6 nm, 35-50 um] is unchanged for the omega-independent (time-local) spatial Gaussian (PHY-153/154 assumptions).
- **No covariant (Lorentz-invariant f(p^2)) version carries the 6.2 nm edge.** Best case: [~1-2 um, 35-50 um], probably empty. Any omega-dependent frame-fixed smearing is a different model with a different X-ray edge.
- The "covariant completion" of the window therefore does not exist in this family; Claude's check ((a)-(d)) is answered: (a),(b),(d), causality satisfiable (family D); (c) generically fails and is required by XENONnT.

## Limits (PRELIMINARY)
Larmor / sudden-kick picture for the X-ray emission (as in the DP treatment), localized point nucleus, incoherent atoms (ASSUMED); the template-equivalent criterion is a one-energy estimate, not a spectral fit; nuclear form factor irrelevant for Q up to k_gamma (Q r_N ~ 1e-3); the Liouville/Paley-Wiener argument is mine (DERIVED) and the Phragmen-Lindelof decay bound is not fetched (UNVERIFIED). Not done: spectral fit to XENONnT SR0 (data not public, per PHY-152), tensor structure, vector sector.
