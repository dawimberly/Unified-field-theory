# Do-si-do: targeted prior-work and distinguishability audit

Date: 2026-11-27. Scope: finite release, phase timing, activated gates and optional force noise. This is a bounded literature comparison, not an exhaustive priority search or evidence for unification.

## Result

The individual ingredients have close published precedents. The open scientific contribution would be a microscopic law tying them together and predicting an observable not used to choose its parameters. The present record has no such established law. This audit adds an explicit standard-quantum realization of the survival law, a monotonicity obstruction for independent relaxation noise, and a phase-versus-group-delay discriminator. None is a detection.

## Checkpoint reviewed

Branch: `hyperfield-stages`, never main. Read the research index, current do-si-do deep dive, hyperfield stage ledger and November 25 summary. Detailed inspection focused on the deep dive's minimal model, prior-work section, activated-gate derivation and nearby-mass discussion. The summary predates some ledger updates and is not the authority for current limits.

- [Index](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/chatgpt/INDEX.md)
- [Current model](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/chatgpt/do-si-do-deep-dive.md)
- [Stage ledger](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/hyperfield/HYPERFIELD_RESULTS.md)
- [Older summary](https://github.com/dawimberly/Unified-field-theory/blob/hyperfield-stages/docs/hyperfield/SUMMARY_11-25.md)

Method: targeted primary-source search and inspection of accessible paper texts and relevant equations. No Connected Papers graph, Elicit report or Semantic Scholar API analysis was executed. No historical experimental scans were rerun. No paid compute, fitted experimental parameters or external messages were used.

## Closest published mechanisms

| Proposed ingredient | Primary source and inspected location | Implication for our model |
|---|---|---|
| A transition proceeds continuously and can be interrupted | Minev et al., Nature 570, 200–204 (2019), DOI 10.1038/s41586-019-1287-z; accessible manuscript and supplement II, especially master equation (30) | The monitored superconducting transition is a close conceptual precedent. It supports ordinary conditional quantum trajectories, not universal particle unlocking. |
| Waiting, dark periods, feedback and apparent phase switching | Garrahan and Guţă, Physical Review A 98, 052137 (2018), DOI 10.1103/PhysRevA.98.052137; section II, equations (1)–(6) | A standard Lindblad model already has these features. A similar trace does not distinguish extra physics. |
| Molecular angle-dependent emission phase timing | Grundmann et al., Science 370, 339–341 (2020), DOI 10.1126/science.abb9318; equations (2)–(3), note 19 | The experiment measures relative timing through interference and is blind to a symmetric absolute delay. A common release time is not measured by it. |
| Phase derivative as a time observable | Wigner, Physical Review 98, 145–147 (1955), DOI 10.1103/PhysRev.98.145; publisher abstract | Energy dependence of scattering phase is established. Do not identify every phase divided by frequency with a wavepacket group delay. |
| Escape from an activated lock | Kramers, Physica 7, 284–304 (1940), DOI 10.1016/S0031-8914(40)90098-2; introduction and section 2 | Barrier escape with bath-induced fluctuations is established. A physical gate needs its potential, bath and damping, not merely a threshold name. |
| Non-white mass-density-coupled stochastic reduction | Adler and Bassi, Journal of Physics A 41, 395308 (2008), DOI 10.1088/1751-8113/41/39/395308; section I, equations (1)–(7) | Colored collapse already requires specified noise correlations and consistent normalized ensemble dynamics. A spectrum alone does not supply the full dynamics. |
| Force noise and heating from colored collapse | Carlesso, Ferialdi and Bassi, European Physical Journal D 72, 159 (2018), DOI 10.1140/epjd/e2018-90248-x; equations (17)–(19) | The repository's CSL-equivalent spectral tests have a direct precedent. Heating is a response-weighted integral; mechanical sensitivity and high-frequency sensitivity need different kernels. |

Accessible primary texts:

1. https://arxiv.org/html/1803.00545v3
2. https://arxiv.org/pdf/1808.00726
3. https://www.atom.uni-frankfurt.de/publications/files/Grundmann_Science_2020.pdf
4. https://journals.aps.org/pr/abstract/10.1103/PhysRev.98.145
5. https://www.mit.edu/~kardar/research/seminars/translocation/Kramers1940.pdf
6. https://arxiv.org/pdf/0807.2846
7. https://arxiv.org/pdf/1805.10100

## DERIVED: exponential release has a standard quantum realization

Use orthogonal effective states |l> (locked) and |w> (released). This is a deliberately minimal open-system counterexample, not a microscopic particle model. Set gamma(t)=g(t)/tau_theta >= 0 and J(t)=sqrt(gamma(t)) |w><l|. With H=0,

$$
\dot\rho=J\rho J^\dagger-\tfrac12\{J^\dagger J,\rho\},
\qquad \dot\rho_{ll}=-\gamma(t)\rho_{ll}.
$$

Hence L(t)=rho_ll(t)=exp[-integral gamma(t')dt'] for a locked initial state, exactly the repository survival law. Coherence rho_lw decays at gamma/2 in this realization. An arbitrary externally specified gate history is allowed; this construction does not derive its thresholds, angular dependence or a new gravitational interaction.

For constant gamma, Kraus operators K0=diag(exp(-gamma*t/2),1) and K1=sqrt(1-exp(-gamma*t))|w><l| preserve trace and positivity. Thus exponential survival by itself cannot distinguish the do-si-do interpretation from standard open quantum dynamics. This does not prove the entire hypothesis equivalent to quantum mechanics.

## DERIVED: independent gate relaxations cannot make a finite-frequency noise peak

For a positive distribution of independent stationary binary relaxations, write

$$
S(f)=\int_0^\infty \frac{4\tau\,d\mu(\tau)}{1+(2\pi f\tau)^2},\qquad d\mu\ge0.
$$

For finite positive relaxation times and convergent integrals,

$$
\frac{dS}{df}=-32\pi^2 f\int_0^\infty
\frac{\tau^3\,d\mu(\tau)}{[1+(2\pi f\tau)^2]^2}\le0 \quad (f>0).
$$

The inequality is strict for nonzero weight on positive finite times. Changing barrier distributions can produce plateaus and broad descending spectra, including approximate 1/f behavior. It cannot make an intrinsic source peak at 8174 Hz or any other nonzero frequency.

**Closed sub-branch:** explaining a narrow finite-frequency source-noise resonance solely with the current independent exponential gate ensemble. Correlated dynamics, oscillatory degrees of freedom, periodic driving or a frequency-dependent transduction could change this conclusion, but each is an extra physical ingredient. A mechanical displacement resonance can arise from the detector susceptibility even when the force source is monotone; it is not a source-noise resonance. The argument does not close all finite-release models or all collapse models.

## DERIVED: phase timing and group delay are different predictions

Keep the repository's assumed small-anisotropy phase mapping, fixed d and tau0, x=cos(beta), omega=E/hbar:

$$
\Delta\phi(\omega)\simeq\frac{\omega d x}{1+(\omega\tau_0)^2}.
$$

The calibrated phase-delay contribution is

$$
t_{\rm phase}=\Delta\phi/\omega=\frac{d x}{1+a^2},\quad a=\omega\tau_0.
$$

The corresponding relative narrowband group-delay contribution, in the matching phase-sign convention, is instead

$$
t_{\rm group}=\partial_\omega\Delta\phi
=d x\frac{1-a^2}{(1+a^2)^2}.
$$

At a=1, the group contribution vanishes while the phase contribution is d*x/2. At a=2, they are -3*d*x/25 and d*x/5. A negative relative group-delay contribution is not a negative causal front arrival time. If d or tau0 varies with electron energy, their derivatives add terms and this simple relation does not apply. Both relations are conditional on the phase mapping; neither follows from survival probability alone.

**Potential discriminator:** independently calibrated energy-dependent relative phase and wavepacket timing could test the paired prediction without exchanging the definitions of delay. This needs an apparatus-specific measurement model and fixed parameter dependence. Conventional scattering phases can also be dispersive, so a successful fit would not establish new physics.

## Nearby mass and 5D scope

The current nearby-mass section explicitly leaves partial_M d and partial_M tau0 unspecified. A tungsten swap therefore has no predicted release-specific magnitude. Ordinary quantum decay does not fill that gap. Neither the timing law nor the gate spectrum establishes a coupling to a 5D metric, a compactification radius, Newton's constant or a massless spin-2 response. This audit does not choose a new 5D action or claim to exclude Kaluza–Klein models.

## Next useful calculation

Start with one explicit microscopic dynamics and calculate its survival probability, complex outgoing amplitude and mass response together. First ask whether an ordinary open-system realization predicts exactly the same observables. Only then test a distinct prediction, fixed before comparison with the experimental residual. Do not add a free resonance frequency simply to match the cantilever, or infer a collapse rate from a zeptosecond timing residual without a transfer law.

The missing relationship remains a dynamical bridge, rather than another frequency-coverage scan. No claim of novelty for the complete mechanism can be established until that relationship is written.

## Reproducible checks run

Python 3 with NumPy and SciPy available; no paid services. All three checks below passed. The maximum derivative error was 3.061e-11 in dimensionless units. These are algebra and counterexample checks, not reruns of experimental fits.

```python
import numpy as np
rng = np.random.default_rng(20261127)
y = np.geomspace(1e-3, 1e3, 2000)
tau = np.exp(rng.uniform(-12, 12, 200))
weight = rng.uniform(.01, 1, 200)
S = np.array([np.sum(4*weight*tau/(1+(v*tau)**2)) for v in y])
assert np.all(np.diff(S) < 0)

for a in [.01, .1, .5, 1., 2., 10.]:
    h = 1e-6
    phase = lambda z: z/(1+z*z)
    numerical = (phase(a+h)-phase(a-h))/(2*h)
    analytic = (1-a*a)/(1+a*a)**2
    assert abs(numerical-analytic) < 1e-9

for gamma in [.1, 1., 10.]:
    for t in [.01, .2, 1., 3.]:
        p = np.exp(-gamma*t)
        K0 = np.diag([np.sqrt(p), 1.])
        K1 = np.array([[0., 0.], [np.sqrt(1-p), 0.]])
        rho = np.diag([1., 0.])
        result = K0@rho@K0.T + K1@rho@K1.T
        assert np.allclose(result, np.diag([p, 1-p]))
        assert np.allclose(K0.T@K0 + K1.T@K1, np.eye(2))
```

## Limits

This targeted check does not prove global novelty or its absence. The model's phase-only shared-release branch has not been derived from a Hamiltonian here. No experimental anomaly is reclassified as a discovery, no new confidence limit is claimed, and no manuscript was assumed peer-reviewed merely because it appeared on arXiv: journal identities are given above. Repository files were not modified.
