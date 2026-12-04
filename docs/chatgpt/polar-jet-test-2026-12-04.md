# Polar-jet test in a defocusing Gross–Pitaevskii superfluid (2026-12-04)

**Question (Dan):** does a repulsive (defocusing) superfluid with a spinning sink — the natural fluid analog of a spinning black hole — send mass, momentum or sound out along the spin axis, in the way Blandford–Znajek jets leave a Kerr hole?

**Verdict (honest negative):** in this model, no. A spinning drain produces only *inward* flow at every angle. The polar caps carry *less* inflow per steradian than the equator (ratio 0.774 for a single vortex, 0.510 for a double vortex), because the vortex core is under-dense, not because a jet is launching. The maximum outward radial current away from the sink is consistent with zero or is negative (still inward). A pure superfluid has no electromagnetic field; the Blandford–Znajek process, which is what actually powers polar jets around spinning holes, needs a magnetic field threading the hole and an external current-carrying disc. That ingredient is absent here, and hydrodynamics alone does not replace it.

Phonons scattered off the same spinning drain are absorbed at most angles and frequencies. One co-rotating, low-frequency channel on the weaker drain (ℓ=1, G₀=1, m=+1, k₀=0.3) returns R = 1.019, versus R = 0.860 without rotation. On the stronger drain (G₀=4), which has a clear equatorial acoustic horizon, that same channel is absorbed (R = 0.857), and no channel in the completed G₀=4, ℓ=1 series has R>1 (largest R = 0.962). The 1.9% excess is therefore not claimed as a detection of superradiance.

Grid convergence of the four main draining backgrounds (ℓ,G₀) = (0,1), (0,4), (1,1), (1,4) at h=0.125 is in; flux ratios and the no-jet conclusion hold. Polar horizon *radii* are not well converged and are not relied on. The ℓ=2, G₀=4 phonon series and the no-sink fine-grid runs (killed early) remain unfinished. No parameter was tuned to produce or avoid a jet.

Labels: **DERIVED** (computed in this session from the script below), **ASSUMED** (model choices), **CITED** (fetched this session), **FITTED** (none), **UNVERIFIED** (extensions not run).

Script: [`physics/polar_jet_test.py`](physics/polar_jet_test.py). Checkpoints (not in the repo): `/tmp/polar/`.

---

## 1. What was asked, and what the literature actually says

Static gravity and Hawking radiation are not polar-only, and gravitational waves from a binary are louder face-on but are not confined to the poles. The real polar outflow around a spinning black hole is an electromagnetic jet.

**CITED** Blandford & Znajek, *Mon. Not. R. astr. Soc.* **179**, 433–456 (1977), NASA ADS PDF fetched 2026-12-04 (https://articles.adsabs.harvard.edu/pdf/1977MNRAS.179..433B):

> “When a rotating black hole is threaded by magnetic field lines supported by external currents flowing in an equatorial disc, an electric potential difference will be induced. If the field strength is large enough, the vacuum is unstable to a cascade production of electron–positron pairs and a surrounding force-free magnetosphere will be established. Under these circumstances it is demonstrated that energy and angular momentum will be extracted electromagnetically.”

And, on beaming:

> “if the field lines have paraboloidal shape, the energy will be beamed along antiparallel directions as observations of both compact and extended radio sources seem to require.”

So the published jet mechanism needs (i) spin, (ii) magnetic flux supported by a disc, and (iii) a magnetosphere. A pure Gross–Pitaevskii superfluid has only (i), plus whatever hydrodynamic/acoustic analog of an ergoregion and horizon the drain produces.

The fluid analog itself is standard. **CITED** Visser, *Acoustic black holes: horizons, ergospheres, and Hawking radiation*, arXiv:gr-qc/9712010 (fetched 2026-12-04):

> “If the fluid is barotropic and inviscid, and the flow is irrotational (though possibly time dependent), then the equation of motion for the velocity potential describing a sound wave is identical to that for a minimally coupled massless scalar field propagating in a (3+1)–dimensional Lorentzian geometry.”

> “any region of supersonic flow is an ergo-region.”

For the draining-bathtub flow with velocity \(\vec{v}=(A\hat{r}+B\hat{\theta})/r\),

> “The ergosphere forms at \(r_{\rm ergosphere}=\sqrt{A^2+B^2}/c\).”

> “The acoustic event horizon forms once the radial component of the fluid velocity exceeds the speed of sound, that is at \(r_{\rm horizon}=|A|/c\).”

> “we are of course free to add an extra dimension by going to (3+1) dimensions and interpreting the result as a superposition of an ordinary vortex filament and a line source (or line sink).”

**CITED** Schützhold & Unruh, *Gravity wave analogs of black holes*, arXiv:gr-qc/0205099 (fetched 2026-12-04): the acoustic horizon “occurs if the velocity of the fluid exceeds the speed of sound within the liquid, [and] acts on sound waves exactly as a black hole horizon does.”

**CITED** Torres, Patrick, Coutant, Richartz, Tedford & Weinfurtner, *Observation of superradiance in a vortex flow*, arXiv:1612.06180 (fetched 2026-12-04): plane waves on water “are amplified after being scattered by a draining vortex. The maximum amplification measured in the experiment was 20%, obtained for 3.70 Hz waves, in a 6.25 cm deep fluid.” The sign of the wave energy is set by the fluid-frame frequency \(\omega_{\rm fluid}=2\pi f-m\Omega(r)\); the superradiant condition is \(2\pi f<m\Omega\). If a negative-energy part is absorbed, “the reflected part must come out with a higher positive energy.”

Those are the targets: look for a polar outflow (a jet), an ergo-region and horizon, and phonon amplification when \(\omega<m\Omega\).

---

## 2. Model (ASSUMED)

Defocusing Gross–Pitaevskii equation in units \(\hbar=m=g=n_0=1\), so the background density is 1, the speed of sound is \(c_s=\sqrt{n}\), and the healing length is \(\xi=1\). Chemical potential \(\mu=1\).

\[
i\,\partial_t\psi=\Bigl[-\tfrac12\nabla^2+|\psi|^2-\mu-i\Gamma(r)-i\sigma(r)\Bigr]\psi+i\sigma(r)\,\psi_{\rm bg}.
\]

- Absorbing spherical sink: \(\Gamma(r)=G_0\exp[-(r/R_s)^4]\) with \(R_s=1.5\) (ASSUMED). \(G_0\in\{0,1,4,16\}\).
- Quantized vortex line along \(z\): \(\psi=f(\rho,z,t)\,e^{i\ell\phi}\), \(\ell\in\{0,1,2\}\). This is an exact reduction of 3D GP for axisymmetric states. It **forbids** non-axisymmetric instabilities (Kelvin waves, vortex breakdown). That is a limitation, not a hidden assumption about nature.
- Sponge / reservoir for \(r>R_{\rm sp}=18\): \(\sigma\) ramps to \(\sigma_{\rm max}=0.5\) and relaxes \(\psi\) toward the static vortex (or uniform) profile \(\psi_{\rm bg}\), so the box is not emptied.
- Box: cylinder (really a \((\rho,z)\) half-plane with axisymmetric measure) of radius and half-height \(R=40\), grid spacing \(h=0.25\) (160×320 cells). Time step from a CFL bound on the Laplacian plus circulation term. The sink is switched on with a smoothstep over \(T_{\rm ramp}=20\) (ASSUMED) to limit the switch-on shock. Each background is evolved to \(T=200\).
- Controls: \(\ell=0\) (no rotation) and \(G_0=0\) (no sink), in combination.

This is Visser’s “vortex filament + line/point sink” analog, not a 3+1 Kerr metric. A vortex line has its swirl *strongest near the axis*, whereas Kerr frame-dragging is strongest at the equator. The geometric analogy is therefore imperfect, and that is stated as a limitation, not swept aside. A quantized vortex is nonetheless the natural way a superfluid carries rotation.

Fluxes are measured on spheres of radius 5, 8, 11 and 14, in 36 polar-angle bins. “Polar” means the caps \(\theta<30^\circ\) or \(\theta>150^\circ\); “equatorial” means \(60^\circ<\theta<120^\circ\). The diagnostic for a jet is an *outward* mass or energy flux concentrated on the caps, or an outward \(j_z\) along the axis (\(\rho<3\), \(2R_s<|z|<14\)).

Phonon pulses are evolved with the linearized Bogoliubov operator about a frozen background, launched as a radial Gaussian packet of width \(w=2.5\) at \(r=15\), with carrier \(k_0\in\{0.3,0.6,1.0\}\) and azimuthal number \(m\). The conserved (when \(\Gamma=\sigma=0\)) Bogoliubov norm is \(N=\int(|\alpha|^2-|\beta|^2)\,dV\); the reflection ratio \(R\) is the outgoing norm crossing \(r=7\) after the packet’s group-delay, divided by the incoming norm crossing the same sphere before that time. Energy of a narrow-band pulse equals \(\omega N\).

---

## 3. Numerics (h = 0.25)

Closed-system checks (`polar_jet_test.py checks --h 0.25`), no sink and no sponge, T=15:

| test | result | label |
|---|---|---|
| uniform background, relative mass drift | \(-1.86\times10^{-11}\) | DERIVED |
| uniform background, relative energy drift | \(-9.77\times10^{-7}\) | DERIVED |
| ℓ=1 vortex, relative mass drift | \(-2.04\times10^{-12}\) | DERIVED |
| ℓ=1 vortex, relative energy drift | \(-3.67\times10^{-6}\) | DERIVED |
| ℓ=1 imaginary-time residual | \(3.78\times10^{-11}\) | DERIVED |
| stationary vortex drift after t=2 | \(4.39\times10^{-11}\) | DERIVED |
| linear vs nonlinear (m=0, ε=10^{-4}, T=8), relative L2 | \(6.00\times10^{-5}\) | DERIVED |
| Bogoliubov-norm drift in that test | \(-1.86\times10^{-4}\) | DERIVED |

In the open (sink + sponge) background runs, the mass budget \(N(T)-N(0)+\int(\mathrm{drain}+\mathrm{sponge})\,dt\) leaves a residual between \(-0.020\) and \(0\) on \(N\sim4\times10^5\) (relative \(\sim5\times10^{-8}\)). Sphere-to-sphere inflow at late time agrees with the instantaneous drain rate to a few tenths of a percent (the residual oscillation is a weak acoustic ringing of the cavity, visible as the std of Q in the table below). Phonon-norm residuals are \(\sim10^{-10}\).

Two-grid comparison, h=0.125 vs h=0.25, for the four main draining backgrounds that were run to T=200 on both grids (the no-sink and ℓ=2 fine-grid runs were stopped early and are not used). All numbers **DERIVED**.

| (ℓ, G₀) | Q(r=8), h=0.25 | Q(r=8), h=0.125 | rel. diff. | polar/eq, coarse | polar/eq, fine | r_h pole, coarse / fine | r_h eq., coarse / fine | max outward j_z, both grids |
|---|---|---|---|---|---|---|---|---|
| (0, 1) | 22.101 ± 0.109 | 22.080 ± 0.105 | 0.10% | 1.00019 | 1.00009 | 0 / 0 | 0 / 0 | inward (−8.81×10^{-3}, −8.70×10^{-3}) |
| (0, 4) | 27.482 ± 0.129 | 27.568 ± 0.124 | 0.31% | 1.00023 | 1.00010 | 1.88 / 1.94 | 1.88 / 1.96 | inward (−1.10×10^{-2}, −1.09×10^{-2}) |
| (1, 1) | 9.673 ± 0.064 | 9.668 ± 0.064 | 0.06% | 0.77446 | 0.77477 | 2.88 / 3.81 | 0 / 0 | inward (−4.07×10^{-5}, −1.03×10^{-5}) |
| (1, 4) | 18.086 ± 0.097 | 18.165 ± 0.097 | 0.44% | 0.77174 | 0.77200 | 3.63 / 5.06 | 1.88 / 1.96 | inward (−7.56×10^{-5}, −1.92×10^{-5}) |

Inflow rates and the polar/eq ratio — the jet diagnostics — agree to a few tenths of a percent or better. The no-jet sign (strictly inward current) is the same on both grids. Equatorial horizon and ergo radii, when present, move by about 4%, which is a fraction of one coarse cell (h=0.25). Polar horizon radii along the vortex core are **not** converged (they move by 30–40%); c_s=√n is small and steep in the core, so the |v|>c_s surface there is a poor observable. Those polar r_h values are reported above for completeness and are not used in the verdict. A fine-grid phonon scattering run was not performed.

---

## 4. Background flow: no jet

All numbers in this section are **DERIVED** from the last 20 time units of each T=200 run, except radii (max of the |v|>c_s mask in the stated angular band, at t=T) and the one-point current extrema.

Q is the inward mass flux through a sphere (so Q>0 means drainage). “polar/eq” is the solid-angle average of \(r^2 j_r\) in the polar caps, divided by the same average in the equatorial band; a jet would make this *negative* (outward at the poles) or, failing that, would show a large outward \(j_z\) on axis.

| ℓ | G₀ | Q(r=8) | drain | polar/eq inflow | n_pol, n_eq (r=8) | r_horizon (pole, eq.) | r_ergo (pole, ~80°) | max outward j_r | max axial outward j_z |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0 | 0 | 0 | — | 1.000, 1.000 | 0, 0 | 0, 0 | 0 | 0 |
| 0 | 1 | 22.101 ± 0.109 | 22.174 | 1.000 | 0.999, 0.999 | 0, 0 | 0, 0 | −9.21×10^{-3} | −8.81×10^{-3} |
| 0 | 4 | 27.482 ± 0.129 | 27.513 | 1.000 | 0.999, 0.999 | 1.88, 1.88 | 1.88, 1.88 | −1.15×10^{-2} | −1.10×10^{-2} |
| 0 | 16 | 26.582 ± 0.126 | 26.581 | 1.000 | 0.999, 0.999 | 2.13, 2.13 | 2.13, 2.13 | −1.11×10^{-2} | −1.06×10^{-2} |
| 1 | 0 | 0 | 0 | — (fluxes ~0) | 0.842, 0.991 | 0, 0 | 13.92, 1.13 | 1.37×10^{-14} | −6.24×10^{-17} |
| 1 | 1 | 9.673 ± 0.064 | 9.706 | 0.774 | 0.842, 0.991 | 2.88, 0 | 13.92, 1.38 | −4.07×10^{-5} | −4.07×10^{-5} |
| 1 | 4 | 18.086 ± 0.097 | 18.124 | 0.772 | 0.841, 0.991 | 3.63, 1.88 | 13.92, 1.88 | −7.56×10^{-5} | −7.56×10^{-5} |
| 1 | 16 | 18.616 ± 0.101 | 18.623 | 0.772 | 0.841, 0.991 | 3.63, 2.13 | 13.92, 2.13 | −7.81×10^{-5} | −7.81×10^{-5} |
| 2 | 4 | 6.506 ± 0.043 | 6.528 | 0.510 | 0.600, 0.965 | 9.88, 1.88 | 13.92, 2.63 | −5.45×10^{-8} | −5.45×10^{-8} |

Reading this table in words:

1. **No axial jet.** Every draining run has strictly inward current on the axis (max outward \(j_z\) is negative). The no-sink vortex stays put (currents at 10^{-14} or smaller). There is no outward mass flux anywhere in \(3\le r\le 14\).

2. **No-rotation control is isotropic.** For ℓ=0 the polar/eq inflow ratio is 1.00019 to 1.00033 (last-20 mean). A non-spinning sink does not prefer the poles, as expected by spherical symmetry.

3. **A vortex *reduces* polar inflow**, it does not enhance it. For ℓ=1 the ratio is 0.774 (G₀=1) and 0.771–0.772 (G₀=4, 16). For ℓ=2 it falls to 0.510. The densities explain why: the vortex core leaves n≈0.84 (ℓ=1) or 0.60 (ℓ=2) in the polar cap at r=8, versus n≈0.99 on the equator. Less fluid, less current. The late-time ratio is stable (std 0.0005).

4. **A horizon appears when the drain is strong enough.** For a non-rotating sink, |v_r| exceeds c_s≈1 only for G₀≥4, at r_h=1.88 (G₀=4) and 2.13 (G₀=16). G₀=1 has a drain but no acoustic horizon — the inflow is subsonic. With a vortex, a *polar* horizon appears already at G₀=1 (r_h=2.88), because c_s=\(\sqrt{n}\) is smaller in the core; the equator still has no horizon at G₀=1 and picks one up at G₀≥4, at the same r_h as the non-rotating case.

5. **An ergo-region is present whenever there is a vortex**, even with no sink, as Visser says (“the sign of A is irrelevant in defining the ergosphere”). Along the equator the naive estimate is ρ ≲ ℓ/c_s ≈ ℓ. The measured equatorial-band radius is 1.13 (ℓ=1, G₀=0) and grows to 1.38–2.13 once a sink adds inflow; for ℓ=2, G₀=4 it is 2.63. The large *polar* ergo radius (13.92, hitting the r<14 measurement cap) is *not* a Kerr-like ergosphere. It is the vortex tube: a sphere of radius r whose pole still sits at cylindrical radius ρ=r sinθ≈0.04 r, where v_φ=ℓ/ρ is huge. Kerr frame-dragging is strongest at the equator and vanishes on the axis; this analog is the other way around. That is a structural limitation of a vortex-filament sink, not a numerical glitch.

  A grid caveat, stated plainly: the z-mesh is staggered and never sits on z=0, so the exact θ=90° bins undersample small r. The equatorial radii above are taken from the 80°–100° band (the 82.5° and 97.5° bins), not from the empty 87.5°/92.5° bins.

6. **Drain rate saturates and is reduced by circulation.** Raising G₀ from 4 to 16 does not increase Q (26.58 vs 27.48 at ℓ=0; 18.62 vs 18.09 at ℓ=1). A vortex lowers the drain (9.67 at ℓ=1, G₀=1 versus 22.10 without rotation) because the core is under-dense.

Background energy flux through r=8 is small (E_out ~ 10^{-3}–10^{-2}) and, for ℓ=1, G₀=1, is weaker in the polar cap than at the equator (1.81×10^{-4} vs 2.59×10^{-4} per steradian). It is not a polar energy beam.

---

## 5. Phonon scattering and superradiance

Seventy-five pulses on the h=0.25 backgrounds, with (ℓ, G₀) in {(0,0), (0,1), (0,4), (1,0), (1,1), (1,4)}. The ℓ=2, G₀=4 series is still running and is not used. R is outgoing Bogoliubov norm over incoming norm at r=7. A number R>1 is amplification. All R values below are **DERIVED**. The no-sink series is the numerical floor.

Bogoliubov frequency: ω=k√(k²/4+1) = 0.303, 0.626, 1.118 for k₀=0.3, 0.6, 1.0 (DERIVED). For a unit-density vortex, Ω(ρ)=ℓ/ρ², so the Torres condition ω<mΩ holds near the core when ρ<√(mℓ/ω). For ℓ=1, m=+1, k₀=0.3 that radius is ≈1.82, which overlaps the sink (R_s=1.5) and the polar horizon (2.88). For k₀=0.6 it shrinks to ≈1.26, mostly inside the core.

### 5.1 No-sink controls (should have R≈1)

| ℓ | G₀ | m | k₀ | R | R_polar | R_eq |
|---|---|---|---|---|---|---|
| 0 | 0 | 0 | 0.3 | 1.0001 | 1.000 | 0.999 |
| 0 | 0 | 0 | 0.6 | 0.9995 | 0.994 | 0.995 |
| 0 | 0 | 0 | 1.0 | 1.0001 | 0.974 | 0.986 |
| 0 | 0 | +1 | 0.3 | 0.9940 | 0.999 | 0.993 |
| 0 | 0 | +1 | 0.6 | 1.0025 | 1.006 | 0.999 |
| 0 | 0 | +2 | 0.3 | 0.9855 | 1.000 | 0.984 |
| 1 | 0 | +1 | 0.3 | 0.9912 | 1.004 | 0.997 |
| 1 | 0 | +1 | 0.6 | 1.0018 | 1.005 | 1.005 |
| 1 | 0 | 0 | 0.3 | 1.0009 | 0.727 | 1.137 |
| 1 | 0 | −2 | 0.6 | 0.9868 | 4.27 | 0.821 |

The integrated ratio stays within about 1.5% of 1 (0.9855 to 1.0025). The polar-only ratios can look wild (R_polar=4.27 for m=−2) when almost no norm goes through the caps (in-polar/eq ≈ 0.05); those bins are not a detection of anything. The fair floor for a claim of amplification is the *integrated* R, whose no-sink excess never exceeds 0.25%.

### 5.2 Non-rotating sink: absorption, no polar preference

With G₀=1 or 4 and ℓ=0, every channel has R<1. The sink is a dump, not an amplifier. Polar and equatorial ratios agree to a few parts in 10^3 for m=0 (isotropic packet). Higher |m| is absorbed less (centrifugal barrier). Examples: (G₀,m,k₀,R) = (1,0,0.3,0.484), (1,0,1.0,0.050), (1,+1,0.3,0.860), (1,+2,0.3,0.974), (4,0,0.6,0.276), (4,+1,0.3,0.610). No R>1.

### 5.3 Spinning sink: the weak G₀=1 excess does not survive a stronger drain

| m | k₀ | R (ℓ=1, G₀=1) | R (ℓ=1, G₀=4) | R (ℓ=0, G₀=1) | R (ℓ=1, G₀=0) | in the ω<mΩ core? |
|---|---|---|---|---|---|---|
| +1 | 0.3 | 1.0192 | 0.8573 | 0.8595 | 0.9912 | yes, ρ≲1.82 |
| +1 | 0.6 | 0.9518 | 0.7059 | 0.7378 | 1.0018 | only ρ≲1.26 |
| +1 | 1.0 | 0.7309 | 0.3433 | 0.4313 | 0.9975 | no |
| +2 | 0.3 | 0.9729 | 0.9619 | 0.9740 | 0.9727 | yes, but little flux reaches the core |
| +2 | 0.6 | 0.9823 | 0.9493 | 0.9642 | 0.9877 | marginal |
| +2 | 1.0 | 0.9669 | 0.8193 | 0.8613 | 1.0010 | no |
| 0 | 0.3 | 0.5858 | 0.4884 | 0.4837 | 1.0009 | no (m=0 never is) |
| 0 | 0.6 | 0.3955 | 0.3174 | 0.2824 | 0.9993 | no |
| −1 | 0.3 | 0.7444 | 0.5790 | 0.8595 (ℓ=0, |m|=1) | 0.9884 | no (counter-rotating) |
| −2 | 0.3 | 0.6051 | 0.4846 | — | 0.9845 | no |

The only integrated R above 1 in the whole set is ℓ=1, G₀=1, m=+1, k₀=0.3: R=1.0192 (R_polar=1.015, R_eq=1.024). The same wave is absorbed without rotation (R=0.860) and is neutrally scattered with rotation but no sink (R=0.991). On the stronger drain G₀=4, which has an equatorial acoustic horizon at r_h≈1.88–1.96, that channel is absorbed (R=0.8573), and every one of the 15 completed (ℓ=1, G₀=4) channels has R<1 (largest: R=0.9619 at m=+2, k₀=0.3, still below the no-sink floor of ~1). Counter-rotating waves are absorbed more strongly than co-rotating ones, which is the expected trend, but the reflected norm never exceeds the incident norm once a clear horizon is present.

A 1.9% excess on a single weak-drain point, which disappears when the drain (and the horizon) is strengthened, is not a detection of superradiance. It may be a collection-split artifact, or a throat-dissipation effect of the kind Torres notes can stand in for a horizon, that does not grow into amplification here. Either way, the phonon field is not a polar jet: even in that one channel the packet is equatorially weighted (in-polar/eq=0.097 incoming, 0.082 outgoing).

---

## 6. What is missing, and why a pure superfluid does not make a BZ jet

Blandford & Znajek extract spin energy electromagnetically, through magnetic field lines “supported by external currents flowing in an equatorial disc,” and they beam that energy only if those field lines open in a paraboloidal bundle along the axis. None of that is in the Gross–Pitaevskii equation. The ingredients this model would need, if one wanted a polar jet, are at least:

- a magnetic (or otherwise long-range, independently sourced) field with a poloidal component, or a charged / two-component superfluid that can support one;
- a disc-like current, not just a quantized vortex line;
- probably a closer analog of Kerr frame-dragging, \(v_\phi\propto\sin^2\theta/r^2\), rather than \(v_\phi=\ell/\rho\).

Those are **UNVERIFIED** extensions. The honest statement of this run is narrower: a repulsive superfluid with a rotating sink, on its own, drains inward at every angle and does not launch a polar outflow.

---

## 7. Limitations (stated, not hidden)

- Axisymmetric ansatz: no non-axisymmetric vortex instabilities, no m-mixing of the background, no 3D turbulence in the drain.
- Vortex-filament rotation, not Kerr rotation (ergo is polar-extended; see §4).
- Absorbing potential rather than a true open inner boundary; for G₀=1 there is often no acoustic horizon at the equator, so any superradiance there would be of the “dissipated in the throat” kind Torres discusses, not strictly of the horizon kind.
- Phonon pulses are linear (ε=10^{-3}); no back-reaction on the vortex, no stimulated cloud.
- Outer sponge can reflect a little; the no-sink R≈1 check bounds that.
- Equatorial radii undersampled at θ=90° by the staggered z-grid.
- Polar horizon radii along the vortex core are not converged (see §3). Flux ratios are.
- Fine-grid phonon scattering was not run. The ℓ=2, G₀=4 scattering series and the no-sink fine-grid backgrounds were not completed.

---

## 8. Suggested next test

Do not enlarge the box or raise G₀ in the hope of “finding a jet” in pure GP — the inflow pattern is already settled on two grids, and it is inward. The useful next step is to add the missing BZ ingredient in a controlled way: couple the same rotating sink to a poloidal vector potential (or a charged two-component GP / Gross–Pitaevskii–Maxwell system) and ask whether an axial Poynting or mass flux appears. A cheaper, still-honest variant is to replace the vortex line by a Kerr-like dragging profile \(v_\phi\propto\sin^2\theta/r^2\) and repeat the flux map; that tests the geometric limitation without yet adding electromagnetism. If the 1.9% G₀=1 excess is to be chased at all, it needs a controlled inner-boundary / no-split-time study, not a larger box; the G₀=4 series already argues against a growing superradiant signal.

---

## 9. Reproducibility

```
python3 docs/chatgpt/physics/polar_jet_test.py checks --h 0.25
python3 docs/chatgpt/physics/polar_jet_test.py bg --ell L --G0 G --h 0.25   # writes /tmp/polar/bg_*.json
python3 docs/chatgpt/physics/polar_jet_test.py scatter --bg bg_lL_GG_Rs1.5_h0.25 --m M --k0 K
python3 docs/chatgpt/physics/polar_jet_test.py report
```

Sources fetched this session (legal only): arXiv:gr-qc/9712010 (Visser), arXiv:gr-qc/0205099 (Schützhold–Unruh), arXiv:1612.06180 (Torres et al.), NASA ADS PDF of Blandford & Znajek 1977MNRAS.179..433B. No value was taken from memory.
