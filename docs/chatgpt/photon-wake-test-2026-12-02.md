# Photon wake vs ripple in a 4th-dimension fluid (2026-12-02)

Script: [physics/photon_wake_test.py](physics/photon_wake_test.py) (standard library only). Labels: **DERIVED**, **ASSUMED**, **CITED** (fetched 2026-12-02, or CITED in repo), **FITTED**, **UNVERIFIED**.

## Plain summary

A boat faster than the water waves leaves a V-shaped wake, and a jet faster than sound leaves a sonic boom. Making that wake costs the boat energy. If Dan's 4th-dimension fluid had waves slower than light, and light pushed on the fluid at all, every photon would leave a wake and slowly lose energy. We see photons with a million billion electron-volts arrive from the Crab Nebula, 6,500 light-years away, with nothing missing. So any such push must be fantastically weak, roughly 10³⁹ times weaker than ordinary electric forces, unless the fluid's waves are almost exactly as fast as light. That is so weak it could not affect anything we measure, including the attosecond delay in the paper. If instead the fluid's waves are as fast as light or faster, there is no wake at all, just a small ripple that travels along with the photon. That case is allowed, but it also leaves almost no fingerprint. **Verdict: a visible photon wake is excluded; an invisible one, or a ripple, is allowed but does nothing measurable.**

## Sources (fetched 2026-12-02)

- **Kelvin wake** (Wikipedia): wake lines at "arcsin(1/3) = 19.47°", and the shock angle "θ = arcsin(c/v). If c/v > 1 … no shockwave forms."
- **Frank–Tamm** (Wikipedia, after Jackson): dE/dx = (q²/c²)∫ ω(1 − c²/(v²n²)) dω (Gaussian units), "provided that β > 1/n(ω)."
- **LHAASO LIV** ([arXiv:2106.12350](https://arxiv.org/abs/2106.12350)): highest events 1.4 PeV (LHAASO J2032+4102) and 0.88 PeV (Crab). The "95% CL lower limits for the cutoff energy are 750 TeV and 1140 TeV." "The combined limit on the first-order LIV energy scale is about 1.42×10³³ eV … (M_pl ≈ 1.22×10²⁸ eV)." The processes tested are photon decay and splitting.
- **Fermi GRB 090510** ([arXiv:0908.1832](https://arxiv.org/abs/0908.1832)): "a 31 GeV photon … requiring for the first time a quantum-gravity mass scale significantly above the Planck mass." Vasileiou et al. ([arXiv:1305.3463](https://arxiv.org/abs/1305.3463)): "E_QG,1 > 7.6 times the Planck energy" (subluminal, 95% CL).
- **Vacuum Cherenkov, photon sector** (Klinkhamer & Schreck, [arXiv:0809.3217](https://arxiv.org/abs/0809.3217)): κ̃_tr "changes the phase velocity of light to √((1−κ̃_tr)/(1+κ̃_tr)) c." Updated two-sided bound ([arXiv:1310.5159](https://arxiv.org/abs/1310.5159)): "−2·10⁻¹⁶ < κ̃_tr < 6·10⁻²⁰" (2σ, from UHECR and TeV photons).
- **Distances:** Crab at "2.0 kiloparsecs" (2000 ± 500 pc; Wikipedia). 1 pc = 648 000/π au ≈ 30 856 775 814 913 673 m (IAU 2015 B2, via Wikipedia).
- **Repo (CITED earlier):** the Landau critical velocity must equal c within 7.4×10⁻²⁴ (Amaterasu proton), from [superfluid-superconducting-spacetime.md](superfluid-superconducting-spacetime.md).

## Results

1. **Geometry (DERIVED).** For c_s < c the wake is a Mach/Cherenkov cone with wavefront angle arcsin(c_s/c) to the path and emission angle arccos(c_s/c). For example, c_s = 0.9c gives 64.2° and 25.8°. A Kelvin-type 19.47° wedge needs a dispersive fluid with group speed equal to half the phase speed. For c_s ≥ c no wake can form.
2. **Energy loss (ASSUMED form, DERIVED result).** Adapting Frank–Tamm with q² → α_g ħc, v = c and phase speed c_s, and cutting off at ħω_max = E_γ:
   dE/dx = α_g (1 − c_s²/c²) E² / (2ħc), so the loss length is L = 2ħc / (α_g (1 − c_s²/c²) E).
   Crab photons above 750 TeV arrive uncut over 6.17×10¹⁹ m, which gives
   **α_g (1 − c_s²/c²) < 8.5×10⁻⁴²** (order of magnitude).
   At that limit, a 1 keV photon would need about 10¹⁵ pc (longer than the observable universe) to lose its energy.
3. **Window (DERIVED).** A wake can exist but stay unobservable only if α_g(1 − c_s²/c²) ≲ 10⁻⁴¹. That is either a coupling about 10⁻³⁹ times smaller than electromagnetism's α ≈ 1/137, or c_s within that fraction of c.
4. **Dispersion (DERIVED, order of magnitude; ASSUMED KK log factor ≤ 10).** The loss implies a constant Im n = α_g(1 − β_s²)/4 < 2×10⁻⁴². Kramers–Kronig then gives |Re n − 1| < ~2×10⁻⁴¹. GRB 090510 timing allows |Δv/c| < 3.3×10⁻¹⁹ at 31 GeV, and LHAASO allows E/E_LIV1 = 7×10⁻¹⁹ at 1 PeV. **The survival bound is about 10²² times stronger than timing**, so a wake would not show up in GRB delays.
5. **Ripple case, c_s ≥ c (CITED + DERIVED).** There is no radiation and no energy loss. The co-moving ripple dresses the photon and can shift its speed. That is constrained like κ̃_tr: −2×10⁻¹⁶ < κ̃_tr < 6×10⁻²⁰, so |Δv/c| ≲ 10⁻¹⁶–10⁻¹⁹. If charged matter also couples, a 244 EeV proton must stay subsonic, which forces c_s ≥ c(1 − 7.4×10⁻²⁴). Fluid waves faster than c that couple to matter would carry signals faster than light (UNVERIFIED consequences: causality and preferred frame).
6. **Link to the paper's release delay (DERIVED).** Producing τ_c = 0.35–0.9 as along an atomic-scale photon path (~10⁻¹⁰ m) needs |n − 1| ≈ 1–2.7. That is **excluded by a factor of about 10⁴¹**. A photon wake cannot be the release delay, so the delay must belong to matter, consistent with earlier repo findings.

## Verdict

- **c_s < c with an observable wake: EXCLUDED** (UHE photon survival, α_g(1 − c_s²/c²) < ~10⁻⁴¹).
- **c_s < c with a negligibly weak wake: allowed, but unobservable and inert.**
- **c_s ≥ c (ripple): allowed.** It predicts no energy loss and at most a tiny photon-speed shift, bounded at 10⁻¹⁶–10⁻¹⁹. It is untestable beyond those bounds unless the coupling is found elsewhere.
- **No contribution to τ_c** in any case.

## Next tests

1. Replace the ASSUMED cutoff ħω_max = E_γ with the real kinematics of γ → γ + phonon for a given fluid dispersion. The bound could tighten or loosen by powers of (c − c_s)/c.
2. Use the J2032+4102 1140 TeV cutoff limit once a counterpart distance is fetched, and extragalactic TeV sources for longer baselines.
3. If the fluid is non-Newtonian, c_s depends on shear and amplitude. Check whether a photon's tiny field could ever reach a shear-thinning regime with c_s < c (it would need a coupling above the bound, so this is probably moot).
