# Ramp-time law for the barrier-switch release delay (PHY-79, 2026-12-05)

- **Question (Dan):** can the attosecond pulse-duration test be turned into a specific number — how the extra delay should grow when the XUV pulse is lengthened — and can that number be derived, not just read off a short scan?
- **Builds on:** [phase-switch-tau-c](phase-switch-tau-c-2026-12-04.md) (PHY-71, commit 2600518), [delay-trends-vs-data](delay-trends-vs-data-2026-12-05.md) (PHY-77, commit d7e6d2d). PHY-77 found that pulse-duration dependence is the one trend standard photoemission theory does not already predict, and that no such data exist.
- **Script:** [physics/ramp_time_law.py](physics/ramp_time_law.py) (NumPy only; stages `analytic`, `uniform`, `robust`, `noise`, `field`, `exp`, `report`). **Tables:** [physics/ramp_time_law_results.txt](physics/ramp_time_law_results.txt). **Checkpoints:** `/tmp/ramp` (not committed). Fixed seeds. The exponent is fitted to simulation output only as a **check** against the analytic law, never tuned to the 0.35–0.9 as window.
- **Labels:** DERIVED (computed or proved here), CITED (quoted from a source fetched 2026-12-05, §7), REPO(commit) (carried from an earlier committed result), ASSUMED (modelling choice), FITTED (a scale chosen to match the window), UNVERIFIED. No tuning.

## 0. Verdict (plain)

1. **The slow-ramp law is $D \propto T_r^{1/3}$** for the PHY-71 first-order (barrier) switch, which is a saddle-node / fold (DERIVED, CITED). A drive swept slowly through threshold produces a bottleneck whose duration is $D = y_\star\,(a^2 v)^{-1/3}$, with $y_\star = 2.338107410459767$ the negative of the first zero of the Airy function Ai, $a = 2\gamma$ the linear damping rate at the fold, and $v = (r_\mathrm{in}-r_\mathrm{out})/T_r$ the sweep rate. Equivalently $D = A\,T_r^{1/3}$ with a parameter-free prefactor $A = y_\star\,(2\gamma)^{-2/3}(\Delta r)^{-1/3}$ in model units. The same $T_r^{1/3}$ (or, in the parameter, $v^{2/3}$) scaling is the classical slow-passage result of Haberman 1979, as derived in open sources fetched this session (Li, Ye, Qian & Huang 2019; Bergeot, Berglund & Zogheib 2026; Chu, Lin & Tsai 2023).
2. **The fast-ramp limit is the static quench delay**, independent of $T_r$ to leading order (DERIVED). The crossover is $T_c = \Delta r\, y_\star^{3/2}/(a\,\delta_1^{3/2})$, the ramp time at which the Airy delay equals the remaining time from threshold to the end of the ramp. For the reference parameters ($\gamma=0.3$, $r$: $-1\to 2$) this is $T_c = 17.88\,\hbar/\mu$. The $T_r^{1/3}$ law holds for $T_r \gg T_c$; for $T_r \ll T_c$ the delay sits at the sudden-switch value ($D_{10\%}=2.99\,\hbar/\mu$).
3. **The uniform-mode numerics confirm the law** over nine decades (DERIVED, check). On $T_r\in[10^5,10^9]$ the fitted exponent is $p=0.3325$–$0.3329$ (target $1/3\approx 0.3333$). Fixing $p=1/3$ gives $A/A_\mathrm{pred}=1.0023$ (10% level) and $1.0025$ (30% level). At $T_r=10^9$, $D/D_\mathrm{pred}=1.004$ and $1.001$. A noiseless 2D field with no disk edge reproduces the uniform delays to four figures; a finite lock-disk and additive noise both cut the delay and can destroy the power law.
4. **For the helium experiment, a factor-of-3 pulse pair gives $D(3T)/D(T)=3^{1/3}\approx 1.442$ in the slow regime** (DERIVED, under the ASSUMED mapping $T_r=$ XUV duration). If the 0.35–0.9 as window is the extra delay already at the short (~200 as) pulse, the difference is $\Delta D=0.155$–$0.398$ as. PHY-77's proposed 0.2 as precision is only $0.5$–$2.0\,\sigma$ on that interval: it can see the top of the window, but it cannot falsify the bottom. Three-sigma coverage of the whole window needs $\sigma\simeq 0.04$–$0.13$ as on a 3× pair, or $\sigma\simeq 0.2$ as on a 10× pair ($\Delta D=0.40$–$1.04$ as).
5. **An honest tension of scales.** If instead the window is the *static* switch delay (the PHY-71 fitting), then 200 as and 600 as pulses already sit deep in the slow regime and the extra delay would be $3.4$–$6.3$ as at 200 as and $\Delta D=1.5$–$2.9$ as for a 3× pair — in tension with, or already past, PHY-77's residual bound of $1.7$ as ($1/E$ form) or $3.6$ as ($E^{-1/2}$ form) at 95%. The only way to keep the extra delay inside both the window and that bound, under the pulse-duration mapping, is the slow-ramp reading, which FITTED-forces $\mu\sim 37$–$155$ keV ($\hbar/\mu\sim 4$–$18$ zs). That scale was not derived.
6. **PHY-71's quoted $5.7\times$ ramp growth was mostly the time to reach threshold, not this law** (DERIVED from REPO numbers). Those runs used the second-order (continuous) switch and measured from ramp start. After subtracting the threshold time the residual delays are $0.67$, $0.70$ and $-0.19\,\hbar/\mu$ — not a $T_r^{1/3}$ bottleneck. The $T_r^{1/3}$ law is a property of the first-order (barrier, saddle-node) variant, which is the one the derivation chain calls a barrier switch.

**Bottom line.** If release is an overdamped barrier switch and the XUV envelope is the ramp, the extra delay in the slow-ramp regime must grow as the cube root of the pulse duration: a 3× longer pulse raises it by about 44%. That is a sharp, parameter-free shape prediction. Its absolute size in attoseconds is not. The 0.2 as precision proposed earlier is marginal for a 3× pair in the 0.35–0.9 as window; a non-detection at $0.1$ as on that pair, after chirp correction and with time zero at the pulse centroid, would falsify the switch throughout the window.

## 1. Analytic derivation

Each step is numbered and labelled.

1. **M1 (ASSUMED, REPO 2600518).** The first-order PHY-71 switch in uniform mode is $n'=-2\gamma n\,\mu(n;r)$ with $\mu=r-2n+n^2$. The ordered spinodal $r=1$, $n_\star=1$ is a saddle-node: $\mu(n,1)=(n-1)^2$. Locked equilibrium is $n=1+\sqrt{1-r_\mathrm{out}}$; a linear ramp $r:\,r_\mathrm{out}\to r_\mathrm{in}$ over time $T_r$ crosses threshold at a known instant $t_\mathrm{th}$.
2. **D1 (DERIVED, local normal form).** Write $x=n-1$ and $\delta=r-1$. Then $\mu=x^2+\delta$ exactly, and $x'=-2\gamma(1+x)(x^2+\delta)$. In the bottleneck ($x$ and $\delta$ small) this is $x'=-a(x^2+vs)$ with $a=2\gamma$ and $s=t-t_\mathrm{th}$, $v=(r_\mathrm{in}-r_\mathrm{out})/T_r$.
3. **D2 (DERIVED, scaling).** The unique scaling that balances all three terms is $s=\mu u$, $x=(v/a)^{1/3}X$, $\mu=(a^2 v)^{-1/3}$, reducing the equation to the parameter-free Riccati equation $X'=-(X^2+u)$.
4. **D3 (DERIVED + CITED).** $X=\varphi'/\varphi$ converts the Riccati equation to $\varphi''+u\varphi=0$, which is Airy's equation in $z=-u$. The unique solution that tracks the stable branch as $u\to-\infty$ is $\varphi(u)\propto \mathrm{Ai}(-u)$. It blows up at the first zero of Ai, $u=y_\star$, where $y_\star=2.338107410459767$ (CITED Bergeot, Berglund & Zogheib, arXiv:2512.10460, Eq. (2.7); the same 2.338 appears in Li et al. 2019, PMC6836434). An independent integration of Airy's ODE from the WKB tail, done in the script, reproduces $y_\star$ to a relative error of $4\times 10^{-16}$ (DERIVED). Therefore the post-threshold delay is
   $$
   D_\mathrm{slow}=y_\star\,(a^2 v)^{-1/3}=y_\star\,(2\gamma)^{-2/3}\Bigl(\frac{\Delta r}{T_r}\Bigr)^{-1/3}.
   $$
   This is $D\propto T_r^{1/3}$, or, in the bifurcation parameter, a delay of order $v^{2/3}$ past the static fold (CITED Chu et al., arXiv:2311.07242: “the delay is proportional to the two-thirds power of the sweep rate”; Bergeot et al.: “after a delay of order $\varepsilon^{2/3}$”). Li et al. give the equivalent open-form $\tau_\ast-\hat\tau\simeq 2.338\,(\lambda V)^{-1/3}$ and cite Haberman 1979 as the source of the delayed saddle-node analysis. Haberman's SIAM text itself is paywalled; it was not fetched. The formulae used here come from the open sources just named.
5. **D4 (DERIVED, fast-ramp and crossover).** For a sudden quench to a final depth $\delta_1=r_\mathrm{in}-1$, starting at the fold, the bottleneck time to $x\to-\infty$ is $\pi/(2a\sqrt{\delta_1})=\pi/(4\gamma\sqrt{\delta_1})$ (REPO PHY-71 §3; recovered here). For a general fast ramp the system does not track the branch, and $D$ approaches the static delay from the locked state (numerically $D_{10\%}(T_r=0)=2.987$). The Airy layer lasts a time $\mu=(a^2 v)^{-1/3}$; the remaining ramp time after threshold is $\delta_1/v$. Setting them equal defines
   $$
   T_c=\Delta r\, y_\star^{3/2}\big/(a\,\delta_1^{3/2}).
   $$
   For $T_r\gg T_c$ the fold is passed slowly and D3 holds; for $T_r\ll T_c$ the drive has already reached its final value before the bottleneck completes, and $D\to D_\mathrm{static}$.
6. **D5 (DERIVED, delay definition).** Throughout, $D$ is measured from the instant the drive crosses $r=1$, not from the start of the ramp (ASSUMED, but necessary). Measuring from ramp start adds a trivial term $(r_c-r_\mathrm{out})/\Delta r\cdot T_r$ (two-thirds of $T_r$ for the reference $r$: $-1\to 2$). That linear piece is a choice of time zero, not a property of the switch. Attosecond experiments use a pulse-centroid / streaking time zero, which corresponds to the threshold-referenced $D$ only under the ASSUMED envelope-to-ramp map of §3.

**What this is not.** The Kibble–Zurek freeze-out time $\hat t\sim(\tau_0\tau_Q^{z\nu})^{1/(1+z\nu)}$ (CITED del Campo & Zurek, arXiv:1310.1600, Eq. after their Fig. 1) is the lag for a *continuous* transition, and its exponent depends on the equilibrium critical exponents. Mean-field Model A has $z\nu=1$, hence $\hat t\sim T_r^{1/2}$, a different law for a different bifurcation. It is cited only to keep the two mechanisms distinct. The PHY-71 second-order (continuous) switch is in the KZ class, not the saddle-node class; see §2.3.

## 2. Numerical check (PHY-71 machinery)

### 2.1 Uniform first-order mode (deterministic)

Reference parameters: $\gamma=0.3$, $r$: $-1\to 2$, levels 10% and 30% of $n_\mathrm{lock}$. Ramp times $T_r=0$ and $\log$-spaced from $10^{-1}$ to $10^9$ (nine decades; the brief asked for at least 1.5). Integrator: adaptive Dormand–Prince with event location. For $T_r>10^3$ the ODE is started on the stable branch 60 Airy times before threshold (the pullback attractor); a full-ramp check at $T_r=10^3$ and $10^4$ agrees to 12 figures.

- Fast side: $D_{10\%}(0)=2.987$, and $D$ stays within 2% of that value for all $T_r\le 1$, as D4 requires.
- Crossover: $T_c=17.88$. $D/D_\mathrm{pred}$ has a shallow minimum $\approx 0.83$ near $T_r\sim 10$, then rises toward 1.
- Slow side, $T_r\ge 10\,T_c$, fit $D=A T_r^p+C$ and $D=A T_r^p+C+E T_r^{-1/3}$ (the first correction from $n=1+O(v^{1/3})$ at the fold). On $T_r\in[10^5,10^9]$ both fits give $p=0.3325$–$0.3329$. Fixing $p=1/3$ on the whole slow branch returns $A/A_\mathrm{pred}=1.0023$ (10%) and $1.0025$ (30%). At $T_r=10^9$, $D/D_\mathrm{pred}=1.0042$ and $1.0009$.
- The exponent uncertainty is a model-form / window systematic, not a statistical error: the data are a deterministic ODE. The slowest-decade spread $0.3325$–$0.3329$ is the honest range. A raw local slope $d\ln D/d\ln T_r$ is still $0.358$ at $T_r\sim 400$ and only reaches $\approx 0.326$ by $T_r\sim 10^5$, so a short scan over 1.5 decades near $T_c$ will read a biased exponent; the nine-decade run is what makes the check clean.

### 2.2 Robustness (damping, drive shape, inertia)

- **Damping.** $\gamma\in\{0.1,0.3,1,3\}$: offset-fit $p=0.3295$–$0.3315$ on $T_r\in[10 T_c,10^8]$, with $A$ within 8% of the $\gamma$-dependent $A_\mathrm{pred}$ (the residual is the same slow approach as in §2.1). The exponent is insensitive to $\gamma$; the prefactor and the crossover $T_c\propto 1/\gamma$ are not.
- **Drive shape.** A $\sin^2$ (raised-cosine) ramp over the same $T_r$, and a Gaussian pulse envelope $r=r_\mathrm{out}+(r_\mathrm{in}-r_\mathrm{out})\exp(-t^2/2\sigma^2)$ with $r_\mathrm{pk}=2$, both still switch and give $p\approx 0.31$–$0.32$ on the windows scanned — consistent with $1/3$ once the shorter dynamic range is allowed for. A near-threshold Gaussian ($r_\mathrm{pk}=1.02$) does **not** switch at $\sigma=10$ or $30$, and only switches for $\sigma\ge 100$. So a pulse that barely clears threshold can fail to release if it is too short. That is a real, non-universal caveat for a barely-above-threshold drive, not a failure of the law when the drive clearly crosses.
- **Inertia.** The PHY-71 model is overdamped (first order in time). If the medium has inertia, the normal form is $x''+\eta x'=-(x^2+vt)$. Purely inertial ($\eta=0$) gives local slopes $0.200$–$0.226$, i.e. $D\propto T_r^{1/5}$ (DERIVED by the same scaling: $s\sim v^{-1/5}$). Finite $\eta$ crosses over: slow sweeps ($v\ll\eta^5$) recover $1/3$, fast sweeps recover $1/5$. At $\eta=10$ the scanned range is entirely $p=0.333$; at $\eta=0.1$ the local slope falls from $0.314$ (slow) to $0.225$ (fast). **The $1/3$ exponent is therefore robust to the damping rate and to the drive shape, but not to underdamped / inertial dynamics.** If the microscopic medium supports a second time derivative, the experiment could see an exponent anywhere between $1/5$ and $1/3$. PHY-71, as written, predicts $1/3$.

### 2.3 Noise

In Airy units the scaled noise intensity is $s=\sigma(av)^{-1/2}\propto T_r^{1/2}$. **Slower ramps are more noise-sensitive** (DERIVED). An Euler–Maruyama ensemble (4000 paths) of $dy=-(y^2+u)\,du+s\,dW$ gives: for $s\le 0.3$ the mean escape stays within 3% of $y_\star$ and no path jumps before threshold; at $s=1$ the mean drops to $2.02$ with a 0.2% early-escape fraction; at $s=2$ the early-escape fraction is 18% and the mean is $1.14$; at $s=4$, 77% escape before threshold and the mean is negative. So above a threshold $s\sim O(1)$ the deterministic $T_r^{1/3}$ law is lost, and the apparent delay can fall with $T_r$ or go negative (release before the drive reaches threshold). This matches the “noise intensity scaling like $\sqrt{\varepsilon}$” threshold of the fast-variable-noise literature (CITED Bergeot et al., discussing Berglund & Gentz).

### 2.4 2D field (PHY-71 `Field` class, unchanged integrator)

The first-order switch on the same $96\times 96$ (or $128\times 128$) lattice, disk radius $R=8\xi$ unless noted, five seeds at the reference noise $T=10^{-3}$.

- **No disk, no noise** (`g0.3_nodisk_T0`): $D_{10\%}(64,256,1024,4096,8192)=8.725,\,14.816,\,24.223,\,38.655,\,48.591$, against the uniform values $8.725,\,14.816,\,24.223,\,38.655,\,48.591$. Agreement to four figures. This is the field-level confirmation of D3.
- **No disk, weak noise** ($T=10^{-4}$): still tracks the uniform curve (at $T_r=8192$, $49.013\pm 0.002$ vs $48.591$). At the PHY-71 default $T=10^{-3}$, a downward drift appears at the largest $T_r$ ($43.67$ vs $48.59$ at $8192$), as §2.3 warns.
- **Finite lock-disk.** A disk of radius $8\xi$ or $16\xi$ in an ordered surround switches partly from the edge, so $D$ is systematically smaller ($R=8$, $T=0$, $T_r=8192$: $39.87$ vs $48.59$) and a single power-law fit over $T_r=64$–$8192$ is not stable (apparent $p$ from $0.11$ to $0.39$ depending on window, noise and $R$). Local slopes start near $1/3$ and often fall at the largest $T_r$. This is an honest limitation of a compact “lock” region, not a failure of the local saddle-node law.
- **Stronger noise** ($T=10^{-2}$ and $10^{-1}$): delays turn over and then go negative at large $T_r$ (premature switching), matching the $s\propto T_r^{1/2}$ scaling. A noisy compact region can produce the *opposite* of the deterministic trend.

### 2.5 Re-reading the PHY-71 ramp scan (REPO 2600518)

Those three second-order points, measured from ramp start, were $0.67$, $1.70$ and $3.81\,\hbar/\mu$ at $T_r=0,2,8$. The continuous-switch threshold sits at mid-ramp, so the delays past threshold are $0.67$, $0.70$ and $-0.19$. The quoted $5.7\times$ growth is almost entirely the waiting time for the drive to reach threshold, plus, on the last point, a track-the-branch effect that crosses the 50% level *before* threshold. That scan does not test, and does not exhibit, the $T_r^{1/3}$ saddle-node law.

## 3. Translation to the helium experiment

**Mapping (ASSUMED).** The XUV pulse duration $\tau_\mathrm{XUV}$ is identified with the model ramp time $T_r$ (or with the Gaussian $\sigma$ for a pulse envelope). This is a choice, not a derivation. If two pulses have the same shape, a duration ratio $q$ is a ramp-time ratio $q$, and the predicted delay ratio $q^{1/3}$ does not depend on the conventional prefactor (FWHM vs rise time vs $\sigma$). The reference pair is PHY-77's example: $\sim 200$ as vs $\ge 600$ as at fixed central energy, chirp measured and corrected, $\sigma_\mathrm{diff}\simeq 0.2$ as on the delay *difference*. Time zero must be the pulse centroid, not the formal start of the envelope: a start-referenced definition adds a linear piece $\sim (2/3)\kappa(600-200)=267\kappa$ as, which would swamp the sub-as signal.

**Slow-ramp (window) reading (FITTED scale, DERIVED shape).** Take the 0.35–0.9 as window to be the extra delay already present at the short pulse, and assume the experiment sits in $T_r\gg T_c$. Then:

| Quantity | Overdamped ($p=1/3$) | Inertial ($p=1/5$), for contrast |
|---|---|---|
| $D(3T)/D(T)$ | $3^{1/3}=1.442$ | $3^{1/5}=1.246$ |
| $\Delta D$ if the short pulse is in the window | $0.155$–$0.398$ as | $0.086$–$0.221$ as |
| $\Delta D$ if the long pulse is in the window | $0.107$–$0.276$ as | $0.069$–$0.178$ as |
| Span | $0.107$–$0.398$ as | $0.069$–$0.221$ as |
| Significance at $\sigma=0.2$ as | $0.54$–$1.99\,\sigma$ | $0.35$–$1.11\,\sigma$ |
| $\sigma$ needed for $3\sigma$ on the span | $0.036$–$0.133$ as | $0.023$–$0.074$ as |

The actual uniform curve, evaluated at the Airy-fitted scales, gives ratios $1.431$ and $1.432$ and $\Delta D=0.158$, $0.410$ as — a 1% correction to $3^{1/3}$, negligible next to the window span. A factor-of-5 pair raises $\Delta D$ to $0.25$–$0.64$ as ($1.2$–$3.2\,\sigma$ at 0.2 as); a factor-of-10 pair to $0.40$–$1.04$ as ($2.0$–$5.2\,\sigma$).

Under this reading the FITTED medium scale is $\hbar/\mu=0.0043$–$0.018$ as ($\mu=155$–$37.5$ keV), with $T_c=0.076$–$0.31$ as and $T_r/T_c=640$–$2600$ at 200 as, so the experiment would indeed be deep in the slow regime. That $\mu$ is not derived; it is what puts $D(200\,\mathrm{as})$ in the window given the Airy prefactor.

**Static-window reading (FITTED to $D(T_r=0)$, DERIVED then).** If instead the window is the sudden-switch delay, as in PHY-71's $\mu/F$ fitting, the same mapping puts 200 as pulses already at $T_r/T_c\sim 40$–$100$. The uniform curve then predicts an extra delay of $3.38$ as (window $0.35$) or $6.28$ as (window $0.90$) at 200 as, and $\Delta D=1.50$ or $2.87$ as for 200 vs 600 as. Both 200 as values sit at or beyond PHY-77's residual bound ($1.7$ as at 95% for a $1/E$ leftover, $3.6$ as for $E^{-1/2}$). So this reading is already in tension with existing helium residuals, under the ASSUMED duration-to-$T_r$ map. It is not a proof against the switch — the mapping could be wrong, or only a fraction of the pulse duration may act as $T_r$ — but it is a real constraint.

**Does 0.2 as precision resolve it?** On a 3× pair, in the slow-window reading: only marginally, and only at the top of the window. It does not resolve the bottom ($0.11$–$0.16$ as) at $3\sigma$. On a 10× pair, 0.2 as would be $2$–$5\sigma$ across the window and would be enough. In the static-window reading the signal would already be several attoseconds and 0.2 as would be ample — but that reading conflicts with the existing residual bound.

## 4. What is and is not universal

**Universal (in the overdamped saddle-node class):** the exponent $1/3$, the Airy prefactor $y_\star$, and the existence of a crossover to a $T_r$-independent static delay. These are properties of the fold, not of $\gamma$, of the 10% vs 30% threshold, or of a linear vs smooth vs clearly-above-threshold Gaussian drive.

**Not universal:**

- The damping $\gamma$ and the drive depths $(\Delta r,\delta_1)$ set $A$ and $T_c$, not $p$.
- Inertia can replace $1/3$ by $1/5$, or by a crossover between them.
- Additive noise, once $s\gtrsim 1$, can flatten, invert, or make negative the apparent delay, and because $s\propto T_r^{1/2}$ this happens first for the *longer* pulses.
- A compact lock region can switch from its edge, cutting $D$ and biasing a short-window exponent.
- A pulse that only just exceeds threshold can fail to switch if it is too short.
- The map from XUV duration to $T_r$, and the identification of experimental time zero with $t_\mathrm{th}$, are ASSUMED.
- The absolute delay in attoseconds is FITTED, in either scale reading.

## 5. Falsification

Stated before any new data, and assuming the ASSUMED map $T_r=\tau_\mathrm{XUV}$, chirp correction, and time zero at the pulse centroid:

- **Primary (overdamped saddle-node, slow-window reading).** A residual delay (experiment minus standard EWS + Coulomb–laser coupling + correlation theory) that does not grow with pulse duration, at a precision better than the predicted $\Delta D$, falsifies the switch. Concretely: $|\Delta D|<0.1$ as between durations a factor of 3 apart (e.g. $\sim 200$ as vs $\ge 600$ as) would exclude the law throughout the 0.35–0.9 as window (the minimum predicted $\Delta D$ is $0.107$ as). Absence at $\sigma\lesssim 0.04$ as on a 3× pair, or at $\sigma\lesssim 0.2$ as on a 10× pair, would be a $\gtrsim 3\sigma$ exclusion across the whole window.
- **PHY-77's 0.2 as on a 3× pair** is not by itself a falsification of the lower window; it is a $0.5\sigma$ test there and a $\sim 2\sigma$ test at the top.
- **Wrong-sign dependence** (the residual *falling* as the pulse lengthens), after chirp correction, falsifies the deterministic law. It could still be noise-induced early switching (§2.3–2.4); that reading would itself be testable by checking whether the long-pulse residual moves *earlier* than threshold and whether its scatter grows as $T_r^{1/2}$.
- **A linear-in-duration shift of order the pulse length itself** is a time-zero or envelope artefact, not a test of the switch.
- **The inertial alternative** ($p=1/5$) is harder: $\Delta D=0.07$–$0.22$ as on a 3× pair, below 0.2 as at the low end. It would need the tighter precision or the longer lever arm.

## 6. Limitations

- The analytic law is for an overdamped, spatially uniform (or large) first-order switch. The 2D field confirms it only when the lock region is the whole box and the noise is small. A small disk, or PHY-71's default noise at the largest ramps, does not give a clean $1/3$.
- No 3D hopfion, no second-order-in-time GP inertia in the PHY-71 field runs, and no coloured or multiplicative noise.
- The Airy prefactor was confirmed on the normal form and the PHY-71 uniform ODE; the compact-disk field was not claimed as a measurement of $y_\star$.
- Haberman 1979 was not read in full (paywalled). The scaling and the value of $y_\star$ used here come from open sources fetched this session (§7).
- The XUV-to-$T_r$ map, and therefore every attosecond figure in §3, is ASSUMED. A derived map from a realistic pulse onto the medium's drive remains open (UNVERIFIED).

## 7. Sources fetched this session (CITED, 2026-12-05)

- **Li, Ye, Qian & Huang**, “Time-dependent saddle-node bifurcation: Breaking time and the point of no return…”, *Physica D* **395**, 7–14 (2019), [PMC6836434](https://pmc.ncbi.nlm.nih.gov/articles/PMC6836434/). Quote: “the time of no return is given by $t_\ast\approx 1+2.338\,\alpha^{-1/3}$”; “for the original system … $\tau_\ast-\hat\tau\simeq 2.338\,(\lambda V)^{-1/3}$”. Cites Haberman 1979 as Ref. 30.
- **Haberman**, “Slowly varying jump and transition phenomena associated with algebraic bifurcation problems”, *SIAM J. Appl. Math.* **37**, 69–106 (1979), doi:10.1137/0137006. Abstract (SIAM page, fetched): local scaling at a slowly passed jump yields Painlevé transcendents; for first-order equations the solution “approaches the equilibrium, describing the slow evolution through such a jump.” Full text not fetched (paywalled).
- **Bergeot, Berglund & Zogheib**, “The dynamic saddle-node bifurcation with noise on the slow variable”, arXiv:2512.10460v2 (21 April 2026). Quotes: “If $\varepsilon$ denotes the time scale separation, the fast variable is known to track the stable part of the critical manifold at a distance that grows up to order $\varepsilon^{1/3}$ … After a delay of order $\varepsilon^{2/3}$, the fast variable quickly exits.” Eq. (2.7): $y^\star=2.338107410459767\ldots$ “is the negative of the largest zero of the Airy function Ai.” Also: noise on the fast variable has a threshold “scaling like $\sqrt{\varepsilon}$.”
- **Chu, Lin & Tsai**, “Slow Passage through a Saddle-Node Bifurcation in Discrete Dynamical Systems”, arXiv:2311.07242 (13 Nov 2023). Quote: “the delay is proportional to the two-thirds power of the sweep rate constant $\varepsilon$.”
- **del Campo & Zurek**, “Universality of Phase Transition Dynamics…”, arXiv:1310.1600. Freeze-out $\hat t\sim(\tau_0\tau_Q^{z\nu})^{1/(1+z\nu)}$; cited only to distinguish Kibble–Zurek (continuous transitions) from the saddle-node bottleneck.
- **NIST CODATA** (physics.nist.gov/cgi-bin/cuu/Value?hbarev), fetched 2026-12-05: $\hbar=6.582119569\times 10^{-16}$ eV s.
- **REPO carried:** PHY-71 model, $T_c$ window 0.35–0.9 as, and the three second-order ramp points (2600518); PHY-77 pulse-duration experiment, 0.2 as precision, 200 vs $\ge 600$ as example, and residual bounds $1.7$ as / $3.6$ as (d7e6d2d).

## Erratum (PHY-82, 2026-12-05)

- §0 item 4 and §5 said that σ ≃ 0.2 as on a 10× pair gives 3σ coverage of the whole window. It does not. For a 10× pair, ΔD = 0.404–1.039 as if the window is the short-pulse delay (0.188–0.482 as if it is the long-pulse delay), so σ = 0.2 as is **2.0σ** at the bottom and 5.2σ at the top; 3σ at the bottom needs σ ≤ 0.135 as (short-pulse reading) or 0.063 as (long-pulse reading). The 3× pair numbers (span 0.107–0.398 as, 3σ needs σ ≤ 0.036 as; kill criterion |ΔD| < 0.1 as) are unchanged. Corrected in the working paper v5.9, Table 3 and criterion F1.
