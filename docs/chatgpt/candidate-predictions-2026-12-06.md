# Candidate falsifiable predictions (PHY-88, 2026-12-06)

The hopfion-plus-DMI model now has lock, strain, delayed release and (preliminary) hysteresis in *model units* (`spin-orbit-locking-2026-12-06.md`, commits dc22321, 2d1fa4e, 14079b1). It is not yet a theory of nature: there is no map from those units to SI time, and the attosecond magnitude in the working paper remains **FITTED**. This note lists predictions the model could put a number on that standard photoemission theory does not, without inventing values. Anything that would need a literature or data source not fetched in this writing pass is **UNVERIFIED**.

## Ranked candidates

**1. Pulse-duration delay ratio $3^{1/3}=1.442$ (already in the paper).**
- **Number:** $D\propto T_r^{1/3}$ in the slow, overdamped regime, so a $3\times$ longer pulse raises the extra delay by $1.442$ (**DERIVED** in paper Sec. 7, conditional on P1–P3). PHY-87's hopfion run supports a fold-like exponent $\beta=0.26\pm0.02$ (**FITTED**, preliminary; pitchfork $1/2$ excluded), which is the same universality class, not a new number.
- **What's needed:** P2/P3 (pulse envelope as the ramp; time zero at the centroid) remain **ASSUMED**. Chirp control at $\lesssim0.04$ as (**DERIVED** requirement in the paper).
- **How measured:** helium direct vs shake-up (or equivalent), XUV duration varied by at least $3\times$ at fixed central energy, as specified in paper Sec. 8. Standard theory has no intrinsic pulse-duration term for non-resonant emission beyond chirp and bandwidth averaging (**CITED** in the paper to that argument; no new source fetched here).
- **Hardness:** hard. The paper already states the precision and the kill criterion $|\Delta D|<0.1$ as on a $3\times$ pair. This is the existing experimental test, not a new lean calculation.

**2. An unfitted attosecond magnitude for $\Delta D$ (missing piece).**
- **Number:** none yet. Table 1 of the paper gives $0.11$--$0.40$ as on a $3\times$ pair only after a **FITTED** scale $\hbar/\mu=0.0043$--$0.018$ as is chosen so that the delay sits in the motivating range. The hopfion barrier and $\Omega_c$ are known in Sutcliffe units, not in seconds.
- **What's needed:** a derived map from the model's time unit to seconds, from a sourced size, stiffness or DMI strength, *not* chosen to hit $0.35$--$0.9$ as. Candidates for that map (all **UNVERIFIED** until a source is fetched in a later session): a Bohr-radius knot size (already used as the declared fit $R=a_0$ in PHY-76/81, so it would not count as a new prediction if reused); a measured DMI or hopfion size in a named material; a stiffness taken from a cited constant. If no untuned map exists, that is the honest result.
- **How measured:** the same pulse-duration pair as (1); a derived scale would turn the ratio test into a magnitude test as well.
- **Hardness:** a lean writing-and-source-fetching pass, not a new simulation, if a legal source can be identified. This is the step that would decide whether the model predicts a number in nature or only a ratio.

**3. Dimensionless inertial hysteresis gap.**
- **Number (preliminary, model units):** $\mathrm{gap}(0)=0.180\pm0.033$ in units of $\Omega_{\mathrm{ud}}$ (**FITTED**, PHY-87 Sec. 8.1, four rates); about $0.19\pm0.04$ under rotor-mode noise at $kT=0.05$ of the rigid barrier (**FITTED** central value, fair uncertainty **ASSUMED** as in Sec. 8.3).
- **What's needed:** a derived $\eta$ (the present $0.2$ is **ASSUMED**); a map of $\Omega$ onto a laboratory drive; a physical hopfion or analogue whose orientation can be ramped. Whether such a measurement exists in chiral magnets or elsewhere is **UNVERIFIED** (Sutcliffe arXiv:1806.06458, already **CITED** in the PHY-87 note, discusses hopfions in chiral magnets; no experimental hysteresis source was fetched here). Stewart–McCumber hysteresis of a washboard is standard, so the mere existence of a gap is not distinctive; only a derived $\eta$ would make the value a prediction.
- **How measured:** slow up/down ramp of the orientation drive; release minus recapture over the static threshold.
- **Hardness:** hard, and not distinctive until $\eta$ is derived. Not the next lean test.

**4. Relaxed-to-rigid barrier ratio.**
- **Number (preliminary):** about $0.79$--$0.80$ on grids $B$ and $C$ (**DERIVED**, PHY-87), not grid-converged (absolute height $0.1547$ and $0.1609$ still rising).
- **What's needed:** a continuum-extrapolated value, then a physical identification of the two energies. Until both exist, this is a model-internal diagnostic, not a prediction about nature.
- **How measured:** only after a physical hopfion and a definition of the rigid versus relaxed orientation energy, both **UNVERIFIED**.
- **Hardness:** not ready.

**5. One handedness only (qualitative).**
- **Number:** none. Isotropic DMI gives one well per $2\pi$, not several locked directions (**DERIVED**, PHY-87).
- **What's needed:** a physical hopfion whose orientation wells can be counted. Multi-well locking from isotropic DMI alone would challenge the term as written. An anisotropic or crystal term can add wells, so a negative would need the coupling to be identified.
- **How measured:** **UNVERIFIED** (no experimental source fetched).
- **Hardness:** qualitative, and easy to evade by adding anisotropy. Low priority.

## Recommendation

The next lean test should be **candidate 2**: fetch legal sources for a unit map and either produce a derived, unfitted $\Delta D$ in attoseconds, or report honestly that no untuned map exists. Candidate 1 remains the experimental test of the paper; it already has its number. Candidates 3–5 stay in model units, or are not distinctive, until that map (and, for 3, a derived $\eta$) exists.

No simulations and no outreach.
