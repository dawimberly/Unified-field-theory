# PHY-169 Stage B run addendum: quasi-static hysteresis sweep (2026-12-10)

Written and committed BEFORE any Stage B sweep compute. Fixes every detail that [prereg section 4](prereg-2026-12-10.md) (commit 5124f59) left open. No sweep result has been seen. The only compute before this file was a timing probe (5 energy/field evaluations per mesh on the relaxed ring state at zero drive). Under [METHODS.md](../METHODS.md). No tuning after results. Labels: DERIVED / ASSUMED / CITED (from the run code) / FITTED / UNVERIFIED. Stage B is PRELIMINARY.

## 0. Code and states reused (CITED from the code on Dan's PC, C:\workspace\fege-overnight\fege_overnight.py)
- Model: 320 x 320 x 180 nm FeGe slab, B0 = 150 mT along +z, Ms = 384 kA/m, A = 4.75 pJ/m, D = 0.853 mJ/m^2, alpha = 0.02. Exchange + DMI + full Newell demag + Zeeman.
- Start states: run/48_ring.npy, 48_string.npy (6.67 nm mesh, 48x48x27) and run/64_ring.npy, 64_string.npy (5 nm mesh, 64x64x36), from the gated relaxation (relaxation.json status "passed", ring radius 116.1 / 114.3 nm).
- The physics is not rewritten. The sweep script subclasses Model: evaluate() adds the drive field to the effective field (and -sum m.B_drive to the energy), and seed() returns the current state. Model.relax() (Polak-Ribiere conjugate gradient with Armijo line search) and Model.geometry() are used unchanged.

## 1. Drive form
- The existing loop pair, loop_fields(model)["odd_radial"]: two coaxial 500 nm loops at z = +-500 nm with same-sense current (CITED). It is the loop-pair field that has an axial component at the sample, so it can push the ring toward a switch. The anti-Helmholtz "even_radial" field (zero on-axis at z = 0) is not swept. The uniform "axial" field is not the loop pair.
- Drive amplitude = loop current I. The field is the 1 mA field times I/(1 mA), static at each step.
- Conversion (DERIVED, timing probe): on-axis field at the slab centre is 0.8885 mT per mA on both meshes. Peak in-sample field is 0.918 / 0.919 mT per mA (48 / 64 mesh). All switching drives are reported as I (mA) and as B_c = 0.8885 mT/mA x I.

## 2. Max amplitude and step size
- I_max = 900 mA, so B_c,max = 799.7 mT and the total on-axis field reaches 950 mT (DERIVED). Reason: this exceeds mu0 Ms + D^2/(A Ms) = 0.4825 + 0.3995 = 0.882 T (DERIVED from the code constants). That sum is used as an upper-bound scale (infinite-film demag plus helimagnetic saturation scale); taking it as "above any candidate switching point" is ASSUMED. A metastable texture could survive above it; see section 7.
- Coarse step dI = 30 mA (26.7 mT). Up: 0, 30, ..., 900 (31 points incl. 0). Down: 870, 840, ..., 0 (30 points).
- Refinement (fixed now): when a coarse step shows a switching event (section 4), the script returns to the last pre-event state and redoes that interval in 5 fine steps of dI/5 = 6 mA (5.33 mT). The switching drive is the first fine point that shows the event, bracketed within one fine step. The fine path's end state replaces the coarse one and the sweep continues on the coarse grid. If the fine steps do not reproduce the event, it is logged as "event_not_reproduced_at_fine_step" (a step-size artefact) and is not a switching drive.
- Reasons (ASSUMED choices): about 30 coarse points per branch fits the runtime budget (section 9). The 6 mA fine step gives 5u >= 26.7 mT, well below the field range.

## 3. Hold per step (deviation from the literal prereg, stated before compute)
- The prereg asks for a hold >= 5 tau of the slowest Stage A mode. Stage A fits (phy169_score_run.log, FITTED, poor fits) give the smallest positive decay rate 0.194/ns, so tau = 5.2 ns. A conservative upper value from the code's damping is tau = 1/(alpha 2 pi f) = 1/(0.02 x 2 pi x 0.55 GHz) = 14.5 ns (DERIVED, slowest Stage A line ~0.55 GHz). 5 tau = 72 ns per step.
- Stage A's 8 ns linear ringdowns took ~1.7-1.9 h each on the 5 nm mesh (CITED from the run logs), i.e. ~13 min per simulated ns. 61 steps x 72 ns would take ~950 h on one mesh (DERIVED). A literal LLG hold does not fit.
- Fixed instead: **each step is held to static equilibrium by energy minimisation** (Model.relax from the previous step's state) to the same convergence gate as the relaxation stage, rms torque field < 0.25 mT and peak < 2.5 mT (CITED), max 3000 iterations per step. This is the tau -> infinity limit of a quasi-static sweep and the standard micromagnetic method for hysteresis loops. It cannot make a ramp-rate loop: any loop found is between coexisting static branches. A step that hits 3000 iterations unconverged is logged converged=false and flagged.
- The minimiser follows the local branch (monotone energy descent from the previous state). It is not dynamics, and a barrier crossing that LLG at finite temperature or finite damping could make is not modelled (ASSUMED limitation).
- After each step the state is rounded to float32 for storage and the next step starts from that rounded state, so a resumed run is identical to an uninterrupted one.

## 4. Switching metric (fixed now)
Per step the script logs Model.geometry() (closed_ring, reversed_sectors of 12, ring radius_nm in the 55-145 nm, |z| <= 10 nm annulus with mz < -0.30, through_string, worst_core_mz), energy, iterations, convergence, and the mean mz.
- **Event** between consecutive steps on one branch if any of: closed_ring flips; through_string flips; reversed_sectors changes by >= 3; ring radius becomes defined or undefined; |delta radius| >= 10 nm in one step (ASSUMED threshold: 1.5 cells on the 6.67 nm mesh, 2 cells on the 5 nm mesh).
- **B_up** = the first refined event on the up branch.
- **B_down** = the drive at which the down branch rejoins the up branch. Rejoin point = going down, the first coarse point with I < B_up whose descriptor matches the up-branch state at the same current (closed_ring and through_string equal, reversed_sectors within 2, radius both undefined or within 10 nm). B_down = the refined current of the down event inside the coarse interval that ends at the rejoin point (the last such event if several). If that interval has no event, B_down = the rejoin point, flagged "continuous_rejoin". Only points below B_up are used, because above B_up both branches are post-switch. (This sentence was corrected before any sweep compute: the first draft did not restrict to I < B_up.)
- **Loop width** W = B_up - B_down in mT of B_c.
- **No switch up to I_max:** no loop for that state. If this is the ring state, Stage B FAILs.
- **Irreversible:** if the down branch never rejoins by I = 0, the state is "irreversible switching in range". There is no closed loop and no B_down. It does not count toward PASS (the prereg needs B_down, a reappearance). It is reported as is.
- This file applies the same rules to the string-only control (its natural event is the through_string flip).

## 5. Uncertainty and PASS rule (prereg section 4, unchanged, with u fixed)
- u = max(fine step, |B_sw(6.67 nm) - B_sw(5 nm)|) for the same state and the same switching drive. The fine step is 5.33 mT (2.67 mT in the slow repeat). The coarse step (26.7 mT) is also reported as a secondary, more conservative u. It is not used for the verdict.
- PASS and FAIL exactly as prereg section 4: ring W > 5u on both meshes, same sign, widths within a factor of 2; string-only loop absent or >= 3x smaller; the slow repeat's W not below 5u.

## 6. Slow repeat ("sweep slowed 2x")
- Halved steps: dI = 15 mA coarse, 3 mA fine, same I_max. In a minimiser there is no rate, so this tests step-size dependence of the branches, which is what a ramp-rate check catches in this method (stated limitation).
- Ring state on the 6.67 nm mesh (required). Ring state on the 5 nm mesh if time allows (last in the queue).

## 7. If nothing switches
No event on the ring up to 900 mA (950 mT total on-axis) counts as no loop and FAIL. The maximum is not raised after results.

## 8. Order of runs (priority as briefed)
Two worker processes run in parallel at BelowNormal priority (2 FFT threads each), so the trading bots keep priority:
- Worker A: 48_ring, then 64_ring, then 48_ring_slow.
- Worker B: 48_string, then 64_string, then 64_ring_slow.
Priority: the coarse-mesh pair finishes first, then the fine-mesh pair, then the slow repeats. If the run must be cut, 64_ring_slow is dropped first, then 48_ring_slow.

## 9. Runtime estimate
- Measured now (timing probe): one energy+field evaluation takes 0.115 s (48 mesh) and 0.273 s (64 mesh). The relaxation logs give ~0.17 s and ~0.40 s per CG iteration (CITED).
- Iterations per step from a neighbouring state: ASSUMED 150-600, central 300.
- Solves per run: 61 coarse + 5 per event (assume 2-4 events), about 75. Slow runs about 150.
- Central estimate (DERIVED): 48 run ~1.0 h, 64 run ~2.5 h, 48 slow ~2.1 h, 64 slow ~5 h. Worker A ~5.6 h, worker B ~8.5 h, x1.3 for CPU sharing ~11 h. The range is 0.5x to 2x on the iteration assumption. The slow fine-mesh repeat may run past the 12 h target; it is last and optional.

## 10. Outputs (on the PC, C:\workspace\fege-overnight\stageB\; raw data stays off the repo)
- progress_A.jsonl, progress_B.jsonl: one line per solve and per run start and end.
- <run>\steps.jsonl: per-step records. <run>\states\NNNN.npy: float32 state per solve. <run>\run.json: status and extracted events, B_up and B_down (no verdict).
- worker_A.json, worker_B.json: "status": "complete" when the worker's queue is done. The run is complete when both say complete.
- Scoring against section 5 happens later, separately, after both workers finish.

## 11. Labels summary
- CITED (run code and logs): model constants, convergence gate, loop geometry, Stage A run times, relaxation iteration times.
- DERIVED: 0.8885 mT/mA, 950 mT total, 0.882 T scale, tau = 14.5 ns and 5 tau = 72 ns, ~950 h LLG cost, runtime estimate.
- FITTED: tau = 5.2 ns from the Stage A fits (poor fits).
- ASSUMED: I_max being above any switch, step sizes, the 10 nm and 3-sector event thresholds, the rejoin tolerances, iterations per step, energy minimisation as the quasi-static hold.
- UNVERIFIED: none new.
