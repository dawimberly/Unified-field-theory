# PHY-169 Stage B results: quasi-static loop-pair hysteresis sweep (2026-12-10, PRELIMINARY)

> **CORRECTION (2026-12-10, independent review, [errata](../errata-review-phy169-stageB-2026-12-10.md)):** reviewer verdict SOUND WITH CORRECTIONS; all 4 corrections accepted. **Restated: Stage B FAIL for repeatable ring release and recapture under the amended sweep protocol (PRELIMINARY).** (1) The FAIL stands: prereg section 4's "no loop on the ring" supports it (no return switch in the tested range; B_up ≈ B_down does not describe these data because B_down is missing). With the Stage A FAIL, section 5 supports closing the tested PHY-169 FeGe lock/release line; magnetic history dependence and the ring-start-specific collapse remain shown, and other drives and field histories are outside this verdict. (2) First up-event and ring collapse are separate: on the 48 mesh, 96 / 93 mA are valid first events under the radius rule with the ring still closed; collapse is at 138 / 132 mA (48 mesh) versus 126 / 129 mA (64 mesh). The 26.66 mT mesh difference mixes a radius jump with a collapse; collapse versus collapse gives 10.66 mT (standard) and 2.66 mT (halved-step). The reviewer checked the saved states before and after each collapse: a connected reversed core winding around the axis was present before and absent after in all four comparisons. (3) The 10 nm rule is an event flag: at 90 mA the 48-mesh coarse and refined paths reached 89.71 and 99.83 nm, both closed rings, coarse lower by 2.62e-18 J, so a different relaxed configuration. The coarse jump did not reproduce on the refined path; it is not shown to be a mere step-size artifact. (4) Irreversibility is limited to the sampled, static full excursion: minimisation traces quasistatic branches, not an LLG trajectory, and the halved step tests step-size sensitivity only. Every down sweep started at 900 mA after the through-string loss; no recovery down to zero coil current with the 150 mT bias applied. Whether the ring would recover if the sweep reversed just after ring collapse, with the through-string still present, is left open. Original text unchanged below.


Scored against [prereg](prereg-2026-12-10.md) sections 4 and 5 (commit 5124f59) and the [Stage B addendum](stageB-addendum-2026-12-10.md) (commit fe5b8fe, with the pre-compute B_down fix in cc66d5b). Sweep script [physics/phy169_stageB_sweep.py](../../../physics/phy169_stageB_sweep.py) (version launched on the PC: 1bd4745). Raw outputs stay off the repo (box: /workspace/uft-work/runs/fege169_stageB, copied from C:\workspace\fege-overnight\stageB on DeezDesktop; the states/*.npy were not copied). No tuning. Labels: DERIVED / ASSUMED / CITED / FITTED / UNVERIFIED.

## Verdict (PRELIMINARY)

**Stage B does not PASS. Scored FAIL, with one rule ambiguity flagged below.**

- All six runs end as "irreversible switching in range": B_down is null everywhere. Going down from 900 mA, the down branch never rejoins the up branch at any coarse point with I < B_up, down to and including I = 0 (re-derived below, DERIVED).
- Addendum section 4: irreversible switching means "no closed loop and no B_down. It does not count toward PASS (the prereg needs B_down, a reappearance)." So there is no loop width W, and none of the PASS conditions (ring W > 5u on both meshes, same sign, widths within 2x, control loop absent or >= 3x smaller, loop surviving the halved-step repeat) can be met.
- Addendum section 4 calls "no switch up to I_max" a Stage B FAIL for the ring but does not use the word FAIL for the irreversible case. Prereg section 4 FAIL is "no loop on the ring". An irreversible switch is not a loop, so it is scored FAIL here. The missing explicit FAIL label is a rule gap for the reviewer to judge.
- If the FAIL stands, prereg section 5 applies: Stage A was restated FAIL by review (412997a), so Stage A FAIL and Stage B FAIL together close the FeGe lock/release line.

What the data shows, in plain words (DERIVED from steps.jsonl):
1. On the way up, the ring shrinks (radius 116.1 nm to about 72 nm on the 48 mesh) and then **collapses**: closed_ring goes from true to false, reversed_sectors from 12 to 0, and the radius becomes undefined. The through-string stays reversed (worst_core_mz about -0.88), so the ring state turns into a string-only state. This happens at 138 mA (122.6 mT) on 48_ring, 132 mA (117.3 mT) on 48_ring_slow, 126 mA (112.0 mT) on 64_ring and 129 mA (114.6 mT) on 64_ring_slow.
2. At higher drive the **through-string reverses**: through_string goes from true to false and worst_core_mz goes from about -0.5 to +1.000. This happens at the same drive in the ring runs and in the string-only controls: 402 mA (357.2 mT) on the 48 mesh, 399 mA (354.5 mT) on 48_ring_slow, and 444 mA (394.5 mT) on the 64 mesh. After that the sample is close to saturated along +z.
3. On the way down, nothing comes back. Every down-branch state in all six runs has closed_ring false, through_string false, 0 reversed sectors and no radius. At I = 0 the core is still mostly along +z (worst_core_mz +0.877 on the 48 mesh, +0.870 on the 64 mesh).
4. The end state at I = 0 is the same for ring and string starts on each mesh: energies agree to about 1e-20 J, and mean mz agrees to within 0.0005 (48 mesh: -8.6749e-16 J, mz 0.437; 64 mesh: -8.9464e-16 J, mz 0.430). On the 48 mesh this end state is 2.7e-18 J below the ring start and 2.5e-18 J above the string start. On the 64 mesh it is 1.16e-17 J below the ring start and 9.1e-19 J below the string start. So the cycle ends in a third state, neither the ring nor the original string.
5. The string-only control **never forms a ring**: closed_ring is false at every step of 48_string and 64_string, and on the down branch of every run.

Ring vs control: the ring collapses at 112-123 mT, while the control's only switch (the string reversing) is at 357-395 mT, about 3x higher. That is a ring-specific *switch point*, but it is not hysteresis. Both the ring and the control switch irreversibly, and neither returns on the way down. The prereg needs a closed loop with B_down, a reappearance, and there is none.

## Scoring table (values re-derived from steps.jsonl; all DERIVED unless marked)

| run | solves | unconverged | first refined up event = B_up (run.json) | ring collapse (closed_ring flip) | string reversal (through_string flip) | down-branch events | rejoin at I < B_up | B_down | loop |
|---|---|---|---|---|---|---|---|---|---|
| 48_ring | 81 | 0 | 96 mA, 85.30 mT, radius_jump (ring still closed) | 138 mA, 122.62 mT | 402 mA, 357.19 mT | 0 | none (checked 90, 60, 30, 0 mA) | null | irreversible_in_range |
| 64_ring | 76 | 0 | 126 mA, 111.96 mT, closed_ring | 126 mA, 111.96 mT | 444 mA, 394.53 mT | 0 | none (120 ... 0) | null | irreversible_in_range |
| 48_ring_slow | 136 | 0 | 93 mA, 82.63 mT, radius_jump (ring still closed) | 132 mA, 117.29 mT | 399 mA, 354.52 mT | 0 | none (90 ... 0) | null | irreversible_in_range |
| 64_ring_slow | 131 | 0 | 129 mA, 114.63 mT, closed_ring | 129 mA, 114.63 mT | 444 mA, 394.53 mT | 0 | none (120 ... 0) | null | irreversible_in_range |
| 48_string | 66 | 0 | 402 mA, 357.19 mT, through_string | never a ring | 402 mA, 357.19 mT | 0 | none (390 ... 0) | null | irreversible_in_range |
| 64_string | 66 | 0 | 444 mA, 394.53 mT, through_string | never a ring | 444 mA, 394.53 mT | 0 | none (420 ... 0) | null | irreversible_in_range |

Checks:
- Every reported run.json value matches the independent re-derivation: events, B_up, B_down null, and "irreversible_in_range". Both workers report "complete", and no progress line has converged=false. The largest iteration count in any step is 1332, below the 3000 limit. The largest rms torque is 0.250 mT and the largest peak torque is 2.48 mT.
- Events flagged not reproduced were correctly excluded. In 48_ring, the coarse step 60 to 90 mA changed the radius by -19.5 nm, but the fine path 66, 72, 78, 84, 90 mA changed it by at most -3.2 nm per 6 mA step. In 64_ring, the coarse step 90 to 120 mA changed the radius by -10.6 nm, and no fine step reached 10 nm.
- Convergence (CITED gate in the addendum: rms < 0.25 mT, peak < 2.5 mT): every step is logged converged=true.

## Numbers for the PASS rule (not applicable: no W exists)

| quantity | value | label |
|---|---|---|
| B_c conversion | 0.88853 mT/mA (48 mesh), 0.88858 mT/mA (64 mesh) | DERIVED (run.json) |
| fine step | 6 mA = 5.33 mT; slow repeat 3 mA = 2.67 mT | DERIVED |
| ring B_up (addendum definition), 48 vs 64 | 85.30 vs 111.96 mT, mesh difference 26.66 mT (30 mA) | DERIVED |
| u = max(fine step, mesh difference), on B_up | 26.66 mT; 5u = 133.3 mT | DERIVED |
| ring collapse drive, 48 vs 64 | 122.62 vs 111.96 mT, mesh difference 10.66 mT; slow repeats 117.29 vs 114.63 mT, difference 2.66 mT | DERIVED |
| slow-repeat agreement of B_up | 48 mesh 96 vs 93 mA (2.67 mT); 64 mesh 126 vs 129 mA (2.67 mT) | DERIVED |
| slow-repeat agreement of ring collapse | 48 mesh 138 vs 132 mA (5.33 mT); 64 mesh 126 vs 129 mA (2.67 mT) | DERIVED |
| control switch, 48 vs 64 | 357.19 vs 394.53 mT, mesh difference 37.34 mT (42 mA) | DERIVED |
| loop width W, ring or control | undefined: B_down null in all six runs | DERIVED |

The switch drives agree between the normal and halved-step sweeps to within one fine step. The irreversibility is therefore not a step-size artefact in the sense the slow repeat tests. Because W is undefined, the 5u, 2x and 3x comparisons cannot be evaluated.

## Points a reviewer could flag

1. **B_up is not the ring collapse on the 48 mesh.** The addendum defines B_up as the first refined up-branch event. On 48_ring that is a radius_jump of -10.4 nm at 96 mA, where the ring is still closed (closed_ring true, 12 sectors). The ring collapses only at 138 mA. On 48_ring_slow, B_up is a radius_jump at 93 mA and the collapse is at 132 mA. So the 48-mesh B_up marks a faster shrinkage of the ring, not the ring disappearing, while the 64-mesh B_up is the collapse. This makes the mesh difference in B_up (26.7 mT) larger than the mesh difference in the collapse drive (10.7 mT). It does not change the verdict, because there is no B_down either way.
2. **Step-size sensitivity of the radius path.** In 48_ring, the coarse step from 60 to 90 mA ended at radius 89.7 nm, while the fine path reached 90 mA at 99.8 nm. The coarse state has the lower energy (-1.14400e-15 vs -1.14137e-15 J), so the two paths reached different relaxed states at the same current. The fine path then showed the 10 nm jump at 96 mA. The 10 nm radius threshold is therefore sensitive to the path taken. This is reported, not used.
3. **FAIL label for irreversible switching.** See the verdict. The addendum says irreversible switching does not count toward PASS but does not say FAIL. The FAIL here rests on prereg section 4 ("no loop on the ring") together with the prereg definition of B_down as a reappearance.
4. **Declared method deviation** (addendum section 3, before compute): each step was held by static energy minimisation, not a 5 tau LLG hold. The minimiser follows the local branch, so a barrier crossing that dynamics could make is not modelled (ASSUMED limitation). A reappearance reached only through dynamics would not be seen here.
5. The after-collapse up branch of the 64-mesh ring runs differs slightly from 64_string between 150 and 240 mA (mean mz higher by up to 0.005). By 300 mA the difference is below 0.001. The descriptors are the same (no ring, string present). This was not investigated further (lean run) and does not affect any rule.

## Line status

Stage A: FAIL (restated by review, 412997a). Stage B: not a PASS; scored FAIL (irreversible switching, no closed loop, no B_down, on both meshes and both slow repeats). If the review accepts the FAIL, prereg section 5 closes the FeGe lock/release line.
