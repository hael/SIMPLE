# refine3D_states with the continuous view solve by default: validation report

Run `rs_cont_view`, dell2, 2026-12-12 to 2026-12-13. The plan is
[refine3D_states_cont_view_validation.md](refine3D_states_cont_view_validation.md); its Progress section
has the per-phase detail. D is `cont_view=no` and L is `cont_view=lm`, the default since 2026-12-12. Both arms
end with the final assignment of F1 to F5. All paths are under `dell2:~/agent_runs/rs_cont_view` (`R`).

## 1. What was learned

**Labels.**
- L loses no label in any of the six fixture cells: no label metric has S at or below −3, and no count is 5
  or more below D's.
- L gains the discrimination margin in `states` local and in both `hard_states` cells (S +3.1 to +4.4). The
  other label metrics show no difference at 20 seeds.
- In `hard_states` local, L's medians are higher on every label metric (accuracy 0.68 → 0.89, ARI 0.44 → 0.73),
  but by less than 3 spreads.
- Three executions failed for L only, all in `hard_states`:
  - one mixed seed under global, from a start D also found hard;
  - a 1200 / 1200 split that misses the recall check by its equality;
  - a drained state with no final map. That is a defect outside the table (section 4).
- On F05 both arms separate the three states at 1.000 in all four pairs. Their accuracies agree to the fourth
  decimal at every iteration, so from true poses F05 cannot rank the arms on labels.

**Poses.**
- L's rotation error is below D's in every cell: S +70 and +105 in `states`, +35 and +15 in `hard_states`,
  +3.7 and +4.2 in `consensus`.
- On F05 L's median rotation error is 0.18° against D's 1.67°, and its shift error 0.040 against 0.141 px.
- D's 1.67° is the same in every run and state, consistent with its grid at `nspace` 1,000.

**Maps.**
- L's maps are better (S at least +3) in `states` under both policies, and on state 2's correlation in
  `hard_states` local. In the other cells S is between −3 and +3.
- On F05, L's final maps dock on their truths at 0.9980 to 0.9995 against D's 0.9968 to 0.9988, in every pair.

**Memory.**
- At fixture scale (3,000 particles) the peak is 2.87 to 2.89 GiB in both arms.
- At F05 scale (80,000 particles, two workers of 8 threads), L's peak per worker is 1.7 GiB below D's in both
  passes: 3.1 against 4.8 to 4.9 GiB in the march, and 4.6 to 4.7 against 6.3 to 6.4 GiB in the final pass.

**Time.**
- At fixture scale L's march is longer under global (+28 % match time, +14 % wall) and shorter under local
  (−10 % match time, −7 % wall).
- At F05 scale L takes 1.8 times D's wall time under global and 2.0 times under local. The view pass is 57 % of
  L's match time under global and 91 % under local, and its sections per solve rise from 9 to 10 to about 23 as
  the band reaches 6 Å.

**The final pass.**
- Where the march converged it changes few labels:
  - 0 in `states`;
  - 0 to 1 in `consensus` (one L seed changes 12);
  - 0 on F05.
- In `hard_states`, where the last stage hit its iteration cap in 11 to 14 of 20 runs, it changes 0 to 331.
- It moves 972 to 1,035 of D's F05 particles more than 4.06°, and 0 or 1 of L's more than 6.42°.
- Coverage was complete in every execution.

In short, L is at least as good a classifier as D. It is the better pose and map estimator, and it uses less
memory at scale. Its cost is the view pass, which at F05 scale doubles the wall time.

## 2. What changed, phase by phase

- **Phase 0.** No code. Commit `e58eae110` replaced the absent `34b3c40c0` by the maintainer's ruling, and its
  export hashes to its tree. Release build and fast gate passed; the default identity holds. The F05 inputs and
  the start project are in `R/keep/phase0` and `R/keep/f05/start`.
- **Phase 1.** No code on dell2. F1 to F5 were implemented in the maintainer's checkout before launch. The
  dell2 run reran their gates, and all passed: fast gate, `suite=assignment`, the four `suite=states` cells,
  and the Debug cell.
- **Phases 2 and 3.** No code.
- **Phase 4.** This report, the plan's status line, the row in `multistate_continuous_view.md` and the README
  row.

No SIMPLE source changed in the run. The run's own tool `R/keep/tools/bench_table.py` lists the final pass
apart from the march; the original is kept as `.orig`.

## 3. Decisions taken under delegation

- `hard_states_local_L/s5` counts as resolved under V4. Its labels are clean, and it failed only because no map
  was written for a state drained to one particle (Phase 2 Progress).
- The timing directories hold no `BENCH/` or `run.log`, so they were linked into `R/scratch/timing_cells` for
  `bench_table.py` to read (Phase 2 Progress).
- The F05 maps are kept in `R/keep/f05/<run>/maps` rather than `R/scratch/keep/f05/<run>/` (Phase 3 Progress).

## 4. Deviations and defects

- **Base commit.** The base is `e58eae110`, not `34b3c40c0`, by the maintainer's ruling.
- **The hypothesis "L's march peak memory is below D's".** Not shown at fixture scale. It holds at F05 scale.
- **The hypothesis "L's march takes longer".** It holds under global only at fixture scale, and under both
  policies at F05 scale.
- **Defect, outside the file table, reported for the maintainer.**
  - When the march and the final pass drain a state to one particle, that particle lies in one half.
  - `simple_rec3D_exec.f90` (about line 952) then carries the state's previous volume forward and writes no
    `rec_final_stateNN.mrc`.
  - Seen in `hard_states_local_L/s5`, here and in `ms_cont_view`. It was not fixed: the file is outside the
    table.
- **Consensus shift floor.** Six D executions and three L executions missed
  `consensus_median_shift_error_px ≤ 0.150`, by 0.151 to 0.192 px. Their labels resolve every state.

## 5. Evidence

| What | Where |
| --- | --- |
| Base, build, gate, identity | `R/keep/phase0/`, `R/keep/logs/phase0.log`, `R/keep/logs/fast_gate_build_rel.log` |
| Phase 1 gates | `R/keep/phase1/`, `R/keep/logs/phase1.log`; executions in `R/scratch/phase1/` |
| Fixture profiles | `R/scratch/profiles/<route>_<policy>_<arm>/s<offset>/`; logs `R/keep/logs/profile_*.log` |
| V4 tables | `R/keep/phase2/compare_<route>_<policy>.{tsv,txt}` |
| Per-run lines, F5 readout | `R/keep/phase2/<cell>/summary_<cell>.txt`, `R/keep/phase2/<cell>/final_assignment_<cell>.txt` |
| Timings | `R/keep/phase2/timing/cells.tsv`, `R/keep/phase2/timing/r<k>_<policy>_<arm>/` |
| F05 | `R/keep/f05/summary.tsv`; `R/keep/f05/<run>/` (labels, flows, pose errors, docking, BENCH table, final maps); log `R/keep/logs/f05.log` |
| Scripts | `R/keep/scripts/` (`campaign23.sh`, `f05_run.sh`, `f05_score.sh`, `status.sh`) |

## 6. Left open

**Reported, not gated.** The F05 final maps of the eight runs are in `R/keep/f05/<run>/maps/`
(`rec_final_state0{1,2,3}.mrc` with halves, masks and FSC files).

**Data-dependent.** Real data: no set with known states is on dell2. To compare the arms on a real project with
`nstates` states, run the following in two fresh directories:

```bash
simple_exec prg=refine3D_states projfile=<project>.simple nstates=<k> pgrp=<pgrp> mskdiam=<mskdiam> nparts=2 nthr=8 cont_view=no pose_policy=global
simple_exec prg=refine3D_states projfile=<project>.simple nstates=<k> pgrp=<pgrp> mskdiam=<mskdiam> nparts=2 nthr=8 cont_view=lm pose_policy=global
```

Repeat with `pose_policy=local`, then compare the final maps, the populations and the line
`>>> REFINE3D_STATES FINAL ASSIGNMENT ...`.

**Follow-up runs.**
- [refine3D_states_view_state_evidence.md](../planned/refine3D_states_view_state_evidence.md) plans to make L's state draw
  weigh a state's basin rather than one point, and to measure first whether L's grid flips move towards the
  truth.
- The one-half drained-state map is for the maintainer.

## 7. Commit message

```text
Plans: refine3D_states cont_view validation report; state evidence plan

rs_cont_view (dell2, base e58eae110): with the final assignment in place, cont_view=lm loses no label in the
six fixture cells and gains the discrimination margin in three. It beats cont_view=no on rotation error in
every cell, and on maps in states. On F05 both arms separate at 1.000; L reaches 0.18° against 1.67° and
docks closer in every pair, with 1.7 GiB less per worker and twice the wall time. A drained state left in one
half gets no final map (simple_rec3D_exec.f90), reported. The follow-up plan measures L's grid flips against
the truth and tests basin evidence for its state draw.
```
