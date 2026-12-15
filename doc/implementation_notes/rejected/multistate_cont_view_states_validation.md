# Multi-state continuous view refinement in refine3D_states: validation on dell2

Stopped 2026-12-12 by the maintainer before it reported: `refine3D_states` took `cont_view=lm` as its default
and the seed draw changed that day. Superseded by
[refine3D_states_cont_view_validation.md](../completed/refine3D_states_cont_view_validation.md).

Status, 2026-12-11: launched as the unattended run `ms_cont_view` on dell2. Base: `6d958e41b` with the working
tree's uncommitted changes of 2026-12-11 22:31 EST, as one snapshot commit of a launch clone ("The launch"
below); its `src` tree is `d1eaf1f7b868655a32b0b020e841e6ff04c6ac2c`, and Phase 0 records the base it got. The
code under test: `1486c84bd` and `44a001faf`, and from those uncommitted changes the one solve a state, the
`inpl_cont` default `no` and `solve3D`'s default `cont_view=lm`. Decisions 2 to 8 ruled as proposed on
2026-12-11. Supersedes: profile M of "Remaining comparison" in
[multistate_continuous_view.md](../planned/multistate_continuous_view.md) (its five seeds and its one-spread rule);
profile S (single-state 6VXX through solve3D) stays there. Depends on: `cont_view=lm` in particle
`refine3D_states` (validated: no; one Mac run a mode on 1,500 planted particles and the fast gate).

## 1. Why

`refine3D_states` searches 2,500 directions a state (500 in the neighbourhood). With `cont_view=lm` it keeps
1,000 and solves one view a state continuously on the state's half-map, from a seed drawn among the state's
up to `topk` proposals (since 2026-12-11; before, every seed was solved and the solutions merged into
basins). One iteration from planted poses on the Mac (one run a row, 150 particles, measured when every seed
was solved; the table of `multistate_continuous_view.md`) gave a median rotation error of
0.11° against 1.46°, 1.10 against 1.76 GiB in the matcher and 4.0 against 3.0 s (`geom`; 5.6 against 3.5 s
in `state`). Not measured: a whole `refine3D_states` run (flex_pca start, frequency march, final assignment)
under the solver, over seeds, on x86, on both pose policies, from poses that are not the truth, distributed,
and on the 80,000-particle benchmark at SNR 0.05. `refine3D_states` has never been run on that benchmark at
all (run `ms_anneal` stopped before its Phase 3). This run measures those.

## 2. Contract

- A validation of the base. Production code changes only for a defect, under decision 8.
- Tests only (Phase 1): the `multistate_workflows` routes that run `refine3D_states` pass `cont_view` and
  `pose_policy` on when the test is given them. Off-state invariant: with neither key the routes build the
  command lines they build today.
- The arms differ in one key: D is `cont_view=no`, L is `cont_view=lm`. Same seeds in both.
- Everything else is the base's default in both arms. Since 2026-12-11 that means: no polar joint in-plane
  refinement in either arm (`inpl_cont` is `no`), and in `consensus` a single-state `solve3D` that searches
  its neighbourhood stages under its own default `cont_view=lm` before `refine3D_states` starts.
- Nothing is tuned: no bound, tolerance, `nspace`, `topk` or schedule of the solver changes in this run.

## 3. Decisions and rulings

1. (2026-12-11, Hans) Validate multi-state `cont_view` on dell2, in the `refine3D_states` workflow.
2. (2026-12-11, the plan) Four cells: D and L under `pose_policy=global` (image-scored seeds) and under
   `pose_policy=local` (geometric seeds).
3. (2026-12-11, the plan) Fixture profiles, 20 seed offsets (0 to 19) a cell, the arms paired by offset,
   8 threads, two executions at a time: `states` (true poses, 3 compositional states, SNR 1, 3,000
   particles), `hard_states` (2 conformational states 80/20, a chain turned 10°, SNR 0.5) and `consensus`
   (single-state `solve3D`, then `refine3D_states`: the route used on real data, and the one where the
   incoming poses carry error, about 1.6° in its profile).
4. (2026-12-11, the plan; frozen at the ruling) Reading a fixture cell, L against D, per metric of
   `metrics.tsv`. S is the shift of the median in units of the larger robust spread, positive when L is
   better (the definitions of `simple_test_profile_stats.f90`; 3 spreads is the width of the floor rule,
   `test_environment_policy.md` section 6.2). Count is the number of the 20 runs that meet the route's floors
   (`states`) or resolve every true state (`hard_states`, `consensus`); 5 runs of 20 is the margin of the
   anneal validation's decision 6 (2.6 binomial standard deviations at 15 of 20).
   - *loss*: S at or below -3 on a label metric (adjusted Rand index, accuracy, smallest recall, largest
     population error, discrimination margin), or a count 5 or more below D's. A loss in which every L run
     still meets the route's floors is called *small* and given in particles.
   - *gain*: S at or above +3, or a count 5 or more above D's.
   - otherwise *no difference shown at 20 seeds*.
   Poses (median rotation and shift error) and maps (correlation and FSC at 0.143 against the truth, a
   state) are read by S the same way.
5. (2026-12-11, the plan) The benchmark F05 (80,000 particles, three ribosome assemblies 30/60/10 %, SNR
   0.05, box 128 at 3 Å): from the true poses and the consensus map, as the `states` route starts,
   `simple_exec prg=refine3D_states nstates=3 pgrp=c1 mskdiam=300 nparts=2 nthr=8`, one run at a time. Order:
   global D, global L, local D, local L at `SIMPLE_SEED=20261211`; the same four at `20261212` if the first
   four took under 36 h together (guessed: half of a 72 h budget for the phase). A dropped second round is
   recorded, not a stop.
6. (2026-12-11, the plan; frozen at the ruling) Reading F05. A run's labels are scored by `acc3.py` against
   `labels_f05.txt` with the standing classes (*separated*: accuracy at least 0.90 and every recall at least
   0.75; *partial*: accuracy at least 0.75 or exactly two states recovered; *failed*). L *holds* in a cell
   when in each pair its class is not below D's. Accuracy, recall, adjusted Rand index, pose errors and map
   scores are given beside D's, with the difference of D's two runs as the only spread there is. Two pairs a
   cell are a lead, not a finding. If D does not separate in a cell, F05 cannot judge that cell: recorded.
7. (2026-12-11, the plan) Cost is reported, not judged: wall time, whole-iteration time, per-worker
   `match3D peak RSS (GiB)`, and for L the view-pass records. Whether the precision is worth the time is the
   maintainer's reading.
8. (2026-12-11, the plan) A defect of the L path that ends a run (a crash, a hard error, a hang, a state or
   count the workflow's own checks refuse) is diagnosed and fixed in the run where the fix lies in a file of
   the table's "defect" rows, under the gates of section 5. A loss of quality is diagnosed (which block,
   which state, grid flips, the share of solves that improve their seed) and reported, never fixed here.

Ruling (2026-12-11, Hans): decisions 2 to 8 as proposed ("Rule as proposed"). The numbers of decisions 4
and 6 are frozen from that day.

Defaults taken without a question: run name `ms_cont_view`, root `dell2:~/agent_runs/ms_cont_view`; F05
inputs read only from `~/agent_runs/ms_abinitio/scratch/keep/F05`; the tools of
`~/agent_runs/ms_anneal/scratch/keep/tools` copied and repointed; `nparts=2 nthr=8` for F05 (the layout of
the de novo runs there); the test edit stays in the tree.

## 4. Not in this plan

- A change of default: `refine3D_states` keeps `cont_view=no` (`solve3D` took `lm` as its default on
  2026-12-11, outside this plan). No default here before a real-data read.
- Real data: no set with known states is on dell2. The report gives the command lines for the maintainer's
  own set; until that read the result holds for simulated states.
- `solve3D`'s stage-6 route, the single-state profile S, `refine3D_states_cavgs` (it refuses the key), the
  GPU route, any tuning of the solver.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | none | Release build and fast gate of the base |
| 1 | tests-only | fast gate; `metrics.tsv` of `suite=states nthr=1` without the keys equal to the base's, value for value |
| 2 | none | none |
| a defect fix (1 or 2) | result-changing for L, identical for D | fast gate; `unit_pftc_align2D3D`; `suite=assignment nthr=4`, without the key and with `cont_view=lm`; the off-state comparison above; the cell that failed rerun |
| 3 | docs | none |

## 6. Acceptance

- Off-state identity: the base run twice first. If the base differs from itself at one thread, the
  comparison is the assignment entry alone and Progress says so.
- The numbers of decisions 4 and 6 are frozen: 3 spreads (policy), 5 of 20 (the earlier plan), 0.90 and 0.75
  (measured on F05's de novo runs: separated runs at 0.969 to 0.996, the partial one at 0.863). 36 h and
  72 h are guessed and decide only how many rounds run.
- What the data can show: `states` is saturated in its labels (adjusted Rand index 1.000, spread 0.0003 in
  its profile), so it shows a loss, not a gain; its poses and maps can show a gain. `consensus` resolved
  every state in 11 and 14 of 20 runs in November: its count is noisy. On F05 a particle the march never
  sampled gets its pose from the final greedy pass on 2,500 directions in both arms, and that pass builds
  the discrete bank: poses are read separately for the particles the march updated, and peak memory
  separately for the march and that pass. The November numbers quoted in this plan (277 s and 1,000 s a
  run, 11 and 14 of 20, 1.6°) were measured with the joint in-plane refinement on and a discrete
  `solve3D`: context, not floors. A route whose D arm misses its floors at this base is a result.
- Hypotheses, each with its measurement: L's median rotation error is below D's by more than 3 spreads
  from true poses (`states`); L keeps the labels (no loss in any cell); L's matcher peak memory is below D's
  in the march and equal in the final pass; L's march takes longer than D's.
- Reported, not gated: the final maps of every F05 run, kept under `scratch/keep/f05/<run>/`, for the
  maintainer's eye.

## 7. Common rules and stop conditions

No new parameter. No floor, tolerance or seed of a test changed. A run is never repeated until it passes:
a failed execution is a result. One heavy job at a time, the load recorded with every wall time; timings
only on a machine that runs nothing else. Code comments cite no document.

Stops: the base does not build or fails the fast gate; the off-state comparison fails and restoring the
test edit does not mend it; a defect whose fix needs a file outside the table or changes a D result; less
than 40 GB of disk. Not stops: a loss, a failed execution, a cell D cannot judge, F05 inputs that fail
their counts (Phase 2 is then skipped with the reason), a dropped round. Gates no ruling may waive: the
fast gate and the off-state comparison.

## 8. Phases

- **Phase 0, the base** (about 3 h). Export the base, Release build with tests, fast gate; machine and load
  recorded. Check the command lines against the UI and the parser (`cont_view`, `pose_policy`,
  `print_states` on `refine3D_states`; a key that does not parse is dropped and recorded). `suite=states
  nthr=1` twice and `suite=assignment nthr=4` once on the base. F05: 80,000 rows, 24,000 / 48,000 / 8,000
  by `labels_f05.txt`, the start project with one state (if `PT05` carries the labels, import the stack
  with `oritab_true.txt` less its states), `acc3.py` reproducing 0.927 on the kept labels of
  `dn_F05_428_1`. The consensus map of F05 once (`reconstruct3D nstates=1`, registered as `run_states_route`
  does). Exit: build and gate; the two base runs compared; the F05 start project and its counts; the time
  plan.
- **Phase 1, the fixtures** (about 20 h: `states` 277 s and `consensus` about 1,000 s a run at 8 threads,
  measured 2026-11-21 for D global; the rest unmeasured). The test edit: `cont_view` and `pose_policy`
  passed on by every route that runs `refine3D_states` (`states`, `consensus` and their `hard_` and
  `_identical` forms), the path check following the solver's direction count; the policy's row. Build,
  gate, off-state comparison. A Debug tree: `suite=states cont_view=lm` under each policy ends without a
  run-time error. `suite=assignment nthr=4 cont_view=lm` passes. Then the twelve profiles (3 routes, 4
  cells) as loops over `seed_offset` at the test's front door, each execution in its own directory, D given
  as `cont_view=no` so that its BENCH reports are kept. Then the timings: `states` at offset 0, each cell
  three times, alone on the machine. Exit: twelve directories of 20 `metrics.tsv`; the table of decision 4
  a route and policy; the timing table with its spreads.
- **Phase 2, F05** (72 h at most). The runs of decision 5, each from a fresh copy of the start project.
  After each: the labels after the flex_pca start and the final labels scored; pose errors against
  `truth_f05.txt` a state, split as section 6 says; the final maps docked on the truth maps
  (`dock_eval.sh`); wall time, iterations, per-worker peak memory by pass, the view-pass records. Exit: a
  line a run in `summary.tsv`; the reading of decision 6 a cell.
- **Phase 3, the report**. `multistate_cont_view_states_validation_report.md` beside this plan, in the
  how-to's order: what was learned first (a cell: labels, poses, maps, cost), deviations, defects fixed,
  the evidence, left open (real data with its command lines, profile S). The status line here, the row in
  `multistate_continuous_view.md`, the README row. Exit: the report; no job left running.

### File table

| File | What | Phases |
| --- | --- | --- |
| `commanders/test/simple_commanders_test_highlevel_msworkflows.f90` | the routes pass the two keys on | 1 |
| `ui/simple_test/simple_test_ui_highlevel.f90` | the test's help names the keys, if needed | 1 |
| `doc/policies/test_environment_policy.md` | the test's row | 1 |
| `doc/implementation_notes/rejected/multistate_cont_view_states_validation.md` | Progress, status | each |
| `doc/implementation_notes/planned/multistate_cont_view_states_validation_report.md` | the report | 3 |
| `doc/implementation_notes/planned/multistate_continuous_view.md` | its row for profile M | 3 |
| `doc/implementation_notes/README.md` | the row | 3 |
| `simple_refine3D_states_controller.f90` | defect, if needed | 1 2 |
| `strategies/search/simple_strategy3D_matcher.f90` | defect, if needed | 1 2 |
| `strategies/search/simple_strategy3D_srch.f90` | defect, if needed | 1 2 |
| `strategies/search/simple_matcher_memory.f90` | defect, if needed | 1 2 |
| `strategies/search/probabilistic/simple_strategy3D_prob.f90` | defect, if needed | 1 2 |
| `strategies/search/probabilistic/simple_eul_prob_tab_neigh.f90` | defect, if needed | 1 2 |
| `strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | defect, if needed | 1 2 |
| `pftc/simple_polarft_cont_calc.f90` | defect, if needed | 1 2 |

## The launch

Launched 2026-12-11 from a snapshot (the maintainer's word: "Launch the snapshot", then "Wait for it"). The
working tree held uncommitted work of that day: the projector device, whose new modules are untracked, and
three changes to the code under test (one solve a state, 18:10; the `inpl_cont` default `no` and `solve3D`'s
default `cont_view=lm`, 21:37 to 21:42). `arun launch` copies tracked files only, so the working tree,
tracked and untracked, was committed as one commit in a clone, `~/src/SIMPLE_ms_cont_view` on the Mac (never
pushed), and the run was launched from it; nothing was committed in the maintainer's checkout. The same tree
built on dell2 without MLX and passed the fast gate, 15 of 15, before the launch. The run's diff is against
the snapshot: it applies to a checkout whose `src` tree is the one of the status line
(`git rev-parse <commit>:src`), and the clone stays until that diff is applied.

## Progress

(one entry a phase, written by the run)
