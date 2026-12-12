# refine3D_states with the continuous view solve by default: final assignment and validation on dell2

**Status, 2026-12-12.** Phase 1 was implemented and gated in the maintainer's checkout on 2026-12-12,
before launch. The dell2 run starts at Phase 0 and only reruns the Phase 1 gates. Phase 0 records the
commit carrying this working tree. Supersedes
[multistate_cont_view_states_validation.md](multistate_cont_view_states_validation.md), whose run `ms_cont_view`
the maintainer stopped on 2026-12-12 before it reported. Its decisions 2 to 8 (ruled 2026-12-11) carry over as
decisions V2 to V8 below, with the numbers frozen that day.

## 1. Why

On 2026-12-12 `refine3D_states` took `cont_view=lm` as its default (maintainer's ruling), and the seed draw of
the continuous solve changed: every state now draws with the particle's one variate over its seeds ranked by
distance, so similar states start from seeds of the same rank. The draw had been independent per state, and
the state draw that followed weighed the luck of the seed draws as well as the states. The evidence behind the
default is one Mac run of `suite=states`. That route starts at the true poses and its labels are saturated, so
it can show a loss, not a gain. `hard_states`, `consensus` and the SNR 0.05 benchmark F05 have not run under
the solver. Before Phase 1, each delivered label came from the particle's last sampled iteration at
`prob_beta=0.3`. Phase 1 adds a draw at the physical posterior, as in `solve3D`
(`run_multistate_final_assignment`). The remaining phases measure both arms with that pass in place.

## 2. Contract

- Code under test: the base (default `cont_view=lm`, the common seed variate, the test passing `cont_view` and
  `pose_policy` to every `states` and `consensus` route) plus Phase 1's final assignment.
- The arms differ in one key: D is `cont_view=no`, L is `cont_view=lm`, both given explicitly so that the BENCH
  reports are kept. Same seeds in both. Both arms end with the final assignment.
- Everything else is the base's default. Nothing is tuned: no bound, tolerance, `nspace`, `topk`, schedule or
  floor changes in this run.

## 3. Decisions

Ruled 2026-12-12 (maintainer): `cont_view=lm` the default of particle `refine3D_states`; the test forwards the
keys on every route; the common seed variate; a plan for the final assignment (this one).

Ruled 2026-12-12 (maintainer, "Rule as proposed"):

- **F1. The final assignment.** After the march, before the final reconstruction, in the particle lineage only
  (`refine3D_states_cavgs` keeps its ending): one `refine3D` iteration over every active particle at the
  march's last keys (band, crop, references, route, bank), `prob_beta=1` without `prob_beta_end`, `topk=1`,
  `update_frac=1`, `balance=none`, no `sticky_sampling`, `trail_rec=no`, `volrec=no`. The final
  reconstruction then uses its labels and poses. It scores with the noise the march ends on, because the
  anneal keys are stripped after the march.
- **F2. Its route follows the pose policy.** `local` stays `geom`, `global` stays `state`. (`solve3D`'s final
  pass uses `state` whatever its last stage ran; here `local` promises a pose kept in its neighbourhood.)
- **F3. D's final pass is its march route at the physical posterior** (`prob_neigh` on 2,500/500), not the
  dense `refine=prob` that `solve3D` uses without the solver. The arms then still differ in one key.
- **F4. It replaces the missing-update pass.** It updates every active row, so coverage is complete by
  construction and L no longer builds the 2,500-direction greedy bank at the end.
  `read_update_coverage` still runs afterwards as the check.
- **F5. Readout.** The pass logs how many active particles changed state, and how many moved more than the
  stage's angular spacing (`>>> REFINE3D_STATES FINAL ASSIGNMENT ...`). The fixtures read the final labels.

Carried over (ruled 2026-12-11, frozen):

- **V2.** Four cells: D and L under `pose_policy=global` (image-scored seeds) and `local` (geometric seeds).
- **V3.** Profiles `states` (true poses, 3 compositional states, SNR 1, 3,000 particles), `hard_states`
  (2 conformational states 80/20, SNR 0.5) and `consensus` (single-state `solve3D`, then `refine3D_states`), 20
  seed offsets (0 to 19) a cell, the arms paired by offset, 8 threads, two executions at a time.
- **V4.** Reading a fixture cell, L against D, per metric of `metrics.tsv`. S is the shift of the median in
  units of the larger robust spread, positive when L is better (`simple_test_profile_stats.f90`). Count is the
  number of runs that meet the route's floors (`states`) or resolve every true state (`hard_states`,
  `consensus`). *Loss*: S at or below -3 on a label metric (adjusted Rand index, accuracy, smallest recall,
  largest population error, discrimination margin) or a count 5 or more below D's; *small* if every L run still
  meets the floors. *Gain*: S at or above +3 or a count 5 or more above D's. Otherwise *no difference shown at
  20 seeds*. Poses and maps are read by S the same way.
- **V5.** F05 (80,000 particles, three ribosome assemblies 30/60/10 %, SNR 0.05, box 128 at 3 Å), from the
  true poses and the consensus map: `simple_exec prg=refine3D_states nstates=3 pgrp=c1 mskdiam=300 nparts=2
  nthr=8`, one run at a time: global D, global L, local D, local L at `SIMPLE_SEED=20261211`; the same four at
  `20261212` if the first four took under 36 h.
- **V6.** F05 labels scored by `acc3.py` against `labels_f05.txt`: *separated* (accuracy at least 0.90, every
  recall at least 0.75), *partial* (accuracy at least 0.75 or exactly two states), *failed*. L *holds* in a
  cell when in each pair its class is not below D's. Two pairs a cell are a lead, not a finding.
- **V7.** Cost is reported, not judged: wall time, whole-iteration time, per-worker `match3D peak RSS (GiB)`
  by pass, and for L the view-pass records.
- **V8.** A defect of the L path that ends a run is diagnosed and fixed in a file of the table's defect rows,
  under the gates of section 5. A loss of quality is diagnosed (block, state, grid flips, share of solves that
  improve their seed, the final pass's changes) and reported, never fixed here.

## 4. Not in this plan

Real data (no set with known states on dell2; the report gives the command lines). `solve3D`, profile S,
`refine3D_states_cavgs`, the GPU route, solver tuning. Solving more than one seed a state.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | none | Release build with tests, fast gate |
| 1 | result-changing, both arms | fast gate; `suite=assignment nthr=4`; `suite=states nthr=8 seed_offset=0` in the four cells meets its floors; a Debug tree runs `suite=states cont_view=lm pose_policy=local` without a run-time error |
| a defect fix | result-changing for L, identical for D | the Phase 1 gates; the failed cell rerun |
| 2, 3 | none | none |
| 4 | docs | none |

## 6. Acceptance

- Hypotheses, each with its measurement: L keeps the labels (no loss in any cell); L's median rotation error
  is below D's by more than 3 spreads from true poses (`states`); L's matcher peak memory is below D's in
  the march; L's march takes longer; the final pass changes few labels where the march converged (F5).
- `states` labels are saturated (adjusted Rand index 1.000, spread 0.0003): it can show a loss, not a gain.
  `consensus` resolved every state in 11 and 14 of 20 runs in November: its count is noisy.
- The F05 final maps are kept under `scratch/keep/f05/<run>/` for the maintainer.

## 7. Common rules and stops

No new parameter or key. No floor, tolerance or seed changed. A run is never repeated until it passes: a
failed execution is a result. One heavy job at a time for timings, the load recorded. Code comments cite no
document. Stops: the base does not build or fails the fast gate; Phase 1 cannot meet its gates without a file
outside the table; a defect whose fix changes a D result; less than 40 GB of disk. Not stops: a loss, a failed
execution, a cell D cannot judge, F05 inputs that fail their counts (Phase 3 skipped with the reason).

## 8. Phases

- **Phase 0, the base** (about 3 h). Export, Release build with tests, fast gate, machine and load recorded.
  `suite=assignment nthr=4`. Default identity: `suite=states nthr=1 seed_offset=0` without `cont_view` and
  with `cont_view=lm` give identical `metrics.tsv`. F05: 80,000 rows (24,000 / 48,000 / 8,000 by
  `labels_f05.txt`), the one-state start project, `acc3.py` reproducing 0.927 on the kept labels of
  `dn_F05_428_1`, the consensus map. Exit: build and gate; the identity; the F05 start project; the time plan.
- **Phase 1, the final assignment.** F1–F5 were implemented and gated in the maintainer's checkout on
  2026-12-12, before launch. On dell2, start at Phase 0, then rerun only the Phase 1 gates in section 5
  and record the final-assignment and coverage lines for each seed-0 cell.
- **Phase 2, the fixtures** (about 20 h). The twelve profiles (3 routes, 4 cells) as loops over `seed_offset`,
  each execution in its own directory, both arms with the key given. Then `states` at offset 0, each cell three
  times alone on the machine. Exit: twelve directories of 20 `metrics.tsv`; the V4 table a route and policy;
  the timing table; the F5 readout a cell (median and range).
- **Phase 3, F05** (72 h at most). The runs of V5, each from a fresh copy of the start project; labels after the
  flex_pca start and final labels scored, with the final pass's readout; pose errors a state,
  split into particles the march updated and the rest; final maps docked on the truth maps (`dock_eval.sh`);
  wall time, iterations, peak memory by pass, view-pass records. Exit: a line a run in `summary.tsv`; the V6
  reading a cell.
- **Phase 4, the report.** `refine3D_states_cont_view_validation_report.md` beside this plan: a cell's labels,
  poses, maps, cost and final-pass effect first; then deviations, defects, evidence, left open (real data with
  its command lines). The status line here, the row in `multistate_continuous_view.md`, the README row.

Defaults: run name `rs_cont_view`, root `dell2:~/agent_runs/rs_cont_view`; F05 inputs read only from
`~/agent_runs/ms_abinitio/scratch/keep/F05`; the tools of `~/agent_runs/ms_anneal/scratch/keep/tools` copied
and repointed.

### File table

| File | What | Phases |
| --- | --- | --- |
| `simple_refine3D_states_controller.f90` | the final assignment; defect, if needed | 1 2 3 |
| `commanders/simple/simple_commanders_refine3D.f90` | opt the class-average lineage out of the final assignment | 1 |
| `doc/policies/heterogeneity/refine3D_states_policy.md` | the ending | 1 |
| `docs/algorithms/heterogeneity_analysis/refine3d_states.md` | the ending | 1 |
| `doc/implementation_notes/planned/refine3D_states_cont_view_validation.md` | Progress, status | each |
| `doc/implementation_notes/planned/refine3D_states_cont_view_validation_report.md` | the report | 4 |
| `doc/implementation_notes/planned/multistate_continuous_view.md` | its row | 4 |
| `doc/implementation_notes/README.md` | the row | 4 |
| `commanders/test/simple_commanders_test_highlevel_msworkflows.f90` | defect, if needed | 1 2 |
| `strategies/search/simple_strategy3D_matcher.f90` | defect, if needed | 1 2 3 |
| `strategies/search/simple_strategy3D_srch.f90` | defect, if needed | 1 2 3 |
| `strategies/search/simple_matcher_memory.f90` | defect, if needed | 1 2 3 |
| `strategies/search/probabilistic/simple_strategy3D_prob.f90` | defect, if needed | 1 2 3 |
| `strategies/search/probabilistic/simple_eul_prob_tab_neigh.f90` | defect, if needed | 1 2 3 |
| `strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | defect, if needed | 1 2 3 |
| `pftc/simple_polarft_cont_calc.f90` | defect, if needed | 1 2 3 |

## Progress

### Phase 1, maintainer's checkout, 2026-12-12

Particle `refine3D_states` runs one full-population assignment before final reconstruction. It uses the
march's last maps, band, crop, shifts, route and bank, with `prob_beta=1`, `topk=1` and reconstruction
disabled. Removing the sampling keys selects all active rows. At anneal weight 1 the scorer reads the
measured sigma2 spectra directly. The final pass uses that same scoring rule after the march strips the
anneal keys. No extra noise key was needed. Class averages retain their existing coverage and recovery path.

Builds and logs are under `/private/tmp/simple-final-assignment.Wcb1Rx` on the maintainer's Mac. The
Release build is the checkout's `build/`; the separate `debug-build/` under the log root has GNU Fortran
runtime checks (`-fcheck=bounds,do,mem`). Each workflow ran in its own directory with CPU matching.

- Before editing, `make -C build -j8` and `scripts/run_fast_gate.sh build` passed (15/15, 63.9 s).
  `build/bin/simple_test_exec test=unit_pftc_align2D3D` passed 9,872 assertions, including all 2,051
  continuous in-plane checks. `test=polar_matching_bench suite=fills nthr=4` found zero differences
  in all seven comparison columns. `test=multistate_workflows suite=assignment nthr=4` passed, including
  shared-memory/two-worker label agreement for both solvers. `suite=states nthr=8` passed with the solver
  omitted and with `cont_view=no`; both recovered all 3,000 planted labels. See `baseline/build.log`,
  `baseline/gate.log` and `baseline/{unit,fills,assignment,states-default,states-no}/run.log`.
- With F1–F5 in place, `make -C build -j8`, `scripts/run_fast_gate.sh build` and `make -C build install`
  passed. The gate passed 15/15 in 65.7 s. Both fast gates issued the 60 s budget warning.
  `build/bin/simple_test_exec test=multistate_workflows suite=assignment nthr=4` again passed, including
  shared-memory/two-worker agreement. See `phase1/{build,gate,install}.log` and `phase1/assignment/run.log`.
- Ran `build/bin/simple_test_exec test=multistate_workflows suite=states nthr=8 seed_offset=0` with each
  `cont_view` and `pose_policy` pair below. All 32 metric rows passed in each cell. Adjusted Rand index,
  accuracy and smallest state recall were 1.000 throughout. Each log showed a single final iteration at
  beta 1 sampling 3,000/3,000 particles. Global kept `state`, local kept `geom`. The discrete bank was
  2,500/500 in both policies and LM used 1,000/1,000. Each directory below contains `run.log`,
  `metrics.tsv` and the retained `BENCH/` reports.

```text
phase1/no-global   (cont_view=no pose_policy=global)
>>> REFINE3D_STATES FINAL ASSIGNMENT CHANGED STATE/MOVED > 4.06 DEG/ACTIVE: 0/5/3000
>>> REFINE3D_STATES ACTIVE PARTICLE UPDATE COVERAGE UPDATED/ACTIVE/MISSING: 3000/3000/0

phase1/no-local    (cont_view=no pose_policy=local)
>>> REFINE3D_STATES FINAL ASSIGNMENT CHANGED STATE/MOVED > 4.06 DEG/ACTIVE: 0/7/3000
>>> REFINE3D_STATES ACTIVE PARTICLE UPDATE COVERAGE UPDATED/ACTIVE/MISSING: 3000/3000/0

phase1/lm-global   (cont_view=lm pose_policy=global)
>>> REFINE3D_STATES FINAL ASSIGNMENT CHANGED STATE/MOVED > 6.42 DEG/ACTIVE: 0/2/3000
>>> REFINE3D_STATES ACTIVE PARTICLE UPDATE COVERAGE UPDATED/ACTIVE/MISSING: 3000/3000/0

phase1/lm-local    (cont_view=lm pose_policy=local)
>>> REFINE3D_STATES FINAL ASSIGNMENT CHANGED STATE/MOVED > 6.42 DEG/ACTIVE: 0/0/3000
>>> REFINE3D_STATES ACTIVE PARTICLE UPDATE COVERAGE UPDATED/ACTIVE/MISSING: 3000/3000/0
```

- Debug used a separate CMake tree with `CMAKE_BUILD_TYPE=Debug`, `BUILD_TESTS=ON` and GNU Fortran 16.2.0.
  `debug-build/bin/simple_test_exec test=multistate_workflows suite=states nthr=8 seed_offset=0 cont_view=lm pose_policy=local`
  passed all 32 metric rows and exited normally with runtime checks enabled. The readout was
  `0/0/3000` at 6.42 degrees and coverage was `3000/3000/0`. See `phase1/debug-{configure,build,install}.log`
  and `phase1/debug-lm-local/{run.log,metrics.tsv}`.
