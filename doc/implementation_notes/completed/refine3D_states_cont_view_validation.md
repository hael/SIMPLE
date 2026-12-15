# refine3D_states with the continuous view solve by default: final assignment and validation on dell2

**Status, 2026-12-13: delivered.** Run `rs_cont_view` on dell2 completed Phases 0 to 4 on 2026-12-13, base
`e58eae110` (substituted by ruling for the absent `34b3c40c0`). The report is
[refine3D_states_cont_view_validation_report.md](refine3D_states_cont_view_validation_report.md); the follow-up is
[refine3D_states_view_state_evidence.md](../planned/refine3D_states_view_state_evidence.md).

**Status, 2026-12-12.** Phase 1 was implemented and gated in the maintainer's checkout on 2026-12-12,
before launch. The dell2 run starts at Phase 0 and only reruns the Phase 1 gates. Phase 0 records the
commit carrying this working tree. Supersedes
[multistate_cont_view_states_validation.md](../rejected/multistate_cont_view_states_validation.md), whose run `ms_cont_view`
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
| `doc/implementation_notes/completed/refine3D_states_cont_view_validation.md` | Progress, status | each |
| `doc/implementation_notes/completed/refine3D_states_cont_view_validation_report.md` | the report | 4 |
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

### Phase 0, dell2, 2026-12-12

The launch named commit `34b3c40c0`, which is not in the Mac clone, on origin or in dell2's `~/src/SIMPLE`. No
bundle was supplied. The maintainer ruled that the run uses `e58eae110ea67e6a13f78210c0b70999d8c9342c`
(origin/master, which carries this plan). The commit is exported with `git archive` to
`dell2:~/agent_runs/rs_cont_view/src`; `.deps` is copied from `dell2:~/src/SIMPLE/.deps`. The exported tree hashes
to the commit's tree, `0bbc40d3e` (`keep/phase0/tree_check.txt`). All paths below are under
`dell2:~/agent_runs/rs_cont_view` (`R`).

- Machine: dell2, Intel Core Ultra 7 366H, 16 cores (4 P, 8 E, 4 LP-E), no SMT, 61 GB, Ubuntu kernel 7.0.0-44.
  GNU Fortran 15.2.0, CMake 4.2.3, Python 3.14.4. Load at the start was 0.04, with no other jobs. Free disk was
  608 GB on `/` and 788 GB on `/data2` (`R/keep/phase0/machine.txt`).
- Build: `cmake -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF`, installed
  in the tree `R/build_rel` (`-O3 -march=native`, `USE_MLX=OFF`). `make -j16` passed. The fast gate passed 15/15
  in 14 s (`R/keep/logs/{build_rel.*,fast_gate_build_rel}.log`, `R/keep/logs/phase0.log`).
- `suite=assignment nthr=4` passed 80/80 rows in 2 min 54 s.
- Default identity: `suite=states nthr=1 seed_offset=0` ran in separate directories, once without `cont_view` and
  once with `cont_view=lm`. Both passed 32/32 rows in about 18 min (run concurrently with the assignment suite,
  so this is not a timing). Their `metrics.tsv` files are byte-identical. Both logged final assignment `0/2/3000`
  at 6.42° and coverage `3000/3000/0` (`R/scratch/phase0/states_t1_{default,lm}`; copies in `R/keep/phase0/`).
- F05 verified (`R/keep/phase0/f05_inputs.txt`): `labels_f05.txt` has 80,000 rows, 24,000 / 48,000 / 8,000 in
  states 1 / 2 / 3. `oritab_true.txt` and `truth_f05.txt` each have 80,000 lines. `acc3.py` scored
  `dn_F05_428_1/1_solve3D/states_iter081.txt` at accuracy 0.9271, ARI 0.8455 and recall 0.889 / 0.969 / 0.794,
  *separated*. PT05 holds the true labels, so the start project was imported again with `state=1` throughout.
  `reconstruct3D nstates=1 pgrp=c1 mskdiam=300 nthr=8 mkdir=yes` then built the consensus map in 38 s (6.00 Å at
  both FSC 0.5 and 0.143, Nyquist). `R/keep/f05/start/F05S_start.simple` has 80,000 `ptcl3D` rows, all in state 1,
  one volume with its FSC and no class averages, so `refine3D_states` samples with `balance=none`.
  `R/keep/f05/start/` holds the log.
- Tools: `R/keep/tools` contains the `ms_cont_view` copies of the `ms_anneal` tools (`acc3.py`, `label_flows.py`,
  `profile_cells.py`, `bench_table.py`, `dock_eval.sh` repointed to this run's environment). Two tools are new.
  `pose_err.py` gives rotation and shift errors against `truth_f05.txt`, with R = Rz(e3) Ry(e2) Rz(e1) as in
  `rotmat`; it reads zero on the start project. `fa_readout.py` collects a cell's final-assignment and coverage
  lines.
- Time plan, from these measurements and `ms_cont_view`'s profiles on the same machine: the Phase 1 gates take
  about 1 h, most of it in the Debug run. Phase 2's profiles run two executions at a time. `states` takes about
  7 min a pair and `hard_states` about 6.5 min, so about 4.5 h for each route's 40 pairs. `consensus` has no
  measurement on this base; November's 8.5 min a D run puts it at 7 to 8 h. The 12 timing executions take about
  1.2 h. Phase 2 totals about 18 h. Phase 3 is capped at 72 h, and its second round runs only if the first four
  runs finish within 36 h.

### Phase 1, dell2, 2026-12-12

All Phase 1 gates passed on `R/build_rel`; logs are in `R/keep/logs/phase1.log` and copies in `R/keep/phase1/`.
The fast gate passed again (15/15, 13 s). `suite=assignment nthr=4` passed 80/80 rows in 2 min 19 s. The four
`suite=states nthr=8 seed_offset=0` cells ran two at a time, D first. Each passed all 32 rows with 0 failing a
floor and coverage `3000/3000/0`, so no active particle went unassigned. The final-assignment lines are exact and
match the Mac reference counts:

```text
R/scratch/phase1/no-global   (cont_view=no pose_policy=global)   4 min 20 s
>>> REFINE3D_STATES FINAL ASSIGNMENT CHANGED STATE/MOVED > 4.06 DEG/ACTIVE: 0/5/3000
>>> REFINE3D_STATES ACTIVE PARTICLE UPDATE COVERAGE UPDATED/ACTIVE/MISSING: 3000/3000/0

R/scratch/phase1/no-local    (cont_view=no pose_policy=local)    3 min 44 s
>>> REFINE3D_STATES FINAL ASSIGNMENT CHANGED STATE/MOVED > 4.06 DEG/ACTIVE: 0/7/3000
>>> REFINE3D_STATES ACTIVE PARTICLE UPDATE COVERAGE UPDATED/ACTIVE/MISSING: 3000/3000/0

R/scratch/phase1/lm-global   (cont_view=lm pose_policy=global)   4 min 44 s
>>> REFINE3D_STATES FINAL ASSIGNMENT CHANGED STATE/MOVED > 6.42 DEG/ACTIVE: 0/2/3000
>>> REFINE3D_STATES ACTIVE PARTICLE UPDATE COVERAGE UPDATED/ACTIVE/MISSING: 3000/3000/0

R/scratch/phase1/lm-local    (cont_view=lm pose_policy=local)    3 min 38 s
>>> REFINE3D_STATES FINAL ASSIGNMENT CHANGED STATE/MOVED > 6.42 DEG/ACTIVE: 0/0/3000
>>> REFINE3D_STATES ACTIVE PARTICLE UPDATE COVERAGE UPDATED/ACTIVE/MISSING: 3000/3000/0
```

- Debug: separate tree `R/build_dbg` (`CMAKE_BUILD_TYPE=Debug`, flags `-O0 -g -fbacktrace -fbounds-check
  -fcheck=all`, GNU Fortran 15.2.0). `suite=states nthr=8 seed_offset=0 cont_view=lm pose_policy=local` passed
  32/32 rows and exited 0 in 8 min 46 s with the same `0/0/3000` and `3000/3000/0` lines. The log has no runtime
  error. Its three runtime warnings are array temporaries, at `simple_image_freq_anal.f90:243` and twice at
  `simple_final_halfmaps.f90:779`. None of them is on the L path.
- The BENCH records show the final pass as the last `prob_neigh` record with `write partial outputs : F`
  (`volrec=no`). The march ran 9 iterations in D and 10 in L. The view pass solved 3.000 solves a particle. The
  peak matcher RSS was 2.88 to 2.90 GiB in every cell. These are single gate runs, not timings.
  `R/keep/tools/bench_table.py` now lists the final pass apart from the march (`<mode>/final`); the original is
  kept as `bench_table.py.orig`.
- Phase 2 started at 17:03 as one detached chain (`R/keep/scripts/campaign23.sh`): the twelve profiles, then the
  timings, then Phase 3. `R/keep/scripts/status.sh` prints its state.

### Phase 2, dell2, 2026-12-12 to 2026-12-13

The twelve profiles ran from 17:03 on 2026-12-12 to 10:21 on 2026-12-13, two executions at a time (load 10 to
13). The timings ran from 10:21 to 11:01. Every execution has its own directory under
`R/scratch/profiles/<route>_<policy>_<arm>/s<offset>`. The summaries are in `R/keep/phase2/`:
`compare_<route>_<policy>.{tsv,txt}` holds the V4 table, `<cell>/summary_<cell>.txt` the per-run lines, and
`<cell>/final_assignment_<cell>.txt` the F5 lines. Logs are in `R/keep/logs/profile_*.log`. A seed pair took
about 5.5 min in `states`, 4 to 5.5 min in `hard_states` and 15 to 17 min in `consensus`, so the phase took 18 h.

V4, L against D. Count is the number of runs counted by the reading rule; medians are D → L; S is positive when L
is better.

| Route, policy | Count D / L | Labels | Rotation error (°) | Shift error (px) | Maps |
| --- | --- | --- | --- | --- | --- |
| `states` global | 20 / 20 | saturated (accuracy, ARI, recall 1.000 in both); margin S +1.5 | 1.28 → 0.19, S +70 | 0.050 → 0.031, S +18 | corr S +3.0 / +11.9 / +3.1; FSC0.143 state 2 S +7.8 |
| `states` local | 20 / 20 | saturated; margin 0.451 → 0.453, S +4.4, **gain** | 1.68 → 0.15, S +105 | 0.055 → 0.029, S +18 | corr S +11.5 / +10.4 / +5.4; FSC0.143 state 2 S +7.8 |
| `hard_states` global | 20 / 19 | accuracy 0.80 → 0.76, S −0.3; ARI S −0.3; recall S −0.1; margin 0.192 → 0.201, S +3.7, **gain** | 1.20 → 0.21, S +35 | 0.037 → 0.030, S +4.5 | corr S +0.3 / +3.0; FSC0.143 S +1.3 / +2.4 |
| `hard_states` local | 20 / 19 | accuracy 0.68 → 0.89, S +2.0; ARI 0.44 → 0.73, S +1.4; recall 0.59 → 0.83, S +1.7; margin S +3.1, **gain** | 1.62 → 0.18, S +15 | 0.038 → 0.029, S +3.8 | corr S +1.4 / +3.2; FSC0.143 S +1.3 / +2.5 |
| `consensus` global | 20 / 20 | about 1.000 in both, S 0.0; margin S +0.1 | 1.67 → 0.67, S +3.7 | 0.117 → 0.078, S +0.9 | corr S +1.2 to +1.7; FSC0.143 S +0.7 to +2.0 |
| `consensus` local | 20 / 20 | about 1.000 in both, S 0.0; margin S 0.0 | 1.73 → 0.68, S +4.2 | 0.106 → 0.085, S +0.6 | corr S +0.1 to +1.2; FSC0.143 S +1.3 to +2.0 |

No cell shows a loss: no label metric has S at or below −3, and no count is 5 or more below D's. The labels show
no difference at 20 seeds except the discrimination margin, which gains in `states` local and in both
`hard_states` cells. In `hard_states` local, L's medians are higher on every label metric, but by less than 3
spreads. L's poses are better in every cell. L's maps are better (S at least +3) in `states`, and in
`hard_states` local on state 2's correlation.

Failed executions. They are kept where they ran and were not repeated.

- `hard_states_global_L/s3` (exit 1, `every_true_state_resolved`). Both arms start from the same flex_pca
  draw (populations 1006 / 978 / 1016, 1,143 particles randomized). From it, D reaches accuracy 0.644 (its second
  lowest) and L reaches 0.414, mixed states (ARI 0.029). The maps dock at 0.96 to 0.997 and the rotation error is
  0.25°. This is a loss of separation on one hard seed, not a defect.
- `hard_states_local_L/s5` (exit 1, `every_populated_state_has_a_map`). The labels are clean (confusion
  2399/0, 1/0, 0/600). State 2 drained in the march (136, 70, 32, 15 particles), and the final pass moved 14 of the
  last 15 out (`14/0/3000`). The one particle left is in one half, so `simple_rec3D_exec.f90` (about line 952)
  carries its previous volume forward and writes no `rec_final_state02.mrc`. The same seed failed this way in
  `ms_cont_view`. The behaviour sits in `simple_rec3D_exec.f90` and `simple_final_rec.f90`, outside the file
  table, and is reported as a defect for the maintainer. The run counts as resolved under the reading rule.
- `hard_states_local_L/s18` (exit 1, `every_true_state_resolved`). The labels separate the two true states
  without error, but the large one is split exactly 1200 / 1200 (confusion 1200/0, 1200/0, 0/600). Its recall is
  then 0.5, and the check requires more than 0.5. D over-splits the large state in most seeds too, but never
  evenly.
- `consensus` D s6, s10, s16 and s19 (global) and s16 and s19 (local); L s19 (global) and s16 and s19 (local).
  Each failed one floor only, `consensus_median_shift_error_px ≤ 0.150`. D missed it by 0.151 to 0.192 px and L by
  0.155 to 0.171 px. Their labels resolve every state.

F5 readout per cell (changed state / moved more than the stage's spacing, median and range over 20 seeds; D's
spacing is 4.06°, L's is 6.42°). Every line has coverage `3000/3000/0`.

| Cell | D changed | D moved | L changed | L moved |
| --- | --- | --- | --- | --- |
| `states` global | 0 (0–0) | 7 (1–11) | 0 (0–0) | 3 (1–7) |
| `states` local | 0 (0–0) | 3 (0–7) | 0 (0–0) | 0 (0–0) |
| `hard_states` global | 21.5 (0–102) | 23 (3–58) | 27.5 (0–331) | 17.5 (5–220) |
| `hard_states` local | 32 (7–182) | 14 (1–48) | 21 (0–107) | 0 (0–0) |
| `consensus` global | 0 (0–1) | 4 (1–14) | 0 (0–0) | 3 (0–12) |
| `consensus` local | 0 (0–1) | 3.5 (0–11) | 0 (0–12) | 0 (0–0) |

Timings: `states` at offset 0 with 8 threads, each cell three times, one execution at a time. The table is in
`R/keep/phase2/timing/cells.tsv` and the records in `R/keep/phase2/timing/r<k>_<policy>_<arm>/`. The load before
a run was 5 to 7, from the run before it; the first run started at 10.2, just after the profiles. Each value is
the median of the three runs, with the range.

| Cell | Wall (s) | Max RSS (GiB) | March iterations | March match time (s) | Match per iteration (s) | View pass wall / thread (s, median) |
| --- | --- | --- | --- | --- | --- | --- |
| global D | 207 (206–233) | 2.89 (2.88–3.10) | 9 | 104.2 (104.0–120.9) | 13.6 | — |
| global L | 236 (235–256) | 2.87 (2.87–2.88) | 10 | 133.2 (133.1–147.2) | 11.9 | 3.05 / 24.0 |
| local D | 168 (167–174) | 2.89 (2.88–2.91) | 9 | 69.8 (69.5–73.4) | 6.7 | — |
| local L | 157 (156–157) | 2.88 (2.88–2.89) | 10 | 62.7 (62.6–63.0) | 5.9 | 3.76 / 29.6 |

L's view pass runs 3.000 solves a particle, 5.96 sections a solve under global and 7.04 under local, and improves
its seed in every solve (improved fraction 1.000). Its Cartesian references take 132 MB. The final pass peaks at
the same matcher RSS as the march.

The hypotheses of section 6:

- L keeps the labels: **yes**, no loss in any cell.
- L's median rotation error is below D's by more than 3 spreads from true poses (`states`): **yes**. It is
  0.19° against 1.28° (S +70) under global and 0.15° against 1.68° (S +105) under local.
- L's matcher peak memory is below D's in the march: **not shown**. The march peak is 2.87 to 2.89 GiB in both arms.
  Its largest part is outside the view pass.
- L's march takes longer: **under global only**. The march match time is +28 % (133 s against 104 s) and the wall
  time +14 %. Under local L is faster: −10 % match time, −7 % wall. L runs one more march iteration (10 against 9)
  but each costs less: 11.9 against 13.6 s under global, 5.9 against 6.7 s under local.
- The final pass changes few labels where the march converged: **yes**. It changes 0 in `states` and at most 1 in
  `consensus` (one L seed changes 12). It changes 0 to 331 in `hard_states`, where the last stage reached its iteration cap
  before its overlap target in 11 to 14 of 20 runs (none in `states` or `consensus`).

Phase 3 started at 11:01 on 2026-12-13 with a deadline of 11:01 on 2026-12-16 (`R/keep/logs/f05.log`).

### Phase 3, dell2, 2026-12-13

The eight F05 runs of V5 ran one at a time from 11:00 to 20:31 on 2026-12-13. The four runs at `SIMPLE_SEED=20261211` took
4 h 45 min, so the second round at `20261212` ran too. Each run started from a fresh copy of
`R/keep/f05/start/F05S_start.simple` (`R/keep/scripts/f05_run.sh`) and was scored by `R/keep/scripts/f05_score.sh`.
`R/keep/f05/summary.tsv` has one line per run. `R/keep/f05/<run>/` holds the run log, the label scores
(`acc_first.*` after the flex_pca start, `acc_final.*`), the label flows, the pose errors (`pose_err.txt`),
the docking (`dock/dock_eval.txt`), the BENCH table (`bench_table.tsv`) and the final maps with their FSC files
(`maps/`, 145 MB per run). The log is `R/keep/logs/f05.log`. The final maps are kept in `R/keep/f05/<run>/maps`
rather than `R/scratch/keep/f05/<run>/` as section 6 has it.

Every run followed the same schedule. `refine3D_states` reported 80,000 active particles and a sample of 30,000
(`update_frac` 0.375). It ran four stages of three iterations, low-passed from 10 Å to 6 Å. Each stage reached a
state overlap of 1.000 against a target of 0.99, so the march ran 12 iterations. The final pass then sampled
80,000 of 80,000.

| Run | Wall | Start accuracy (class) | Final accuracy, ARI (class) | Final pass: changed / moved / active | Rotation error median (p90), ° | Shift error median, px | Docked correlation, states 1 / 2 / 3 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| global D r1 | 55:16 | 0.805 (partial) | 1.000, 1.000 (separated) | 0 / 972 / 80000 | 1.667 (2.33) | 0.141 | 0.9986 / 0.9988 / 0.9969 |
| global L r1 | 1:40:45 | 0.805 (partial) | 1.000, 1.000 (separated) | 0 / 0 / 80000 | 0.185 (0.343) | 0.040 | 0.9988 / 0.9995 / 0.9980 |
| local D r1 | 40:21 | 0.805 (partial) | 1.000, 1.000 (separated) | 0 / 1014 / 80000 | 1.667 (2.33) | 0.141 | 0.9986 / 0.9988 / 0.9968 |
| local L r1 | 1:21:14 | 0.805 (partial) | 1.000, 1.000 (separated) | 0 / 0 / 80000 | 0.184 (0.342) | 0.040 | 0.9988 / 0.9995 / 0.9980 |
| global D r2 | 55:58 | 0.805 (partial) | 1.000, 1.000 (separated) | 0 / 981 / 80000 | 1.667 (2.33) | 0.140 | 0.9986 / 0.9988 / 0.9969 |
| global L r2 | 1:40:16 | 0.805 (partial) | 1.000, 1.000 (separated) | 0 / 1 / 80000 | 0.185 (0.344) | 0.040 | 0.9988 / 0.9995 / 0.9980 |
| local D r2 | 40:03 | 0.805 (partial) | 1.000, 1.000 (separated) | 0 / 1035 / 80000 | 1.667 (2.33) | 0.141 | 0.9986 / 0.9988 / 0.9969 |
| local L r2 | 1:21:13 | 0.805 (partial) | 1.000, 1.000 (separated) | 0 / 0 / 80000 | 0.184 (0.341) | 0.039 | 0.9988 / 0.9995 / 0.9980 |

The final pass moves particles more than the stage's spacing (4.06° for D, 6.42° for L). Its coverage line was
`80000/80000/0` in every run. The docked correlations are those of each final map against the truth map it matches;
each map's FSC against that truth crosses 0.143 at 6.0 Å (Nyquist) and 0.5 at 6.0 Å (6.1 Å for D's state 1). The correlation against the other truths is
0.10 to 0.29. The march updated every particle, so the "updated" and "all" pose rows are the same. Per state, D's
median rotation error is 1.66 to 1.67°. L's is 0.27° for state 1 (24,000 particles), 0.145° for state 2 (48,000) and
0.25 to 0.26° for state 3 (8,000).

The labels are the same in both arms at every iteration. Scored with `acc3.py` per iteration, the accuracy
of each round's four runs agrees to the fourth decimal. In round 1 it is 0.805, 0.826, 0.826, 0.930, 0.930,
0.930, then 1.000 from iteration 7. Round 2 follows the same steps (0.805, 0.829, 0.829, 0.932, then 1.000). Labels rise
only as the sample reaches particles not yet updated, so every updated particle is assigned its true state in both arms.
From the true poses and the consensus map, F05 does not separate D from L on labels.

Cost per worker (two parts of 8 threads), from the BENCH records; the march figures sum or take the maximum over its 12
iterations:

| Run | March match time (s) | Of which view pass, wall (s) | March peak RSS (GiB) | Final pass match time (s) | Final pass peak RSS (GiB) | Sections per solve, march → final | Seeds improved, final pass |
| --- | --- | --- | --- | --- | --- | --- | --- |
| global D r1 / r2 | 2166 / 2167 | — | 4.90 | 474 / 473 | 6.41 | — | — |
| global L r1 / r2 | 4038 / 4030 | 2327 / 2274 | 3.16 | 1306 / 1301 | 4.67 | 8.6 → 19.1, final 22.5 | 0.987 |
| local D r1 / r2 | 1355 / 1357 | — | 4.78 | 349 / 351 | 6.29 | — | — |
| local L r1 / r2 | 3164 / 3155 | 2887 / 2873 | 3.10 | 1013 / 1008 | 4.62 | 9.8 → 22.9, final 24.0 | 0.962 |

L runs 3.000 solves per particle. Its Cartesian references grow from 272 MB to 406 MB after stage 1. At F05 scale
its peak RSS per worker is 1.7 GiB below D's in both passes: 3.1 against 4.8 to 4.9 GiB in the march, and 4.6 to 4.7
against 6.3 to 6.4 GiB in the final pass. Its march takes 1.9 times D's match time under global and 2.3 times under
local. The view pass is 57 % of L's match time under global and 91 % under local. Its sections per solve grow from
9 to 10 in the first iteration to 19 to 23 in the last, as the band reaches 6 Å. The final pass costs L 2.8 times
D's match time under global and 2.9 times under local.

V6: L is separated in each of the four pairs, and so is D, so L holds in both cells (global, local) at two pairs
each. That is a lead, not a finding. In every pair L's maps dock closer to the truth than D's (0.9980 to 0.9995
against 0.9968 to 0.9988). L's median rotation error is 0.18° against D's 1.67°. D's errors are the same
in every run and state at 1.66 to 1.67°, which looks like its grid's discretization at `nspace` 1,000 from the true
poses. The final pass moves 972 to 1,035 of D's particles more than 4.06°, and 0 or 1 of L's more than 6.42°.

### Phase 4, 2026-12-13

The report is [refine3D_states_cont_view_validation_report.md](refine3D_states_cont_view_validation_report.md).
The status line above, the row in `multistate_continuous_view.md` and the README row were updated. No SIMPLE
source changed in the run; nothing was committed or pushed. The F05 maps stay on dell2 in `R/keep/f05/<run>/maps`.
Disk free at the end: 580 GB. The maintainer asked for a follow-up plan for L's state scoring after F05; it is
[refine3D_states_view_state_evidence.md](../planned/refine3D_states_view_state_evidence.md), not yet ruled.
