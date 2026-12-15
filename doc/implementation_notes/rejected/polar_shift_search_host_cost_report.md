# The host's shift search in the dense table: report of the run `shsrch_host`

Status, 2026-12-11: the unattended run `shsrch_host` (arun, the dell) carried out Phases 0 to 3 of
[the plan](polar_shift_search_host_cost.md) on base `1da3e2d32` (`287e7e096` plus the plan), under rulings R1 to R9.
Nothing is committed. The plan's Progress section holds the detail; evidence paths are under
`/home/elmlundho/agent_runs/shsrch_host` on the dell.

**Nothing was kept: the run changed no source file, only documentation (this report, the plan and its README row).** The search in question is one
shift search of the dense probability table: an L-BFGS-B (limited-memory, bound-constrained quasi-Newton) solve over
the two shift coordinates, with an all-rotation scan of the objective at its start and at every new iterate. On
bgal's cells at one thread it costs 105.5 µs and divides as follows:
- the all-rotation scans, 40.7 %;
- the cost-and-gradient kernel without the shift matrix, 39.3 %;
- the shift matrix, 14.2 %;
- the optimizer's own code with the calls between it and the kernel, 3.6 %;
- the rest of `minimize_in_cell`, 2.2 %.

What happened to each phase:
- **Phase 1 (the optimizer's side) was struck.** Its 3.6 % is under the strike rule's 15 %.
- **Phase 2 (the kernel's side) kept nothing.** Its one candidate, moving the single-to-double conversion of the
  particle out of the evaluation, made the search slower and changed 5 of 8,000 benchmark searches. Restructurings
  outside its target gain at most about 4 %, under the keep rule's 10 %.
- **The M5 read.** With nothing kept, decision 6's read on the M5 has no change to judge (section 6).

## 1. What was learned

- **The split is stable across sizes and teams.**

  | Cells | Search | (1) scans | (2) kernel | (3) shift matrix | (4) optimizer + calls | (5) rest |
  | --- | --- | --- | --- | --- | --- | --- |
  | bgal at one thread, weighted over the dense stages | 105.5 µs | 40.7 % | 39.3 % | 14.2 % | 3.6 % | 2.2 % |
  | bgal under production's team (4 parts × 6 threads, machine full) | 186 to 255 thread-µs | 34 to 36 % | 45 to 48 % | 14 to 15 % | 2.6 to 3.6 % | 1.5 % |
  | benchmark (`suite=shsrch`, 61 rings, 364 rotations) at one thread | 353 µs | 45.8 % | 38.5 % | 12.5 % | 1.3 % | 1.9 % |

  - Share (4) is a near constant 3.3 to 4.0 µs a search, about 0.3 µs an evaluation. It shrinks as the cells grow.
  - An evaluation costs 3.3 µs at 22 rings and 200 rotations, and 15.1 µs at the benchmark's sizes.
  - The kernel's share grows when the cores are shared, the scans' share with the number of rotations.
  - Method: per-thread wall-clock timers in a scratch copy of the source (`scratch/keep/timers.patch`); they cost
    0.0 to 0.3 %, or up to 1.5 % with the timers inside an evaluation. The split was taken on six dense iterations of
    a bgal run, each copied mid-run and part 1 replayed at one thread (section 5), and on the benchmark.
- **The optimizer's own code is small for two variables.** The profile was read directly from gprof's sample
  histogram (`scratch/keep/tools/gmon_hist.py`): gprof's line mode fails on these binaries, and its flat profile
  credits GCC's local clones (`mainlb.17.constprop.0`, `*._omp_fn.0`) to the wrong routine. The parts:
  - the L-BFGS-B routines themselves (`mainlb`, `dtrsl`, `lnsrlb`, `dcsrch`, `projgr` lead);
  - saving and restoring the floating-point state, which gfortran does around every procedure of a module that uses
    `ieee_arithmetic`, as the search object's module does;
  - OpenBLAS's level-1 helpers;
  - zeroing the 2,665-double workspace at every solve.

  Even removing all of it would save under 4 % of a search.
- **The kernel has no shift-independent work worth moving.** Its cost is complex double-precision arithmetic on
  arrays it receives as pointers of unknown stride: about 19 instructions an element, much of it reshuffling, with
  three in-order sums. The particle's single-to-double conversion is the only work that does not depend on the shift.
  Moving it out (per-thread double copies) was slower, and changed a few results because the compiler fused
  multiply-adds differently (294 instead of 552 such instructions).
- **The sums are not the bottleneck; layout is worth about 4 %.** On contiguous arrays the kernel is about 4 %
  faster. Taking two rings a pass adds nothing, and a contiguous shift-matrix recurrence does not help. Whether such a
  rewrite keeps the bits depends on the compiler, not on the source: the contiguous form alone changed results, the
  same with two rings a pass did not.
- **The base is reproducible.** Every record file of the benchmark repeats byte for byte over rounds; the
  fixed-input fills harness (`suite=fills`) gives zero differences; the simulated workflow's outputs are identical.
  bgal repeats at a fixed seed with several threads: final maps, sigma2, FSC and particle records byte-identical
  across Phase 0's two runs. A third bgal run, on an instrumented build, diverged at the symmetry-axis search after
  stage 4. That search is not reproducible with several threads (the defect ruling R3 names), and the searches
  themselves were identical up to it.
- **The benchmark is not production's search.** `suite=shsrch` makes two all-rotation scans a search that production
  does not (the plan said one): `gen_best_objfun_val` before the search, and the scan at the stored shift inside it,
  because the benchmark passes no `origin_corr`. Inside the search object its searches make 5.47 scans, production's 4.53.
- **The fill's refinement record holds more than the searches.** `fill refinement (thread-s)` also counts the
  candidate pool, the joint in-plane screen and the keep stage. On bgal the searches are 77 % of it.

## 2. What changed, phase by phase

The diffs are under `/home/elmlundho/agent_runs/shsrch_host/review/` on the dell.

| Phase | Files | Diff |
| --- | --- | --- |
| 0, the base and the split | the plan: the rulings of the run in section 3, Phase 0's Progress | `review/phase_0.diff` |
| 1, the optimizer's side | the plan: Progress (struck) | `review/phase_1.diff` |
| 2, the kernel's side | the plan: Progress (no change passed) | `review/phase_2.diff` |
| 3, the record and the report | the plan: status line and Progress; this report (new); `doc/implementation_notes/README.md`: the row | `review/phase_3.diff` |

No source, test or script file changed: 3 files in all, each documentation.

## 3. Decisions taken under delegation

- **Where the split was taken (Phase 0).** The benchmark's sizes are compile-time constants, so the benchmark could
  not be set to bgal's polar sizes without an edit. bgal's cells came instead from a third bgal run on the
  instrumented copy: it copied its run directory at six dense iterations, and part 1 of each was replayed from its
  worker command line at one thread. Progress, Phase 0, "The split".
- **Timers counting only inside a search (Phase 0).** The first instrumented copy also counted the strategy's joint
  refinement, which shares `run_optimizer`. It was found by a negative remainder and fixed before any number used.
  Progress, Phase 0.
- **The profile read directly (Phase 0).** gprof's histogram was attributed with `nm` and `addr2line` from a build
  with `-g` (the same code size as the base's), because gprof itself misattributes. Progress, Phase 0.
- **Candidates judged in copies (Phase 2).** Each was built from the phase-start sources plus its patch and judged
  there. Only a change that passed decisions 2 and 5 would have gone into the repository; none did. Progress,
  Phase 2.
- **Outside the target, measured but not adopted (Phase 2).** Phase 2's target is work moved out of the evaluation,
  and the run's rules forbid restructuring expressions. The layout restructurings were therefore measured in scratch
  copies only, to report what they are worth. Progress, Phase 2.
- **No bgal or streptavidin rerun (Phase 3).** The phase notes skip them when nothing was kept: Phase 0's runs are
  the record. The fast gate ran on Release and Debug builds of the final tree.

## 4. Deviations from the plan

- **The benchmark makes two extra scans a search, not one** (section 1). All benchmark numbers include both.
- **The 6vxx workflow fails its own gate on the base.** At seed offset 0 and one thread, `simulated_workflow_6vxx`
  failed identically in both base runs: map-to-truth correlation 0.60 against a floor of 0.8. Recorded, not judged:
  decision 2 compares the outputs, which are identical.
- **Phase 2's candidate never entered the repository**, so there was nothing to restore. It failed decision 2 at six
  threads after passing at one: the one-thread file holds 200 particles, the six-thread file 2,000.
- **The M5 read has no change to judge** (section 6).
- **A defect outside the plan.** bgal's symmetry-axis search is still not reproducible with several threads at this
  base, as R3 expected. Phase 0's two runs happened to agree.

## 5. Evidence against Phase 0's base

- **Builds and gates.** Base Release and Debug: fast gate 15 of 15 each (Phase 0). The final tree (the repository,
  whose code is the base's) Release `repo/build` and Debug `scratch/keep/build_debug_3`: fast gate 15 of 15 on both
  (Phase 3, `scratch/keep/p3_gates.log`, `scratch/keep/p3_logs/`).
- **Identity, base against base (decision 2).**
  - (a) and (b): the one- and six-thread record files of `suite=shsrch` are the same bytes over three rounds (md5
    `88daa2bf…` and `7e03f78a…`).
  - (c): `suite=fills` twice: 96 rows each, every difference 0.
  - (d): `simulated_workflow_6vxx` twice: `test=identity` passed, 187 files the same.
- **The benchmark's base rounds** (`polar_matching_bench suite=shsrch nspace=2500 nstates=1`; `wall_s` is the best of
  three repeats; a search is four a particle):

  | Team | Rounds, `wall_s` | Median | Spread | Thread-µs a search |
  | --- | --- | --- | --- | --- |
  | 6 (`taskset -c 0-5`, 2,000 particles) | 0.5117 / 0.5179 / 0.5138 | 0.5138 | 1.21 % | 385.4 |
  | 1 (`taskset -c 0`, 200 particles) | 0.2900 / 0.2908 / 0.2911 | 0.2908 | 0.38 % | 363.5 |

- **bgal and streptavidin on the base** (the solve3D command lines of the phase notes; dense iterations are those
  whose table is `refine=prob`):

  | Run | Wall | Searches | Evaluations a search | Scans a search | Thread-µs a search: refinement / scans / solver alone |
  | --- | --- | --- | --- | --- | --- |
  | bgal 1 | 12:22.8 | 7,085,400 | 12.456 | 4.531 | 288.5 / 81.6 / 139.2 |
  | bgal 2 | 12:43.6 | 7,085,400 | 12.456 | 4.531 | 305.8 / 86.3 / 148.3 |
  | streptavidin | 13:51.9 | 15,272,208 | 19.032 | 5.118 | 525.6 / 101.4 / 161.2 |

- **Every change tried**, timed in interleaved rounds against the base at one thread and at six:

  | Change | One thread: fall | Six threads: fall | Identity | Outcome |
  | --- | --- | --- | --- | --- |
  | H1, double copies of the particle and CTF (in the target) | -0.9 % (slower) | -0.5 % (slower) | six-thread file differs, 5 of 8,000 searches | removed: fails decisions 2 and 5 |
  | X4, kernel on contiguous arrays (outside) | 4.2 % | 4.4 % | six-thread file differs | measured only |
  | X3, X4 with two rings a pass (outside) | 4.1 % | 3.7 % | identical | measured only |
  | X5, X3 with a contiguous shift-matrix recurrence (outside) | 2.1 % | 2.4 % | identical | measured only |

  Patches: `scratch/keep/phase2_patches/`; records: `scratch/keep/bench/p2x*`.

## 6. Left open for the maintainer

- **The M5 read (decision 6).** Nothing was kept, so there is no change to time. If the M5's own split and base
  numbers are wanted beside the dell's, these are the commands, at the base (`env -u MallocNanoZone` before every Mac
  timing):

  | Command | Quantity | Dell | M5 |
  | --- | --- | --- | --- |
  | `env -u MallocNanoZone simple_test_exec test=polar_matching_bench suite=shsrch nspace=2500 nstates=1 nthr=1`, three rounds | median `wall_s`, spread | 0.2908 s, 0.38 % | |
  | the same with `nthr=<the Mac's team>` (the dell's team: `taskset -c 0-5 nthr=6`) | median `wall_s` of the team's row, spread | 0.5138 s, 1.21 % | |
  | the same, one thread, the scratch copy with `timers.patch` and `-DSHS_INNER` | the split (1) to (5) | 45.8 / 38.5 / 12.5 / 1.3 / 1.9 % | |

- **Decision 7's counts and what each result-changing idea would save at most** on bgal at one thread. Each is an
  oracle's bound, none was built.

  | Idea | Count it rests on | At most |
  | --- | --- | --- |
  | Fewer scans: skip the solver's scan where the rotation would not change | the scan changes the rotation in 9.1 / 8.7 % of callbacks (stage 3), 6.1 / 5.9 % (stage 4), 4.3 / 2.4 % (stage 5); 3.1 to 3.7 of 4.1 to 4.6 scans a search are inside the solver | about 30 % of a search (the in-solver scans at an unchanged rotation) |
  | A cheaper scan, near the current rotation only | the scans hold 40.7 % of a search, 9.1 % each | at most the in-solver scans' 31.5 %, less what the cheaper scan costs |
  | Work shared across a particle's searches | 0: no particle searches the same reference twice (25 to 55 searches a particle) | nothing, at the reference copy |
  | Another solver | the optimizer's own code is 3.6 %; `lm` cost 13 to 34 % more on `prob_neigh` | 3.6 % from the solver's code; the rest only through fewer evaluations |
  | Another tolerance | one evaluation is 4.5 % of a search, one scan 9.1 % | 4.5 % for each evaluation saved, 9.1 % more for each scan saved |

- **Outside this plan's target, measured.** Contiguous kernel arrays are worth about 4 % of a search, with identity
  depending on the compiler's code generation. Any later plan touching this kernel should judge identity on the
  six-thread record file (2,000 particles), not only the one-thread file.
- **Proposed skill lines** (not applied by the run; applied on the maintainer's word on 2026-12-11, lightly
  reworded and with the machine named as x86):
  - `simple-main-pftc`: "On bgal's cells at one thread a dense-table shift search divides into the all-rotation scans
    (~41 %), the cost-and-gradient kernel (~39 %), the shift matrix (~14 %), the optimizer with its calls (~4 %) and the
    rest (~2 %). The kernel's code generation decides its last bits: even exact double copies of its operands changed
    5 of 8,000 searches, so judge an edit there on `polar_matching_bench suite=shsrch`'s six-thread record file, not the
    one-thread one alone."
  - `simple-main-opt`: "L-BFGS-B's own work for two variables is about 0.3 µs an evaluation on the dell (its routines,
    the workspace zeroing, the callbacks' floating-point state around a module that uses `ieee_arithmetic`), under 5 %
    of a polar shift search: not a target for speed."
  - `simple-main-strategies-probabilistic` (optional): "`fill refinement (thread-s)` holds the candidate pool, the joint
    in-plane screen and the keep stage beside the searches; a search's own seconds are `fill scans` plus `fill solver
    alone` plus `minimize_in_cell`'s remainder."

## 7. The tree

`git status --porcelain`:

```
 M doc/implementation_notes/README.md
 M doc/implementation_notes/planned/polar_shift_search_host_cost.md
?? doc/implementation_notes/planned/polar_shift_search_host_cost_report.md
```

`git diff --stat` (the tracked files; the report is new and untracked):

```
 doc/implementation_notes/README.md                 |   2 +-
 .../planned/polar_shift_search_host_cost.md        | 406 ++++++++++++++++++++-
 2 files changed, 406 insertions(+), 2 deletions(-)
```

## 8. Commit message

```
Host shift search of the dense table: the split on x86, nothing kept

The unattended run shsrch_host measured where a dense-table shift search
(minimize_in_cell: L-BFGS-B over two shift coordinates with all-rotation
scans) spends its time on the dell. On bgal's cells at one thread: scans
40.7 %, cost-and-gradient kernel 39.3 %, shift matrix 14.2 %, the
optimizer with its calls 3.6 %, rest 2.2 %.

The optimizer's side was struck by the 15 % strike rule. The kernel's one
piece of shift-independent work, the particle's single-to-double
conversion, was moved into the search's set-up in a copy: slower, and it
changed 5 of 8,000 benchmark searches through the compiler's fused
multiply-adds; removed. Layout restructurings outside the target gain at
most about 4 %. No source changes; the plan's Progress records the run
and this report its result. The plan stays in planned/.
```
