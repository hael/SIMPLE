# The fast gate's time: is every test needed, and is each one cheap?

One unattended run on dell. Two phases, one session continued: Phase 0 measures and triages, Phase 1 changes the
tests and reports. It ends for the maintainer's read; nothing is committed.

## 1. Why

The maintainer, 2026-12-18, of the fast gate on the Linux box at work: "It is becoming unacceptable. ... Are all
these tests (1) needed? (2) optimally implemented?" The tail of that gate:

| entry | work box, s |
| --- | --- |
| `unit_project` | 11.14 |
| `unit_numerics` | 15.06 |
| `unit_cart_align3D` | 20.42 |
| `unit_reconstruction` | 23.35 |
| `unit_pftc_align2D3D` | 84.54 |

The suites run side by side (`scripts/run_fast_gate.sh`: `ctest -L fast` on half the cores), so the gate's wall
time is the longest suite's: 84.5 s against the policy's 60 s. On 2026-10-19 the same gate on the 24-core test
machine (Debug) took 11.6 s in all, its longest entry `unit_pftc_align2D3D` 11.6 s (the comment above the fast
suites in `production/CMakeLists.txt`). 327 commits have touched a `*_tester.f90` since.

The rules the gate already has (`AI_notes/policies/test_environment_policy.md`, section 3.2): the whole gate under
60 s of real time, every sub-suite "well under a second", the smallest fixture that exercises the path; a test
that needs more goes to a library suite (section 3.3) instead of being shrunk until it tests nothing.

## 2. What the preparation found (Mac, `build/`, Release with MLX, master `fedd07571`, 2026-12-18)

The gate: 33.5 s wall, 80.4 s summed over the fifteen. 197 sub-suites; 23 take more than half a second. The
slowest, from the suites' reports (`build/test_runs/unit_<area>/SIMPLE_TEST_*/simple_test_*_report.txt`, one line
a sub-suite with its seconds):

| s | sub-suite | suite |
| --- | --- | --- |
| 16.52 | refine3D in-plane state (`simple_strategy3D_inplane_tester`, added `675fdcd8e`, 2026-09-23) | pftc_align2D3D |
| 5.59 | polar device (MLX only; not built on dell) | pftc_align2D3D |
| 4.41 | HHCNN | |
| 4.03 | continuous in-plane | pftc_align2D3D |
| 3.77 | parameters | |
| 2.47 | framed pipe | |
| 2.28 | nonuniform filtering | reconstruction |
| 2.08 | batch accumulation | reconstruction |
| 2.06 | cart calculator | cart_align3D |
| 1.96 | qsys control | |
| 1.69 | wave projector | reconstruction |
| 1.55 | polar shift map kernel | pftc_align2D3D |
| 1.52 | project records | project |
| 1.49 | polar correlation | pftc_align2D3D |
| 1.46 | pose strategy | |
| 1.23 | 3D probability table | pftc_align2D3D |
| 1.20 | qsys resident | |
| 1.18 | stream watcher | |

The sub-suites are registered in `src/main/commanders/test/simple_commanders_test_class.f90` (`add_suite`); each
names its tester's `run_all_*` routine. The work box is about 2.5 times slower on `unit_pftc_align2D3D` than this
Mac in Release; whether it builds Debug or Release is not known here (Phase 0 measures both on dell).

## 3. Decisions

1. Scope: the fifteen `unit_<area>` suites. The library, highlevel and platform entries change only as the
   destination of a check moved out of the gate (decision 5). The MLX-only sub-suites (`polar device`, the
   `gpu_route` cases) cannot be built on dell and are out of scope; the report lists them with their Mac times.
2. Nothing is pinned (ruling R1). The base is the launched copy, recorded in Phase 0 with `git rev-parse HEAD`.
3. Two builds of the base on dell, Release and Debug (the cmake lines of ruling R3), and the same two of the
   working tree. The gate is timed as the build runs it (`scripts/run_fast_gate.sh <tree>`, which runs
   `ctest -L fast` on half the cores) and every suite alone (`simple_test_exec test=unit_<area>`, one thread). The
   build type whose gate is the slower is called the reference build below.
4. Triage. Every sub-suite above 0.5 s in the reference build, and in any case those that make up 90 % of the
   gate's summed time, gets one row in Progress: seconds in both builds; assertions; what it guards (the routine
   and the defect it would catch); the commit that added it and the commits that made it slower (`git log -S`,
   `git log -L` on its tester); where the time goes (a profile with `perf` if installed, else timers around its
   cases); the verdict, one of:
   - keep: it is needed and already cheap enough;
   - shrink: the same checks on a smaller fixture, fewer repeats, fewer grid points, a setup shared between
     cases instead of rebuilt per case, a smaller box, fewer iterations to convergence;
   - split: a small case stays in the gate, the realistic sizes go to the library suite of its area;
   - move: the whole sub-suite goes to a library suite (it is a numerical test on realistic sizes, section 3.3);
   - delete: it duplicates a check another sub-suite makes at no larger cost (name that sub-suite and its
     assertion), or it tests code the compiler shows is dead (skill `simple-dead-code`: the code goes with it);
   - fix the code: the time is in the production routine under test, not in the test (decision 7).
   "Needed" is judged by what breaks unnoticed until the nightly run if the check leaves the gate: a routine that
   changes often and that every workflow runs is needed in the gate; a convergence or accuracy study at
   realistic size is not.
5. Destinations: `lib_reconstruction`, `lib_cart_align3D`, `lib_polar_matching`, `lib_heterogeneity`,
   `lib_single`, `lib_stream` (registered in `production/CMakeLists.txt`; their sub-suites in the same
   `simple_commanders_test_class.f90`). An area with no library suite keeps its check or moves it to the nearest
   library suite by subject; no new CTest entry and no new sub-suite process (`SIMPLE_CTEST_BUDGET` stays 47).
6. Coverage is kept. Every assertion that leaves a sub-suite is accounted for in Progress: moved (where), merged
   (into which assertion), or deleted (why, decision 4). For every sub-suite that is shrunk, split or moved, the
   run plants the defect it exists to catch (a changed sign, a dropped term, an off-by-one in the routine under
   test), shows the sub-suite fails on it before and after the change, and removes the plant. The moved checks
   are run in their library suite.
7. A fix in the code under test is allowed where the cost is an evident inefficiency (repeated I/O or set-up,
   work redone per call that a memo or a loop hoist removes, a quadratic scan of a linear task), the outputs are
   unchanged (the area's library suite and the high-level entries that run the routine, ruling R4), and the change
   stays inside the routine's owner. A larger redesign is a proposal in the report, not done.
8. Targets, set at preparation from the policy's section 3.2 (origin: policy; the maintainer asked for less time,
   no number): in the reference build on dell, the gate's wall time under 20 s and no sub-suite above 1 s; in
   Release, the gate under 10 s. They guide; a miss is not a stop: the report says what remains above them and why.
9. A check that keeps the gate honest: `scripts/simple_check.py ctest_budget` (run by `run_fast_gate.sh`) also
   reads the fifteen reports and lists, as a warning that never fails the gate, every sub-suite above 1 s with its
   suite and seconds, slowest first. Standard library, Python 3.7. Shown to warn on a planted slow sub-suite (a
   report edited in a scratch copy), then the plant removed.
10. Documents: the measured line in the comment above the fast suites in `production/CMakeLists.txt` (date,
    machine, build type, the fifteen together, the longest); `test_environment_policy.md` section 1.1 where a
    check moved between tiers, section 1 for decision 9's warning; the skill `simple-architecture` only if it names
    a moved sub-suite (ruling R5); the plan's row in `AI_notes/notes/README.md`.

## 4. Not in this plan

The library and high-level tiers' own times; MLX sub-suites; the static gate (`scripts/check_tree.sh`); the build
time; the work box itself (the maintainer reruns the gate there).

## 5. Phases

### Phase 0: measure and triage

Build the base (decision 3), run the gate three times in each build, and every suite alone once; keep the reports.
Write decision 4's rows. Exit: the base builds and passes the gate in both builds; the per-suite and per-sub-suite
table for both builds is in Progress with `uptime` beside each block; every triage row has a verdict; the list of
changes Phase 1 makes, in order of seconds saved.

### Phase 1: change, show, report

Work down Phase 0's list, largest saving first. After each change: build, run the sub-suite, its planted defect
(decision 6), and the destination library suite when a check moved. Then decision 9 and 10. Measure in blocks
(ruling R2): one block runs the base and the working build's gate alternately, three times each, in the reference
build and in Release. Exit: both builds pass `scripts/check_tree.sh` and the fast gate; every touched library suite
passes; the coverage account of decision 6 is complete; the block's numbers are in Progress; the report is written.

The report, `fast_gate_time_report.md` beside this plan: first the answer to the maintainer's two questions, in
numbers (gate before and after in both builds; seconds saved by verdict: shrink, split, move, delete, fix); then
the triage table; what moved to which library suite and how much nightly time it adds; the planted defects and
their results; decisions taken under delegation; what is not verified (the work box, the MLX sub-suites, Debug vs
Release on the work box); proposals not done (decision 7's larger redesigns); `git status --porcelain` and
`git diff --stat` against the base; a commit message.

### File table

| files | what | phases |
| --- | --- | --- |
| `src/*_tester.f90` | the testers of the triaged sub-suites and their destinations | 1 |
| `src/main/commanders/test/simple_commanders_test_class.f90` | the sub-suite registrations | 1 |
| `src/main/commanders/test/simple_test_registry.f90` | if a library entry's description changes | 1 |
| `src/*.f90` | decision 7's fixes in the code under test (owner's file only, each named in Progress) | 1 |
| `scripts/simple_check.py` | decision 9 | 1 |
| `scripts/checks/ctest_budget.py` | decision 9: the check `simple_check.py ctest_budget` runs (added in Phase 1, ruling R6) | 1 |
| `src/main/ui/simple_test/simple_test_ui_class.f90` | the `suite=` lists of the suites whose sub-suites move or are added (added in Phase 1, ruling R6) | 1 |
| `src/main/commanders/test/simple_test_*_fixture*.f90` | test fixtures several testers share (added in Phase 1, ruling R6) | 1 |
| `scripts/house_ledger.txt` | a finding count that fell, lowered with `scripts/house/check.py --lower` (added in Phase 1, ruling R6) | 1 |
| `AI_notes/specification/fortran-indexes/*` | regenerated with `scripts/tools/gen_fortran_indexes.pl` after a tester became a submodule and testers gained entries, as `AGENTS.md` asks (added in Phase 1, ruling R6) | 1 |
| `production/CMakeLists.txt` | the measured comment (decision 10); no entry added or removed | 1 |
| `AI_notes/policies/test_environment_policy.md` | decision 10 | 1 |
| `.github/skills/simple-architecture/SKILL.md` | decision 10, ruling R5 | 1 |
| `AI_notes/notes/README.md` | the plan's row | 1 |
| `AI_notes/notes/planned/fast_gate_time.md` | Progress | 0 1 |
| `AI_notes/notes/planned/fast_gate_time_report.md` | the report | 1 |

## 6. Rules and stops

Stop only for: the base fails to build or fails its gate in either build; a change that would need a CTest entry
added or removed; a library suite that cannot be made to pass after a check moved into it; a check that only a
change outside SIMPLE could keep. A verdict a ruling did not foresee is the run's to take and record.

## Progress

### Phase 0: measure and triage (2026-12-18 21:37 to 2026-12-19 05:30, dell)

**Machine and base.** `git -C repo rev-parse HEAD`: `69882d5b625266c2614f47ce0aee24dc06854a19` (this plan's commit on
`fedd07571`; the tree clean at the start). `gfortran --version`: GNU Fortran (GCC) 15.2.1 20260123 (Red Hat 15.2.1-7),
gcc-toolset-15. `nproc`: 24 (CPUs 0-7 performance, 8-23 efficiency cores). `uptime` at the start: 21:37, load 22.76,
22.42, 18.12. `which perf`: none, perf is not installed (and `perf_event_paranoid` is 2). Decision 4's fallback is
used instead of a profile: a case's time is read from the timestamps of the lines it prints (every case prints its
name first, and the fast entries run with `GFORTRAN_UNBUFFERED_ALL=y`, so a line arrives when it is written), and
`strace -f -c -w` counts the system calls. Files changed in Phase 0: this plan only.

**Rulings applied here for the first time.** R1: the base is the launched copy's HEAD above, not pinned. R3: the base
trees `scratch/base/build_rel` and `build_dbg` (a `git archive` copy of HEAD, with `~/src/SIMPLE/.deps/` copied in,
so no OpenBLAS was built) configured with its line and installed into `<tree>/install`. R7: the session started
beside the maintainer's two `gpu_push` `solve3D` runs (load about 22). They ended at 02:39, and the maintainer's
driver (`late_remote.sh`) then started two more (the "late arm") at 02:40, which the run treated as covered by R7.
Those ended at 04:59; from 21:37 to 05:00 the run read, triaged from the source and wrote its tools, and built and
measured from 05:00 on an idle machine (load below 3 at every timing).

**What the code check changed.**
- `polar device` (`simple_polarft_mlx_tester`) is not MLX-only (section 2, decision 1). It is in
  `suites_pftc_align2D3D` unconditionally and, in every build, runs the host stand-in's contract: three full
  double-precision stand-in match passes (since `3a1a91f19`, 2026-12-17) and five forked children. It is the second
  slowest sub-suite on dell (below), so it is in scope; its GPU cases (`gpu_route`) stay out.
- The Mac's 16.52 s of `refine3D in-plane state` is one case, `test_nearest_direction_table`, added by `5a218c85d`
  (2026-12-18): about 38 million closest-direction scans. The maintainer's dell build of 2026-12-17 (`3a1a91f19`)
  predates it (1.24 s there).
- Decision 9's check is `scripts/checks/ctest_budget.py`, run by `scripts/simple_check.py ctest_budget`; Phase 1
  adds its row to the file table (ruling R6).
- The policy's section 1.1 table lists only part of the registered sub-suites (none of `mirrored references`,
  `polar device`, `polar reference`, `fill flow`, `framed pipe`, `qsys resident`, `batch accumulation`, `HHCNN`,
  among others); decision 10's edit corrects the rows of the suites it touches.
- `GFORTRAN_UNBUFFERED_ALL=y` in the fast entries' environment costs nothing measurable: `unit_ui`, `unit_numerics`,
  `unit_project` and `unit_core` alone, twice each way, differ by 0.02 s at most (`keep/reports/p0_unbuf_*`).

**The gate, three runs per build, alternating** (`scripts/run_fast_gate.sh`, `ctest -L fast` on 12 workers,
unpinned; `scratch/keep/reports/p0_gate_<rel|dbg>_<n>/`: the ctest log, its timing table, the fifteen reports;
"real" is ctest's total, "summed" its label proc-seconds; the static gate before it adds 8 to 11 s of wall time).

| run | load at start | Release real s | summed s | longest (`unit_pftc_align2D3D`) s |
| --- | --- | --- | --- | --- |
| 1 | 2.85 | 34.4 | 88.8 | 34.3 |
| 2 | 1.58 | 39.3 | 93.1 | 39.3 |
| 3 | 1.53 | 40.1 | 93.4 | 40.1 |

| run | load at start | Debug real s | summed s | longest (`unit_pftc_align2D3D`) s |
| --- | --- | --- | --- | --- |
| 1 | 2.29 | 131.2 | 268.3 | 131.2 |
| 2 | 1.83 | 131.8 | 268.6 | 131.8 |
| 3 | 1.54 | 106.3 | 230.0 | 106.3 |

All six passed. The spread (Debug run 3 is 10 to 20 % faster in the long suites) is where the unpinned suites
landed, performance or efficiency cores. Every suite's entry (median of three) and alone (`taskset -c 2`, the fast entries'
CTest environment, `keep/reports/p0_alone_<b>/alone/`; all thirty passed), seconds:

| suite | Release gate | Release alone | Debug gate | Debug alone |
| --- | --- | --- | --- | --- |
| `unit_pftc_align2D3D` | 39.31 | 31.51 | 131.24 | 106.24 |
| `unit_reconstruction` | 12.16 | 14.89 | 43.99 | 54.33 |
| `unit_numerics` | 9.12 | 6.76 | 38.46 | 31.68 |
| `unit_cart_align3D` | 9.68 | 9.24 | 17.47 | 14.99 |
| `unit_heterogeneity` | 2.29 | 1.68 | 6.91 | 5.96 |
| `unit_single` | 1.43 | 1.23 | 5.55 | 5.50 |
| `unit_project` | 4.41 | 4.19 | 4.88 | 4.87 |
| `unit_core` | 4.07 | 4.05 | 4.15 | 4.11 |
| `unit_image` | 1.49 | 1.41 | 3.66 | 3.00 |
| `unit_stream` | 3.03 | 2.78 | 3.30 | 3.08 |
| `unit_parallel` | 2.97 | 2.99 | 2.98 | 3.01 |
| `unit_ori` | 1.10 | 1.00 | 2.65 | 2.10 |
| `unit_ipc` | 2.31 | 2.31 | 2.29 | 2.30 |
| `unit_motion` | 0.40 | 0.38 | 0.44 | 0.44 |
| `unit_ui` | 0.12 | 0.09 | 0.14 | 0.11 |

`unit_reconstruction` is slower alone than in the gate: its thread cases open teams of up to four, which one pinned
core serialises. The full per-sub-suite table of both builds (197 sub-suites; the gate's three runs, the median,
alone) is `scratch/keep/reports/p0_subsuites.tsv` (`keep/tools/p0_tables.py`).

**Reference build (decision 3): Debug**, whose gate (median 131.2 s) is 3.3 times Release's (39.3 s). In both the gate's
wall time is `unit_pftc_align2D3D`'s. Against the other machines: Release's 39.3 s (31.5 s alone) is near the Mac's
33.5 s and about half the work box's 84.5 s; Debug's 131.2 s (106.2 s alone) is 1.55 times the work box's. Whether the
work box builds Release on a slower machine or Debug on a faster one cannot be told from here.

**Cross-cutting costs, measured** (Release; `keep/reports/p0_strace_rel/`, `p0_fs_*`).
- Fork polls. `forked_process%await_final_status` (`src/utils/qsys/simple_forked_process.f90`) sleeps a fixed
  `FORK_POLL_TIME` of 100 ms per poll, and only testers call it: every forked child costs at least 0.1 s (`parameters`
  is 3.5 s in both builds). The test dispatcher's `POLL_US` (`simple_test_dispatch.f90`) is 200 ms: `local startup`
  is 22 children at 0.206 s each in both builds.
- Real sleeps and waits: `framed pipe` 2.0 s (one case: the production retry, 200 × 10 ms), `qsys control` two
  cases of 0.81 s (real bash parts that sleep 0.3 s, polled every 0.1 s), `qsys resident` 1.0 s and 0.2 s (poll
  timeouts that always expire), `stream watcher` 1.0 s (`sleep(1)` in the tester), `pose strategy` about 1.1 s (a
  `sleep(1)` watchdog). Policy section 3.2, rule 5, forbids them in the gate. The sleep system calls sum to 18 s over
  the fifteen suites.
- fsync. `binoris%close` (`src/main/project/simple_binoris.f90`) syncs on every close, after reads too: 1,753 calls,
  3.7 s in the calls over the gate on the idle machine. The same suites with their run directory on tmpfs (where a sync
  is free): `unit_project` 4.2 → 3.0 s, `unit_stream` 2.7 → 1.3 s, `unit_cart_align3D` 9.3 → 8.8 s. Under write load
  it is far more: the maintainer's dell gate of 2026-12-17 measured `unit_project` 15.0 s and `unit_stream` 12.9 s
  (`optics assignment` 3.05 s against 0.35 s here).
- Shell pipelines. `params%new` without a `projfile` lists `*.simple` through `simple_list_files`
  (`src/fileio/simple_syslib.f90`: `sh -c 'ls -1dp -- ... | grep -v'`), three processes and about 8 ms each: 274 over
  the gate, 152 of them in `unit_pftc_align2D3D` (about 1.2 s on the gate's longest path). The project testers spawn
  49 more shells for `rm -rf` and `mkdir -p`.
- Test hygiene found on the way (policy section 3.2, rule 3): `test_inpl_marginal` (3D probability table) leaves the
  process at four OpenMP threads; the `fileio`, `STAR project` and `pool 2D` testers leave files in the suite's run
  directory.

**Triage (decision 4).** The 44 sub-suites above 0.5 s in Debug, which include the 27 that make 90 % of its summed
time (241 of 268 s). Seconds are the gate's medians, Debug / Release; "dominant" from the timestamped single-suite
runs (Debug alone). The reasoning per sub-suite, its case list, its commits and the proposed changes in detail are in
`scratch/keep/triage/G1-G7*.md` (read from the source at the base by nine reading agents, checked against the
measurements here); the planted defects are their proposals, to be confirmed in Phase 1.

| # | sub-suite (suite) | s Dbg / Rel | asserts | guards | added; made slower by | dominant (measured) | verdict | change; planted defect |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | refine3D in-plane state (pftc) | 47.64 / 16.44 | 118 | the nearest-direction table of `s3D` against `find_closest_proj`; in-plane state, view recovery | `675fdcd8e` 09-23; `5a218c85d` 12-18 | `test_nearest_direction_table` 36.4 of 37.9 s | split | grids [500,1000,2500] and 4000 poses to a few hundred in the gate, today's sizes to `lib_polar_matching`; loop bound off by one in `simple_strategy3D_alloc.f90` (the table) |
| 2 | polar device (pftc) | 40.94 / 9.07 | 16 | the matching device's contract on the host stand-in (adopt, load, match, refuse, stops) | `794c03e63` 12-09; `3a1a91f19` 12-17 (full stand-in passes) | `test_host_lifecycle` 20.9 s, `test_stops` 10.7 s | shrink | the stand-in on its own small spec (4 references, 2 particles, few shells); no assertion reads the pass's numbers; drop the stale-memo check in `simple_polarft_match.f90` |
| 3 | HHCNN (numerics) | 29.58 / 5.37 | 74 | the pose network: Hermitian and mirror contracts, gradients, LSE readout, team identity, training | `71c4a41aa` 11-09 (the toy from the start) | `test_toy_problem` about 24 s | split | the toy problem unchanged to `lib_polar_matching`; the gate asserts that the five training steps already run lower the loss; gradient ascent in `adam_elem` (`simple_hhcnn.f90`) |
| 4 | batch accumulation (reconstruction) | 17.60 / 3.38 | 1297 | `accumulate_batch`'s walk against the complete accumulation, bit for bit, over teams, layouts, boxes, groups, CTF | `19f458193` 10-08; `bf3de7ae8` (teams [1,4] → [1,2,3,4]) | `test_walk_identity` 8.1 s, `test_complete_accumulation` 8.2 s | shrink | teams [1,3], the box-32 CTF-off walks dropped; `wdim - 1` → `wdim - 2` in `simple_reconstructor.f90` |
| 5 | continuous in-plane (pftc) | 14.72 / 5.11 | 2033 | `pftc` in-plane and continuous view cost: gradients, Gauss-Newton terms, team identity | `19606d580` 09-23; `8a690cc19`, `e69777bfa`, `7446cea62` | `test_view_device` 5.3 s (no assertion without MLX), `test_search_threads` 1.5 s | shrink | return before `test_view_device`'s fixture without a GPU; thread cases at a team of 4; drop the assertion-free timing loops; sign of `jl` in `simple_polarft_cont_calc.f90` |
| 6 | nonuniform filtering (reconstruction) | 13.90 / 4.02 | 76 | NU label field, filter bank, tent smoothing, thread identity of the label optimisation | `7e81790da` 10-06; `f078cf683` 10-19 (20 repeats) | `test_label_field_threads` 12.2 s | shrink | 20 repeats → 4, the split phantom and one setup built once; `<` → `>` in `simple_nu_filter_bank.f90` |
| 7 | cart calculator (cart_align3D) | 10.02 / 2.90 | 313 | `cartft_calc` kernels: single against double precision, the LM decision, the oracle step, scale invariance | `214fad5d6` 10-02; `fd5b5bc8e`, `f68dab7b0` | `test_sp_kernels_lm_decision` 2.2 s, the oracle 1.8 s, `cc_kernel_scale_invariance` 1.1 s | shrink + split | one shared even-half fixture; one seed in the gate, the seed sweep to `lib_cart_align3D`; `CART_POSE_BLOCK` → `huge(1)` |
| 8 | polar shift map kernel (pftc) | 7.37 / 1.21 | 1250 | `gen_shiftmap_kernel` against the brute force, its draw, blocking and team identity | `519c67d2a` 10-30; `4114f9f4a` (1500 draws), `a2c1b1f86` | `test_kernel_draw` 5.5 s | shrink | fewer draws where the assertion's bound allows, teams of 4, drop `test_kernel_timing` (no assertion); the cell area dropped in `simple_polarft_shiftmap.f90` |
| 9 | wave projector (reconstruction) | 7.01 / 2.53 | 43 | the wave operators: adjoints, finite differences, multislice orientation, thread identity | `5a6b8a573` 10-24 | the thread sweep [1,11,16,24] about 8.3 s (alone); the gate caps teams at 4 | split | threads [1,4] in the gate, the full sweep to `lib_reconstruction`; the thread index deleted in `simple_wave_projector.f90` |
| 10 | 3D probability table (pftc) | 5.39 / 1.43 | 607 | `eul_prob_tab` fill and draws: cone prefilter, ties, keyed draws, single precision | `68def6d93` 10-14; `cac010e40`, `cddae99be` | `test_geom_cone_prefilter` 2.9 s | shrink | NSP 1500 → 500, NSEEDS 25 → 10, the tie loop on two rows, NROWS 2000 → 500; `radius(isub)` dropped in `simple_eul_prob_tab_utils.f90` |
| 11 | local startup (cart_align3D) | 4.85 / 4.87 | 370 | `refine3D` local startup's preflight: 22 refusals and routes in children | `0c4801f61` 10-27; `afc973767` 12-12 | 22 children × 0.206 s: the dispatcher's 200 ms poll | fix the code | the test dispatcher's first polls short (back-off to 200 ms); `check_cont_seeds` call deleted |
| 12 | species (single) | 4.64 / 0.72 | 70 | `detect_atomic_species` EM: classes, separation, size floor | `d3480ae79` 10-08 | six cases of 0.4-1.1 s (production EM fits) | shrink | fewer atoms per fit in five cases, `separation` kept; per G5b |
| 13 | cavgs state match (pftc) | 4.50 / 1.23 | 32 | class averages matched to state volumes, mirrored view | `c878daae4` 10-14 | matching 2.3 s, projections 1.1 s | shrink | NSPACE 500 → 200 with the truths on the grid (a run must show the 12° bound holds; else that case to `lib_stream`); direction off by one in `simple_cavgs_state_match.f90` |
| 14 | parameters (core) | 3.52 / 3.52 | 87 | parsing, derivation, refusals in 34 children | `9c9ec1105` 10-29; `5c28937b0` 12-10 | the children: 34 × ≥0.1 s fork poll | fix the code | `await_final_status` without the fixed 100 ms step; the odd-box check deleted in `simple_parameters_phases.f90` |
| 15 | dose series (numerics) | 3.36 / 1.58 | 305 | dose-series fits and their error calibration | `2407edcba` 11-06 | the Monte Carlo calibrations (64, 48, 2 × 24 repeats), 1.6 s the largest | shrink, else move | fewer repeats only where the bands are derived for the count used; otherwise the exposure test to `lib_reconstruction`; the shared-reference term dropped |
| 16 | flex cls_expansion kernel (heterogeneity) | 3.24 / 0.96 | 65 | the kernel's cross-validation, null and two states, budget, Stein correction | `6d56e6da1` 10-14 | three kernel builds of 0.84 s | shrink | one kernel for the two cases that build the same one; `-0.5d0` → `+0.5d0` in `simple_flex_cls_kernel.f90` |
| 17 | fill flow (pftc) | 2.74 / 0.56 | 15 | the dense table's flow fill on the stand-in | `794c03e63` 12-09; `3a1a91f19` | the reference oracle's `shell_sums` | shrink | a cheaper oracle in the shared fixture `simple_test_pftc_ref_fixture` (shared with rows 2, 24); `batch%order(j)` → `j` |
| 18 | flex PCA (heterogeneity) | 2.57 / 0.73 | 63 | XD deconvolution with K selection; the PCA model | `db50811a6` 09-23 | `test_deconvolution(4000)` 1.8 s | split | n = 4000 to `lib_heterogeneity` (which runs 20 000); `extreme deconvolution` keeps K selection in the gate; `z = xhat` deleted |
| 19 | mirrored references (pftc) | 2.49 / 1.49 | 4297 | the mirrored reference bank against double-precision oracles | `b2154da6f` 11-09 | the oracle `brute_scores` | shrink | each oracle value computed once, the phase terms tabulated; the bank offset dropped in `simple_polarft_memo.f90` |
| 20 | polar correlation (pftc) | 2.48 / 1.44 | 119 | `pftc` scores, block kernel, call-order refusals | `2543b8381` 09-24; `5481d42c5` 11-21 (block kernel), `a027fe3bd` | the block kernel; six children | shrink | NSPACE 200 → 70, NPTCLS 32 → 16, repeats 3 → 2 (with row 14's fix for the children); the norm factor in `simple_polarft_block.f90` |
| 21 | cavg quality nano (numerics) | 2.21 / 1.17 | 84 | the lattice features of nano class averages | `04f6f0cb7` 10-28 | the sphere-model bank (1.9 million terms) rebuilt by `new` 13 times | shrink | one lattice object shared by the cases with the same box and pixel size; the pixel size dropped from `dq` |
| 22 | framed pipe (ipc) | 2.03 / 2.05 | 40 | framed-pipe IPC, a full pipe drops the unbegun frame | `34fd725fc` 12-15 | the production retry, 200 × 10 ms | shrink | the retry pause a private component the tester (a submodule) sets to 0; `SEND_DROPPED` → `SEND_BROKEN` |
| 23 | symmetry (ori) | 1.94 / 0.64 | 453 | `sym` distances, the asymmetric unit, its table | `41f2a57c0` 09-22; `68def6d93` | `test_sym_dist_table` 1.2 s | shrink | NASYM 90 → 30; per G5b |
| 24 | polar reference (pftc) | 1.76 / 0.50 | 19 | the host kernels against the double-precision reference; its plants | `3a1a91f19` 12-17 | `test_plants` 0.9 s (a second fixture) | shrink | `test_plants` on 2 references, 2 particles; row 17's oracle; `merge(1,2,…)` swapped in `simple_polarft_corr.f90` |
| 25 | qsys control (parallel) | 1.60 / 1.57 | 81 | the local queue: parts run, a failing part | `e46602e82` 09-23; `34fd725fc` 12-15 | two cases with real bash parts, 0.81 s each | split | the two cases to the platform suite `forked_process` ('local submission', which runs such parts); `exit_code /= 0` → `> 1` |
| 26 | project records (project) | 1.53 / 1.52 | 345 | `sp_project` segments, validation in 13 children | `d3558fece` 09-23; `a027fe3bd`, `4965b3fe8` | the children's poll; fsync | fix the code | row 14's fix; delete the even-box child (repeats `test_phase_records`); the paired-row check in `simple_sp_project_mic.f90` |
| 27 | pose strategy (cart_align3D) | 1.50 / 1.45 | 96 | `strategy3D_cont` seeds and priors; worker failures | `214fad5d6`; `f68dab7b0` 11-10 (`sleep(1)`) | the `sleep(1)` watchdog, three children | shrink | the watchdog polls every 0.1 s (same deadline); `increment < 0.` → `< -1.` |
| 28 | extreme deconvolution (numerics) | 1.40 / 0.35 | 10 | `xd_gmm` fits and K selection | `19f458193` 10-08 | `test_xd_gmm_select_k` | shrink | kmax 4 → 3 (stays: the gate's K-selection check once row 18 moves); `maxloc` → `minloc` |
| 29 | qsys resident (parallel) | 1.20 / 1.20 | 71 | resident lanes: EOF, DONE validation | `34fd725fc` 12-15 | a 1000 ms and a 200 ms timeout that always expire | shrink | `wait_event(0)` where the frame is already in; the EOF case's wait short or to `forked_process`; the duplicate-DONE check |
| 30 | image (image) | 1.12 / 0.73 | 412 | the image type | `19ff6b0d1` 09-24; `4eb325dff` 12-18 | conical FSC 0.34 s, team transform 0.33 s, two children | shrink | conical FSC at box 32; per G5b |
| 31 | FSC phase repeatability (reconstruction) | 1.09 / 0.47 | 87 | phase-randomised FSC correction | `43876fe97` 11-25; `cbc8ea711` 12-08 | `report_seed_spread`: 21 of 30 calls, no assertion | shrink | drop the report from the gate (it asserts nothing); `onset+2` → `onset+1` |
| 32 | wave simulation (reconstruction) | 1.08 / 0.35 | 12 | `simulate_particles`' wave mode, weak limit | `e190ab776` 10-25 | 16 transforms of 128³ | keep | the physics needs the box; above 1 s in Debug only |
| 33 | atomic prior (reconstruction) | 1.07 / 0.25 | 36 | the PCG atomic prior | `64a535e31` 10-16 | spread, 0.08-0.22 s a case | keep | |
| 34 | stream watcher (stream) | 1.03 / 1.03 | 19 | the movie watcher's rate and history | `61fd9b9ee` 10-03; `42dfc3eb5` | `sleep(1)` in the tester | shrink | the watcher's rate time set back by the tester (a submodule) instead; `raten = n_history` dropped |
| 35 | CTF (image) | 1.02 / 0.36 | 81 | the CTF model and fits | `d3558fece` 09-23; `7e88a551e` | `test_cont_solver_comparison` 0.8 s, a timing loop with no assertion | shrink | drop the loop |
| 36 | flex coupled operator (heterogeneity) | 0.98 / 0.53 | 10 | the coupled operator and gather adjoints | `f2d47c6ac` 12-03 | the exact NUDFT oracle | keep | |
| 37 | local staging (cart_align3D) | 0.87 / 0.34 | 117 | `refine3D` local staging | `9c9ec1105`; `5c28937b0` | `test_startup_child_envfsc` | keep | |
| 38 | nano mask (image) | 0.71 / 0.09 | 29 | the nano mask | `f701aa6ba` 09-22 | one case | keep | |
| 39 | wave multislice (reconstruction) | 0.67 / 0.31 | 10 | the multislice chain's weak-sheet limit | `5a6b8a573` 10-24 | the test's naive DFT | keep | |
| 40 | masks (image) | 0.66 / 0.21 | 78 | masks | `f701aa6ba` | spread | keep | |
| 41 | initial analysis (stream) | 0.59 / 0.31 | 199 | the stream's initial analysis stage | `61fd9b9ee` 10-03 | project I/O | keep | |
| 42 | STAR project (project) | 0.58 / 0.39 | 174 | STAR import and export | `ac252e30b` 2025-12-01 | 3 children, 13 shells, a 20 000-row table | keep | row 14's fix; the files it leaves are removed |
| 43 | stack I/O (core) | 0.56 / 0.50 | 251 | stack reading and writing | `ba65a4313` 09-23; `77a8df9a8` | 4 children | keep | row 14's fix |
| 44 | truth metrics (numerics) | 0.51 / 0.21 | 55 | the truth metrics | `9531dee62` 10-18 | `test_frame_rule` 0.27 s | keep | |

Cross-cutting rows, outside any one sub-suite: the fork poll (rows 14, 20, 26, 42, 43 and the children of rows 1, 2,
21, 30 and of `eo partition`, `particle sieve2`); fsync after reads (all project and stream sub-suites): fix the code
in `binoris%close`, sync only an open that wrote, with ruling R4's evidence; the `params%new` listing through a shell:
fix the code in `simple_list_files` if a direct listing keeps the order and the result, otherwise a proposal in the
report.

**Phase 1's list, in order of seconds saved** (estimates from the measured cases, Debug / Release, process-seconds;
the gate's wall time follows its longest suite):

| order | change | est. s saved |
| --- | --- | --- |
| 1 | row 1, in-plane state split | 44 / 15 |
| 2 | row 2, polar device shrink | 38 / 8 |
| 3 | row 3, HHCNN split | 28 / 5 |
| 4 | row 6, nonuniform filtering shrink | 10 / 3 |
| 5 | row 4, batch accumulation shrink | 8 / 1.5 |
| 6 | row 5, continuous in-plane shrink | 7 / 2.5 |
| 7 | fork poll in `await_final_status` (rows 14, 20, 26, ...) | 6 / 6 |
| 8 | row 7, cart calculator shrink + split | 5 / 1.5 |
| 9 | row 8, polar shift map kernel shrink | 5 / 0.8 |
| 10 | row 9, wave projector split | 4.5 / 1.5 |
| 11 | row 11, the test dispatcher's poll | 4.3 / 4.3 |
| 12 | row 10, 3D probability table shrink | 3.5 / 0.9 |
| 13 | rows 13, 12: cavgs state match, species | 5 / 1.1 |
| 14 | rows 17, 24: the reference fixture's oracle, polar reference's plants | 2.5 / 0.5 |
| 15 | the `params%new` listing | 2.2 / 2.2 |
| 16 | row 22, framed pipe | 2 / 2 |
| 17 | fsync only after writes (`binoris%close`) | 1.5-2.5 / 1.5-2.5 idle, more under load |
| 18 | rows 18, 16, 15: flex PCA, flex kernel, dose series | 5 / 1.8 |
| 19 | rows 25, 29, 34, 27: qsys control, qsys resident, stream watcher, pose strategy | 4.7 / 4.7 |
| 20 | rows 19, 20, 21, 23: mirrored references, polar correlation, cavg quality nano, symmetry | 5.4 / 2.7 |
| 21 | rows 35, 31, 28, 30 and the hygiene findings | 2.3 / 0.9 |

Together about 200 of the 268 summed seconds in Debug. If the estimates hold, `unit_pftc_align2D3D` falls from
131 s to about 20-25 s and `unit_reconstruction` (44 s) to about 20 s in Debug, so decision 8's 20 s is near but not
certain; Release's longest suite would be about 8-10 s.

**Exit.**
- The base builds and passes the gate in both builds: yes (`scratch/logs/build_base_build_<rel|dbg>.log`; six gates
  and thirty single suites, all passed).
- The per-suite and per-sub-suite table for both builds, with `uptime` beside each block: the tables above and
  `scratch/keep/reports/p0_suites.tsv`, `p0_subsuites.tsv`; loads in each run's `uptime.txt`.
- Every triage row has a verdict: 44 rows, 33 changes (shrink, split, fix the code) and 11 keeps; no delete
  verdict.
- The list of changes Phase 1 makes, in order of seconds saved: the table above.

### Phase 1: change, show, report (2026-12-19 05:28 to 06:29, dell)

**Rulings applied here for the first time.** R2: the before-and-after numbers are one block (below), base and
working gates alternating, three each, in Debug and in Release, `uptime` in each run's directory. R4: the evidence
for the two fixes in production code (below). R5: the skill `simple-architecture` names none of the moved sub-suites,
so it is not edited; the skills that name changed things are proposals in the report. R6: four rows added to the file
table before their files were edited: `scripts/checks/ctest_budget.py` (decision 9's check lives there, not in
`scripts/simple_check.py`), `src/main/ui/simple_test/simple_test_ui_class.f90` (the `suite=` lists of the library
suites that gained sub-suites; `scripts/simple_check.py test_registry` holds them to the tables),
`src/main/commanders/test/simple_test_*_fixture*.f90` (the polar reference fixture's oracle, shared by `fill flow`,
`polar reference` and `polar device`), `scripts/house_ledger.txt` (the watcher tester's import gained an only-list, so
`use_only` fell by one and `scripts/house/check.py --lower` lowered the ledger, as the Fortran policy asks).

**Tools and trees.** The four trees of the phase notes: `scratch/base/build_rel`, `build_dbg` (from Phase 0) and the
repository's `build`, `build_dbg` (R3's line, `.deps` copied). Planted defects ran in two scratch trees, never in the
repository: `scratch/plant_base` (the base source) and `scratch/plant_work` (synced from the working tree before each
batch), Release, one plant per build (`scratch/keep/tools/plant.py`, `plants.py`; reports
`scratch/keep/reports/plants/`, summary `plants_summary.tsv`). A trap met on the way: a make running while a file is
edited can compile the old text and leave an object newer than the source; the edited files were touched and rebuilt.

**Block 1 (05:28-05:40): the four largest and the polls.** Rows 1-7, 9-13 of Phase 0's list.
- Row 1, `refine3D in-plane state`, split: `test_nearest_direction_table(ndirs, nposes)`; the gate runs grids of 60,
  120 and 180 directions (c1, d2, c2) and 200 random poses, `lib_polar_matching` gains the sub-suite
  `nearest direction table` at today's 500, 1 000, 2 500 and 4 000 (`run_all_strategy3D_inplane_lib_tests`).
- Row 2, `polar device`, shrink: the contract's stand-in calculator on its own spec (`contract_spec`: box 48 cropped
  to 40, one state, shells 2-8, 4 references, 2 particles); `match_spec` and every GPU case unchanged.
- Row 3, `HHCNN`, split: the toy problem to `lib_polar_matching` (`HHCNN toy problem`,
  `run_all_hhcnn_lib_tests`, declared in `simple_hhcnn.f90`'s interface); the gate's `test_mirror_invariance` asserts
  that its five training steps on one batch lower the batch's loss (a property of descent, no number from a run).
- Row 4, `batch accumulation`, shrink: teams [1, 2, 3, 4] to [1, 3] (the policy's team of three; the serial-against-
  team identity and an uneven partition kept) in the three cases that loop over them.
- Row 5, `continuous in-plane`, shrink: `test_view_device` returns before its fixture in a build without MLX
  (`view_device_built`, shared with `adopt_gpu_view_device`): 4 096 host evaluations and 192 host solves that only a
  device's results were compared with. No assertion runs without MLX either way.
- Row 6, `nonuniform filtering`, split: the label optimisation repeated 4 times in the gate, 20 in
  `lib_reconstruction` (`NU label field repeats`, `run_all_nu_filter_lib_tests`).
- Row 9, `wave projector`, split: the operator's thread identity at 1 and 3 threads in the gate (whose teams stop at
  four, so 11, 16 and 24 ran as four there), at 1, 11, 16 and 24 in `lib_reconstruction` (`wave projector teams`).
- Rows 14, 20, 26 and the other forked children, fix the code: `forked_process%await_final_status` pauses from 1 ms,
  doubling to the old 100 ms (`FORK_POLL_FIRST`); only testers call it.
- Row 11, `local startup`, fix the code: the test dispatcher's pause after a child starts or ends begins at 1 ms and
  doubles to the old 200 ms (`POLL_FIRST_US`); the CPU and memory samples keep their one-second clock.
- Row 8, `polar shift map kernel`, shrink: 900 draws instead of 1 500; the 6 % bound on the mean radius is about
  three and a half standard errors at 900 (4.4 at 1 500).
- Row 10, `3D probability table`, shrink: the cone prefilter on 500 directions (50 subspaces) and 10 seeds.
- Row 13, `cavgs state match`, shrink: 200 directions, the planted poses on the new grid ([7, 40, 65, 102, 156]).
- Row 12, `species`, shrink: N halved in five cases (`separation` kept); the bounds scale with N or sit on the size
  floor, still 8 atoms at N = 200.
- Row 7, `cart calculator`, shrink + split: the single-precision kernels' calculators set the even half only (no SPK
  case reads the odd one); one judged seed per SPK test in the gate, every calibration and judged seed in
  `lib_cart_align3D` (`single-precision kernel seeds`, `run_all_cartft_calc_lib_tests`).

**Block 2 (05:40-05:47): the cheaper half.**
- Rows 17, 24 and 2, shrink: the reference fixture's oracle (`pftc_reference%shell_sums`) computes the turned ring's
  index once per call instead of per shell (same values, same order); `polar reference`'s `test_plants` on 2
  references and 2 particles.
- Row 18, `flex PCA`, move of one case: `test_deconvolution(4000)` joins the n = 20 000 case in `lib_heterogeneity`.
  n = 4 000 is the smallest n whose K ladder reaches 2, so the case cannot shrink. The sub-suite keeps its name
  `flex PCA deconvolution 20k`, which the skill `simple-main-flex` names (ruling R5); `extreme deconvolution` keeps
  K selection in the gate.
- Row 35, `CTF`: the solver comparison (no assertion, a printed timing) runs each start once instead of five times.
- Row 31, `FSC phase repeatability`: `report_seed_spread` removed (no assertion; a seed spread is a robustness profile).
- Row 28, `extreme deconvolution`, shrink: the K ladder to 3 (both assertions read K <= 2).
- Row 23, `symmetry`, shrink: 30 asymmetric-unit orientations (15 on the spiral, for the dihedral ties).
- fsync, fix the code: `binoris%close` flushes and syncs only an open that wrote (`l_written`); an open that only
  read closes without a sync. Durability of every write is kept, and the flush now precedes the sync.

**Block 3 (05:47-05:50): sleeps, polls and the Monte Carlo calibration.**
- Row 15, `dose series`, split instead of Phase 0's "shrink, else move": halving the repeats would put the
  calibration bands about two Monte Carlo spreads from 1, held only by the fixed seed. The exposure-error calibration
  (64 repeats, about half the sub-suite) moves unchanged to `lib_reconstruction` (`dose series exposure errors`,
  `run_all_dose_series_lib_tests`); the other cases stay as they are.
- Row 34, `stream watcher`, shrink: the tester becomes a submodule of `simple_stream_watcher` and sets the rate
  checkpoint back one second instead of `sleep(1)`; the interval the rate divides by is the one the sleep gave.
- Row 27, `pose strategy`, shrink: the watchdog polls every 10 ms up to the same ten seconds instead of every second.
- Row 29, `qsys resident`, shrink: a zero-timeout wait where the duplicate DONE was already read; the lane's end
  seen by 10 ms waits, at most a second in all, instead of one 1 000 ms wait.
- Row 25, `qsys control`, shrink instead of Phase 0's split: the stand-in parts sleep 0.1 s instead of 0.3 s and the
  scheduler and checks poll every 20 ms instead of 100 ms, every deadline kept (30, 5 and 10 s). The two parts started
  in one round still overlap, so 'the units were used together' holds; kept in the gate because every local
  distributed run goes through this queue.

**Block 4 (05:50-05:53): the oracles and a leak.**
- Row 19, `mirrored references`, shrink: the oracle `brute_scores` shifts the full ring once per call (the same
  operations in the same order), and the expected scores are recomputed only when the bank's factor changes (passes
  2-4 share one).
- Row 20, `polar correlation`, shrink: the block kernel on 70 directions per state, 16 particles, 2 repeats; partial
  reference chunks (140 = 2 x 64 + 12) kept, the flip allowance max(1, 2e-5 of the pairs) unchanged.
- Row 21, `cavg quality nano`, shrink: the tester's five cases at one box and pixel size copy one lattice
  (`get_lattice`), killed at the end of the run; the other eight banks are built inside production calls.
- Hygiene (policy section 3.2, rule 3): `test_inpl_marginal` restores the caller's OpenMP team; it left four threads
  for the sub-suites after it.
- Decision 9 (`scripts/checks/ctest_budget.py`) and the static gate's layout fixes (the formatter on the 38 touched
  Fortran files; the ledger lowered).

**Block 5 (05:53-05:55): two more after a Debug measurement.** `batch accumulation`'s walk identity runs box 32 with
CTF only (both transfer-function branches stay at box 16; box 32 adds lattice size); `continuous in-plane`'s LM
comparison (no assertion) times each solve once.

**Not done, with the reason (each in the report's proposals).** Row 22 `framed pipe` (2.0 s in both builds): the
retry pause would need a private component in `simple_framed_pipe` and the tester turned into a submodule, for a suite
off the gate's critical path. Row 16 `flex cls_expansion kernel`: sharing one kernel between two cases needs `select`
shown re-entrant. Row 30 `image`: box 64 is there for the conical FSC's root ranges at the largest radii. The 274
shell listings of `params%new` (`simple_list_files`): a `glob(3)` replacement changes the order and expansion rules of
a routine with 34 production callers, a redesign under decision 7. Leftover files of the `fileio`, `STAR project`
and `pool 2D` testers (hygiene, no time).

**Block 6 (06:25-06:30): the independent review's findings.** A reviewer of the code diff found no relaxed assertion
or tolerance and every rewritten loop equivalent; it found that the teams 2 and 4 and the box-32 walks without CTF,
dropped from `batch accumulation`, ran nowhere. They now run in `lib_reconstruction` (`batch accumulation teams`,
`run_all_reconstructor_lib_tests`: the six team cases at teams 1 to 4 and box 32 without CTF; the team list `tw_teams`
is set by each entry and released at its end). The review's stale texts were corrected (the test UI's and the suite
table's deconvolution sizes, two displaced procedure comments, `three repeats`, the wave tester's header, the CMake
comment's host name) and the wave tester's dummy `nthr`, which hid the constant `NTHR`, renamed `thread_counts`.

**Coverage (decision 6).** Assertions that left the gate (the block's reports, base against working counts):
`cart calculator` 313 -> 277, the per-seed assertions of the seeds the gate no longer runs, all in
`lib_cart_align3D` `single-precision kernel seeds` (77, every seed); `flex PCA` 63 -> 60, the n = 4 000 case's 3, in
`lib_heterogeneity` (`flex PCA deconvolution 20k`, 3 -> 6); `dose series` 305 -> 301, the exposure calibration's 4, in
`lib_reconstruction` (`dose series exposure errors`); `batch accumulation` 1 297 -> 717, 580 instances of the
word-for-word identities at teams 2 and 4 and at box 32 without CTF, all in `lib_reconstruction` (`batch accumulation
teams`, 1 156); `HHCNN` 74 -> 74, the toy problem's accuracy in `lib_polar_matching` (`HHCNN toy problem`) and the
loss check added. Every other sub-suite keeps its count: the in-plane table's 12, the NU repeats' and the wave
identity's assertions run at both sizes. Nothing was deleted; no assertion, tolerance or floor changed.

The planted defects (27; base gate, working gate, library sub-suite where the check also or only runs there;
`FAIL failed/assertions`; one report each in `scratch/keep/reports/plants/`, summary `plants_summary.tsv`). Each was
planted in a scratch copy, built, run and removed. A moved check shows as a gate that now passes on its defect and a
library sub-suite that fails (P15, P18); the race P6R is caught by the gate's four repeats as by the library's twenty;
P9 crashes the sub-suite (non-zero exit) in both trees and fails both identity assertions in the library;
P4 was rerun on the final walk test (`plants/work_P4_after_box32.txt`) and in the new library sub-suite (`P4L`: FAIL
829/1156).

| plant | sub-suite | defect | base gate | working gate | library sub-suite |
| --- | --- | --- | --- | --- | --- |
| P1 | refine3D in-plane state | `closest_direction` skips the last direction (`simple_strategy3D_alloc.f90`) | FAIL 9/118 | FAIL 8/118 | nearest direction table: FAIL 6/12 |
| P2 | polar device | the stale-references check dropped from `polarft_calc%match` | FAIL 1/16 | FAIL 1/16 |  |
| P3 | HHCNN | Adam steps uphill (`adam_elem`, `simple_hhcnn.f90`) | FAIL 1/74 | FAIL 1/74 | HHCNN toy problem: FAIL 1/1 |
| P4 | batch accumulation | a window range one row short (`wdim - 2`, `simple_reconstructor.f90`) | FAIL 830/1297 | FAIL 416/717 |  |
| P5 | continuous in-plane | the view frame Jacobian's sign (`simple_polarft_cont_calc.f90`) | FAIL 4/2033 | FAIL 4/2033 |  |
| P6 | nonuniform filtering | the level selection reversed (`simple_nu_filter_bank.f90`) | FAIL 3/76 | FAIL 3/76 |  |
| P6R | nonuniform filtering | a race: `best_icand` shared in the Potts sweep (`simple_nu_filter_potts.f90`) | FAIL 1/76 | FAIL 1/76 | NU label field repeats: FAIL 1/1 |
| P7 | cart calculator | `CART_POSE_BLOCK` the whole band (`simple_cartft_calc.f90`) | FAIL 8/313 | FAIL 8/277 | single-precision kernel seeds: FAIL 5/77 |
| P8 | polar shift map kernel | the cell area dropped from the draw's ring prior (`simple_polarft_shiftmap.f90`) | FAIL 28/1250 | FAIL 28/1250 |  |
| P9 | wave projector | every thread on work slot 1 (`simple_wave_projector.f90`) | crash | crash | wave projector teams: FAIL 2/2 |
| P10 | 3D probability table | the cell radius dropped from the cone prefilter (`simple_eul_prob_tab_utils.f90`) | FAIL 2/607 | FAIL 2/607 |  |
| P12 | species | the size floor `<` as `<=` (`simple_nano_species.f90`) | FAIL 3/70 | FAIL 3/70 |  |
| P13 | cavgs state match | the matched direction one off (`simple_cavgs_state_match.f90`) | FAIL 5/32 | FAIL 6/32 |  |
| P15 | dose series | the shared-reference covariance dropped from the step error (`simple_dose_series.f90`) | FAIL 1/305 | PASS 0/301 | dose series exposure errors: FAIL 1/4 |
| P17 | fill flow | rows taken in batch order, not particle order (`simple_eul_prob_fill_flow.f90`) | FAIL 2/15 | FAIL 2/15 |  |
| P18 | flex PCA | the posterior means not returned (`simple_flex_pca_deconv.f90`) | FAIL 1/63 | PASS 0/60 | flex PCA deconvolution 20k: FAIL 2/6 |
| P19 | mirrored references | the mirror partner without its bank offset (`simple_polarft_memo.f90`) | FAIL 129/4297 | FAIL 130/4297 |  |
| P20 | polar correlation | the block kernel's norm with half the rotations (`simple_polarft_block.f90`) | FAIL 18/119 | FAIL 18/119 |  |
| P21 | cavg quality nano | the pixel size dropped from the sphere models (`simple_cavg_quality_lattice.f90`) | FAIL 2/84 | FAIL 2/84 |  |
| P23 | symmetry | the table's tie rule shifted (`simple_sym.f90`) | FAIL 4/453 | FAIL 1/453 |  |
| P24 | polar reference | the reference's rotation-off plant a no-op (the test fixture) | FAIL 1/19 | FAIL 1/19 |  |
| P25 | qsys control | parts submitted beyond the computing units (`simple_qsys_ctrl.f90`) | FAIL 2/81 | FAIL 2/81 |  |
| P27 | pose strategy | a negative width increment accepted (`simple_eul_prob_tab_utils.f90`) | FAIL 4/96 | FAIL 4/96 |  |
| P28 | extreme deconvolution | `maxloc` as `minloc` in K selection (`simple_xd_gmm.f90`) | FAIL 1/10 | FAIL 1/10 |  |
| P29 | qsys resident | a duplicate DONE accepted (`simple_qsys_resident.f90`) | FAIL 2/71 | FAIL 2/71 |  |
| P31 | FSC phase repeatability | the correction from the onset shell (`simple_fsc.f90`) | FAIL 2/87 | FAIL 2/87 |  |
| P34 | stream watcher | the restored history counted in the rate (`simple_stream_watcher.f90`) | FAIL 1/19 | FAIL 1/19 |  |

**Library suites, before and after** (Release, `ctest -R '^lib_<area>$'` in `scratch/base/build_rel` and the
repository's `build`, eight threads; `scratch/keep/reports/long/`; all passed). The nightly time the moved checks add,
and what the fixture oracle saved in the same suite:

| suite | base s | working s | added sub-suites (s) |
| --- | --- | --- | --- |
| `lib_polar_matching` | 44 | 42 | nearest direction table 12.7, HHCNN toy problem 3.6; the oracle fix saves 16.6 (fill flow matrix 26.8 -> 16.1, polar reference matrix 16.2 -> 10.3) |
| `lib_reconstruction` | 364 | 339 | NU label field repeats 0.4, wave projector teams 1.2, dose series exposure errors 0.6, batch accumulation teams 3.0 (run separately after the review); fractional reconstruction 51.3 -> 38.7 (fewer syncs) |
| `lib_cart_align3D` | 15 | 14 | single-precision kernel seeds 1.4 |
| `lib_heterogeneity` | 13 | 14 | the n = 4 000 deconvolution in `flex PCA deconvolution 20k` (1.7 -> 2.3) |

The base `lib_cart_align3D` first failed: the driver's cleanup after Phase 0 deleted `scratch/base/testdata/pdb/*.pdb`
(over 1 MB, not taken as text); both were restored from HEAD and the entry rerun.

**Ruling R4's evidence for the fixes in code.** `binoris%close` (production I/O), `await_final_status` and the test
dispatcher's poll: the fast gate passes in both builds of both trees (the block below); `lib_stream` (the nearest
library suite for project I/O: the project area has none) 19 s and the same 46 assertions passing in both;
`forked_process` (the platform entry with the fork, dispatcher and resident-lane tests) 27 s and the same 198 passing in
both; `stream_preproc` (the high-level entry of a workflow writing and reading projects) passes in both, 81 s each, its
`metrics.tsv` identical in every value (`long/stream_preproc_{base,work}_metrics.tsv`).

**Ruling R2's block** (2026-12-19 05:56-06:08, idle machine, load 1.2 to 2.0 at each start; base and working gate
alternating, three each; `scratch/keep/reports/r2_*`, `r2_subsuites.tsv`, `tools/r2_tables.py`):

| build | base real s | working real s | median | summed s |
| --- | --- | --- | --- | --- |
| Debug | 105.9, 131.4, 131.4 | 32.2, 27.0, 27.4 | 131.4 -> 27.4 | 266.1 -> 95.6 |
| Release | 39.2, 39.3, 39.4 | 9.36, 9.38, 9.37 | 39.3 -> 9.4 | 91.9 -> 41.8 |

| suite | Debug base -> working | Release base -> working |
| --- | --- | --- |
| `unit_pftc_align2D3D` | 131.37 -> 25.59 | 39.30 -> 9.37 |
| `unit_reconstruction` | 43.43 -> 27.42 | 12.14 -> 8.93 |
| `unit_numerics` | 38.53 -> 6.17 | 7.01 -> 2.54 |
| `unit_cart_align3D` | 15.16 -> 10.09 | 9.71 -> 5.73 |
| `unit_heterogeneity` | 6.92 -> 4.46 | 2.28 -> 1.23 |
| `unit_single` | 6.29 -> 4.50 | 1.22 -> 1.07 |
| `unit_project` | 4.87 -> 4.37 | 4.30 -> 3.21 |
| `unit_core` | 4.13 -> 3.54 | 4.08 -> 2.99 |
| `unit_image` | 3.66 -> 2.94 | 1.64 -> 1.18 |
| `unit_stream` | 3.32 -> 1.51 | 3.19 -> 1.23 |
| `unit_parallel` | 2.94 -> 0.64 | 3.03 -> 0.67 |
| `unit_ori` | 2.64 -> 1.42 | 1.11 -> 0.80 |
| `unit_ipc` | 2.29 -> 2.33 | 2.33 -> 2.33 |
| `unit_motion` | 0.44 -> 0.45 | 0.43 -> 0.41 |
| `unit_ui` | 0.13 -> 0.15 | 0.12 -> 0.13 |

Decision 8: Release under 10 s, met (9.4 s); Debug under 20 s, missed (27.4 s, `unit_reconstruction` and
`unit_pftc_align2D3D`); no sub-suite above 1 s, missed (21 in Debug, 9 in Release: `local startup` 3.1, `continuous
in-plane` 3.0, `nonuniform filtering` 3.0, `parameters` 2.5, `batch accumulation` 2.1, `framed pipe` 2.1, `wave
projector` 2.0, `cart calculator` 1.5, `project records` 1.2 s in Release). What keeps each there is in the report.
The block's tree differs from the final one only by the review's block 6 (a library entry and texts); the final gates
pass in both builds (Release 9.1 s, Debug 27.8 s, `p1_final_*`).

**Decision 9.** `scripts/checks/ctest_budget.py` reads each suite's latest report beside the gate's log and lists,
as a warning that never fails, every sub-suite above `--subsuite-seconds` (1 s), slowest first; printed even under
`--quiet` (the build's mode) when there is one. Shown on a scratch copy of the base Debug gate's reports (32 listed,
exit 0) and on a copy with every sub-suite at 0.1 s: silent, then a planted 2.5 s sub-suite warned, then silent again
once removed; also under Python 3.6 (`scratch/keep/reports/decision9_check.log`).

**Decision 10.** The measured comment above the fast suites in `production/CMakeLists.txt`; the policy's section 1
(the new warning), 1.1 (the wave operators' identity at one thread and three in the gate) and 1.2 (the library rows of
`lib_polar_matching`, `lib_reconstruction`, `lib_cart_align3D`, `lib_heterogeneity`); the plan's row in
`AI_notes/notes/README.md`. The skill `simple-architecture` names none of the moved sub-suites and is not edited
(ruling R5). The Fortran indexes regenerated (`scripts/tools/gen_fortran_indexes.pl`): most of their diff is line
numbers that moved in the edited files; the base's were already six lines behind.

**Files changed in Phase 1.** 40 Fortran files under `src/` (the testers of the changed sub-suites, the polar
reference fixture and its tester, the suite tables, the test UI, the test dispatcher, `simple_forked_process.f90`,
`simple_binoris.f90`, and the tester interfaces of `simple_hhcnn`, `simple_nu_filter`, `simple_wave_projector`,
`simple_reconstructor`, `simple_cartft_calc`, `simple_dose_series`, `simple_stream_watcher`),
`scripts/checks/ctest_budget.py`, `scripts/house_ledger.txt`, `production/CMakeLists.txt`,
`AI_notes/policies/test_environment_policy.md`, `AI_notes/notes/README.md`, `AI_notes/specification/fortran-indexes/*`,
this plan and its report `fast_gate_time_report.md`.

**Exit.**
- Both builds pass `scripts/check_tree.sh` and the fast gate: yes (the block's twelve gates and the final two).
- Every touched library suite passes: `lib_polar_matching`, `lib_reconstruction`, `lib_cart_align3D`,
  `lib_heterogeneity` in both trees, and the sub-suite added after the run (`batch accumulation teams`).
- The coverage account of decision 6 is complete: the assertion counts above, 27 planted defects in 63 runs.
- The block's numbers are in Progress: above.
- The report is written: `fast_gate_time_report.md` beside this plan.

### The MLX build on the Mac, 2026-12-19 (after the merge onto `e2cd7d117`)

The run's merged changes built and gated in the Mac's MLX Release tree (`build/`): 15 of 15, the gate 8.7 s real and
33.1 s summed (33.5 s and 80.4 s before; load 10 to 12 from the `master_gpu_flow` run). `polar device`, out of the run's
scope, fell from 5.17 s to 0.22 s with the run's smaller contract fixture and shorter fork poll: its 5.17 s had been
host work and polls, not the GPU. The `mlx` platform entry passes.

`continuous in-plane` (4.0 s) was the slowest sub-suite left, 1.84 s of it in `test_view_device`, nearly all host
reference work (4096 host evaluations, 192 host view solves; the device's kernels took 0.04 s). Shrunk in
`simple_polarft_cont_calc_tester.f90`: `NTIME` 4096 -> 1100 (the poses' patterns repeat every 420 entries, and 1100
still crosses the device's `TILE_MAX` of 1024 into a partial second tile), `NSOLVE` and `NHARD` 96 -> 48, `HARD_NWORSE`
2 -> 1 (the same share). The test now takes 0.66 s; 0 of 48 hard solves end worse than the host. Planted defect: the
eval tile copy reading `geom(:,1:tn)` instead of `geom(:,e0:e0+tn-1)` (every tile after the first takes the first
tile's poses): three assertions fail (cost, gradient, matrix: largest relative differences 1.1, 4.6, 4.0); plant removed,
the device file byte for byte as committed. Gate after: 7.36 s real, 15 of 15; `mlx` entry passes (45.8 s).
