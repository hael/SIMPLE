# The fast gate's time: report of the run `fast_gate_time`

Run on dell (24 cores, gfortran 15.2.1), 2026-12-18 21:37 to 2026-12-19 06:29, base `69882d5b6` (the plan's commit
on `fedd07571`), unattended, nothing committed. The plan and its Progress, which hold the detail, are
[fast_gate_time.md](fast_gate_time.md); the diffs of the two phases are `review/phase_0.diff` and
`review/phase_1.diff` in the run directory `~/agent_runs/fast_gate_time`.

## 1. The answer

**Is each test implemented as cheaply as it can be? No, and most of the time was in a few.** Eight sub-suites held
182 of the Debug gate's 268 summed seconds in Phase 0, and each spent its time on work no assertion needed at that size: a
consistency check of a direction table on production-sized grids (36 s in Debug), a contract test running three full
double-precision matching passes whose numbers nothing read (31 s), a neural network's 60 000-sample training run
(24 s), word-for-word identities repeated at every team size from one to four, host work kept for a comparison
with a GPU that a build without one never makes, race repeats, seed sweeps and 1 500 draws for a 6 % bound. Beside them, 18 s of real sleeps and polls (a 100 ms fork poll, a 200 ms dispatcher poll,
`sleep(1)` twice, a 2 s retry budget), which the policy forbids in the gate.

**Is every test needed? Yes, in the sense of the plan's rule:** no sub-suite was shown to duplicate another's check
or to test dead code, so nothing was deleted (the polar shift map's non-greedy draw has no production caller by a
search, but the compiler probe was not run and the skill `simple-main-pftc` documents it: section 10). What was not needed in the gate was the size: production-sized grids,
seed sweeps, twenty race repeats, the full thread sweep, a toy training problem and a 64-repeat Monte Carlo
calibration now run nightly in the library suites, unchanged, and the gate keeps the same assertion on the smallest
fixture that still fails on the planted defect.

Ruling R2's block on dell, the base and the working build's gate alternating, three runs each (load 1.2 to 2.0):

| build | base: real s (median) | working: real s (median) | summed s, base -> working |
| --- | --- | --- | --- |
| Debug (the reference build) | 105.9, 131.4, 131.4 (131.4) | 32.2, 27.0, 27.4 (27.4) | 266 -> 96 |
| Release | 39.2, 39.3, 39.4 (39.3) | 9.36, 9.38, 9.37 (9.4) | 92 -> 42 |

Seconds saved (summed over the sub-suites, Debug / Release medians): splits 96 / 25 (8 sub-suites), shrinks 70 / 20
(19), fixes in the code under test 4 / 5 (the fork and dispatcher polls in `local startup` and `parameters`, and on
the idle machine the fsync change and the fork poll's effect elsewhere, 2 / 3), moves and deletes none. Decision 8's
targets: Release under 10 s is met (9.4 s); Debug under 20 s is missed (27.4 s); 21 sub-suites remain above 1 s in
Debug, 9 in Release (section 6).

## 2. What changed, phase by phase

- Phase 0 (`review/phase_0.diff`): the plan's Progress only: the measurements of the base in both builds, the
  cross-cutting costs, 44 triage rows with verdicts and Phase 1's list.
- Phase 1 (`review/phase_1.diff`): 40 Fortran files: testers, the shared polar reference fixture, the test dispatcher,
  the suite tables and the test UI's `suite=` lists; two production files whose behaviour changes
  (`simple_forked_process.f90`, `simple_binoris.f90`); and seven modules whose interface gains a tester entry
  (`simple_hhcnn`, `simple_nu_filter`, `simple_wave_projector`, `simple_reconstructor`, `simple_cartft_calc`,
  `simple_dose_series`, `simple_stream_watcher`); `scripts/checks/ctest_budget.py` (decision 9);
  `production/CMakeLists.txt` (the measured comment); the policy's sections 1, 1.1 and 1.2; `scripts/house_ledger.txt`
  (lowered); the notes index; the plan and this report. The changes by sub-suite are the Progress's block entries.

## 3. Triage

The 44 rows with their seconds, assertions, history and verdicts are in the plan's Phase 0 Progress; the verdicts
taken, by Phase 1's blocks, with the deviations from Phase 0's list, in its Phase 1 Progress. In short: 8 splits
(in-plane state, HHCNN, nonuniform filtering, wave projector, cart calculator, dose series, flex PCA's n = 4 000
case, batch accumulation's teams), 19 shrinks, 2 fixes in the code under test (the fork wait and the test dispatcher's poll) and one in
production I/O (`binoris%close` syncs only an open that wrote), 11 keeps, 4 not done with a reason.

## 4. What moved, where, and its nightly cost

Each moved check runs unchanged in its library suite and passed there; the suites' totals before and after (Release,
eight threads, `ctest`, `scratch/keep/reports/long/`):

| suite | moved in (s) | suite base -> working (s) |
| --- | --- | --- |
| `lib_polar_matching` | nearest direction table 12.7, HHCNN toy problem 3.6 | 44 -> 42: the reference fixture's oracle, computed once per call, saves 16.6 s in its matrix sub-suites |
| `lib_reconstruction` | NU label field repeats 0.4, wave projector teams 1.2, dose series exposure errors 0.6, batch accumulation teams 3.0 | 364 -> 339 (the last sub-suite run separately); fractional reconstruction 51 -> 39 s with fewer syncs |
| `lib_cart_align3D` | single-precision kernel seeds 1.4 | 15 -> 14 |
| `lib_heterogeneity` | flex PCA deconvolution at n = 4 000, 0.6 | 13 -> 14 |

The moved checks add about 24 s to the nightly tier; in the same runs the oracle fix saved 16.6 s in
`lib_polar_matching` and `lib_reconstruction` ran 25 s faster (fewer syncs, and run-to-run spread: each side ran
once), so the nightly tier is not slower.

## 5. The planted defects

Every sub-suite that was shrunk, split or moved was run with the defect it exists to catch planted in the code under
test, in a scratch copy of the base and of the working tree (never in the repository), and failed in both: 27 defects,
63 runs (`scratch/keep/reports/plants_summary.tsv`, one report each in `plants/`). Where a check moved, the gate now
passes on its defect and the library sub-suite fails (the dose series' shared-reference term, the flex PCA posterior
means): the coverage moved, it was not lost. The planted race in the Potts sweep is caught by the gate's four repeats
(111 640 differing labels) and by the library's twenty. One plant (the wave projector's thread index) crashes the
sub-suite rather than failing an assertion, in both trees; its library copy fails both identity assertions.

## 6. What remains slow, and why

Debug medians above 2 s: `batch accumulation` 9.9 s (the walk against the full accumulation word for word at box 32,
the case that guards the device's order), `nonuniform filtering` 8.7 s, `continuous in-plane` 7.2 s (many small
fixtures), `cart calculator` 5.0 s, `wave projector` 5.0 s, `polar shift map kernel` 4.7 s (900 keyed draws),
`species` 3.3 s, `local startup` 3.3 s and `parameters` 3.0 s (22 and 34 children that each take about 0.1 s to
start), `flex cls_expansion kernel` 3.3 s, `fill flow` 2.7 s, `3D probability table` 2.1 s, `refine3D in-plane state`
2.1 s, `framed pipe` 2.1 s. Debug costs these about five times Release.

## 7. Decisions taken under delegation

All recorded in the plan's Progress with the reason: each verdict and its fixture sizes; the destinations
(`lib_polar_matching` for the direction table and the pose network's toy problem, `lib_reconstruction` for the NU
repeats, the wave operators' thread sweep and the dose-series calibration, `lib_cart_align3D` for the kernel seeds,
`lib_heterogeneity` for the n = 4 000 deconvolution); the planted defects; two verdicts changed from Phase 0's list
(dose series: split rather than fewer repeats, to keep the calibration's margin; qsys control: shrink rather than
split, to keep the local queue in the gate); the late-arm benchmarks treated as ruling R7's; the gate's new check
asserting that training lowers the loss; the library sub-suite `flex PCA deconvolution 20k` keeping its name.

## 8. Evidence for the fixes in code (ruling R4)

`binoris%close` syncing only an open that wrote, and the two polls (`await_final_status`, the test dispatcher):
on the base and the working Release build, the fast gate passes (and the Debug one); `lib_stream`, the nearest library
suite for project I/O, passes the same 46 assertions in 19 s on both; `forked_process`, the platform entry with the
fork, dispatcher and resident-lane tests, the same 198 in 27 s on both; `stream_preproc`, a workflow writing and reading
projects, passes on both in 81 s with an identical `metrics.tsv` (every value). The sync change keeps every write
durable and now flushes Fortran's buffer before the sync, which the old order missed.

## 9. Not verified

The work box itself (84.5 s on it; on dell Release takes 39.3 s and Debug 131.4 s, so it may be either). The MLX
build: the GPU cases of `polar device`, `continuous in-plane`'s device test and `gpu_route` were neither run nor
changed, and `test_view_device` in an MLX build without a usable GPU still does its host work. macOS. The full
nightly and high-level tiers beyond the entries named in section 8.

## 10. Proposals, not done

- `params%new` lists `*.simple` through `sh -c 'ls ... | grep'` (`simple_list_files`): 274 shell pipelines in the
  gate, about 8 ms each, 152 of them in `unit_pftc_align2D3D`. A `glob(3)` listing in `simple_posix.c` would remove
  them; it changes how 34 production callers expand and order their patterns, so it is a design decision.
- The polar shift map's keyed, non-greedy draw (`shiftmap_draw` with `l_greedy` false) has no production caller by a
  search: the compiler probe of the skill `simple-dead-code` would settle it; if it is dead, it goes with
  `test_kernel_draw` (most of `polar shift map kernel`, 4.7 s in Debug) and the skill's sentence on it.
- `framed pipe`: a retry pause the tester can set to zero (a private component, the tester a submodule) would save
  2 s in both builds; the 2 s budget is production behaviour.
- `flex cls_expansion kernel`: one kernel for `two_states` and `budget` once `select` is shown re-entrant (0.8 s).
- `nonuniform filtering`: one phantom and one setup shared by the cases that build identical ones (about 3 s Debug).
- The skills that describe changed tests (R5 leaves them as they are): `simple-main-pftc` ("about 12 s"),
  `simple-main-flex` (`flex_pca_deconvolution_20k`, which now also runs n = 4 000: a rename to
  `flex PCA deconvolution`), `simple-main-volume` (`suite=batch_accumulation`, now teams of one and three).
- The `fileio`, `STAR project` and `pool 2D` testers leave files in their run directory (policy section 3.2, rule 3).
- The timing loops kept at one repetition in `CTF` and `continuous in-plane` print comparisons and assert nothing; a
  developer bench is their place (policy section 2.2).

## 11. The tree

`git status --porcelain` (against the base `69882d5b6`; nothing is staged or committed):

```text
 M AI_notes/notes/README.md
 M AI_notes/notes/planned/fast_gate_time.md
 M AI_notes/policies/test_environment_policy.md
 M AI_notes/specification/fortran-indexes/api_index.md
 M AI_notes/specification/fortran-indexes/module_graph.dot
 M AI_notes/specification/fortran-indexes/module_index.md
 M AI_notes/specification/fortran-indexes/modules.md
 M AI_notes/specification/fortran-indexes/symbol_index.csv
 M production/CMakeLists.txt
 M scripts/checks/ctest_budget.py
 M scripts/house_ledger.txt
 M src/main/cavg_quality/simple_cavg_quality_lattice_tester.f90
 M src/main/cftc/simple_cartft_calc.f90
 M src/main/cftc/simple_cartft_calc_tester.f90
 M src/main/class/simple_cavgs_state_match_tester.f90
 M src/main/commanders/test/simple_commanders_test_class.f90
 M src/main/commanders/test/simple_test_dispatch.f90
 M src/main/commanders/test/simple_test_pftc_ref_fixture.f90
 M src/main/commanders/test/simple_test_pftc_ref_fixture_tester.f90
 M src/main/ctf/simple_ctf_estimate_cost_tester.f90
 M src/main/flex/simple_flex_pca_tester.f90
 M src/main/learn/simple_hhcnn.f90
 M src/main/learn/simple_hhcnn_tester.f90
 M src/main/nano/simple_nano_species_tester.f90
 M src/main/nu_filt/simple_nu_filter.f90
 M src/main/nu_filt/simple_nu_filter_tester.f90
 M src/main/ori/simple_sym_tester.f90
 M src/main/pftc/simple_pftc_inplane_tester.f90
 M src/main/pftc/simple_polarft_cont_calc_tester.f90
 M src/main/pftc/simple_polarft_corr_tester.f90
 M src/main/pftc/simple_polarft_mirr_tester.f90
 M src/main/pftc/simple_polarft_mlx_tester.f90
 M src/main/pftc/simple_polarft_shiftmap_tester.f90
 M src/main/project/simple_binoris.f90
 M src/main/strategies/search/probabilistic/simple_eul_prob_tab_tester.f90
 M src/main/strategies/search/simple_strategy3D_cont_tester.f90
 M src/main/strategies/search/simple_strategy3D_inplane_tester.f90
 M src/main/stream/simple_stream_watcher.f90
 M src/main/stream/simple_stream_watcher_tester.f90
 M src/main/ui/simple_test/simple_test_ui_class.f90
 M src/main/volume/simple_reconstructor.f90
 M src/main/volume/simple_reconstructor_tester.f90
 M src/main/volume/simple_wave_projector.f90
 M src/main/volume/simple_wave_projector_tester.f90
 M src/utils/clustering/simple_xd_gmm_tester.f90
 M src/utils/filter/simple_dose_series.f90
 M src/utils/filter/simple_dose_series_tester.f90
 M src/utils/filter/simple_fsc_tester.f90
 M src/utils/qsys/simple_forked_process.f90
 M src/utils/qsys/simple_qsys_ctrl_tester.f90
 M src/utils/qsys/simple_qsys_resident_tester.f90
?? AI_notes/notes/planned/fast_gate_time_report.md
```

`git diff --stat HEAD` (the two Fortran index files are generated):

```text
 AI_notes/notes/README.md                                                |    1 +
 AI_notes/notes/planned/fast_gate_time.md                                |  454 ++++++++
 AI_notes/policies/test_environment_policy.md                            |   12 +-
 AI_notes/specification/fortran-indexes/api_index.md                     | 2286 +++++++++++++++++++-------------------
 AI_notes/specification/fortran-indexes/module_graph.dot                 |   13 +-
 AI_notes/specification/fortran-indexes/module_index.md                  |   53 +-
 AI_notes/specification/fortran-indexes/modules.md                       |   27 +-
 AI_notes/specification/fortran-indexes/symbol_index.csv                 | 2306 ++++++++++++++++++++-------------------
 production/CMakeLists.txt                                               |    5 +-
 scripts/checks/ctest_budget.py                                          |   37 +-
 scripts/house_ledger.txt                                                |    3 +-
 src/main/cavg_quality/simple_cavg_quality_lattice_tester.f90            |   22 +-
 src/main/cftc/simple_cartft_calc.f90                                    |    4 +-
 src/main/cftc/simple_cartft_calc_tester.f90                             |   67 +-
 src/main/class/simple_cavgs_state_match_tester.f90                      |    4 +-
 src/main/commanders/test/simple_commanders_test_class.f90               |   30 +-
 src/main/commanders/test/simple_test_dispatch.f90                       |    9 +-
 src/main/commanders/test/simple_test_pftc_ref_fixture.f90               |    8 +-
 src/main/commanders/test/simple_test_pftc_ref_fixture_tester.f90        |    3 +
 src/main/ctf/simple_ctf_estimate_cost_tester.f90                        |    2 +-
 src/main/flex/simple_flex_pca_tester.f90                                |    3 +-
 src/main/learn/simple_hhcnn.f90                                         |    4 +-
 src/main/learn/simple_hhcnn_tester.f90                                  |    9 +-
 src/main/nano/simple_nano_species_tester.f90                            |   22 +-
 src/main/nu_filt/simple_nu_filter.f90                                   |    4 +-
 src/main/nu_filt/simple_nu_filter_tester.f90                            |   19 +-
 src/main/ori/simple_sym_tester.f90                                      |    2 +-
 src/main/pftc/simple_pftc_inplane_tester.f90                            |    2 +-
 src/main/pftc/simple_polarft_cont_calc_tester.f90                       |   19 +-
 src/main/pftc/simple_polarft_corr_tester.f90                            |   10 +-
 src/main/pftc/simple_polarft_mirr_tester.f90                            |   30 +-
 src/main/pftc/simple_polarft_mlx_tester.f90                             |   16 +-
 src/main/pftc/simple_polarft_shiftmap_tester.f90                        |    4 +-
 src/main/project/simple_binoris.f90                                     |   18 +-
 src/main/strategies/search/probabilistic/simple_eul_prob_tab_tester.f90 |    8 +-
 src/main/strategies/search/simple_strategy3D_cont_tester.f90            |    8 +-
 src/main/strategies/search/simple_strategy3D_inplane_tester.f90         |   29 +-
 src/main/stream/simple_stream_watcher.f90                               |    7 +
 src/main/stream/simple_stream_watcher_tester.f90                        |   17 +-
 src/main/ui/simple_test/simple_test_ui_class.f90                        |   16 +-
 src/main/volume/simple_reconstructor.f90                                |    4 +-
 src/main/volume/simple_reconstructor_tester.f90                         |  116 +-
 src/main/volume/simple_wave_projector.f90                               |    4 +-
 src/main/volume/simple_wave_projector_tester.f90                        |   34 +-
 src/utils/clustering/simple_xd_gmm_tester.f90                           |    4 +-
 src/utils/filter/simple_dose_series.f90                                 |    4 +-
 src/utils/filter/simple_dose_series_tester.f90                          |    7 +-
 src/utils/filter/simple_fsc_tester.f90                                  |   20 +-
 src/utils/qsys/simple_forked_process.f90                                |   11 +-
 src/utils/qsys/simple_qsys_ctrl_tester.f90                              |   21 +-
 src/utils/qsys/simple_qsys_resident_tester.f90                          |   11 +-
 51 files changed, 3266 insertions(+), 2563 deletions(-)
```

## 12. Commit message

```text
Fast gate: the same checks at gate size, the heavy cases nightly

The gate took 131 s in Debug and 39 s in Release on dell (84.5 s on the work box),
most of it in seven sub-suites doing work no assertion needed at that size, and 18 s
in sleeps and polls. Every slow sub-suite was triaged (44 rows in the plan); none
was found unneeded.

- Splits: the nearest-direction table, the HHCNN toy problem, the NU race repeats,
  the wave operators' thread sweep, the Cartesian kernels' seed sweep, the dose
  series' exposure calibration and the n = 4000 flex deconvolution run nightly in
  lib_polar_matching, lib_reconstruction, lib_cart_align3D and lib_heterogeneity;
  the gate keeps each check on a smaller fixture.
- Shrinks in 20 sub-suites: smaller grids, fewer draws and repeats, teams of one and
  three, oracles computed once, no assertion-free host work without a GPU.
- The fork wait and the test dispatcher poll from 1 ms instead of 100 and 200 ms;
  no sleep(1) left in the gate's watcher and pose tests.
- binoris syncs a file at close only when the open wrote it.
- ctest_budget warns about every sub-suite above 1 s.

Each shrunk or moved check was shown to fail on a planted defect before and after.
Gate on dell, median of three beside the base: Debug 131.4 -> 27.4 s, Release
39.3 -> 9.4 s.
```
