# envfsc: report of the run

The run `envfsc` carried out [the plan](envfsc_mask_corrected_fsc.md) on dell on 2026-12-10,
unattended, on base `2e4ca33d6` (the copy's HEAD, no launch differences). It adds one key, `envfsc=yes|no`
(default `no`): with `envfsc=yes` a refinement iteration under `automsk=density` or `automsk=nu` corrects the FSC
of the pair it solves on the sphere by phase randomization in the run's mask, and that curve is the one written,
used for the ML prior, the NU bank and the matching low-pass, and reported. A particle final under `automsk=nu`
measures its FSC in the last refinement's NU envelope while PCG keeps the density support, and every particle
final's regularized pair takes the curve the final records. Ruling R1 (2026-12-09): no run on real data; the
PfCRT benchmark is the maintainer's (section 6). Each phase's diff is in the run directory as
`/home/elmlundho/agent_runs/envfsc/review/phase_N.diff` on dell; the plan's Progress section holds the detail and the
evidence paths. Nothing is committed.

## 1. What was learned

- **The correction is cheap and changes nothing it should not.** One `phase_rand_fsc` call on the `cont` fixture's
  pair (144 px, eight master threads) takes 0.09 s, 4.5 % of the iteration's solves (base plus ML), under the bound
  of 6.54 % frozen from the Phase 0 timing (the plan's guessed 2 % did not hold: timed alone on the base, one call
  was 5.7 % of the solves on this fixture). It reads no particle and solves nothing again: the corrected iteration has the same raw reads and base
  solve iterations as `envfsc=no`. With `envfsc=no` every refinement case is the base's byte for byte (curves,
  records but their new version field, masks, metrics, log result lines, BENCH counts). Shared memory and two
  parts at one, two and eight master threads give the same corrected curve within 2.4e-7 and the same crossings.
- **In its mask the corrected curve is not optimistic against the truth.** On the 1JYX calibration fixture (2,500
  particles per half, SNR 1, true poses, five seeds) the density-masked crossing lies within one shell of the
  shell where the map crosses FSC=0.5 to the truth on every seed (kc - kT = 0, +1, 0, 0, 0); the density control
  passes, and nu passes too (kc - kT = 0 on every seed).
- **On the fixtures the nu mask never gave a finer crossing.** On every calibration seed, on every iteration of
  the planted-cutoff refinement and on one to four of the seventeen corrections of each nu orientation run, the
  nu-masked corrected curve crossed coarser than the direct one, and the existing guard kept the direct curve
  (decision 14 accepts it). Below the crossing the nu-masked curve lies 0.006-0.009 above the direct one (the
  density-masked one 0.003): the tighter mask raises the curve where it matters for the prior without moving the
  crossing on these simulated maps, whose particles fill the sphere. What it does on PfCRT, where the 2026-12-05
  capture put the two conventions 3.6 Å apart, is the maintainer's benchmark.
- **The orientation errors move by thousandths of a degree.** On the `cont` gate's density stages `envfsc=yes`
  changes the median rotation and symmetric pose errors by -0.0002° on average (range -0.012 to +0.005°, both
  signs) against the base's runs of the same seeds; under nu (`envfsc=no` against `yes`) by -0.0007° (-0.010 to
  +0.026°). The reported crossings of the 70 density stage iterations stayed the base's; the curve above them
  changed the prior.
- **A known cutoff is not exceeded by the correction.** On particles whose phases are random beyond shell 31, the
  NU refinement's crossings lie at shell 34-35 in every iteration, the first one (measured directly) included;
  beyond the two guard shells the mean correlation is 0.03. A later iteration measured in the envelope the one
  before published from half-map evidence on every seed.
- **The nu final measures finer.** In the `cont` fixture's NU stage the particle final's corrected FSC=0.143 moves
  from 3.28 Å (density envelope, mask fraction 0.179) to 3.12 Å (the last iteration's NU envelope, 0.062); the
  base pair's direct crossings are unchanged.
- **A test in another process found a fault the in-process tests could not.** A `refine3D` started as its own
  process holds `vol1` in `params%vols` padded with trailing blanks; a file name derived by concatenation then named
  nothing, the envelope's record read as absent, and the iteration fell back to the direct curve without a word.
  The in-process cases passed because `cmdline%set` stores a trimmed name. The fix takes the name through
  `to_char()`; the integrity and continuation cases now run as their own processes.
- **A refine3D cannot be forked from the test process.** A child forked from the multithreaded `simple_test_exec`
  hung in libgomp; such cases run as their own processes through `exec_cmdline`.
- **The simulated workflow's miss is the base's.** `simulated_workflow suite=6vxx` at eight threads fails its
  final-volume floors (pose error 74°) on the base install and on this one with 622 identical result lines but the
  final map's scores; the registered entry runs at one thread.

## 2. What changed, phase by phase

| Phase | Files (diff) | What |
| --- | --- | --- |
| 0, baseline | the plan (`phase_0.diff`) | R1 recorded; base builds (Release, Debug, an export of the base) and fast gates; every comparison case run twice on the frozen base (identical at a fixed thread count); `phase_rand_fsc` timed on a synthetic pair at 144, 256 and 300 px (R1 in place of the production capture); the code check (findings a-e); the frozen numbers of the plan's section 6: the speed bound 6.54 %, the orientation bands, the one-shell band. |
| 1, key and plumbing | 18 sources and the plan (`phase_1.diff`) | `envfsc` declared, bound with `add_yesno`, validated (refused without `automsk=density|nu`, and on a standalone `reconstruct3D` without the in-process `sphere_fsc`); in the UI of `refine3D`, `refine3D_auto`, `refine3D_local`, `refine3D_states`, `classify3D_refs`, `solve3D`, `reconstruct3D`; solve3D forwards it only to masked stages and strips it with `automsk` from reconstruction children; a manifest key; in the reference set's settings digest when `yes`; the spherical startup child sets `envfsc=no`. |
| 2, iteration corrected FSC | 11 sources and the plan (`phase_2.diff`) | `correct_iteration_fsc` and the record `sphere_pcg_v3` (`simple_halfmap_diagnostics.f90`); in `rec3D_master_exec` the mask selection (density window, bootstrap envelope built before the FSC, the previous iteration's verified NU envelope), the correction of the spherical pair before release, the corrected curve everywhere, its BENCH line and diagnostics; mask-convention checks at local staging, the spherical startup and distributed continuation, and the verified NU envelope staged by `refine3D_local`; the new unit tester, the library oracle and the `cont` suite `envfsc`. |
| 3, final FSC mask | 10 sources and the plan (`phase_3.diff`) | The final's FSC mask beside its support (`simple_final_halfmaps.f90`), origin `nu_envelope`; the last refinement's NU envelope kept before the final's reconstructions (`calc_final_rec`, `calc_final_rec_addon`); the regularized pair of every final on the recorded curve, the window check reduced to the support; `automsk=nu` allowed without NU filtering for the shipped final and worker parts; `clean_solve3D_dirs.sh` keeps the NU envelope; tests in `fractional_reconstruction`, the `cont` suite and the new `solve3D_addon suite=nu_final`. |
| 4, measurement | 2 sources, the plan and the report (`phase_4.diff`) | Test code only: `cont_refine3D_bench` suites `calibration` and `nu_planted`, the `cont` gate's masked stages settable from its command line; the measurements of section 6 at five seeds; the report's section for the maintainer. |
| 5, policies and report | 15 documents, the plan, the README and this report (`phase_5.diff`) | Ten policies (automasking, final delivery, reconstruct3D, refine3D, refine3D_auto, refine3D_local, solve3D, solve3D_addon, NU filtering, test environment) and five `docs/algorithms/` pages (`refine3d`, `refine3d_local`, `solve3d`, `postprocessing`, `nonuniform_filtering`) now describe the corrected iteration curve, its record and reuse rules, the NU envelope as an FSC mask and the nu final; the README row; this report. No source. |

In all, 31 sources (30 Fortran files, one of them new, `simple_halfmap_diagnostics_tester.f90`, which the
commit must add; and one script) and 15 documents beside the plan, the README and this report; 3,291 lines added
and 300 removed in the tracked files.

## 3. Decisions taken under delegation

Each is recorded with its reason in the Progress entry of its phase.

- Phase 0: the timing driver lived on a patched export of the base, never in the repository; the speed bound is a
  share of base plus ML solve; "inside the band" is one interval per density stage over all ten base runs.
- Phase 1: the standalone `reconstruct3D` refusal lives in parameter validation (keyed on `sphere_fsc` and `part`);
  the settings digest takes the convention only under `yes`, so existing reference sets stay valid; solve3D drops
  the key from unmasked stages instead of writing `no`; the startup child is tested through
  `ensure_spherical_startup` itself in a forked child.
- Phase 2: the bootstrap window moves before the FSC only when correcting (so `envfsc=no` keeps the base's order
  and log); the NU envelope is verified through the reference set of `vol<state>` or taken beside a record-less
  start volume, else the direct curve with a log line, and a damaged record stops the run; the consumer's
  `FSC MODE` names file, reference and digest (the producer's evidence or fallback source stays in its log, the
  NU state filter being outside the file table); output diagnostics gain their fields only when correcting;
  staging stages the verified envelope on its own; the unit tests went to a new tester of
  `simple_halfmap_diagnostics`; mode equivalence over two parts runs the master at two and eight threads (the
  local queue gives the master `nparts x nthr`); the integrity and continuation cases run as their own processes.
- Phase 3: the envelope is kept for every particle final under `nu` (one route for `calc_final_rec` and the
  add-on), and the copy stays beside the final as the input its record names; without a recorded envelope an `nu`
  final measures in the density envelope; an explicit `mskfile` keeps precedence; the resampled envelope is
  clipped to [0,1]; `mask_source` only under `nu_envelope`; the prior's evidence is a curve digest
  (`ml_prior_fsc_digest`) in every regularized half's diagnostics; the add-on case is a new sub-suite with its own
  small fixture, with and without a cropped last stage.
- Phase 4: the calibration and the known-cutoff refinement are `cont_refine3D_bench` sub-suites (the entry that
  owns the fixture); the orientation runs are the `cont` gate itself so they pair with Phase 0's base runs; the
  calibration solves with ML off and `cc` at the generating poses; the nu orientation runs set `automsk=nu` on the
  same stages and pair `envfsc=no` with `yes` (the base has no nu stage with pose errors).
- Phase 5: every document of the table's glob that names the iteration FSC or the final's mask was updated, not
  only the six the phase names (also `refine3D_auto_policy.md`, `refine3D_local_policy.md`,
  `solve3D_addon_policy.md`, and the `refine3d_local` and `nonuniform_filtering` pages);
  `reconstruction.md` was left, its sentences still true; the test-environment policy names the new suites in
  the rows of their entries; in the README only this plan's row changed (rows 47, 48 and 70, which contradict
  the code, are left to the maintainer, section 6); the links in `docs/` were checked by path and with
  `check_docs_site.py`, `mkdocs` not run.

## 4. Deviations from the plan

- **Files outside the plan's own table** (all in the run's prepared table, as rows marked "added" or as the
  testers of listed modules, and copied into the plan's table): `simple_solve3D_utils.f90` (the reconstruction
  children's strip), `simple_parameters_tester.f90`, `simple_solve3D_manifest_tester.f90`,
  `simple_solve3D_reseed_tester.f90` in Phase 2 (its certificate), `simple_rec3D_service_tester.f90`,
  `simple_commanders_test_class.f90`, `simple_test_ui_class.f90`, `simple_test_ui_highlevel.f90`,
  `simple_halfmap_diagnostics_tester.f90` (new, in place of `simple_fsc_tester.f90`), `simple_defs_fsc.f90`,
  `AI_notes/policies/test_environment_policy.md`.
- **Planned and not needed:** `simple_postprocess_strategy.f90` and the FLEX child validation (both reach the
  final's origin through `final_fsc_valid`), `simple_refine3D_states_controller.f90` and
  `simple_external_reference_pose_initialization.f90` (their children validate as they are),
  `simple_fsc_tester.f90`.
- **Ruling R1:** no production capture in Phase 0 (`phase_rand_fsc` timed on a synthetic pair instead) and no
  PfCRT run in Phase 4 (the command lines in section 6).
- **Expected effects that did not occur:** the plan's guessed 2 % speed share (5.7 % per call; the frozen bound is
  6.54 %); a finer nu-masked crossing on the fixtures (guarded on every calibration seed and planted iteration).
- **A finding outside a frozen band:** under `automsk=density` with `envfsc=yes` nine of the 30 orientation values
  fall outside the base's bands, all at edges the base's own runs of those seeds set, with paired differences of
  -0.0002° on average; the plan's section 6 asks for a diagnosis, which the Phase 4 entry gives. No rule was
  moved.
- **Decision 9's prior reaches the default solve3D final.** Ruled, not a deviation, but worth the reader's eye: an
  ML final on the sphere (`automsk=no`, solve3D's default) now takes the recorded curve instead of the base pair's
  own; the full `solve3D_addon` gate passes with it.

## 5. Evidence against the baseline

- **Builds and gates:** Release and Debug fast gate 15/15 after every phase; `cli_chain` 595 accepted keys, 556
  bindings (base 594, 555); `final_rec_cleanup` passes.
- **Off state** (frozen installs, one thread where judged, same seed; base runs twice first, identical):
  `cont_refine3D_1jxy suite=nu_handoff` at one thread and the orientation fixture at eight threads are the base's
  in every metric (100 and 181), log result line (80 and 467), artifact and BENCH count (160 and 637 rows) after
  Phases 1 and 2; after Phase 3 also, but the `automsk=nu` stage's final (decision 9). The bench finals at one
  thread (`automsk=density` and `nu`, the latter without a recorded envelope) keep the base's curve, record, masks
  and 32 metrics.
- **Unit and library tests:** `iteration_fsc_correction` 54, `local_staging` 116, `fractional_reconstruction` 209
  (the Phase 2 and 3 tests included), `units` 26,937 assertions, all passing on Release and Debug; each new
  check failed on a planted violation (Phase 2: three plants, Phase 3: six) and passed again without it.
- **High level:** `cont_refine3D_1jxy suite=envfsc` (density, nu seed, next, fallback, staged, integrity, five
  distributed continuations, NU finals in shared memory and over two parts, modes; 0 failures, 133 s),
  `solve3D_addon suite=nu_final` (19 checks, 226 s), `solve3D_addon` (49 checks; union map against truth 0.9947,
  floor 0.9), `cont_refine3D_1jxy` at five seeds with `envfsc=yes` and with `automsk=nu` (every gate passed).
- **The plan's section 6** (frozen in Phase 0, judged in Phases 2 and 4; five seeds, paired):
  - speed: 0.090 s, 4.50 % of the iteration's solves at idle load, the other green runs 4.45-5.00 %, the last
    build 4.60 % (bound 6.54 %, the base call share 5.67 +- 0.43 % plus two SD);
  - calibration (kc - kT, a pass at most one shell on four of five seeds): density 0, +1, 0, 0, 0 (pass),
    nu 0 on every seed (pass, every seed through the guard); kT shell 65 (2.88 Å) on every seed;
  - mode equivalence: shared memory and two parts at one, two and eight master threads within 2.4e-7 (bound
    2e-6), the same crossings;
  - orientation under density: 21 of 30 values inside the base's bands, nine outside at the edges the base's
    own runs of those seeds set; paired differences mean -0.0002°, range -0.0120 to +0.0052° (bands
    0.04-0.22° wide); the 70 stage iterations' crossings the base's (a finding, diagnosed, section 4).
- **Phase 5:** documents only; Release and Debug fast gate 15/15 and `check_docs_site.py` 0 problems on the final
  tree (`scratch/logs/phase5_gate_release.log`, `phase5_gate_debug.log`).

## 6. What is left for the maintainer

### The benchmark on real data

Ruling R1 (2026-12-09): the run made no run on real data. The PfCRT benchmark (EMPIAR-10330, the archived SIMPLE
`nu_test` project of the Jul02 `14_refine3D_auto` run, 16,879 particles, 300 px at 1.035 Å) is the maintainer's.

**The four refinements.** Each continues the archived reference in a directory of its own (`mkdir=yes`) from a copy
of the project, with the same settings but for `automsk` and `envfsc` (`refine3D_local` runs NU filtering by default
and ends with the particle final at the native box):

```
simple_exec prg=refine3D_local projfile=nu_test.simple mskdiam=<the run's> maxits=<n> nthr=<n> mkdir=yes automsk=nu      envfsc=no
simple_exec prg=refine3D_local projfile=nu_test.simple mskdiam=<the run's> maxits=<n> nthr=<n> mkdir=yes automsk=nu      envfsc=yes
simple_exec prg=refine3D_local projfile=nu_test.simple mskdiam=<the run's> maxits=<n> nthr=<n> mkdir=yes automsk=density envfsc=no
simple_exec prg=refine3D_local projfile=nu_test.simple mskdiam=<the run's> maxits=<n> nthr=<n> mkdir=yes automsk=density envfsc=yes
```

**What to read, per iteration** (in each run directory):
- `RESOLUTION_STATE01_ITER<nnn>`: the reported FSC=0.143 resolution and the `FSC MODE` line. Under `envfsc=no` it
  says `support=sphere` (the raw spherical crossing). Under `envfsc=yes` it says
  `support=sphere; corrected in nu mask (nu_envmask3D_state01.mrc recorded with recvol_state01.mrc, digest <D>),
  onset <k>, <outcome>` (or `corrected in density mask (window of the base solve)`); an iteration with no envelope
  yet (the first under `nu`) says `support=sphere`.
- `reconstruct3D_rec_state01_output_diagnostics.txt` (under `envfsc=yes`): `fsc_mask`, `direct_fsc0143_A` (the raw
  spherical crossing of the same pair) and `reported_fsc0143_A` (the corrected one): both crossings of one iteration
  in one file. Read it after each iteration or from the log, which says the same in its `FSC CORRECTION` lines
  (mask, onset shell, outcome, corrected and direct resolution, and a warning when the randomized FSC exceeds 0.10
  at the corrected crossing).
- The log's NU lines: `NU BANK` (the cap and the labels retained: the bank's size), `NU LOW-PASS (A)` (the bank),
  `NU HANDOFF` (the next iteration's matching low-pass), and `NU CUTOFF ENVELOPE nu_envmask3D_state01.mrc from
  half-map evidence` or `from density (insufficient NU evidence)` (the envelope the next iteration is measured in).
- When the run writes benchmarks, `BENCH/REC_ASSEMBLE_BENCH.txt`: `rec_assemble fsc mask correction` (the
  correction's seconds, `envfsc=yes` only).

**What to read, the final** (the last `refine3D_local` step, the same under both values of `envfsc`):
- `rec_final_state01_fsc.tsv`: the record. Under `automsk=nu`: `mask_origin=nu_envelope`, `mask_source` naming
  `final_nu_envmask3D_state01.mrc` (the last iteration's envelope, kept before the final), the envelope it copies and
  its file digest; `FSC0.143`, `correction` and the four curves. Under `automsk=density`: `mask_origin=density_envelope`.
- `rec_final_state01_mask.mrc` (the FSC mask on the native grid), `final_nu_envmask3D_state01.mrc` (the kept
  envelope at the refinement's box), `automask3D_state01.mrc` (PCG's density support).
- The log's `FINAL NU ENVELOPE`, `FINAL FSC`, `FINAL FSC CHECK` (the base pair's direct crossings beside the corrected
  one) and `FINAL ML PRIOR` lines (the window, support and mask digests).

**What the comparison shows.** `envfsc=no` against `envfsc=yes` under `automsk=nu` gives the two conventions'
crossings iteration by iteration and their effect on the NU bank and handoff; under `automsk=density` the same with
the density window. A nu-masked crossing coarser than the density-masked or the raw one is an accepted outcome
(decision 14), not a failure. The final's record says which mask it was measured in.

### The rest

- **Review and commit.** Everything is uncommitted in the working tree; the commit adds the two new files
  (`simple_halfmap_diagnostics_tester.f90`, which the build compiles, and this report). A message is below.
- **The skill lines** of section 7, to apply or reword.
- **Whether `automsk=nu` earns its convention.** On every simulated fixture the nu-masked curve crossed coarser
  than the direct one and the guard kept the direct curve; only the PfCRT benchmark can show a finer nu crossing.
  The density convention behaved as the control demands.
- **Decision 9 on the default final.** An ML particle final on the sphere (`automsk=no`, solve3D's default) now
  takes its recorded curve as prior. The gates pass; it changes default maps, so it deserves a look.
- **The density orientation finding** (section 4): no rule was moved; whether thousandths of a degree at the
  base's own edge seeds count against the change is the maintainer's call.
- **README rows 47, 48 and 70** say `automsk=nu` and the NU evidence envelope were removed from the library on
  2026-12-09; the code has both (restored in `596abf6f7`) and this change builds on them. The run edited only
  its own row. The README also links `planned/motion_detector_defect_detection.md`, which does not exist (as
  at the base).
- **`simulated_workflow suite=6vxx` at eight threads** fails its final-volume floors on the base install as on
  this one; its registered entry runs at one thread.

## 7. Proposed skill lines (not applied)

`simple-refine3d`, Working Rules, after the artifact-handoff rule:

> - `envfsc=yes` (refinement under `automsk=density|nu` only; a standalone `reconstruct3D` refuses it) corrects
>   the iteration's spherical FSC by `phase_rand_fsc` in the iteration's mask inside `rec3D_master_exec`,
>   before the spherical pair is released: the base solve's density window (a bootstrap's own envelope, built
>   before the FSC), or under `automsk=nu` the previous iteration's `nu_envmask3D_stateNN.mrc` verified
>   through the reference set of `vol<state>`. Every consumer takes the corrected curve; cFAR stays direct. The
>   record `sphere_pcg_v3` names the mask, and a curve is reused (local staging, distributed continuation,
>   startup) only on the run's convention (`iteration_fsc_convention`, `fsc_conventions_match`); the
>   spherical startup child runs `envfsc=no`. `AI_notes/policies/3D/automasking_policy.md`, "FSC".

`simple-main-volume`, Rules, after the rule on FSCs and their box:

> - A particle final's `final_measurement` keeps its FSC mask `M` and its support `W` apart: under
>   `automsk=nu` `M` is the last refinement's NU envelope, copied to `final_nu_envmask3D_stateNN.mrc` by
>   `retain_final_nu_envelopes` before any final reconstruction (an add-on's bootstrap map would replace the
>   original) and read by `read_final_nu_envelope` (origin `nu_envelope` with `mask_source`); `W` is the
>   density envelope and `automask3D`. Every final's regularized pair takes the recorded curve as prior on
>   whatever window it solves; `check_final_prior_window` verifies the window against `W`, and
>   `ml_prior_fsc_digest` names the curve. The iteration correction is `correct_iteration_fsc`
>   (`unit_reconstruction`, `iteration FSC correction`).

`simple-nonuniform-regularization`, Working Rules, the automasking rule to read:

> - Active automasking uses density support for iterative PCG. A particle final runs no NU filter, solves on its
>   density support and, under `automsk=nu`, measures its FSC in the last iteration's NU envelope
>   (`AI_notes/policies/3D/final_delivery_policy.md`). Calculate FSC from the prior-free spherical halves (under
>   `envfsc=yes` corrected in the iteration's mask, for `nu` the previous iteration's envelope). The envelope
>   `nu_envmask3D_stateNN.mrc` is never a window; it is recorded in the reference set, a set with a missing or
>   changed constituent stops the run, and `clean_solve3D_dirs.sh` keeps it. ...

Two lessons for `simple-modern-fortran`, Testers:

> - A `cmdline` value stored by a separate process can carry trailing blanks (`params%vols`); build a file name
>   from it through `%to_char()`, or the derived name names nothing and a missing record reads as absent.
> - Do not fork a `refine3D` from the multithreaded `simple_test_exec` (the child hangs in libgomp); run it as
>   its own process through `exec_cmdline`.

## 8. Reported, not gated

- The known-cutoff NU refinement (`nu_planted`): crossings 34-35 for a cutoff at shell 31, beyond the two guard
  shells a mean of 0.026-0.033 and runs of one to two shells above 0.143, an evidence envelope consumed on every
  seed.
- The orientation runs under `automsk=nu` (`envfsc=no` against `yes`): paired differences mean -0.0007°, range
  -0.0097 to +0.0262°; 17 nu corrections per `yes` run, one to four of them guarded.
- The final's corrected crossing in the NU envelope (3.28 to 3.12 Å on the `cont` fixture's NU stage).
- The `FSC CORRECTION` warning when the randomized FSC exceeds 0.10 at the corrected crossing (logged, never
  stopping); the BENCH line `rec_assemble fsc mask correction`.
- R1: no production timing and no PfCRT crossings; both come from the maintainer's benchmark.

## 9. The working tree

`git status --porcelain` at the end of the run:

```text
 M AI_notes/notes/README.md
 M doc/implementation_notes/planned/envfsc_mask_corrected_fsc.md
 M AI_notes/policies/3D/automasking_policy.md
 M AI_notes/policies/3D/final_delivery_policy.md
 M AI_notes/policies/3D/reconstruct3D_policy.md
 M AI_notes/policies/3D/refine3D_auto_policy.md
 M AI_notes/policies/3D/refine3D_local_policy.md
 M AI_notes/policies/3D/refine3D_policy.md
 M AI_notes/policies/3D/solve3D_addon_policy.md
 M AI_notes/policies/3D/solve3D_policy.md
 M AI_notes/policies/NU/nonuniform_filtering_policy.md
 M AI_notes/policies/test_environment_policy.md
 M docs/algorithms/nonuniform_filtering.md
 M docs/algorithms/postprocessing.md
 M docs/algorithms/refine3d.md
 M docs/algorithms/refine3d_local.md
 M docs/algorithms/solve3d.md
 M scripts/tools/clean_solve3D_dirs.sh
 M src/defs/simple_defs_fsc.f90
 M src/main/commanders/test/simple_commanders_test_class.f90
 M src/main/commanders/test/simple_commanders_test_highlevel_addon.f90
 M src/main/commanders/test/simple_commanders_test_highlevel_cont.f90
 M src/main/params/simple_parameters.f90
 M src/main/params/simple_parameters_parse.f90
 M src/main/params/simple_parameters_phases.f90
 M src/main/params/simple_parameters_tester.f90
 M src/main/simple_final_rec.f90
 M src/main/solve/simple_solve3D_controller.f90
 M src/main/solve/simple_solve3D_manifest.f90
 M src/main/solve/simple_solve3D_manifest_tester.f90
 M src/main/solve/simple_solve3D_reseed_tester.f90
 M src/main/solve/simple_solve3D_utils.f90
 M src/main/strategies/parallelization/simple_rec3D_exec.f90
 M src/main/strategies/parallelization/simple_rec3D_service_tester.f90
 M src/main/strategies/parallelization/simple_refine3D_strategy.f90
 M src/main/strategies/parallelization/simple_refine3D_strategy_tester.f90
 M src/main/ui/simple/simple_ui_heterogeneity.f90
 M src/main/ui/simple/simple_ui_reconstruct3D.f90
 M src/main/ui/simple/simple_ui_refine3D.f90
 M src/main/ui/simple/simple_ui_solve3D.f90
 M src/main/ui/simple_test/simple_test_ui_class.f90
 M src/main/ui/simple_test/simple_test_ui_highlevel.f90
 M src/main/ui/simple_ui_params_common.f90
 M src/main/volume/simple_final_halfmaps.f90
 M src/main/volume/simple_halfmap_diagnostics.f90
 M src/main/volume/simple_refine3D_provenance.f90
 M src/main/volume/simple_refine3D_provenance_tester.f90
?? doc/implementation_notes/planned/envfsc_mask_corrected_fsc_report.md
?? src/main/volume/simple_halfmap_diagnostics_tester.f90
```

## 10. Commit message

```text
envfsc: correct the refinement FSC in the automask; nu finals measure in the NU envelope

Add envfsc=yes|no (default no). Under envfsc=yes a refinement iteration with
automsk=density or nu corrects the FSC of the spherical prior-free pair it
already solves by phase randomization in the iteration's mask (the base
solve's density window, or the previous iteration's verified NU evidence
envelope), keeps the direct curve where it crosses finer, and uses that one
curve for the ML prior, the NU bank, matching, stage limits and the report.
cFAR stays direct; no particle is read again. The curve's record
(sphere_pcg_v3) names its mask, and staging, continuation and startup reuse
a curve only on the run's convention. solve3D forwards the key to masked
stages and records it in the manifest.

A particle final under automsk=nu measures its FSC in the last refinement's
NU envelope, kept as final_nu_envmask3D_stateNN.mrc (origin nu_envelope),
while PCG keeps the density support; every particle final's regularized
pair takes the recorded curve as prior.

Tests: unit_reconstruction "iteration FSC correction", the
fractional_reconstruction library cases, cont_refine3D_1jxy suite=envfsc,
solve3D_addon suite=nu_final, cont_refine3D_bench suites calibration and
nu_planted. Policies and docs/algorithms pages updated. Plan and report:
doc/implementation_notes/planned/envfsc_mask_corrected_fsc{,_report}.md.
