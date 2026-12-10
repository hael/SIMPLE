# envfsc: the mask-corrected FSC in refinement iterations and finals

Status on 2026-12-09 is planned. The maintainer has ruled on the review.
The current implementation supplies the density and NU cutoff envelopes and the keyed phase draws.
[Phase-randomization implementation](../completed/fsc_phase_randomization_transfer_plan.md)

## 1. Why

An iteration under `automsk=density|nu` currently measures its FSC on the prior-free pair
PCG solves on the `msk_crop` sphere, with no mask. The final instead measures the corrected curve
of its full-box pair in a mask `M` (`final_measurement%measure`, `phase_rand_fsc`). The two follow
different conventions. The iteration curve drives the ML prior, the NU bank cap and the auxiliary
member's resolution, the matching low-pass, the solve3D stage limits and the reported resolution.
The 2026-12-05 PfCRT capture (EMPIAR-10330, fixed poses, 300³ at 1.035 Å) shows how far apart the
two conventions can be. On the same observations the unmasked spherical pair crossed FSC=0.143 at
7.57 Å (shell 41). The same pair corrected in the density envelope crossed at 3.98 Å (shell 78)
on all five phase seeds, equal to the density-supported pair's own curve. With particle phases
replaced above 6.09 Å, the corrected curve stopped at 6.09 Å, so the density mask did not inflate it
([data](../data/pcg_pfcrt_substitution_fsc.tsv),
[measurement note](../rejected/solvent_corrected_fsc.md)). That diagnostic sphere was 309 Å
across, wider than a production `mskdiam`. Phase 0 measures the gap at production geometry.
Ruling R1 (2026-12-09, Hans: "I do not have the PfCRT data here. Just get the implementation in with
tests in the library and I'll benchmark after") moves that measurement to the maintainer's benchmark
after the run, where `envfsc=no` and `envfsc=yes` give the two crossings; the run makes no run on real data.

`envfsc=yes` puts the iterations on the final's convention: a RELION-style noise-substitution
correction (Chen et al. 2013) of the spherical pair in the run's mask. Phase randomization is
applied to maps solved on the sphere, never to maps solved on the mask window. That avoids the
under-correction found on 2026-12-05 (section "Why the constrained halves cannot supply the
correction" of the measurement note).

## 2. Contract

1. **Iteration switch.** With `envfsc=no` (default), the iteration uses the direct FSC of its
   spherical prior-free pair. With `envfsc=yes`, `automsk` selects the measurement mask.
   Finals use the final measurement for either value of the switch, including its ML prior.
   Phase 0 measures the current checkout. Acceptance compares curves on identified inputs.
2. **Supports unchanged.** PCG support stays as it is: density window under `automsk=density|nu`,
   sphere or `mskfile` under `automsk=no`. The nu mask is never a PCG support and never multiplies a
   map that is written or matched. A mask applied to compute the FSC touches only work copies.
3. **No extra solve.** The corrected curve is computed from the spherical pair that the iteration already
   solves (`sphere_replay` in `rec3D_master_exec`), or from the base pair when that pair is itself
   spherical. No particle is read or inserted again.
4. **One curve.** Under `envfsc=yes` the corrected curve replaces the spherical one in every
   consumer: `fsc_stateNN.bin`, the regularized replay's prior, `res0143s` (NU bank cap and
   auxiliary admission), the matching low-pass and sampling readers of the file, solve3D stage
   limits, the resolution text and the log. Iteration cFAR comes from the spherical pair.
   Final cFAR comes from the prior-free working pair.
5. **No new output file** in iterations. The resolution text keeps its format; its `FSC MODE`
   line names the correction.
6. **Modes equivalent.** Shared-memory and distributed runs give the same curve within the scorer's
   2e-6 (measured, [phase plan](../completed/fsc_phase_randomization_transfer_plan.md)).

## 3. Decisions and rulings

1. (2026-12-09, Hans) Key `envfsc=yes|no`, default `no`. `envfsc=yes` requires `automsk=density`
   or `nu`; parameter validation rejects it with `automsk=no|tight`.
2. (2026-12-09, Hans) Inputs: the PCG pair solved on the sphere, and the same pair times the
   mask, without and with randomized phases. The arithmetic is `phase_rand_fsc` as the final
   calls it: onset where the unmasked FSC first falls below `ENVMSK_FSC_THRESH` = 0.8, correction
   `(t - n)/(1 - n)` from onset + 2, and the existing guards (no onset, unmasked finer, randomized
   FSC above `FSC_RANDOMIZED_WARN` = 0.10 at the crossing logs a warning). No guard changes.
3. (2026-12-09, Hans) Under `envfsc=yes` the corrected curve is the curve written, used for the
   ML prior, used for NU bank extension and auxiliary admission, and reported (contract 4).
4. (2026-12-09, Hans) The iteration computation is fast and writes no document. The target is
   under 2 % of the master's per-state reconstruction time (guessed; frozen from Phase 0's
   measurement of `phase_rand_fsc` at the production `box_crop`).
5. (2026-12-09, Hans) In particle finals `automsk=density` selects the density mask and
   `automsk=nu` selects the NU envelope. Under `automsk=no`, use the explicit `mskfile` when
   supplied, otherwise the density envelope of the full-box average.
6. (2026-12-09, Hans: as proposed) Iteration mask, by `automsk` alone:
   - `automsk=density`: the window installed on this iteration's base solve (`state_support_msk`).
   - `automsk=nu`: the previous producer's verified `nu_envmask3D_stateNN.mrc` for this state. The current
     iteration's envelope does not exist yet, because the NU competition that makes it needs the
     FSC's `res0143`. The file is read before this iteration's NU step overwrites it and brought
     to (`box_crop`, `smpd_crop`) with `read_and_crop`, the reader the lag-one support source uses.
   - A density bootstrap builds the density envelope from the current spherical prior-free
     average with `build_rec_density_support`. On a fresh NU start the direct spherical FSC
     seeds the first NU bank. Its published envelope supplies the next iteration's measurement.
     A continuation restores that envelope from the producer's recorded reference set. A missing
     or damaged constituent of a published set is reported as a reference integrity failure.
   - The NU producer already writes its chosen envelope when it falls back to density for
     insufficient evidence. Use those exact voxels and carry the producer's source into the log.
7. (2026-12-09, Hans: as proposed) Bootstrap with `ml_reg=yes`: the regularized replay's window is today
   built from the current prior-free average after the FSC. Move that build before the FSC and use
   its result both as the FSC mask under `automsk=density` and as the replay window under either
   automask. The replay uses the window built from that same average. With `ml_reg=no` a density
   bootstrap builds it for the FSC alone. The NU bootstrap follows decision 6.
8. (2026-12-09, Hans: as proposed) Phase seed per iteration: `FSC_PHASE_SEED + which_iter`. Draws
   differ between iterations and reproduce under a rerun.
9. (2026-12-09, Hans: as proposed, with decision 5) Final FSC mask: under `automsk=density` and
   `automsk=no` unchanged (`M` = density envelope of the full-box average, or `mskfile`). Under `automsk=nu`: the last iteration's
   `nu_envmask3D_stateNN.mrc`, resampled to the final grid with `read_and_crop`. Resolve it from
   the last refinement reference set before any add-on bootstrap or stage-box carry reconstruction
   can overwrite or remove it. Retain that copy through the native final. Its producer and digest
   identify the input. The final keeps density `M` as the support of its NU working solve.
   - `rec_final_stateNN_mask.mrc` and the TSV's mask digest are the FSC mask; new origin
     `nu_envelope`.
   - `automask3D_stateNN.mrc` and the `vol_msk` entry are the support window.
   - With `ml_reg=yes`, both final half-map operators receive exactly the FSC written to
     `fsc_stateNN.bin`, including the outcome of the existing scorer guards. Under `automsk=nu`
     that curve is measured in the NU envelope while PCG uses density support.
     `check_final_prior_window` verifies the actual PCG window against the designated support.
     The support check and its log of both digests have no role in selecting the prior.
   - Readers that branch on the origin (postprocess, `postprocess_pdb`'s refusal, FLEX child
     validation) accept `nu_envelope`.
10. Pass the refinement's `automsk` through `final_rec_mask_settings` for the shipped particle
    final. Permit unfiltered `automsk=nu` on its existing `final_halfmaps=yes` request.
    Filtered initial maps use the stage's taper. Unfiltered intermediate carry solves keep
    their density support. An ordinary standalone reconstruction on a density-supported base
    cannot supply an iteration correction. Reject that request before reconstruction unless
    the caller requests the iteration's spherical pair.
11. (2026-12-09, Hans: as proposed) Finals always correct, as today, whatever `envfsc` says. `envfsc`
    selects the iteration convention only.
12. (2026-12-09, Hans: withdrawn) No density-mask control curve or log line under `automsk=nu`:
    the FSC is corrected in the `automsk` mask only.
13. Record only the mask convention in `sphere_pcg_v3`. The single field `fsc_mask` is
    `none` for a direct spherical measurement, otherwise the specified `automsk` value
    (`density` or `nu`). Legacy v1/v2 records imply `none`. A scorer guard is an outcome of
    the chosen measurement and is logged as such. At local staging and distributed continuation,
    match the recorded convention to the requested one before reusing either the FSC or its NU
    handoff. Stage the verified NU envelope independently so the iteration after bootstrap can
    use it. A fresh startup explicitly accepts its direct spherical seed. Include `envfsc`
    alongside `automsk` in the reference settings digest.
14. (2026-12-09, Hans) The nu mask may give the core a coarser corrected FSC than the density mask
    or a separate refinement run without `envfsc`. That is an accepted outcome: the nu-masked curve is used as it
    comes out, with the consequences for the ML prior, the NU bank, the matching low-pass and
    the reported resolution (decision 3). No gate, stop or verdict in this plan treats a coarser
    nu-masked crossing as a failure. The only intervention is the existing unmasked-finer guard of
    `phase_rand_fsc` (decision 2), which reports the unmasked spherical curve when that curve
    crosses finer.

Defaults taken without a question:
- The spherical startup child explicitly sets `envfsc=no` when setting `automsk=no`.
  Class-average references (`oritype /= 'ptcl3D'`) also use their direct FSC.
- The key appears in the UI of `refine3D`, `refine3D_auto`/`refine3D_local` (the
  `simple_ui_refine3D` programs), `refine3D_states`, `classify3D_refs`, `solve3D` and
  `reconstruct3D`, in the advanced mask group.
- solve3D forwards `envfsc` to a stage only when the stage's `cfg%automsk /= 'no'`, and records it
  in both manifest key lists.
- `FSC MODE` text: `support=sphere; corrected in <density|nu> mask (<source>), onset <k>,
  <outcome>`.

## 4. Not in this plan

- Noise substitution through the estimator (particle-level phase draws before PCG).
- Any change to PCG supports, the NU competition, the cutoff taper, displays or B-fit envelopes.
- `reconstruct3D_wave` (sphere or `mskfile` only, `automsk=no`), the stream pipeline (Joe), 2D.
- The particle-phase substitution harness of 2026-12-05 lived in a scratch tree. Rebuilding it in
  the repository is a separate plan. Phase 4 reports its absence instead.
- Making `envfsc=yes` a default.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 Baseline | measurement | builds, fast gate, repeated fixtures, cost of `phase_rand_fsc` (R1: on a synthetic pair at production box sizes; the production crossing gap is the maintainer's benchmark) |
| 1 Key and plumbing | settings and provenance | fast gate (`cli_chain`), startup, standalone validation and stage forwarding |
| 2 Iteration corrected FSC | iteration measurement | direct and masked FSC oracles, mode equivalence, handoff tests |
| 3 Final FSC mask and prior | final measurement and reconstruction | final record, mask source and actual prior for both halves |
| 4 Measurement | tests-only | section 6 verdicts, reported not gated items collected |
| 5 Policies, docs, report | docs | fast gate; skill edits proposed, applied only on approval |

## 6. Acceptance

**Iteration switch and finals.** For both automasks, compare `fsc_state01.bin` under
`envfsc=no` with the direct FSC of the same prior-free spherical halves. For a particle final,
hold the reduced observations, selected mask and solver settings fixed and run both values of
`envfsc`. Check the final record against the full-box half pair and the saved measurement mask.
Verify that each regularized operator receives that recorded curve, including for a NU final
whose evidence envelope differs from density support and a spherical working solve under
`automsk=no`. Compare the PCG window separately with its designated support.

**Correctness under `envfsc=yes`.**
- A new unit test in `unit_reconstruction` drives the iteration's mask selection and correction
  helper on a synthetic spherical pair and masks. The curve equals a direct `phase_rand_fsc` call
  with the same seed within 2e-6 (measured).
- Exercise the fresh density and NU bootstraps, an NU source produced from insufficient
  evidence, and a missing or corrupt recorded envelope on continuation. Check the mask voxels
  and source used for each measurement. Resume after the first NU envelope is published.
- The invariant that follows from the unmasked-finer guard holds in every high-level case: the
  reported FSC=0.143 resolution in Å is never coarser than the raw spherical one.
- Local staging and distributed continuation reuse matching mask conventions and decline
  density-to-NU, NU-to-density and direct-to-masked handoffs for a completed measurement.
  Exercise a legacy direct certificate and a masked measurement that triggers a scorer guard.
- Start a fresh refinement with `envfsc=yes` and exercise the raw startup child. Check that a
  standalone request on supported halves cannot publish an iteration correction.

**Modes equivalent.** The `cont` fixture with one partition and with `nparts=2` at one and eight
master threads: same crossings, curves within 2e-6 (measured, phase plan).

**Speed.** Added master time per state and iteration: below 2 % of `rt_solve` (guessed; replaced by
the Phase 0 measurement plus twice its spread, frozen before Phase 2).

**Calibration (Phase 4, pre-registered).**
- Data: the 1JYX fixture at 2,500 particles per half, SNR 1, 144³ at 1.3 Å, fixed poses. Five
  simulation seeds (`seed_offset` 1 to 5), recipe of
  [the 1JYX measurement](../data/pcg_1jyx_5000_fsc.tsv).
- Scored per seed: the corrected FSC=0.143 crossing with density and with nu masks, against the
  merged map's FSC=0.5 to truth in the 120 Å particle region (`compare_to_truth`).
- Verdict, frozen before the run: a mask passes when its crossing is not finer than truth by more
  than one shell on at least four of five seeds. The rule judges optimism only. A crossing
  coarser than truth, or a nu crossing coarser than the density one, passes (decision 14) and
  is recorded with its size in shells.
  - The density mask is the calibration control: if it fails, nu is not judged and the run stops.
  - Origin of the one-shell band: the five-seed phase-draw spread of 2026-12-05 (measured).
- Run a multi-iteration NU refinement on synthetic projections of a truth volume band-limited
  at a known shell, with independent half-set noise. Verify that a later iteration consumes an
  evidence-derived NU envelope. Measure the corrected crossing and the shell correlations above
  the planted cutoff across the five seeds. Report any sustained excess correlation beyond
  the two guard shells.
- Orientation errors against truth on the ≤2000-particle `cont` refinement fixture, `envfsc=no` vs
  `yes`, five seeds paired:
  - Under `automsk=density`: the median angular error must stay inside the base's five-seed
    spread (measured in Phase 0). Outside it is a finding to diagnose, not to tune.
  - Under `automsk=nu`: reported, not gated. A shift that follows a coarser nu-masked curve is
    the accepted outcome of decision 14.

**Reported, not gated.**
- PfCRT (EMPIAR-10330, the archived `nu_test` project) under `automsk=nu`, `envfsc=no` and
  `yes`, read by Hans:
  - per-iteration crossings, raw spherical (`envfsc=no`) vs corrected (`envfsc=yes`), including any
    iteration where the nu-masked curve is the coarser one;
  - NU bank size and handoff;
  - the final map.
- The agent collects the logs and the final set under `phase4/pfcrt/` of the run directory.
- R1 (2026-12-09, Hans): the PfCRT data are not on the run's machine. The run makes no run on real
  data and no step of it waits for one; PfCRT and every other real-data benchmark are the
  maintainer's, after the run. The agent writes the command lines (`automsk=nu`, `envfsc=no` and
  `yes`, and the final) and what to read in each output into the report, and collects no PfCRT logs.

## 7. Common rules and stop conditions

Rules:
1. No new parameter beyond `envfsc`.
2. No floor, tolerance or guard of `phase_rand_fsc` relaxed.
3. Fix as you go, with a file-table row before the edit.
4. The iteration switch defaults to `envfsc=no`.
5. Code comments are self-contained: none cites this plan, a decision, a section or another document.
6. `scripts/align_fortran_decls.py` on every touched `.f90`.
7. New OpenMP code is tested at 11 to 24 threads, repeated; `phase_rand_fsc` itself is called from
   a serial context only (its contract).

Stops:
- The direct iteration curve fails the same-pair check under `envfsc=no`.
- The bootstrap replay window differs from the density window computed on the same input.
- A consumer of `fsc_stateNN.bin` turns out to need the raw spherical curve.
- The density-mask calibration control fails.
- A file outside the table needs an edit.

Not a stop: a nu-masked corrected crossing coarser than the density-masked or raw one (decision 14).

The direct iteration FSC check, mode equivalence and the fast gate apply throughout.

## 8. Phases

- **Phase 0, baseline.**
  - Build Release and Debug, run the fast gate and record the machine.
  - Run twice each: the `cont` NU fixture (`automsk=density`, `automsk=nu`), `reconstruct3D` final
    on it, the 1JYX calibration case at one seed, and the `cont` orientation fixture over five
    seeds.
  - Time `phase_rand_fsc` at the production `box_crop` (one state, master thread budget).
  - At production `mskdiam`, capture a prior-free spherical pair before it is released and
    score that pair directly and in the selected envelope. Record both crossings and their gap.
    R1: no production capture; the gap comes out of the maintainer's benchmark (`envfsc=no` and
    `yes` give the two crossings). `phase_rand_fsc` is timed instead on a synthetic half-map pair and
    a soft mask at 144 (the fixture), 256 and 300 voxels (PfCRT's native box), at 8 and 24 threads,
    and the speed bound of section 6 is frozen from that.
  - Check the current `sphere_replay`, `state_support_msk`, `res0143s`, the ML prior argument,
    the `nu_envmask3D` lifecycle and `final_rec_mask_settings`.
  - Exit: the logs and two-run spreads are recorded in Progress, and the frozen numbers of section 6
    are written into it (R1: without the production capture).
- **Phase 1, key and plumbing.**
  - `envfsc` in `parameters`, parse, validation (decision 1) and the UI entries.
  - solve3D forwarding and manifest keys; `settings_identity`.
  - Exit when the fast gate, startup child and reconstruction validation cases pass.
- **Phase 2, iteration corrected FSC.**
  - In `rec3D_master_exec`: the mask selection (decision 6), the bootstrap move (decision 7) and the
    call of `phase_rand_fsc` on the spherical pair before it is released in
    `reduce_solve_state_pair`, or on the spherical base pair.
  - In `simple_halfmap_diagnostics`: a routine that installs a corrected curve into
    `halfmap_diagnostics_result` (curve, both resolutions by `get_resolution`, `FSC MODE`) and the
    v3 record (decision 13).
  - Check the mask convention at local staging and distributed continuation.
  - Exit when the unit, bootstrap, continuation and direct-FSC tests pass, the modes agree,
    the same-pair crossing invariant holds, and the bootstrap replay uses its density window.
- **Phase 3, final FSC mask.**
  - Decisions 9 to 11 in `simple_final_rec`, `simple_final_halfmaps`, `rec3D_master_exec`
    (`solve_final_pairs`, `check_final_prior_window`) and the origin readers.
  - `scripts/tools/clean_solve3D_dirs.sh` keeps `nu_envmask3D_state??.mrc`, which the final now
    reads.
  - Exit:
    - both `envfsc` values give the same final curve and ML prior on identical final inputs;
    - an `automsk=nu` final writes a record that `final_fsc_valid` accepts, with origin
      `nu_envelope` and a mask digest equal to the resampled last refinement envelope's;
    - an add-on whose bootstrap produces a different envelope still measures its final FSC
      with the saved refinement envelope, including when the stage and native boxes differ;
    - `automask3D_stateNN.mrc` is the density support;
    - `final_rec_cleanup` passes.
- **Phase 4, measurement.**
  - Section 6 calibration and orientation runs; PfCRT commands prepared and logs collected.
    R1: PfCRT commands prepared in the report, no PfCRT run and no logs; the maintainer benchmarks
    after the run.
  - Exit: verdicts recorded with their numbers; the reported-not-gated artifacts exist at the named
    path (R1: the PfCRT command lines and what to read, in the report).
- **Phase 5, policies and report.**
  - Update `automasking_policy.md`, `reconstruct3D_policy.md`, `refine3D_policy.md`,
    `solve3D_policy.md`, `final_delivery_policy.md`, `nonuniform_filtering_policy.md` and
    `docs/algorithms/` pages naming the iteration FSC.
  - Propose the skill edits (`simple-refine3d`, `simple-nonuniform-regularization`,
    `simple-main-volume`).
  - Write `envfsc_mask_corrected_fsc_report.md`.
  - Exit: fast gate passes; the report exists.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90`, `simple_parameters_phases.f90` | key, parsing, validation; decision 10 | 1, 3 |
| `src/main/ui/simple_ui_params_common.f90`, `src/main/ui/simple/simple_ui_{refine3D,heterogeneity,solve3D,reconstruct3D}.f90` | UI entries | 1 |
| `src/main/solve/simple_solve3D_controller.f90`, `simple_solve3D_manifest.f90`, `simple_solve3D_reseed_tester.f90` | stage forwarding, manifest keys, test; Phase 2 added for the callers of the spherical-curve record (the stage promotion's validity check, the tester's certificate) | 1, 2 |
| `src/main/solve/simple_solve3D_utils.f90` | added: the reconstruction children are copies of the solve3D command line with automsk stripped, so the key is stripped with it | 1 |
| `src/main/simple_refine3D_states_controller.f90`, `src/main/simple_external_reference_pose_initialization.f90` | added, if needed: the reconstruction child's command line, the key beside automsk | 1, 2 |
| `src/defs/simple_defs_fsc.f90` | added, if needed: named constants of the iteration correction | 2, 3 |
| `src/main/volume/simple_refine3D_provenance.f90` and tester | `settings_identity` | 1 |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90` | mask selection, bootstrap move, correction call, final masks | 2, 3 |
| `src/main/strategies/parallelization/simple_rec3D_service_tester.f90` | added: the existing tester of the final record and of the master's backend | 2, 3 |
| `src/main/volume/simple_halfmap_diagnostics.f90` | corrected-curve install, `sphere_pcg_v3` | 2 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90` and tester | raw startup child, local staging and distributed mask-convention checks | 1, 2 |
| `src/utils/filter/simple_fsc_tester.f90` or the `unit_reconstruction` tester that owns the new helper | unit and fallback tests | 2 |
| `src/main/commanders/test/simple_commanders_test_class.f90`, `src/main/ui/simple_test/simple_test_ui_class.f90`, `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | added, if needed: a new suite's table row and the suite help of the test UI | 2, 3, 4 |
| `src/main/simple_final_rec.f90` | final mask selection, child cline, preserve refinement envelope across add-on | 3 |
| `src/main/volume/simple_final_halfmaps.f90` | FSC mask vs support mask, origin `nu_envelope` | 3 |
| `src/main/strategies/parallelization/simple_postprocess_strategy.f90`, FLEX child validation (if needed) | origin readers | 3 |
| `src/main/commanders/test/simple_commanders_test_highlevel_cont.f90` | masked FSC and NU final cases, known-cutoff synthetic refinement | 2, 3, 4 |
| `src/main/commanders/test/simple_commanders_test_highlevel_addon.f90` | distinct bootstrap and refinement envelopes in the native final | 3 |
| `scripts/tools/clean_solve3D_dirs.sh` | keep `nu_envmask3D_state??.mrc` | 3 |
| `doc/policies/3D/*.md`, `doc/policies/NU/nonuniform_filtering_policy.md`, `docs/algorithms/*.md` | living description | 5 |
| `doc/policies/test_environment_policy.md` | added, if needed: a new test suite or entry named there | 5 |
| `src/main/params/simple_parameters_tester.f90`, `src/main/solve/simple_solve3D_manifest_tester.f90` | added in Phase 1 (the testers of listed modules, which the run's fence admits with them): the key's validation and its manifest record | 1 |
| `src/main/volume/simple_halfmap_diagnostics_tester.f90` | added in Phase 2 (new, the tester of a listed module): the unit tests of the corrected-curve install, its mask selection, seed and guard, and the record's conventions; it takes the place of `simple_fsc_tester.f90` | 2 |
| this note, its report, `doc/implementation_notes/README.md` | record | all |

## Progress

(one entry per phase, written by the run)

### Phase 0, baseline (2026-12-10, dell)

**Base and machine.** Base `2e4ca33d6` ("note for Maz", 2026-12-09), the copy's HEAD with no launch
differences (`state/launch_status.txt` empty, `git status` clean). Machine dell: Oracle Linux 8.10, Intel
Core Ultra 9 285 (24 cores, 8 performance and 16 efficiency, no hyperthreading), 62 GB, no GPU; GCC 15.2.1
(gcc-toolset-15), CMake 3.26.5, Python 3.12 for the build. Load 0.07 at the start; every timed step waited
for a one-minute load of at most 2.0 and records `uptime` before and after. Evidence paths below are
relative to the run directory `~/agent_runs/envfsc/` on dell (`scratch/keep/...`, logs in `scratch/logs/`).

**Builds.** Configure line `cmake -S <src> -B <tree> -DCMAKE_BUILD_TYPE=<Release|Debug> -DBUILD_TESTS=ON
-DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF -DPython3_EXECUTABLE=/usr/bin/python3.12`, then `make -j20`,
`make install`, `scripts/run_fast_gate.sh <tree>`. Each source tree got `~/src/SIMPLE/.deps/` (the Linux
OpenBLAS 0.3.34 and gtk) before its first configure; the copy's own `.deps/` held only the Mac's builds.

| Tree | Build | Fast gate |
| --- | --- | --- |
| base export (`git archive 2e4ca33d6`), Release, `scratch/keep/build_base` | 98 s | 15/15, 14.2 s |
| run tree Release, `repo/build` | 92 s | 15/15, 14.2 s |
| run tree Debug, `repo/build_debug` | 44 s | 15/15, 40.3 s |

The only build warnings are the linker's executable-stack notes. The base install is frozen in
`scratch/keep/frozen/phase0_base` (binaries with SHA256 sums); every base run below ran from it. The exports
print an empty git commit line (no `.git`). Build logs: `scratch/keep/build_base.buildlog.*` and
`scratch/logs/builds/repo_build*.buildlog.*`; after this entry was written the fast gate on
`repo/build` passed again, 15/15 (`scratch/logs/phase0_final_gate.log`).

**Files changed.** This plan only: ruling R1 recorded (sections 1, 5, 6 and 8) and this entry.

**Code check at `2e4ca33d6`** (line numbers of that commit; routine names are the anchor).

- `sphere_replay` (`rec3D_master_exec`, `simple_rec3D_exec.f90`): true for a particle refinement iteration
  (`iteration_fsc`: `ptcl3D`, a refinement or `sphere_fsc`, not a final) whose base solve is on a density or
  explicit window (887). The base reduction is then solved twice (`reduce_solve_state_pair`, 1877-1889): first
  on the `msk_crop` sphere, `take_spherical_half` (2012) copies each half out, reinstalls
  `state_support_msk` and projects the kept right-hand side, `calculate_rec_state_diagnostics` measures the
  spherical pair (1882), `sphere_avg` keeps its average and both spherical halves are killed (1886-1887);
  then the cold solve on the density window. Without a density window (bootstrap, `automsk=no`) the base pair
  is itself spherical and its diagnostics run at 926. The spherical pair's FSC and cFAR are timed inside
  `rt_solve(1)` (the `t_pair` interval 1876-1891): Phase 2 must time the correction apart from it.
- `state_support_msk`: built by `build_rec_state_support` (880) from `read_support_source` (the lag-one
  `_sphere` average, else the prior-free pair, else the reference) with `automask3D` at `envmsklp`,
  installed by `set_rec_solve_support` and `take_spherical_half`, written as `automask3D_stateNN.mrc` (990).
  Finding (a) confirmed: with `ml_reg=yes` and no window yet (bootstrap), the window of the regularized
  replay is built from the current prior-free average (`merged`, spherical) at 983, after `fsc_stateNN.bin`
  is written (944). With `ml_reg=no` a density bootstrap builds no window in the master; the NU step builds
  the cutoff envelope from the spherical pair and writes it under the same name ("from spherical bootstrap
  density", `prepare_nu_reference_envelope`).
- `res0143s`: the diagnostics' FSC=0.143 resolution (930); it caps the NU bank and is the auxiliary
  member's resolution (`nonuniform_filter_state(..., res0143s(state), ...)`, 1069), and goes to the particles'
  `res` field (1140-1153).
- The ML prior argument: an iteration passes `fsc` (the diagnostics' curve) to the regularized replay (1013 ->
  `prepare_regularized_half_job` -> `set_ml_prior`, 2257); a final passes `merge(fsc, fsc_base,
  l_final_prior_c)` (1011) and `check_final_prior_window` (2274) stops if the corrected curve would reach a
  pair on another window than `M`.
- `nu_envmask3D_stateNN.mrc`: written by the NU step of every `automsk=nu` iteration
  (`prepare_nu_reference_envelope`, `simple_nu_state_filter.f90`) from the current prior-free pair (on the
  density window, or on the sphere at a bootstrap), its source ("from half-map evidence" or "from density
  (insufficient NU evidence)") only in that log line; deleted by non-final assemblies under any other
  `automsk` (1075); kept by finals; a member of the reference set under `automsk=nu`
  (`simple_refine3D_provenance.f90`, 219 and the per-state rename 294-295); staged by `refine3D_local`
  (`simple_refine3D_strategy.f90`, 453-457). An out-of-place distributed continuation (`distr_initialize`,
  1590-1605) copies the FSC and its record and the trailing chains, not the envelope. The final reads no
  envelope today, and `scripts/tools/clean_solve3D_dirs.sh` does not keep it.
- `final_rec_mask_settings` (`simple_final_rec.f90`, 365-376) and the base's own measurements: finding (b)
  confirmed. Called without `filt_mode` by `calc_final_rec` (70) and `calc_final_rec_addon` (281), it turns
  `nu` into `density`; with a `filt_mode` other than `none` (filtered initial maps) it keeps `nu`.
  `parameters` refuses `automsk=nu` without a nonuniform `filt_mode` (`simple_parameters_phases.f90`,
  935-936); the validation has the command line, so the final's in-process `final_halfmaps=yes` (an
  `INPROCESS_KEYS` entry, not a parameter) can lift it. On the base, the particle final under `automsk=nu`
  is byte for byte the one under `automsk=density` (runs `fnu8`, `fden8` below).
- Finding (c) corrected: the record of the spherical curve (`fsc_stateNN.bin.sphere`, `sphere_pcg_v2`) is
  read through `spherical_fsc_valid` at more sites than the three named. Staging and continuation:
  `simple_refine3D_strategy.f90` 356 (`stage_refine3D_local_references`), 629 and 668
  (`ensure_spherical_startup`), 1596 (`distr_initialize`); stage promotion: `project_best_fsc05_resolution`,
  `simple_solve3D_controller.f90` 856. In-run consumers that gate on it and then use the curve:
  `simple_matcher_smpl_and_lplims.f90` 39 (matching band) and 176 (NU handoff low-pass),
  `simple_matcher_refvol_utils.f90` 391 (`require_nu`), `simple_eul_prob_tab_utils.f90` 2946 (insertion
  cone), `simple_refine3D_strategy.f90` 736 and 764 (plot, `res` fields). `simple_rec3D_service.f90` 343
  renames the record with its curve (flex_pca). Writers: the master (947, 1077) and the testers of
  `simple_refine3D_strategy`, `simple_rec3D_service` and `simple_solve3D_reseed`. `spherical_fsc_valid`
  checks only state, grid, sphere, iteration, NU handoff and the curve's digest. A v3 record that this
  function reads with its present signature leaves the in-run consumers untouched; a change of its interface
  would reach files outside the file table.
- Finding (d) confirmed: `prep_class_command_lines` (`simple_solve3D_utils.f90`, 193-195) copies the solve3D
  command line into the refinement and reconstruction children (and the `symmetrize_map` and `reproject`
  children, which keep `automsk`); `strip_refine3D_planning_keys` (263) deletes `automsk` from the
  reconstruction children (`cline_rec` 864, `cline_symrec` 668), so `envfsc=yes` left on them meets decision
  1's refusal.
- Finding (e) confirmed: `final_fsc_valid` (`simple_final_halfmaps.f90`, 664) accepts the mask origins
  `density_envelope` and `explicit` only.
- Consumers of `fsc_stateNN.bin` (an audit of every reader): none recomputes the spherical curve and compares
  it with the file, so none needs the raw spherical curve in the sense of section 7's stop. Under
  `envfsc=yes` these will follow the corrected curve, as decision 3 rules: the matching band
  (`set_bp_range3D`, `lplim_crit`), the insertion cone (FSC=0.5), the `fsc2optlp` filter of raw references and
  the even/odd band of registration (`simple_matcher_refvol_utils.f90`), the display's FSC weight
  (`write_state_display`, 1090, and standalone `postprocess`), solve3D stage promotion, the `res`/`res05`
  fields and plots, `refine3D_auto`'s startup `lp` and `lpstop`. Not reached: `fractionate_model` and
  `reconstruct3D_wave` (own writers), class-average routes and the stream (no `ptcl3D` certification).
- Decision 6's last bullet: the producer's source exists only in its log line in `simple_nu_state_filter.f90`
  (not in the file table); the consumer can name the file and its producing iteration. Noted for Phase 2.

**Measurements on the frozen base.** Each case ran twice with the same seed, one heavy job at a time, each
after the one-minute load fell to 2.0 or less. Per case under `scratch/keep/phase0/<case>/`: `case.info` (the
command, the install's digest, `uptime` before and after, wall time and peak RSS), `run.log`, `metrics.tsv`
and `snap/` (BENCH, curves, records, resolution texts and masks, copied every 1-3 s because a passing cont
gate deletes its fixture directory). The finals' volumes and stacks were deleted after `MANIFEST.sha256`
recorded their digests. Comparisons: `scratch/keep/tools/compare_runs.py` (files, non-timing metrics and the
log's result lines).

| Case | `simple_test_exec` arguments | Wall | Run 1 against run 2 |
| --- | --- | --- | --- |
| `nuh8` | `test=cont_refine3D_1jxy suite=nu_handoff nthr=8` | 50-51 s | identical: every `fsc_state01.bin`, `.sphere` record, resolution text, `automask3D`, `nu_envmask3D` and support sidecar; 100 metrics; 80 log result lines |
| `nuh1` | the same at `nthr=1` | 111-154 s | identical, as `nuh8` |
| `fden8` | `test=cont_refine3D_bench suite=final automsk=density ml_reg=yes filt_mode=nonuniform nthr=8` | 42-48 s | identical: every volume, curve, record and mask; 32 metrics; 21 log result lines |
| `fnu8` | the same with `automsk=nu` | 41-47 s | identical, and byte for byte equal to `fden8` (finding b) |
| `fden1`, `fnu1` | the two finals at `nthr=1` | 91-122 s | identical; `fnu1` equal to `fden1` |
| `orient_s1`..`s5` | `test=cont_refine3D_1jxy nthr=8 seed_offset=1..5` (suite `all`) | 5 min 42 s-6 min 5 s | identical per seed: 181 metrics, 467 log result lines, every artifact |

What differs between two runs of one case, declared now as the identity exclusions of the later phases:
`*.provenance` (they hold the run's absolute path and a digest of it), `*.eps` and `*.pdf` plots, BENCH and
`*_diagnostics.txt` (timings), the metrics rows of wall time, load, RSS and seconds, and the files of a cont
gate's last stage, which the fixture's removal can take before the snapshot does (that stage is judged by the
log's result lines, which agree). Across thread counts nothing is identical (curves differ by about 2e-4
between one and eight threads, a few mask voxels, the simulated stack itself): identity is judged at equal
threads only. Wall times are not judged here: the second one-thread runs were slower (the 1 s snapshot
loop shares the core). No base failure: every case passed its gate.

Base results kept for the later comparisons: the `nu_handoff` producers' iteration FSC crosses 0.143 at
3.28 Å and 0.5 at 3.67 Å (`FSC MODE: support=sphere`, both automasks), their local continuations at 3.12 Å;
the NU producer's envelope comes "from half-map evidence". The particle final on the A4 fixture: corrected
FSC=0.143 at shell 64 (2.925 Å), FSC=0.5 at shell 58 (3.228 Å), B -111.6 Å²; truth FSC=0.5 in the record's
mask at shell 63 (`kc_minus_kT` +1). Scored in the 120 Å sphere as `compare_to_truth` does (a scratch numpy
preview, `scratch/keep/tools/preview_truth.py`, information only), truth crosses at shell 64 (kc - kT = 0):
on this preview the base density final would pass the calibration rule; Phase 4's library test decides.

**Timing of `phase_rand_fsc`** (ruling R1 replaces the production capture). A driver on a patched export of
the base (`scratch/keep/timing/fsc_timing_driver.patch`: the module `simple_fsc_timing_tester` and its row in
the `unit_reconstruction` table, selector `suite=fsc_phase_timing`; built in its own tree, removed after the
measurement, its install frozen as `scratch/keep/frozen/phase0_timing`; never in the repository) times one
call on a synthetic half-map pair (400 Gaussian blobs of 1.5-3 voxels inside 0.3 of the box, independent
white noise per half) in a soft sphere (radius 0.32 of the box, 6-voxel cosine edge): a warm-up, then five
calls per setting, images planned at the timed team. The onset lies inside the curve at every size (shells
21, 25, 28), so the randomized branch runs (status: phase randomization). Load before: 1.74.

| Box | 8 threads (s) | 24 threads (s) |
| --- | --- | --- |
| 144 | 0.0927 ± 0.0011 (0.0912-0.0937) | 0.1112 ± 0.0043 |
| 256 | 0.6250 ± 0.0057 | 0.4638 ± 0.0074 |
| 300 | 1.0160 ± 0.0036 | 1.2656 ± 0.0145 |

At 300 the 24-thread team is slower than eight threads (the efficiency cores). The share of the fixture's
solve: the eight refinement iterations of the two `nuh8` runs (144, 8 master threads) report
`rt_solve` = base solve + ML solve = 1.642 ± 0.114 s (BENCH `REC_ASSEMBLE`); one call is 5.671 ± 0.433 % of
it over the 40 (call, iteration) pairs (`scratch/keep/tools/speed_share.py`). The guessed 2 % of section 6
does not hold for one call on this fixture.

**Frozen numbers of section 6** (written here before Phase 2; also in `scratch/keep/phase0/frozen_numbers.md`):

- Speed bound (measured): the iteration correction adds at most **6.54 %** of `rt_solve` (base solve + ML
  solve of the iteration's assembly) per state and iteration, judged on the cont fixture (144³, 1.3 Å,
  1 000 particles) at 8 master threads. It is the share above plus twice its SD (6.537 %, rounded up). With
  the base solve alone as denominator the share would be 6.616 ± 0.499 % (reported, not the bound).
  `rt_solve(1)` under `sphere_replay` contains the spherical pair's FSC and cFAR, so the correction is timed
  apart from it.
- Orientation band (measured; `automsk=density` stages of the orientation fixture, the base's five seeds,
  same-seed runs identical; per-seed values in `scratch/keep/phase0/orient_band.tsv`): stage e median
  rotation error [0.2247, 0.4450]°, stage h polar [0.7528, 0.8159]°, stage h continued [0.2825, 0.3947]°;
  the symmetric errors of stage g [0.2853, 0.3836]°, h polar [0.6075, 0.6498]°, h continued
  [0.2602, 0.3733]°. An `envfsc=yes` value of the same stage must lie inside its interval (this run's
  reading of section 6's rule: one interval per `automsk=density` stage, taken over all ten base runs).
- One-shell band (measured 2026-12-05, confirmed here): on each of the five 1JYX stacks of
  `doc/implementation_notes/data/pcg_1jyx_5000_fsc.tsv`, the five phase seeds move the corrected FSC=0.143
  crossing by at most one shell (shells 63-65; range 0 or 1 per stack, at one and two partitions).

**Exit.** Builds and fast gates: met (table above). Logs and two-run spreads: met (every case identical
between its two runs; exclusions declared). The cost of `phase_rand_fsc` at production box sizes: met by the
synthetic timing (R1). The production crossing gap: not measured, by R1 (the maintainer's benchmark).
The code check: done, with findings a, b, d and e confirmed and c corrected. The frozen numbers of section 6:
written above.

In short: the base reproduces itself exactly at a fixed thread count in every case the later phases judge,
one corrected-FSC call costs about 5.7 % of an iteration's solve on the fixture, and the five-seed orientation
spread and the one-shell band are frozen. No base failure, nothing outside the file table touched.

### Phase 1, key and plumbing (2026-12-10, dell)

**What changed.** One key, `envfsc=yes|no` (default `no`), through the whole chain in one step:

- `parameters`: the field (`character(len=3)`, `(yes|no){no}`), the derived flag `l_envfsc` (not a
  command-line key) and the binding (`add_yesno`). Validation sets `l_envfsc` and refuses `envfsc=yes`
  unless `automsk` is `density` or `nu` (decision 1: refused under `no` and `tight`). It also refuses
  `envfsc=yes` on a `reconstruct3D` that is not a refinement's reconstruction: without the in-process
  `sphere_fsc` request the reconstruction solves no spherical pair to correct (decision 10's standalone
  refusal). A worker part (`part` given) is exempt: it only accumulates, and in-process keys never reach
  job descriptions.
- UI: one shared input (`simple_ui_params_common.f90`, binary, default `no`) in the advanced mask group of
  `refine3D`, `refine3D_auto` and `refine3D_local` (their shared inputs), `refine3D_states`,
  `classify3D_refs`, `solve3D` and `reconstruct3D`.
- solve3D: a stage's command line carries `envfsc=yes` only when the run asked for it and the stage's
  `cfg%automsk` is not `no` (`set_cline_refine3D`, the controller), and loses it otherwise; the
  reconstruction children lose it with `automsk` (`strip_refine3D_planning_keys`, which every child made
  from `cline_reconstruct3D` passes through: the stage reconstructions, the symmetry reconstruction, the
  add-on's frozen accumulation and its diagnostic). `envfsc` is in both manifest key lists, so an add-on
  replays its base run's convention and refuses it on its own command line.
- Reference provenance: `settings_identity` hashes the convention when `envfsc=yes`. Under `envfsc=no` the
  digest is the base's, so existing reference sets stay valid; derivatives made under one value are not
  staged under the other. The sigma and chain handoffs do not depend on it.
- The spherical startup child (`ensure_spherical_startup`) sets `envfsc=no` where it sets `automsk=no`.
- Not edited, checked: the reconstruction children of `refine3D_states` (`initialize_state_volumes`) and of
  the external-reference pose initialization copy their parent's command line, keep its `automsk` and ask
  for the spherical pair (`sphere_fsc=yes`), so they validate as they are. Their parents default to
  `automsk=no` (`refine3D_states`, `classify3D_refs`) or `density` (`refine3D_auto`/`local`), and a parent
  with `envfsc=yes` and no mask is refused before any child runs. The flex_pca state service copies its
  caller's command line with `automsk=no` but reconstructs in process with the caller's parameters and
  never re-validates (noted for Phase 2: it is no iteration, so the correction must key on the iteration
  and the mask in force).
- The plan's file table now carries the rows marked "added" in the run's table, and a row for the two
  companion testers this phase edited (`simple_parameters_tester.f90`, `simple_solve3D_manifest_tester.f90`).

Files (18 Fortran sources and this plan): `simple_parameters.f90`, `simple_parameters_parse.f90`,
`simple_parameters_phases.f90`, `simple_parameters_tester.f90`; `simple_ui_params_common.f90`,
`simple_ui_refine3D.f90`, `simple_ui_heterogeneity.f90`, `simple_ui_solve3D.f90`,
`simple_ui_reconstruct3D.f90`; `simple_solve3D_controller.f90`, `simple_solve3D_utils.f90`,
`simple_solve3D_manifest.f90`, `simple_solve3D_manifest_tester.f90`, `simple_solve3D_reseed_tester.f90`;
`simple_refine3D_provenance.f90` and its tester; `simple_refine3D_strategy.f90` and its tester.

**Tests in the library** (each can fail: every check was planted once and seen to fail, then restored):

| Test (`simple_test_exec ...`) | What it asserts | Plant and what failed |
| --- | --- | --- |
| `test=unit_core suite=parameters` (`test_envfsc_validation`, forked children) | `envfsc` defaults to no; `yes` refused under `automsk=no` and `tight`, accepted under `density` and `nu`, `yess` refused; `reconstruct3D` refuses it standalone, takes it with `sphere_fsc` and on a worker part; the startup child's shape (`automsk=no`, `envfsc=no`, `sphere_fsc=startup`) validates | both refusals removed: 3 assertions |
| `test=unit_reconstruction suite=solve3d_cavgs_stage_rules` | over stages 1-8 and `automsk` no/density/nu: `envfsc` only on a masked stage, not forwarded under `envfsc=no`; a reconstruction child loses `envfsc` with `automsk` | forwarding without the mask test: 20; strip without the key: 1 |
| `test=unit_project suite=solve3d_manifest` | `envfsc` recorded, not overridable, replayed with its mask; not replayed when the base run did not give it | `envfsc` removed from the replay keys: 1 |
| `test=unit_reconstruction suite=refine3d_provenance` (`test_envfsc_settings`) | derivatives made under `envfsc=no` are staged under `no` only, those made under `yes` under `yes` only; the sigma handoff does not depend on it | hash line removed: 2 |
| `test=unit_cart_align3D suite=local_staging` (`test_startup_child_envfsc`) | a forked `refine3D automsk=density envfsc=yes` on a 40-particle phantom runs `ensure_spherical_startup`: the child validates and reconstructs, and the startup FSC is the certified spherical curve | `envfsc=no` removed from the child: 2 (validation stopped the child) |

All five suites and `unit_ui` pass on the Release and Debug builds (Release: parameters 86, manifest 150,
stage rules 1273, provenance 102, local staging 103, UI 1019 assertions; the same on Debug). Logs:
`scratch/keep/phase1/units/`, `units_debug/`, the planted runs in `plantA/` and `plantB/`.
A lesson for the later phases: files restored with `cp -p` keep their old times and make rebuilds nothing;
the first rebuild after the plants installed stale objects (the gate failed on them), so the restored files
were touched and rebuilt.

**Builds and gates.** Release (`repo/build`, incremental 71 s) and Debug (`repo/build_debug`, 36 s):
fast gate 15/15 on both (`scratch/logs/builds/repo_build*.buildlog.gate`); `scripts/simple_check.py
cli_chain`: 595 accepted keys, 556 bindings, 1821 UI inputs (base 594, 555, 1815). The Phase 1 install is
frozen in `scratch/keep/frozen/phase1_run`.

**Off state against the base** (the frozen installs, same seed): `cont_refine3D_1jxy suite=nu_handoff` at one
thread is identical to the base's two runs in every compared artifact (curves, `.sphere` records,
resolution texts, masks), 100 metrics and 80 log result lines; the reference provenance's settings digest is
the base's. The orientation fixture (`cont_refine3D_1jxy nthr=8 seed_offset=1`, suite `all`), which runs the
spherical startup child three times (stages e, h and the in-place continuation), is identical to the base's
two runs of that seed: 181 metrics, 467 log result lines, every artifact but the declared exclusions
(provenance paths, plots). Logs: `scratch/keep/phase1/nuh1_p1/`, `orient_s1_p1/`, compared with
`scratch/keep/tools/compare_runs.py`.

**Decisions taken under delegation.**
- Decision 10's standalone refusal is enforced in parameter validation, keyed on `prg=reconstruct3D` without
  the in-process `sphere_fsc` and without `part`, because only validation sees the request before any
  reconstruction; the exemption of worker parts follows from in-process keys never reaching job
  descriptions.
- The settings digest takes the convention only when `envfsc=yes`, so that the off state leaves every
  existing reference set valid (decision 13 asks for the key beside `automsk`; this keeps its `no` value
  identical to the base).
- solve3D deletes the key from a stage without a mask instead of writing `envfsc=no` (sparse child command
  lines); the startup child writes `envfsc=no` explicitly, as the defaults of section 3 say.
- A solve3D run that ends before the automask stage with `automsk=density envfsc=yes` is refused at its own
  parameters: the commander turns `automsk` into `no` for such a run before `params%new`
  (`simple_commanders_solve3D.f90`, outside the file table), and decision 1 then refuses `envfsc=yes`. The
  refusal says what to change; no edit was needed.
- The startup child is tested through `ensure_spherical_startup` itself in a forked child on a small phantom
  (no helper was split off: a private helper would not link from the tester submodule with gfortran 15, and
  making one public only for its tester is against the test policy).

**Exit.** Fast gate: 15/15 on Release and Debug, `cli_chain` consistent. Startup child: `test_startup_child_envfsc`
passes and fails on its plant; the orientation fixture runs the child three times identically to the base.
Reconstruction validation cases: `test_envfsc_validation` (refusals under `automsk=no`, `tight` and for a
standalone `reconstruct3D`; acceptance for the refinement's children and worker parts) passes and fails on its
plants. Stage forwarding and the manifest keys: the stage-rule and manifest suites. The added rows are in the
plan's table.

In short: `envfsc` exists, is refused wherever there is no mask or no spherical pair to correct, reaches only
the solve3D stages that mask, and changes nothing while it is `no`; the measurement itself is Phase 2.

### Phase 2, iteration corrected FSC (2026-12-10, dell)

**What changed.** Under `envfsc=yes` a refinement iteration's spherical pair is scored by `phase_rand_fsc` in
the iteration's mask, and that curve is the iteration's curve: written, certified, handed to the ML replay
(`fsc` and `res0143s` are taken after the correction), the NU bank and handoff, the matching low-pass and the
report. Under `envfsc=no` nothing runs that did not run before.

- `simple_halfmap_diagnostics.f90`: `correct_iteration_fsc` installs the corrected curve into
  `halfmap_diagnostics_result` (curve, both resolutions by `get_resolution` with the Nyquist clamp, `FSC MODE`
  in the text of section 3's defaults) and keeps the direct crossing beside it; cFAR stays the pair's. Under
  `automsk=nu` without an envelope it logs that and leaves the direct curve. Seed `FSC_PHASE_SEED + which_iter`
  (decision 8). The record is `sphere_pcg_v3` with one field `mask` (`none|density|nu`, decision 13); the
  reader takes v3, the v2 namelist and the v1 line (both `none`) and refuses an unknown mask;
  `spherical_fsc_valid` returns the recorded mask. `iteration_fsc_convention` (the convention a run asks for)
  and `fsc_conventions_match` (exact match; a run's own startup also takes its direct seed).
- `simple_rec3D_exec.f90` (`rec3D_master_exec`), decision 6: the correction runs on an iteration FSC that is
  not a startup seed, under `envfsc=yes` and `automsk=density|nu`.
  - With a reference (`sphere_replay`) the pair of `take_spherical_half` is corrected inside
    `reduce_solve_state_pair` before it is released; under density the mask is `state_support_msk`, the
    window of the base solve.
  - At a bootstrap (no reference) the prior-free pair is the spherical pair. Decision 7: under `ml_reg=yes`
    the replay window is built from its average before the FSC (`bootstrap_replay_window`, the routine the
    replay used after the FSC before) and is the density FSC mask; under `ml_reg=no` the density envelope of
    the pair is built for the FSC alone. The build moved only when correcting, so `envfsc=no` keeps its order
    and its log.
  - Under nu, `iteration_nu_envelope` reads this state's `nu_envmask3D_stateNN.mrc` before the NU step
    replaces it: from the reference set of `vol<state>` when the record lists it, or beside a record-less
    start volume where refine3D_local staged it, through `read_and_crop`. A record that does not validate (a
    changed or missing constituent) stops the run: "reference integrity failure of <vol>". No envelope (a
    fresh start, a legacy start volume): the direct curve, logged. The `FSC MODE` source names the file, the
    volume whose record holds it and the file's digest.
  - Output diagnostics add `fsc_mask`, `direct_fsc0143_A`, `reported_fsc0143_A` and
    `fsc_mask_correction_seconds` when correcting; BENCH `REC_ASSEMBLE` reports `fsc mask correction` when it
    ran, timed apart from the solves and the FSC phase.
- `simple_refine3D_strategy.f90`, decision 13: local staging reuses a saved curve only on this run's
  convention (else it is declined and logged); under `envfsc=yes automsk=nu` it stages the verified envelope
  on its own (from the reference set of any state, as state 1's file), so the iteration after a bootstrap
  measures in it, and removes an unverified one; `ensure_spherical_startup` takes a recorded curve on the
  run's convention or its own direct seed; a distributed continuation carries a `.sphere` record only on the
  run's convention.
- Every writer of the record passes the mask (`certify_spherical_fsc` in the master and the three testers
  that certify).

Files (11 and this plan): `simple_halfmap_diagnostics.f90` and its new tester
`simple_halfmap_diagnostics_tester.f90`; `simple_rec3D_exec.f90`, `simple_rec3D_service_tester.f90`;
`simple_refine3D_strategy.f90` and its tester; `simple_solve3D_reseed_tester.f90` (the certificate);
`simple_commanders_test_class.f90`, `simple_test_ui_class.f90` (the new suite's row and help);
`simple_commanders_test_highlevel_cont.f90`, `simple_test_ui_highlevel.f90` (the `envfsc` suite). The file
table now names the new tester.

**Tests in the library** (each check failed once on a plant, then the plant was removed):

| Test (`simple_test_exec ...`) | What it asserts |
| --- | --- |
| `test=unit_reconstruction suite=iteration_fsc_correction` (new, 54 assertions) | density: the installed curve, both resolutions and `FSC MODE` are `phase_rand_fsc` of the pair in the window at the iteration's seed within 2e-6, cFAR and the direct crossing kept; nu takes the envelope, not the window, and keeps the direct curve without one; each iteration's seed is its own and reproduces; a solvent mask triggers the unmasked-finer guard, the direct curve is installed and recorded as the masked measurement's outcome, never coarser; v3 records of each convention, a v2 namelist and a v1 line read as `none`, an unknown mask and a changed curve invalid; the convention rules (exact match, startup takes its direct seed, masked to direct declined) |
| `test=unit_cart_align3D suite=local_staging` (`test_staging_conventions`, 116 assertions in the suite) | each of none, density, nu staged only to a run of its convention (direct to masked, masked to direct, density to nu, nu to density declined), a legacy v2 direct record, the nu envelope staged on its own from producer state 2, an unrecorded envelope removed |
| `test=lib_reconstruction suite=fractional_reconstruction` (`test_iteration_fsc_corrected`, with and without ML) | with a lagged reference: the written curve equals `phase_rand_fsc` of a separately solved spherical pair in the base solve's window (`automask3D_state01.mrc`) at seed + 3 within 2e-6, record `density`; at a bootstrap: the replay window is the density envelope of the pair solved on the sphere (equal voxels under ML) and the curve is `phase_rand_fsc` of that pair in it at seed + 4 |
| `test=cont_refine3D_1jxy suite=envfsc` (new suite, 41 checks) | see below |

The `envfsc` suite of the `cont` fixture (1000 particles, 144 at 1.3 A, refine=cont with ML and NU
filtering, eight threads; final run `scratch/keep/phase2/envfsc_t8_final/`, 123 s):
- density: `envfsc=no` reports `support=sphere` with record `none`; `envfsc=yes` reports
  `corrected in density mask (window of the base solve)`, record `density`, direct 3.284 A, reported 3.228 A;
  the same raw particle reads and base solve iterations as `envfsc=no` (BENCH);
- nu: a fresh start measures directly and publishes its envelope; the next iteration in place reports
  `corrected in nu mask (nu_envmask3D_state01.mrc recorded with recvol_state01.mrc, digest D)` with D the
  published file's; the same from an envelope the producer took from density for want of evidence
  (`nu_msk_sig=1000000`); refine3D_local from the seed declines its direct curve, stages the verified
  envelope and reports `staged with startvol_state01.mrc, digest D`;
- the reported crossing is never coarser than the direct one in each corrected iteration whose curve stays
  (density, nu next, nu fallback; refine3D_local's final replaces its curve);
- a recorded envelope rewritten with other voxels, or deleted, stops the next iteration (its own process,
  "reference integrity failure");
- distributed `continue=yes nparts=2` from each producer: density to density carries the curve;
  density to direct, density to nu, nu to density and direct to density decline it, which rebuilds the
  startup FSC from the particles;
- modes: `reconstruct3D` on fixed poses (sphere_fsc, envfsc=yes, density, iteration 1) in shared memory at
  one and eight threads and over two parts at two and eight master threads: curves within 2.4e-7 (bound
  2e-6), the same crossings.

Plants, one round (`scratch/keep/phase2/plants/`, the patch script and logs):
(a) `fsc_conventions_match` accepting a masked curve for a direct run: failed "a masked curve is declined by
a direct run" (unit and staging), "a startup declines a masked curve when direct" and
`envfsc_cont_density_direct_declined`; (b) the integrity stop replaced by "no envelope": failed
`envfsc_changed_envelope_stops`, `envfsc_missing_envelope_stops`; (c) the installed curve halved: failed the
oracle curves (unit and lib), "guard: the reported crossing is never coarser than the direct one" and
`envfsc_density_never_coarser`, `envfsc_nu_next_never_coarser`, `envfsc_nu_fallback_never_coarser`.
Two library assertions of the never-coarser rule did not fail on (c): the small fixture crosses at Nyquist
(9.14 A) before and after, so no curve can be coarser there. They were removed; the rule is held by the unit
guard test and the `cont` cases.

**A fault found by the tests.** The first integrity runs did not stop: a refine3D started as its own
process holds `vol1` with trailing blanks in `params%vols`, so the record's name was built with the blanks
and the record read as absent (legacy), and the iteration fell back to the direct curve. The in-process
cases had passed because `cmdline%set` stores a trimmed name. The anchor is now taken through `to_char()`;
the integrity cases run as their own processes, so they hold this.

**Builds and gates.** Release (`repo/build`) and Debug (`repo/build_debug`, reconfigured for the new
source): fast gate 15/15 on both, again after the last edit (`scratch/logs/builds/repo_build*.buildlog.gate`).
On the frozen Phase 2 install (`scratch/keep/frozen/phase2_run`) `test=units` passes 187 groups, 26 937
assertions. Debug:
`unit_reconstruction` 3 398, `local_staging` 116, `lib_reconstruction suite=fractional_reconstruction` 165
assertions, all passing. Logs: `scratch/keep/phase2/units/`, `units_debug/`, `green/`,
`scratch/logs/phase2_checks.log`, `scratch/logs/phase2_final.log`.

**Off state against the base** (frozen installs, same seed, `scratch/keep/tools/compare_runs.py` and the new
`bench_counts.py`):
- `cont_refine3D_1jxy suite=nu_handoff` at one thread against the base's two runs: 100 of 100 metrics and 80
  of 80 log result lines equal; every compared artifact equal but the declared exclusions (provenance paths,
  plots, the racy last stage) and the `.sphere` records, which differ only by the v3 name and
  `MASK="none"`; the reference record's settings digest is the base's. BENCH count rows (particles
  inserted, read requests, raw files read, base and ML solve iterations, ...) 160 of 160 equal.
- The orientation fixture (`nthr=8 seed_offset=1`, suite `all`, the spherical startup child three times):
  181 of 181 metrics, 467 of 467 log result lines equal; 12 `.sphere` records differ only as above; BENCH
  count rows 637 equal but one timing rate that differs between the base's own two runs.
- `fsc_state01.bin` under `envfsc=no` equals the direct FSC of the same prior-free spherical pair: the existing
  `test_iteration_fsc` oracle of `fractional_reconstruction` (automsk `no` and `density`, with and without ML
  and NU filtering; every shell within 1e-5 of a separate spherical solve) passes; under `automsk=nu` the
  `nu_handoff` identity above holds it.
Logs: `scratch/keep/phase2/nuh1_p2/`, `orient_s1_p2/`, `cmp_*.txt`, `bench_*.txt`.

**Speed.** The density correction on the `cont` fixture at eight master threads, on the frozen install at
idle load (1.45 at the start, `scratch/keep/phase2/envfsc_timing/`): 0.090 s, **4.50 %** of `rt_solve` (base
solve + ML solve, the correction timed apart from both), against the frozen bound 6.54 %. The other green runs
gave 4.45 to 5.00 % (0.089 to 0.100 s); the final run on the final build, 4.60 % at load 1.59. The
correction reads no particle: the corrected run has the same raw reads and base solve iterations as
`envfsc=no` (`cont` checks), and `envfsc=no` the base's BENCH counts.

**Decisions taken under delegation.**
- The bootstrap window is built before the FSC only when the correction runs, so `envfsc=no` keeps the base's
  order, numbers and log.
- The nu envelope is verified through the reference record of `vol<state>`; a record-less start volume
  takes the envelope staged beside it (refine3D_local's staging or its own start reconstruction); anything
  else is "no envelope", logged, direct curve. The `FSC MODE` source of a consumer names the file, the
  volume that records it and its digest; the producer's own source (evidence or density fallback) stays in the
  producer's log, because the NU state filter that knows it is outside the file table.
- The output diagnostics carry the direct and reported crossings only when correcting, so `envfsc=no` output
  is the base's.
- Staging stages the verified nu envelope on its own under `envfsc=yes automsk=nu`, whether or not the NU
  bundle is reused.
- The unit tests are a new tester of `simple_halfmap_diagnostics` (the module that owns the new routine),
  not `simple_fsc_tester.f90`.
- Mode equivalence: shared memory at one and eight threads; over two parts the local queue gives the master
  `nparts x nthr` threads (`rec3D_master_nthr`), so `nthr=1` and `4` run it at two and eight master threads
  (logged `PCG THREADS`); one master thread is not reachable over two parts. Nothing new is threaded: the
  correction is called from the master's serial code, so the 11/24-thread repeats did not apply.
- The integrity and continuation runs are their own processes (`simple_exec`, exit status and log): a refine3D
  forked from the multithreaded test process hung in the child (libgomp after fork). The distributed
  continuation is judged by its log: a declined curve makes `ensure_spherical_startup` rebuild the startup
  FSC from the particles ("STARTUP FSC: rebuilding"), a carried one does not.
- The readers of the record that read the run's own curve (solve3D's stage promotion, the plots, the
  resolution fields, the matchers' low-pass) were left as they are: decision 3 makes that curve the corrected
  one.

**Exit.** Unit (`iteration_fsc_correction`), bootstrap (lib, both ML settings), continuation (`cont`
`envfsc`: in place, staged, integrity, distributed `continue=yes`) and direct-FSC tests (the `cont` density
case and the existing `test_iteration_fsc` oracle under `envfsc=no`) pass; the modes agree (2.4e-7, same
crossings); the same-pair crossing invariant holds in every corrected `cont` iteration; the bootstrap replay
uses its density window (lib: the written `automask3D_state01.mrc` equals the envelope of the spherical pair
under ML). `envfsc=no` is the base, and the correction costs 4.50 % of the solves (bound 6.54 %).

In short: under `envfsc=yes` an iteration's FSC is measured in its mask, recorded with that mask, verified on
every handoff, and used everywhere; under `envfsc=no` nothing changed. The final's mask is Phase 3.

### Phase 3, final FSC mask (2026-12-10, dell)

**What changed.** A particle final under `automsk=nu` measures its FSC in the last refinement's nu envelope while
PCG keeps the density support, and every final's regularized pair takes the curve the final records. `envfsc` plays
no part in a final (decision 11): its command line is built from scratch and never carries the key.

- `simple_final_halfmaps.f90`: `final_measurement` holds the FSC mask M and, apart from it, the working solve's
  support (M itself, or the density envelope of the full-box average beside an nu envelope); `get_support`,
  `has_support`, `window_is_support` replace the mask accessors the master used, and the support's digest is
  logged beside M's. New origin `nu_envelope`: the record names its source (`# mask_source=` the kept file, the
  envelope it copies, the volume whose reference set recorded it and the file digest), writes `envmsklp_A=NA`, and
  `final_fsc_valid` accepts the origin only with that source. `retain_final_nu_envelopes` copies each state's
  envelope recorded in the reference set of `recvol_stateNN.mrc` to `final_nu_envmask3D_stateNN.mrc` (a damaged set
  stops the run as in the iterations; a state without one keeps nothing); `read_final_nu_envelope` brings the copy to
  the final's grid with `read_and_crop` and clips it to [0,1]; `fsc_curve_digest` digests a curve's bits.
- `simple_rec3D_exec.f90`: `solve_final_pairs` builds the support as before (`build_final_mask`) and, under
  `automsk=nu` without an explicit mask, measures in the kept envelope (else, logged, in the density envelope); the
  window and `automask3D_stateNN.mrc` are the support. The regularized pair of every final takes the recorded curve
  (decision 9), also on the sphere under `automsk=no`, where the base took the base pair's own curve;
  `check_final_prior_window` no longer selects the prior: it stops when a regularized pair's window is not its
  support and logs the window's, support's and M's digests. Every regularized half writes the digest of the curve
  its ML prior took (`ml_prior_fsc_digest=` in its diagnostics), iterations included.
- `simple_final_rec.f90`: `final_rec_mask_settings` takes `shipped`: the shipped particle final keeps `nu`
  (decision 10), the filtered initial map keeps it as before, the unfiltered carry and the class-average finals turn
  it into `density`. `calc_final_rec` keeps the envelopes before a particle final under `nu`;
  `calc_final_rec_addon` keeps them before its bootstrap map, which writes its own at the native box, and before
  the stage-box carry, which removes it. The copy stays beside the final as the input the record names.
- `simple_parameters_phases.f90` (decision 10): `automsk=nu` without NU filtering is refused, as before, except on
  a particle final's request (`final_halfmaps=yes`) and on a worker part, which only accumulates (a distributed
  final's parts never receive the in-process key).
- `scripts/tools/clean_solve3D_dirs.sh` keeps `nu_envmask3D_state??.mrc`: under `automsk=nu` it is a constituent
  of the reference set the final reads (without it the set reads as damaged).
- `simple_defs_fsc.f90`: the kept copy's file body.
- Not edited, checked: postprocess, `find_final_record`, `read_final_record`, publication and the FLEX state
  sweep's child check all reach the origin through `final_fsc_valid`; `postprocess_pdb` reads the support sidecar,
  which stays `density`. `simple_postprocess_strategy.f90` needed no edit.

Files (10 and this plan): `simple_final_halfmaps.f90`, `simple_final_rec.f90`, `simple_rec3D_exec.f90`,
`simple_parameters_phases.f90`, `simple_defs_fsc.f90`, `clean_solve3D_dirs.sh`; tests
`simple_rec3D_service_tester.f90`, `simple_commanders_test_highlevel_cont.f90`,
`simple_commanders_test_highlevel_addon.f90`, `simple_test_ui_highlevel.f90`.

**Tests in the library** (each new check failed on a plant, then the plant was removed):

| Test (`simple_test_exec ...`) | What it asserts |
| --- | --- |
| `test=lib_reconstruction suite=fractional_reconstruction`, `test_nu_final` (44 assertions; finals at one thread, stage box 32, native 64, two states) | A, `automsk=nu`: the record validates and its curves agree with independent sums; origin `nu_envelope`; M's digest is the iteration envelope resampled to the native grid; the record names the envelope's file digest; the support is not M and the working pair is on density support; both regularized halves took the recorded curve; the kept copy is the iteration's envelope. B, the same inputs with `envfsc=yes` on the stage: the same curve, ML prior digests, record and regularized halves, byte for byte. C, the same inputs, a density final: its M is A's `automask3D_stateNN.mrc` voxel for voxel, its halves took the recorded curve. On C: an ML final under `automsk=no` is on the sphere and its halves took the recorded curve; an `nu` final after that (no recorded envelope) measures in the density envelope |
| `test=cont_refine3D_1jxy suite=envfsc` (8 checks added) | the final after `refine3D_local` under `automsk=nu`, in shared memory and over two parts (the parts accumulate under unfiltered `nu`): a valid record, origin `nu_envelope`, the kept copy equals the last iteration's envelope, M is its resampling |
| `test=solve3D_addon suite=nu_final` (new sub-suite, 19 checks, 230 s at 8 threads) | solve3D under `automsk=nu` on 1000 particles, then an add-on appending 500: the base final and the add-on's final validate and measure in `nu_envelope`; the kept envelope is a refinement iteration's (case `crop`, 112 px at 2.2 A: kept at the stage box 88, while the bootstrap map's is at 112 and the carry removed it; case `native`, 64 px at 3.85 A: kept at 64 and not the bootstrap map's envelope left beside the final); the record names the kept file and its digest; M is its resampling |

Plants (`scratch/keep/phase3/plants/`, scripts and logs): (a) a stage with `envfsc` shipping its final under
density: the five `envfsc:` identity checks per state failed, and the cont `nu` final checks; (b) the density support
kept instead of the envelope: the mask digest, source, kept-copy checks; (d) M written as `automask3D`: "the support
is not the FSC mask", "its support is the density final's M"; (e) the sphere's halves on the base pair's own curve:
"automsk=no final: both regularized halves take the recorded curve"; (i) an unrecorded envelope kept: the two
fallback checks; (c) the add-on keeping the envelope after its bootstrap map:
`nu_final_crop_kept_at_the_cropped_stage_box` and `nu_final_native_kept_is_not_the_bootstrap_envelope`. Plant (i)
first ran with (b), whose copy source the fallback directory lacks, and stopped the run before its check; it was run
again alone (with (c)).

**Builds and gates.** Release (`repo/build`) and Debug (`repo/build_debug`): fast gate 15/15 on both
(`scratch/logs/phase3_gate2.log`, `scratch/logs/builds/repo_build_debug.buildlog.gate`), `final_rec_cleanup` passes
after the script's edit and `git diff --summary` shows no mode change. On the frozen Phase 3 install
(`scratch/keep/frozen/phase3_run`): `test=units` 187 groups, 26 937 assertions; `fractional_reconstruction` 209;
the cont `envfsc` suite and the add-on `nu_final` suite without a failure (133 s and 226 s). Debug:
`fractional_reconstruction` 209, `unit_reconstruction` 3 398. Logs: `scratch/keep/phase3/` (`green/`, `cont_green/`,
`addon_green/`, `units/`, `units_debug/`), `scratch/logs/phase3_checks.log`.

**Against the base** (frozen installs, same seed; `compare_runs.py` and an order-aware diff of the log's result lines):
- The particle finals of `cont_refine3D_bench suite=final` at one thread, `automsk=density` and `automsk=nu`: the
  curve, the record, M, `automask3D` and the support sidecar are the base's byte for byte, and 32 of 32 metrics. Under
  `nu` the bench's lag-one reference is made without NU filtering, so the final logs that it measures in the density
  envelope, as the base did. The other log difference is the reworded `FINAL ML PRIOR` line, whose window and mask
  digests are the base's.
- `cont_refine3D_1jxy suite=nu_handoff` at one thread and the orientation fixture (eight threads, seed offset 1):
  every artifact, metric and log result line is the base's except the `automsk=nu` stage's final (`l_nu_local`), as
  decision 9 rules: its FSC mask is the kept nu envelope (mask fraction 0.062 against the density envelope's 0.179),
  its corrected FSC=0.143 moves from 3.28 A to 3.12 A and the display's cutoff with it; the base pair's direct
  crossings (3.60/3.23 A) are unchanged. A reported file count of that stage grows by one (the kept copy).
- The prior on the sphere under `automsk=no` changes by decision 9 and reaches solve3D's default final:
  `test=solve3D_addon` (the whole gate, 49 checks) passes, union map against truth 0.9947 (floor 0.9), union FSC=0.143
  4.56 A (ceiling 5.93 A). `test=simulated_workflow suite=6vxx` at eight threads fails its final-volume floors
  (map against truth 0.60, pose error 74 deg) on the base install as on this one: all 622 result lines are identical
  but the final map's scores (map against truth 0.6045 on the base, 0.6009 here), so the stages reach the same wrong
  poses on both. That is a miss of this robustness profile at this seed and thread count, not this phase's change;
  the registered entry runs at one thread. Its final shows the size of the prior's change on that map.
Logs: `scratch/keep/phase3/fden1_p3/`, `fnu1_p3/`, `nuh1_p3/`, `orient_s1_p3/`, `addon_all_p3/`, `simwf_6vxx_p3/`,
`simwf_6vxx_base/`, `cmp_*.txt`.

**Decisions taken under delegation.**
- The envelope is kept for every particle final under `nu` (not only the add-on's), so one route serves both; the
  copy stays beside the final as the input its record names, and the cleaning script removes it with other scratch.
- Without a recorded envelope (a last reference made without NU filtering, a legacy volume) an `nu` final measures in
  the density envelope and logs it; a damaged recorded set stops the run.
- An explicit `mskfile` keeps precedence under `automsk=nu`, as it does under `density`.
- The resampled envelope is clipped to [0,1] (Fourier resampling rings past it); the record's digest is of the
  clipped mask.
- The record gains `mask_source` only under `nu_envelope`, so density and explicit records are the base's.
- The prior's evidence is a curve digest in the regularized halves' diagnostics, which the tests compare with the
  digest of `fsc_stateNN.bin`; iterations write it too.
- The two `envfsc` finals run at one thread: the final's command line carries no `nthr` below two, so the test sets
  the process's OpenMP team to one before the call.
- The add-on case is a sub-suite of `solve3D_addon` with its own small fixture; the existing gate stays as it was.
  Its two cases cover a cropped and an uncropped last stage.

**Exit.**
- Both `envfsc` values give the same final curve and ML prior on identical final inputs: finals A and B of
  `test_nu_final`, at one thread, byte for byte (curve, record, regularized halves) with equal prior digests.
- An `automsk=nu` final writes a record that `final_fsc_valid` accepts, with origin `nu_envelope` and a mask digest
  equal to the resampled last refinement envelope's: `test_nu_final` (stage box 32, native 64), the cont `nu` finals
  in shared memory and over two parts, the add-on suite.
- An add-on whose bootstrap produces a different envelope still measures its final FSC with the saved refinement
  envelope, with and without a cropped last stage: the add-on `nu_final` suite (stage box 88 against 112; 64 = 64).
- `automask3D_stateNN.mrc` is the density support: in `test_nu_final` it equals the density final's M on the same
  inputs and differs from the FSC mask; the working pair records density support and the window check holds.
- `final_rec_cleanup` passes, and the script keeps the envelope.

In short: a particle final under `automsk=nu` now measures its FSC in the last refinement's NU envelope, kept before
anything can replace it, on density support; every final's regularized pair takes the curve it records; `envfsc`
changes no final.

### Phase 4, measurement (2026-12-10, dell)

**What changed.** Test code only, so that each measurement of section 6 is a case of a library entry that writes its
numbers to `metrics.tsv`, run once per seed with `seed_offset=1..5`:
- `cont_refine3D_bench suite=calibration`: the A4 fixture (1JYX, 2,500 particles per half, SNR 1, 144 px at 1.3 A,
  the generating poses) and its lag-one spherical reference, then one iteration's reconstruction under
  `automsk=density envfsc=yes` (the base solve's window from the reference), and under `automsk=nu` one NU iteration
  that publishes its envelope followed by one measured in it with `envfsc=yes`. Per mask: the corrected FSC=0.143
  shell kc, the direct one, the mask it was measured in, and kT, the shell where the average of the spherical pair it
  was measured on crosses FSC=0.5 to the truth in the 120 A particle sphere (`compare_to_truth`); `kc - kT`.
- `cont_refine3D_bench suite=nu_planted`: the same fixture with every particle's phases random beyond shell 31, three
  `refine3D refine=cont` iterations from the generating poses under `automsk=nu envfsc=yes` (NU filtering, ML,
  euclid, lp 8 A). Per iteration: whether its NU step published its envelope from half-map evidence, whether it was
  measured in the envelope the iteration before published, its crossing; on the last corrected curve beyond the
  planted shell and two guard shells (from shell 34): mean, maximum and the longest run above 0.143.
- `cont_refine3D_1jxy` takes `automsk=` and `envfsc=` on its command line for the gate's masked stages (e, g, h and
  the in-place continuation); without them the gate is unchanged (no added metric row).
Files: `simple_commanders_test_highlevel_cont.f90`, `simple_test_ui_highlevel.f90` (suite help), and the report
(`envfsc_mask_corrected_fsc_report.md`, its section for the maintainer).

The verdicts are computed from the five `metrics.tsv` files of each case (`scratch/keep/tools/phase4_verdicts.py`),
by the rules frozen in Phase 0. All runs on the frozen Phase 4 install (`scratch/keep/frozen/phase4_run`), at eight
threads, one job at a time (`scratch/keep/tools/phase4_runs.sh`, log `scratch/logs/phase4_runs.log`; per case
`scratch/keep/phase4/<case>_s<k>/`).

**Calibration** (frozen rule: a mask passes when kc - kT <= 1 shell on at least four of five seeds; density is the
control). kT is shell 65 (2.88 A) on every seed.

| Seed | density kc (kc - kT) | density outcome | nu kc (kc - kT) | nu outcome |
| --- | --- | --- | --- | --- |
| 1 | 65 (0) | phase randomization | 65 (0) | unmasked finer (guard) |
| 2 | 66 (+1) | phase randomization | 65 (0) | unmasked finer (guard) |
| 3 | 65 (0) | phase randomization | 65 (0) | unmasked finer (guard) |
| 4 | 65 (0) | phase randomization | 65 (0) | unmasked finer (guard) |
| 5 | 65 (0) | phase randomization | 65 (0) | unmasked finer (guard) |

The density control **passes** (5 of 5 within one shell), so nu is judged: it **passes** (5 of 5). The direct
spherical crossing is shell 65 on every seed too. Each nu envelope was published from half-map evidence, and on every
seed the nu-masked corrected curve crossed coarser than the direct one, so the guard reported the direct curve (an
accepted outcome, decision 14): on this fixture the nu mask never gave a finer crossing. No crossing was coarser than
the truth.

**Known-cutoff NU refinement** (reported, not gated; planted shell 31, guard shells 32-33):

| Seed | iteration 1 / 2 / 3 crossing | iterations 2 and 3 measured in the envelope iteration 1 / 2 published from evidence | beyond the guard (from 34): mean, max, longest run above 0.143 |
| --- | --- | --- | --- |
| 1 | 34 / 34 / 34 | yes | 0.026, 0.289, 1 shell |
| 2 | 35 / 35 / 35 | yes | 0.029, 0.296, 2 shells |
| 3 | 35 / 35 / 35 | yes | 0.030, 0.314, 2 shells |
| 4 | 35 / 35 / 35 | yes | 0.028, 0.297, 2 shells |
| 5 | 35 / 35 / 35 | yes | 0.033, 0.304, 2 shells |

A later iteration consumed an evidence-derived NU envelope on every seed. The correlation extends three to four
shells past the planted cutoff, but no further: the run above 0.143 beyond the guard is the crossing itself (shells
34-35) and the mean beyond the guard is 0.03. It is already in iteration 1, measured directly, and every nu
correction of these runs was guarded (the direct curve installed): the interpolation of the reconstruction, not the
mask, carries it. No sustained excess beyond the two guard shells.

**Orientation, `automsk=density` stages under `envfsc=yes`** (frozen bands over the base's ten runs; each value
paired with the base's run of the same seed). Every run passed its gate; each made 22 density-mask corrections.
Nine of the 30 values fall outside their band: eight beyond an edge that the base run of the same seed sets, one
(seed 4, h polar symmetric) beyond the edge seed 2's base run sets:

| Stage metric (deg) | band | outside |
| --- | --- | --- |
| e median rotation | [0.2247, 0.4450] | seed 1: 0.2238 (base 0.2247) |
| h polar median rotation | [0.7528, 0.8159] | seed 2: 0.8166 (base 0.8159) |
| h continued median rotation | [0.2825, 0.3947] | seed 2: 0.3952 (base 0.3947) |
| g symmetric pose | [0.2853, 0.3836] | seed 1: 0.2839 (base 0.2853); seed 2: 0.3846 (base 0.3836) |
| h polar symmetric pose | [0.6075, 0.6498] | seed 2: 0.6513 (0.6498); seed 3: 0.6068 (0.6075); seed 4: 0.6522 (0.6492) |
| h continued symmetric pose | [0.2602, 0.3733] | seed 1: 0.2502 (base 0.2602); seed 2: 0.3743 (base 0.3733) |

By the frozen rule this is a **finding**, which section 6 says to diagnose, not tune. The diagnosis: the 30 paired
differences (`envfsc=yes` minus the base) have mean -0.0002 deg and lie in [-0.0120, +0.0052] deg, both signs,
against bands 0.04-0.22 deg wide; the values outside are those of the seeds that define the band edges (and seed 4's next to
one), moved from their base runs by at most 0.003 deg except seed 1's h continued symmetric value (-0.010, a
smaller error). The reported crossings of
the 70 stage iterations are the base's (mean change 0 to -0.009 A per seed), and the corrected curve lies above the
direct one by 0.0026-0.0029 on average below the crossing and by up to 0.02 just before it (shells 49-56): the
regularized replay's prior shrinks a little less there, which moves the poses by thousandths of a degree. No
systematic change in the orientation errors.

**Orientation, `automsk=nu` stages** (reported, not gated; `envfsc=no` and `yes` both run now, five seeds paired). All
ten runs passed their gates. Each `envfsc=yes` run made 17 nu-mask corrections (1-4 of them guarded) after the first
iteration of each of its five masked stages, which had no envelope yet. The 30 paired differences have mean -0.0007
deg, range [-0.0097, +0.0262] deg (18 smaller, 9 larger, 3 equal; the largest is seed 2's h polar median). The
corrected curves lie 0.006-0.009 above the direct ones below the crossing (the nu envelope is tighter than the density
window), the reported crossings move by at most 0.013 A on average.

Tools: `scratch/keep/tools/phase4_verdicts.py` (verdicts), `phase4_orient_diag.py` (per-iteration crossings),
`phase4_curve_diag.py` (per-iteration curves). Logs and metrics: `scratch/keep/phase4/calib_s<k>/`,
`planted_s<k>/`, `orient_env_s<k>/`, `orient_nu_{no,yes}_s<k>/`.

**Builds and gates.** Release and Debug fast gate 15/15 (`scratch/logs/phase4_gate2.log`,
`scratch/logs/builds/repo_build_debug.buildlog.gate`). The new cases assert nothing (they are measurements, their
numbers in `metrics.tsv`), so no plant applies; the `cont` gate without the new keys adds no metric row.

**Decisions taken under delegation.**
- The calibration and the known-cutoff runs are new sub-suites of `cont_refine3D_bench` (the entry that owns the A4
  fixture and the planted stack), the orientation runs the `cont_refine3D_1jxy` gate itself with its masked stages
  set from the command line, so that the `envfsc=yes` runs pair with the base's runs of Phase 0 step for step.
- Calibration's merged map is the average of the spherical pair the iteration's FSC is measured on (written beside the
  map under a density window); its ML is off and its objective `cc`, at the generating poses, so that the measurement
  depends on the observations and the mask alone.
- The nu calibration measures in the envelope one NU iteration published from the same observations (no truth
  envelope); the published source is checked (`calib_nu_envelope_from_evidence`).
- The orientation runs under `automsk=nu` set `automsk=nu` on the same stages as density (NU filtering is their
  default), `envfsc=no` and `yes` run now and paired; the base has no nu stage with pose errors.
- "Inside the band" read as Phase 0 froze it: one interval per stage over all ten base runs, each value checked
  against it, and paired with the base's run of its seed for the diagnosis.

**Exit.**
- Verdicts recorded with their numbers: calibration density control pass (5/5), nu pass (5/5); known-cutoff
  refinement reported (an evidence envelope consumed on every seed, no sustained excess beyond the guard shells);
  orientation under density a finding (9 of 30 values outside bands at the base's own edge seeds, paired differences
  -0.0002 deg on average, diagnosed above), under nu reported.
- The reported-not-gated artifacts: R1 leaves no PfCRT run; the command lines of the refinements under
  `automsk=nu` and `automsk=density` with `envfsc=no` and `yes`, with what each writes and where the two crossings,
  `FSC MODE`, the NU bank and handoff and the final record are read, are in the report's section for the maintainer
  (`envfsc_mask_corrected_fsc_report.md`).

In short: in the mask the run uses, the corrected iteration FSC is not optimistic against the truth on any seed (density
within one shell, nu at the truth's shell through the guard), a later NU iteration measures in the envelope the one
before published from evidence, the correction adds no excess beyond a planted cutoff, and the orientation errors move
by thousandths of a degree with no systematic sign.

### Phase 5, policies, docs and report (2026-12-10, dell)

**What changed.** Documents only, no source. Every document of the table's glob that names the iteration FSC or a
particle final's mask now describes `envfsc`: the corrected curve and where it comes from (the density window,
a bootstrap's own envelope, the previous iteration's verified NU envelope), the guard, cFAR left direct, the record
`sphere_pcg_v3` and the reuse of a curve only on the run's convention (staging, continuation, startup; the startup
child runs `envfsc=no`), solve3D's forwarding and manifest key, and the add-on's replay; the nu final's mask
(the kept `final_nu_envmask3D_stateNN.mrc`, origin `nu_envelope`, support `W` apart from `M`), the recorded curve
as every final's prior and its window check; the NU envelope's readers and its keeping by the clean script; the
new test suites.
- Policies (10): `doc/policies/3D/automasking_policy.md`, `final_delivery_policy.md`, `reconstruct3D_policy.md`,
  `refine3D_policy.md`, `refine3D_auto_policy.md`, `refine3D_local_policy.md`, `solve3D_policy.md`,
  `solve3D_addon_policy.md`, `doc/policies/NU/nonuniform_filtering_policy.md`,
  `doc/policies/test_environment_policy.md` (the `unit_reconstruction` sub-suite, `solve3D_addon suite=nu_final`,
  `cont_refine3D_1jxy suite=envfsc` and its `automsk=`/`envfsc=` keys, `cont_refine3D_bench` suites
  `calibration` and `nu_planted`).
- Site pages (5): `docs/algorithms/refine3d.md`, `refine3d_local.md`, `solve3d.md`, `postprocessing.md`,
  `nonuniform_filtering.md`.
- `doc/implementation_notes/README.md` (this plan's row: the report, implemented, uncommitted), and the report
  `envfsc_mask_corrected_fsc_report.md`, completed (what was learned, the changes by phase, the decisions, the
  deviations, the evidence, the maintainer's benchmark and open points, the proposed skill lines, the working
  tree, a commit message).

**Decisions taken under delegation.**
- The three policies the phase does not name but that describe the iteration FSC or the final
  (`refine3D_auto`, `refine3D_local`, `solve3D_addon`) and two more site pages (`refine3d_local`,
  `nonuniform_filtering`) were updated with the named ones; `docs/algorithms/reconstruction.md` was left, its
  sentences still true.
- In the README only this plan's row changed. Rows 47, 48 and 70 say `automsk=nu` and the NU evidence envelope
  were removed from the library, which the code (and this change) contradicts; they are listed for the maintainer
  in the report, not edited.
- The skill lines are proposed in the report (section 7) for `simple-refine3d`, `simple-main-volume` and
  `simple-nonuniform-regularization`, with two testing lessons for `simple-modern-fortran`; none is applied.

**Evidence.** Release and Debug: incremental build (nothing to compile), install, fast gate 15/15, `cli_chain`
595 accepted keys and 556 bindings, `final_rec_cleanup` passes (`scratch/logs/phase5_gate_release.log`,
`scratch/logs/phase5_gate_debug.log`, `scratch/logs/builds/repo_build{,_debug}.buildlog.gate`); on the finished
tree, report and plan included, the Release fast gate again 15/15 (`scratch/logs/phase5_gate_final.log`).
`check_docs_site.py`: 0 problems. `mkdocs` not run: the relative links of every changed document were resolved
by path, all present but the README's pre-existing `planned/motion_detector_defect_detection.md` (absent at the
base too). No job left running.

**Exit.**
- Fast gate passes: Release and Debug 15/15.
- The report exists: `doc/implementation_notes/planned/envfsc_mask_corrected_fsc_report.md`.
