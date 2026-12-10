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
| 0 Baseline | measurement | builds, fast gate, repeated fixtures, cost of `phase_rand_fsc`, production crossing gap on the same spherical halves |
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
  - Check the current `sphere_replay`, `state_support_msk`, `res0143s`, the ML prior argument,
    the `nu_envmask3D` lifecycle and `final_rec_mask_settings`.
  - Exit: the logs and two-run spreads are recorded in Progress, and the frozen numbers of section 6
    are written into it.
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
  - Exit: verdicts recorded with their numbers; the reported-not-gated artifacts exist at the named
    path.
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
| `src/main/solve/simple_solve3D_controller.f90`, `simple_solve3D_manifest.f90`, `simple_solve3D_reseed_tester.f90` | stage forwarding, manifest keys, test | 1 |
| `src/main/volume/simple_refine3D_provenance.f90` and tester | `settings_identity` | 1 |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90` | mask selection, bootstrap move, correction call, final masks | 2, 3 |
| `src/main/volume/simple_halfmap_diagnostics.f90` | corrected-curve install, `sphere_pcg_v3` | 2 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90` and tester | raw startup child, local staging and distributed mask-convention checks | 1, 2 |
| `src/utils/filter/simple_fsc_tester.f90` or the `unit_reconstruction` tester that owns the new helper | unit and fallback tests | 2 |
| `src/main/simple_final_rec.f90` | final mask selection, child cline, preserve refinement envelope across add-on | 3 |
| `src/main/volume/simple_final_halfmaps.f90` | FSC mask vs support mask, origin `nu_envelope` | 3 |
| `src/main/strategies/parallelization/simple_postprocess_strategy.f90`, FLEX child validation (if needed) | origin readers | 3 |
| `src/main/commanders/test/simple_commanders_test_highlevel_cont.f90` | masked FSC and NU final cases, known-cutoff synthetic refinement | 2, 3, 4 |
| `src/main/commanders/test/simple_commanders_test_highlevel_addon.f90` | distinct bootstrap and refinement envelopes in the native final | 3 |
| `scripts/tools/clean_solve3D_dirs.sh` | keep `nu_envmask3D_state??.mrc` | 3 |
| `doc/policies/3D/*.md`, `doc/policies/NU/nonuniform_filtering_policy.md`, `docs/algorithms/*.md` | living description | 5 |
| this note, its report, `doc/implementation_notes/README.md` | record | all |

## Progress

(one entry per phase, written by the run)
