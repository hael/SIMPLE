# envfsc: the mask-corrected FSC in refinement iterations and finals

Status, 2026-12-09: planned; all decisions ruled (12 withdrawn). Base: `3a2eab272` plus the uncommitted
`automsk=nu` revival (cutoff-field taper); the run pins the commit that lands it. Supersedes: none.
Depends on: the `automsk=nu` revival (validated: no; built by the maintainer, its unit and
high-level tests not yet recorded), `phase_rand_fsc` keyed draws (validated: yes,
[completed plan](../completed/fsc_phase_randomization_transfer_plan.md)).

## 1. Why

Since `3a2eab272` an iteration under `automsk=density|nu` measures its FSC on the prior-free pair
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

1. **Off state.** `envfsc=no` (default) leaves every byte the base writes unchanged:
   `fsc_stateNN.bin`, its `.sphere` record, maps, NU products, logs except the
   parameter echo. With `envfsc=no` the only new code that may run is reading the key and the
   validation in parameters.
2. **Supports unchanged.** PCG support stays as it is: density window under `automsk=density|nu`,
   sphere or `mskfile` under `automsk=no`. The nu mask is never a PCG support and never multiplies a
   map that is written or matched. A mask applied to compute the FSC touches only work copies.
3. **No extra solve.** The corrected curve is computed from the spherical pair that the iteration already
   solves (`sphere_replay` in `rec3D_master_exec`), or from the base pair when that pair is itself
   spherical. No particle is read or inserted again.
4. **One curve.** Under `envfsc=yes` the corrected curve replaces the spherical one in every
   consumer: `fsc_stateNN.bin`, the regularized replay's prior, `res0143s` (NU bank cap and
   auxiliary admission), the matching low-pass and sampling readers of the file, solve3D stage
   limits, the resolution text and the log. cFAR stays that of the spherical pair, as in the final.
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
5. (2026-12-09, Hans) Finals follow the same concept. The final's FSC mask follows `automsk`: the
   density mask under `automsk=density`, the nu envelope under `automsk=nu`, and the density mask
   under `automsk=no` (as today).
6. (2026-12-09, Hans: as proposed) Iteration mask, by `automsk` alone:
   - `automsk=density`: the window installed on this iteration's base solve (`state_support_msk`).
   - `automsk=nu`: the previous iteration's `nu_envmask3D_stateNN.mrc`. The current
     iteration's envelope does not exist yet, because the NU competition that makes it needs the
     FSC's `res0143`. The file is read before this iteration's NU step overwrites it and brought
     to (`box_crop`, `smpd_crop`) with `read_and_crop`, the reader the lag-one support source uses.
   - Fallbacks, logged with the source: nu file missing or unreadable → the installed density
     window → the density envelope of the current spherical prior-free average
     (`build_rec_density_support`). The last case covers the bootstrap.
7. (2026-12-09, Hans: as proposed) Bootstrap with `ml_reg=yes`: the regularized replay's window is today
   built from the current prior-free average after the FSC. Move that build before the FSC and use
   its result both as the FSC mask and as the replay window. It is the same routine on the same
   average, so the replay window must stay byte-identical (Phase 2 exit). With `ml_reg=no` and no
   lagged window the envelope is built for the FSC only.
8. (2026-12-09, Hans: as proposed) Phase seed per iteration: `FSC_PHASE_SEED + which_iter`. Draws
   differ between iterations and reproduce under a rerun.
9. (2026-12-09, Hans: as proposed, with decision 5) Final FSC mask: under `automsk=density` and
   `automsk=no` unchanged (`M` = density envelope of the full-box average, or `mskfile`). Under `automsk=nu`: the last iteration's
   `nu_envmask3D_stateNN.mrc`, resampled to the final grid with `read_and_crop`; density `M` as the
   logged fallback. The final keeps the density `M` as the support of its working solve. That
   splits the final's one mask into two:
   - `rec_final_stateNN_mask.mrc` and the TSV's mask digest are the FSC mask; new origin
     `nu_envelope`.
   - `automask3D_stateNN.mrc` and the `vol_msk` entry are the support window.
   - `check_final_prior_window` compares the regularized pair's window with the support mask and
     logs the FSC mask's digest beside it.
   - Readers that branch on the origin (postprocess, `postprocess_pdb`'s refusal, FLEX child
     validation) accept `nu_envelope`.
10. (2026-12-09, Hans: as proposed) How the final learns about `nu`. `final_rec_mask_settings` stops mapping
    `nu` to `density`. Parameter validation then accepts `automsk=nu` without NU filtering only in
    `reconstruct3D`, where it means density support plus the nu FSC mask. No internal key.
11. (2026-12-09, Hans: as proposed) Finals always correct, as today, whatever `envfsc` says. `envfsc`
    selects the iteration convention only.
12. (2026-12-09, Hans: withdrawn) No density-mask control curve or log line under `automsk=nu`:
    the FSC is corrected in the `automsk` mask only.
13. (2026-12-09, Hans: as proposed) The `.sphere` record goes to `sphere_pcg_v3` with two fields: `fsc_kind`
    (`raw|corrected`) and `fsc_mask` (`none|density|nu`). v1 and v2 records read as `raw`/`none`.
    `refine3D_local` stages a producer's curve only when its kind matches the consumer's
    `envfsc`. The reuse hash (`settings_identity`) adds `envfsc`.

Defaults taken without a question:
- Startup FSC (`startup_fsc`) and class-average references (`oritype /= 'ptcl3D'`) stay raw.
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
- Making `envfsc=yes` a default (common rule 4).

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 Baseline | tests-only (measurement) | builds, fast gate, entries twice, cost of `phase_rand_fsc`, production gap from final logs |
| 1 Key and plumbing | identical | fast gate (`cli_chain`), off-state byte identity on the Phase 0 cases |
| 2 Iteration corrected FSC | result-changing under `envfsc=yes`; identical under `no` | unit tests, off-state identity, mode equivalence, invariants of section 6 |
| 3 Final FSC mask | result-changing under `automsk=nu` finals; identical otherwise | unit tests, final-record validation, identity for `automsk=density` finals |
| 4 Measurement | tests-only | section 6 verdicts, reported not gated items collected |
| 5 Policies, docs, report | docs | fast gate; skill edits proposed, applied only on approval |

## 6. Acceptance

**Identity (contract 1).** At one thread with a fixed seed, `envfsc=no` reproduces the base bytes of:
- `fsc_state01.bin`, its `.sphere` record, `recvol_state01*.mrc`, the NU products and the final
  set of the high-level `cont` NU fixture under `automsk=density` and under `automsk=nu`;
- the final set of `reconstruct3D` on the same fixture.

Exclusions are declared in Phase 0 from two base runs and never added later.

The same identity holds under `envfsc=yes` with `automsk=density` for a particle final
(decision 11: finals unchanged).

**Correctness under `envfsc=yes`.**
- A new unit test in `unit_reconstruction` drives the iteration's mask selection and correction
  helper on a synthetic spherical pair and masks. The curve equals a direct `phase_rand_fsc` call
  with the same seed within 2e-6 (measured).
- The fallback order of decision 6 is exercised with each source missing in turn.
- The invariant that follows from the unmasked-finer guard holds in every high-level case: the
  reported FSC=0.143 resolution in Å is never coarser than the raw spherical one.
- The `.sphere` record carries `corrected` and the mask kind.
- `refine3D_local` declines a producer curve of the other kind.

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
  than one shell on at least four of five seeds.
  - The density mask is the calibration control: if it fails, nu is not judged and the run stops.
  - Origin of the one-shell band: the five-seed phase-draw spread of 2026-12-05 (measured).
- Orientation errors against truth on the ≤2000-particle `cont` refinement fixture, `envfsc=no` vs
  `yes`, five seeds paired: median angular error inside the base's five-seed spread (measured in
  Phase 0). Outside it is a finding to diagnose, not to tune.

**Reported, not gated.**
- PfCRT (EMPIAR-10330, the archived `nu_test` project) under `automsk=nu`, `envfsc=no` and
  `yes`, read by Hans:
  - per-iteration crossings, raw spherical (`envfsc=no`) vs corrected (`envfsc=yes`);
  - NU bank size and handoff;
  - the final map.
- The agent collects the logs and the final set under `phase4/pfcrt/` of the run directory.

## 7. Common rules and stop conditions

Rules:
1. No new parameter beyond `envfsc`.
2. No floor, tolerance or guard of `phase_rand_fsc` relaxed.
3. Fix as you go, with a file-table row before the edit.
4. No default changes before the PfCRT read.
5. Code comments are self-contained: none cites this plan, a decision, a section or another document.
6. `scripts/align_fortran_decls.py` on every touched `.f90`.
7. New OpenMP code is tested at 11 to 24 threads, repeated; `phase_rand_fsc` itself is called from
   a serial context only (its contract).

Stops:
- The off-state identity cannot be met.
- Moving the bootstrap envelope (decision 7) changes the replay window's bytes.
- A consumer of `fsc_stateNN.bin` turns out to need the raw spherical curve.
- The density-mask calibration control fails.
- A file outside the table needs an edit.

Gates no ruling may waive: off-state identity, mode equivalence, the fast gate.

## 8. Phases

- **Phase 0, baseline.**
  - Build Release and Debug, run the fast gate and record the machine.
  - Run twice each: the `cont` NU fixture (`automsk=density`, `automsk=nu`), `reconstruct3D` final
    on it, the 1JYX calibration case at one seed, and the `cont` orientation fixture over five
    seeds.
  - Time `phase_rand_fsc` at the production `box_crop` (one state, master thread budget).
  - From existing final logs (`FINAL FSC`, `log_check`), record the raw-vs-corrected gap at production
    `mskdiam`.
  - Check every premise of this note at the pinned commit: `sphere_replay`, `state_support_msk`,
    `res0143s`, the `ml` prior argument, `nu_envmask3D` lifecycle, `final_rec_mask_settings`.
  - Stop if the `automsk=nu` revival is not committed.
  - Exit: the logs and two-run spreads are recorded in Progress, and the frozen numbers of section 6
    are written into it.
- **Phase 1, key and plumbing.**
  - `envfsc` in `parameters`, parse, validation (decision 1) and the UI entries.
  - solve3D forwarding and manifest keys; `settings_identity`.
  - Exit: fast gate passes; Phase 0 cases byte-identical under `envfsc=no`.
- **Phase 2, iteration corrected FSC.**
  - In `rec3D_master_exec`: the mask selection (decision 6), the bootstrap move (decision 7) and the
    call of `phase_rand_fsc` on the spherical pair before it is released in
    `reduce_solve_state_pair`, or on the spherical base pair.
  - In `simple_halfmap_diagnostics`: a routine that installs a corrected curve into
    `halfmap_diagnostics_result` (curve, both resolutions by `get_resolution`, `FSC MODE`) and the
    v3 record (decision 13).
  - The staging check in `simple_refine3D_strategy`.
  - Exit: the unit test and fallback tests pass; off-state identity; mode equivalence; the
    never-coarser invariant on the `cont` fixture; replay-window bytes unchanged in the bootstrap
    case.
- **Phase 3, final FSC mask.**
  - Decisions 9 to 11 in `simple_final_rec`, `simple_final_halfmaps`, `rec3D_master_exec`
    (`solve_final_pairs`, `check_final_prior_window`) and the origin readers.
  - `scripts/tools/clean_solve3D_dirs.sh` keeps `nu_envmask3D_state??.mrc`, which the final now
    reads.
  - Exit:
    - `automsk=density` finals byte-identical to Phase 0;
    - an `automsk=nu` final writes a record that `final_fsc_valid` accepts, with origin
      `nu_envelope` and a mask digest equal to the resampled envelope's;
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
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90` and tester | staging kind check | 2 |
| `src/utils/filter/simple_fsc_tester.f90` or the `unit_reconstruction` tester that owns the new helper | unit and fallback tests | 2 |
| `src/main/simple_final_rec.f90` | `final_rec_mask_settings`, child cline | 3 |
| `src/main/volume/simple_final_halfmaps.f90` | FSC mask vs support mask, origin `nu_envelope` | 3 |
| `src/main/strategies/parallelization/simple_postprocess_strategy.f90`, FLEX child validation (if needed) | origin readers | 3 |
| `src/main/commanders/test/simple_commanders_test_highlevel_cont.f90` | `envfsc=yes` gates; `nu` final case | 2, 3 |
| `scripts/tools/clean_solve3D_dirs.sh` | keep `nu_envmask3D_state??.mrc` | 3 |
| `doc/policies/3D/*.md`, `doc/policies/NU/nonuniform_filtering_policy.md`, `docs/algorithms/*.md` | living description | 5 |
| this note, its report, `doc/implementation_notes/README.md` | record | all |

## Progress

(one entry per phase, written by the run)
