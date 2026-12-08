# Final delivery: one postprocessing policy on the unmasked half pair, the corrected FSC, a fixed output set

Status, 2026-12-08: completed through Phase 5 (the run `final_pp`, [report](final_delivery_postprocessing_report.md));
moved here by the maintainer with Phase 6 (the real set), acceptance A10 (no `relion_postprocess`) and the
real-data read of the maps still open; ruling C1 on class-average volumes (section 4) implemented the same day.
Planned 2026-12-07 at `ca3a7ff00`, read against the sources of RELION `c8a33f56` and cisTEM `455de9a1` the same
day (section 2.1), then amended after a review of its decisions against the solver, both programs' crossing rule
and the archived PfCRT table (section 2.2). The run's diff (base `53e387fb7`) was merged onto `e54de6448` on
2026-12-08: three conflicts with `63e70e8bc` (the order mask without `res05`) resolved as the union of both
removals.
Supersedes: the three-FSC report of [final_reconstruction_supports.md](../completed/final_reconstruction_supports.md) and the
final-delivery sections of [unified_postprocessing.md](../completed/unified_postprocessing.md) (frozen display mask, native bank
reuse); replaces decision 2 of [fsc_phase_randomization_transfer_plan.md](../completed/fsc_phase_randomization_transfer_plan.md)
(a fresh seed per call). Depends on: the full-box final pair (validated: yes, `f2d460dc3`), the keyed phase
randomization (validated: yes, 2026-11-25), the density envelope on small specimens (validated: no; the
maintainer reports it works on the larger ones).

Format: [how2write_agent_plans.md](../../how2s/how2write_agent_plans.md).

## 1. Why

The final step judges and filters its maps with an FSC that depends on which support the refinement happened
to use. On the archived PfCRT set (EMPIAR-10330 subset, 300³, 1.035 Å/pixel) the same particles gave FSC=0.143
at shell 41 (7.57 Å) for a wide spherical pair and 3.98 Å through the density envelope with the
phase-randomization correction ([measurements](../rejected/solvent_corrected_fsc.md)). With `automsk=no` the
final display reads the spherical curve, and at 5 Å or coarser the automatic B-factor is zero and the NU display
is skipped. RELION reports and filters with the corrected masked curve; that is where its postprocessing gain
comes from.

The two displays do not share a source: the classical one filters the shipped (possibly ML-regularized,
support-constrained) map, the NU one the prior-free average.

The final step also writes more than is read. Counted from the output inventory of section 2, one state of an
NU, order-masked, ML-regularized run leaves 17 to 19 `rec_final_*` files and 16 working files, from five solve
kinds per state (`support`, `supp_ml`, `base`, `ml`, `fullbox`). Seven of the final names have no reader in
code, and the NU products of the final pass cannot be reused by any later run.

## 2. What the code check found

Checked at `ca3a7ff00`. Routine names are the anchors; `R` is
`src/main/strategies/parallelization/simple_rec3D_exec.f90`.

1. At a particle final (`final_halfmaps=yes`) `iteration_fsc` is false in `rec3D_master_exec`, so the
   operational curve is the direct FSC of the base pair on its realized support. It feeds `set_ml_prior` of the
   regularized pair, the NU bank cap, both displays, the `res`/`res05` particle fields and `fsc_stateSS.bin`.
2. The reduced sums are saved when the base job is prepared (`final_raw_file`), before the regularized pair is
   made. `measure_final_pairs` runs after it today; nothing prevents running the full-box solve first.
3. `phase_rand_fsc` (`src/utils/filter/simple_fsc.f90`) implements Chen et al.: onset at the first shell whose
   unmasked FSC is below 0.8 (`ENVMSK_FSC_THRESH`), correction from onset + 2, the unmasked curve when there is
   no onset. It draws a fresh seed per call and writes three state-named side files that no code reads.
4. The TSV's masked column multiplies the halves by the mask (`stage_final_fsc`); `phase_rand_fsc` first
   subtracts the median of the soft rim (`zero_env_background`). Two definitions of "masked".
5. The automatic B-factor (`nu_display_bfac`, `src/main/volume/simple_vol_pproc_policy.f90`) is fitted on the
   density-windowed prior-free average without FSC weighting (`guinier` reads `spectrum('absreal')`).
6. `fsc_stateSS.bin.sphere` is deleted and not certified at a final. refine3D_local's reference staging
   (`simple_refine3D_strategy.f90`, the `spherical_fsc_valid` branch) therefore rebuilds the FSC from particles
   and takes the base-half fallback: `_nu_filt`, `_nu_locres`, `nu_envmask3D` and `order_envmask3D` written by
   a final pass have no effective reader.
7. `prep_final_rec_cline` (`src/main/simple_final_rec.f90`) asks for `filt_mode=nonuniform` at the final only
   to obtain the NU display and `_nu_locres`, and sets `native_support` under `automsk=nu|order`.
8. Readers of the working set after a final: refine3D_local (map, both half pairs, sidecar, record), refine3D_auto
   (map as the lag-one reference), solve3D_addon (map, shipped halves and FSC through the manifest), flex_pca
   (map), the state-sweep merge (out-segment `vol`, `fsc`, `vol_msk`, the record, the final TSV), the GUI (map,
   `rec_final_*_pproc` and its mirror, the FSC, the reprojections).
9. No code reads `rec_final_*_even/_odd` (the shipped halves' copies), `_raw_lp` of a particle final, the
   `_support.txt` copy, `RESOLUTION_FINAL_STATESS`, `_pproc_nu` or `_pproc_nu_mirr`. `rec_final_*_even_unfil`,
   `_fullbox_*`, `_automsk_*` and the two mask files are read only by the TSV's validation.
10. The solve support is chosen by `build_rec_state_support` (`R`): the sphere under `automsk=no`; the explicit
    `mskfile` under `automsk=no mskfile=` (`validate_rec_common` allows a `mskfile` only there); under every
    other `automsk` the envelope of the lag-one prior-free pair (`read_support_source`), or of the current base
    pair, for the regularized pair only, when no reference exists. None of them is the envelope of the
    full-box average.
11. On a cropped ML-regularized run with `automsk=density`, `calc_final_rec` first runs a reconstruction
    command of its own to get a native-box map for the lag-one support, and its workers read every particle a
    second time. `nu` and `order` do not take that route today: they build their support inside the one
    command (`build_native_final_support`). The workers count their reads (`ptcl_read_counts`, written by
    `write_rec3D_bench` under the bench flag). The raw sums do not depend on the window: the full-box replay
    solves the base job's saved sums on another window, and `take_spherical_half` installs a new window on a
    reduced operator.
12. `get_resolution` and RELION (`Postprocessing::run`, `global_resol_i`) both report the shell before the
    first one below the threshold. A curve that returns above it further out does not move the answer.
    `get_resolution` may start its scan at shell 2 or 3 when the first shells are below the threshold; RELION's
    scan starts at the origin.
13. The NU filter builds its scoring sphere from `params%mskdiam` (`setup_nu_dmats`, called by `render_nu`). In
    a state sweep the parent's state `s` is bound to a child's `recvol_state01.mrc`, and the child's final
    files and TSV carry state 1 (`run_refine3D_state_sweep` checks `final_fsc_valid(child_dir, 1, ...)`);
    standalone `postprocess` builds the final names from the caller's state number.

Items 6, 8 and 9 come from a search of the tree, spot-checked at the staging rule, the final copy list
(`publish_final_copies`), the GUI paths and the final child's filter mode. A search is not proof: Phase 0
re-derives the output list from a run directory, and Phase 2 proves every retirement with the compiler probe.
Items 10 to 13 were read at `feb5c1c9b`; the routines they name are unchanged since the base.

### 2.1 Check against RELION and cisTEM

Read on 2026-12-07 in the checkouts beside this one: RELION `c8a33f56` (`src/postprocessing.cpp`,
`src/fftw.cpp`, `src/ml_optimiser_mpi.cpp`, `src/pipeline_jobs.cpp`) and cisTEM `455de9a1`
(`src/core/resolution_statistics.cpp`, `src/core/image.cpp`, `src/programs/sharpen_map`, `calculate_fsc`,
`merge3d`). Source was read; neither program is built on this machine, so nothing was run.

| Step | RELION | cisTEM | This plan |
| --- | --- | --- | --- |
| Mask | A user mask, made by `relion_mask_create` (pipeline defaults: 15 Å low-pass, threshold 0.02, 3 pixels extension, 3 pixels soft edge); values outside [0, 1] stop the run | A sphere, or a supplied mask | SIMPLE's density envelope, which picks the threshold itself (ruling 1); RELION's range check (decision 11) |
| Corrected curve | Unmasked FSC; masked FSC; both halves' phases randomized from the first shell with unmasked FSC < 0.8, then masked; `(t - n)/(1 - n)` from onset + 2 (`Postprocessing::run`, `calculateFSCtrue`) | Analytic: `FSC/f / (1 + (1/f - 1)·abs(FSC))`, `f` the particle volume from the molecular mass over the mask volume (`CalculateParticleFSCandSSNR`) | RELION's (decision 12) |
| "Masked" | Half map times mask | Outside the mask replaced by an average value, not zero (`Image::ApplyMask`) | RELION's. `phase_rand_fsc` loses its rim-median subtraction |
| Seed | `--random_seed 0` by default: one deterministic draw; in refinement a stream keyed by seed and iteration | none needed | RELION's: one draw, constant seed (decision 13) |
| No 0.8 onset | Stops in `relion_postprocess`; uses the unmasked curve in refinement | - | The unmasked curve, RELION's refinement form (decision 14) |
| Where `n > t` | Negative in `relion_postprocess`; zero in refinement | - | Zero, RELION's refinement form |
| Guards | Unmasked crossing beyond the corrected one: back to the unmasked curve unless `--force_mask`. Randomized FSC above 0.10 at the reported shell: warning | - | RELION's (decision 14) |
| Reported resolution | The shell before the first one where the corrected curve is below 0.143; a later return above it does not count | Midpoint of the two shells around 0.143 of the particle FSC | RELION's; `get_resolution` scans the same way (decision 15) |
| Map weighting | The corrected curve | The particle FSC's SSNR (`OptimalFilterSSNR`) | RELION's (decision 15) |
| Corrected curve as refinement prior | Only with `--solvent_correct_fsc`, which needs `--solvent_mask`: the reference is masked with the same mask | Not read: its refinement's use of the particle SSNR was not followed | RELION's: only where the working solve carries the mask the curve was measured with (decisions 15 and 27) |
| Map that is sharpened | Unmasked average of the halves | Unmasked map | RELION's (decision 17) |
| Amplitudes the B-factor is fitted on | The unmasked average after FSC weighting (`sharpenMap`: weight, then `makeGuinierPlot`); the shell mean of `abs(F)` | A masked copy, unweighted (`Image::SharpenMap`) | RELION's (decision 18). SIMPLE's `guinier` averages `abs(real(F))`; the final fit uses the `abs` spectrum |
| Fit range | 10 Å to `--autob_highres`, default 0: to the last shell the weight leaves nonzero. The pipeline passes the low limit only | Whitening from 8 Å | RELION's |
| FSC weight | `sqrt(2c/(1+c))`, zero from the first shell with `c < 1e-4` | `SSNR/(1+SSNR)`, the square of that | RELION's; `fsc2cref` already cuts at `1e-4` |
| Low-pass | None by default (the weight tapers); `--low_pass` on request | Cosine edge at a user limit | RELION's: none |
| B gain | Uncapped to Nyquist | - | RELION's: uncapped |
| Sharpened maps written | Unmasked and masked (`postprocess.mrc`, `postprocess_masked.mrc`) | Unmasked | RELION's: both (decision 17) |
| Local filtering | `--locres`: the unmasked average sharpened by the global B (the automatic fit is refused there; the job's help says to take the B of the global run), filtered per window, written unmasked with a local-resolution map (`run_locres`) | none | The NU display, on the same footing: the same source, weight and global B, written unmasked and masked with its cutoff map. The local filter itself is SIMPLE's |
| FSC table | Corrected, unmasked, masked, randomized, plus two cisTEM-style columns | FSC, particle FSC, SSNRs | The first four (decision 21) |

What remains SIMPLE's after rulings 25 and 26, each a rule the code has today: the automatic density envelope
as the mask; no automatic B at a cutoff of 5 Å or coarser (RELION leaves the choice to the user and advises a
map that extends well beyond 10 Å) and no NU display without a B-factor or without a mask; no MTF division
(RELION's is optional; without a curve it too leaves the MTF in the fitted B); the NU filter's own cutoff
selection and its cap at the global cutoff; the start of `get_resolution`'s scan at shell 2 or 3 when the first
shells are below the threshold.

### 2.2 Review of 2026-12-07

A review of this plan, handed to the session by the maintainer after section 2.1 was written. Each finding was
checked before the plan was changed; the checks are items 10 to 13 of section 2 and the recomputation quoted
in A5.

| Finding | Checked in | Change |
| --- | --- | --- |
| The ML prior was switched on `automsk`. But `automsk=no mskfile=` solves on the explicit mask, which is also the measurement mask, and `density` solves on a lag-one envelope that is not the one the curve is measured with | `build_rec_state_support`, `validate_rec_common` | Decision 15: the prior follows the window installed on the operators. Decision 27: the final's support is `M` |
| "The last shell at or above 0.143" is what neither program reports; on a curve that returns above the threshold it gives a finer resolution and a finer NU bank | `get_resolution`; RELION `Postprocessing::run` | Decision 15: one crossing rule for the report, the guards and the bank cap; a twice-crossing curve in Phases 1 and 4 |
| Replay could not rebuild the NU sphere (no diameter in the TSV) nor find the set of a sweep child (the parent's state 2 is the child's state 1) | `render_nu`; `run_refine3D_state_sweep` | Decisions 21 and 22; A7 |
| Extending the preliminary command to `nu` and `order` adds a particle read on cropped ML runs, against the contract | `calc_final_rec` | Decision 27 drops the command at a particle final; A11 counts the reads |
| The band bound of A5 was taken from an unclipped direct curve, while the gate judges the clipped corrected curve | recomputed from the archived table | A5: the bound comes from a null with the same correction and clipping |
| The no-mask case had no output set, no TSV values and no rule for the NU display | decisions 14, 20 and 21 as first written | Decisions 14, 20 and 21; the stale-name check of A8 |

## 3. Contract

- **Off state.** Without `final_halfmaps=yes` none of the new code runs. Refinement iterations (their spherical
  FSC, displays and unweighted B fit), standalone `reconstruct3D`, and the class-average finals
  (`particle_final=.false.`, including their `_raw_lp`) keep their outputs byte for byte at one thread.
- **One source.** Every deliverable of a particle final is a function of the full-box prior-free pair and the
  run's settings. Standalone `postprocess` reproduces the displays from the published files.
- **One mask, one curve.** One mask per state and one corrected curve. The mask is the FSC mask, the display
  mask and, wherever the working solve has a support other than the sphere, that support (decision 27). Every
  FSC consumer of the final step reads the curve, the prior of a sphere-supported working pair excepted
  (decision 15).
- **RELION's policy.** A step that exists in `relion_postprocess` is done its way, for the classical and the
  NU display alike. What remains SIMPLE's is listed at the end of section 2.1; nothing is added to that list
  without a ruling.
- **The working set keeps its names and readers.** Its content changes in three ways only: the FSC is the
  corrected curve, the solve support of every `automsk` other than `no` is the mask `M` in place of the
  lag-one envelope, and no NU product is written.
- **Particles are read once.** The reconstruction command of a particle final (the one that carries
  `final_halfmaps=yes`) reads each active particle once, and `calc_final_rec` runs no other reconstruction
  command at a particle final (decision 27, acceptance A11). The full-box solve and the working solves replay
  the saved reduction, the frozen term of an add-on included. Raw before solved. The add-on's earlier commands
  (its bootstrap map, its residual pass, the sums at the stage box) are its own and are not counted.
- **No new command-line key.** `native_support` is retired; no in-process key is added.

## 4. Decisions and rulings

Rulings of the maintainer, 2026-12-07:

1. Final postprocessing follows RELION: the density mask only, and the phase-randomization-corrected FSC for
   everything the FSC is used for at the final step.
2. The classical and the NU postprocessed map follow one policy: the same source volume, mask, FSC, cutoff and
   B-factor.
3. The final step delivers unmasked, unsharpened, unfiltered even/odd maps (DeepEMhancer and similar tools).
4. Fewer outputs.
5. Under `automsk=nu|order` the final working solve uses the density envelope, as the iterations do. The native
   nu/order prepass, `native_support`, the frozen-support display clipping and `_automsk_window` are retired.
6. `rec_final_stateSS.mrc` is the average of the unmasked halves.
7. `rec_final_stateSS_nu_locres.mrc` holds the cutoffs that filtered `_pproc_nu`. For the final this replaces the
   ruling of 2026-12-06 that retired the display cutoff map.
8. Only the final step fits the B-factor on the FSC-weighted map. Iterations keep the unweighted fit: their
   spherical FSC does not describe the map they sharpen. As first chosen the final fit was on the mask-windowed
   weighted average; ruling 25 makes it RELION's fit on the unmasked weighted average.
9. Ruling 8 is written into the living policy and the published chapter (decision 24), not only into this plan.

Rulings of the maintainer later the same day, after the check of section 2.1 (numbered after the plan's
decisions so that no number moves):

25. Nothing fundamentally different from the standard of the field: wherever this plan differed from RELION's
    postprocessing, RELION's policy is adopted. It changed decisions 11 to 15, 17, 18, 20 and 21, which are
    written below as amended.
26. The NU display is where SIMPLE can add value, since neither RELION nor cisTEM has it, and it follows the
    same policy: the same source, mask, corrected curve, weight and B-factor, written the same way. Only the
    local filter is SIMPLE's.

Launch rulings of the maintainer, 2026-12-07 (L1 to L5, so that no decision number moves):

- L1. Decisions 10 to 24 and 27 are ruled as recommended; none is vetoed.
- L2. The run carries out Phases 0 to 5 only. Phase 6 needs the real set, which is not named yet; it is a later
  resume. Phase 0 does not ask for the set, and the stop "the real set is not available when Phase 6 starts"
  does not apply to this run. The report written at Phase 5's exit names Phase 6 as open.
- L3. No `relion_postprocess` is supplied: A10 stays open and is not waived. Phase 0 does not ask for one;
  Phase 4 exits without A10, so the B bound for the real set is not frozen; the report names A10 as open. The
  run builds no RELION.
- L4. The skill edits of Phase 5 are approved: the run makes them in the skills of the file table, not as
  proposals.
- L5. The run's base is `53e387fb7`, which holds `ce3643e35` and `b98758c5d` and is checked against
  section 2 as of `feb5c1c9b`. The three files of the sync paragraph (section 8) are frozen for the run: it
  does not rebase, and a later edit of them in the checkout is merged by the maintainer after review. Phase 0
  re-checks items 6 and 9 of section 2 at this base.

Ruling of the maintainer after the run, 2026-12-08:

- C1. Class-average volumes are not postprocessed: no FSC weighting, no B-factor, no masked or NU display. They
  get a simple filtering operation. This answers deviation 1 of the report: standalone `postprocess` keeps the
  base's classical route for a class-average final's map only where it is not recognised as one (deviation 1).
  Implemented on 2026-12-08 after the run: `solve3D_cavgs` and `refine3D_states_cavgs` refine with
  `postprocess=no`; a class-average stage keeps `_stageNN_lp` (the state map low-passed at the stage's limit);
  standalone `postprocess` on a class-average volume (the project's `vol_cavg`, or a `volN` naming that file)
  writes only `<volume>_lp`, at `lp=` or its FSC=0.143 resolution (`lowpass_class_average`); the GUI's final view
  falls back to the final's `_raw_lp`. The low-pass routine moved to `simple_vol_pproc_policy`
  (`write_lowpass_volume`). Living description: section 8a of the policy.

Decisions of the plan, 2026-12-07; the maintainer may veto any before launch:

10. **Source.** `E`, `O`: the full-box pair (identity window, final cold-solve budget and tolerance, as today);
    `A = (E + O)/2`.
11. **Mask `M`.** `automask3D(params, A, .false., lp_override=params%envmsklp)`: the conservative density
    envelope (`envmsklp`, default 20 Å; dilation at least 7.5 Å; cosine edge `edge`, default 6 pixels), always
    built from `A`. The working solve takes its support from it (decision 27), never the other way round.
    It is the kind of mask `relion_mask_create` makes, with
    the threshold chosen automatically. With an explicit `mskfile` (focused refinement) `M` is that file; a
    value outside [0, 1] by more than 1e-6 stops the run (RELION's check), and so does an explicit mask
    without a voxel above 0.5: the no-mask fallback of decision 14 is for the automatic envelope only.
12. **Curves, RELION's.** `u`: FSC of `E`, `O`. `t`: FSC of `M·E`, `M·O`, a plain multiplication. `n`: the same
    after the phases of `E` and `O` are randomized from the onset shell on. `c`: `t` up to onset + 1, then
    `(t - n)/(1 - n)`, and 0 where `n > t`. Onset: the first shell `k >= 2` with `u < 0.8`. `phase_rand_fsc`
    loses its rim-median subtraction for every caller, so the library has one definition of "masked".
13. **One deterministic draw, RELION's default.** The seed is a constant; the keys stay as they are (even and
    odd in two families). No `random_number` call, no side file. `prg=fsc` uses the same seed.
14. **Fallbacks and guards, each logged and named in the TSV.** Crossings are read by the rule of decision 15.
    No onset before shell `n - 2`: `c = u`
    (`correction=none_no_onset`; RELION's refinement does this, its postprocess stops). No usable mask (the
    envelope cannot be built or has no voxel above 0.5): `c = u`, the working solve on the sphere (decision 27),
    the unmasked classical display only, and the no-mask set and fields of decisions 20 and 21
    (`correction=none_no_mask`). The FSC=0.143 shell of `u` beyond that of the corrected curve (the mask cuts
    signal): `c = u`, the mask still windows the masked displays (`correction=none_unmasked_finer`; RELION's
    rule without `--force_mask`). The randomized curve above 0.10 at the FSC=0.143 shell of `c` (a mask too
    tight or too featured for the correction, a binary `mskfile` for one): `c` is kept, a warning is logged and
    `mask_warning=yes` is written (RELION's rule and threshold, *literature*: the value is theirs).
15. **One crossing rule, and the consumers of `c` at a final.** The crossing of a curve at a threshold is the
    shell before the first shell below it, as `get_resolution` returns it: a curve that returns above the
    threshold further out does not move it. RELION reads its reported shell the same way (section 2, item 12).
    The global cutoff `d` is that crossing of `c` at 0.143. The same call gives the reported resolution, both
    crossings the guards of decision 14 compare, the shell at which the randomized curve is read, the 5 Å rule
    of decision 18 and the NU bank cap; no consumer scans for the last shell above the threshold.
    Consumers of `c`: `fsc_stateSS.bin` and its out-segment entry; `res` and `res05`; the FSC weight; `d`;
    the B-factor fit; the NU display's bank cap and both eligibility gates; and the ML prior of the regularized
    working pair when the window installed on its operators is `M`, voxel for voxel. That is decided on the
    operators and not from `automsk`. With decision 27 it holds for every `automsk` other than `no` and for
    `automsk=no mskfile=`; it does not hold on the sphere (`automsk=no` without a `mskfile`, and the no-mask
    fallback), where the prior keeps the base pair's own curve. RELION feeds its corrected curve to the prior
    only when the reference carries the same mask (`--solvent_correct_fsc` needs `--solvent_mask`). The master
    compares the window with `M` before it sets the prior, logs the curve it took with both digests, and stops
    if `c` would go to a pair on another window. `cfar` stays the base pair's. The base pair's direct FSC
    survives in one log line (`FINAL FSC CHECK`: both crossings and their shells), reported, not gated. The
    same line carries the FSC=0.143 crossing of cisTEM's analytic curve computed from `u` with `f` the share
    of box voxels where `M > 0.5` (RELION prints the same beside its corrected curve). It assumes solvent noise
    uniform over the box, which particle masking before insertion may break, so it is a second opinion and
    never a gate.
16. **Order in the master.** The reduction and its snapshot, the full-box solve, `M` and the curves, the base
    pair on its window (decision 27), the regularized pair with the prior of decision 15, the working set, the
    deliverables, the TSV last. The base pair no longer comes first: the raw sums do not depend on the window
    (section 2, item 11), so the reduced operators take their window after `M` exists, as
    `take_spherical_half` does for the iterations.
17. **One display recipe, RELION's.** `P`: the transform of `A` times `sqrt(2c/(1+c))` (zero from the first
    shell with `c < 1e-4`, as `fsc2cref` does) times `exp(-B s²/4)` up to Nyquist. No gain cap, no low-pass:
    the weight tapers the map. Classical: `_pproc_unmasked` is `P`, `_pproc` is `M·P` (RELION's
    `postprocess.mrc` and `postprocess_masked.mrc`; `_pproc` keeps its name, its meaning and its readers). NU:
    `Q` is `P` filtered by the NU bank of `E`, `O` capped at `d`, with the labels clamped where `M < 0.5` (the
    recipe of `render_nu`); `_pproc_nu_unmasked` is `Q`, `_pproc_nu` is `M·Q`; `_nu_locres` is the cutoff in Å
    inside the NU sphere, the clamped value in the solvent, 0 outside the sphere. RELION's own local path has
    this shape (`--locres`: the unmasked average sharpened by the global B, filtered per window, written
    unmasked with a local-resolution map). The classical and the NU display differ in one step, the filter.
18. **B-factor, RELION's `--auto_bfac`.** An explicit `bfac=` wins (`--adhoc_bfac`). Otherwise, for `d < 5` Å:
    the unweighted least-squares line through the log of the shell mean of `abs(F)` against `1/res²`, on the
    unmasked `A` after the FSC weight, over the shells from 10 Å to the last one the weight leaves nonzero;
    B is four times the slope. Otherwise 0. One fit per state, used by both displays, as RELION's local path
    takes the B of its global run. B = 0 writes the classical displays only (the rule of `0aed5928c`). The fit
    is a routine of its own in `simple_vol_pproc_policy` on the `abs` spectrum; `nu_display_bfac` and
    `guinier_bfac` (the `abs(real(F))` spectrum, the mask-windowed unweighted average) stay as they are for
    the iterations.
19. **Final working solve.** The child command line gets `automsk=density` when the refinement used `nu` or
    `order`, and `filt_mode=none` always. Its support is that of decision 27. The final pass deletes the state's
    `_nu_filt` triplet, `_nu_locres`, `nu_envmask3D` and `order_envmask3D` left by the last iteration before it
    publishes the reference set.
20. **Output set per state.**

    | Final set, `rec_final_stateSS` + | Content | Written |
    | --- | --- | --- |
    | `.mrc` | `A`: unmasked, unsharpened, unfiltered | always |
    | `_even.mrc`, `_odd.mrc` | `E`, `O` | always |
    | `_mask.mrc` | `M` | when a usable mask exists |
    | `_fsc.tsv` | the four curves and their record (decision 21) | always, last |
    | `_pproc_unmasked.mrc` | classical display, unmasked | `postprocess=yes` |
    | `_pproc.mrc` | classical display, masked | `postprocess=yes`, a usable mask |
    | `_pproc_nu.mrc`, `_pproc_nu_unmasked.mrc`, `_nu_locres.mrc` | NU display, masked and unmasked, and its cutoffs | `postprocess=yes`, a usable mask, `d` inside the band, B nonzero |
    | `_pproc_mirr.mrc`, `_pproc_nu_mirr.mrc` | mirrors of the masked displays | as today (`mirr`), where the masked display is written |

    Without a usable mask (`correction=none_no_mask`) the set is `.mrc`, `_even.mrc`, `_odd.mrc`, `_fsc.tsv`
    and, with `postprocess=yes`, `_pproc_unmasked.mrc`. There is no `_mask`, no `_pproc`, no mirror and no NU
    display: its solvent clamp needs the mask. RELION without `--mask` likewise writes its unmasked map only.
    The GUI's display path is then empty for that state.

    Every final pass removes the names of this table that it does not write, before it writes the TSV. A run
    that follows a run with other settings or another outcome in the same directory leaves exactly its own set.

    Working set, names unchanged: `recvol_stateSS.mrc`, `_even`, `_odd`, `_even_unfil`, `_odd_unfil`,
    `_support.txt`, `.provenance`, `fsc_stateSS.bin` (now `c`), `automask3D_stateSS.mrc` (now the voxels of
    `M`; absent without a usable mask, as today), the reprojection JPEG.

    Retired at a particle final: `rec_final_*_even_unfil`, `_odd_unfil`, `_fullbox_even_unfil`,
    `_fullbox_odd_unfil`, `_automsk_even_unfil`, `_automsk_odd_unfil`, `_fsc_density_mask`, `_automsk_window`,
    `_support.txt`, `_raw_lp`; `RESOLUTION_FINAL_STATESS`; `recvol_*_nu_filt` (three), `recvol_*_nu_locres`,
    `nu_envmask3D`, `order_envmask3D`. 17 to 19 final files become 12 (10 without mirrors); 16 working files
    become 9; five solve kinds become three.
21. **TSV.** Header lines `# key=value`: `state` (the state number in the producer's file names: 1 in a sweep
    child), `average_digest`, `working_map`, `working_map_digest`, `even`, `odd`, `mask`, `mask_digest`,
    `mask_origin` (`density_envelope`, `explicit` or `none`), `envmsklp_A`, `nu_mskdiam_A` (the diameter of the
    NU scoring sphere, from the final's `mskdiam`; written whether or not the NU display is), `phase_onset_shell`,
    `phase_seed`, `correction` (`phase_randomization` or one of the three `none_*` of decision 14),
    `randomized_at_crossing`, `mask_warning`, `bfac_A2`, `bfac_source`, `bfac_fit_from_A`, `bfac_fit_to_A`,
    `FSC0.500` and `FSC0.143` of `c` by the rule of decision 15 (`crossed`, `through_nyquist` or `absent`, with
    the resolution). Columns: `frequency_A^-1`, `resolution_A`, `unmasked`, `masked`,
    `randomized`, `corrected`; one row per native shell, six fields on every row. No reader of the old header
    is kept.

    A field that does not apply holds `NA`; `mask` and `mask_origin` hold `none`. Under `none_no_mask`:
    `mask=none`, `mask_origin=none`, `mask_digest=NA`, the phase fields, `randomized_at_crossing` and
    `mask_warning` `NA`, and the `masked` and `randomized` columns `NA` on every row. Under `none_no_onset` no
    phases were randomized: the phase fields, `randomized_at_crossing`, `mask_warning` and the `randomized`
    column are `NA`. Under `none_unmasked_finer` every curve was computed and every field is filled.
    `corrected` is a number on every row. `envmsklp_A` is `NA` for an explicit mask; the B fields are `NA`
    with `postprocess=no`.
22. **Standalone `postprocess`.** The final route is taken when a final TSV binds the selected volume: the TSV
    lies in the volume's directory, the files it names resolve there, and its `average_digest` or
    `working_map_digest` equals the digest of the selected volume. The state number in the final names is the
    TSV's `state`, never the caller's: in a state sweep the parent's state 2 selects a child's
    `recvol_state01.mrc`, whose set is `rec_final_state01*`. The NU sphere takes `nu_mskdiam_A`; a `mskdiam`
    on the command line is not read on this route. The route runs the recipe of decisions 17 and 18 on the
    published set and writes beside it. A `rec_final_stateSS.mrc` that no TSV binds stops with an error, since
    the file is no longer a copy of the working map. Every other input keeps today's behaviour.
23. **Class-average finals** are unchanged.
24. **Living description.** A new `doc/policies/3D/final_delivery_policy.md` (the set, the mask, the four curves,
    the display recipe, the B-factor rule with its reason for differing from the iterations, and the statement
    that the final follows RELION's postprocessing step for step, with the list of what remains SIMPLE's). The other
    policies replace their paragraphs by a pointer; `docs/algorithms/postprocessing.md` carries the user-facing
    statement, the `postprocess` help text one sentence.

Decision added on 2026-12-07 after the review of section 2.2, numbered after the rulings so that no number
moves; the maintainer may veto it like the others:

27. **The final's solve support is `M`.** At a particle final the window of the working pair is the sphere
    under `automsk=no` without a `mskfile` and in the no-mask fallback, and `M` otherwise, for the base pair
    and the regularized pair alike (`M` is the `mskfile` under `automsk=no mskfile=` and the envelope of `A`
    under every other `automsk`). The master installs `M` itself on the reduced operators, so the support, the
    FSC mask and the display mask are one array, and `automask3D_stateSS.mrc` holds the same voxels. The
    lag-one envelope, the envelope of the current base pair and the preliminary reconstruction command of
    `calc_final_rec` are not used at a particle final; class-average finals keep them (decision 23). The
    iterations take the lag-one envelope because their pair does not exist before the solve. At a final the
    full-box pair does, so ruling 5 ("the density envelope, as the iterations do") is read as the same kind of
    envelope from the current pair. If the maintainer keeps the lag-one envelope instead, the prior is the
    base pair's own curve wherever the window is not `M` (decision 15), and cropped ML runs read their
    particles twice.

Defaults taken without a question: the names `_mask.mrc`, `_even.mrc`, `_odd.mrc`; `_pproc_unmasked.mrc`,
`_pproc_nu_unmasked.mrc`; the constant `FSC_PHASE_SEED` in `src/defs/simple_defs_fsc.f90`; the log tag `FINAL FSC CHECK`; the
bench suite name `final`; mirrors left as they are, for the masked displays only.

## 5. Not in this plan

- Iterations: their FSC, their displays, their B fit, a corrected FSC inside refinement.
- The working set's names, the reference-set record, refine3D_local's staging, the add-on's manifest and
  carried sums, project I/O.
- The GUI and NICE. Found and not fixed: the GUI shows `_pproc` only, and its low-pass path
  (`recvol_stateSS_lp.mrc`) never exists after a final.
- `scripts/clean_solve3D_dirs.sh` beyond its `rec_final_*` and NU rows. Found and not fixed: it keeps no
  `solve3D_manifest.txt`, `carried_*`, `solve3D_addon_carried_*` or `rec_trail_*`, so cleaning a run directory
  removes what the next `solve3D_addon` reads. The maintainer decides.
- Detector MTF correction, local B-factors, a mirror default, the duplicate `_even`/`_even_unfil` halves of a run
  without ML regularization, the conversion of the in-process keys.

## 6. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 Baseline | tests-only (the bench suite) | builds, fast gate, the base's numbers recorded, floors frozen |
| 1 Corrected FSC in the library | result-changing for `prg=fsc` and `automask_modes` scoring only | unit suite, mutation checks, the null bound of A5 frozen |
| 2 Final working solve on density; retirements | result-changing for `nu`/`order` finals; identical working maps for `no`/`density` | byte identity where Phase 0 found determinism, probe, workflows |
| 3 The final measurement and its consumers | result-changing (the working pair on `M` and its prior, `res`, the FSC file, the TSV); identical working pair on the sphere | A2 to A5, A11, workflows |
| 4 One display policy and its replay | result-changing (both displays, B) | A6, A7, A10 on the fixture, iteration identity |
| 5 Output set, cleanup, policies | identical maps; file names and documents change | A8, cleanup check, strict docs build |
| 6 Real-data read, cost, report | measurement | A10 on the real set; the maintainer's read; the report |

## 7. Acceptance

Each number carries its origin. The floors are frozen at the end of Phase 0 and not moved afterwards.

- **A1, off-state identity.** At one thread and a fixed seed, the outputs of the last refinement iteration
  (maps, halves, FSC, `.sphere`, displays), of standalone `reconstruct3D` and of a class-average final are byte
  identical between the base build and the new build, on the cases Phase 0 found deterministic (two base runs
  each). Exclusions are declared in Phase 0 and none is added later. `test=identity` runs on the two builds.
- **A2, arithmetic.** `unmasked` and `masked` recomputed by independent shell sums from the published halves
  and mask, and `randomized` and `corrected` recomputed by the library at another thread count, agree with the
  TSV within 2e-6 on every shell (the scorer's existing same-seed tolerance, 2026-11-25 plan; *measured*
  headroom: independent FFTs reproduced the unrandomized columns within 7.7e-8 on the 48³ workflow runs and
  5.35e-8 in the review run, and the frozen APOF probe within 5.97e-8).
- **A3, determinism.** Two runs at the same thread count give byte-identical TSVs. At 1 and 8 threads the curves
  agree within 2e-6 and both crossings fall in the same shells.
- **A4, truth.** Five independent 5,000-particle 1JYX stacks at their generating poses (C1, 144³,
  1.3 Å/pixel, SNR 1, 2,500 per half; `seed_offset=1..5`). `k_c`: the FSC=0.143 shell of `c`. `k_T`: the FSC=0.5
  shell of `M·A` against the generating volume times `M`. Pass: `k_c - k_T <= 1` on 5 of 5 and
  `|k_c - k_T| <= 1` on at least 4 of 5. *Measured* on a neighbouring estimator, not this one: on this fixture
  the corrected curve of a pair solved in a 185.9 Å sphere (five cold iterations) crossed at shell 64 on three
  stacks and 65 on two, against a truth crossing at shell 65 on all five, truth scored in a common 120 Å
  region. The full-box pair and the window `M` are new here, so the first run of the new code is also the first
  measurement of this quantity; a failure is a stop, not a floor to move. Five stacks show the absence of a
  gross optimistic bias on this fixture; they do not calibrate the method.
- **A5, planted cutoff.** The same five stacks with every particle's phases replaced beyond shell 31 (6.04 Å)
  before the final. Pass: `k_c <= 33` on 5 of 5 (*measured* on PfCRT: the corrected crossing sat on the
  planted shell for five scorer seeds), and the mean of `c` over shells 34 to 71 at or below a bound `b` on
  each stack. `c` is clipped at zero (decision 12), so its mean over a band without signal is positive, and a
  bound from an unclipped curve does not apply. On the archived PfCRT substitution the mean over shells 54 to
  150 is +0.000214 for the direct density curve and +0.0037 to +0.0071 for the five corrected curves, 36 to
  53 of whose 97 shells are zero (*measured*: recomputed on 2026-12-07 from
  [the table](../data/pcg_pfcrt_substitution_fsc.tsv)). `b` therefore comes from a null that goes through the
  same correction and clipping. For each planted stack: the base build's full-box pair of Phase 0, the phases
  of both half-maps replaced independently beyond shell 33, the mask of decision 11 built from the pair's
  average, and the library routine of Phase 1; 20 substitution seeds a stack. `b` is the mean of the 100 band
  means plus three of their standard deviations (*measured* at Phase 1's exit and frozen there, before the new
  final first runs in Phase 3; the factor three is *guessed*).
- **A6, B-factor.** Three checks of RELION's fit in the tester. (a) A noise-free synthetic map with a planted
  B of -100 Å² (*guessed*, a typical value) and a unit FSC: the fit returns the planted B within 1 Å²
  (*guessed*; the spread seen in Phase 4 is recorded before the assertion is written, and a larger one is a
  stop). (b) On a noisy pair with a crossing near 3.5 Å the routine's B equals an independent replica written
  in the tester from `makeGuinierPlot` and `fitStraightLine` (shell means of `abs(F)` of the weighted unmasked
  average, shells from 10 Å to the last weighted one) within 1e-3 relative (*guessed*; float32 sums). (c)
  Negative controls on the same pair: the fit without the FSC weight and the fit stopped at `d` each differ
  from it by more than that tolerance. Separately: an iteration display's B equals the base build's bit for
  bit.
- **A7, replay.** Standalone `postprocess`, given the project and the state and nothing else, reproduces the
  display files the final wrote (`_pproc`, `_pproc_unmasked`, `_pproc_nu`, `_pproc_nu_unmasked`, `_nu_locres`)
  byte for byte at the same thread count. Three cases: the fixture's own final; a final made with a `mskdiam`
  at least 10 Å away from the one standalone `postprocess` would take by itself (*guessed*: several voxels of
  sphere radius at 1.3 Å/pixel), replayed without `mskdiam=`; and state 2 of a rebound state sweep, whose set
  is the child's `rec_final_state01*`, replayed with `state=2` and no `vol` key. Negative controls: a TSV
  whose `working_map_digest` is altered, and a TSV copied beside another state's map, are each refused.
- **A8, the set.** After a particle final the `rec_final_stateSS*` names are exactly those of decision 20 for
  the settings of the run, and none of the retired names exists. Negative control: a planted retired name
  fails the check. Stale names: a set staged with a usable mask and staged again in the same directory with
  an envelope that has no voxel above 0.5 leaves the no-mask set of decision 20 and the no-mask fields of
  decision 21, with no `_mask`, `_pproc`, `_pproc_nu`, `_pproc_nu_unmasked`, `_nu_locres` or mirror from the
  first staging. The same holds for `postprocess=yes` followed by `postprocess=no`.
- **A9, workflows.** `cont_refine3D_1jxy`, `solve3D_addon`, `flex_pca_blobs`, `multistate_workflows
  suite=states`, `automask_modes` and `simulated_workflow suite=6vxx` pass. The last is a robustness profile:
  it shows breakage, not improvement. Assertions on final names follow decision 20; whether `_pproc_nu` is
  expected in `cont_refine3D_1jxy` is derived from the delivered TSV (`d < 5` Å and B nonzero), not hard-coded.
- **A10, agreement with RELION.** `relion_postprocess --i <_even> --i2 <_odd> --mask <_mask> --auto_bfac
  --autob_lowres 10` on the delivered set of the five 1JYX stacks (Phase 4) and of the real set (Phase 6).
  The two programs draw different phases, so the comparison is by shell, not by value. Gates on every set:
  the onset shell within one of RELION's; the FSC=0.143 shell of the corrected curve within one (*measured*:
  SIMPLE's routine moved the crossing by at most one shell between seeds, 20 of 25 tied); the same guard
  outcome (masked or unmasked curve used, warning or none). B: its difference from RELION's is recorded on the
  five stacks; the bound for the real set is twice the largest of them and at least 5 Å² (*measured* in
  Phase 4 and frozen at its exit; the floor is *guessed*). The unmasked and masked columns are tabulated
  against RELION's; a difference above 0.01 beyond shell 5 is a stop for diagnosis (*guessed*; both programs
  bin shells by the nearest integer radius). No RELION is built on the development machine and its build needs
  MPI, which is absent there: the maintainer supplies the path of a `relion_postprocess` at launch. Without
  one A10 stays open and the note stays in `planned/`.
- **A11, one particle read.** At a particle final the reconstruction workers deliver each active particle
  once: the images read, summed over the final's worker records (`ptcl_read_counts`, as `write_rec3D_bench`
  writes them under the bench flag), equal the number of particles with a state above 0. Checked on
  `automsk=no`, `density`, `nu` and `order`, each after a cropped ML-regularized stage, the route with a
  preliminary reconstruction command today. Phase 0 records the base's counts on the same routes (expected
  from the code, not measured: twice on `density`, once on the others). The count is the gate; wall time is
  reported.
- **Reported, not gated.** The `FINAL FSC CHECK` line of every run (the base pair's crossing, cisTEM's analytic
  crossing); the real-space correlation inside `M` of `_pproc_unmasked` with RELION's `postprocess.mrc`; B
  before and after on the real set; the four displays of the real set from the new build beside the base's
  `_pproc` and `_pproc_nu`, for the maintainer's eye (Phase 6 names the paths); final assembly wall time and
  peak RSS, base against new, three alternating pairs. The expectation that the `nu`/`order` route gets faster
  is a hypothesis; a slowdown or a peak-RSS increase above 25 % (*guessed*) on any route is a stop for
  diagnosis, not a failure.

## 8. Common rules and stop conditions

No new parameter. No floor, tolerance or assertion relaxed. Never pass by reseeding. Fix as you go, with a file
table row before the edit. Identity at one thread; other runs at the machine's usual team, recorded. Build
incrementally in `build/`, run the fast gate and install before every exit. No commit; the maintainer commits.
A deletion is proven with `scripts/probe_entity_users.py` (skill `simple-dead-code`), not with a search.

Sync: the maintainer changed `simple_rec3D_exec.f90`, `simple_final_halfmaps.f90` and
`simple_nu_state_filter.f90` three times on 2026-12-07. Either those files are frozen for the run, or the run
rebases at a phase boundary only and repeats the previous phase's exit. Two commits already follow the base:
`ce3643e35` changes `simple_nu_state_filter.f90` and the automask test of the file table (which envelope
files a state keeps), `b98758c5d` nothing in the table. Phase 0 starts from the head the maintainer names
and re-checks items 6 and 9 of section 2 there.

Stop and report when:

- A4 or A5 fails on the new code, or the base's direct density crossing in Phase 0 is outside shells 63 to 65
  on more than one of the five stacks (*measured*: shell 64 on 5 of 5 with five cold iterations; the final's
  solve budget may move it by a shell). Outside that, the fixture is not the one the floors come from.
- The full-box halves stop matching the independent all-ones replay of the existing native fixture.
- On the sphere route the working pair solved after the full-box pair is not byte identical to Phase 2's:
  decision 16 assumes the reduction and the cold solve do not depend on that order.
- A11 fails, or a final needs a second reconstruction command to get its support.
- The compiler probe or a failing test shows a reader of a retired file or symbol that section 2 does not list.
- An edit is needed in the search strategies, the sigma2 store, project I/O, refine3D_local's staging, the
  add-on's manifest or NICE.
- The density envelope is unusable on the real set (`correction=none_no_mask`).
- A10 fails. Report both tables; do not change a shell convention, the weight or the fit to approach RELION's
  numbers without the maintainer.
- A step turns out to need a rule RELION does not have and section 2.1 does not list.
- The real set is not available when Phase 6 starts.
- A byte-identity exit fails because the base was wrong: record the defect and its evidence, keep the base's
  behaviour, and ask.

No ruling may waive: A1, A2, the optimism bound of A4 (`k_c - k_T <= 1` on 5 of 5), the fast gate, and the
real-data read before this note moves to `completed/`. A10 is the maintainer's to waive, in writing.

## 9. Phases

- **Phase 0, baseline.** Build Release (and Debug where the machine has room), run the fast gate, record
  compiler, cores and load, keep the base build. Run twice with a fixed seed: `unit_reconstruction`
  (`suite=fsc_phase_repeatability`, `rec_lattice`), `lib_reconstruction` (`suite=fractional_reconstruction`,
  `postprocess`), `unit_core suite=command_line`, and the entries of A9. Add `suite=final` to
  `test=cont_refine3D_bench` (measure-only, no assertion): it simulates the 1JYX stack of A4, optionally with
  the planted cutoff of A5, sets the generating poses, calls `calc_final_rec` and writes to `metrics.tsv` the
  crossings of `fsc_state01.bin`, the truth crossing of the delivered average inside its mask, B, the assembly
  time and the peak RSS; with `projfile=` it runs the final on an existing refined project at its stored poses.
  It reads no TSV, so it runs on both builds. Run it on the base for the five stacks of A4 and of A5, and keep
  the base's full-box pair of each planted run for the null of A5. List the
  files of one particle-final run directory per route (`no`, `no` with the fixture's own envelope as
  `mskfile`, `density`, `nu`, `order`; ML on and off) and
  compare with section 2. Record which outputs are deterministic, and the workers' particle-read counts of
  A11 on its four routes. Ask the maintainer for the real set's
  project path (PfCRT `nu_test`, and one soluble set if available) and for the path of a `relion_postprocess`
  (A10), and record its version.
  Exit: the base table (crossings, truth, B, times, read counts, file lists) is in Progress; the planted
  runs' full-box pairs are kept and the exclusions of A1 are written down; every command line was accepted
  by the UI; the bench runs on the base.
- **Phase 1, the corrected FSC in the library.** `phase_rand_fsc` takes a seed from every caller, masks by
  multiplication, returns the onset and a status, reads every crossing with `get_resolution` (decision 15),
  applies the guards of decision 14 and writes no file. The
  three side-file name functions and their constants go if the probe finds no user.
  Exit: `suite=fsc_phase_repeatability` passes with assertions for same-seed identity at 1 and 3 threads,
  different seeds differing, the masked curve equal to independent shell sums of the multiplied halves, and
  the fallbacks and guards of decision 14 (a mask over a tenth of the particle gives `none_unmasked_finer`;
  the warning is set exactly when the randomized curve at the crossing exceeds 0.10, on constructed curves);
  on a constructed corrected curve that crosses 0.143 twice (above it to shell 20, below on shells 21 to 24,
  above on 25 to 27, below from 28) the reported shell is 20, the randomized curve is read at shell 20 and the
  unmasked-finer guard compares shell 20, and a scan for the last shell above the threshold fails the check;
  a planted wrong onset and a planted rim subtraction each fail a check; the spread of the corrected crossing
  over 20 seeds on the existing fixture is in Progress (reported: it is the basis of A10's one-shell bound);
  the null of A5 is run on the kept pairs of Phase 0 and `b` is written in Progress.
- **Phase 2, the final working solve on density; retirements.** Decision 19, on the lag-one density route
  that `density` finals take today, its preliminary command on cropped ML runs included; Phase 3 replaces
  that support by `M`. Remove `native_support`,
  `build_native_final_support`, the solve kinds `support` and `supp_ml`, the `support_out` and
  `use_final_support` paths of `nonuniform_filter_state`, the `frozen_support` sidecar field with its readers
  and the hard clipping it drives, the nu/order branch of `register_state_map`, and the tests of the frozen
  window. The displays of this intermediate state come from the existing non-NU route
  (`postprocess_volume_from_files`).
  Exit: `rg` finds none of `native_support`, `build_native_final_support`, `supp_ml`, `use_final_support`,
  `support_out`, `frozen_support` in `src` and `scripts`; the probe confirms each removal; for `automsk=no`
  and `density` the working map, its four halves and the FSC file are byte identical to Phase 0 on the
  deterministic cases (display differences are recorded, not gated); after an NU run's final none of the files
  of decision 19's last sentence exists; `unit_core suite=command_line` and `check_cli_chain.py` pass; A1; A9.
- **Phase 3, the final measurement and its consumers.** Decisions 10 to 16, 21 and 27. `simple_final_halfmaps`
  owns the mask, the four curves and the staged set; the master follows the order of decision 16, installs
  the window of decision 27, drops the
  separate `automsk` pair and the text report at a final, and writes `c` to the FSC file and the particle
  fields, and to the ML prior by the rule of decision 15. At a particle final `calc_final_rec` runs one
  reconstruction command. `final_fsc_valid` reads the new record. The tests that read the TSV follow.
  Exit: A2, A3, A4, A5, A11; the native fixtures of `suite=fractional_reconstruction` pass with independent
  shell sums of the four columns; a planted mask change and a planted column swap each fail validation; the
  three window cases hold on the deterministic cases of Phase 0: under `automsk=no` without a `mskfile` the
  base pair and the regularized pair are byte identical to Phase 2's (the sphere, the base pair's own curve
  as prior); under `automsk=no mskfile=` the base pair is byte identical and the regularized pair is not (the
  same window, the prior now `c`); under `density` both pairs differ, and the logged window digest equals the
  TSV's `mask_digest`; a planted window that differs from `M` while the prior is `c` stops the master; the
  no-mask fallback, forced in the tester by an envelope without a voxel above 0.5, gives the sphere, the base
  pair's own curve as prior and `correction=none_no_mask`; A1; A9.
- **Phase 4, one display policy and its replay.** Decisions 17, 18 and 22. The recipe and RELION's fit live in
  `simple_vol_pproc_policy` (procedure-level imports of the NU filter) as routines of the final;
  `write_classical_display`, `nu_display_bfac` and `weight_nu_average` keep serving the iterations unchanged.
  The master calls the recipe with `E`, `O`, `A`, `M` and `c` and writes under the final stem; standalone
  `postprocess` gets the final route, which replaces the binding of `rec_final_stateSS.mrc` to the working
  set's record by digest (the file is no longer a copy of the working map) with the binding of decision 22.
  Exit: A6, A7; A10 on the five 1JYX stacks, with the B bound for the real set frozen; a final with
  `postprocess=no` writes no display and a TSV with `bfac_A2=NA`; the B = 0 and `d >= 5` Å cases write the two
  classical displays only; given the twice-crossing curve of Phase 1 the recipe caps the NU bank at shell 20
  (no value of `_nu_locres` finer than that shell's resolution); `_pproc` equals `_pproc_unmasked` times
  `_mask` and `_pproc_nu` equals `_pproc_nu_unmasked` times `_mask`, voxel for voxel; A1 (an iteration's displays and B unchanged); A9.
- **Phase 5, output set, cleanup, policies.** Decisions 20 and 24. `write_final_rec_outputs` copies nothing
  for a particle final and removes the retired names of an earlier generation; the final pass removes the
  names of decision 20 that it does not write; the class-average branch is
  untouched. Update the cleanup allowlist and its fast-gate check. Write the policy, replace the superseded
  paragraphs (file table), update the published pages by the rules of skill `simple-docs-site`, add the
  superseded banners to the two notes named in the status line. List the skill edits in the report as
  proposals unless the maintainer approved them at launch.
  Exit: A8 in `suite=fractional_reconstruction`; `scripts/check_final_rec_cleanup.py` passes on a fixture of the
  new set and fails on a planted retired name; `rg` finds no `_fullbox_`, `_automsk_window`,
  `_fsc_density_mask`, `FINAL_AUTO_WINDOW_SUFFIX` or `RESOLUTION_FINAL` outside dated notes; the strict docs
  build passes; the B-factor rule of ruling 8 and the RELION statement of rulings 25 and 26 are in
  `final_delivery_policy.md`, `docs/algorithms/postprocessing.md` and the `postprocess` help; the fast gate
  passes.
- **Phase 6, real data, cost, report.** Run `suite=final projfile=<real set>` on the base and the new build,
  three alternating pairs. Record the four crossings, the onset, the randomized curve at the corrected
  crossing, B from both builds, time and peak RSS. Run A10 on the delivered set of the real set and tabulate
  RELION's `postprocess.star` against the TSV. Put the base's `_pproc` and `_pproc_nu`, the new build's four
  displays and RELION's two maps side by side in one directory and name it in Progress for the maintainer.
  Write `final_delivery_postprocessing_report.md` in the order of section 8 of the format guide.
  Exit: the report exists with its evidence; A10 holds on the real set or is waived in writing; the
  maintainer's read of the maps is recorded, or the note stays in `planned/` with the open items named.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/commanders/test/simple_commanders_test_highlevel_cont.f90` | `cont_refine3D_bench suite=final` with the read counts of A11; the `_pproc_nu` expectation | 0, 3, 4 |
| `src/utils/filter/simple_fsc.f90`, `simple_fsc_tester.f90` | seed, draws, onset, status; no side files; the shell the warning read, for the TSV | 1, 3 |
| `src/defs/simple_defs_fsc.f90`, `src/defs/simple_refine3D_fnames.f90` | the seed and draw constants; the side-file names removed | 1 |
| `src/main/commanders/simple/simple_commanders_resolest.f90` | `exec_fsc` passes the seed | 1 |
| `src/main/commanders/test/simple_commanders_test_highlevel_automask.f90` | the same; no frozen-window expectations | 1, 2 |
| `src/main/simple_final_rec.f90` | the final child command line; `register_state_map`; no `native_support`; one reconstruction command at a particle final; no resolution document at a particle final, the outputs told it is one (Phase 5) | 2, 3, 5 |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90` | retirements; the order of decision 16; the window of decision 27; `c` to its consumers; the display call | 2, 3, 4 |
| `src/main/volume/simple_nu_state_filter.f90` | the final-only paths removed | 2 |
| `src/main/volume/simple_halfmap_diagnostics.f90` | the `frozen_support` field and its reader removed | 2 |
| `src/main/volume/simple_rec_lattice.f90` | a copy of the operator's window, for the master's check of the ML prior's window (decision 15) | 3 |
| `src/main/volume/simple_refine3D_provenance.f90` | the frozen kind in `display_sources`, if the probe shows it unused | 2 |
| `src/main/strategies/parallelization/simple_postprocess_strategy.f90` | the frozen clip removed; the final route and its binding to the producer | 2, 4 |
| `src/main/simple_cmdline.f90`, `simple_cmdline_tester.f90`, `scripts/check_cli_chain.py` | `native_support` out of the in-process keys | 2 |
| `src/main/commanders/simple/simple_commanders_postprocess_tester.f90` | no frozen-support test; the three checks of A6 | 2, 4 |
| `src/main/volume/simple_final_halfmaps.f90` | the mask, the four curves, the staged set, the record and its validation | 3, 4, 5 |
| `src/main/strategies/parallelization/simple_rec3D_service_tester.f90` | the native fixtures: columns, names, A8; the frozen-window test removed; A7's first two cases and its refusals | 2, 3, 4, 5 |
| `src/main/commanders/test/simple_test_truth_metrics.f90`, `simple_commanders_test_highlevel_flex.f90`, `simple_commanders_test_highlevel_addon.f90`, `simple_commanders_test_highlevel_msworkflows.f90` | readers of the TSV and of final names; the sweep replay of A7 in `_msworkflows` | 3, 4, 5 |
| `src/main/commanders/simple/simple_commanders_refine3D.f90` | the sweep's use of `final_fsc_valid`, if its interface changes | 3 |
| `src/main/volume/simple_vol_pproc_policy.f90` | the frozen clip argument of `write_nu_display` removed; the final display recipe and RELION's B fit, as routines of the final | 2, 4 |
| `src/main/nu_filt/` (one file) | writing the display's cutoff field in Å, if no routine does | 4 |
| `src/main/ui/simple/simple_ui_postprocess.f90` | the help text | 4, 5 |
| `src/main/solve/simple_solve3D_utils.f90` | `write_final_rec_outputs`, `publish_final_copies` for a particle final (Phase 4: the master's displays and cutoff map left in place) | 4, 5 |
| `src/defs/simple_defs_solve3D.f90`, `src/defs/simple_defs_fname.f90` | the final suffixes | 3, 4, 5 |
| `scripts/clean_solve3D_dirs.sh`, `scripts/check_final_rec_cleanup.py`, `scripts/fetch_solve3D_recs.sh` | the `rec_final_*` and NU rows | 5 |
| `doc/policies/3D/final_delivery_policy.md` (new), `doc/policies/README.md` | the living description | 5 |
| `doc/policies/3D/automasking_policy.md`, `solve3D_policy.md` (sections 9, 10), `refine3D_auto_policy.md`, `reconstruct3D_policy.md`, `doc/policies/NU/nonuniform_filtering_policy.md` | superseded paragraphs replaced by a pointer | 5 |
| `docs/algorithms/postprocessing.md`, `docs/algorithms/solve3d.md`, `docs/tutorials/betagal/index.md` (the beta-galactosidase tutorial) | the published statement and the file names | 5 |
| `doc/implementation_notes/completed/final_reconstruction_supports.md`, `unified_postprocessing.md`, `doc/implementation_notes/README.md` | the "planned" pointers and the index row exist since 2026-12-07; made final ("superseded by", status of the row) | 5 |
| `.github/skills/simple-refine3d/SKILL.md`, `.github/skills/simple-refine3d/references/volume-postprocessing.md`, `.github/skills/simple-refine3d/references/refine3d-code-map.md`, `.github/skills/simple-main-volume/references/lifecycles.md`, `.github/skills/simple-main-root/SKILL.md`, `.github/skills/simple-main-root/references/solve_controllers.md`, `.github/skills/simple-main-nu-filt/references/algorithm.md`, `.github/skills/simple-nonuniform-regularization/references/nonuniform-regularization-map.md`, and (found in Phase 5) `.github/skills/simple-frac-update-trailing/SKILL.md`, `.github/skills/simple-main-nu-filt/SKILL.md`, `.github/skills/simple-nonuniform-regularization/SKILL.md`, `.github/skills/simple-main-volume/SKILL.md` | the skills that name the final's outputs and routines (edits approved at launch, ruling L4) | 5 |
| `doc/implementation_notes/planned/final_delivery_postprocessing.md` (this note) and its report | Progress; the report | all, 6 |

## Progress

(one entry per phase, written by the run)

### Phase 0, baseline (2026-12-07, run final_pp on fwl-c142985)

Files changed: `src/main/commanders/test/simple_commanders_test_highlevel_cont.f90` (`suite=final`,
`suite=final_planted`) and this entry. Evidence under `/home/elmlundho/agent_runs/final_pp/scratch` (`S` below);
the run's journal is `state/journal_phase_0.md`. The frozen floors, exclusions and base numbers are in
`S/keep/phase0_frozen.md`, sha256 `c4e6d2d64fdbb4130a712589024a26c478cb89d28a070844eb4c4b5066e111ef`.

Rulings applied: L5 (base `53e387fb7`, no rebase; section 2 re-checked there, items 6 and 9 first), L2 and L3
(neither the real set nor a `relion_postprocess` was asked for), R1 (heavy entries at most two at a time and 48
threads; timed rows taken alone) and R3 (gcc-toolset-15 first in `PATH`; CMake found `/usr/bin/python3.12`
itself). The project's CMake defaults the install prefix to the build tree, so each tree installs into itself and
`SIMPLE_PATH` is the tree.

Machine and builds. 96 CPUs, 251 GB; load 1.5-2 from others at the start. gfortran 15.2.1 (gcc-toolset-15),
Release `-DBUILD_TESTS=ON -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF`. BASE: `git archive 53e387fb7` in `S/src_base`,
tree `S/keep/build_base`; its copy of the bench is the patch `S/keep/bench_suite_final.patch` (sha256
`6288ff682c67b5dce7d6392e5606b422207c0a9c6493d29573b1632815b31c2b`, the test submodule only, equal to this
tree's file; the base runs used its first revision, `55284af5...`, which differs in one header comment). NEW Release
`S/build_new`, NEW Debug `S/build_new_debug`. Fast gate 15/15 on all three (`S/logs/gate_base2.log`,
`gate_new3.log`, `gate_new_debug.log`; BASE again after the patch's last revision, `gate_base3.log`).

Section 2 at the base. Items 1-5, 10, 11 and 13 hold; 12 holds for SIMPLE (no RELION checkout here). Item 6
holds for what it is used for: the final deletes `.sphere` and never certifies it, and refine3D_local's staging
takes the base-half fallback and deletes the staged `_nu_filt`/`_nu_locres`. Found beside it: `nu_envmask3D` and
`order_envmask3D` written by a final have readers through the reference-set record (standalone `postprocess`'s
display mask via `display_sources`, the sweep's `rebind_reference_set`) and through `register_state_map`
(out-segment `vol_msk`); all of them follow the record's `automsk`, which decision 19 makes `density`, and Phase
2 removes the nu/order branch of `register_state_map`. Item 7: `native_support` is set by `calc_final_rec` and
`calc_final_rec_addon`, not by `prep_final_rec_cline`, and the nu/order child takes the refinement's `filt_mode`
(possibly `nonuniform_lpset`). Item 8 omits readers of working-set names (standalone `postprocess`, `refine3D
continue=yes`, `refine3D_states` start maps, `refine3D_flex_init`); the names stay. Item 9: after a particle
final no reader was found; standalone `postprocess` given `rec_final_stateSS.mrc` without a record beside it
reads the `_support.txt` and `_even_unfil` copies (decision 22 replaces that route), and the class-average
final's `rec_final_*_even/_odd` are read by `refine3D continue=yes` (decision 23 keeps them). None of these
contradicts a decision; Phase 2's probe judges them.

`suite=final`. `simple_test_exec test=cont_refine3D_bench suite=final|final_planted [automsk= mskfile= ml_reg=
filt_mode= box_crop= postprocess=] [projfile=]` (existing keys only): simulates the A4 stack (5 000 particles,
SNR 1; `final_planted` randomizes every particle's phases beyond shell 31, keyed per particle), sets the
generating poses, makes a lag-one spherical reconstruction, calls `calc_final_rec` as a particle final and
writes to `metrics.tsv` the crossings of `fsc_state01.bin`, the truth crossings of the delivered average inside
decision 11's envelope of it, B (from the final's log), the reconstruction records and images read, wall time,
assembly time, peak RSS (VmHWM reset before the call) and the load. `projfile=` runs the same on an existing
project at its stored poses (checked on a bench project). It reads no TSV and runs on both builds; NEW and BASE
gave the same stack and byte-identical final outputs on A4 s1 (`S/runs_new0`).

Base table (BASE, `nthr=24`, one run at a time; `S/runs_base/bench`, `S/keep/routes_base`):

| Runs | fsc 0.143 shell | truth 0.5 shell | B (A^2) | final wall s | peak RSS GiB | records / images read |
| --- | --- | --- | --- | --- | --- | --- |
| A4 s1-s5 (`density`) | 65, 66, 65, 65, 65 | 65 x5 | -124.08, -122.95, -124.16, -124.20, -123.94 | 36.0-38.2 | 0.84-0.85 | 1 / 5000 |
| A5 s1-s5 (planted 31) | 36, 37, 37, 37, 37 | 32 x5 | 0 x5 | 36.6-37.1 | 0.85-0.86 | 1 / 5000 |
| routes `no`, `no mskfile`, `density`, `nu`, `order` | 65, 65, 65, 65, 72 | 65 x5 | -124.46, -123.93, -124.08, -124.08, -107.08 | 36.8-47.8 | 0.84-0.86 | 1 / 5000 |
| same, ML on, `box_crop=96` | 65, 65, 65, 65, 66 | 65, 64, 64, 64, 64 | -124.46, -123.93, -124.08, -124.08, -123.50 | 40.8-62.3 | 1.05-1.11 | 1, 1, **2 / 10000**, 1, 1 |

The stop rule on the base's direct density crossing (outside 63-65 on more than one stack) is not met: one stack
at 66. The base's planted band mean of `fsc_state01` over shells 34-71 is 0.039-0.049 (direct, unclipped). The
order route without ML reports its direct FSC=0.143 at Nyquist (shell 72), the frozen order support. A11 at the
base: twice on `density`, once on `no`, `nu`, `order` (as expected). The base's full-box pairs of the planted runs
are kept in `S/keep/a5_null`.

File lists (`S/keep/routes_base/<route>/files.txt`), against section 2: 15 to 17 `rec_final_*` files per route,
17 on ML `order`; five solve kinds on ML `nu`/`order`. On this fixture the `nu` routes fall back to the density
envelope (the NU evidence envelope is invalid), so `nu_envmask3D` is never written; `_automsk_even/odd_unfil` is
not written on any route (each has a lag-one map); `_automsk_window` on `no mskfile` and `order`; `_pproc_nu` on
every route but `order` without ML; `_nu_locres`, the `_nu_filt` triplet on `nu`/`order`; `order_envmask3D` on
`order`. Besides the bench's own files and the per-solve diagnostics (`reconstruct3D_rec_state01_*_diagnostics.txt`,
one per solve kind and half, plus `_output_`), the lists hold no name section 2 does not know.

Determinism. Two base runs gave byte-identical maps, FSC files, TSVs, masks and displays on every route (24
threads) and in the four one-thread cases of A1 (6vxx workflow, standalone `reconstruct3D`, two `refine3D`
iterations with density and NU, `solve3D_cavgs`); only files holding paths, timings or timestamps differ. The
cases and the A1 exclusions (those files, and in the 6vxx workflow the particle final's products) are listed in
the frozen file and are not extended later.

Unit and library suites, twice on BASE: `fsc_phase_repeatability` 55/55, `rec_lattice` 28/28,
`fractional_reconstruction` 84/84, `postprocess` 97/97, `command_line` 72/72 (`S/runs_base/unit`). A9 twice on
BASE (`S/runs_base/a9`): `cont_refine3D_1jxy`, `solve3D_addon`, `flex_pca_blobs`, `multistate_workflows
suite=states` pass with identical `metrics.tsv`; `automask_modes` (fed the base full-box pair of A4 s1,
`S/keep/automask_modes_input`) is deterministic; `simulated_workflow suite=6vxx` fails its own gate at seed 0 in
all three base runs, identically (map-to-truth correlation 0.680 against 0.8, pose error 34.7 deg), so A9 for it
is "no breakage against the base at seed 0" (the frozen file).

Exit. Base table in Progress: yes (above; times, read counts and file lists included). The planted runs'
full-box pairs kept and the A1 exclusions written down: yes (`S/keep/a5_null`, the frozen file). Every command
line accepted by the UI: yes (the vocabulary check of `simple_test_exec` refuses unknown keys; none was refused).
The bench runs on the base: yes (A4, A5 and the ten routes). Open by ruling: the real set and A10 (L2, L3).

### Phase 1, the corrected FSC in the library (2026-12-07, run final_pp)

Files changed: `src/utils/filter/simple_fsc.f90`, `simple_fsc_tester.f90`, `src/defs/simple_defs_fsc.f90`,
`src/defs/simple_refine3D_fnames.f90`, `src/main/commanders/simple/simple_commanders_resolest.f90`,
`src/main/commanders/test/simple_commanders_test_highlevel_automask.f90`, this entry. Evidence under
`/home/elmlundho/agent_runs/final_pp/scratch` (`S`); journal `state/journal_phase_1.md`.

What changed. `phase_rand_fsc(even, odd, mask, state, seed, n, fsc, fsc_t, fsc_n, fsc_u, onset, status,
mask_warning)` takes an `int64` seed from every caller (`state` stays in the key, decision 13), masks by
multiplication only, calls neither `seed_rnd` nor `random_number`, writes no file, and returns the onset, the
outcome (`FSC_CORR_*` of `simple_defs_fsc`) and RELION's warning. A mask with no voxel above 0.5 gives
`none_no_mask` and the unmasked curve. The decisions on curves live in `correct_phase_rand_fsc` (decisions 12 and
14) and `phase_rand_onset`, so the tester drives them with constructed curves; every crossing is read by
`get_resolution` (shell numbers as its resolution array, decision 15); the warning is read and the
unmasked-finer guard compares at the crossing of the corrected curve. `fsc_correction_name` gives the TSV word.
`simple_defs_fsc` now holds `FSC_PHASE_SEED` (0, RELION's default `--random_seed`), `FSC_RANDOMIZED_WARN`
(0.10) and the four outcomes. `exec_fsc` passes `FSC_PHASE_SEED` and logs the onset, correction and warning;
`automask_modes` passes it too, and its uncorrected masked column drops the rim subtraction as well (one
definition of "masked"). The three side-file name functions and their constants are deleted: no reference
outside `simple_fsc.f90` and their own modules (probe, run 2: `S/logs/probe2_build.log`, build passes with
`simple_fsc.f90` and `simple_refine3D_fnames.f90` accepted; run 1 showed the constants' only other user is
`simple_refine3D_fnames.f90`).

Tests. `suite=fsc_phase_repeatability` 87/87 in Release and in the Debug tree (`S/runs_p1/unit1/run.log`,
`S/runs_p1/unit_debug/run.log`): same-seed identity at 1 and 3 threads and against the serial curves; a different
seed changes the randomized curve; the process generator's state does not move the draw; unmasked and masked
curves equal independent shell sums of the halves and of the halves times the mask within 2e-6; the returned
onset; identical halves give `none_no_onset`; a mask at 0.5 everywhere gives `none_no_mask`; a mask over 0.102 of
the particle (on its smooth flank) gives `none_unmasked_finer`; on constructed curves the twice-crossing curve
(above to 20, below 21-24, above 25-27, below from 28) is reported at shell 20 while the last shell above is 27,
the randomized curve is read at shell 20 (0.30 at shell 27 sets no warning; 0.10 at shell 20 sets none,
0.1001 sets it), the guard fires on an unmasked crossing at 22 and not at 20, the correction starts at onset + 2
and is zero where n > t, an onset after shell n-2 gives `none_no_onset`, and the onset is the first shell from 2
strictly below 0.8. Mutation checks (`S/runs_p1/mutants/summary.txt`, the diffs beside it; the file restored
byte for byte): onset scanned from shell 1, onset at `<= 0.8`, onset + 1, the rim subtraction planted back, and a
last-shell-above crossing each fail the suite (1, 1, 3, 1 and 6 failing checks). Fast gate 15/15 in Release and
Debug (`S/logs/p1_gate_new2.log`, `p1_gate_debug.log`).

Callers. `automask_modes` on the A4 s1 pair against the base (`S/runs_p1/automask_modes{,_base}`): every map,
mask and NU output byte-identical; the `order` mode's corrected FSC=0.143 moves from 2.88 to 2.84 A (the rim
subtraction gone); density and nu unchanged; the three side files are no longer written. `prg=fsc` on the same
pair: crossings unchanged (3.23/2.92 A), onset 47 and `phase_randomization` logged, no side file
(`S/runs_p1/prg_fsc_*`).

Reported: spread of the corrected FSC=0.143 shell over 20 seeds. Tester fixture (48^3): shell 14 on 13 seeds,
13 on 7; `FSC_PHASE_SEED` 14. 1JYX A4 s1 full-box pair with decision 11's mask (0.180 of the box; scratch driver
`S/p1tools/p1_measure.f90` linked to the NEW library): onset 47, shell 64 on 18 seeds, 63 on 2, `FSC_PHASE_SEED`
64, unmasked crossing 58, no warning (`S/keep/phase1_spread_1jyx_run.log`). The crossing moves by at most one shell
between seeds, the basis of A10's one-shell bound.

A5 null, frozen: **b = 9.990213e-3** (mean of the 100 band means 5.875128e-3 plus 3 x sd 1.371695e-3), in
`S/keep/phase1_A5_null_b.md`, sha256 `3c32cef3e4be42299b27faeda3ad0b63f9025be86d16696393a6fff48801d24f`
(per-row evidence `S/keep/phase1_A5_null_run.log`). Method as A5 says: the base's full-box pairs of the five
planted runs (checksums verified), both halves' phases replaced independently beyond shell 33 with 20 keyed seeds
a stack, decision 11's mask of each substituted pair's average, `phase_rand_fsc` with `FSC_PHASE_SEED`, the mean
of `c` over shells 34-71. On all 100: onset 32, crossing 33, warning set (the randomized curve exceeds 0.10 at
shell 33 = onset + 1, where no correction applies); 18.0 of the 38 band shells clipped to zero on average. Per
stack means 0.0051-0.0071, within the archived PfCRT corrected range (+0.0037 to +0.0071).

Found for later phases: the bench's truth mask (Phase 0) is built with a hand-filled `parameters` (dilation 1
layer, 0.125 of the box) and is not decision 11's `M` (`params%new` derives 6 layers at 1.3 A; 0.180 of the box);
Phase 3 scores the truth crossing of A4 inside the published mask. The A4 base numbers stay as recorded.

Exit. Suite with every listed assertion: yes. Planted wrong onset and planted rim subtraction fail a check: yes,
and a last-above scan. Spread over 20 seeds in Progress: yes. Null of A5 on the kept pairs, `b` in Progress with
its checksum: yes.

### Phase 2, the final working solve on density; retirements (2026-12-07, run final_pp)

Files changed: `src/main/simple_final_rec.f90`, `src/main/strategies/parallelization/simple_rec3D_exec.f90`,
`src/main/volume/simple_nu_state_filter.f90`, `src/main/volume/simple_halfmap_diagnostics.f90`,
`src/main/volume/simple_refine3D_provenance.f90` and its tester, `src/main/volume/simple_vol_pproc_policy.f90`,
`src/main/strategies/parallelization/simple_postprocess_strategy.f90`, `src/main/simple_cmdline.f90` and its tester,
`src/main/commanders/simple/simple_commanders_postprocess_tester.f90`,
`src/main/strategies/parallelization/simple_rec3D_service_tester.f90`, this note. Two rows of the file table gained
Phase 2 first: `simple_vol_pproc_policy.f90` (the frozen clip argument of `write_nu_display`, always false once the
frozen support is gone) and `simple_rec3D_service_tester.f90` (its frozen-window test). `scripts/check_cli_chain.py`
needed no edit: it reads `INPROCESS_KEYS` from the source. Evidence under `/home/elmlundho/agent_runs/final_pp/scratch`
(`S`); journal `state/journal_phase_2.md`.

What changed. `prep_final_rec_cline` takes `particle_final`: at a particle final `automsk=nu|order` becomes
`density` and the final command gets `filt_mode=none` (decision 19); the preliminary native-box command of a cropped
ML stage now fires for `nu`/`order` as for `density` and keeps the refinement's `filt_mode`, as density finals do
today; `calc_final_rec_addon`'s bootstrap and stage-box commands are its own and unchanged, its shipped command is a
particle final. Class-average finals keep their settings; without `native_support` an `nu`/`order` class-average
final takes the ordinary NU route (`solve3D_cavgs` forces `automsk=no`, so its route is unchanged). The master
deletes the state's `_nu_filt` triplet, `_nu_locres`, `nu_envmask3D` and `order_envmask3D` before it publishes the
reference set of a final (`remove_iteration_nu_products`). Removed: the `native_support` key (`INPROCESS_KEYS`),
`build_native_final_support`, the solve kinds `support` and `supp_ml` (with the part-keeping branch they needed),
`support_out` and `use_final_support` of `nonuniform_filter_state` (whose `volname`, `eonames` and `align_lp` are now
required: every caller passes them), the `frozen_support` sidecar field and the `frozen` argument of
`write_support_provenance`/`read_support_provenance`, the `frozen_kind` argument of `display_sources`, `hard = frozen`
and the `hard` argument of `write_nu_display`, the nu/order branch of `register_state_map` (any automsk registers the
density envelope), `test_frozen_support` and the frozen-window oracle of `test_native_final_support`. The displays
of a final come from `postprocess_volume_from_files`.

Probe. `rg` finds none of `native_support`, `build_native_final_support`, `supp_ml`, `use_final_support`,
`support_out`, `frozen_support` in `src` and `scripts`. The removed items are arguments, one contained routine and
one key; the compiler proves the arguments (explicit interfaces) and the probe proves the callers: renaming
`nonuniform_filter_state`, `write_support_provenance`, `read_support_provenance`, `refine3D_provenance%display_sources`
and `write_nu_display` with the nine updated files accepted builds (run 2, `S/logs/p2_probe_build.log`; run 1
failed only on `simple_nu_state_filter.f90`'s call of `write_nu_display`, an updated caller not yet accepted,
`S/logs/p2_probe_build_run1.log`).

Tests. Fast gate 15/15 in Release and Debug (`S/logs/p2_gate.log`, `p2_gate_debug.log`; `check_cli_chain.py`:
consistent). `unit_core suite=command_line` 71/71; `lib_reconstruction suite=fractional_reconstruction` 97/97 in
Release and Debug and `suite=postprocess` 61/61; `fsc_phase_repeatability` 87/87, `rec_lattice` 28/28
(`S/runs_p2/unit`, `S/runs_p2/unit_debug`). The rewritten `test_native_final_support` keeps the sphere final's
reproducible FSCs, the cropped-geometry refusals and each state's full-box halves equal to an independent all-ones
`mskfile` solve (the native fixture of section 8's stop holds), and adds an `nu` stage's final with the six NU
products planted beside the maps: none survives, the sidecar records `density`, the FSCs reproduce.

Byte identity with Phase 0 (BASE `S/keep/routes_base`, NEW `S/runs_p2/routes`, seed offset 1, deterministic): on
`no`, `no mskfile`, `density`, each with ML off and on (cropped), the working map, its four halves and
`fsc_state01.bin` are identical, and so is every other map, display, mask and TSV of the run directory (only
diagnostics timings, the provenance's path, the project and the bench log differ): no display difference to record.
`nu` and `order`, ML off and on, now give the base's `density`/ML `density` working set byte for byte; their
directories hold no `_nu_filt`, `_nu_locres`, `nu_envmask3D`, `order_envmask3D` or `_automsk_window`, three solve
kinds remain (base, fullbox, ml), the TSV reads `realized_support=density`; 15 `rec_final_*` files against 15-17
at the base. Cropped ML `nu`/`order` now read each particle twice (2 records, 10 000 images for 5 000), the density
route's preliminary command, which Phase 3 removes (A11).

A1 (one thread against the base runs of Phase 0): `reconstruct3D`, two `refine3D` iterations with density and NU,
and `solve3D_cavgs` identical outside the frozen exclusion classes (`S/runs_p2/a1`); the 6vxx workflow
`test=identity` 185 identical, 5 missing, all frozen exclusions (`7_solve3D/recvol_state01_{even_,odd_,}nu_filt.mrc`,
`recvol_state01_nu_locres.mrc`, `rec_final_state01_nu_locres.mrc`) (`S/runs_p2/identity_simwf`). A9 (`S/runs_p2/a9`):
`cont_refine3D_1jxy`, `solve3D_addon`, `flex_pca_blobs`, `multistate_workflows suite=states` pass, with `metrics.tsv`
equal to the base's except two reported file counts of `cont_refine3D_1jxy` (stage e 67 to 62, NU handoff 60 to 55:
refine3D_local's finals leave no NU products); `automask_modes` reproduces Phase 1's table; `simulated_workflow
suite=6vxx` fails its own gate as the base does, every metrics row equal to the base's (no breakage).

Exit. `rg` clean: yes. Probe confirms each removal: yes. Working map, four halves and FSC file byte identical on the
`no`/`density` deterministic cases: yes (six routes). After an NU run's final none of decision 19's files exists:
yes (the tester's planted products; the `nu`/`order` routes; refine3D_local finals in `cont_refine3D_1jxy`).
`unit_core suite=command_line` and `check_cli_chain.py`: pass. A1: holds. A9: pass, 6vxx as the base.

### Phase 3, the final measurement and its consumers (2026-12-07, run final_pp)

Files changed: `src/main/volume/simple_final_halfmaps.f90` (rewritten), `src/main/strategies/parallelization/simple_rec3D_exec.f90`,
`src/main/simple_final_rec.f90`, `src/defs/simple_defs_solve3D.f90` (`FINAL_MASK_SUFFIX`), `src/utils/filter/simple_fsc.f90`
(`shell_read`), `src/main/volume/simple_rec_lattice.f90` (`get_window`), `src/main/commanders/test/simple_test_truth_metrics.f90`,
`simple_commanders_test_highlevel_flex.f90`, `simple_commanders_test_highlevel_cont.f90` (the bench),
`src/main/strategies/parallelization/simple_rec3D_service_tester.f90`, this note. The file table gained Phase 3 on the
`simple_fsc.f90` row and a row for `simple_rec_lattice.f90` before their edits. Evidence under
`/home/elmlundho/agent_runs/final_pp/scratch` (`S`); journal `state/journal_phase_3.md`.

What changed. At a particle final the master (`rec3D_master_exec`) follows decision 16: the base reduction stops at
its raw snapshot (no finalization, no solve); the full-box pair is solved from the snapshot; `build_final_mask`
makes M (the explicit `mskfile`, values outside [0,1] by more than 1e-6 or no voxel above 0.5 stopping the run,
else `automask3D(params, A, .false., lp_override=envmsklp)`); `final_measurement%measure` computes the four curves
with `phase_rand_fsc` and `FSC_PHASE_SEED` and writes E, O and M; `final_window_on_mask` picks the window (M for an
explicit mask or `automsk /= no`, the sphere otherwise and in the no-mask fallback); the base pair is solved from
the same snapshot on that window (`restore_final_half(job, keep_for_ml)`), then the regularized pair, whose prior
is c when the operator's window equals M voxel for voxel and the base pair's own curve on the sphere: the check is
made on the operator (`get_window`, `window_is_mask`), the master stops if c would go to another window, and the
curve taken is logged with the window's and M's voxel digests (`FINAL ML PRIOR`). `fsc_stateSS.bin`, `res`,
`res05` and the displays' curve are c (absent crossings floored at 2 smpd like the iterations'); `cfar` stays the
base pair's; `automask3D_stateSS.mrc` holds M under `automsk /= no` (deleted without a usable M); the separate
automsk pair and the text report are gone at a final; `FINAL FSC CHECK` logs the base pair's direct crossings and
cisTEM's analytic crossing. The record (`stage`, decision 21) is staged last; `final_fsc_valid` checks the bound
files on the grid, M's voxel digest, the outcome's NA pattern, recomputes the unmasked and masked columns from the
files and the onset, corrected column, warning, randomized value at the crossing and both crossings with the
library, all within 2e-6. `calc_final_rec` runs one reconstruction command at a particle final (class-average
finals keep the native-box support map).

Phase-3 names (Phase 5 renames, the record names the files): E and O stay `rec_final_stateSS_fullbox_{even,odd}_unfil.mrc`
(the `_even`/`_odd` names are still the working halves' copies); M is published once as `rec_final_stateSS_mask.mrc`
(no more `_fsc_density_mask`, `_automsk_window` or `_automsk_*` pair at a final). The record's digests are voxel
digests (FNV over the float32 bit patterns), so `average_digest` is known now; the B fields are `NA` until Phase 4.
The bench now sets the envelope's dilation as `params%new` derives it (its hand-filled 1 layer differed from
production and from the A5 null) and scores the truth crossing inside the record's M on the record's E and O.

A2. The native fixtures of `suite=fractional_reconstruction` (111/111, Release and Debug; `S/runs_p3/unit2`,
`S/runs_p3/unit_debug2`) check every published record with `published_final_fsc_matches`: unmasked, masked and
randomized columns from independent shell sums (the randomized pair drawn with the record's keys beyond its onset),
the corrected column from the correction formula on them, and the randomized and corrected columns against the
library at another thread count, all within 2e-6. A planted mask-digest change, a truncated table, a missing field,
a swap of the masked and unmasked columns and a changed mask file each fail validation, the restored mask passes.
The bench reports the same check on every final it runs: 1 on the five A4, five A5 and ten route runs.

A3. The A4 s1 particles through the bench's `projfile=` route (`S/runs_p3/a3`): two runs at 24 threads give
byte-identical records; 1, 8 and 24 threads give identical curves (largest difference 0) and the same crossings
(shell 64, 2.925 A); the 1- and 24-thread records are byte-identical.

A4 (`S/runs_p3/bench`, the first measurement of the new final; stacks byte-identical to the base's): k_c 64 and
k_T 63 on all five stacks: k_c - k_T = 1 on 5 of 5 (<= 1) and |k_c - k_T| <= 1 on 5 of 5. Pass. (The base's k_T of
Phase 0, 65, was scored inside the bench's own 1-layer envelope, 0.125 of the box; M covers 0.180.)

A5 (`S/runs_p3/bench`): k_c 33 on 5 of 5 (<= 33); the mean of c over shells 34-71 is 0.00341, 0.00539, 0.00493,
0.00325, 0.00866, each at or below b = 0.00999. Pass. Every planted run: onset 32, `mask_warning=yes`, randomized
value at the crossing 0.31-0.33.

A11 (`S/runs_p3/routes`, the workers' records): one reconstruction record and 5 000 images read for 5 000 active
particles on `automsk=no`, `density`, `nu` and `order` after a cropped ML stage (and `no mskfile`), against 2 records
and 10 000 images at the base on `density`. Pass; no final needs a second command.

Window cases (`S/runs_p3/routes` against the Phase 0 runs, which Phase 2 matched byte for byte;
`S/window_cases.sh`): `automsk=no` without a mskfile: base and regularized pairs identical (ML off and on; sphere,
the base pair's own curve as prior); `automsk=no mskfile=`: base pair identical, regularized pair differs (prior c,
window digest = the record's `mask_digest`); `density` (and `nu`, `order`): both pairs differ, the logged window
digest equals the record's `mask_digest`. A planted window differing from M is refused by the check the master
stops on, and the sphere is never M (`test_final_decisions`); the no-mask fallback, forced in the tester by an
envelope at most 0.4 (no fixture's automatic envelope comes out empty), gives no mask, the sphere for the working
solve and so the base pair's own curve as prior, `correction=none_no_mask`, `mask=none` and NA masked and
randomized columns. In the tester, a density final's base pair equals the CLI's cold solve with the published mask
as `mskfile`, byte for byte.

A1 (one thread against the base runs of Phase 0, final binary, `S/runs_p3/final/a1`): `reconstruct3D`,
`refine3D` and `solve3D_cavgs` identical outside the frozen exclusion classes; the 6vxx workflow 176 identical,
15 differing or missing, all in the frozen exclusion list (`S/runs_p3/final/identity_simwf`). A9 (final binary,
`S/runs_p3/final/a9`): `cont_refine3D_1jxy`, `solve3D_addon`, `flex_pca_blobs`, `multistate_workflows suite=states`
pass with no failing row (their continuation stages read the new final map: `cont` h-stage pose errors move in the
fourth decimal, `addon` union correlation 0.99981 to 0.99980; flex differs from the earlier Phase 3 run only in last
digits, also in its untouched class-average route); `automask_modes` reproduces Phase 1's table; `simulated_workflow
suite=6vxx` fails its own gate as the base does, every metrics row equal to the base's. Fast gate 15/15 in Release
and Debug (`S/logs/p3_gate2.log`, `p3_gate_debug.log`); unit suites pass (`fsc_phase_repeatability` 87/87,
`rec_lattice` 28/28, `postprocess` 61/61, `command_line` 71/71).

Timings, reported (`S/runs_p3/timing/timing_table.tsv`; three alternating base/new pairs per route, alone, 24
threads; start load is the run's own previous run decaying): mean final wall time new/base 1.035 (`density`), 1.006
(ML `no`), 0.700 (ML `density`), 0.765 (ML `nu`), 0.728 (ML `order`); peak RSS 0.976 to 1.029. No slowdown or RSS
increase above 25 %; the `nu`/`order` route is faster, as hypothesized. A review of the Phase 3 diff found no
serious defect; its points taken are above (validation, the `res` floor, image cleanup), and a stale
`RESOLUTION_FINAL_STATESS` of an earlier generation is left to Phase 5's retirements.

Exit. A2, A3, A4, A5, A11: pass. Native fixtures with independent shell sums of the four columns: yes. A planted
mask change and a planted column swap fail validation: yes. The three window cases: hold. A planted window stops
the master: the check refuses it. The no-mask fallback: holds. A1: holds. A9: pass, 6vxx as the base.

### Phase 4, one display policy and its replay (2026-12-08, run final_pp)

Files changed: `src/main/volume/simple_vol_pproc_policy.f90` (`final_bfac_fit`, `write_final_displays`),
`src/main/volume/simple_final_halfmaps.f90` (the B fields of the record, `display_inputs`, `set_display`,
`find_final_record`, `read_final_record`), `src/main/strategies/parallelization/simple_rec3D_exec.f90` (the display
call), `src/main/strategies/parallelization/simple_postprocess_strategy.f90` (the final route),
`src/main/solve/simple_solve3D_utils.f90`, `src/defs/simple_defs_solve3D.f90` (`FINAL_PPROC_UNMASKED_SUFFIX`,
`FINAL_PPROC_NU_UNMASKED_SUFFIX`, `FINAL_AUTO_BFAC_MAX_CUTOFF_A`), `src/main/ui/simple/simple_ui_postprocess.f90`
(help), the testers `simple_commanders_postprocess_tester.f90`, `simple_rec3D_service_tester.f90`,
`simple_commanders_test_highlevel_cont.f90`, `simple_commanders_test_highlevel_flex.f90`, and this note. The file
table gained Phase 4 on the `simple_solve3D_utils.f90`, `simple_defs_solve3D.f90` and `simple_rec3D_service_tester.f90`
rows before their edits. No `nu_filt/` change: `write_nu_local_resolution_map` already writes the cutoff field in
Å. Evidence under `/home/elmlundho/agent_runs/final_pp/scratch` (`S`); journal `state/journal_phase_4.md`.

What changed. At a particle final with `postprocess=yes` the master calls `write_final_displays` with E, O, M and c
after the record's measurement, under the final stem, at `params%nthr` threads (not the master's count, so a replay
at `nthr` reproduces the NU display): A = (E+O)/2, d = c's crossing (`get_resolution`); B from decision 18; P =
FT(A) weighted by `fsc2cref(c)` and `exp(-B s²/4)` to Nyquist, written as `_pproc_unmasked`, and with a usable M
`_pproc` = M·P and its mirror; with M, B ≠ 0 and a crossing inside the band, the NU bank of E and O capped at d with
M as the solvent envelope filters P into Q: `_pproc_nu_unmasked`, `_pproc_nu` = M·Q and its mirror, and
`_nu_locres`; otherwise the NU names are removed. The record carries `bfac_A2`, `bfac_source` (`command line`,
`auto`, `no usable fit`, `cutoff >= 5 A`, `no crossing`) and the fit range, all `NA` when no display was written.
`final_bfac_fit` is RELION's `--auto_bfac`: the FSC weight zero from the first c < 1e-4 (`applyFscWeighting`), the
mean |F| per nearest shell over the stored half-transform (`makeGuinierPlot`), the unweighted line from the first
shell at or finer than 10 Å to the last weighted shell, B = 4 × slope. The iterations' displays and their B
(`write_classical_display`, `nu_display_bfac`, `guinier_bfac`) are untouched. `write_final_rec_outputs` leaves a
particle final's displays and cutoff map where the master wrote them.

Standalone `postprocess` (decision 22): `postprocess_final` reads the selected volume, finds the record in its
directory whose `average_digest` or `working_map_digest` equals the volume's voxel digest and that validates, and
runs the recipe on the record's E, O, M and c with `nu_mskdiam_A` and the record's B when it came from the command
line (a `bfac=` on the replay wins; `mskdiam=` is not read), writing under the record's state. **Deviation for the
maintainer**: a `rec_final_stateSS.mrc` that no record binds stops only when the directory holds state SS's record
(a particle final whose record does not bind it); without a record, which is a class-average final's case, the
base's binding of the copy to its canonical set is kept. Decision 22's sentence ("since the file is no longer a copy
of the working map") holds for particle finals only. A class-average final still copies its working map and writes
no record. Decision 23 keeps it unchanged, and decision 22 keeps "every other input" as it was. A literal reading
would have stopped `postprocess` on every `solve3D_cavgs` final map. Found by the review.

A6 (`suite=postprocess`, 75/75 in Release and Debug). (a) Planted B = -100 Å² with a unit FSC: -100.000000, fit
from 9.6 Å to 2.0 Å. The spread seen before the assertion: -100.000053 with the full-sphere `abs` spectrum, -100.000000
with the half-transform means; the tolerance stays 1 Å². (b) On the noisy phantom pair (0.143 crossing at shell 14 of 24, 3.4 Å at
1 Å/px): routine -82.0683, replica -82.0683. The first run failed, -82.07 against -84.78, because the replica
weighted every shell with sqrt(2c/(1+c)) and fitted to Nyquist. The plan says "to the last weighted one", which is
RELION's zero from the first c < 1e-4. The replica was corrected to that, and the routine was not changed for the
match. (c) Unweighted fit -0.3729, fit stopped at d -34.7012: both differ by far more than 1e-3.

The recipe (`test_final_recipe`). With Phase 1's twice-crossing curve (above 0.143 to shell 20, below on 21-24,
above on 25-27, below from 28) and an explicit B, no `_nu_locres` value is finer than shell 20's resolution, and
`_pproc` = `_pproc_unmasked` × `_mask` and `_pproc_nu` = `_pproc_nu_unmasked` × `_mask` voxel for voxel. B = 0
(explicit) and a crossing coarser than 5 Å (auto B = 0) write the two classical displays only. Without a mask only
`_pproc_unmasked` is written. The native fixture's `postprocess=no` final writes no display and `bfac_A2=NA` in both states.

A7 (`suite=fractional_reconstruction`, 131/131 in Release and Debug; `flex_pca_blobs`). Standalone `postprocess`
with `projfile=` and `state=` alone rewrites every display the final wrote, byte for byte at the same thread count.
This holds in three cases. Case 1 is the phantom's own density final at the default `mskdiam`, both states; the fixture crosses
coarser than 5 Å at 2 Å/px, so B = 0 and the classical pair only. Case 2 is a final at `mskdiam` 100 Å, 16 Å
from the 116 Å standalone `postprocess` takes, with B = -50, so all five display names and both mirrors exist. It is
replayed without `mskdiam=` and with `mskdiam=60`. As a control, the same set at 116 Å gives another `_pproc_nu`.
Case 3 is state 2 of the rebound sweeps `sweep_no` and `sweep_flex`, replayed on the merged parent with `state=2`
and no `vol` key into the child's `rec_final_state01*`. Case 3 sits in the flex test (same file-table row), not in
`_msworkflows`: that suite's states route runs `refine3D_states`, which has no sweep. Refusals: a record with an
altered `working_map_digest` binds nothing (`find_final_record` = 0), and state 1's record copied as state 2's binds
state 2's map to nothing and does not validate. The restored records bind again.

A10: open (ruling L3, not run). The B bound for the real set is not frozen. The B values the RELION fit gives on
the 1JYX finals of `cont_refine3D_1jxy` (3.28-3.34 Å) are -101.3 to -107.3 Å², against the base display path's
about -121.5 on the A4 bench.

A1 (one thread against Phase 0's base runs; `S/runs_p4/a1`). `reconstruct3D`: 14 identical. `refine3D`: 28
identical, including `iter002_pproc_nu` and `_nu_locres`, and the iteration B lines are equal (-115.00 and
-113.90 Å²). `solve3D_cavgs`: 113 identical. Every other file is in the frozen exclusion classes. The 6vxx workflow
fails its own gate as the base does, every metrics row equal to the base's, with 176 identical and 17 differing or
missing, all frozen exclusions. These are the 15 of Phase 3 plus the new `rec_final_state01_pproc_unmasked` and
`_pproc_nu_unmasked`.

A9 (`S/runs_p4/a9`, final binary `S/runs_p4/final`). `cont_refine3D_1jxy` passes. Its `_pproc_nu` expectation is
now derived from the record: `_pproc` exists iff the record has a mask, `_pproc_nu` iff the mask is there and B ≠ 0,
and the record's B is 0 from the command line in the zero-B consumer. Reported file counts are 61 to 64 (stage e)
and 54 to 55 (nu_handoff), the new unmasked displays. `solve3D_addon`, `multistate_workflows suite=states` and
`automask_modes` are identical to Phase 3. `flex_pca_blobs` passes, with last digits as Phase 3's run-to-run
variation.

Gates and unit suites: fast gate 15/15 in Release and Debug. `fsc_phase_repeatability` 87/87, `rec_lattice` 28/28,
`command_line` 71/71. Debug ran the postprocess suite for the first time in this run and stopped on the base's own
`merge('none', trim(mask_kind), ...)` of unequal lengths, a log line of `postprocess_volume_from_files`. It is now a
character variable.

Review (subagent). Nothing serious in the fit, the recipe or the binding. The points taken are above: the display
thread count, the narrowed stop, the record reads with `iostat`, the `no crossing` source, and three stale comments.
Left: `simple_list_files` takes the directory unquoted, so a directory with spaces finds no record. Also left to
Phase 5 (A8): the new display names of an earlier final in the same directory are not removed by a later
`postprocess=no` final.

Exit. A6: pass. A7: pass (three cases, two refusals). A10: open, B bound not frozen. `postprocess=no`: no display,
`bfac_A2=NA`. B = 0 and d ≥ 5 Å: classical displays only. NU bank capped at shell 20 on the twice-crossing curve:
yes. `_pproc` = `_pproc_unmasked` × `_mask` and `_pproc_nu` = `_pproc_nu_unmasked` × `_mask`: yes. A1: holds. A9:
pass, 6vxx as the base.

### Phase 5, output set, cleanup, policies (2026-12-08, run final_pp)

Files changed: `src/main/volume/simple_final_halfmaps.f90`, `src/main/solve/simple_solve3D_utils.f90`,
`src/main/simple_final_rec.f90`, `src/defs/simple_defs_solve3D.f90`, `src/main/ui/simple/simple_ui_postprocess.f90`,
`src/main/strategies/parallelization/simple_rec3D_service_tester.f90`, `scripts/clean_solve3D_dirs.sh`,
`scripts/check_final_rec_cleanup.py`, `doc/policies/3D/final_delivery_policy.md` (new), `doc/policies/README.md`,
`doc/policies/3D/{automasking,solve3D,refine3D_auto,reconstruct3D}_policy.md`,
`doc/policies/NU/nonuniform_filtering_policy.md`, `docs/algorithms/{postprocessing,solve3d}.md`,
`docs/tutorials/betagal/index.md`, `doc/implementation_notes/completed/{final_reconstruction_supports,unified_postprocessing}.md`,
`doc/implementation_notes/README.md`, twelve skill files (the file table's row), this note and its report. Before their
edits the file table gained Phase 5 on the `simple_final_rec.f90` and `simple_ui_postprocess.f90` rows and four skill
files on the skills row. `scripts/fetch_solve3D_recs.sh` needed no edit (it fetches `_pproc`, whose name and meaning
stay). Evidence under `/home/elmlundho/agent_runs/final_pp/scratch` (`S`); journal `state/journal_phase_5.md`.

What changed. The master writes the whole set of decision 20: `measure` writes `A` as `rec_final_stateSS.mrc` beside
`_even.mrc`, `_odd.mrc` (the full-box pair, formerly `_fullbox_*_unfil`) and `_mask.mrc`; `stage` removes the display
names of a pass that writes none, before the record; `final_fsc_valid` also checks that `rec_final_stateSS.mrc` is
`(E + O)/2` of the bound pair with the record's `average_digest`. At a particle final `write_final_rec_outputs`
(new optional `particle_final`, absent at the class-average caller) copies nothing (no map copy, `_raw_lp`,
`_support.txt` or halves) and calls `remove_stale_final_names`, which deletes every `rec_final_stateSS*` name outside
the set, and the class-average `RESOLUTION_FINAL_STATESS`, before the record is published; a state without a staged
record keeps none. The class-average branch is the base's line for line (`publish_final_copies` is back to its base
form). A particle final's command no longer gets `outfile` (its master writes no resolution document). The two
retired constants of `simple_defs_solve3D` are deleted; the build proves they had no other user.

A8 (`suite=fractional_reconstruction`, 146/146 in Release and Debug; `S/runs_p5/frac2`, `S/runs_p5/dbg_*`).
`final_set_is` lists `rec_final_stateSS*` and compares it with decision 20's set for the run's settings, and checks
that none of the retired working names exists. It holds after the native fixture's `postprocess=no` final (five
names), the B = 0 finals (eight), and the explicit-B finals (twelve, both states). A planted
`rec_final_state01_raw_lp.mrc` fails it. Stale names: postprocess=no after postprocess=yes leaves the five names
and `bfac_A2=NA`; postprocess=yes again the twelve; state 1 restaged as the master stages it with an envelope at most
0.4 and its unmasked display leaves `.mrc`, `_even`, `_odd`, `_fsc.tsv` and `_pproc_unmasked` with a record that
validates and says `mask=none`, `correction=none_no_mask`. The corner check of the sphere route now keeps the working
halves aside before the all-ones oracle overwrites them (it read the retired copies before).

Identical maps (`S/runs_p5/pre` with the Phase 4 binary against `S/runs_p5/post`, seed offset 1, 24 threads). On the
`density` and `no` routes every map is byte-identical (working set, FSC file, `automask3D`, mask, all displays; `E`
and `O` equal to the former `_fullbox_` files) and the record differs only in its `even`/`odd` fields;
`rec_final_*` names go from 20 to 12. Cropped ML `density`: the twelve names, one reconstruction record and 5 000
images read for 5 000 particles.

Cleanup. `scripts/clean_solve3D_dirs.sh` keeps exactly the set's twelve `rec_final_*` patterns (the retired final rows
and `RESOLUTION_FINAL_STATE*` are out; the iterations' NU rows stay, section 5). `scripts/check_final_rec_cleanup.py`
(fast gate) builds the full set and the no-mask set, plants five retired names and a replay scratch file, and checks
that the dry run lists exactly the planted names and that `-x` removes them and keeps the set byte for byte: pass. With
a `rec_final_state??_raw_lp.mrc` row planted in the allowlist (`S/runs_p5/cleanup/clean_planted_retired.sh`) it fails.

`rg` for `_fullbox_`, `_automsk_window`, `_fsc_density_mask`, `FINAL_AUTO_WINDOW_SUFFIX`, `RESOLUTION_FINAL` outside
dated notes: none of the first four. **Deviation**: `RESOLUTION_FINAL` remains as one constant,
`FINAL_RESOLUTION_FBODY` in `simple_defs_solve3D.f90`, named once more by the tester's retired-name check: the
class-average final still writes `RESOLUTION_FINAL_STATESS` (decision 23; it is one of the 113 identical files of
A1's `solve3D_cavgs` case, which section 8 makes non-waivable), and the particle final's sweep removes an earlier
one by that constant.

Documents. `doc/policies/3D/final_delivery_policy.md` states the source, the mask, the four curves, the display
recipe, the B-factor rule of ruling 8 with its reason, the output set, the record, the replay, that the final follows
RELION's postprocessing step for step and what remains SIMPLE's (rulings 25, 26). The superseded paragraphs of the
automasking, solve3D (sections 9 and 10), refine3D_auto, reconstruct3D and NU policies point to it;
`docs/algorithms/postprocessing.md` has a "Final delivery" section with RELION's steps, the B rule and its reason;
`docs/algorithms/solve3d.md` and the beta-galactosidase tutorial name the new set (the tutorial's captured output is
dated, not edited); the `postprocess` help says the final follows RELION's postprocessing and that only the final fits
B on the FSC-weighted map. The two completed notes carry "superseded" banners and the index rows are updated. Strict
docs build (`mkdocs build --strict`, mkdocs 1.6.1 with mkdocs-material in a venv under `S/docs_venv`;
`S/logs/p5_docs_build1.log`) and `check_docs_site.py` (0 problems): pass. The skill edits approved by ruling L4 are
made in the skills of the file table; `scripts/check_guide_imports.py` passes.

A1 (one thread against Phase 0's base runs; `S/runs_p5/a1`): `reconstruct3D` 14, `refine3D` 29 and `solve3D_cavgs` 114
files identical, every other file in the frozen exclusion classes. The class-average final is untouched. The 6vxx
workflow fails its own gate as the base does, `metrics.tsv` identical to the base's. Its identity is 169 identical
and 24 differing or missing, all in the frozen C1 exclusions (`rec_final_state01*`, the final's NU working files,
`fsc_state01.bin`, the manifest, the project) (`S/runs_p5/identity_simwf`).

A9 (`S/runs_p5/a9`). `cont_refine3D_1jxy` passes; its reported file counts drop by the retired copies (stage e 64 to
58, NU handoff 55 to 49). `solve3D_addon` and `automask_modes` are identical to Phase 4. `flex_pca_blobs` passes,
with last digits as before and both sweep replays byte for byte. `multistate_workflows suite=states` passes; its
reported truth correlations of `rec_final_stateNN.mrc`, now `A` (ruling 6) and no longer the working map, are 0.9879,
0.9733 and 0.9638 against 0.9997, 0.9851 and 0.9968. The discrimination margin of 0.4508 is above its 0.4 floor.

Final tree, kept for later phases (`S/keep`). `build_new_final` is a copy of the final NEW tree. `a4_delivered_final/s1..s5`
holds the delivered sets of the five A4 stacks for A10, with `SHA256SUMS`. On them `k_c` is 64 and `k_T` 63 on 5/5,
as in Phase 3, B (RELION's fit) is -116.12, -111.34, -112.10, -111.85 and -113.64 Å² against the base's -122.95 to
-124.20, and each run read 1 record and 5 000 images. `routes_final/<route>` holds one run directory per route of
Phase 0, ML off and on. Each holds the 12 names, 1 record and 5 000 images, `k_c` 64 (65 with the explicit mask),
`correction=phase_randomization` and an NU display (`summary.txt`).

Gates: fast gate 15/15 in Release and Debug on the final code (`S/logs/p5_gate2.log`, `p5_debug_gate.log`).
`fsc_phase_repeatability` 87/87, `rec_lattice` 28/28, `command_line` 71/71, `postprocess` 75/75 (Release and Debug).
Installed.

Review (subagent). Nothing serious in the Phase 5 behaviour. Fixed: `final_fsc_valid` combined `average_matches()`
and `columns_match()` in one `.and.`, while `columns_match` masks the halves in place; it now calls them in order.
`publish_final_fsc`'s comment now names the sweep. Left, both noted in the report: the GUI comment
(`src/utils/gui/simple_gui_project_builder.f90`, outside the file table) still says a final "moves" its displays, and
states above `nstates` left by an earlier run in the same directory are not swept (as before this phase).

The review report: [final_delivery_postprocessing_report.md](final_delivery_postprocessing_report.md).

Exit. A8 in `suite=fractional_reconstruction`: yes. `check_final_rec_cleanup.py` passes on a fixture of the new set
and fails on a planted retired name: yes. `rg` finds none of `_fullbox_`, `_automsk_window`, `_fsc_density_mask`,
`FINAL_AUTO_WINDOW_SUFFIX` outside dated notes. `RESOLUTION_FINAL` remains only as the class-average final's
constant (deviation above). Strict docs build: pass. Ruling 8's B-factor rule and the RELION statement of rulings 25
and 26 are in `final_delivery_policy.md`, `docs/algorithms/postprocessing.md` and the `postprocess` help: yes. Fast
gate: pass. Identical maps across the renaming: yes. Open for the maintainer: Phase 6 (the real set, ruling L2), A10
(ruling L3), the real-data read before this note moves to `completed/`, and the deviation on decision 22 recorded in
Phase 4.
