# Final delivery and postprocessing: report of the run `final_pp`

Plan: [final_delivery_postprocessing.md](final_delivery_postprocessing.md) (its Progress section holds the detail and
the evidence paths). Run unattended on fwl-c142985, 2026-12-07 to 2026-12-08, Phases 0 to 5 on the base `53e387fb7`
(ruling L5), nothing committed. Each phase's diff is `~/agent_runs/final_pp/review/phase_N.diff`; evidence lives
under `~/agent_runs/final_pp/scratch` (`S`), the journals under `~/agent_runs/final_pp/state/journal_phase_N.md`.
Living description: [final_delivery_policy.md](../../policies/3D/final_delivery_policy.md).

## What changed, phase by phase

| Phase | Diff | Change |
| --- | --- | --- |
| 0 Baseline | `phase_0.diff` | `cont_refine3D_bench suite=final` and `suite=final_planted` (measure-only); BASE built, base table, A1 cases and exclusions frozen (`S/keep/phase0_frozen.md`) |
| 1 Corrected FSC | `phase_1.diff` | `phase_rand_fsc` takes a seed (`FSC_PHASE_SEED` = 0), masks by multiplication only, returns onset, outcome and RELION's warning, reads crossings with `get_resolution`, writes no file; the side-file names deleted; A5's null bound `b` frozen |
| 2 Density route, retirements | `phase_2.diff` | `nu`/`order` finals solve on density with `filt_mode=none`; `native_support`, `build_native_final_support`, `support`/`supp_ml`, the frozen support and its clipping removed (probe-proven) |
| 3 Measurement | `phase_3.diff` | the master's order of decision 16: snapshot, full-box pair, `M`, four curves, working pairs on `M` with the prior `c` only on `M`; one reconstruction command per particle final; the record of decision 21 and its validation |
| 4 Displays and replay | `phase_4.diff` | RELION's recipe for both displays (`write_final_displays`), RELION's `--auto_bfac` (`final_bfac_fit`), B fields in the record, standalone `postprocess` bound to the record by voxel digest |
| 5 Output set, documents | `phase_5.diff` (driver) | the set of decision 20 written by the master, stale names swept, nothing copied; cleanup allowlist and its check; the policy, the superseded paragraphs, the published pages, banners, skills |

## Evidence against the baseline

- A1 (off-state identity, one thread): `reconstruct3D`, two `refine3D` iterations (density, NU) and `solve3D_cavgs`
  byte-identical to BASE outside the frozen exclusion classes in every phase; an iteration's displays and B
  unchanged; the 6vxx workflow's declared outputs identical outside its frozen exclusions.
- A2 (independent shell sums and the library within 2e-6), A3 (determinism, 1/8/24 threads): pass (Phase 3).
- A4 (truth, five 1JYX stacks): `k_c` 64 and `k_T` 63 on 5/5 (`k_c - k_T` = 1); the base's direct density crossing was
  65-66. A5 (planted cutoff at 31): `k_c` 33 on 5/5 (base direct 36-37), band means 0.0033-0.0087 against
  `b` = 0.00999.
- A6 (B fit): planted -100 Å² returned as -100.000000; the routine equals an independent RELION replica
  (-82.0683); both negative controls differ. A7 (replay): byte for byte on the fixture's final, a final 16 Å off the
  default `mskdiam`, and state 2 of two rebound sweeps; both refusals hold. A8 (the set): exact sets for
  `postprocess` yes/no, B = 0, the no-mask restaging; a planted retired name fails.
- A11 (one particle read): one record and 5 000 images for 5 000 particles on every route; the base read twice on
  cropped ML `density`.
- A9: `cont_refine3D_1jxy`, `solve3D_addon`, `flex_pca_blobs`, `multistate_workflows suite=states`, `automask_modes`
  pass; `simulated_workflow suite=6vxx` fails its own gate exactly as the base does at seed 0.
- Cost (Phase 3, three alternating pairs, alone): final wall time new/base 1.035 (`density`), 1.006 (ML `no`), 0.70
  to 0.77 (ML `density`, `nu`, `order`); peak RSS within 3 %. No 25 % stop.
- Output count per state on the bench: 20 `rec_final_*` files at the start of Phase 5, 12 after; maps byte-identical
  across that change.
- Fast gate 15/15 in Release and Debug at every exit; strict docs build passes.

## Decisions taken under delegation, and where they are recorded

- Phase 0: the A1 cases, determinism and exclusions, and judging `simulated_workflow suite=6vxx` as "no breakage
  against the base" because the base fails its own gate at seed 0 (Progress, Phase 0; `S/keep/phase0_frozen.md`).
- Phase 1: the side-file functions deleted after the probe; `automask_modes`' uncorrected masked column also drops
  the rim subtraction (one definition of "masked") (Progress, Phase 1).
- Phase 3: the bench derives its envelope dilation as `params%new` does and scores truth inside the record's mask
  (its hand-filled one-layer mask was not decision 11's); an absent crossing floored at 2 smpd as in the
  iterations; stricter record validation after review (Progress, Phase 3).
- Phase 4: A6(b)'s replica corrected to RELION's zero weight from the first `c < 1e-4` (the plan's "to the last
  weighted shell"); the routine was not changed to match. Shell means over the stored half-transform, as RELION
  does. The final displays run at `nthr` (not the master's larger count) so a replay reproduces them. A base
  `merge` of unequal lengths in a log line fixed, since Debug stopped on it (Progress, Phase 4).
- Phase 5: retired names of an earlier generation removed by an allowlist sweep of the stem
  (`remove_stale_final_names`) instead of naming each retired file; the iterations' NU rows kept in the cleanup
  allowlist (section 5 leaves the iterations alone); the tutorial's captured output dated rather than edited;
  four skill files added to the file table (Progress, Phase 5).

## Deviations from the plan

1. **Decision 22's error on an unbound `rec_final_stateSS.mrc`** is narrowed to a directory holding that state's
   record. Read literally it would stop `postprocess` on every class-average final's map, which still copies its
   working map and writes no record, against decision 23 and decision 22's own "every other input keeps today's
   behaviour". Without a record the base's binding of the copy is kept (Progress, Phase 4). **The maintainer may veto.**
2. **A7's sweep case** sits in `simple_commanders_test_highlevel_flex.f90`, not `_msworkflows`: the latter's states
   route runs `refine3D_states`, which has no sweep. Same file-table row (Progress, Phase 4).
3. **`RESOLUTION_FINAL` stays** as one constant for the class-average final's document (decision 23, A1's
   non-waivable identity), so the `rg` exit item of Phase 5 holds for the other four names only (Progress, Phase 5).
4. **A10 not run in Phase 4** (ruling L3): the B bound for the real set is not frozen.

## Behaviour changes a reader may notice

- `rec_final_stateSS.mrc` of a particle final is the unmasked, unregularized full-box average (ruling 6), no longer
  a copy of the working map: map-to-truth correlations that tests report on it drop slightly (states route
  0.9997/0.9851/0.9968 to 0.9879/0.9733/0.9638, reported rows, floors pass).
- A final with `state=s` in a multi-state project no longer leaves a `rec_final` copy of the states it did not
  rebuild (decision 20: a state without products keeps none).
- The final's B is RELION's fit: -111.3 to -116.1 Å² on the five A4 stacks (final tree) against -122.9 to -124.2 Å²
  from the base display path, and -101 to -107 Å² at the finals of `cont_refine3D_1jxy`.

## Open for the maintainer

- **Phase 6**: the real set (ruling L2), `suite=final projfile=<real set>` on both builds, and the side-by-side maps.
- **A10**: agreement with `relion_postprocess` on the five 1JYX delivered sets and the real set; no RELION was
  supplied (ruling L3). It is the maintainer's to run or waive in writing. The delivered sets of the five stacks
  from the final tree are kept in `S/keep/a4_delivered_final/s1..s5` (`SHA256SUMS` beside them).
- **The real-data read** of the maps (section 8). The maintainer moved the note to `completed/` on 2026-12-08
  with it, Phase 6 and A10 still open.
- Deviation 1 above: answered on 2026-12-08 by ruling C1 (the plan's section 4) and implemented the same day:
  class-average volumes get a low-pass and no postprocessing, in their stages, their finals and standalone
  `postprocess` (the policy's section 8a).
- Found and not fixed (outside the file table or pre-existing): `simple_list_files` takes a directory unquoted, so
  a directory with spaces finds no record for replay; states above `nstates` left by an earlier run in the same
  directory are not swept; the GUI's comment in `simple_gui_project_builder.f90` still says a final "moves" its
  displays; `scripts/clean_solve3D_dirs.sh` keeps no `solve3D_manifest.txt` or carried sums (section 5).
