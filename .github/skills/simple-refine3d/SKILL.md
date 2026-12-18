---
name: simple-refine3d
description: Use when working on SIMPLE's refine3D workflow, including CLI/UI entrypoints, the thin commanders and the strategy routines they wrap (refine3D strategy, the PCG master, commit_sigma2_exec), the distributed master as project owner and its sample draw, the per-iteration reprojection model, the probabilistic batch pipeline of refine3D_exec (dense/neighbourhood tables, keyed draws, readout records), 3D search and matcher strategies, the particle buffer and partial reconstruction, volume assembly, automasking, nonuniform filtering, multi-state behavior, distributed execution, and related solve3D refinement code paths.
---

# SIMPLE Refine3D

This is the single 3D refinement skill. Treat `refine3D` as a layered
fixed-point workflow: commanders choose the route, strategies control iteration,
execution mode and the reprojection model, matcher/search modules update
particle poses and write partial reconstructions, and the PCG master
owns assembled-volume work.

## Start Here

1. `AI_notes/policies/3D/refine3D_policy.md`
2. `src/main/ui/simple/simple_ui_refine3D.f90`
3. `src/main/exec/simple_exec_refine3D.f90`
4. `src/main/commanders/simple/simple_commanders_refine3D.f90`
5. `src/main/strategies/parallelization/simple_refine3D_strategy.f90`
6. `src/main/strategies/search/simple_strategy3D_matcher.f90`
7. `src/main/strategies/parallelization/simple_rec3D_exec.f90`
8. `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` (the batch pipeline's table)

For deeper navigation, read:

- `references/refine3d-code-map.md`
- `references/bayesian-model.md`
- `references/volume-postprocessing.md`

## Ownership Map

- `src/main/refine3D/` holds the `refine3D_auto` workflow controller, the `refine3D_states`
  controller, the frequency-stage plan and the in-place FLEX state initialization. The latter
  also serves the `nstates`-initialized state sweep and its hard-label or soft-weight policy.
  The external-reference pose initialization and final reconstruction are shared with solve3D.
- The startup handoff lives beside the controllers. If `refine3D_startup%begin_iteration` sets
  a full first update in `params` and `cline`, every iteration path must call `finish_iteration`
  to restore the requested sampling. Run `test=unit_cart_align3D suite=startup_state`.
- UI/CLI contract: `ui`, `exec`, `simple_cmdline`, `src/main/params/simple_parameters.f90`
- Top-level command: `simple_commanders_refine3D.f90` (thin; `create_refine3D_strategy`)
- Iteration, execution mode, reprojection model: `simple_refine3D_strategy.f90`
- Particle-domain update/search: `refine3D_exec` in `simple_strategy3D_matcher.f90` and neighboring `search/` modules
- Probabilistic alignment: the batch pipeline in `refine3D_exec` (`begin_pipeline`, `pipeline_batch`; tables `search/probabilistic/simple_eul_prob_tab.f90`, `simple_eul_prob_tab_neigh.f90`); the sample is the project owner's (`sample_ptcls4prob3D`)
- Volume assembly: the PCG master `rec3D_master_exec` (`simple_rec3D_exec.f90`), called through `assemble_refine3D_rec`
- Sigma2 commit: `commit_sigma2_exec` (`simple_strategy_sigma2.f90`)
- `simple_final_rec.f90` owns the native-sampling final reconstruction and its add-on variant.
  Save pending project edits before `calc_final_rec` rereads the project into the caller's
  `spproj` and writes the `out` segment. `prep_final_rec_cline` constructs a fresh child
  command line, so forward settings the final needs there. Its layout keys are `final_rec_layout`'s:
  the threads that were given, or `nthr=0` with `ncpus` for a count left out, so that the final's
  parts divide the cores as the refinement's did. A particle final sets `filt_mode=none`.

## Strategy Routines And The Project Owner

- The PCG master and `commit_sigma2_exec` run on a caller's
  `(params, build)`. They do not run `params%new`, set their own thread count (the
  caller restores its own) and draw random numbers without reseeding; the
  probabilistic routes draw on the keyed generator (`simple_rnd`), which no
  reseed moves. The PCG master sets `params%vols`, `vols_even`, `vols_odd`.
- `commander_commit_sigma2` (`simple_commanders_euclid.f90`) is a thin
  `execute(cline)` wrapper (`run_*`) for shared-memory `refine3D` and other
  command-line callers. Put new logic in the routine, not the wrapper.
- The distributed master owns its project. It builds the reprojection model on
  its own builder (`materialize_reprojection_model_master`: general toolbox and
  segment reads plus `update_projinfo` at the first iteration only), draws the
  iteration's sample (`sample_ptcls4prob3D`, keyed, under `refine=prob*`; else
  `sample_ptcls4iter3D` when `master_draws_sample3D` holds), merges the parts'
  readout records in part order (`merge_prob_readouts`) and runs the PCG
  master (`assemble_refine3D_rec(write=.false.)`) and the sigma commit on it. It writes the
  particle field once before the workers, once after the merge only when a
  follow-up pass comes next, and once at the end of the iteration;
  `merge_algndocs(..., write=.false.)` merges in memory; `out` is written once,
  before postprocessing. The PCG master additionally writes the particle field
  once at the end of its call (`rec3D_master_exec` has no
  `write` flag). Workers read only the file. Do not add project rereads, a
  second kept builder, or further project writes on this path.

## Conceptual Boundary

- Particle-domain work: sampling, candidate generation, matching, pose/state updates, partial reconstructions
- Volume-domain work: assembly, the PCG solve, even/odd handling, automask, nonuniform filtering, merged outputs

Preserve that split when refactoring.

## Working Rules

- Keep commanders thin, strategies iteration-focused, matcher/search modules
  search-focused, and numerical modules implementation-focused.
- Keep shared-memory and distributed refine3D behavior aligned.
- Use `parameters` as parsed workflow state. After `params%new(cline)` or a
  builder initializer, read parsed values from `params`; use `cmdline` mainly
  for pre-parse defaults and child command construction.
- Let project metadata own native sampling. Child command lines should not set
  native `box`/`smpd` or redundant `smpd_crop`; pass `box_crop` only for a
  deliberate crop.
- Keep command-line contracts registered in `src/main/params` before passing new
  keys on SIMPLE command lines.
- Use "probabilistic" precisely. SIMPLE uses probabilistic candidate generation
  and assignment with hard orientation/state updates in key paths; do not call a
  path full soft-assignment EM unless the code actually does that.
- The strategy materializes the iteration's reprojection model from the current
  Cartesian volumes (`reprojection_model_{even,odd}.bin`; prepared Cartesian
  references `cart_refvols_{even,odd}.bin` when a Cartesian pass runs). Its
  header is the authority for the matching band. Volume assembly never
  refreshes matcher references.
- Preserve the particle read contract (`AI_notes/policies/particle_read_path_policy.md`):
  a 3D search pass reads its share once into the pass buffer
  (`fill_pass_buffer`, `simple_matcher_ptcl_io.f90`), and the reconstruction
  after the assignment barrier copies from it. With `box_crop < box` the search
  batches keep cropped observations as records (`open_record_buffer`,
  `put_record`, `seal_record_buffer`) and the reconstruction takes
  them (`take_records`, `get_rec_observation`). Over budget the buffer stays
  empty and each phase reads the stacks once; outputs are the same.
- Preserve artifact handoffs: the parts' readout records
  (`prob_readout_part<NN>.txt`, `refine=prob*`), partition-local partial
  reconstructions, the reprojection model files, state volumes, even/odd
  volumes, FSC outputs, state automasks and trailing chains are workflow
  contracts.
- A `solve3D` stage writes one volume per state, its last iteration's display
  (`_stageNN_pproc`; `save_stage_volumes`), or
  `_stageNN_lp` for class averages, which are never postprocessed; add no other
  per-stage volume. A particle final delivers exactly the set of
  `AI_notes/policies/3D/final_delivery_policy.md` (`simple_final_halfmaps`); only a
  class-average final writes `_raw_lp` (measured state FSC resolution, stage LP as fallback).
- For multi-state `solve3D` with `pgrp_start != pgrp`, keep the symmetry-axis
  search and symmetrization state-local.
- Particle `refine3D refine=prob_neigh` with `cont_view=lm` solves one seed per
  active state on that state's B-spline half-map (a keyed draw among the state's
  up to `topk` seeds), then draws across states. The geometric and image-scored
  modes support multiple states. The solver uses one coarse grid
  (`nspace_sub=nspace`). The matcher commits the drawn solution with the
  particle's whole weight (no extras, no insertion cone under `cont_view`) and
  uses its section for sigma2. See `refine3D_policy.md`.

## Adjacent Files Worth Reading

- `AI_notes/policies/3D/automasking_policy.md`
- `AI_notes/policies/3D/final_delivery_policy.md` (a particle final: mask, corrected FSC, displays, set)
- `AI_notes/policies/3D/reconstruct3D_policy.md`
- `AI_notes/policies/3D/separate_alignment_and_reconstruction_for_multistate_peak_mem_reduction.md`
- `AI_notes/policies/NU/nonuniform_filtering_policy.md`
- `src/main/strategies/search/simple_matcher_refvol_utils.f90` (reprojection model)
- `src/main/volume/simple_halfmap_diagnostics.f90`
- `src/main/nu_filt/*`
- `src/main/pftc/*`
- `src/main/ori/*`
- `src/main/project/*`

## Focused Companion Skills

- For solve3D `nsample`/`update_frac`, `sampled`/`updatecnt`,
  the owner's sample draw and the parts' `sample4update_reprod`, or
  trailing-reconstruction weighting,
  read `.github/skills/simple-solve3d-importance-sampling/SKILL.md`.
- For fractional-update contracts, current partial reconstruction handoffs,
  the trailing accumulator chain or previous chain compatibility, read
  `.github/skills/simple-frac-update-trailing/SKILL.md`.
- For `filt_mode=nonuniform`, `_nu_filt` reference products, spherical NU
  support, independent automask consumers, or `simple_nu_filter` changes, read
  `.github/skills/simple-nonuniform-regularization/SKILL.md`.

## Common Traps

- `refine3D` file references in docs may use logical names; verify real paths under `strategies/parallelization`, `strategies/search` (`search/probabilistic` for the tables), and `volume/`.
- Shared-memory and distributed routes should differ in launch/orchestration, not scientific ownership boundaries.
- The PCG master is the execution site for expensive volume-domain work; keep it out of the refine3D strategy's iteration code, the matcher and the commander wrapper.
- `execute_from_project`, `execute_hand_on` and the builder's `spproj_src` are gone; do not reintroduce a handed-on project.
- The distributed master draws each iteration's sample over the whole project when `master_draws_sample3D` holds (every `refine=prob*` pass, `sample_ptcls4prob3D`, keyed; else a fractional pass other than the follow-up, `update_missing`, `eval` or `sigma`) and writes it before the parts; they reproduce it with `sample4update_reprod`. Shared memory draws in `refine3D_exec`.
- There is no global table and no part file: a batch's rows (`batch_rows(nrefs, i_first:i_last)`, the active states' references only) live from `fill_tab_range` to `assign_batch`; what lives across batches is the part's per-particle state (`assgn_map`, `temps`, the seed shifts), the insertion table and the readout counts, from `open_assignment` to `close_assignment`.
- `refine=cont` is the Cartesian pass (`strategy3D_cont`, `src/main/cftc`): it refines the stored poses within the rotation bound `athres_cont`. `pose_cont=yes` in a discrete mode makes the iteration strategy follow each discrete pass with a `refine=cont` refinement over the same sample; `refine=cont pose_cont=yes` on a command line is refused. A `refine=cont` run converges by its own motion rule (`check_cont_conv`, `pose_cont_status` slot 42).
- `refine=prob_state`, `refine3D_states pose_policy=fixed`, the `flex` key and docked `solve3D`/`solve3D_cavgs` are retired with no aliases: `flex_pca` is the only state initializer of `refine3D_states` (state-0/1 input, `nstates>=3`), and multi-state `solve3D` (`nstates>1`) refines independent states.
- The project's Euler triplets are normalised (`set_euler`): at e2 = 0 or 180 (the reference spiral's north pole outside D, O and I, and under C its south pole) e3 is 0 and the in-plane angle sits in e1. Read a stored pose's in-plane angle about its grid direction (`euler_about_ref`) and never give a stored pose's e1, e2 a new e3 without re-expressing it first (`simple-main-ori`).
