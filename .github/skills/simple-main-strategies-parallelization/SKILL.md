---
name: simple-main-strategies-parallelization
description: Use when working in SIMPLE's src/main/strategies/parallelization: the create_*_strategy shared-memory, distributed-master and worker strategies (refine3D, refine2D, reconstruct3D and PCG, make_cavgs, cls_expansion, flex_pca, calc_pspec, preprocess, motion_correct, ctf_estimate, pick, extract, reextract, fractionate_model), the distributed master's iteration, sample draw, readout merge and project writes, and the master steps on its own (params, build): the PCG master, cavgassemble_exec, commit_sigma2_exec.
---

# `strategies/parallelization`: execution strategies and the master's steps

Owns how a program runs: `create_<x>_strategy(cline)` picks shared memory or the distributed master
(refine2D/refine3D: `nparts` given and `part` not), the iteration, the scheduling of workers
(`qenv%gen_scripts_and_schedule_jobs`) and the master's steps on its own `(params, build)`:
the PCG master (`rec3D_master_exec`), `cavgassemble_exec`, `commit_sigma2_exec`, and the merge of the parts'
readout records (`merge_prob_readouts`, in part order). A worker's pass is the matcher (`search/`), the
probabilistic alignment included; the class sums are `class/`, the sigma2 store `sigma2/`, the volumes `volume/`.

## Rules

Silent ones first.

- Draw, write, then schedule. The master draws the iteration's sample once over the whole project
  (`sample_ptcls4prob3D/2D` in the probabilistic modes, always; otherwise `sample_ptcls4iter3D`/
  `sample_ptcls4update2D` under `master_draws_sample3D/2D`) and writes the particle field before the workers start. A worker's `sample4update_reprod` takes the latest
  sampling in the file: an unwritten draw makes it reproduce the previous iteration's sample without error.
  Master and workers decide with the same `master_draws_sample*` on the same command line: change it there.
- The probabilistic parts draw on keys of the run's seed and `which_iter`. The owner fixes the seed before any
  part (`adopt_run_seed`, in both strategies' `initialize`); job scripts export `SIMPLE_SEED`
  (`write_seed_export`); the master sets `which_iter` and `prob_beta` in the job description (refine2D also `trs`
  when the command line has none). A part given other values draws differently without error.
- refine3D master (`distr_execute_iteration`): model (`materialize_reprojection_model_master`) -> sample and
  field write (`sample_ptcls4prob3D` and, under `topk > 1`, the insertion cone's report) -> remove partials,
  `prepare_canonical_sigma_update` -> workers -> `merge_prob_readouts` (probabilistic modes) ->
  `merge_algndocs(write=.false.)` (`.true.` when a follow-up pass comes next; the follow-up reproduces that sample) ->
  the PCG master (`assemble_refine3D_rec(write=.false.)`) -> `out` written before
  postprocessing -> convergence -> `commit_sigma2_exec` -> one field write. Under `sigma_commit_deferred=yes`
  (an `internal:` key, ruled to be retired) the last iteration leaves its ranges uncommitted for the caller
  that set it (`commit_deferred_sigma_update` in solve3D). refine2D master: readout records and class-sum
  contributions deleted (`cleanup_distributed_iteration_artifacts`), carry-over check
  (`carryover_needs_full_update`), sample (probabilistic: `prob_beta`, and `trs` when unset, into the job
  description), sigma2 prepare, workers, `merge_prob_readouts`, `merge_algndocs`,
  `run_distributed_cavg_assembly`, commit, convergence (it reads the `res` that `cavger_gen2Dclassdoc`
  writes), the field in `distr_finalize_iteration`.
- The blend, the sigma2 commit and convergence read the master's particle field in memory: merge first.
- Shared-memory refine3D rebuilds `params` and the builder from the file every iteration: a field change
  not written by `inmem_finalize_iteration` is lost. The commanders it runs read the file: write the field
  before them (the follow-up branch's writes). The
  probabilistic pipeline runs inside `refine3D_exec` on the in-memory project.
- One write of the particle field per iteration; the extra writes are listed in the policy's section 8: add
  none. Write segments (`write_segment_inside`) mid-run; after a full read call `update_projinfo`.
- A `<x>_exec` never calls `params%new` or reseeds; `run_<x>` and the strategies' `initialize` build them.
- The students (`simple_strategy_class_student.f90`, `simple_strategy_pose_student.f90`) learn the physical
  posterior (`prob_beta` 1; learn audits every row against it) and refine shifts only after the prediction: the
  class student over its shortlist (`simple_class_student_align`), the pose student over the cone's directions and
  their mirrors against the training set's map (`simple_pose_student_align`). The pose student's training and
  predicted particles are centred by the solve2D before solve3D (in the stream the class student's alignment gives
  the 2D shifts); predicting on raw picks was measured and rejected (`docs/algorithms/pose_student.md`).
- `predict_poses`' distributed master bootstraps sigma2 in its own process (`nparts` off that command line): a
  bootstrap over the parts sums the spectra in another order, and the master no longer equals shared memory.
- Do not import a concrete commander module into a strategy module beyond those frozen in
  `scripts/house_profile.py` (`FROZEN`), whose list only shrinks.
  A nested reconstruction calls the strategy routine `run_rec3D(cline)` (`simple_rec3D_strategy.f90`), whose
  thin wrapper is `commander_rec3D`.

## Where to start

- `simple_convergence.f90` owns the per-iteration statistics and stopping decisions for both
  refine strategies. Call `check_conv2D` or `check_conv3D` once per iteration in the run
  directory. They write `STATS_FILE` there (`check_conv3D` reads it first) and can widen
  `params%trs` unless the command line pins it. Shared-memory refine3D rebuilds its parameters
  each iteration. Keep persistent settings on the command line and history in the convergence object.
- `simple_refine3D_strategy.f90`, `simple_refine2D_strategy.f90`: both modes; `distr_execute_iteration` is the
  master's order. `simple_rec3D_exec.f90` (worker, master), `simple_cavgassemble_strategy.f90`,
  `simple_strategy_sigma2.f90`: the master steps and their `run_<x>`. The sample draws and the run seed are in
  `search/simple_matcher_smpl_and_lplims.f90`; `merge_prob_readouts` is in
  `pftc/simple_eul_prob_tab_utils.f90`.
- `simple_sigma2_bootstrap.f90` (`ensure_sigma2_for_iteration`, the one rebuild entry of the sigma2 store),
  `simple_exec_helpers.f90` (restarted, scripted and asynchronous execution, the master's thread count) and
  `simple_projfile_utils.f90` (merging, repairing and relocating project files).
- `simple_rec3D_*`: reconstruct3D (strategy, service, PCG, wave; PCG is the only 3D reconstruction). Preprocessing strategies share one pattern:
  mic-row part documents merged by `merge_algndocs`; extract-type steps assemble part projects.
- `simple_strategy_*_student.f90` and `simple_strategy_student_common.f90`: the class and pose students' learn
  and predict passes (network in `learn/`); `docs/algorithms/class_student.md`, `docs/algorithms/pose_student.md`.

## Tests

- `test=unit_cart_align3D suite=pose_statistics` covers the 2D and 3D convergence decisions.
- `build/bin/simple_test_exec test=unit_cart_align3D suite=local_staging` (half-map staging in the local modes of refine3D_auto),
  `unit_reconstruction suite=rec3d_backend`, `unit_motion suite=fraction_dose_metadata`;
  `lib_reconstruction suite=fractional_reconstruction`, `wave_reconstruction`, `fraction_dose_export` (nightly).
- No tester runs a master step on its own `(params, build)`, nor `merge_prob_readouts` or the readout records'
  I/O: the workflow checks of `simple-main-strategies` cover them.

## See also

`AI_notes/policies/layering_and_project_ownership_policy.md` (sections 3-5, 8), `AI_notes/policies/3D/refine3D_policy.md`
sections 3-4, `AI_notes/policies/2D/solve2D_policy.md` section 3; skills `simple-main-sigma2`, `simple-main-class`,
`simple-frac-update-trailing`.
