---
name: simple-main-builder
description: Use when constructing the SIMPLE project and general, 2D or 3D toolboxes, rebuilding volumes, or managing the builder's observation masks in src/main/builder.
---

# Builder

`src/main/builder/simple_builder.f90` owns the project and the general, 2D and 3D toolboxes used by commanders and strategies.
`simple_matcher_ptcl_io.f90` reads particles for the matchers, the class averager, FLEX and the reconstruction:
read sessions, the pass buffer and the record buffer (`AI_notes/policies/particle_read_path_policy.md`).

- The `init_params_and_build_*` entry points call `params%new`. For an explicit build, the order is
  `build_spproj`, `build_general_tbox`, then `build_strategy2D_tbox` or `build_strategy3D_tbox`.
  Pass the existing owner's `build` when a caller already holds the project. When a project
  is required or supplied, `build_spproj` reads the whole file from `params%projfile`.
- `build_general_tbox` begins with `kill_general_tbox`. When the general toolbox already exists,
  that call kills `build%spproj` and nullifies `spproj_field`. Use `new_vols` to remake volumes
  while retaining the project.
- Read derived settings after building. The general toolbox sets `params%nsym` and `params%eullims`.
  The 3D toolbox sets `params%nrots` and adds `proj` to the field.
- The observation mask is per process. A preparation records it with `note_obs_mask`. Partial
  reconstruction, particle-buffer rereads and class restoration recover it with `obs_on_box`.

For toolbox changes, run `simple_test_exec test=units` and `test=simulated_workflow suite=6vxx`.
The project ownership contract is in `AI_notes/policies/layering_and_project_ownership_policy.md`.
