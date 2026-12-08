# Volume Postprocessing And Volume Assembly

## Scope

Use this note when the task involves volume assembly (the PCG master),
automasking, half-map diagnostics, or nonuniform filtering.

## Current Policy Boundary

Volume assembly is the execution point for assembled-volume work in every
refine3D execution mode.

That includes:

- reduction of the parts' raw PCG accumulators
- trailing reconstruction in the accumulator domain
- the PCG solve of the even/odd pair (base pair, ML regularization)
- FSC, cFAR and resolution fields from the prior-free base halves (at a particle
  final the FSC is the corrected curve of the full-box pair, `final_measurement`)
- merged-volume creation
- density envelope generation under `automsk=density|nu|order`
- nonuniform filtering (`simple_nu_state_filter`) and the NU matching
  low-pass handoff (not at a particle final: `filt_mode=none`, and
  `remove_iteration_nu_products` deletes the last iteration's)

This is deliberate. The expensive shared-memory work is centralized so
shared-memory and distributed refine3D stay behaviorally aligned.
`simple_refine3D_strategy.f90` dispatches assembly and later postprocessing but
does not absorb restoration or filtering logic. Volume assembly does not make
matcher references: the strategy projects the next reprojection model from the
volumes it writes.

## Main Code Paths

- `src/main/strategies/parallelization/simple_rec3D_exec.f90`
  The PCG master (`rec3D_master_exec`) on a caller's
  `(params, build)`, called through `assemble_refine3D_rec` in the refine3D
  strategy, and `filter_rec_nonuniform_maps` for its NU handoff.
- `src/main/volume/simple_nu_state_filter.f90`
  The NU competition of a state.
- `src/main/volume/simple_vol_pproc_policy.f90`
  `state_mask_is_compatible`: box and sampling equality of a state mask.
- `src/main/volume/simple_halfmap_diagnostics.f90`
  Computes FSC and cFAR directly from the supplied pair and reports its solve support.
- `src/main/strategies/search/simple_matcher_refvol_utils.f90`
  Reference preparation for the next iteration's reprojection model.

## Important Current Behavior

- State masks are named `automask3D_stateNN.mrc`.
- Compatibility is box plus sampling equality, not just dimensions.
- Nonuniform filtering always uses spherical support from `mskdiam`, constructed
  internally by `setup_nu_dmats`.
- Iterative PCG uses density support; the selected density, NU or order envelope
  masks the matching references. A particle final solves on its mask `M` (the
  density envelope of the full-box average, or the `mskfile`; the sphere only under
  `automsk=no` without one). Focused PCG with an explicit `mskfile` requires `automsk=no`.
- `automsk=tight` is a real policy value (Otsu tightness) and should not be
  silently collapsed away; NU refinement rejects it.
- The NU source halves are the restored halves kept in memory as written.
- Every PCG assembly writes the base pair as `recvol_stateNN_{even,odd}_unfil.mrc` beside its map.
- A state without particles in a multi-state run is dropped and
  its previous volume, halves and FSC are carried forward unchanged.
- Assembly records `res`, `res05`, `cfar`, `lp` (NU handoff) and `lp_est` in
  the particle field; on the distributed master they stay in memory for the
  matching low-pass refresh, convergence and sigma commit.
- The distributed master runs per-state `postprocess` after assembly and
  registers state volumes and FSCs in `os_out`.
- A `solve3D` stage keeps only its last iteration's display, `_stageNN_pproc_nu`
  with NU or `_stageNN_pproc` without; a class-average stage (`postprocess=no`)
  keeps `_stageNN_lp` instead. Class-average volumes are never postprocessed
  (`final_delivery_policy.md`, section 8a). A class-average final's `rec_final_stateSS_raw_lp` is filtered to the
  measured state FSC resolution; the planned stage LP is only the fallback.
- No `_pproc_nu_locres` is written, standalone included: the display cutoff field
  only filters `_pproc_nu`. The matching `_nu_locres` stays. A particle final's
  display cutoffs are `rec_final_stateSS_nu_locres.mrc` (`write_final_displays`).
- A particle final's displays come from `write_final_displays` on its E, O, M and
  corrected curve, B from `final_bfac_fit` (RELION's auto_bfac); standalone
  `postprocess` replays them through the record (`postprocess_final`).

## Architecture Guardrails

- Keep the PCG master as the executor of assembled-volume work.
- Route changes to ML ordering, FSC handling, trailing reconstruction or LP-set
  behavior through the PCG master's per-state path rather than duplicated
  branches.
- Report the support used for the base solve alongside the FSC.
- Preserve state-specific artifacts and naming conventions.

## Common Mistakes

- Reintroducing postprocessing logic into refine3D strategy code.
- Making volume assembly write or reread the project on the distributed
  master's path.
- Using a mask compatibility rule in one place and a different one somewhere else.
- Reusing a density automask or future NU-evidence envelope as NU support.
- Sending a correlation-derived NU-evidence envelope into FSC correction.
- Having assembly or table code produce matcher references instead of the
  strategy's reprojection model.
