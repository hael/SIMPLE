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
- the density window of the reference solve, written as `automask3D_stateNN.mrc`
- the state's display, in memory, from the prior-free average on the sphere
  (`write_state_display`)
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
- `src/main/strategies/parallelization/simple_postprocess_strategy.f90`
  `write_state_display` (the display of an average, called by the PCG master
  and by standalone `postprocess`) and the standalone routes.
- `src/main/volume/simple_vol_pproc_policy.f90`
  `write_classical_display` (applies no mask), `write_final_displays`, the B
  fits, and `state_mask_is_compatible`: box and sampling equality of a state mask.
- `src/main/volume/simple_halfmap_diagnostics.f90`
  Computes FSC and cFAR directly from the supplied pair and reports its solve support.
- `src/main/strategies/search/simple_matcher_refvol_utils.f90`
  Reference preparation for the next iteration's reprojection model.

## Important Current Behavior

- Four roles, never mixed (`automasking_policy.md`, "Four roles, one window
  each"): reconstruction support (the window PCG installs on the reference
  solve; the only use of a density mask in an iteration), FSC measurement (the
  spherical pair in an iteration, `M` on the full-box pair at a final), the
  B-fit envelope (on a copy), the display window (PCG's sphere in an iteration,
  one sphere on the full-box average at a final). No map is tapered twice.
- `automask3D_stateNN.mrc` is the density window PCG installed on the state's
  reference solve, written by the PCG master for inspection; an iteration
  solved on the sphere has none.
- Compatibility is box plus sampling equality, not just dimensions.
- Nonuniform filtering always uses spherical support from `mskdiam`, constructed
  internally by `setup_nu_dmats`.
- Under `automsk=density` iterative PCG solves the shipped maps on the lag-one
  density envelope and the FSC pair on the sphere; that spherical pair's average
  is also the display's source and the source of the next iteration's envelope,
  kept as `recvol_stateNN_sphere.mrc` for both and for a `postprocess` replay. A standalone `reconstruct3D` on a density or explicit
  window solves no spherical pair: its FSC is its window's and it writes no
  display. Matching references are never
  masked, by the sphere or an envelope, and no envelope fixes their NU labels:
  support is provided in the PCG solve and nowhere else. There is no other
  automask mode (`nu` and `order` are removed from the library). A particle final solves on its mask `M` (the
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
- The PCG master writes each state's display in memory after publishing its
  reference set; the distributed master registers state volumes and FSCs in
  `os_out`.
- A `solve3D` stage keeps only its last iteration's display, `_stageNN_pproc`;
  a class-average stage (`postprocess=no`) keeps `_stageNN_lp` instead. Class-average volumes are never postprocessed
  (`final_delivery_policy.md`, section 8a). A class-average final's `rec_final_stateSS_raw_lp` is filtered to the
  measured state FSC resolution; the planned stage LP is only the fallback.
- Every display is the classical `_pproc`: FSC weight, B and low-pass at FSC=0.143 of the prior-free
  average on the sphere, with no mask applied, under every `automsk`, regularization and filter mode.
  The regularized reference is not displayed and the NU display `_pproc_nu` is removed from the library.
  The matching `_nu_locres` stays; a particle final writes none. `postprocess` takes neither `mskdiam`
  nor `imgkind=unfil`.
- A particle final's displays (`_pproc` and its mirror) come from `write_final_displays` on its E, O and
  corrected curve, windowed once by the sphere of the recorded `mskdiam`, B from `final_bfac_fit`
  (RELION's auto_bfac); standalone `postprocess` replays them through the record (`postprocess_final`).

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
- Reusing a density automask as NU support.
- Masking a display in postprocessing (a second taper on a map PCG windowed), or
  making a display from a map solved on a density window.
- Having assembly or table code produce matcher references instead of the
  strategy's reprojection model.
