# NU filter: algorithm and masks

Reference for `src/main/nu_filt`; the rules are in the guide (`../SKILL.md`). The design and its
rationale are `AI_notes/policies/NU/nonuniform_filtering_policy.md` §8-9 and 12; the assembly order and
the ML coupling are skill `simple-nonuniform-regularization`.

## Bank (`setup_nu_dmats`, `init_nu_filter`)

- Static ladder `lowpass_limits` = 20, 15, 12, 10, 8, 6, 5, 4 A (`simple_nu_filter_vars`). With
  `fsc_res` the rungs at or coarser than `fsc_res/NU_BANK_FSC_HEADROOM` (1.5) are kept, at least two;
  without it (`nu_filt3D`) the ladder is uncapped. At most `NU_DMAT_CANDIDATE_CAP` (24) labels.
- The auxiliary pair (the ML-regularised halves, `ml_reg=yes`; in assembly its resolution is the
  state's FSC=0.143) is stashed as a copy and appended as the last label only when its Fourier
  index is at or beyond the finest retained rung; it shares that rung's Potts coordinate. Otherwise
  the rungs compete alone (the `NU AUX MEMBER` line says which).
- Support: the sphere of `mskdiam` (A) on the input grid, packed once (`nu_mask_vox`).
- Each candidate pair is filtered from the transforms of the edge-tapered halves
  (`prepare_nu_candidate_fts`, `filter_nu_candidate`: taper `COSMSKHALFWIDTH`, Butterworth) and
  scored at once: the squared cross-half prediction error at one global noise level
  (`image%nu_objective`, `nu_objective_noise_scale` over the observed support). No candidate volume
  is kept. Stored mask-packed: raw costs `raw_dmats_mask`, costs smoothed at each candidate's own
  radius `dmats_mask` (radius 0.5 x 3 x lowpass, at most 30 A) and the smoothing norm `norms_mask`.

## Labels (`optimize_nu_cutoff_finds`, `_potts`)

- Coarse to fine, like for like: at level `l` the incumbent and candidate `l` are both smoothed at
  `l`'s radius from the raw costs; `l` wins only when strictly cheaper. `l`'s own column is the
  setup's `dmats_mask` and its norm the setup's `norms_mask` (`load_nu_smooth_norm`): neither is
  smoothed again.
- All voxels in the sphere compete. `clamp_nu_filtmap_labels` bounds the winning labels to the bank after the sweeps.
- Ordered-label Potts: 26-neighbourhood, 8 colours walked as packed per-colour voxel lists, at most
  6 sweeps; beta = 2 x the mean gap between the best and second-best cost (a real reduction); a
  voxel moves only to a label no finer than the one it entered with. Adjacent ladder steps are free,
  larger jumps pay a linear-quadratic hinge. It is part of the algorithm, not a user mode.

## Composition

`nu_filter_vols` tapers, transforms and filters each half of the setup pair. The coarsest filter
seeds the whole grid. An integer label takes its selected candidate. A fractional label blends the two neighbouring
candidates, using the corresponding stashed half when one candidate is ML.

The filter composes half pairs only. No display goes through it: `postprocess`, the iterations and a
particle final write the classical `_pproc` (`volume/simple_vol_pproc_policy.f90`,
`AI_notes/policies/3D/final_delivery_policy.md`), and a particle final runs no NU filter at all.

## Masks

- The sphere of `mskdiam` is the only NU domain; callers never pass a density mask or a logical
  envelope as support.
- Both `automsk=density` and `nu` use density support in PCG. Iteration FSC uses the prior-free
  halves solved on the sphere. Assembly records the installed density window as `automask3D_stateNN.mrc`.
- Under `automsk=density`, the local cutoff uses the published density window, including a bootstrap
  replay window. If the PCG solve had only a sphere, assembly builds and saves the taper envelope
  from the current prior-free average.
- Under `automsk=nu`, the raw cross-half gain over rung 1 supplies the evidence. Calibration uses the
  observed sphere on bootstrap, or the full-weight PCG dilation ring for a constrained pair. An invalid
  null or empty segmentation falls back to the conservative density envelope. Assembly writes the
  envelope it used as `nu_envmask3D_stateNN.mrc`.
- A voxel of weight `w` and winning rung `j` uses bank coordinate `1 + w*(j-1)` before composition.
  The core keeps its winner and every zero-weight voxel takes rung 1 throughout the grid. `_nu_locres`
  reports the corresponding cutoff in Å. The global matching handoff still uses the finest bank member.

## Timings and logs

Under `L_BENCH_GLOB` the sequence accumulates `nu_rt_filtering`, `_objective`, `_optimise` (of it
`_opt_levels` and `_opt_potts`) and `_compose`, reset in `init_nu_filter`; `get_nu_filter_timings`
feeds `nu_state_filter_timings` and the `REC_ASSEMBLE` report. Assembly times envelope generation and application in `timings%envmask`. `set_nu_filter_report` and
`NU_DEV_OUTPUT` persist across sequences.
