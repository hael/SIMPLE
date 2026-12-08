# NU filter: algorithm, masks and fixed policy

Reference for `src/main/nu_filt`; the rules are in the guide (`../SKILL.md`). The design and its
rationale are `doc/policies/NU/nonuniform_filtering_policy.md` §8-9 and 12; the assembly order and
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
  radius `dmats_mask` (radius 0.5 x 3 x lowpass, at most 30 A), the smoothing norm `norms_mask`, and
  the raw coarsest and best costs `nu_ev_base`/`nu_ev_best` for the envelope.

## Labels (`optimize_nu_cutoff_finds`, `_potts`)

- Coarse to fine, like for like: at level `l` the incumbent and candidate `l` are both smoothed at
  `l`'s radius from the raw costs; `l` wins only when strictly cheaper. `l`'s own column is the
  setup's `dmats_mask` and its norm the setup's `norms_mask` (`load_nu_smooth_norm`): neither is
  smoothed again.
- The background clamp (armed by `set_nu_solvent_envelope`) sets support voxels outside the envelope
  to label 1 before and after the Potts sweeps; the sweeps re-optimise from the costs and would
  erode a one-time override.
- Ordered-label Potts: 26-neighbourhood, 8 colours walked as packed per-colour voxel lists, at most
  6 sweeps; beta = 2 x the mean gap between the best and second-best cost (a real reduction); a
  voxel moves only to a label no finer than the one it entered with. Adjacent ladder steps are free,
  larger jumps pay a linear-quadratic hinge. It is part of the algorithm, not a user mode.

## Composition

`nu_filter_vols` tapers, transforms and filters each half of the setup pair. The coarsest filter
seeds the whole grid. Each support voxel takes its selected filter, with auxiliary-label voxels
copied from the stashed pair.

`postprocess` selects the cutoff field on the state's unregularized halves with a fresh density
clamp. It applies one capped B-factor and FSC weighting to their average, then calls `nu_filter_vol`
to apply the local Butterworth cutoffs to that single map; the cutoff field is not written. A particle
final's NU display (`write_final_displays`) runs the iterations' bank on the final's full-box halves: the
ladder cut from the corrected curve's crossing `d` and an auxiliary member at `d`, with the final mask as
clamp. The auxiliary member is the classical display: scored as the halves times the corrected curve,
composed (`vol_aux`) as the average weighted by `sqrt(2c/(1+c))` and B from `final_bfac_fit` (no cap, no
low-pass), which is also the map the rungs filter. Its cutoffs are written as
`rec_final_stateNN_nu_locres.mrc` (`doc/policies/3D/final_delivery_policy.md`).

## Masks

- The sphere of `mskdiam` is the only NU domain; callers never pass a density mask or a logical
  envelope as support.
- All active automask modes use the lagged density envelope for iterative PCG support.
  FSC uses the prior-free base halves directly (a particle final uses its corrected curve). The NU filter writes the current pair's density
  envelope as `automask3D_stateNN.mrc`. Under `automsk=density`, and as the `nu` fallback,
  this envelope clamps the filter background and multiplies the `_nu_filt` references.
- `automsk=order` keeps the density clamp and derives `E` times the soft envelope of the ordered set
  (evidence margin at the guarded quantile over the observed density core, closed by the evidence
  envelope's morphology in Angstrom at the pair's sampling) from current evidence. Subtract the density
  skirt median before applying it. A particle final builds no order mask: it solves on its own mask.
- The order guard: the smallest fraction whose ordered voxels, less the components the envelope prunes, keep
  `NU_ORDER_KEEP` of the core's cross-half signal finer than the coarsest candidate (the composed halves minus
  that candidate's low-pass). It reads no NU label and no FSC resolution, on purpose: a micelle is as dense as
  the protein, the label levels form a shell of micelle around a small membrane protein, and which levels count
  as resolved changes with the box. A pruned component moves the scan on; it does not turn the mask off.
- The NU-evidence envelope (`nu_envmask3D_stateNN.mrc`, `write_nu_evidence_envmask`) is a
  diagnostic under `automsk=density`; under `automsk=nu`, when valid, it is the clamp and reference mask
  and the reference mask. A particle final registers its density mask as `vol_msk` under every
  `automsk` and builds no evidence envelope. Which mask plays which role is decided in `nonuniform_filter_state`.
- An envelope-constrained base pair (PCG density support) gets a Euclidean null shell
  (`set_nu_evidence_null_shell`: labels free on the density envelope, null statistics on its
  dilation ring).

## Standalone evidence envelope (`nu_filt3D`)

- Two shape controls only: `nu_msk_sig` (threshold, in null MADs) and `amsklp` (evidence scale, A).
  Fixed policy beside the constants in `simple_nu_filter.f90`: absolute evidence
  (`NU_ENVMASK_RELATIVE`), zero density weight, MRF beta 1, smallest kept component 0.1 of the
  largest; growth 1 A and a 6 A cosine edge, converted to the nearest voxel count at the input
  sampling (at least one).
- With `nu_envmsk=yes`, `nu_filt3D` writes the evidence margin and segments the envelope from it.
  The margin measures how much the best candidate improves on the coarsest before smoothing at
  `amsklp`. A voxel with exact zeros in both halves is excluded from envelope calibration.

## Timings and logs

Under `L_BENCH_GLOB` the sequence accumulates `nu_rt_filtering`, `_objective`, `_optimise` (of it
`_opt_levels` and `_opt_potts`) and `_compose`, reset in `init_nu_filter`; `get_nu_filter_timings`
feeds `nu_state_filter_timings` and the `REC_ASSEMBLE` report. `set_nu_filter_report` and
`NU_DEV_OUTPUT` persist across sequences.
