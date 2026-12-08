---
name: simple-main-nu-filt
description: Use when working on SIMPLE's volume-domain NU filter, including candidate costs, local cutoff selection, filtered half maps, the postprocess display map, evidence envelopes, and the lifetime of filter data.
---

# `src/main/nu_filt`: the volume-domain nonuniform filter

Owns `simple_nu_filter` and its submodules: the candidate bank (a static low-pass ladder capped from
the pair's FSC), mask-packed cross-half costs, coarse-to-fine label selection with ordered-label Potts
smoothing, per-label filtering of a pair or a single map, local-cutoff output, and evidence envelopes.
The PCG master uses `nonuniform_filter_state` in `volume/simple_nu_state_filter.f90`. For standalone
half-map filtering, see `exec_nu_filt3D` in `simple_commanders_resolest.f90`. For the display map,
see `run_postprocess` in `strategies/parallelization/simple_postprocess_strategy.f90`.

## Rules

Silent ones first: nothing reports these.

- Run one filter sequence per process at a time. After `setup_nu_dmats`, set the null shell before
  estimating an envelope if the input needs shell calibration. Set any solvent clamp before
  `optimize_nu_cutoff_finds`. Apply the selected labels with `nu_filter_vols` for a half pair or
  `nu_filter_vol` for the display map. With an auxiliary label in the field the single-map call needs
  `vol_aux`, the auxiliary member's form of that map (a particle final passes the classical display);
  without it the call stops.
- `cleanup_nu_filter` after every sequence, on every path: `setup_nu_dmats` stops when the previous
  pair's clamp or null shell is still set (it does not clear them).
- The source pair of `nu_filter_vols` stays alive and unchanged from setup to composition: it is
  filtered again per label, and the composed voxels must be the candidates scored. Keep
  `prepare_nu_candidate_fts`/`filter_nu_candidate` and `compose_nu_labels_from_volume` on one taper,
  transform and Butterworth filter.
- Label index runs coarse to fine; an auxiliary pair is appended last, only at or beyond the finest
  retained rung, at that rung's Potts coordinate. The level loop, the Potts cap (a voxel only moves
  coarser), the clamp (label 1) and the handoff (`get_nu_filter_bank_finest_lp`, the last label)
  depend on that order.
- The NU domain is the sphere `setup_nu_dmats` builds from `mskdiam`; callers never pass a density
  mask as support. Costs are mask-packed (`nu_mask_vox` order): nothing outside the sphere enters the
  noise level, smoothing or selection; it is composed at the coarsest label. Exact zero/zero voxels
  (a PCG density support) are kept out of the noise level and evidence calibration.
- Units: `lowpass_limits`, `mskdiam`, `fsc_res`, `amsklp`, envelope lengths in Angstrom; `cutoff_finds`
  are Fourier indices of the input box; the filter runs at the pair's box (`box_crop` in assembly).
  Without `fsc_res` the bank is uncapped (`nu_filt3D` only).
- The Potts beta is a real OpenMP reduction: label fields repeat at a fixed thread count, not across
  counts. Compare runs at equal `nthr`.
- Both filter calls release the packed candidate-cost matrices before composing the output.
  The selected labels and raw coarsest and best costs (`nu_ev_base`, `nu_ev_best`) remain available
  until `cleanup_nu_filter`. The NU evidence envelope and order mask use those raw costs.
- `src/utils/filter/simple_tent_smooth.f90` is held bit for bit to a reference by
  `test_tent_smooth_exact` here.
- A new timed phase follows `nu_rt_*` (reset in `init_nu_filter`); a new field also goes through
  `get_nu_filter_timings` and `nu_state_filter_timings` (`volume/`) into the `REC_ASSEMBLE` report.

## Where to start

- `simple_nu_filter.f90`: interfaces, tuning constants and their reasons. Bodies: `_bank` (setup,
  selection), `_state` (init, cleanup, packing, clamp), `_potts`, `_apply`, `_stats`, `_envmask`,
  `_ordermask`. See the [algorithm and mask reference](references/algorithm.md).

## Tests

- `build/bin/simple_test_exec test=unit_reconstruction suite=nonuniform_filtering` (about 3 s): closed
  form and noise level, the label field of a two-resolution phantom, composition, the evidence
  envelope, the tent identity, the label field repeated at every processor.
- `suite=order_mask`: the density-domain order fraction, the fine-signal guard (a dense shell with little
  fine signal does not hold the mask, an ordered one stays), tied margins, the envelope's outline in Angstrom
  at two samplings, off paths (a pruned component that holds the signal among them) and the
  constrained/unconstrained twin.
- An order-mask change: `simple_exec prg=nu_filt3D automsk=order` (it writes the `_nu_filt` halves beside its
  inputs) or `simple_test_exec test=automask_modes box_crop=<stage box>` on a membrane-protein pair, at native
  sampling and at the stage box. The two fractions must agree.
- `build/bin/simple_test_exec test=lib_reconstruction suite=postprocess` checks FSC fallback,
  the half-pair density envelope for Guinier fitting, and a particle final's RELION B fit and display recipe.
- `simple_exec prg=nu_filt3D` on a refined half-map pair before and after: `_nu_filt`, `_nu_locres`,
  the `>>> NU` lines. In refinement: the `REC_ASSEMBLE` NU split, `NU AUX MEMBER`, `NU HANDOFF`.
- Behaviour: `simulated_workflow_6vxx` (NU from solve3D stage 5; a robustness profile),
  `cont_refine3D_1jxy suite=nu_handoff`.

## See also

`doc/policies/NU/nonuniform_filtering_policy.md` §8-9 and 12, `doc/policies/3D/automasking_policy.md`;
skills `simple-nonuniform-regularization`, `simple-main-volume`.
