---
name: simple-main-nu-filt
description: Use when working on SIMPLE's volume-domain NU filter, including candidate costs, local cutoff selection, filtered half maps, the local-cutoff map, and the lifetime of filter data.
---

# `src/main/nu_filt`: the volume-domain nonuniform filter

Owns `simple_nu_filter` and its submodules: the candidate bank (a static low-pass ladder capped from
the pair's FSC), mask-packed cross-half costs, coarse-to-fine label selection with ordered-label Potts
smoothing, per-label filtering of a half pair and local-cutoff output.
The PCG master uses `nonuniform_filter_state` in `volume/simple_nu_state_filter.f90`. For standalone
half-map filtering, see `exec_nu_filt3D` in `simple_commanders_resolest.f90`. The filter makes matching references. It tapers their local cutoff using the saved density window under `automsk=density` or the current pair's evidence envelope under `automsk=nu`. A state's display is the classical map of its prior-free average on the sphere
(`write_state_display`, `strategies/parallelization/simple_postprocess_strategy.f90`).

## Rules

Silent ones first: nothing reports these.

- Run one filter sequence per process at a time: `setup_nu_dmats`, `optimize_nu_cutoff_finds`,
  `prepare_nu_reference_envelope` under `automsk=density` or `nu`, `nu_filter_vols`, then the statistics, `_nu_locres` and handoff getters, then `cleanup_nu_filter`.
- `cleanup_nu_filter` after every sequence, on every path: the bank, the label field and the stashed
  auxiliary pair are module state and stay allocated until it runs. The getters read them, so it comes last.
- The source pair of `nu_filter_vols` stays alive and unchanged from setup to composition, and the
  composed voxels must be the candidates scored. Assembly (`nonuniform_filter_state`) passes a
  `nu_filtered_halves` to `setup_nu_dmats`, which keeps the bank's filtered halves for
  `compose_nu_labels_from_kept`; without one (`nu_filt3D`) `compose_nu_labels_from_volume` filters the
  pair again. Both paths give the same words (`test_composition_kept`): keep them on one taper,
  transform and Butterworth filter, and one label order.
- Label index runs coarse to fine; an auxiliary pair is appended last, only at or beyond the finest
  retained rung, at that rung's Potts coordinate. The level loop, the Potts cap (a voxel only moves
  coarser) and the handoff (`get_nu_filter_bank_finest_lp`, the last label) depend on that order.
- The NU domain is the sphere `setup_nu_dmats` builds from `mskdiam`; callers never pass a density
  mask as objective support. The envelope acts after label optimisation. Costs are mask-packed (`nu_mask_vox` order):
  nothing outside the sphere enters the noise level, smoothing or selection; it is composed at the
  coarsest label. Exact zero/zero voxels (a PCG density support) are kept out of the noise level.
- Units: `lowpass_limits`, `mskdiam`, `fsc_res` in Angstrom; `cutoff_finds`
  are Fourier indices of the input box; the filter runs at the pair's box (`box_crop` in assembly).
  Without `fsc_res` the bank is uncapped (`nu_filt3D` only).
- The Potts beta is a real OpenMP reduction: label fields repeat at a fixed thread count, not across
  counts. Compare runs at equal `nthr`.
- `nu_filter_vols` releases the packed candidate-cost matrices before composing the output; the
  selected labels remain until `cleanup_nu_filter`.
- `src/utils/filter/simple_tent_smooth.f90` is held bit for bit to a reference by
  `test_tent_smooth_exact` here.
- A new timed phase follows `nu_rt_*` (reset in `init_nu_filter`); a new field also goes through
  `get_nu_filter_timings` and `nu_state_filter_timings` (`volume/`) into the `REC_ASSEMBLE` report.

## Where to start

- `simple_nu_filter.f90`: interfaces, tuning constants and their reasons. Bodies: `_bank` (setup,
  selection), `_state` (init, cleanup, packing), `_potts`, `_envmask`, `_apply`, `_stats`; module state in
  `simple_nu_filter_vars.f90`. See the [algorithm reference](references/algorithm.md).

## Tests

- `build/bin/simple_test_exec test=unit_reconstruction suite=nonuniform_filtering` (about 3 s): closed
  form and noise level, the label field of a two-resolution phantom, composition, the auxiliary
  member's admission and voxels, both evidence-null regimes, soft cutoffs, the tent identity and threaded repeats.
  `suite=nu_envelope_fallback` checks the fallback and bootstrap masks; `suite=density_cutoff_taper` checks both composed halves against Fourier candidates.
- `build/bin/simple_test_exec test=lib_reconstruction suite=postprocess` checks the display, which this
  folder no longer takes part in: FSC fallback, the half-pair density envelope for Guinier fitting, and a
  particle final's RELION B fit and display recipe.
- `simple_exec prg=nu_filt3D` on a refined half-map pair before and after: `_nu_filt`, `_nu_locres`,
  the `>>> NU` lines. In refinement: the `REC_ASSEMBLE` NU split, `NU AUX MEMBER`, `NU HANDOFF`.
  `test=automask_modes` measures the refinement's density envelope.
- Behaviour: `simulated_workflow_6vxx` (NU from solve3D stage 5; a robustness profile),
  `cont_refine3D_1jxy suite=nu_handoff`.

## See also

`AI_notes/policies/NU/nonuniform_filtering_policy.md` §8-9 and 12, `AI_notes/policies/3D/automasking_policy.md`;
skills `simple-nonuniform-regularization`, `simple-main-volume`.
