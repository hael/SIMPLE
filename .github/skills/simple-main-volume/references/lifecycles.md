# Volume lifecycles and artifacts

Reference for `src/main/volume`; the rules are in the guide (`../SKILL.md`). Verify a call order
against the callers named here before relying on it.

## The reconstruction (`simple_reconstructor.f90`, `simple_rec_lattice.f90`, `simple_rec_samples.f90`)

`rec_samples` (one set per thread) holds the KB window geometry of a plane or of arbitrary locations on the
padded lattice and gathers from any packed transform; it is `gather_plane`'s gather point by point. FLEX's
model volumes gather through it.

The unknown lives on the native box (`box_crop`, `smpd_crop`); every Fourier operation runs on the
`OSMPL_PAD_FAC`-padded lattice (centre-pad in, centre-crop out). A plane is the full both-sign-`h`
disk of radius `box/2`. CTF at `smpd_crop`, shifts in `box_crop` pixels (`rec_obs_oris`). The
shipped map is `window*u`, the soft support applied once.

Worker (`rec3D_worker_exec`, `accumulate_rec_state_half`), per state and half:
`new(box_crop, smpd_crop, REC_LAMBDA)` -> `set_sym` -> `prep_particles(selection, use_ctf,
weights)` (no noise spectrum) -> `begin_accum` -> `accumulate_batch` per batch ->
`write_raw_accum(state, eo, part, nparts, nptcls, provenance, mass, wset_id)` -> `kill`. Workers
never call `end_accum`.

Master (`prepare_distributed_half_job`): `new` -> support (`set_window_sphere(msk_crop)`, or
`set_window_volume` with the lag-one density envelope or an explicit `mskfile`; never the
NU-evidence envelope) -> `begin_reduction` -> `add_raw_accum` for parts 1..nparts (or the carried
chain through `add_raw_accum_weighted`) -> trailing: `scale_raw_accum`, chain added, chain half
written -> solve3D_addon: frozen set added with weight one (`frozen_accum%add_set_half`, in
`close_distributed_half_job`) -> `end_accum(.true.[, d_raw])` -> `set_op_mode(REC_OP_KERNEL)` -> solve from zero. The
regularised pair: `set_ml_prior(fsc of the base pair)` -> `regularize_finalized(d_raw)` -> the
closed-form shrink (`shrink_by_ml_prior`). Solvent and atomic priors after `end_accum`. The two
halves are prepared serially and solved in `parallel sections` with nested teams.

At a particle final (`final_halfmaps=yes`, `solve_final_pairs`) the base reduction stops at its raw
snapshot; the full-box pair is solved from it, `final_measurement` makes `M` and the four curves, and
the base and regularised pairs are solved from the same snapshot on `M` (the sphere without a usable
mask or under `automsk=no` without a `mskfile`), the prior `c` only when the operator's window is `M`
(`doc/policies/3D/final_delivery_policy.md`).

Raw artifact (`SIMPLE_REC_RAW05`, version 5, sums without shell weights): magic, state, half, part, nparts, nptcls, applied mass, weight-set id,
box, boxpd, padf, lattice, smpd, provenance (`rec_raw_provenance`: pgrp, objfun, iteration, boxes,
samplings, msk, ctf); payload the `h >= 0` half. The chain's provenance leaves out the iteration
and the crop; a smaller previous chain is embedded at constant field of view.

## Artifacts written here

Names come from `src/defs/simple_refine3D_fnames.f90`; assembly decides when.

| artifact | writer | reader |
| --- | --- | --- |
| `rec_raw_stateNN_{even,odd}_partPP.bin` | `reconstructor%write_raw_accum` | master `add_raw_accum` |
| `rec_trail_stateNN_{even,odd}.bin` + `rec_trail_stateNN.txt` | PCG master, `trail_chain_manifest` | PCG master, refine3D_local staging |
| `frozen_stateNN_boxBBBB_{even,odd}.bin`, `carried_*` + manifests | `frozen_accum` (`write_set_half`) | `add_set_half`, `import_set` |
| state volume, halves, `_unfil`, `fsc_stateNN.bin`, `RESOLUTION_STATENN` | assembly through `simple_halfmap_diagnostics` (at a particle final the FSC is `final_measurement`'s corrected curve, no `RESOLUTION_` file) | matchers, postprocess, final rec |
| `<vol>_support.txt` | `write_support_provenance` | postprocess (FSC weighting and the current density skirt) |
| `<vol>.provenance` (`.pending` while writing) | `begin_/publish_reference_set` | refine3D_local |
| `_nu_filt`, `_nu_locres`, `automask3D_stateNN`, `nu_envmask3D_stateNN` | `nonuniform_filter_state`, diagnostics (a particle final deletes the NU ones, `remove_iteration_nu_products`) | matchers, refine3D_local |
| `rec_final_stateNN{,_even,_odd,_mask,_fsc.tsv,_pproc*,_nu_locres}` | `final_measurement` (`measure`, `stage`), `write_final_displays`, `remove_stale_final_names` | `final_fsc_valid`, the sweep merge, `postprocess_final` |

None of these is registered in the project here: `add_vol2os_out`/`add_fsc2os_out` are called by
`simple_final_rec.f90`, `solve/simple_solve3D_utils.f90`, `solve/simple_state_assignment.f90` and
`simple_refine3D_workflow_controller.f90`.

## Other modules

- Wave model: `simple_wave_projector` (projection, first Born, Rytov, multislice on `rec_lattice`,
  native sampling; its own parallel regions, stops inside another) and `simple_wave_multislice`
  (one thread's sweep). Contract: `doc/policies/3D/wave_model_policy.md`.
- PCG atomicity prior: `simple_rec_atomic_prior` (`atm_prior=yes`, shared by both halves and owned by the caller).
- `nonuniform_filter_state` applies `automsk=order` to references; density remains
  the FSC/support policy and supplies the background median.
- `simple_halfmap_enhancer` (local Wiener sharpening, `halfmap_enhance`), `simple_volpair_metrics`
  (two maps of one frame: FSC and band correlation), `simple_vol_pproc_policy` (mask artifact box and
  sampling check). The dose-series manifest of `fractionate_model` is in `motion/`.
- Analysis with module state, one use at a time: `simple_volpft_symsrch`, `simple_volanalyzer`,
  `simple_symanalyzer`; also `simple_dock_vols`, `simple_volcluster`, `simple_volpft_corrcalc`,
  `simple_volinterp` (module `simple_simple_volinterp`).
