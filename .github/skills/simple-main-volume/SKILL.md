---
name: simple-main-volume
description: Use when working in SIMPLE's src/main/volume subsystem, including the PCG reconstructor (accumulators, raw part artifacts, the reconstruction lattice, its sample sets and priors), half-map FSC/cFAR diagnostics and the support-provenance sidecar, trailing-chain manifests, the frozen accumulators of solve3D_addon, refine3D reference-set provenance, assembly-owned nonuniform filtering of a state, the wave-model operators, volume analysis, docking, clustering, symmetry search, half-map sharpening and volume pair metrics.
---

# `src/main/volume`: reconstructors, half-map diagnostics and volume analysis

Owns the reconstruction objects (PCG `reconstructor` on `rec_lattice`, the only 3D reconstruction;
wave operators) and their raw artifacts, the half-map FSC and support sidecar, the chain manifest,
the solve3D_addon frozen sets, the reference-set record, one state's NU filtering
(`nonuniform_filter_state`, the only NU path: change it, not a caller), the particles' reconstruction
planes (`simple_matcher_3Drec.f90`) and analysis tools. Which
particles enter, blend weights, solve order and file names are the PCG master's (`simple_rec3D_exec.f90`). Nothing here writes the project. The NU algorithm is `nu_filt/`.

## Rules

Silent ones first: nothing reports these.

- Raw before solved: blend, scale, sum and publish (parts, chains, frozen sets) raw accumulators
  only. PCG `end_accum` consumes its accumulators.
- PCG `accumulate_batch` opens its own parallel regions: call
  them from serial code, one object per caller, or they race. No module state in `reconstructor`:
  the master solves both halves at once (nested sections).
- PCG `accumulate_batch` runs the batch walk (`accumulate_walk`), which has one order per element of its own
  (particle, symmetry copy, row ascending in h, sample ascending in k, a wrapping window in its place): the
  bytes of `B` and `D` do not depend on the team, the range count or the chunk, and the order and the
  deposit's form (weight `wx*(wy*wz)`) are what a device reproduces (`reconstruct3D_policy.md`, "Scatter
  reproducibility"). The tester's `accumulate_fullrow` is the reference. Windows, weights and deposits come
  from the lattice's routines: change the arithmetic there, and `suite=batch_accumulation` (word for word at
  several teams) decides. Inside the walk's parallel regions: no allocation, no string, no module state.
- The working accumulators are half accumulators (`hlims`: margin rows, h >= 0, the mate row, a sink row; a
  tap's h goes through `hrow`, the fold is `fold_half_accum`). `get_raw_accum` returns full-lattice copies and
  the raw artifact's format does not know the halves. The shell statistics of `end_accum` are summed in one
  order (`layer_shell_sums`), so the data scale, the prior and the preconditioner do not depend on the team.
- One accumulator per (state, half); it does not know its half. Production gives `prep_particles` no noise
  spectrum, under `objfun=euclid` too: unit shell weights and the state weights only
  (`accumulate_rec_state_half`). The solve is not invariant to a per-shell factor, and the stored spectra step
  by orders of magnitude at the ends of the matching band: with them two iterations left the band unsolved
  (`AI_notes/policies/3D/reconstruct3D_policy.md` section 8). `prep_particles(inv_sig2=)` takes one spectrum per
  call and only tests pass it; bringing one back needs a spectrum without steps and `simulated_workflow`
  `suite=6vxx` and `suite=refinement_loop` on several seeds (`seed_offset=`).
  CTF at `smpd_crop`, shifts in `box_crop` pixels, planes padded by `OSMPL_PAD_FAC`.
- PCG raw artifacts (parts, chains, frozen and carried sets) stop on any header mismatch; trailing chains
  of an older manifest or raw format version are re-seeded. A change in what the sums mean (their weights,
  their scale) bumps `REC_RAW_ACCUM_VERSION` and the magic, or an old chain is blended at another scale.
- FSCs are per Fourier shell of their box (`box_crop`) and carry no box: PCG `set_ml_prior(fsc)` takes
  the overlapping shells of whatever it gets.
- PCG setters are read once: `set_sym` by the batches accumulated after it, the support and
  `set_ml_prior` by `end_accum` (the support also by the solve). Late, the result is partial,
  inconsistent (operator masked, RHS not) or unregularised (until `regularize_finalized`). The
  atomic prior needs `end_accum` (stops otherwise).
- One window per map, installed by PCG (`set_window_sphere`/`set_window_volume`; the shipped map is
  `window*u`). With NU filtering, `automsk=density` also uses its weights to taper the local cutoff after optimisation. A display's source is the
  prior-free average PCG solved on the sphere (`sphere_avg` in the master; `<vol>_sphere.mrc` beside a
  reference on another window) and `write_classical_display` applies no mask: never add one, never display a
  map solved on a density window. The one window applied outside PCG is the final display's sphere
  (`write_final_displays`), on a pair solved on the full box (`AI_notes/policies/3D/automasking_policy.md`,
  "Four roles, one window each").
- A volume and its `_support.txt` sidecar are one artifact (`copy/rename/remove_support_provenance`):
  postprocess takes its display source by the recorded support (the prior-free pair on the sphere, the
  recorded `_sphere` average otherwise) and, without a reference set, FSC-weights unless it says regularized;
  a stale one picks the wrong source. A particle final's
  `rec_final_stateNN` set has no sidecar: its record binds it by voxel digest (`simple_final_halfmaps`).
- `begin_reference_set` before a state's volumes, `publish_reference_set` after all its products. Its
  list also defines what local continuation in refine3D_auto stages (`stage_reference_derivatives`,
  `simple_refine3D_strategy.f90`). Update both when adding a staged product. `<vol>_sphere.mrc` is recorded too and travels with the volume itself
  (`stage_refine3D_local_references`): the next PCG support is built from it (`read_support_source`), from
  the prior-free pair only when it is absent.
- Chains and frozen sets: manifest deleted first, written last; frozen sets are raw PCG reductions,
  added by the master with weight one after the cohort chain, before `end_accum` (skill
  `simple-frac-update-trailing`, addon policy §5-8).
- Couplings: flex's coupled operator and the wave operators extend `rec_lattice`, flex's model volumes
  gather through `rec_samples`; deapodisation is the transform of the KB stencil (`interp/`).
  `reconstruct3D_wave` gets its SSNR from the prior-free flat pair's FSC. The wave Jacobian at each
  regularised start supplies the prior and preconditioner curvatures in the wave loss's units. Invert
  the Wiener factor only inside the Nyquist sphere before reapplying support (`wave_model_policy.md` section 5).

## Where to start

Call orders (callers `accumulate_rec_state_half`, `prepare_distributed_half_job`), artifacts, other modules: [references/lifecycles.md](references/lifecycles.md).

## Tests

- `build/bin/simple_test_exec test=unit_reconstruction` (about 7 s; `suite=list`, e.g.
  `batch_accumulation`, `frozen_accumulator`).
- `test=rec3D_accum_bench` (measure-only, one arm: the walk's seconds per team and its bytes against the walk at
  one thread; pin the team with `taskset` where there is one).
- `test=rec3D_solve` (14 gated stages; 13 the fixed-iteration solve without the exit application, 14
  `dot_real_volume`'s line partials, added in double): a change to the PCG kernel, scale, masks, symmetry, weights,
  preconditioner or box conversion adds a kernel-versus-matrix-free gate there.
- Nightly: `test=lib_reconstruction` (`half_set`, `sparse_sampling`,
  `fractional_reconstruction`, ...), `test=rec3D_frac_update`; `flex/`: `test=unit_heterogeneity`.
- Behaviour: `simulated_workflow_6vxx` (a robustness profile: 1-2 misses in 20 runs is normal),
  `solve3D_addon`, `multistate_workflows suite=states`, `cont_refine3D_1jxy suite=nu_handoff`.

## See also

`AI_notes/policies/3D/reconstruct3D_policy.md`, `wave_model_policy.md`, `solve3D_addon_policy.md`;
skills `simple-main-nu-filt`, `simple-frac-update-trailing`, `simple-nonuniform-regularization`.
