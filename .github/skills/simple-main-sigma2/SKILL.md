---
name: simple-main-sigma2
description: Use when working in SIMPLE's src/main/sigma2 subsystem: the euclid_sigma2 noise model of objfun=euclid (build%esig: two global spectra, one per even/odd half, and a part's residual records), the canonical sigma2 store (sigma2_state.bin, generations, candidates, the parts' record files, the commit and publication, concatenation, solve3D_addon extend and union means), the calc_pspec power-spectrum bootstrap, ensure_sigma2_for_iteration, the residual refine=sigma pass, the scoring-noise annealing of 2D and 3D particle matching (sigma2_anneal: the smoothed anchor and its log blend with the measured spectra), and who refreshes the calculators' sigma2 weights.
---

# `src/main/sigma2`: the Euclidean noise model and its store

Owns the noise power of `objfun=euclid`: `euclid_sigma2` (`build%esig`: the two global spectra, column
`sigma2_half(eo)`, and a part's residual records), the store's transaction (`simple_sigma2_state.f90`),
the power-spectrum bootstrap's part sums (`simple_sigma2_pspec_sums.f90`) and the one rebuild entry
(`strategies/parallelization/simple_sigma2_bootstrap.f90`, which calls `run_calc_pspec`), the consumability check
(`simple_sigma2_files.f90`) and the scoring anchor (`simple_sigma2_anchor.f90`). The file format is
`src/fileio/simple_sigma2_state_file.f90`, the commit step `commit_sigma2_exec`
(`strategies/parallelization/simple_strategy_sigma2.f90`); the scoring that
weights by the spectra is `pftc/` and `cartft_calc`.

## Rules

Silent ones first.

- The commit takes the particles' states and halves from the caller's particle field (merge the workers'
  documents first): over the pass's band, each half's spectrum is the mean of the records of its active
  particles whose every shell is finite and positive; shells outside the band, and a half with no record, keep
  the committed spectrum. Invalid records are skipped with one warning.
- After every load, refresh what caches the spectra: `prep_sigmas_objfun` calls `pftc%memoize_sigma2_weights`
  after `read_global` (a Euclidean score on spectra newer than the weights stops: `new_cart`, `read_global`
  and `kill` bump `spectra_gen`); the Cartesian calculator takes them per batch (`cftc%set_sigma2`); `read_global` drops
  the plane grid that `prep_fplane_grid` rebuilds for class sums and flex's whitened planes.
- `esig%new(params, pftc, ...)` gives the calculator a pointer to `sigma2_noise`: make it after `pftc%new`,
  which drops the pointer. `fromp`/`top` are copied from `params` at `new`.
- One maker per generation, verifying consumers. The store is a header and the two spectra, no particle
  rows. Workers never write it: a matcher reads the spectra (`read_global`), records the residual of each
  particle it aligned over its band (`calc_sigma2`; the 3D matcher passes `eulspace` so the residual is taken at
  the pose's in-plane angle about its direction, which a normalised triplet holds in e1 at a pole) and writes
  them as its part's record file of the next generation (`write_sigma2`, `<stem>.g<gen>.part<NN>.records`). The
  master opens the transaction before the workers (`prepare_canonical_sigma_update`) and commits after them: a
  record file of another generation, band, part or layout, or rows outside the part, stop the commit. An empty
  part writes a file without rows.
- The store spans shells `1..fdim(box)-1` of the native box and the project's particle layout (box, smpd,
  particle count, layout digest); the header counts each half's records the spectra were last formed from, which
  merges (`concatenate`, `extend`, `union_means`) weight by. A pass updates only its band, so a spectrum steps where measured shells meet
  shells that still hold the bootstrap: two to three orders of magnitude where the residual is signal (high-SNR
  particles, class averages, an early model). A per-voxel division cancels the step; an iterative solve does not,
  so the PCG reconstruction and `reconstruct3D_wave`'s loss take no spectrum
  (`AI_notes/policies/3D/reconstruct3D_policy.md` section 8). Never hand the stored spectra to a solve as weights.
  Its path is relative to the project's directory (`update_projinfo`).
- A follow-up pass opens no transaction: `read_pending_records` starts from the discrete pass's record file,
  so a particle the follow-up leaves keeps its residual, and `write_sigma2` replaces the file atomically.
- A workflow that consumes or updates the store first calls `ensure_sigma2_for_iteration`: nothing when the
  store is consumable, otherwise `calc_pspec` seeds and publishes it and registers its path, after which the
  caller re-reads `projinfo`. Where no Euclidean pass follows, `prepare_residual_sigma2_pass_cline`
  (`refine=sigma`) upgrades the seed.
- `sigma2_anneal=yes` (`objfun=euclid`; refine2D, refine3D and the controllers above them): matching scores against
  `exp((1-w) log anchor + w log measured)`; class-average restoration and residual records always use the measured
  spectra (`sigma2_noise`), the PCG reconstruction none; only the scores, self-terms and posterior temperatures (so the insertion weights) see the
  blend. Weights in [-1, 0) blend each half's largest anchor variance over the matching band (`sigma2_flat_ceiling`,
  the white start) into the anchor; weights below 0 need `sigma2_anneal=yes`.
- The anchor is the companion `<store>.anchor`: each half's spectrum, log-smoothed by a seven-point quadratic
  Savitzky-Golay filter (`prepare_sigma2_anchor`). The refine owner (`ensure_canonical_sigma2`) saves it only while
  the store holds the bootstrap; there a missing companion stops a continuation. Only a refinement controller's start
  (refine3D_auto and refine3D_states, `prepare_start_sigma_anchor`, `from_current`) smooths the committed spectra of any
  provenance, replacing the companion. Workers only read it (`read_sigma2_anchor`, checked against the store's grid
  and layout).
- `form_scoring_sigma2` (from `prep_sigmas_objfun` instead of `memoize_sigma2_weights`) forms the blend in
  `sigma2_scoring` (none at `w = 1`); `anneal_for_scoring` points the polar calculator at it or at `sigma2_noise` and
  bumps `spectra_gen`; a Cartesian batch takes it by `set_cart_sigma2` (residuals stay measured: the calculator
  un-whitens with the spectra it whitened with). `sigma2_weight` is set per iteration by `exec_refine2D` /
  `exec_refine3D` from `sigma2_stage_weight` and the internal bounds `sigma2_weight_start|end` (stage tables:
  `AI_notes/policies/2D/solve2D_policy.md`, `AI_notes/policies/3D/refine3D_policy.md` section 5.1), and goes to workers on the
  job line. Code that only asks whether annealing is on tests `sigma2_anneal /= 'no'`.
- Halves: `sigma2_half(eo) = eo + 1`; an eo outside 0..1 stops, in a worker and in the commit.
  `cc_emit_sigma=yes` (cc scoring that writes residuals; an `internal:` key, ruled to be retired) needs a
  seeded store and refuses `euclid`.

## Where to start

- `simple_euclid_sigma2.f90` (a pass's view), `simple_sigma2_state.f90` (transaction names, the records' commit,
  concatenation for merged projects and chunks, `sigma2_state_extend`/`union_means` for `solve3D_addon`),
  `strategies/parallelization/simple_sigma2_bootstrap.f90`, `simple_sigma2_anchor.f90` (anchor companion, `blend_sigma2`,
  `sigma2_stage_weight`, the `>>> SIGMA2 ANNEAL` readout's band statistics); callers that show the order: `prep_sigmas_objfun`
  (`strategies/search/simple_matcher_ptcl_batch.f90`) and the masters' `execute_iteration`.

## Tests

- `build/bin/simple_test_exec test=unit_pftc_align2D3D suite=sigma2_state` (transaction, record files, recovery,
  concatenation, add-on copy-on-write, invalid records; under a second) and `suite=sigma2_bootstrap` (part
  sums, command lines, the rebuild entry) and `suite=sigma2_anchor` (smoothing, companion persistence and
  refusals, the log blend, scoring versus reconstruction separation).
- Workflow: `simulated_workflow` (bootstrap and commits in solve2D and solve3D), `solve3D_addon`;
  annealing in refine3D_auto, Cartesian included: `cont_refine3D_1jxy`; refine3D_states: `multistate_workflows`.

## See also

`AI_notes/policies/3D/refine3D_policy.md` (the sigma2 bootstrap rule), `AI_notes/policies/3D/solve3D_addon_policy.md`,
`AI_notes/policies/layering_and_project_ownership_policy.md` section 5.7, `AI_notes/policies/2D/solve2D_policy.md`
(scoring-noise annealing), `AI_notes/notes/completed/sigma2_anchor_anneal_2D.md`; skill `simple-main-pftc`.
