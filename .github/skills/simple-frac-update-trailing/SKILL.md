---
name: simple-frac-update-trailing
description: Use when studying, explaining, or modifying SIMPLE's fractional-update and trailing-reconstruction workflow, including update_frac sampling, sampled/updatecnt bookkeeping, the particle buffer and cropped records feeding partial reconstruction, the per-state trailing accumulator chain and its population blend in the PCG master, downsampling compatibility, and stage-to-stage previous-artifact contracts.
---

# SIMPLE Fractional Update and Trailing Reconstruction

Use this skill for `solve3D`, `refine3D`, `update_frac`, `trail_rec`,
downsampling changes, and previous-artifact compatibility.

## Core Contract

- Treat the current fractional-update path as the reference behavior. Particle
  selection, partial reconstruction production, trailing reconstruction, FSC
  estimation, and next-stage handoff are separate responsibilities.
- Preserve the reconstruction read contract. A 3D pass reads its share once
  into the pass buffer, and the reconstruction after the assignment barrier
  copies its images from it; with `box_crop < box` the search batches keep
  cropped observations as records and the reconstruction takes them
  (`simple_matcher_ptcl_io.f90`, `AI_notes/policies/particle_read_path_policy.md`).
- Do not solve producer/consumer mismatches at the reader by accepting
  incompatible previous artifacts. The producing stage must write the artifact
  expected by the consuming stage.
- After command-line parsing, consume typed `parameters` fields rather than
  ad hoc `cmdline` lookups.

## Reading Order

Read `references/frac-update-contract.md` first, then
`AI_notes/policies/importance_sampling_fractional_update_policy.md` section 7.

Then inspect the current code in this order:

1. `src/main/solve/simple_solve3D_controller.f90`
2. `src/main/strategies/search/simple_matcher_smpl_and_lplims.f90`
3. `src/main/ori/simple_oris_sampling.f90`
4. `src/main/ori/simple_oris_getters.f90`
5. `src/main/strategies/search/simple_strategy3D_matcher.f90` and
   `src/main/volume/simple_matcher_3Drec.f90`
6. `src/main/strategies/parallelization/simple_refine3D_strategy.f90`
7. `src/main/strategies/parallelization/simple_rec3D_exec.f90`
   (`rec3D_master_exec`: the trailing blend
   `set_chain_blend_weights`, the chain validation
   `discard_stale_trail_chain_pair` and the chain I/O)
8. `src/main/volume/simple_halfmap_diagnostics.f90`

## Working Rules

- Volume assembly consumes the realized fractional update; it does not choose
  the subset.
- The sample, `updatecnt`, poses, states and partial reconstructions of an
  assembly belong to one iteration. The refine3D master runs the PCG master
  on its own in-memory particle field after the in-memory merge
  (`assemble_refine3D_rec`); do not add a project reread there.
- Do not move partial reconstruction into a separate pass that re-reads stacks
  to reduce peak memory; that is a workflow-policy change.
- The selected subset is represented by `sampled`; persistent coverage is
  represented by `updatecnt`. Under `sticky_sampling=yes` (`refine3D_states`
  frequency blocks) the same subset is rescored at every iteration of a block,
  so trailing reconstruction gives that sticky subset the cumulative current-map
  coefficient `1 - (1-u)^k` after `k` iterations; no per-unit weight enters the
  state-level blend. Single-state solve3D holds its sticky subset through stage
  4 and trails from stage 5 (`TRAILREC_STAGE_SINGLE = STICKY_LAST_STAGE + 1`):
  only the subset has update counts while it is held, so `u` would be 1.
- For `trail_rec=yes`, the previous artifact is the per-state accumulator chain
  (`rec_trail_stateNN_{even,odd}.bin` + `rec_trail_stateNN.txt` manifest):
  blended raw e/o PCG accumulators at the mass `M` of the population they
  represent. Within one refine3D run the master holds the chain in memory
  (`rec_trail_store`, owned by the refine3D strategy, blended and replaced each
  iteration with the file path's arithmetic) and writes the files, manifest and
  provenance once, first in `finalize_run` (`PCG TRAIL STORE`); the files are
  what a stage start, `continue=yes` and `refine3D_local` read. A run that dies
  leaves no manifest for its chain, and the next run re-seeds ("no complete
  trailing chain to continue from"). With `N`/`n` the state's
  updated and sampled populations (`get_group_update_counts`), `f = n/N` the
  realized fraction and `u` the applied weight (`ufrac_trec` for a single
  state when given, else `f`), the population rule
  (`population_blend_weights`, `simple_oris`) scales the current partials by
  `u/f` and the chain by `(1-u)*N/M` (`1-u` when the population is unchanged);
  the chain then records `M = N`. A single solve after the blend produces the
  trailed halves with current-map coefficient `u`; the FSC is estimated
  post-blend.
- The chain is written before `end_accum`, which consumes the accumulators.
  Its filenames deliberately avoid the `recvol_state` stem so
  partial-reconstruction globs and cleanup never match it.
- Every blend happens in the accumulator domain; restored (finished) half maps
  are never blended. When a blend is due but no chain exists, the iteration
  does not blend: the chain is seeded with the current partials scaled by `1/f`
  so it carries full-dataset mass (a fractional-mass seed would make the next
  update far more aggressive than requested), and the iteration restores and
  ships the current sample alone (partials scaled back by `f`), FSC included.
  The previous volumes are neither read nor needed, and no extra reconstruction
  runs. A state whose realized fraction is below 0.001 carries a valid chain
  unchanged and is restored from it; without a chain it is carried forward like
  a dropped state when the directory holds its previous volume, half maps and
  FSC; with neither a chain nor a previous volume the run stops with an error
  (raise `update_frac`). Stage-boundary full
  reconstructions seed the chain at full-dataset weight via the internal
  `trail_seed` cline handshake, gated on the consuming stage's `trail_rec` so
  early boundaries cannot park stale alignments in the chain.
- The three chain files are one validated artifact set: the manifest is deleted
  first and rewritten last with per-component byte sizes, generation, format
  version, represented population `M`, contributor count, state weight set
  identity and provenance (box, sampling, particle population, state layout).
  `discard_stale_trail_chain_pair` discards the complete set on any mismatch and
  the iteration re-seeds; carry-over between directories copies complete sets
  only, manifest last (`carry_over_trail_rec_chains`).
- Downsampling compatibility: a smaller previous chain is embedded at constant
  field of view (`rec_raw_accum_compatible`); a larger previous grid or a
  physical extent mismatch discards the set and re-seeds instead of failing the run.
- The population rule is covered by `test=unit_ori suite=orientation_collection`
  (`population_blend_weights`), the manifest by `unit_reconstruction
  suite=trailing_chain_identity`, chain seeds under fractional weights by the
  nightly `lib_reconstruction suite=fractional_reconstruction`.
- When a stage boundary changes the next consumer's representation size, the
  prior stage must write the previous artifact in the next consumer's
  representation, not merely in its own search representation.
- Do not confuse solve3D's planned stage LP with the measured state FSC
  resolution that filters a class-average final's `_raw_lp`; the planned stage LP
  is only its fallback (a particle final writes no `_raw_lp`). Stages write no `_lp` snapshot.
