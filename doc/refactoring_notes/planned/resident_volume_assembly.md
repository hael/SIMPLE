# Volume assembly that keeps its state in the master

Status, 2026-12-12: planned; decisions 1 to 8 ruled as proposed. Base: `2a8a3a9ba`. Supersedes: none. Depends on: the PCG
master `rec3D_master_exec` and the trailing chain of `simple_rec3D_exec.f90` as they are at the base (validated:
yes, in production). Run: arun `rec_resident` on the dell.

## 1. Why

On one machine the refine3D master already assembles the volumes in one process at full threads, but it rebuilds or
re-reads its state every iteration. On the M5 (bgal, `solve3D`, 3 parts of 10 threads, `cont_view` at its default,
269 s run, 109 `REC_ASSEMBLE` records) assembly took 75.8 s: the trailing chain 15.1 s (the chain pair read from
disk, blended and written back every iteration, 0.45 s of a 1.55 s late assembly), time no timer covers 19.0 s, the
nonuniform (NU) filter 13.1 s, operator finalize 6.7, base solve 5.0, map output 3.6, solve finish 2.7, FSC and
cFAR 2.6, operator set-up 2.5, ML solve 1.9, init 1.9, and reading and summing the parts' raw files 1.7 s. The
parts' partial reconstruction took 32 s on the slowest part (accumulation 18.3, accumulator set-up 6.4, write 2.1).
Streptavidin: 28.2 s of assembly (NU filter 7.6, untimed 6.3, chain 3.4). A GPU reconstruction also needs one owner
of the accumulators, which the parts' raw files split over processes. These are M5 numbers; the run measures its
own base on the dell first, and every later step is judged on the dell's account.

## 2. Contract

- The cluster route is unchanged: each part writes its raw accumulators (`recvol_state*_part*` raw files) and the
  master reads and deletes them. So are the shared-memory route's hand-off and every nested reconstruction.
- The trailing chain of a `refine3D` run lives in the master's memory from the first trailing assembly of the run
  to its end. Its files (`rec_trail_stateNN_{even,odd}.bin`, the manifest `rec_trail_stateNN.txt` and its
  provenance record) are written at the run's end (`finalize_run` of both strategies) with the bytes a base run
  would have written at its last iteration, manifest last. A `solve3D` stage is one `refine3D` run, so its chain is
  on disk at every stage boundary exactly as at the base: the stage-boundary seeds (`trail_seed`), the
  constant-field-of-view embedding of a smaller chain, `carry_over_trail_rec_chains` (`continue=yes`) and
  `solve3D_addon`'s cohort chain and frozen sets read what they read today. What a crash loses is decision 2.
- Master accumulation (Phase 5, decision 8): on the local queue the parts write, instead of raw accumulators, the
  Fourier planes of their reconstruction observations (what `accumulate_batch` consumes); the master accumulates the
  iteration's particles through `accumulate_rec_state_half` at full threads into accumulators it keeps allocated and
  solves them in memory. It is result-changing at the rounding level (one sum over all particles instead of a sum of
  the parts' sums) and goes in only if the run is not slower (decision 8).
- Off-state: every caller of `rec3D_master_exec` without a resident store (nested and final reconstructions,
  `run_rec3D`, the class-average routes, the stage-boundary seeds) runs the base's file path, line for line.
- Identity: where Phases 1 to 4 only move state from disk to memory, every map, half map, FSC file, chain file at a
  run's end and the project's particle field are byte for byte the base's at one thread per half (section 6).
- Out of the diff: the GPU route (`rec_device`, `src/main/mlx`), `src/main/pftc`, `src/main/strategies/search`.

## 3. Decisions and rulings

Proposed 2026-12-11 and ruled by the maintainer on 2026-12-12, all as proposed: decision 2 "Re-seed after crash", decision 8
"Fourier planes" and "Allow internal key", the others and their numbers "Rule as proposed".

1. Gridding. The parts grid by default; Phase 5 adds the master-accumulation route of decision 8 and keeps it only
   if it is not slower. Phase 0 measures the dell's split (part: preparation, accumulator set-up, accumulation,
   write; master: read, sum) and the size of the hand-off each way. The parts' accumulator set-up cannot stay
   resident (a part is a fresh process every iteration, also under the persistent-worker overlay); on the master
   route it disappears from the parts, and the master's accumulators stay allocated. On the cluster route a
   non-resident cut of the set-up inside `rec3D_worker_exec` and `reconstructor%new` (one operator reset between
   (state, half) instead of a new one each) is a Phase 3 candidate if Phase 0 puts the set-up at 15 % or more of the
   slowest part's partial reconstruction (guessed; applied once, in Phase 0).
2. What a crash loses: at the first trailing assembly of a run the master loads the chain from disk (or
   seeds it) and deletes the manifest, so a run that dies before its end leaves no valid chain;
   `carry_over_trail_rec_chains` then carries nothing for an incomplete set and logs it instead of stopping, and the
   continued run's first trailing assembly re-seeds from its sample, as a chain discarded as stale does today. A crash
   costs one iteration that ships its sample's own map. A crash inside `solve3D` is not resumable at the base either.
   A normal end, a convergence stop and the end of `maxits` pass `finalize_run`.
3. Keep rule for Phases 3 and 4 (identical changes only): a change is kept when bgal's assembly wall summed over the
   run (3 parts of 6 threads) falls by at least 2 % of the base's sum and by more than twice the base's spread of
   that sum (measured in Phase 0 over three runs), and its identity passes. A change that fails either is restored
   and recorded with its numbers and mechanism; that is a result.
4. Phases 1 to 4 build identical changes only. Result-changing ideas met on the way (a coarser NU candidate bank,
   single precision in the NU objective, skipping the spherical replay, fewer solve iterations) are counted and the
   report says what each would save at most; none is built. Phase 5 is the one result-changing change.
5. The per-iteration display (`_iterNNN_pproc`) is written as it is; the run makes it cheaper only by identical
   means.
6. The NU filter: profile on the host and take the straightforward identical gains (decision 3) in
   `nonuniform_filter_state` and `nu_filt/`, judged by `unit_reconstruction`'s NU sub-suite bit for bit and by the
   identity cases; no change of candidates, smoothing radii, Potts rule or precision.
7. Timing protocol: bgal `solve3D` at 3 parts of 6 threads, three runs a build, builds interleaved, `uptime` before
   and after every run; a run taken while load that is not the run's own is above 2 is retaken. Streptavidin once on
   the base and once on the final tree, reported, not gated.
8. Master accumulation (Phase 5). Route: the distributed master on the local queue, when the iteration has no
   weighted-insertion extras (`topk = 1` or `cont_view`, the `solve3D` default); otherwise, and on any other queue,
   the raw files. Hand-off: each part writes one file of its reconstruction planes per iteration (the planes
   `read_rec_obs_batch` makes, with the particle indices), written where `accumulate_rec_state_half` would have
   accumulated them; the master reads them through the same routine (a plane source in place of the read session),
   so the search side is not edited and the master does no FFT. The poses, halves, states and weights are the
   master's merged particle field. The parts and the master choose the route by the same rule from values both
   hold (the job description's queue name, if the parts receive it: Phase 0 checks); if they cannot, one `internal:`
   key set by the master on the job description. Keep rule: the median wall of three bgal `solve3D` runs with it
   is not above the median of three without it (the Phase 4 tree) by more than that tree's spread, and bgal's FSC
   0.143 resolution is inside the base's range (section 6); `simulated_workflow_6vxx` passes its profile. Not kept:
   the code is removed from the tree, its patch kept in the run's scratch, and the report gives its cost, its
   split and the plane bytes either way.

Defaults taken without a question:
- The resident chain is a stateful type `rec_trail_store` in `src/main/volume/simple_rec_trail_store.f90`, held as
  an allocatable component of the refine3D strategy's base type, allocated in `initialize`, written in
  `finalize_run`, killed in `cleanup`, passed to `rec3D_master_exec` as an optional argument. No module state.
- It keeps each (state, half) as the records of `pack_raw_slice` and blends them with `add_raw_slice`, so a blend
  from memory is the file path's arithmetic, its memory is the file's size, and identity holds by construction.
- The manifest's generation, represented mass and contributor count are kept with the records; the provenance
  record (`publish_reuse_provenance`, which digests the particle field) is written once, at the run's end.
- The plane file is a type of `src/main/volume/simple_rec_obs_planes.f90` (header with magic, version, part, state
  and half layout, `box_crop`, `lims2`, particle indices; payload the planes in particle order).
- No new command-line parameter (decision 8 names the one exception it may need), no environment variable.

## 4. Not in this plan

- `src/main/pftc`, `src/main/mlx`, `src/main/strategies/search` (another session works there on the M5), the GPU
  route of the reconstructor, the view solve and the searches.
- The cluster route's hand-off and its raw artifact format (`REC_RAW_ACCUM_VERSION` stays).
- Long-lived parts; keeping matcher references in memory (the reprojection model is read from the state volumes by
  the search side); master accumulation in the shared-memory route.
- Result-changing changes other than Phase 5 (decision 4); skills (the report proposes lines).

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | base twice on every identity case; account and spreads recorded |
| 1 | identical (bench timers) | identity cases; every bgal record accounts for 97 % or names its remainder |
| 2 | identical (the chain moves to memory) | identity cases; store unit suite; continue and add-on checks |
| 3 | identical | identity cases; decision 3 |
| 4 | identical | NU sub-suite bit for bit; identity cases; decision 3 |
| 5 | result-changing (rounding) | decision 8; with the route off, identity case (a) equals Phase 4's tree |
| 6 | measurement and report | final tree's bgal and streptavidin; fast gate Release and Debug |

## 6. Acceptance

- Identity cases (one thread, fixed seed, exclusions declared in Phase 0 and never added later): (a) bgal `solve3D`
  on a copy, `nparts=2 nthr=1` (the master then solves one half a thread), `SIMPLE_SEED` fixed; compared: every
  `.mrc` the run leaves (each stage's `_stageNN_pproc` among them), the FSC files, the chain files the run leaves and
  the project's `ptcl3D` segment. If the base's run of (a) takes longer than 5 h (guessed),
  Phase 0 makes once a fixed subset of bgal (every k-th particle, the smallest k that brings it under 3 h) and uses
  it for every later run of (a). (b) `simple_test_exec test=identity target=simulated_workflow_6vxx` at one thread
  (the shared-memory route through `rec3D_master_exec`). Both run twice on the base first; a case that differs base
  against base is excluded from identity, and is the stop of section 7 if it is (a).
- Continue and add-on: a `refine3D continue=yes` from a finished trailing run's directory carries the chain and its
  first assembly blends it (log line `PCG TRAIL BLEND`); the same from a run killed mid-stage behaves as decision 2
  says; `simple_test_exec test=solve3D_addon` passes as on the base.
- Timing: seconds per stage and per assembly phase (the `REC_ASSEMBLE` records summed by phase, the parts'
  `REC3D_BENCH_PART*` records, the `solve3D` stage lines) with the load, base against final, three runs each.
- Real data (Phase 5 and the close): bgal's FSC 0.143 resolution inside the range of the base's three timing runs
  widened by half that range (measured in Phase 0; three runs a side is a lead, not a finding).
- Reported, not gated: streptavidin's seconds; the maps for the maintainer's eye (paths in the report).

## 7. Common rules and stop conditions

- No new parameter beyond decision 8's; no tolerance relaxed; fix as you go, with a file-table row first (the table
  is a guide: a registry row, a UI help string or a test-table line the change needs is allowed and listed in the
  report).
- Code comments are self-contained: none cites this plan, a decision, a section or any other document.
- Unmeasured bounds are the run's to set and record (the subset's k, a retake), never a stop. A change that fails
  its keep rule is restored and recorded, never a stop.
- Stops: identity case (a) differs base against base; Phase 2's chain cannot be made identical; the base does not
  build or fails the fast gate; bgal's resolution leaves its range on a kept change; a change needed outside SIMPLE
  or in a folder of section 4.
- Gates no ruling waives: identity case (a) for Phases 1 to 4; the fast gate on Release and Debug at the end.

## 8. Phases

- Phase 0, baseline. Release and Debug builds of the base, fast gate on each, the machine and load. The premises at
  the base ("What the reading found" below), each recorded. bgal three times at 3 parts of 6 threads: seconds per
  stage, per assembly phase summed over the run, the untimed remainder, the parts' split, the raw bytes and the
  plane bytes the parts would write (sampled particles times the plane size); chain file sizes (the resident memory
  per state). Identity cases (a) and (b) twice. Streptavidin once. Whether the parts receive the queue name.
  Decision 1's 15 % applied. Exit: the account and spreads in Progress; identity base against base; the exclusions
  frozen.
- Phase 1, timers. New `rec_assemble_bench` fields for what no timer covers (candidates from the reading: the
  display and its removal, `begin_reference_set` and `publish_reference_set`, the chain manifest's read and the stale
  check, the density-support write, `write_output_diagnostics`, the kills), written by `write_rec_assemble_bench`.
  Exit: identity (a) and (b); every record of a bgal run accounts for 97 % or more of its total, or Progress names
  the remainder; the new account in Progress, which orders Phases 3 and 4.
- Phase 2, the resident chain. `rec_trail_store` with its tester (a submodule, in `suites_reconstruction`): records
  round-trip byte for byte against `write_raw_accum` and `add_raw_accum_weighted`; a blend from memory equals a blend
  from file. The master blends from and into the store when it is present; the strategies own it; decision 2's
  crash behaviour. Exit: the unit suite; identity (a) and (b); the continue and add-on checks; bgal three times with
  the chain's seconds against Phase 1's.
- Phase 3, other per-iteration state, in the order of Phase 1's account: operator set-up across iterations at an
  unchanged `box_crop`, the state support, the parts' set-up if decision 1 kept it, anything else Phase 1 shows at
  3 % or more of assembly. One change at a time under decision 3. Exit: identity (a) and (b) for what is kept;
  Progress with every change kept or restored.
- Phase 4, the NU filter. Split by its own timers (filtering, objective, optimisation, composition, envelope) on
  bgal's maps, then identical gains one at a time under decision 3. Exit: the NU sub-suite bit for bit, identity (a)
  and (b), Progress.
- Phase 5, master accumulation (decision 8). The plane file type and its tester; the parts' write in
  `rec3D_worker_exec`; the master's accumulation through `accumulate_rec_state_half` into accumulators allocated
  once a run and reset each iteration; the chain store of Phase 2 blended into them. Exit: identity (a) with the
  route forced off equals Phase 4's tree; decision 8's keep rule applied, with the split (parts' plane write, the
  master's read and accumulation, the solve) and the plane bytes in Progress whether kept or removed.
- Phase 6, close. bgal three times and streptavidin once on the final tree; `test=solve3D_addon`;
  `multistate_workflows suite=states` once; fast gate on Release and Debug; the policy lines; the report
  `doc/refactoring_notes/planned/resident_volume_assembly_report.md` (how-to section 8) with seconds per stage and
  per assembly phase base against final, the load, decision 4's counts, Phase 5's cost or gain for the GPU's single
  owner, and a commit message.

### What the reading found (at `2a8a3a9ba`)

- Both strategies call `rec3D_master_exec` through `assemble_refine3D_rec` once an iteration; the strategy object
  lives for one `refine3D` run, and `solve3D` runs each stage as one in-process `refine3D` (`simple_solve3D_utils`).
- The chain is read in `close_distributed_half_job` (`add_raw_accum_weighted`) after `scale_raw_accum`, written by
  `write_chain_half` before `end_accum`, published by `write_chain_manifest` (manifest, then
  `publish_reuse_provenance`, which digests the particle field). `discard_stale_trail_chain_pair` and
  `set_chain_blend_weights` read the files' headers and the manifest every iteration, outside any timer.
- A part reconstructs in `rec3D_worker_exec` (called from the matcher), one `reconstructor%new` per (state, half)
  timed as `rt_setup`; `accumulate_rec_state_half` takes each batch's planes from `read_rec_obs_batch`
  (`strategies/search/simple_matcher_ptcl_io.f90`: the pass's records or a read, then normalise, crop, taper, FFT,
  `extract_native_fourier_plane`) and hands them to `accumulate_batch`. The parts' bench writer is in
  `strategies/search` and is not edited.
- Untimed in the master: `write_state_display`, `remove_iteration_displays`, `remove_display_products`,
  `publish_reference_set`, the support write, `write_output_diagnostics`, the stale check and blend weights, the
  kills at the end of a state.

### File table

| File | What | Phases |
| --- | --- | --- |
| `strategies/parallelization/simple_rec3D_exec.f90` | the PCG master and the part's reconstruction | 1 2 3 4 5 |
| `strategies/parallelization/simple_refine3D_strategy.f90` | the bench caller, the store's lifetime, the run-end write, the route | 1 2 3 5 |
| `strategies/parallelization/simple_rec3D_service.f90` | the bench caller, if needed | 1 2 |
| `volume/simple_rec_trail_store.f90` | the resident chain (new) | 2 5 |
| `volume/simple_rec_obs_planes.f90` | the parts' plane file (new) | 5 |
| `volume/simple_reconstructor.f90` | in-memory records, operator reuse, reset | 2 3 5 |
| `volume/simple_rec_lattice.f90` | operator reuse, if needed | 3 5 |
| `volume/simple_trail_chain_manifest.f90` | the manifest from memory, if needed | 2 |
| `volume/simple_refine3D_provenance.f90` | the record at the run's end, if needed | 2 |
| `volume/simple_nu_state_filter.f90` | NU filter of a state | 4 |
| `nu_filt/simple_nu_filter.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_apply.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_bank.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_envmask.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_potts.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_state.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_stats.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_vars.f90` | NU filter | 4 |
| `src/fileio/simple_bench_io.f90` | the record's common lines, if needed | 1 5 |
| `src/defs/simple_refine3D_fnames.f90` | the plane file's name | 5 |
| `params/simple_parameters.f90` | decision 8's internal key, only if Phase 0 found the parts without the queue name | 5 |
| `params/simple_parameters_parse.f90` | its registration, same condition | 5 |
| `commanders/test/simple_commanders_test_class.f90` | the store's and the plane file's suites | 2 5 |
| `ui/simple_test/simple_test_ui_class.f90` | the suites' help strings | 2 5 |
| `doc/policies/test_environment_policy.md` | the suites' rows, if needed | 2 5 |
| `doc/policies/importance_sampling_fractional_update_policy.md` | the chain's lifetime | 6 |
| `doc/policies/3D/reconstruct3D_policy.md` | the master's state and the hand-off | 6 |
| `doc/policies/layering_and_project_ownership_policy.md` | the hand-off, if needed | 6 |
| `doc/refactoring_notes/planned/resident_volume_assembly.md` | Progress, status | each |
| `doc/refactoring_notes/planned/resident_volume_assembly_report.md` | the report | 6 |
| `doc/refactoring_notes/README.md` | the row | 6 |

## Progress

(one entry per phase, written by the run)
