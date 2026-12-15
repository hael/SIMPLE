# Volume assembly that keeps its state in the master

Status, 2026-12-12: run `rec_resident` done on the dell, Phases 0 to 6 (Phase 5 measured and removed); the changes
are on master (`71f370fd3`, 2026-12-13), and the report is [resident_volume_assembly_report.md](resident_volume_assembly_report.md).
Decisions 1 to 8 ruled as proposed; decision 3's keep rule and section 6's range replaced by ruling R10.
Base: `2a8a3a9ba`. Supersedes: none. Depends on: the PCG master `rec3D_master_exec` and the trailing chain of
`simple_rec3D_exec.f90` as they are at the base (validated: yes, in production). Run: arun `rec_resident` on the dell.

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
   Replaced by ruling R10 (2026-12-12; applied from the redone Phase 3): a change is judged by the bench timer of
   the step it changes, per assembly record (the step's seconds summed over a bgal run divided by its records). It is
   kept when the median of three runs with it is below the median of three reference runs by more than twice the
   larger of the two groups' spreads (maximum minus minimum) of that per-record value and by at least 1 s a run (the
   per-record saving times the reference's records), and the whole assembly's mean seconds per record does not rise by
   more than the reference's spread of that mean. The reference is the tree before the change, timed interleaved with
   it, alone on the machine. Changes to different steps may be built together and judged from one set of six runs,
   each by its own step's timer; a change that fails is removed and the rest re-checked for identity. Identity (a)
   and (b) remain the gate. Each change reports its seconds a run and the master's peak RSS.
4. Phases 1 to 4 build identical changes only. Result-changing ideas met on the way (a coarser NU candidate bank,
   single precision in the NU objective, skipping the spherical replay, fewer solve iterations) are counted and the
   report says what each would save at most; none is built. Phase 5 is the one result-changing change.
5. The per-iteration display (`_iterNNN_pproc`) is written as it is; the run makes it cheaper only by identical
   means.
6. The NU filter: profile on the host and take the straightforward identical gains (decision 3) in
   `nonuniform_filter_state` and `nu_filt/`, judged by `unit_reconstruction`'s NU sub-suite bit for bit and by the
   identity cases; no change of candidates, smoothing radii, Potts rule or precision.
7. Timing protocol: bgal `solve3D` with `nsample=1500` (ruling R9: 1500 of bgal's 5061 particles keeps `solve3D`
   below its full-sampling switch, so stages 5 to 8 trail) at 3 parts of 6 threads, three runs a build, builds
   interleaved, `uptime` before and after every run; a run taken while load that is not the run's own is above 2 is
   retaken. Streptavidin once on the base and once on the final tree, reported, not gated.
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
  on a copy, `nsample=1500 nparts=2 nthr=1` (R9; the master then solves one half a thread), `SIMPLE_SEED` fixed;
  compared: every `.mrc` the run leaves (each stage's `_stageNN_pproc` among them), the FSC files, the chain files the
  run leaves and the project's `ptcl3D` segment. If the base's run of (a) takes longer than 5 h (guessed),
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
  Replaced by ruling R10 (2026-12-12): the final reconstruction's corrected FSC 0.143 between shells 93 and 95 (3.51
  to 3.44 Å), the direct crossing reported beside it; the range frozen in Phase 0 held shells 93 and 94 only, while
  the base itself varies over all three. Phase 5's verdict is not reopened.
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
  `doc/refactoring_notes/completed/resident_volume_assembly_report.md` (how-to section 8) with seconds per stage and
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
| `volume/simple_rec_trail_store_tester.f90` | the store's tester (new; added by the run) | 2 |
| `volume/simple_refine3D_provenance_tester.f90` | the provenance stamp's check (added by the run); the reference set's digests (ruling R10) | 2 3 |
| `volume/simple_rec_obs_planes_tester.f90` | the plane file's tester (new; added by the run) | 5 |
| `volume/simple_reconstructor.f90` | in-memory records, operator reuse, reset | 2 3 5 |
| `volume/simple_rec_lattice.f90` | operator reuse, if needed | 3 5 |
| `volume/simple_trail_chain_manifest.f90` | the manifest from memory, if needed | 2 |
| `volume/simple_refine3D_provenance.f90` | the record at the run's end, if needed; the reference set's digests (ruling R10) | 2 3 |
| `volume/simple_nu_state_filter.f90` | NU filter of a state | 4 |
| `nu_filt/simple_nu_filter.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_apply.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_bank.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_envmask.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_potts.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_state.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_stats.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_vars.f90` | NU filter | 4 |
| `nu_filt/simple_nu_filter_tester.f90` | the composition from the kept candidates checked (added by the run) | 4 |
| `src/fileio/simple_bench_io.f90` | the record's common lines, if needed | 1 5 |
| `src/fileio/simple_file_digest.f90` | the maps' digests (added by the run, ruling R10) | 3 |
| `src/fileio/simple_fileio_tester.f90` | the digests' checks (added by the run) | 3 |
| `image/simple_image_freq_anal.f90` | the conical FSC of the cFAR (added by the run, ruling R10's FSC and cFAR candidate) | 3 |
| `image/simple_image_tester.f90` | the conical FSC's check (added by the run) | 3 |
| `volume/simple_reconstructor_tester.f90` | the kernel compared across teams (added by the run; removed with its change) | 3 |
| `src/defs/simple_refine3D_fnames.f90` | the plane file's name | 5 |
| `params/simple_parameters.f90` | decision 8's internal key, only if Phase 0 found the parts without the queue name | 5 |
| `params/simple_parameters_parse.f90` | its registration, same condition | 5 |
| `commanders/test/simple_commanders_test_class.f90` | the store's and the plane file's suites | 2 5 |
| `ui/simple_test/simple_test_ui_class.f90` | the suites' help strings | 2 5 |
| `doc/policies/test_environment_policy.md` | the suites' rows, if needed | 2 5 |
| `doc/policies/importance_sampling_fractional_update_policy.md` | the chain's lifetime | 6 |
| `doc/policies/3D/reconstruct3D_policy.md` | the master's state and the hand-off | 6 |
| `doc/policies/layering_and_project_ownership_policy.md` | the hand-off, if needed | 6 |
| `doc/refactoring_notes/completed/resident_volume_assembly.md` | Progress, status | each |
| `doc/refactoring_notes/completed/resident_volume_assembly_report.md` | the report | 6 |
| `doc/refactoring_notes/README.md` | the row | 6 |

## Progress

(one entry per phase, written by the run)

### Phase 0, the base measured (2026-12-12)

Paths below are under `/home/elmlundho/agent_runs/rec_resident`. "Assembly" is the PCG master's reconstruction of an
iteration (`rec3D_master_exec`: reading and summing the parts' raw accumulators, the trailing chain, the
preconditioned conjugate-gradient (PCG) solves, the Fourier shell correlation (FSC), the maps and the nonuniform (NU)
filter); its `REC_ASSEMBLE` bench record is written once per assembly. A "part" is one of the distributed worker
processes that align particles and accumulate their share of the reconstruction.

**Base and machine.** The base is the run's HEAD `273be81fa`, which is `2a8a3a9ba` plus this plan alone, launched from
a clean clone with no launch differences, so ruling R4 needed no re-pin. The machine is the dell: Oracle Linux 8.10,
Intel Core Ultra 9 285 (24 cores, 8 performance and 16 efficiency, no hyperthreading), 62 GB, no GPU; GCC 15.2
(gcc-toolset-15), CMake 3.26.5. Configure line: `cmake -S <src> -B <tree> -DCMAKE_BUILD_TYPE=<Release|Debug>
-DBUILD_TESTS=ON -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF -DPython3_EXECUTABLE=/usr/bin/python3.12`, then `make -j20`
and `make install`; the numerical libraries (`.deps/`) were copied from the maintainer's checkout, not built. The base
source is a `git archive` in `scratch/keep/src_base`. Its Release build `scratch/keep/build_base` and Debug build
`scratch/keep/build_debug_0` pass the fast gate 15 of 15 each (`scratch/keep/build_base.gate.log`,
`scratch/keep/build_debug_0.gate.log`). Every timing ran alone on the machine; a logger of the processes that are not
the run's (`scratch/logs/foreign_load*.log`) saw none. The one-minute load before the timed runs was 0.15, 9.48, 7.11
and 7.90 (streptavidin), each the decaying average of the run's own previous job (ruling R1). Every key of the bgal and
streptavidin command lines parses at the base; `solve3D` sets `objfun`, `bfac` and `oritype` itself, and `gauref` and
`overlap` do not act on its stages; the lines are kept as written.

**Files changed.** This plan only: ruling R9 in decision 7 and in section 6's identity case (a), and this entry.

**A stop, and ruling R9 applied for the first time.** At the plan's first bgal line (the beta-galactosidase selection,
5061 particles, without `nsample`) `solve3D` samples 10000 particles an iteration by default, more than 0.9 of the
particles, so it forces full sampling, and no stage runs trailing reconstruction: the chain this plan moves into memory
never exists, and neither identity case would exercise it. The first session stopped on that. Its run,
`scratch/bgal/p0_base_1` (949.6 s, 101 assemblies, none trailing, final FSC 0.143 at 3.71 Å), is a reference without
trailing only. Ruling R9 gives every bgal run and identity case (a) `nsample=1500`; stages 5 to 8 then trail: 38, 40
and 43 trailing assemblies in the three timing runs, with `PCG TRAIL BLEND` lines and the chain pair on disk at the end.

**Premises ("What the reading found"), each checked at the base; all four hold.** (1) Both strategies reach
`rec3D_master_exec` through `assemble_refine3D_rec` once an iteration; the strategy object is a local of
`commander_refine3D`'s execution (one `refine3D` run), and `solve3D` runs each stage as an in-process `refine3D`.
(2) The chain is read in `close_distributed_half_job` after `scale_raw_accum`, written by `write_chain_half` before
`end_accum`, published by `write_chain_manifest` (manifest, then the provenance record); the stale check and the blend
weights read both chain headers and the manifest every trailing iteration, untimed. (3) A part reconstructs in
`rec3D_worker_exec` (called by the matcher), one `reconstructor%new` per state and half, timed as accumulator set-up;
`accumulate_rec_state_half` takes each batch's planes from `read_rec_obs_batch` and hands them to `accumulate_batch`.
(4) Untimed in the master: the display and the removal of earlier displays, `publish_reference_set`, the support
write, `write_output_diagnostics`, the stale check and blend weights, the kills at the end of a state. One correction:
`begin_reference_set` is timed, inside "fsc and cfar".

**The account: bgal three times** (`solve3D`, `nsample=1500`, 3 parts of 6 threads, seed 20261120, fresh copies one
after another; `scratch/bgal/p0_base_t{1,2,3}`, table `scratch/bgal/p0_base_t123.table.txt` by
`scratch/keep/tools/assemble_table.py`, the tool every later table comes from). Whole run 709.5, 749.1 and 798.7 s
(median 749.1 s, spread 89.2 s, 11.9 %); assembly summed over the run 240.08, 246.47 and 254.53 s (median 246.47 s,
spread 14.44 s, 5.9 %), a third of the run. The spreads come mostly from the number of iterations, which differs
between multi-threaded runs (ruling R2): 102, 104 and 107 iterations, 11, 14 and 17 assemblies in stage 8; per
assembly the means are 2.16, 2.18 and 2.19 s. Medians by stage (seconds; parts: the slowest part an iteration,
summed):

| Stage | Wall | Assemblies | Assembly | Chain | NU filter | Untimed | Part total | Part set-up |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 23.7 | 20 | 6.08 | 0 | 0 | 0.95 | 4.19 | 1.37 |
| 2 | 33.6 | 21 | 8.59 | 0 | 0 | 1.26 | 5.12 | 1.46 |
| 3 | 29.8 | 10 | 7.00 | 0 | 0 | 1.03 | 2.94 | 0.76 |
| 4 | 47.5 | 17 | 16.26 | 0.35 | 0 | 2.35 | 6.06 | 1.31 |
| 5 | 214.0 | 13 | 64.63 | 5.63 | 4.10 | 3.28 | 16.33 | 1.28 |
| 6 | 95.2 | 11 | 26.90 | 5.38 | 3.88 | 4.01 | 13.34 | 1.10 |
| 7 | 75.2 | 6 | 30.05 | 3.54 | 2.54 | 2.64 | 9.97 | 0.71 |
| 8 | 181.6 | 14 | 52.82 | 11.25 | 7.87 | 7.02 | 22.32 | 1.66 |
| final reconstruction | 47.8 | 1 | 33.66 | 0 | 0 | 5.07 | 12.59 | 0.43 |

Assembly phases summed over the run (median, min to max): base solve 81.30 (80.63-82.88), operator finalize 43.20
(43.02-44.27), untimed remainder 27.61 (26.81-28.63; 11.2 % of the assembly, so the records account for 88.8 %),
trailing chain 26.17 (24.64-26.74), ML (maximum-likelihood regularized) solve 21.57, NU filter 18.36 (17.14-20.43;
candidate filtering 4.77, objective 1.79, optimisation 5.74, composition 4.46 in the third run), FSC and cFAR 8.36,
operator set-up 6.26, solve finish 3.72, raw read 3.32 and summation 1.85, map output 3.29, project write 1.23.

**The parts and the hand-off.** The slowest part an iteration, summed over the run (median): preparation of the
observations 9.52 s, accumulator set-up 10.08 s, accumulation 61.64 s, write of the raw accumulators 5.43 s, total
91.87 s. The master reads 37.8 GB of raw accumulators over a run (36.3 to 39.8 GB). One raw file, the size of one chain
half at that stage's crop, is 17.8-18.1 MB (stage 1, `box_crop` 88) to 110.7-111.3 MB (stage 8, `box_crop` 162):
a resident chain of one state holds two halves, about 222 MB in stage 8. Under decision 8 the parts would hand over the
Fourier planes of their observations instead: a reconstructor at `box_crop` has `lims2` from -`box_crop`/2 to
`box_crop`/2 on both axes (`new_lattice`), so a plane is (`box_crop`+1)² single-precision complex values (8 bytes each),
212.5 kB in stage 8. Times the images the parts inserted (186 213 to 193 803 a run), that is 25.7 GB a run (25.0 to
26.6 GB), less than the raw bytes the master reads today.

**Decision 1's 15 % applied.** The accumulator set-up is 10.7, 11.0 and 10.5 % of the slowest part's partial
reconstruction (median 10.7 %): below 15 %, so the non-resident cut of the parts' set-up is not a Phase 3 candidate.
(Streptavidin's is 21.6 %; it is reported, not gated.)

**Thresholds frozen for later phases (measured here).** Decision 3: a change in Phases 3 and 4 is kept only if bgal's
assembly summed over the run falls by at least 2 % of the base median (4.93 s) and by more than twice the base spread
(2 × 14.44 = 28.88 s), so by more than 28.88 s. The bar is high because the spread carries the iteration count;
it is the plan's rule and stands. Decision 8 judges against the Phase 4 tree's own spread; the base's whole-run spread
is 89.2 s. Section 6's resolution range: the final reconstruction's corrected FSC 0.143 resolution (the resolution
`solve3D` reports and writes to the project) was 3.47, 3.47 and 3.51 Å; widened by half the range, a later run is
inside if it lies in 3.45 to 3.53 Å. The direct crossing of the base pair (3.67 to 3.71 Å, widened 3.65 to 3.73 Å) is
reported beside it.

**Does a part receive the queue name? (decision 8)** A part's job description is the master's command line
(`cmdline%gen_job_descr`); `qsys_name` is on it only if the user typed it, and `params%qsys_name` defaults to `local`.
An instrumented copy of the base (patch `scratch/keep/qsys_probe/qsys_probe.patch`, never in the tree) printed it in
both parts and the master on a short run (`scratch/qsys_probe/run1`: bgal `solve3D nstages=1 nparts=2`, 20
iterations): `params%qsys_name=local` in every line of all three processes. The queue actually used is taken by
`qsys_env` from the project's computing-environment segment first, then from `qsys_name`, then from `SIMPLE_QSYS`.
A project set up for a cluster queue therefore runs on that queue while master and parts both still read `local`.
The parts hold the master's value but not the queue: Phase 5 needs decision 8's internal key, set by the master from
its queue environment, as ruled.

**Identity cases, base against base (exclusions frozen).** (a) bgal `solve3D` with `nsample=1500 nthr=1 nparts=2`,
twice side by side (`scratch/identity/p0_a{1,2}`): 3340.8 and 3491.0 s, under the 5 h of section 6, so no subset is
made and the full selection is used. Both runs trail (43 `PCG TRAIL BLEND` lines each). Compared by
`scratch/keep/tools/ident_bgal_cmp.sh`: the 32 maps (`.mrc`) the run leaves, among them every stage's
`_stageNN_pproc` display, the FSC files (`fsc_state01.bin`, `rec_final_state01_fsc.tsv`), the chain files
(`rec_trail_state01_{even,odd}.bin`, the manifest and its provenance record) and the project's `ptcl3D` segment
(5513 records, printed by `print_project_field` at full single precision): identical, 35 of 35
(`scratch/identity/cmp_p0_a/report.txt`). The provenance record names the project by its absolute path; the tool
replaces that path by a token before comparing (a declared normalization, not an exclusion), so the base reference
could move to `scratch/keep/identity/base_a`, which compares identical again (`cmp_p0_a_moved`). (b)
`simulated_workflow_6vxx`, one execution at one thread, twice (`scratch/identity/p0_b{1,2}`, 2419.8 and 2414.9 s):
`test=identity` finds the 189 declared outputs the same (`scratch/identity/cmp_p0_b/identity_report.txt`). It runs
the shared-memory route through `rec3D_master_exec` and never trails (too few particles). Its projects store absolute
paths, so a moved run no longer compares (7 projects differ); the base reference of (b) for later phases is a third
base run made in place, `scratch/keep/identity/base_b` (2248.6 s), the same as the second in all 189 outputs
(`scratch/identity/cmp_p0_base_b`). Exclusions: none for (a), none for (b) beyond `test=identity`'s own run-specific
fields.

**Streptavidin once** (`scratch/strept/p0_base`, `nsample=5000`, 3 parts of 6 threads, table
`scratch/strept/p0_base.table.txt`): 796.4 s; 89 assemblies, 28 trailing; assembly 54.79 s, chain 5.10, NU filter
4.74, untimed 7.75 (14.1 %); the parts' set-up 21.6 % of the slowest part; raw read 10.3 GB, planes 28.8 GB; final FSC
0.143 at 3.12 Å (corrected 2.74 Å).

Exit: the account and the spreads are above; identity base against base holds for both cases; the exclusions are
frozen. The final maps of one base run of each data set are kept in `scratch/keep/maps/`.

### Phase 1, timers for what no timer covered (2026-12-12)

**What changed.** One source file, `src/main/strategies/parallelization/simple_rec3D_exec.f90`, and only timers (the
`L_BENCH_GLOB` bench flag guards each). The assembly record `BENCH/REC_ASSEMBLE_BENCH.txt` gains ten timing lines,
summed into its "% accounted for". `rec3D_master_exec` now times:
- "trailing chain check": the stale-chain check, the lookup of the chain pair and the population-rule blend weights
  read from the manifest;
- "display removal": the removal of earlier iteration displays and of the display's companion products;
- "display": the display map of the iteration (`write_state_display`) or a final's displays;
- "support write": the density window written beside the maps (and a final's mask);
- "pair averages": the averages of the half maps that become the shipped map and the display's source;
- "reference set publish": `publish_reference_set` (with a final's removal of the last iteration's NU products);
- "output diagnostics": `write_output_diagnostics`;
- "state teardown": the state's last bookkeeping and the release of its images;
- "final measurement": a final reconstruction's mask, its FSC measurement and the staging of its record;
- "final snapshot write": a final reconstruction's full-box raw snapshot.
Two existing phases cover more: "fsc and cfar" now also holds the second certification of the curve after the NU
filter, and the FSC of a stage's start-up reconstruction, which left the state before its time was added. The
record's common section counts the chain check in its "trailing chain" line. `begin_reference_set` stays inside "fsc
and cfar", where it already was. Nothing else changed; the parts' record is written in `strategies/search` and is not
touched. The table tool (`scratch/keep/tools/assemble_table.py`) now takes a record's phases from its TIMINGS
section; with it the Phase 0 tables come out byte for byte as before.

**Builds and gates.** `repo/build` (Release) and `scratch/keep/build_debug_1` (Debug) pass the fast gate 15 of 15
(`scratch/logs/p1_gate_release2.log`, `scratch/keep/build_debug_1.gate.log`); the frozen install judged here is
`scratch/keep/frozen/p1_timers2`. Identity against the base references of Phase 0: case (a), bgal at one thread
(`scratch/identity/p1_a`, 51:41, 43 trailing assemblies), identical in all 35 compared files
(`scratch/identity/cmp_p1_a/report.txt`); case (b), `simulated_workflow_6vxx` (`scratch/identity/p1_b`), all 189
declared outputs the same (`scratch/identity/cmp_p1_b/identity_report.txt`). A first frozen install
(`scratch/keep/frozen/p1_timers`, its bgal run `scratch/bgal/p1_timers`) left the stage start-up reconstructions'
FSC untimed (7 of 112 records between 69 and 96 %); it was fixed before any identity run was judged.

**The account (bgal once, as for Phase 0, `scratch/bgal/p1_timers2`, table `scratch/bgal/p1_timers2.table.txt`;
not a timing judged against the base).** The run took 736.3 s with 241.70 s of assembly in 112 records. The untimed
remainder fell from 27.61 s (median of the base runs, 11.2 %) to 0.96 s (0.4 %); every record accounts for 98.54 % or
more of its total, so none has to be named. Summed over the run (seconds, share of the assembly):

| Phase | s | % | Phase | s | % |
| --- | --- | --- | --- | --- | --- |
| base solve | 81.80 | 33.8 | operator set-up | 5.88 | 2.4 |
| operator finalize | 44.10 | 18.2 | raw read and summation | 4.81 | 2.0 |
| trailing chain | 24.15 | 10.0 | solve finish | 3.69 | 1.5 |
| ML solve | 21.27 | 8.8 | map output | 3.27 | 1.4 |
| NU filter | 17.55 | 7.3 | final measurement | 2.14 | 0.9 |
| reference set publish | 17.45 | 7.2 | display | 1.99 | 0.8 |
| fsc and cfar | 9.86 | 4.1 | project write | 1.26 | 0.5 |
| pair averages | 0.78 | 0.3 | display removal, snapshot, teardown, init | 0.71 | 0.3 |

The trailing chain check takes under half a millisecond a record (it prints as 0.000): the chain's 24 s are its read,
blend, write and publication. The base's untimed time was mostly `publish_reference_set` (17.5 s), which reads back
and digests every map of the reference set (the state map, its halves, the `_unfil` pair, the NU products, the FSC
file) and digests the particle field, every iteration.

**Order for Phases 3 and 4.** Three percent of the assembly is 7.3 s. At or above it: the base and ML solves and the
operator finalize (numerical work, Phase 3 looks there only for state rebuilt every iteration at an unchanged crop),
the trailing chain (Phase 2), the NU filter (Phase 4), the reference set publish (7.2 %) and FSC and cFAR (4.1 %).
The operator set-up (2.4 %) is a Phase 3 candidate by name; the state support costs nothing on bgal (`automsk=no`), and
the parts' set-up is not a candidate (decision 1, Phase 0). Phase 3's order: reference set publish, operator set-up
and the rebuilt parts of operator finalize, FSC and cFAR.

**One observation for the maintainer.** The two Phase 1 runs of bgal, whose code computes exactly what the base
computes, gave final corrected FSC 0.143 resolutions of 3.47 and 3.44 Å (direct crossing 3.67 Å in both). The
range frozen in Phase 0 from three base runs, 3.45 to 3.53 Å, is narrower than the base's own variation at 18
threads: a later run of an unchanged result can fall outside it. The range stays as frozen; a later phase reports
both crossings.

### Phase 2, the trailing chain held by the master (2026-12-12)

**What changed (two new files, eight changed, besides this plan).** Trailing reconstruction keeps, per state and half,
a running "chain" of raw accumulators (the sums the PCG solve starts from) that each iteration blends with the
current sample's sums. At the base the master read the chain pair from disk, blended it and wrote it back every
iteration. Now:
- `src/main/volume/simple_rec_trail_store.f90` (new): the type `rec_trail_store`, one refine3D run's chain. It keeps
  each state's even and odd halves as the records a chain file holds (`pack_raw_records`), blends them into the
  open accumulators with the file path's own arithmetic (`add_raw_records`, slice by slice through `add_raw_slice`),
  and at the run's end writes each pair with the bytes the base wrote at its last trailing iteration, then the
  manifest (the pair's generation, represented mass, contributor count and sizes), then the provenance record.
  Its tester `simple_rec_trail_store_tester.f90` (new; sub-suite "trailing chain store" of `unit_reconstruction`)
  checks that a held half writes `write_raw_accum`'s bytes, that a blend from memory leaves the accumulators word for
  word as the blend from the file (weights 0.3 and 0), that an empty half is its header alone, the store's
  compatibility checks, and that a manifest reads back exactly the represented mass the store keeps.
- `src/main/volume/simple_reconstructor.f90`: `pack_raw_records`, `add_raw_records` and `write_raw_records`;
  `write_raw_accum` and `write_raw_records` share the artifact's header and its publication (`open_raw_artifact`,
  `close_raw_artifact`), so both write the same statements.
- `src/main/volume/simple_refine3D_provenance.f90` and its tester: a `provenance_stamp` holds what a record states
  about its producer (the particle field's digests, the iteration, the settings) when the handoff is made;
  `publish_stamped_provenance` writes it later beside the files as they then are. `write_record`, which every record
  goes through, is now stamp plus write, the same statements. The tester checks that a record stamped now and
  written after the poses and the iteration moved on is the record written now.
- `src/main/strategies/parallelization/simple_rec3D_exec.f90`: `rec3D_master_exec` takes the store as an optional
  argument and uses it when the run trails. The state's pair is looked up in the store first (`find_chain_pair`;
  a pair that no longer matches is dropped and re-seeded), then on disk as before. The blend weights read the
  represented mass from the store, the chain is blended from it (and a carried chain added from it), the blended
  pair goes back into it, and the pair is published in it with its provenance stamp; nothing is written. Without a
  store every line of the file path runs as at the base.
- `src/main/strategies/parallelization/simple_refine3D_strategy.f90`: both strategies hold the store as an
  allocatable component, made at the end of `initialize` when the run trails, written first thing in
  `finalize_run` (before anything rewrites the particle field or signals the end), killed in `cleanup`;
  `assemble_refine3D_rec` passes it on. Decision 2: `carry_over_trail_rec_chains` logs "no complete trailing chain
  to continue from; it is re-seeded" and carries nothing for an incomplete set instead of stopping, and a continue in
  the same directory logs the same when the chain files or their manifest are missing.
- The new sub-suite is registered in `simple_commanders_test_class.f90`, the test UI's `suite=` help and the
  `unit_reconstruction` row of `doc/policies/test_environment_policy.md`.

**Decisions taken here.**
- The provenance record is written once, at the run's end, as planned, but with the content it had when the pair
  was last published (the stamp). A review of the first version found that a record digested at the run's end
  differs from the base's when the last iteration only carries the chain or a multi-state run skips a state at the
  end, and that `refine3D_local` would then accept a chain its record misdescribes.
- Decision 2 reaches the same-directory continue as well (above): the base stopped there when chain files were
  missing; a run that dies while it holds its chain now leaves no manifest, and the continued run re-seeds.
- The store exists only in runs that trail (`trail_rec=yes`): every other caller of the master passes none.

**Gates.**
- Unit: `unit_reconstruction` whole, 28 of 28 sub-suites, 3442 assertions (`scratch/p2_unit/unit_rec2.log`); the store
  sub-suite also on the Debug build (`scratch/p2_unit_dbg/store_dbg.log`). Mutation test: a blend weight off by 1e-4
  and a header mass off by one make 4 of its checks fail (`scratch/p2_unit/mut.log`); restored.
- Fast gate 15 of 15 on Release (`scratch/logs/p2_gate_release2.log`) and on the Debug build
  `scratch/keep/build_debug_2` (`scratch/keep/build_debug_2.gate2.log`).
- Identity against the base references (frozen install `scratch/keep/frozen/p2_store2`): case (a) identical in all 35
  files, among them both chain halves, the manifest and its provenance record, with 43 trailing assemblies and four
  run-end writes (one per trailing stage, 0.31 to 0.65 s each) (`scratch/identity/cmp_p2_a2/report.txt`); the
  reference-set record `recvol_state01.mrc.provenance` is identical too. Case (b): all 189 outputs the same
  (`scratch/identity/cmp_p2_b2`). The first version, before the review's fixes, was identical as well
  (`cmp_p2_a`, `cmp_p2_b`).
- Continue checks (`scratch/p2_cont2/report.txt`, `scratch/keep/tools/p2_cont.sh`): a `refine3D continue=yes` (two
  iterations, two parts) from the finished identity run carries its chain, blends it at its first assembly
  (`PCG TRAIL BLEND ... chain mass 5061`) and leaves the pair, manifest and record at its end; a second run from that
  result, killed with its process group in its second iteration, leaves the chain files without a manifest; a
  continue from what it left logs "no complete trailing chain to continue from; it is re-seeded", seeds from its
  sample and leaves a new pair at its end (generation 2).
- `simple_test_exec test=solve3D_addon` (it trails: 31 blends, 52 frozen terms) passes on the base and on Phase 2,
  twice each (`scratch/addon/*.log`); the Phase 2 metrics equal the base's second run's, the base's two runs differ
  in one reported correlation in the seventh digit at eight threads.

**The chain's seconds (bgal three times on the frozen Phase 2 install, `scratch/bgal/p2_t{1,2,3}`, table
`scratch/bgal/p2_t123.table.txt`; each run alone on the machine, no foreign load, `scratch/logs/foreign_load_p2.log`).**
The trailing chain inside the assembly records took 4.85, 4.73 and 4.83 s (median 4.83 s), against 24.15 s in Phase 1's
run and a median of 26.17 s (24.64 to 26.74) at the base; the run-end writes add 1.81, 1.83 and 1.92 s (four a run, one
per trailing stage, logged as `PCG TRAIL STORE`). The chain's stale check stays below a millisecond. By trailing stage
(medians, seconds, Phase 1 in brackets): stage 5 0.99 (5.46), 6 1.01 (5.42), 7 0.74 (5.02), 8 1.60 (7.99); the 0.36 s of
stage 4 is the stage-boundary seed, which keeps the file path. What remains per trailing assembly (about 0.12 s against
0.62 s) is the blend itself, packing the blended pair (two halves of about 111 MB in stage 8) and the provenance stamp.
The assembly summed over the run was 216.43, 220.63 and 220.93 s (median 220.63 s, spread 4.51 s) against the base's
median 246.47 s, and the whole run 704.3, 715.5 and 723.9 s (median 715.5 s) against 749.1 s; 112, 111 and 112
assembly records. The resident chain costs about 222 MB of the master's memory in stage 8 (peak RSS 4.76 to 4.86 GiB
against 4.62 to 4.83 GiB at the base). The final corrected FSC 0.143 was 3.47, 3.44 and 3.47 Å (direct 3.67 Å in all
three); Phase 2 is not judged on resolution (its result is the base's at one thread), and 3.44 Å again lies below the
range frozen in Phase 0, as in Phase 1.

Exit: the store's unit suite passes; identity (a) and (b) hold; the continue and add-on checks behave as the plan
says; the chain's seconds against Phase 1's are above.

### Phase 3, other per-iteration state (2026-12-12): nothing kept, no source edit

**Result.** No change was built; ruling R7 is applied here for the first time (a phase in which no change can pass
its gate and keep rule ends with its Progress entry and no source edit). The source tree is Phase 2's.

**Why nothing could be kept.** Decision 3 keeps a change only when bgal's assembly, summed over the run, falls by at
least 2 % of the base's sum (4.93 s) and by more than twice the base's spread of that sum, 2 x 14.44 = 28.88 s (Phase
0). A change can save at most what its phase costs, so every candidate was first bounded by its whole cost in Phase
2's three bgal runs (`scratch/bgal/p2_t{1,2,3}/BENCH`, the median of the sums over a run):

| Candidate | Seconds a run | What it would take |
| --- | --- | --- |
| operator set-up at an unchanged `box_crop` (the plan's first) | 5.85 | below the bar in whole |
| the state support | 0 | bgal runs with `automsk=no`: no density window is built |
| the parts' accumulator set-up | - | not a candidate: 10.7 % of a part's reconstruction, below decision 1's 15 % (Phase 0) |
| reference set publish | 17.86 | below the bar in whole; it re-reads and digests about ten maps and the particle field each iteration |
| FSC and cFAR | 9.82 | below the bar in whole |
| ML (regularized) solve | 20.89 | below the bar in whole |
| operator finalize | 38.72 (base) + 4.20 (ML) | finalizing the two halves at once would save at most half the base part, about 19 s; the code keeps them serial on purpose (the window's coordinates are memoized at module scope, FFT planning and the log are serial) |
| base solve | 79.17 | the PCG iterations themselves (94 % fast Fourier transforms and lattice traffic in the profile of `reconstruct3D_rec_state01_even_base_diagnostics.txt`); the halves already run concurrently and nothing in them persists across iterations, so a cut would change the numerics (decision 4) |

The NU filter (17.55 s in Phase 1) is Phase 4's. Building, identity-testing (about an hour) and timing (six runs,
about 72 minutes) a change whose rejection is already certain by this arithmetic was judged not worth the machine time;
the bounds are the record.

**Ideas met that change results (decision 4, counted for the report, none built).** Warm-starting the base solve from
the previous iteration's map, and fewer solve iterations: the base solve is 79 s a run, so at most that.

**For the maintainer.** The bar is set by the spread of the summed assembly, which is dominated by how many iterations
a multi-threaded run takes (11 to 17 assemblies in stage 8 at the base); per assembly the base runs differ by 1.4 %
(2.16 to 2.19 s), and Phase 2's three runs, with 111 to 112 assemblies, differ by 4.51 s in their sums. A keep rule on
the mean seconds per assembly, or on runs with the same iteration count, would let changes of 5 to 20 s be judged;
as ruled, only changes above 28.88 s can be kept. Superseded: ruling R10 replaced the keep rule and the phase was
redone ("Phase 3, redone under ruling R10" below).

### Phase 3, redone under ruling R10 (2026-12-12)

Ruling R10 replaced decision 3's keep rule (each change judged by its own step's bench timer per assembly record,
against Phase 2's tree timed interleaved with it) and widened section 6's resolution range to shells 93 to 95; both are
recorded where they belong above. It is applied here for the first time. Phase 2's tree is the reference.

**What was built (three changes, each to its own step, judged together from one frozen install,
`scratch/keep/frozen/p3r_b`); two are kept.**
- **A, the reference-set publish** (`src/fileio/simple_file_digest.f90`, `simple_refine3D_provenance.f90`). Each
  iteration the master records every map of the reference set with its size and 64-bit FNV digest (Fowler-Noll-Vo,
  a byte-serial hash), and the digests were the step's cost: its time per record grows with the maps' bytes (0.035 s
  at `box_crop` 88, 0.087 s at 120, the ratio of their voxel counts), about 0.4 GB/s. The hash mixes each 8-byte word
  as three 8-byte integers of which most bytes are zero; a run of zero bytes multiplies the state by a power of the
  prime, so each word now takes 9 multiplies instead of 24 (by `FNV_PRIME**5` and `FNV_PRIME**8` modulo 2**64,
  exact by associativity). Every digest keeps its value. A record's files are now digested concurrently, one file
  a thread (`files_digest`: names and sizes taken before the parallel region, open and close inside a named
  critical section, per-thread buffers; a name given twice is digested once). The fold also speeds every other
  reader of digests, among them the stage start-up's check of the previous reference set (in "fsc and cfar").
- **C, FSC and cFAR** (`src/main/image/simple_image_freq_anal.f90`). The cFAR (conical Fourier shell correlation,
  256 cones of 20 degrees) dominated the step: for each cone it tested every voxel of the half-volume and kept about
  6 %. `conical_fsc` now computes, for each row (h,k), the l range the cone can reach from the quadratic of the
  squared cone test (relaxed by 1e-9 of the largest squared radius, a voxel wider on each side, the whole row near a
  degenerate quadratic or for a cone of 90 degrees or more) and runs the existing test, unchanged, only there, in the
  same k, h, l order: the same voxels are added in the same order.
- **D, operator finalize** (`src/main/volume/simple_reconstructor.f90`; not kept, removed). The preconditioner, the kernel and the ML
  prior arrays (68 MB each at `box_crop` 162) were allocated and zeroed serially every iteration, and the kernel's
  calibration was a serial array product; both ran on the master's team, plane by plane. The change failed its
  keep rule (below) and was removed; its patch is `scratch/keep/phase3r/D/operator_finalize_zero_fills.patch`.

**Tests.** `unit_core suite=fileio`: a file of 200001 words with a signed tail against the FNV computed byte by
byte; concurrent digests by teams of four and one against each file's own, with a missing file, an empty one and a
repeated name (133 checks). `unit_image suite=image`: the conical FSC against the full scan, word for word, at boxes
24, 26 and 64, cones of 5 to 70 degrees, directions on the axes, at the cone's critical tilt and either side of it,
a little beyond the degenerate band on both sides, and random, by teams of four and one (393 checks). Mutation
tests: a wrong `FNV_PRIME5`, and two cone ranges each a voxel too narrow, fail their checks
(`scratch/p3r_unit/*_mut*.log`). A review by a subagent found no defect that changes a result and three latent ones
outside today's inputs (a file named twice, cones of 90 degrees or more, a copy of the row limits per row), all
fixed before the judged build. On the kept tree (A and C): `unit_reconstruction` 28 of 28 sub-suites, 3442 checks;
fast gate 15 of 15 on Release (`scratch/logs/p3r_gate_release3.log`) and on the Debug build
`scratch/keep/build_debug_3r` (`scratch/keep/build_debug_3r.gate3.log`); the changed suites also on Debug
(`scratch/p3r_unit_dbg`).

**Identity**, against Phase 0's base references, at one thread. Of the judged install (A, C and D, `p3r_b`): case (a)
identical in all 35 files with 43 trailing blends; the reference-set record (the size and digest of every map of the
set) and the chain's provenance record identical with the project's path normalized; case (b) the same in all 189
declared outputs, and its diagnostics text the same in every line that is not a time (the cFAR summary took 4.54 s
at the base and 1.25 s here, at one thread). After D was removed, of what is kept (A and C, `p3r_c`), as R10 asks:
case (a) identical in all 35 files with 43 trailing blends and the reference-set record identical
(`scratch/identity/cmp_p3r_a/report.txt`); case (b) the same in all 189 outputs
(`scratch/identity/cmp_p3r_b/identity.log`), its diagnostics text the same in every line that is not a time.

**Ruling R10's judgment.** bgal six times, alone and interleaved: the change (`p3r_b`), then the reference
(Phase 2's tree, `scratch/keep/frozen/p2_store2`), three times; no foreign load in any 30 s sample
(`scratch/logs/foreign_load_p3r.log`; `uptime` with every run in `scratch/bgal/p3r_seq.log`). The judge,
`scratch/keep/tools/r10_judge.py`, gives (`scratch/bgal/p3r_judge.txt`; seconds per assembly record, medians of three):

| Step | Change | Reference | Saving | Bar: 2 x spread | Seconds a run | Verdict |
| --- | --- | --- | --- | --- | --- | --- |
| reference set publish (A) | 0.0175 | 0.1656 | 0.1481 | 0.0118 | 16.74 | kept |
| fsc and cfar (C) | 0.0317 | 0.0889 | 0.0572 | 0.0052 | 6.46 | kept |
| operator finalize (D) | 0.3750 | 0.3921 | 0.0171 | 0.0241 | 1.93 | not kept |
| operator setup (no change; a control) | 0.0504 | 0.0535 | 0.0031 | 0.0051 | 0.35 | - |

The whole assembly's mean per record fell from 1.98 s to 1.74 s, so no cost moved into another step. Over a run the
assembly summed to 191.42, 192.88 and 201.07 s with the changes against 221.48, 224.77 and 225.93 s (medians 192.88
and 224.77 s), and the whole run took 665.8, 685.0 and 718.6 s against 743.8, 725.4 and 747.9 s (medians 685.0 and
743.8 s; the iteration count still moves the whole run). The master's peak RSS was 4.81 to 4.89 GiB against 4.69 to
4.87 GiB. Corrected FSC 0.143: 3.47, 3.47, 3.51 Å with the changes, 3.47, 3.44, 3.51 Å on the reference (shells 93
to 95, the range of ruling R10; the direct crossing 3.67 Å in all six). Tables `scratch/bgal/p3r_{chg,ref}_t123.table.txt`.
D saved about 2 s a run, less than twice the spread of its step, and was removed; R10 then asks for identity of what
remains, below.

**Not built, and why.**
- Finalizing the two halves' operators at once (at most about 19 s a run): the code keeps it serial on purpose, and
  the identity cases run the master at one thread, where the halves are serial anyway, so no gate could show the
  concurrent path identical. Left to the maintainer.
- Keeping the operator, its work image and plans and its accumulators across iterations at an unchanged crop
  (operator set-up 5.85 s a run; the work image's allocation, zeroing and planning a part of finalize): the
  reconstructors are made per state and iteration inside the master; keeping them needs an owner across iterations
  like the trailing store, a larger change than this phase's.
- Threading the deapodization and support products: they are `pure` and also run inside the solves' parallel
  sections, where a new parallel loop would nest.

**Files changed by the redone phase** (`review/phase_3.diff`): `src/fileio/simple_file_digest.f90`,
`src/main/volume/simple_refine3D_provenance.f90`, `src/main/image/simple_image_freq_anal.f90`, their testers
`src/fileio/simple_fileio_tester.f90` and `src/main/image/simple_image_tester.f90`, and this plan (ruling R10 in
decision 3 and section 6, the file table's rows for the five files and for `simple_reconstructor_tester.f90`, whose
change left with D, the superseded note on the first Phase 3 entry, this entry).

Exit: identity (a) and (b) hold for what is kept (above); every change is recorded, kept or removed, with its numbers.

### Phase 4, the nonuniform filter (2026-12-12): nothing kept, no source edit

**The split on bgal's maps.** The NU filter (`nonuniform_filter_state` and `nu_filt/`) runs in the assemblies of
stages 5 to 8. Its own timers, summed over each of Phase 2's three bgal runs (`scratch/bgal/p2_t{1,2,3}/BENCH`), give:
18.02, 18.00 and 17.51 s in 39, 39 and 38 assemblies (0.46 s each). Of that, the candidate filtering (the bank of
low-passed half maps) takes 4.06 to 4.14 s, the objective 1.50 to 1.53 s, the optimisation (choosing a local cutoff per
voxel) 4.96 to 5.14 s, and the composition of the filtered maps 3.88 to 4.06 s. The envelope costs nothing here
(bgal runs with `automsk=no`), and 3.08 to 3.26 s is spent outside these timers, writing the `_nu_filt` products. The
matching low-pass handoff takes 0.04 s.

**Why nothing could be kept.** Decision 3 keeps a change only if bgal's summed assembly falls by more than 28.88 s
(Phase 0). The whole NU filter costs about 18 s a run, so no identical change of it, not even its removal, can meet
the bar. As in Phase 3, no change was built or timed, and ruling R7 applies: the phase ends with this entry and no
source edit. The NU sub-suite of `unit_reconstruction` passes on the tree as it stands, which is Phase 2's (73 checks,
`scratch/p4_unit/nu.log`); identity (a) and (b) are those of Phase 2, since no source changed.

**Ideas met that change results (decision 4, counted for the report, none built).** A coarser candidate bank saves at
most the candidate filtering, about 4.1 s a run. Single precision in the objective saves at most the objective,
about 1.5 s. Skipping the spherical replay saves nothing on bgal, because no replay runs without a density window. Superseded: ruling R10
replaced the keep rule and the phase was redone ("Phase 4, redone under ruling R10" below).

### Phase 4, redone under ruling R10 (2026-12-12)

The reference is Phase 3's kept tree (`scratch/keep/frozen/p3r_c`), as ruling R10 asks (the tree before the change).

**Where the filter's time goes.** On the kept tree the NU (nonuniform) filter took 16.45, 17.29 and 18.83 s in the
three bgal runs of the redone Phase 3, 37 to 41 calls of about 0.45 s (stages 5 to 8): candidate filtering 3.7 to
4.5 s, objective 1.4 to 1.6, optimisation 4.8 to 5.3, composition 3.6 to 4.2, and about 3.0 to 3.3 s outside these
timers (the four `_nu_filt` products written and the statistics). A reading of `nu_filt/` found that the composition
filtered each half again for every label: the same copy, edge taper, forward transform, Butterworth low-pass and
inverse transform the bank had just done to score the candidates, of the same two maps.

**What was built (one change to the NU filter step, `scratch/keep/frozen/p4r_b`).**
- The bank keeps what it filtered: a small type `nu_filtered_halves` (`new`/`kill`; in `simple_nu_filter.f90`) holds
  the coarsest candidate's even and odd volumes whole and the finer rungs at the support's voxels (about 130 MB at
  `box_crop` 162, alive from the bank to the composition). `setup_nu_dmats` fills it after each candidate's inverse
  transform when the caller passes one; `nu_filter_vols` then composes from it with the per-voxel expressions and
  label order of the old composition (`compose_nu_labels_from_kept`), and without one filters again as before (the
  `nu_filt3D` command's path, unchanged). `nonuniform_filter_state` passes one. That the two give the same words was
  checked by reading (the same input maps, which nothing between the two calls writes; the same profiles; the paired
  and single filter the same product per element; the same transforms) and is held by a test.
- Two serial fills of a whole volume that ran per candidate and per (level, candidate) pair (about 36 a call at eight
  rungs) run on the team: the candidate's cost map set to `huge` and the unpacked raw cost zeroed.
- Not built: the Potts sweep's neighbour gathering and skipping columns no voxel reads in the level loop (1 to 2 s
  a run at most, the second data-dependent), keeping masks, norms and work images across calls (needs state across
  calls), and threading `copy_fast`, `copy` and the noise passes (in `src/main/image`, outside this phase's files).

**Tests.** `unit_reconstruction` sub-suite "nonuniform filtering": `test_composition_kept` composes by filtering
again and from the kept candidates, with hard labels and with soft cutoffs beside the auxiliary (ML) member, by a team
of up to four and by one thread, and compares every word (76 checks; 28 of 28 sub-suites, 3445 checks); the existing
`test_composition_per_label` still holds each composed voxel to its label's candidate bit for bit. Mutation test: the
odd half kept as the even one fails it (`scratch/p4r_unit/mut2.log`). A review by a subagent found no defect that
changes a result; its fixes (a leak in the test, the store sized to the rungs it serves, two comments) are in the
judged build. Fast gate 15 of 15 on Release (`scratch/logs/p4r_gate_release2.log`) and Debug
(`scratch/keep/build_debug_3r.gate5.log`); the NU sub-suite on Debug.

**Identity**, against Phase 0's base references at one thread, of the judged install: case (a) identical in all 35
files with 43 trailing blends (`scratch/identity/cmp_p4r_a/report.txt`). The NU filter runs in stages 5 to 8 of that
run, and its filtered halves are the next iteration's references, so the identical particle field and maps show its
outputs identical in every iteration; the reference-set record is identical too. Case (b) the same in all 189 outputs
(`scratch/identity/cmp_p4r_b/identity.log`).

**Ruling R10's judgment.** bgal six times, alone and interleaved: the change (`p4r_b`), then the reference
(`p3r_c`), three times; no foreign load in any 30 s sample (`scratch/logs/foreign_load_p4r.log`; `uptime` with every
run in `scratch/bgal/p4r_seq.log`). Judged by the step it changes, the NU filter (`scratch/bgal/p4r_judge.txt`;
seconds per assembly record, medians of three):

| Timer | Change | Reference | Saving | Bar: 2 x spread | Seconds a run |
| --- | --- | --- | --- | --- | --- |
| nonuniform filter (the step) | 0.1209 | 0.1570 | 0.0361 | 0.0273 | 4.04, kept |
| of which composition | 0.0015 | 0.0336 | 0.0322 | 0.0060 | 3.60 |
| of which candidate filter | 0.0364 | 0.0355 | -0.0009 | 0.0093 | -0.10 |
| of which optimisation | 0.0412 | 0.0456 | 0.0044 | 0.0081 | 0.49 |

The change was declared as one change to one step before the runs (journal) and is kept as one: the composition
gives the gain; the threaded fills show no gain of their own that the spreads can resolve (the candidate filter also
now copies what it keeps, which offsets its faster fill). The whole assembly's mean per record did not rise (1.760 s
on the reference, 1.744 s with the change). The summed assembly was 197.95 s against 197.80 s (medians), equal only
because one run with the change took 116 assemblies against 110 to 113; the whole run took 681.6, 752.4 and 692.0 s
against 715.0, 684.4 and 695.4 s. The master's peak RSS was 4.77 to 4.82 GiB against 4.70 to 4.76 GiB, the kept
candidates' memory. Corrected FSC 0.143: 3.44, 3.51, 3.47 Å with the change, 3.47 Å in all three reference runs
(shells 93 to 95; the direct crossing 3.67 Å in all six). Tables `scratch/bgal/p4r_{chg,ref}_t123.table.txt`.

**Files changed by the redone phase** (`review/phase_4.diff`): `src/main/nu_filt/simple_nu_filter.f90`,
`simple_nu_filter_bank.f90`, `simple_nu_filter_apply.f90`, `simple_nu_filter_state.f90`, the tester
`simple_nu_filter_tester.f90` (its file-table row added by the run), `src/main/volume/simple_nu_state_filter.f90`, and
this plan (the row, the superseded note on the first Phase 4 entry, this entry).

Exit: the NU sub-suite bit for bit (and the new comparison), identity (a) and (b), this entry.

### Phase 5, master accumulation (2026-12-12): built, measured, not kept

**What was built and is now removed.** On the local queue each part of a refine3D iteration wrote, instead of its raw
accumulators, the Fourier planes of its reconstruction observations, and the master accumulated the whole iteration
itself. The tree is back to Phase 4's (every file equal to `scratch/keep/phase4_start`). The patch is
`scratch/keep/phase5/master_accumulation.patch` (`patch -p1` from the repository root onto Phase 4's tree; it reproduces
the files kept in `scratch/keep/phase5/tree`). It held:
- `src/main/volume/simple_rec_obs_planes.f90` (new): the type `rec_obs_planes`, one part's plane file of an
  iteration. The header holds a magic, a version, the part and the part count, the producer's provenance (the raw
  artifacts' provenance, which names the iteration), the state and half layout, `box_crop`, the plane bounds `lims2`
  and the particle indices; the planes follow in the same order (single-precision complex), and the file is published
  at its close. The reader takes one state half across every part's file in part order, in batches that may cross
  from one part into the next, and checks each header against its own provenance, part count, box and bounds. Its
  tester (sub-suite "reconstruction plane files" of `unit_reconstruction`, 6 checks) reads two parts of two states
  back plane for plane, in batches of one to five, with halves empty in the first or the last part.
- `simple_rec3D_exec.f90`: with the internal key `rec_planes=yes` the worker writes the planes that
  `read_rec_obs_batch` makes and opens no reconstructor; `accumulate_rec_state_half` takes the plane file in place of
  the read session, so the master runs the parts' own routine and does no FFT. The master accumulates a state's base
  pair from the planes, one half after the other at its full threads (`accumulate_batch` opens its own parallel
  regions), except for a final's snapshot or a carried chain. It stops if a plane's particle has another state or
  half than its merged field. Phase 2's chain is blended into these accumulators as into the raw reduction's. Bench
  lines: plane bytes, plane read, plane accumulation.
- `simple_refine3D_strategy.f90`: the master's rule for each reconstructing iteration (`rec_planes_route`: the
  local queue, no weighted-insertion extras, so `topk = 1` or `cont_view`, and no state weight set), passed to the
  parts as the key and to the assembly.
- The key `rec_planes` in `simple_parameters.f90` and `simple_parameters_parse.f90`; `refine3D_rec_planes_fname` in
  `simple_refine3D_fnames.f90`; the sub-suite's registration, help string and policy row.

**Decisions taken here.**
- The route also excluded a state weight set (`m_estimator=flex`), since the planes carry no weights. This narrows
  decision 8's rule; bgal does not use it.
- The master's accumulators were made per state and iteration, not kept allocated across iterations as the phase
  line says. The master's operator set-up costs 5.85 s in a whole bgal run (Phase 3), far below the spread the keep
  rule tolerates. They were zeroed once, not twice.
- A review of the first version found the plane files without an iteration identity. The header got the part count
  and the producer's provenance, and the master's check of each particle's state and half against its field.
- On bgal the route runs only in stages 6 to 8 (`cont_view`; stages 1 to 5 insert extra poses at `topk 3`). Each
  stage's start-up reconstruction (a nested `run_rec3D` of all particles) keeps the raw files.

**Gates (on the patch's tree).**
- `unit_reconstruction` 29 of 29 sub-suites, 3448 assertions; fast gate 15 of 15 on Release
  (`scratch/logs/p5_gate_release2.log`) and on Debug (`scratch/keep/build_debug_5.gate.log`); the plane and store
  sub-suites alone on Debug (`scratch/p5_unit_dbg`).
- The route under bounds checks: a distributed `refine3D` on the Debug build (`refine=prob topk=1`, two parts, two
  iterations, `box_crop=100`) took it in both iterations (1518 planes, 123.9 MB each), ended rc 0 and left no plane
  file (`scratch/p5_unit_dbg/route_dbg_*`).
- Identity (a) with the route forced off (an experimental copy whose rule returns false, patch
  `scratch/keep/p5_off/route_off.patch`, frozen `scratch/keep/frozen/p5_off2`): identical in all 35 files to the
  reference Phase 2's (Phase 4's) tree matches, no plane byte in any of its 115 assembly records
  (`scratch/identity/cmp_p5_a_off2/report.txt`).
- `simulated_workflow_6vxx` profile, `nseeds=3`, on the final build (`scratch/p5_prof/p5b`): all three seeds pass
  (map-truth correlation 0.923, 0.916, 0.915; floor 0.8). It runs in shared memory and never takes the route.

**Decision 8's keep rule.** bgal six times, alone and interleaved with and without the route (frozen
`scratch/keep/frozen/p5_planes2` and Phase 4's `p2_store2`), at 3 parts of 6 threads; no foreign load in any 30 s
sample (`scratch/logs/foreign_load_p5.log`); tables `scratch/bgal/p5_{on,off}_t123.table.txt`.

| | with the route | without (Phase 4) |
| --- | --- | --- |
| wall (s) | 716.6, 728.1, 784.3 | 755.1, 729.3, 722.5 |
| median, spread (s) | 728.1, 67.7 | 729.3, 32.6 |
| assembly summed (s), median | 254.06 | 226.42 |
| iterations in stages 6-8 | 27, 27, 31 | 29, 27, 27 |
| stages 6-8 wall per iteration (s) | 12.27, 12.27, 12.49 | 12.25, 12.37, 12.20 |
| corrected FSC 0.143 (Å) | 3.44, 3.44, 3.47 | 3.51, 3.44, 3.47 |
| peak RSS (GiB) | 4.70 to 4.80 | 4.73 to 4.81 |

The direct crossing was 3.67 Å in all six runs. The timing clause holds (728.1 s is not above 729.3 + 32.6 s), but
the route gains nothing measurable: 1.2 s of median, and the same seconds per iteration. The resolution clause fails
as written: the route's median corrected FSC 0.143 resolution, 3.44 Å, lies below the range frozen in Phase 0
(3.45 to 3.53 Å). The Phase 4 tree gave the same 3.44 Å in one of its three runs here, and the unchanged code gave it
in Phases 1 and 2, so 3.44 Å is the base's own variation, one shell better than the range. Section 7 relaxes no
tolerance, so the change is not kept (ruling R7). With the gain at nothing, the outcome would be the same if the range
had held 3.44 Å.

**The split and the plane bytes** (refinement iterations of stages 6 to 8, the ones the route takes; medians of three
runs, summed over a run; `scratch/keep/tools/p5_split.py`, `scratch/bgal/p5_{on,off}_split.txt`):

| | with the route | without |
| --- | --- | --- |
| parts, slowest an iteration: total (s) | 3.27 | 33.01 |
| of which preparation, set-up, accumulation, write | 1.23, 0, 0, 0.81 (plane write) | 2.62, 2.67, 24.10, 2.41 (raw write) |
| parts, all summed (s) | 8.97 | 93.90 |
| master: plane read, plane accumulation (s) | 1.84, 27.15 | - |
| master: raw read, raw summation (s) | - | 1.45, 0.71 |
| master: base solve, ML solve (s) | 22.97, 8.45 | 23.27, 8.49 |
| master: assembly in these iterations (s) | 114.59 | 87.29 |
| bytes the master read | planes 7.58 GB (27 iterations) | raw files 14.9 GB (27 iterations) |

An iteration moves about 1.08 s off the slowest part (1.20 to 0.12 s) and adds about 0.99 s to the master
(accumulation 1.01 s and plane read 0.06 s, against 0.08 s of raw read and summation). The master accumulates the three
parts' particles at three times a part's threads, so the accumulation is moved, not shortened (1.01 s at the master
against 0.89 s at the slowest part). The route saves the parts' accumulator set-up and raw write and the master's raw
read and summation (about 0.27 s an iteration) and pays the plane write and read (about 0.10 s): about 0.1 s an
iteration net, some 3 s a run, well inside the spread. The solve does not change. The corrected crossings are shells
93, 94 and 95 (3.51, 3.47 and 3.44 Å); the frozen range holds shells 93 and 94. An iteration's planes (1518 particles) take 241, 277 and 323 MB at
`box_crop` 140, 150 and 162. They grow with the particles; the raw files, 0.55 GB an iteration here, grow with the box
and the part count. With three times bgal's sample, the planes would outweigh the raw files.

Exit: identity (a) with the route forced off equals Phase 4's tree; decision 8's keep rule was applied and the
change removed; the split and the plane bytes are above. The tree is Phase 4's again: `repo/build` reconfigured,
rebuilt and installed, fast gate 15 of 15 (`scratch/logs/p5_restore_gate.log`), `unit_reconstruction` 28 of 28,
3442 assertions, as in Phase 2 (`scratch/p5_unit/restored_unit_rec.log`).

### Phase 6, close (2026-12-12)

Ruling R10 stopped the first close (its policy lines, README row and report draft stayed in the tree) and Phase 6
ran again on the final tree: Phase 1's timers, Phase 2's resident chain, the redone Phase 3's digests and conical
FSC, the redone Phase 4's NU composition (frozen install `scratch/keep/frozen/p6r_final`, the binary of Phase 4's
judged install).

**Files changed in this phase.** `doc/policies/3D/reconstruct3D_policy.md` (the master's resident chain, after the
chain-artifact paragraph; one sentence that the plane hand-off was measured and not adopted),
`doc/policies/importance_sampling_fractional_update_policy.md` section 7 (where the chain lives during a run, when it
is written, what a crash leaves), `doc/refactoring_notes/README.md` (this plan's row), the report
`doc/refactoring_notes/completed/resident_volume_assembly_report.md` (new) and this plan (the status line, this entry).
The layering policy is unchanged: its row asks for a line about the hand-off if needed, and the hand-off is the
base's.

**Exit items.**
- bgal three times on the final tree, alone (`scratch/bgal/p6r_t{1,2,3}`, table `scratch/bgal/p6r_t123.table.txt`,
  `uptime` in `scratch/bgal/p6r_seq.log`, no foreign load in `scratch/logs/foreign_load_p6r.log`): whole run 691.3,
  707.5 and 694.2 s (median 694.2 s against 749.1 s at the base), assembly 198.17, 197.13 and 196.39 s (median 197.13
  s against 246.47 s), corrected FSC 0.143 3.44, 3.47 and 3.44 Å, inside ruling R10's range. Streptavidin once
  (`scratch/strept/p6r_final`): 736.0 s against 796.4 s, assembly 42.44 s against 54.79 s, corrected FSC 2.74 Å as at
  the base. The final maps of both are in `scratch/keep/maps/p6r_t1` and `scratch/keep/maps/strept_p6r_final`.
- `test=solve3D_addon` passes, its metrics identical to the base's second run and to Phase 2's (`scratch/addon/p6r.log`).
- `multistate_workflows suite=states` passes every floor once (`scratch/multistate/p6r.log`).
- The continue checks behave as decision 2 says (`scratch/p6r_cont/report.txt`).
- Fast gate 15 of 15 on Release (`scratch/logs/p6r_gate_release.log`) and Debug
  (`scratch/keep/build_debug_3r.gate6.log`) of the final tree.
- The policy lines, the README row, the plan's status line and the report, with seconds per stage and per assembly
  phase base against final, the load, decision 4's counts, Phase 5's numbers for a single owner of the accumulators,
  and a commit message.
