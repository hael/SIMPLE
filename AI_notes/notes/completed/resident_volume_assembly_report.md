# Volume assembly that keeps its state in the master: report

Run `rec_resident`, 2026-12-12, unattended on the dell (Intel Core Ultra 9 285, 24 cores, no GPU), on the base
`273be81fa` (`2a8a3a9ba` plus the plan). Plan: [resident_volume_assembly.md](resident_volume_assembly.md); its Progress
section holds the detail of every phase. Paths below are under `/home/elmlundho/agent_runs/rec_resident`; the per-phase
diffs are `review/phase_N.diff`. "Assembly" is the PCG (preconditioned conjugate gradient) master's reconstruction of
one iteration (`rec3D_master_exec`), timed by its `REC_ASSEMBLE` bench record; a "part" is a distributed worker process;
the "trailing chain" is the per-state running sum of raw accumulators that trailing (fractional-update) reconstruction
blends with each iteration's sample.

## 1. What was learned

On bgal (`solve3D`, 3 parts of 6 threads, `nsample=1500`; medians of three runs each, alone on the machine) the volume
assembly took 197.1 s a run on the final tree against 246.5 s at the base, 20 % less (1.76 against 2.18 s per assembly
record, 112 and 113 records), and the whole run 694.2 s against 749.1 s. Every output is the base's byte for byte at
one thread. Kept: the trailing chain held in the master's memory for a `refine3D` run (Phase 2: 26.2 s to 4.6 s, plus
about 1.9 s of run-end writes); timers for what no timer covered (Phase 1: the untimed remainder from 27.6 s to 1.0 s);
the reference set's file digests (Phase 3: about 17.9 s to 2.0 s); the cFAR's conical FSC (Phase 3: "FSC and cFAR"
about 9.9 s to 3.5 s); the NU (nonuniform) filter's composition from the candidates it already filtered (Phase 4: 18.4
s to 13.6 s). The solves, the operator and the parts' work are the base's (base solve 81.3 and 81.7 s, operator
finalize 43.2 and 44.0 s, the slowest part's reconstruction 91.9 and 92.2 s). On streptavidin (one run each) the
assembly took 42.4 s against 54.8 s and the run 736.0 s against 796.4 s.

Seconds by stage, base against final (medians of the three runs, stage by stage; the iteration count of stages 7
and 8 differs between multi-threaded runs, so the last column compares like with like):

| Stage | Wall | Assemblies | Assembly | Per assembly |
| --- | --- | --- | --- | --- |
| 1 | 23.7 / 22.9 | 20 / 20 | 6.08 / 5.31 | 0.30 / 0.27 |
| 2 | 33.6 / 32.2 | 21 / 21 | 8.59 / 7.54 | 0.41 / 0.36 |
| 3 | 29.8 / 28.4 | 10 / 10 | 7.00 / 6.02 | 0.70 / 0.60 |
| 4 | 47.5 / 45.3 | 17 / 17 | 16.26 / 13.55 | 0.96 / 0.80 |
| 5 | 214.0 / 206.1 | 13 / 13 | 64.63 / 55.47 | 4.97 / 4.27 |
| 6 | 95.2 / 87.3 | 11 / 11 | 26.90 / 17.63 | 2.45 / 1.60 |
| 7 | 75.2 / 94.6 | 6 / 8 | 30.05 / 32.53 | 5.01 / 4.07 |
| 8 | 181.6 / 131.6 | 14 / 11 | 52.82 / 27.97 | 3.77 / 2.54 |
| final reconstruction | 47.8 / 45.2 | 1 / 1 | 33.66 / 31.76 | 33.66 / 31.76 |

Seconds by assembly phase, summed over a run (medians of three runs; tables `scratch/bgal/p0_base_t123.table.txt` and
`scratch/bgal/p6r_t123.table.txt`):

| Assembly phase | Base | Final |
| --- | --- | --- |
| base solve | 81.30 | 81.73 |
| operator finalize | 43.20 | 43.98 |
| trailing chain | 26.17 | 4.60 |
| ML (maximum-likelihood regularized) solve | 21.57 | 21.63 |
| nonuniform filter | 18.36 | 13.56 |
| FSC and cFAR | 8.36 (9.86 under Phase 1's wider timer) | 3.52 |
| operator set-up | 6.26 | 5.92 |
| raw read and summation | 5.17 | 5.43 |
| solve finish | 3.72 | 3.73 |
| map output | 3.29 | 3.28 |
| project write | 1.23 | 1.12 |
| reference set publish | untimed (17.45 in Phase 1's run) | 1.98 |
| display and its removal, pair averages, a final's measurement and snapshot, state teardown | untimed (about 5.5 in Phase 1's run) | 5.56 |
| untimed remainder | 27.61 | 0.97 |
| total | 246.47 | 197.13 |

Findings, each with its evidence in the plan's Progress:

1. **The chain's disk round trip was the largest per-iteration cost the master could drop without changing a byte.**
   At the base the master read the chain pair from disk, blended it and wrote it back every trailing iteration: 26.17 s
   a bgal run (10 % of assembly). Held in memory for the run and written once at its end (Phase 2), it costs about
   4.8 s in the assemblies plus about 1.9 s of run-end writes (one per trailing stage), and every output stays byte for
   byte the base's at one thread. The price is the chain in the master's memory, two halves of about 111 MB at stage
   8's crop.
2. **Eleven percent of the base's assembly was untimed, and most of it was the hash of the reference set.**
   `publish_reference_set` (17.9 s a run) records the size and 64-bit FNV digest of every map of the reference set
   each iteration, and the byte-serial hash ran at about 0.4 GB/s. Each 8-byte word was hashed as three 8-byte
   integers whose upper bytes are zero; folding each run of zero bytes into one multiply by a power of the prime
   (exact modulo 2**64) and digesting a record's files concurrently cut the step to 1.9 s a run with the same digests
   (Phase 3, redone).
3. **The cFAR spent most of the FSC step testing voxels outside its cones.** For each of 256 cones of 20 degrees the
   conical FSC tested every voxel of the half-volume and kept about 6 %. Testing only the l range each row's cone can
   reach, with the same test, voxels and order, cut "FSC and cFAR" from about 10 to 3.5 s a run (Phase 3, redone).
4. **The NU filter filtered each half twice.** Its composition repeated, for every label, the taper, transform and
   low-pass its candidate bank had just computed from the same maps; composing from the kept candidates saved 4.0 s a
   run (Phase 4, redone).
5. **A keep rule on the summed assembly measures the iteration count.** Multi-threaded bgal runs take 11 to 17
   assemblies in stage 8, so the summed assembly varies by 14 s while the seconds per assembly vary by 1.4 %. Under
   decision 3's bar (28.88 s) no identical change could be kept; ruling R10's per-step, per-record rule judged the
   changes above, each against the tree before it, interleaved, and removed one that saved 1.9 s (threading the
   operator finalize's zero fills).
6. **Accumulation in the master moves the work; it does not shorten it** (Phase 5, built, measured, removed). Per
   iteration of bgal's late stages the slowest part lost 1.08 s and the master gained 0.99 s, since the master
   accumulates the three parts' particles at three times a part's threads.
7. **bgal's resolution varies over three FSC shells at the base.** The corrected crossing falls on shell 93, 94 or 95
   (3.51, 3.47 or 3.44 Å) in runs of unchanged code; ruling R10 widened the range to all three.

## 2. What changed, phase by phase

| Phase | Kept in the tree | Files (diff) |
| --- | --- | --- |
| 0, base measured | the account, ruling R9 recorded | plan only (`review/phase_0.diff`) |
| 1, timers | ten new timing lines in the assembly record, two phases widened, all under the bench flag | `simple_rec3D_exec.f90` and the plan (`review/phase_1.diff`) |
| 2, the resident chain | `rec_trail_store` and its tester (new); the master blends from and into it; the refine3D strategies own it and write it at the run's end; the provenance stamp; decision 2's re-seed after a crash | 11, 2 of them new (`review/phase_2.diff`) |
| 3, redone under R10 | the reference set's digests (`simple_file_digest.f90`, `simple_refine3D_provenance.f90`) and the conical FSC (`simple_image_freq_anal.f90`), with their testers; a third change removed | 6 with the plan (`review/phase_3.diff`) |
| 4, redone under R10 | the NU composition from the kept candidates (`nu_filt/` four files and the tester, `simple_nu_state_filter.f90`) | 7 with the plan (`review/phase_4.diff`) |
| 5, master accumulation | nothing: built, measured, removed (patch `scratch/keep/phase5/master_accumulation.patch`) | plan only (`review/phase_5.diff`) |
| 6, close | policy lines (`reconstruct3D_policy.md`, `importance_sampling_fractional_update_policy.md`), the README row, this report, the plan's status line | 5 (first written before ruling R10 stopped the close, so they are in `review/full_after_4.diff`, and `review/phase_6.diff` holds this session's edits) |

Phase 2 in more detail: `simple_rec_trail_store.f90` keeps each state's chain halves as the records a chain file holds
and blends them with the file path's own arithmetic, so identity holds by construction; `simple_reconstructor.f90`
gains the in-memory pack, add and write of those records; `simple_refine3D_provenance.f90` gains a `provenance_stamp`,
so the chain's record is written at the run's end with the content it had when the pair was last published;
`simple_rec3D_exec.f90` takes the store as an optional argument (without one every line of the file path runs as at
the base); `simple_refine3D_strategy.f90` holds it in both strategies.

## 3. Decisions taken under delegation

Each is recorded in the Progress entry of its phase.

- Phase 0. The numerical libraries (`.deps/`) were copied from the maintainer's checkout. Identity case (a) runs the
  full bgal selection (56 and 58 minutes, under the plan's 5 h). The bgal comparison replaces the project's absolute
  path in provenance records by a token, a declared normalization rather than an exclusion. Identity case (b)'s
  reference is a base run made in place, because its projects store absolute paths. The parts hold the master's
  `qsys_name` but not the queue actually used, so Phase 5 used decision 8's internal key, as ruled.
- Phase 1. "fsc and cfar" also covers the second certification after the NU filter and a stage start-up
  reconstruction's FSC; the record's common section counts the chain check in its "trailing chain" line.
- Phase 2. The chain's provenance record is stamped when the pair is last published and written at the run's end (a
  record digested at the end would differ when the last iteration only carries the chain). Decision 2 also covers a
  continuation in the same directory. The store exists only in runs that trail.
- Phase 3, redone. Three changes to three steps were built together and judged from one set of six runs (R10 allows
  it); the one that failed (threaded zero fills of the operator finalize, 1.9 s a run against a bar of 2.7 s) was
  removed and identity re-run on the rest. Not built: finalizing the two halves concurrently (the code keeps it serial
  on purpose, and one-thread identity cannot exercise it), an operator kept across iterations (needs an owner across
  iterations), threading the `pure` deapodization and support passes (they also run inside the solves' sections).
  After a review's fixes (a file named twice, cones of 90 degrees or more), identity was re-run on the fixed build.
- Phase 4, redone. One change to the NU step, declared before its runs: the kept candidates and two threaded fills;
  it is judged and kept as one (the fills' own sub-timers show no resolvable gain). The `nu_filt3D` command keeps the
  old composition path (outside this phase's files). Not built: the Potts neighbour gather and the level-loop skip
  (at most 1 to 2 s, data-dependent), state kept across calls, image-core threading.
- Phase 5. The route excluded a state weight set (`m_estimator=flex`); the master's accumulators were made per
  iteration. Not kept: no measurable gain, and the resolution clause as then frozen.
- Phase 6. The layering policy is unchanged (its row is "the hand-off, if needed", and the hand-off is the base's).
  The continue check ran from one of this phase's finished bgal runs, so no kept reference is touched. The README's
  dated plan count (2026-11-17) was stale before the run and is left as it is.

## 4. Deviations from the plan

- Phase 0 stopped once (bgal without `nsample` never trails); ruling R9 fixed the line.
- The maintainer stopped the first close (ruling R10): decision 3's bar and the resolution range were set wrong. The
  first Phase 3 and 4 had built nothing (every candidate below the bar in whole); both were redone under R10, Phase 5
  was skipped, and the close ran again. The first entries stay in Progress, marked superseded.
- Phase 5 did not keep the master's accumulators allocated for the run, and narrowed decision 8's route.
- Expected effects that did not occur: the master accumulation removed the parts' set-up and raw I/O but moved the
  accumulation itself to the master at no gain; threading the operator finalize's zero fills saved too little to keep.
- Not every first attempt held. Phase 1's first frozen install left the stage start-up FSC untimed (fixed before any
  judged run). Phase 2's, Phase 3's and Phase 4's first judged installs were replaced after reviews; identity runs on
  them were stopped (by PID) and redone on the fixed builds. One change was restored in Phase 3 (D) and Phase 5's code
  was removed; both patches are in `scratch/keep/phase3r/D/` and `scratch/keep/phase5/`.
- Files changed outside the plan's first table: rows were added under rulings R5 and R10 for the testers
  (`simple_rec_trail_store_tester.f90`, `simple_refine3D_provenance_tester.f90`, `simple_fileio_tester.f90`,
  `simple_image_tester.f90`, `simple_reconstructor_tester.f90` (its change removed), `simple_nu_filter_tester.f90`)
  and for `simple_file_digest.f90` and `simple_image_freq_anal.f90` (R10's candidates); Phase 2's two tester rows
  were added only in Phase 5, after the files had been edited.

## 5. Evidence against the baseline

**Gates on the final tree** (frozen install `scratch/keep/frozen/p6r_final`, the same binary as Phase 4's judged
install): fast gate 15 of 15 on Release (`scratch/logs/p6r_gate_release.log`) and on the Debug build
`scratch/keep/build_debug_3r` (`scratch/keep/build_debug_3r.gate6.log`); `unit_reconstruction` 28 of 28 sub-suites,
3445 checks, `unit_image suite=image` 393, `unit_core suite=fileio` 133 (`scratch/p6r_unit`). At the base both builds
passed 15 of 15 too (Phase 0).

**Identity against the base** (Phase 0's references, at one thread; no exclusion was declared or added). Case (a),
bgal `solve3D` (`nsample=1500 nthr=1 nparts=2`, 43 trailing assemblies): every map, half map and stage display the
run leaves, the FSC files, the chain files with their manifest and provenance record, and the project's particle
field, 35 files, identical after Phase 1, Phase 2, each redone Phase 3 build, Phase 4's final code and Phase 5 with
its route forced off; the reference-set record (the size and digest of every map of the set) identical as well, with
the project's path normalized. Case (b), `test=identity target=simulated_workflow_6vxx`: all 189 declared outputs the
same after each of those phases, and from Phase 3 on its diagnostics text the same in every line that is not a time.
Reports: `scratch/identity/cmp_p*_a/report.txt`, `scratch/identity/cmp_p*_b/`.

**Timing, bgal, base against final** (three runs each at 3 parts of 6 threads, each alone, `uptime` before and after
every run, a logger of the processes that were not the run's own: none, `scratch/logs/foreign_load*.log`):

| | Base | Final |
| --- | --- | --- |
| whole run (s) | 709.5, 749.1, 798.7 | 691.3, 707.5, 694.2 |
| median, spread (s) | 749.1, 89.2 | 694.2, 16.2 |
| assembly summed over the run (s) | 240.08, 246.47, 254.53 | 198.17, 197.13, 196.39 |
| median, spread (s) | 246.47, 14.44 | 197.13, 1.78 |
| assembly records | 111 to 116 | 112 to 113 |
| untimed share of the assembly | 11.2 % | 0.5 % |
| master's peak RSS (GiB) | 4.62 to 4.83 | 4.64 to 4.75 |
| corrected FSC 0.143 (Å) | 3.47, 3.47, 3.51 | 3.44, 3.47, 3.44 |

The final runs' resolutions lie on shells 95, 94 and 95, inside ruling R10's range (shells 93 to 95); the direct
crossing is 3.67 to 3.71 Å in both sets. Each kept change was also judged against the tree before it, interleaved,
by its own step's timer (ruling R10): the reference-set publish (0.1656 to 0.0175 s an assembly record), FSC and cFAR
(0.0889 to 0.0317) and the NU filter (0.1570 to 0.1209), each saving more than twice the larger spread; their tables
are in the plan's Progress (Phases 3 and 4, redone).

**Streptavidin** (reported, not gated; one run each, `nsample=5000`, 3 parts of 6 threads): the whole run 796.4 s at
the base and 736.0 s on the final tree; assembly 54.79 and 42.44 s (89 and 87 records); trailing chain 5.10 and
1.19 s; NU filter 4.74 and 2.89 s; FSC and cFAR 2.70 and 1.08 s; untimed 7.75 and 0.18 s; final FSC 0.143 3.12 Å,
corrected 2.74 Å, in both (`scratch/strept/p0_base.table.txt`, `scratch/strept/p6r_final.table.txt`).

**Continue, add-on and multi-state checks on the final tree.** A `refine3D continue=yes` from a finished trailing run
carries the chain, blends it at its first assembly (`PCG TRAIL BLEND`, chain mass 5061) and writes it at its end; a run
killed in its second iteration leaves no manifest; continuing from it logs "no complete trailing chain to continue
from; it is re-seeded", seeds, blends and writes a new pair (`scratch/p6r_cont/report.txt`). `test=solve3D_addon`
passes (31 trailing blends, 5 run-end chain writes), its metrics identical to the base's second run and to Phase 2's
(the base's two runs differ from each other in the 7th digit of one correlation at 8 threads; `scratch/addon/`).
`test=multistate_workflows suite=states` passes every floor (adjusted Rand index 1.000, accuracy 1.000, discrimination
margin 0.451 against 0.40, median rotation error 1.28 degrees; `scratch/multistate/p6r.log`).

## 6. Left open for the maintainer

Reported, not gated:
- Streptavidin's seconds (section 5) and the maps for your eye: the base's final maps of bgal and streptavidin in
  `scratch/keep/maps/p0_base_t1` and `scratch/keep/maps/strept_p0_base`, the final tree's in
  `scratch/keep/maps/p6r_t1` and `scratch/keep/maps/strept_p6r_final`.
- The resident chain's memory: about 222 MB a state at bgal's stage 8 crop, held for the run; it grows with the states
  and the crop. The NU filter's kept candidates add about 130 MB while the filter runs (`box_crop` 162).
- `multistate_workflows suite=states` is a manual robustness program, not a gate; its run is in section 5.

Decisions for you:
- Identical gains left: finalizing the two halves' operators concurrently (at most about 19 s a run; the code keeps
  them serial on purpose, and no one-thread identity run can show the concurrent path identical), and keeping the
  operator, its work image and its accumulators across iterations at an unchanged crop (the set-up is 5.9 s a run).
- Phase 5's patch (`scratch/keep/phase5/master_accumulation.patch`) stays out of the tree. For a GPU reconstruction
  that needs one owner of the accumulators: on bgal's late stages the master accumulates an iteration's 1518 planes
  in about 1.0 s at 18 CPU threads; the hand-off costs about 0.10 s an iteration and 241 to 323 MB at `box_crop` 140
  to 162, against about 0.55 GB of raw files from three parts. The planes outweigh the raw files once the sample is
  about twice bgal's 1500.
- Result-changing ideas counted under decision 4, none built, with what each would save at most on bgal:
  warm-starting the base solve and fewer solve iterations (within the base solve, about 79 s a run), a coarser NU
  candidate bank (about 4 s), single precision in the NU objective (about 1.5 s), skipping the spherical replay
  (nothing on bgal).

Skill lines proposed (not applied; skills are edited only with your approval):
- `simple-frac-update-trailing`: "Within a `refine3D` run the chain lives in the master's `rec_trail_store`; the
  files are written at `finalize_run`. A run that dies leaves the halves without a manifest, and its continuation
  re-seeds."
- `simple-main-volume`, Rules: "A chain held in memory (`rec_trail_store`) is the records of its file
  (`pack_raw_records`), blended with the file path's arithmetic (`add_raw_records`): a change to the raw format or the
  blend changes both."
- `simple-main-strategies-parallelization`, the refine3D master's order: "`finalize_run` writes the trailing chain
  store first, before anything rewrites the particle field."
- `simple-main-nu-filt`: its line that the source pair "is filtered again per label" in the composition now holds only
  for `nu_filt3D`; `nonuniform_filter_state` composes from the candidates `setup_nu_dmats` kept
  (`nu_filtered_halves`).

Housekeeping: the plan count in `AI_notes/notes/README.md` ("Eight Markdown plans", reviewed 2026-11-17)
was stale before this run (`planned/nice_test_suite_repair.md` is not indexed); this run only added its row.

## 7. Commit message

```
Volume assembly: the refine3D master keeps the trailing chain in memory;
cheaper reference-set digests, cFAR and NU composition

The PCG master of refine3D read the trailing chain pair from disk, blended it
and wrote it back every trailing iteration. Both refine3D strategies now own a
rec_trail_store (simple_rec_trail_store.f90, new, with its tester) for a
trailing run: it holds each state's chain halves as the records of the chain
files, the master blends from and into it with the file path's arithmetic, and
finalize_run writes each pair, its manifest and its provenance record with the
bytes the last trailing iteration would have written. A run that dies before
its end leaves no manifest, and its continuation re-seeds instead of stopping.

Three steps of the assembly do the same work for less: the file digest folds
the zero bytes of each hashed field into one multiply by a power of the FNV
prime and digests a record's files concurrently (same digests); the conical FSC
of the cFAR tests only the l each row's cone can reach (same voxels, same
order); the NU filter composes from the candidates its bank already filtered.
The assembly bench record now times what was untimed.

Every output is the base's byte for byte at one thread (bgal identity case,
35 files; simulated_workflow_6vxx, 189 outputs). On bgal at 3 parts of 6
threads the summed assembly falls from 246.5 s to 197.1 s a run (medians of
three; 2.18 to 1.76 s an assembly) and the whole run from 749.1 s to 694.2 s;
the trailing chain from 26.2 s to 4.6 s, the reference-set publish from about
17.9 s to 2.0 s, FSC and cFAR from about 9.9 s to 3.5 s, the NU filter from
18.4 s to 13.6 s.

Policies: reconstruct3D (the resident chain), importance sampling and fractional
update (section 7). Plan, Progress and report:
doc/refactoring_notes/planned/resident_volume_assembly{,_report}.md.
```

## 8. The working tree at the close

`git status --porcelain` (the report itself is the untracked `resident_volume_assembly_report.md`):

```
 M AI_notes/policies/3D/reconstruct3D_policy.md
 M AI_notes/policies/importance_sampling_fractional_update_policy.md
 M AI_notes/policies/test_environment_policy.md
 M AI_notes/notes/README.md
 M doc/refactoring_notes/planned/resident_volume_assembly.md
 M src/fileio/simple_file_digest.f90
 M src/fileio/simple_fileio_tester.f90
 M src/main/commanders/test/simple_commanders_test_class.f90
 M src/main/image/simple_image_freq_anal.f90
 M src/main/image/simple_image_tester.f90
 M src/main/nu_filt/simple_nu_filter.f90
 M src/main/nu_filt/simple_nu_filter_apply.f90
 M src/main/nu_filt/simple_nu_filter_bank.f90
 M src/main/nu_filt/simple_nu_filter_state.f90
 M src/main/nu_filt/simple_nu_filter_tester.f90
 M src/main/strategies/parallelization/simple_rec3D_exec.f90
 M src/main/strategies/parallelization/simple_refine3D_strategy.f90
 M src/main/ui/simple_test/simple_test_ui_class.f90
 M src/main/volume/simple_nu_state_filter.f90
 M src/main/volume/simple_reconstructor.f90
 M src/main/volume/simple_refine3D_provenance.f90
 M src/main/volume/simple_refine3D_provenance_tester.f90
?? doc/refactoring_notes/planned/resident_volume_assembly_report.md
?? src/main/volume/simple_rec_trail_store.f90
?? src/main/volume/simple_rec_trail_store_tester.f90
```

`git diff --stat` (tracked files; the new files above are not counted; no file mode changed):

```
 AI_notes/policies/3D/reconstruct3D_policy.md            |  23 +
 ...importance_sampling_fractional_update_policy.md |  18 +-
 AI_notes/policies/test_environment_policy.md            |   2 +-
 AI_notes/notes/README.md                    |   1 +
 .../planned/resident_volume_assembly.md            | 678 ++++++++++++++++++++-
 src/fileio/simple_file_digest.f90                  | 105 +++-
 src/fileio/simple_fileio_tester.f90                |  94 +++
 .../test/simple_commanders_test_class.f90          |   2 +
 src/main/image/simple_image_freq_anal.f90          |  98 ++-
 src/main/image/simple_image_tester.f90             | 123 ++++
 src/main/nu_filt/simple_nu_filter.f90              |  43 +-
 src/main/nu_filt/simple_nu_filter_apply.f90        |  70 ++-
 src/main/nu_filt/simple_nu_filter_bank.f90         |  67 +-
 src/main/nu_filt/simple_nu_filter_state.f90        |   6 +-
 src/main/nu_filt/simple_nu_filter_tester.f90       |  72 +++
 .../parallelization/simple_rec3D_exec.f90          | 191 +++++-
 .../parallelization/simple_refine3D_strategy.f90   |  70 ++-
 src/main/ui/simple_test/simple_test_ui_class.f90   |   2 +-
 src/main/volume/simple_nu_state_filter.f90         |  18 +-
 src/main/volume/simple_reconstructor.f90           | 177 +++++-
 src/main/volume/simple_refine3D_provenance.f90     | 125 +++-
 .../volume/simple_refine3D_provenance_tester.f90   |  35 ++
 22 files changed, 1850 insertions(+), 170 deletions(-)
```
