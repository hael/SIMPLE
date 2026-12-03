# The PCG worker's accumulation: report

Plan: [pcg_worker_accumulation.md](pcg_worker_accumulation.md) (its Progress entries hold the per-phase detail and
the paths of the evidence). Run: `acc_walk` on dell2 (Intel Core Ultra 7 366H, sixteen cores of three kinds,
gfortran 15.2), 2026-12-02 to 2026-12-03, base `39369941b`. The run was stopped in Phase 4 on the maintainer's
request because master had moved to PCG-only reconstruction; it wrote no report. This one was written on 2026-12-03
by the session that prepared the run, from the plan's Progress and from the port of the code onto `f2d47c6ac`.

Terms: an *accumulation* adds each sample of a particle's Fourier plane to the reconstruction lattice through a
window of 3 x 3 x 3 points; the reconstructor accumulates a complex lattice `B` and a real lattice `D`. The *walk*
is the routine that does this for a batch of particles with one thread per range of lattice layers. A *worker* is
the process that accumulates one part of the particles; the *master* adds the workers' results and solves.

## 1. What was learned

1. **On x86 the walk itself is slow, not its bookkeeping.** Alone on four efficiency cores of dell2 at box 256 the
   PCG walk took 1.63 s (c1) and 5.75 s (d2) per 500 planes where the gridding backend's batch insertion took
   0.62 s and 2.28 s on the same orientation fixtures; 2.1 to 2.6 times over the teams. On the M5 Ultra the two
   had been level. The fixtures are not identical work, so this is a lead; but it is large, and it means the
   maintainer's Dell figure (16.3 s per part against gridding's 6.0 s) is mostly the deposit.
2. **Where the worker's time goes** (sampled profile, beta-galactosidase, sixteen threads / one thread): the
   deposit 50 % / 60 %, the window's factors 16 % / 16 %, the sweep 10 % / 7 %, the location of a sample 8 % /
   1.5 %, libm's `lroundf` 4 % / 4.5 % (every `nint` of a location is a library call), the plane-value step under
   2 %, its transcendental calls 1.6 %.
3. **The two hypotheses the plan was written on were wrong.** The plane-value step is 4 to 7 % of the worker's
   accumulation line, not a large share; and workers beside workers slow the walk by 1.03 to 1.28, less than
   they slowed the gridding insertion (1.10 to 1.71). The second is a lead only: dell2 is not the cluster node.
4. **One order for the walk costs nothing in rounding and is faster.** With the per-particle loop's order no
   longer replayed, the walk took 0.79 to 0.84 of the base's time at box 256 (teams of eight and sixteen). Against
   a double-precision oracle the new order's error is at most 1.04 times the old order's for `B` and 1.03 times
   for `D` over 30 cells (the bound was 2); a planted control (one window in ten thousand dropped) fails every
   cell. On three data sets the resolutions at FSC 0.5 and 0.143 are unchanged and the FSC between the old and the
   new merged map is at least 0.999998 in every shell.
5. **More ranges per thread do not help.** Two, four and eight ranges per thread took 1.05, 1.17 and 1.43 times
   one range per thread (two passes, by ruling R10). One range per thread, of equal work, stays; the range count
   is not a parameter.
6. **Half accumulators halve the memory and gain a little time.** With the accumulators over h >= 0 only, the
   worker's peak resident size at box 256 fell from 2.76 to 1.98 GB and the walk took 0.93 to 0.95 of its time,
   with every byte unchanged.
7. **The team never changed a single-precision statistic.** On sixteen fixtures the data scale, the prior and the
   preconditioner were the same words at six team sizes already on the base; only the double-precision shell sums
   behind them differed in their last digits. They are now summed in one order, so that holds by construction.
8. **The deposit's form, read from the object code** (`-O3 -march=native`): the weight is `wx * (wy * wz)`, the
   density is updated by one fused multiply-add, the right-hand side by a rounded product and an add. With the
   walk's order this is what a device has to reproduce; the policy states it.
9. **`flex_pca_blobs` does not reproduce itself on the base** in two of its files (the embedding and a probe's
   text); its 586 maps agree. Found by running the base twice, as Phase 0 requires.
10. **On the M5 Ultra** the ported walk takes 0.92 of the old walk's time at ten threads (uniform fixture, boxes
    160 and 256, c1 and d2: 0.86, 0.92, 0.89, 1.02; a loaded machine).

## 2. What changed, phase by phase

- Phase 0, the base (no edit): builds, entries, identity cases twice, the benchmark table with 270 frozen bounds,
  the oracle errors and the team differences frozen, the hypotheses measured.
- Phase 1, the chunk in reading order: the plane values of a chunk are computed in a step of their own
  (`prepare_chunk`, one plane whole to one thread) and their seconds are booked as particle preparation in the
  bench record. Bytes identical; no speed change.
- Phase 2, accumulators over h >= 0: `hlims`, `hrow`, `fold_half_accum`; the raw artifact's format unchanged; a
  base artifact adds into the new build. Bytes identical.
- Phase 3, one order for the walk: `accumulate_walk`, `range_layout`, `walk_range`; the per-particle loop
  (`accumulate_rhs_density`), `nranges=0` and the lattice's slab helpers deleted after the compiler probe; the
  tester's `accumulate_fullrow` is the reference. The only phase that changed a byte of `B` and `D`.
- Phase 4, the shell statistics in one order: `density_shell_sums`, `layer_shell_sums`. No output byte changed
  against Phase 3.
- The port (2026-12-03, onto `f2d47c6ac`): four files under `src/main/volume`, nine lines in
  `simple_rec3D_exec.f90`, the benchmark and its UI entry; seven documents. 14 files, +2335/-630 before the close.

## 3. Rulings during the run

- R8, "Trim the timing": the time rule judged on a reduced table (box 256, c1 and d2, the uniform fixture, teams
  of eight and sixteen) in Phases 1 to 3, the full table once after Phase 4.
- R9, "Report, don't stop": a cell of the full table that misses its bound is retaken once and then reported.
- R10, "Yes, cut it": the range-count protocol ends after its second pass unless a candidate meets the rule.

No decision was taken under delegation beyond the plan's defaults.

## 4. Deviations from the plan

- The run was stopped in Phase 4, after its code and its byte and precision rules. Phase 5 was not run by it: the
  documents were written at the port and at the close, and this report by the preparing session.
- The full timing table was taken once (270 cells, 0 differing words; new over base per team 0.88, 0.91, 0.88,
  0.86, 0.88 and 0.85 as geometric means for 1, 2, 4, 8, 12 and 16 threads). Nine cells at boxes 96 and 160 and
  teams of 2, 4 and 12 were above their bound on that one invocation and were not retaken: rule 8 (a) is not
  judged on the full table.
- R8 reached the run during Phase 0 but was not applied at the start of Phase 1: the preparing session had written
  it in a form the run's sessions did not search for. The run measured the full table once more than ruled and
  changed the old loop for the benchmark's sake; after a stop and a resume it applied R8 and reverted that change.
- The plan's decision 13 (the maintainer's PorF run on the Dell node closes the plan) is not met. The read is
  Phase 0 of `planned/accumulation_x86.md`, which writes its numbers into this plan's Progress.
- The Mac read of decision 12 was taken on the ported code at one team (ten threads) and without the simulated
  set's reconstruction; the identity cases on real data were not repeated on the Mac.
- Files changed outside the file table, all at the port: `simple_rec3D_exec.f90` and `simple_rec_lattice.f90`
  and their testers stand for the table's `simple_rec3D_pcg_strategy.f90` and `simple_pcg_lattice.f90` under
  master's new names; the status line of `doc/refactoring_notes/completed/pcg_only_reconstruction.md`.
- dell2 lost power for two minutes during Phase 1; the run was resumed after its tree, its frozen bounds and its
  executables were verified from outside.

## 5. Evidence against the baseline

| Rule | Result |
| --- | --- |
| Bytes, Phases 1 and 2 | 0 differing words in every benchmark row and tester case; raw artifacts and outputs of the identity cases identical to the base's |
| Memory, Phase 2 | accumulators within the derived bound; worker peak 2.76 to 1.98 GB at box 256 |
| Bytes, Phase 3 | `B` and `D` identical at teams 1, 2, 4, 8, 12 and 16 in 45 cells, at every range count and chunk |
| Rounding, Phase 3 | 30 of 30 cells within twice the base's oracle error (largest 1.04 times) |
| Production, Phases 3 and 4 | `pcg_recon` 15 stages with the base's 65 checks, `pcg_frac_update`; resolutions unchanged on three sets; FSC between maps at least 0.999998 |
| Statistics, Phase 4 | 96 team rows, 0 differ; against the base at one thread 0 units in the last place |
| Time, reduced table | Phase 1 level, Phase 2 0.93 to 0.95, Phase 3 0.79 to 0.84 of the base |
| After the port, M5 Ultra | fast gate 15 of 15; `unit_reconstruction` 3251 assertions and `unit_heterogeneity` 177 pass; `rec3D_frac_update` passes; 63 benchmark rows with 0 differing words; 0.92 of the old walk's time |

Failing after the port and not caused by it: `rec3D_solve`'s `dot_line_partial_rel_err` (3.6e-9 against a floor of
2.2e-9 on the M5 Ultra; the tree before the port fails with the same number there and dell2 passes), and twelve
plot assertions of `lib_reconstruction` on a machine without `gnuplot`.

## 6. Left open for the maintainer

- Follow-up run, written: `planned/accumulation_x86.md` (the Dell read, the walk's remaining gap on x86 from the
  profile above, FLEX's accumulations by range).
- Reported, not gated: the maps of the three sets were compared by FSC only; nobody looked at them.
- The skill `simple-main-volume` described the removed loop; its lines were rewritten on 2026-12-03 on the
  maintainer's word (decision 12 of the follow-up plan).
- mlx-fortran's toy mirrors the old loop and the walk's former order; it takes the new order in its own catch-up
  plan (the plan's decision 15).
- Not in any plan: the floor of `rec3D_solve` on Apple silicon; `simulated_workflow suite=6vxx`, which fails on
  the unmodified base on dell2 (pair pose error about 70 degrees against a floor of 15).
- The run's directory on dell2 (`~/agent_runs/acc_walk`, 31 GB: frozen builds, checksums, scratch trees) is kept
  until the maintainer says it can go.

## 7. Commit message

```
PCG accumulation: half accumulators, one order for the walk

The accumulators of worker and master cover h >= 0 (hlims, hrow,
fold_half_accum); the raw artifact's format is unchanged. The batch
walk has one order of its own (particle, symmetry copy, row, sample)
and its bytes do not depend on the team, the range count or the
chunk; the per-particle loop and nranges=0 are removed, and the
tester's accumulate_fullrow is the reference. Plane values are
computed in prepare_chunk and booked as particle preparation in the
bench record. Shell statistics are summed in one order
(layer_shell_sums). rec3D_accum_bench has one arm.

Documents: the worker's plan and the PCG-only plan closed and moved to
completed/ with their reports; the decision log, the backend overview
and the policies updated; what is left is planned in
doc/implementation_notes/planned/accumulation_x86.md.
```
