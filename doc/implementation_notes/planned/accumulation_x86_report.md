# The accumulation on x86: report

Plan: [accumulation_x86.md](accumulation_x86.md); its Progress holds the per-phase detail and the evidence paths.
Run `acc_x86`, unattended, on the maintainer's x86 node `fwl-c142985` (two Xeon Platinum 8268, gfortran 15.2.1),
2026-12-03, base `bf3de7ae8`, rulings R1 to R3 (decisions 1 to 13 as recommended). The per-phase diffs are
`~/agent_runs/acc_x86/review/phase_N.diff`; evidence is under `~/agent_runs/acc_x86/scratch/keep/` and the
journals `~/agent_runs/acc_x86/state/journal_phase_N.md`.

Terms: the *walk* (`walk_range`) adds each sample of a batch's planes through a 3 x 3 x 3 window to the
right-hand side `B` and the density `D`, one thread per range of lattice layers. *NEW* is the base, *PRE*
`f2d47c6ac`, *GRID* `2256adc8a` (the last tree with gridding). Times are `rec3D_accum_bench` medians per 500
planes on the reduced table (`suite=uniform`, boxes 240 and 256, c1 and d2), pinned to node 0's cores with node 0's
memory; *team 8* is the production team.

## 1. What was learned

1. **The location's call was the walk's one cheap win on x86.** Evaluating `plane_loc`'s expression inside the walk
   (inlined, no call) makes the walk 0.932 of NEW's time at team 8 and 0.946 at team 16, bytes identical. The
   dropped half left unlocated gave 0.7 % on top of it; huge pages, the interleaved accumulator, inline rounding
   and zeroing by range gave nothing even on the base.
2. **Byte identity of a rewritten expression depends on the build.** The written-out location
   `padf * (h*r1 + k*r2)` changes bytes in Release (the sum fuses into the other multiply-add); the form Phase 2
   kept, the row term hoisted, matched `plane_loc` in Release and not in Debug, where `plane_loc`'s `matmul` is a
   libgfortran call (2.46 M of 4.94 M samples differed). Only the identical expression is identical in every build.
   In the same way an interleaved accumulator of three reals changed `B`: NEW rounds `w * bval` as a complex product
   and then adds; written per component, gcc fuses the add.
3. **Huge pages are already in use.** Under THP `always` the accumulators were 99.5 % on huge pages without advice;
   `MADV_HUGEPAGE` added nothing, `MADV_NOHUGEPAGE` cost 4.8 %.
4. **Placement matters more than any code candidate.** The walk's memory on the other socket costs 25 to 28 %;
   sixteen threads split eight and eight over the sockets 6 to 11 % against sixteen on one. Zeroing the
   accumulators by the walk's own ranges did not recover it (-0.9 % at team 8, +0.9 % split).
5. **The dropped half is cheap once the location is.** Half of the located samples are dropped below the fold
   (team 1: 12.70 M of 25.72 M at box 256 c1). Not locating them gave 5.4 % on NEW and 0.7 % on top of the inline
   location: the saved cost was mostly `plane_loc`'s call. `lroundf` inline: no gain (-0.7 %).
6. **GRID is still about twice as fast.** GRID's batch insertion took 0.45 to 0.52 of NEW's walk time on the same
   fixtures (reported, not gated); the deposit itself, not its bookkeeping, holds the rest of the gap.
7. **FLEX's accumulations scale.** On a box-64 harness the two M-step accumulations are 34.9 % of an M-step at
   eight threads but already 5.32 times faster than at one (decision 10 needed under 4): not threaded by range.

## 2. What changed, phase by phase

| Phase | Diff | Result | Files |
| --- | --- | --- | --- |
| 0 | `review/phase_0.diff` | measurement: bounds frozen, facts re-checked, H1-H7 measured on scratch trees | plan only |
| 1 | `review/phase_1.diff` | skipped (H1, H6 under 3 %) | plan only |
| 2 | `review/phase_2.diff` | item 1 kept (the location, row term hoisted), item 2 (H3) restored, H4 not built | 2 code + plan |
| 3 | `review/phase_3.diff` | skipped (H2 under 10 %) | plan only |
| 4 | `review/phase_4.diff` | skipped (FLEX 5.32x at 8) | plan only |
| 5 | `review/phase_5.diff` | the kept change fixed to `plane_loc`'s expression (Debug); documents; this report | 2 code + 6 docs |

Code in the end (2 files): `simple_reconstructor.f90`: `walk_range` takes each sample's location from the private
`row_sample_loc` (`padf * matmul([h, k, 0], rot)`, `plane_loc`'s flat-section expression), inlined; a private nopass
binding `sample_loc` reaches it through a wrapper for the tester. `simple_reconstructor_tester.f90`:
`test_row_sample_loc` (every sample of a box-256 disk under 96 rotations (the d2 copies of 20 random ones and 16 rounding-critical ones) equals `plane_loc`; control: the rotation's
first row one spacing off differs). Documents: `reconstruct3D_policy.md` (the location, present tense),
`pcg_backend_overview.md` (the cost paragraph), `pcg_decision_log.md` (dated entry with the losers), the
implementation-notes `README.md` row, the plan (status, rulings, Progress, file table).

## 3. Decisions taken under delegation

- Builds from `git archive` copies (NEW, PRE, GRID) and from synced copies of the working tree, never inside the
  repository: a build there writes CMake's caches into `repo/.deps` (Phase 2; removed). Journal 0, 2.
- The load "not of the run's own" is the busy CPUs of `/proc/stat` less the bench's own user and system time,
  before and during each cell; `/proc/loadavg` counts the run's own threads. No row needed a retake. Progress 0.
- H7's harness: the box-64 fixture's operator check never calls the two routines, so one M-step composed as
  `flex_pca_mstep`'s ran on 400 records of the gather fixture's construction; decision 10 judged at ncomp 1. Progress 0.
- H5 was tried as written (bytes differ) and as H5b (identical); H2 as three reals (differ) and as `{b, d}`
  (identical). Progress 0.
- `rec3D_frac_update`'s files are compared with `SIMPLE_PATH` a fixed real directory (the project file holds the cwd
  and the fixture cache's resolved path). Progress 2.
- The tester reaches the inlined private function through a wrapper binding (a private function inlined everywhere
  leaves no symbol; a bound one is not inlined under `-fPIC`). Progress 2.
- Phase 5: the Debug failure was fixed, not reverted, by taking `plane_loc`'s own expression, recorded in Progress
  and the file table before the edit, then re-judged in full by decision 3. Progress 5.

## 4. Deviations from the plan

- Phase 5 edited `simple_reconstructor.f90` and its tester (table rows extended to Phase 5 "a fix", Progress line
  first): the change Phase 2 kept was identical in Release only.
- The kept location is not "written out" (Phase 2's text): the identity in every build requires `plane_loc`'s own
  expression, so the hoisted row term is gone; the gain comes from the inlined call.
- Phase 2's H3 was built and restored (decision 3 on top of item 1), not left unbuilt.
- `simple_rec_lattice.f90` and its tester were edited in Phase 2 and restored to the base; no net change.
- NEW's 240/d2/8 cell came out 7 % slow in one Phase 0 run, above its own frozen bound, with its rounds tight: the
  node has such states. The bounds stayed frozen; no kept cell exceeded its bound.
- Expected effects that did not occur: huge pages (H1), the interleaved accumulator (H2), inline rounding (H4) and
  NUMA-aware zeroing (H6) gave nothing at the production team.

## 5. Evidence against the baseline

- Bytes (final tree): the bench's differing words 0 in every row; dumps of `B`, `D` at boxes 96 and 160, five
  fixtures, c1/c4/d2, teams 1 and 8 (120 hashes) identical to NEW's (`keep/phase0/H0.sha256`); the tester's walk
  cases word for word at teams 1 to 4 in Release and Debug; `rec3D_frac_update`'s two files `cmp`-identical to NEW's.
- Entries, final tree: fast gate 15/15 in Release and Debug; `unit_reconstruction` (`batch accumulation` 1213
  checks, NEW 1211), `unit_heterogeneity`, `rec3D_solve` 65 checks in Release; in Debug `rec3D_solve` fails NEW
  Debug's own floor with identical metrics (`dot_line_partial_rel_err` 3.615e-9 against 2.2e-9; recorded in Phase 0,
  left).
- Time, final against NEW (three interleaved passes, `keep/phase5/p5_final.judge.txt`; frozen bounds
  `keep/phase0_bounds.tsv`, sha256 `56be46b7...`):

| box | pgrp | team | NEW s | final s | ratio | frozen bound s |
| --- | --- | --- | --- | --- | --- | --- |
| 240 | c1 | 8 | 0.91522 | 0.86488 | 0.9450 | 0.93875 |
| 240 | c1 | 16 | 0.50903 | 0.47867 | 0.9404 | 0.53046 |
| 240 | d2 | 8 | 3.04315 | 2.83420 | 0.9313 | 3.13683 |
| 240 | d2 | 16 | 1.68782 | 1.54565 | 0.9158 | 1.72584 |
| 256 | c1 | 8 | 1.03705 | 0.96091 | 0.9266 | 1.06808 |
| 256 | c1 | 16 | 0.56471 | 0.52618 | 0.9318 | 0.58600 |
| 256 | d2 | 8 | 3.40585 | 3.15077 | 0.9251 | 3.55530 |
| 256 | d2 | 16 | 1.89079 | 1.89041 | 0.9998 | 1.96786 |

  Geometric means: team 8 0.9320 (6.80 % faster), team 16 0.9464 (5.36 %); every cell inside its bound; no
  retake (foreign load under 2 in every row). The 256/d2/16 cell's passes were 1.895, 1.890 and 1.755 s against NEW's
  1.886, 1.919 and 1.891 s. Phase 2's hoisted form (identical in Release only) had given 0.9242 and 0.9163.

- Memory: the bench's peak resident size at box 256 4373416 kB against NEW's frozen bound 4460366 kB.
- Reported, not gated (Phase 0, team 8, seconds): NEW / PRE batch / GRID batch at 256 c1 1.041 / 1.197 / 0.498, at
  256 d2 3.465 / 3.922 / 1.786 (`keep/phase0/trees_once.summary.txt`).

## 6. Left open for the maintainer

Reported, not gated: the layout pass (`range_layout`) locates about a fifth as many samples as the walk; leaving
its dropped half unlocated needs a ruling (Progress 0). Whether to advise huge pages anyway where THP is `madvise`
or fragmented (the walk is 4.8 % slower without them). The FLEX guide's line, proposed and not applied:
"`accumulate` and `accumulate_rhs` thread by row colours and scale 5.3 times from one to eight threads on the box-64
harness (2026-12-03, `acc_x86`); threading them by range is not worth it at the production team." A proposed line
for `simple-main-volume`: "A sample's location in the walk is `plane_loc`'s own expression (`row_sample_loc`): a
form written out differently changes bytes in some build."

Data-dependent reads (decision 7), on the trees left built here, `~/agent_runs/acc_x86/scratch/keep/`:
`build_new` (NEW), `build_pre` (PRE), `build_grid` (GRID), `build_final` (the result; source `src_final`). On the
Dell node each tree is built from its commit (the result is `bf3de7ae8` plus this run's diff) with the same recipe.

```sh
# The Dell read (PorF, ten parts of eight threads, bench on). T is one tree's build directory; run each tree twice,
# alternating NEW, PRE, FINAL, GRID(pcg), GRID(gridding), each in a fresh copy of the PorF project directory.
export SIMPLE_PATH=$T PATH=$T/bin:$PATH SIMPLE_SEED=1
simple_exec prg=reconstruct3D projfile=<PorF>.simple nparts=10 nthr=8 <the other keys of the 2026-12-01 run>
#   GRID only: add rec_backend=pcg, then rec_backend=gridding
# per part: the four bench lines and the peak resident size; per run: the assembly record and the resolutions
grep -h "rec3D particle preparation\|rec3D accumulator set-up\|rec3D accumulation\|rec3D partial write" BENCH/*REC3D*
cat BENCH/REC_ASSEMBLE_BENCH.txt
# H6 on the node: the same FINAL run with five parts bound to each socket
#   (numactl --cpunodebind=0 --membind=0 for parts 1-5, node 1 for parts 6-10) against the ten parts unbound
```

Quality rule (decision 7): NEW and FINAL against PRE, the resolutions equal to the printed digits and the FSC between
the merged maps at least 0.9999 in every shell up to PRE's FSC 0.143 shell; FINAL against NEW should be identical
maps (identical bytes of the raw accumulators).

```sh
# flex_pca_blobs with H7's timers: apply keep/phase0/patches/H7.patch to a copy of the final source, build, then
export ACCX86_H7=1   # the harness prints one M-step's split at teams 1, 8, 16 on the box-64 fixture
simple_test_exec test=flex_pca_blobs           # and read FLEX's share of a probe-EM iteration from its log
# the nightly entries the run left out
simple_test_exec test=lib_reconstruction
simple_test_exec test=lib_heterogeneity
```

The Mac read (decision 13), on the M5 Ultra, base `bf3de7ae8` against the result, ten threads:

```sh
simple_test_exec test=unit_reconstruction ; simple_test_exec test=unit_heterogeneity
for box in 240 256; do for pg in c1 d2; do
  simple_test_exec test=rec3D_accum_bench suite=uniform box=$box pgrp=$pg nptcls=500 nthr=10
done; done
# keep if every row shows 0 differing words, the result's time is at most 1.05 x the base's as a geometric mean,
# and (with keep/phase0/patches/H0_dump.patch applied to both, RECBENCH_DUMP=<dir>) the dumps hash the same
```

## 7. Commit message

```
PCG walk: a sample's location inline, plane_loc's own expression

walk_range took each sample's location from plane_loc, a call into rec_lattice per sample. It now evaluates
plane_loc's flat-section expression, padf * matmul([h, k, 0], rot), in the private row_sample_loc, which the walk
inlines; a private binding lets the tester hold it to plane_loc word for word. Bytes of B and D are identical in
Release and Debug; rec3D_accum_bench on the x86 node takes 0.932 of the time at eight threads, 0.946 at sixteen.

Measured and not adopted (run acc_x86, report beside the plan): huge pages, an interleaved accumulator, inline
rounding, the dropped half left unlocated, zeroing by the walk's ranges, FLEX's accumulations by range.
```

`git status --porcelain` at the end of the run:

```
 M doc/implementation_notes/README.md
 M doc/implementation_notes/completed/pcg_backend_overview.md
 M doc/implementation_notes/completed/pcg_decision_log.md
 M doc/implementation_notes/planned/accumulation_x86.md
 M doc/policies/3D/reconstruct3D_policy.md
 M src/main/volume/simple_reconstructor.f90
 M src/main/volume/simple_reconstructor_tester.f90
?? doc/implementation_notes/planned/accumulation_x86_report.md
```
