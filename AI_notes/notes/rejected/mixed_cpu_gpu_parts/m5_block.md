# M5 Ultra · the mixed CPU/GPU lanes measurement block

The M5 Ultra's share of the measurement block of the [mixed-lanes plan](../mixed_cpu_gpu_parts.md) (its Phases 0, 2
and 5), run unattended as `mixed_m5` from 2026-12-14. A *lane* is a worker process slot of one kind (GPU or CPU)
with its threads; a *part* is a contiguous range of particles one process matches in one iteration; a *dense
iteration* is a `refine3D` iteration of the full probabilistic search (`refine=prob`), the pass whose speed this
block measures.

**Verdict.** On the M5 no mixed layout beats the fastest homogeneous one. That layout is three GPU lanes of 10 threads
(GPU 3 × 10). In three alternating pairs the best mixed layout of each set is slower:

- bgal: 3 GPU + 2 CPU lanes of 6 threads at K = 1 (K: parts per lane), 12 % on the dense-iteration median (1.59–1.63 s
  against 1.40–1.48 s) and 31 % on the dense stages 4 and 5.
- strep: 4 GPU + 2 CPU lanes of 5 at K = 3, 51 % and 38 %.
- bgal × 10 (bgal's particles ten times, 15,000 sampled a dense iteration): 3 GPU + 2 CPU of 6 at K = 3, 46 % and 42 %.

Decision 9's screen (a saving of more than twice the block's 3–4 % spread) fails on every set. The maintainer's expected
optimum, 3 GPU + 3 CPU lanes of 5, is not the fastest layout measured. It is 2–11 % slower than its best neighbour
and 33–46 % slower than GPU 3 × 10 on stages 4 + 5. At equal parts the CPU lanes cost time: the same lanes all on the GPU
(the matched control) are 16–38 % faster than the mix.

GPU saturation: the GPU's rate grows to 30 host threads, mostly with the number of lanes (three lanes of 10 is the best
measured). In the heaviest dense stage each of the first 15 host threads, three GPU lanes of 5, adds 18–31 particles a
second; the next five add 7–9, against 11–12 for a CPU thread. Rates a thread there: 24–31 particles a second feeding a
GPU lane of 5 with the other cores idle and 16–20 in GPU 3 × 10, against 11–12 on the CPU.

Decision 6's rule, read on those rates, gives the GPU lanes 15 threads and the CPU lanes the rest. Run, that layout
loses: with equal parts the GPU lanes, whose table fill runs 1.4–2 times as fast, wait 27–44 % of each round for the
CPU lanes at K = 1. At K = 3 each lane pays three part start-ups. Best K for the mixes is 1 on bgal and 3 on strep and
bgal × 10. The raw reconstruction hand-off takes 0.6–2.4 % of the dense iteration at the best K and does not limit K,
so Phase 4 (planes) is not called for.

Phase 0, on the unpatched base: the GPU route's dense iteration is 34 % (bgal) and 23 % (strep) shorter than the CPU
route's at 3 parts of 10 threads, with a repeat spread of 1.4 % and 0.0 %. The scratch patch is
`~/agent_runs/mixed_m5/scratch/keep/mixed.patch` (section *The scratch patch*).

Which numbers hold whatever the transport (ruled 2026-12-14): Phase 2's rates a thread, the saturation and the first
look, measured at K = 1, where every layout pays one start-up a lane. Which wait for the resident lanes: the best K, the
end-game rule and the mixes at K = 3, whose start-ups those lanes remove.

## The block

| Item | Value |
| --- | --- |
| Machine | Apple M5 Ultra: 30 cores, 10 Super (`hw.perflevel0`) and 20 Performance (`hw.perflevel1`); 96 GiB unified memory (103,079,215,104 B); Metal GPU `applegpu_g17d`, recommended working set 77.8 GiB, largest buffer 58.3 GiB |
| SIMPLE | `130961d73604a3415ad9a850fb485eb78c655e09`, exported with `git archive` to `~/agent_runs/mixed_m5/scratch/keep/src_base` |
| mlx-fortran | `2b19d74a2178140cc4859e71ab7cf7573f8b0703` (GitHub `hael/mlx-fortran` main), see *Deviations* |
| MLX | Homebrew `mlx` 0.32.4, `mlx-c` 0.8.0 |
| Compilers | Homebrew GCC 16.2.0 (`gfortran`, `gcc`), Apple clang 21.0.0 (the busy-time tool), CMake 4.5.1 |
| Base build | `scratch/keep/build_base`: `cmake -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DNICE=OFF -DUSE_ARCHOPT=ON -DFORTLS=OFF -DSIMPLE_MLXF_SOURCE_DIR=<src_mlxf>`, script `scratch/keep/build_base.sh`, log `scratch/keep/logs/build_base.log` |
| Inputs | `~/data2/agent_runs/nightly_triage/scratch/keep/real/inputs/{bgal,strep}/input.simple`, remapped per run with `~/data/mac_project.sh`; bgal `nsample=1500 mskdiam=180`, strep `nsample=5000 mskdiam=85`, both `pgrp=d2 pgrp_start=c1 memreport=yes`, `SIMPLE_SEED=1` |
| Patched build | `scratch/keep/build_mixed`, the same configuration on `scratch/keep/src_mixed` (the base export with `scratch/keep/mixed.patch` applied; sha256 in `mixed.patch.sha256`), built 2026-12-14 20:31; one build for every Phase 2 and 5 run |

All paths below are under `~/agent_runs/mixed_m5/`.

**Deviations.** mlx-fortran: the run's notes take the local checkout's HEAD (`~/src/mlx-fortran`, `f0c2ac2` of
2026-12-11, clean). SIMPLE's base does not compile against it: since `f8ac36221` ("Needs mlx-fortran 4a9bd99 or
later") `simple_gpu_device.f90` imports `mlx_set_kernel_cache_dir` and `mlx_kernel_cache_dir`, which no commit of the
local checkout has (`scratch/keep/logs/build_base_try1_f0c2ac2.log`). The block uses GitHub's main at `2b19d74`
(`4a9bd99`, the kernel disk cache, and the next commit, which makes the two names public in `mlxf`), the source that
SIMPLE's own configure fetches when no source directory is given. Its kernel cache acts on CUDA only; Metal reads as
before.

**Tools** (`scratch/keep/tools/`). `run_real.sh` runs one `solve3D` with the machine's environment fixed
(`SIMPLE_PATH`, `PATH`, `SIMPLE_QSYS=local`, `MLX_ENABLE_TF32` and `MallocNanoZone` unset), records the load at start
and end and `/usr/bin/time -l`. `corebusy.c` (built with `clang -framework IOKit -framework CoreFoundation`) reads
each processor's ticks from `host_processor_info` before and after a run and reports the busy core-seconds per core
kind. It maps processors to kinds through the device tree's `cluster-type` (Super = logical CPUs 10–14 and 25–29,
Performance = 0–9 and 15–24) and checks the counts against `hw.perflevel<i>.logicalcpu`. Checked on a known load
(`check_corebusy.sh`, `scratch/keep/logs/corebusy_check.log`): 10 spinning threads for 60 s gave 600.05 Super
core-seconds; 25 gave 600.3 Super and 911 Performance (15.2 cores); an idle minute 0.03 Super and 0.83 Performance
busy cores (the machine's own background). `block_table.py` makes the table below from the BENCH records
(`--detail` adds routes, `GPU budget` lines and each stage's plane eligibility); `mem_tables.py` (from run
`resources_a`) gives the per-iteration memory peaks.

## Runs

Every run's start had a one-minute load below 4 (`scratch/keep/logs/block_p0.log`). Lanes are written
lanes × threads; K is the parts per lane; the rule is the controller's dispatch (plain: the next part to the next free
slot). Batch is the legacy `50 × nthr` cap; the largest batch a dense part ran is given. Dense median and sum are
the median and sum of the dense iterations' walls (`REFINE3D_STRATEGY_BENCH`); the rate is the sampled particles
matched per second in the dense pass (median over the dense iterations), per host thread over the threads running at
once. Node peak is the master's sampled whole-machine peak, which includes about 21 GB in use by other processes when
each run started. Busy core-seconds are Super / Performance over the whole run. Logs are
`scratch/keep/runs/<run>/solve3D.log`.

| Run | Set | Lanes | K | Rule | Parts | Route requested / observed | Batch cap / largest; tile | Dense median (s) | Dense n, sum (s) | Whole wall (s) | Iterations | Rate (/s), per thread | Node peak (GB) | FSC 0.143 (Å) | Busy core-s S / P |
| --- | --- | --- | ---: | --- | ---: | --- | --- | ---: | --- | ---: | ---: | --- | ---: | ---: | --- |
| `p0_bgal_a1` | bgal | GPU 3 × 10 | 1 | plain | 3 | `mlx=yes` / GPU 108 of 108 | 500 / 497; 1.0 GiB | 1.42 | 36, 78.3 | 196.8 | 100 | 1070, 35.7 | 42.5 | 3.89 | 1202 / 1556 |
| `p0_bgal_a2` | bgal | GPU 3 × 10 | 1 | plain | 3 | `mlx=yes` / GPU 105 of 105 | 500 / 497; 1.0 GiB | 1.40 | 35, 73.7 | 201.4 | 102 | 1085, 36.2 | 43.0 | 3.93 | 1239 / 1634 |
| `p0_bgal_b` | bgal | CPU 3 × 10 | 1 | plain | 3 | `mlx=no` / CPU 102 of 102 | 500 / 497; — | 2.13 | 34, 105.6 | 262.8 | 103 | 713, 23.8 | 30.5 | 3.89 | 1933 / 2601 |
| `p0_bgal_c` | bgal | GPU 1 × 10 | 3 | plain | 3 | `mlx=yes` / GPU 108 of 108 | 500 / 497; 1.0 GiB | 2.84 | 36, 157.2 | 395.0 | 103 | 535, 53.5 | 41.5 | 3.89 | 2167 / 500 |
| `p0_strep_a1` | strep | GPU 3 × 10 | 1 | plain | 3 | `mlx=yes` / GPU 93 of 93 | 500 / 427; 1.0 GiB | 3.05 | 31, 164.9 | 247.5 | 89 | 1641, 54.7 | 41.4 | 3.05 | 1909 / 3022 |
| `p0_strep_a2` | strep | GPU 3 × 10 | 1 | plain | 3 | `mlx=yes` / GPU 93 of 93 | 500 / 427; 1.0 GiB | 3.05 | 31, 165.4 | 249.8 | 90 | 1641, 54.7 | 41.5 | 3.12 | 1932 / 3015 |
| `p0_strep_b` | strep | CPU 3 × 10 | 1 | plain | 3 | `mlx=no` / CPU 132 of 132 | 500 / 427; — | 3.96 | 44, 316.7 | 401.8 | 101 | 1265, 42.2 | 26.1 | 3.12 | 3587 / 5817 |
| `p0_strep_c` | strep | GPU 1 × 10 | 3 | plain | 3 | `mlx=yes` / GPU 93 of 93 | 500 / 427; 1.0 GiB | 6.87 | 31, 377.2 | 545.8 | 87 | 728, 72.8 | 28.7 | 3.05 | 3894 / 571 |
| `p0_strep_d` | strep | GPU 3 × 10 | 2 | plain | 6 | `mlx=yes` / GPU 186 of 186 | 500 / 439; 1.0 GiB | 3.51 | 31, 176.0 | 270.8 | 87 | 1426, 47.5 | 37.3 | 3.05 | 2003 / 3024 |

Every final resolution is inside section 6's bounds (bgal 3.886–5.022 Å, strep 2.984–3.710 Å). No layout came near
the 90 % memory ceiling (92.8 GB).

## Phase 0, the baseline

**Repeat spread** (section 6: `abs(a − b) / mean(a, b)` over (a)'s two dense medians): bgal |1.42 − 1.40| / 1.41 =
**1.4 %**; strep |3.05 − 3.05| / 3.05 = **0.0 %**. The strategy records keep 0.01 s, so strep's spread is below
0.33 %; its two dense sums differ by 0.3 % (164.9 and 165.4 s). Twice the spread, the screen of decision 9, is 2.8 %
on bgal; on strep this block takes 0.66 % (two record steps) rather than zero.

**GPU against CPU route** (3 × 10): the dense median falls 34 % on bgal (2.13 to 1.41 s) and 23 % on strep (3.96 to
3.05 s); the whole run 24 % on bgal (262.8 to 199.1 s) and 38 % on strep (401.8 to 248.7 s, where the CPU route ran
44 dense iterations against 31). Section 1's figures (19 % and 30 %, an earlier build) had the two sets the other way
round.

**One part at a time** ((c), `ncunits=1`, the device to itself). The device calls of one dense iteration, summed
over its three parts (tile and joint-screen submits and collects), take 0.29 s on bgal and 2.26 s on strep. With
three parts at once, (a)'s slowest part spends 0.55 s (bgal) and 2.20 s (strep) on its whole fill. On strep, the
device work alone is as long as the whole fill of three concurrent parts: the GPU is near saturation at 3 × 10, and
more host threads on GPU lanes will add little there. On bgal the device is busy about half of the fill. (c)'s
slowest fill is 0.87 times (a)'s on bgal (0.48 s) and 0.77 times on strep (1.69 s): a part fills 13–23 % faster
with the device to itself. With three parts at once the summed device seconds grow to 0.36 s (bgal) and 3.87 s
(strep), of which 0.21 s and 2.02 s overlap the host's shift searches ("device lane beside searches").

**Over-splitting** ((d), strep, 6 parts on 3 lanes, K = 2) costs 0.46 s a dense iteration (3.51 against 3.05 s,
+15 %) and 22 s of the whole run (270.8 against 248.7 s, +9 %). Split from the dense medians:

| Cost | (a) 3 parts | (d) 6 parts | Extra |
| --- | ---: | ---: | ---: |
| Parts' accumulator set-up and raw write, summed over parts | 0.058 s | 0.095 s | +0.037 s (about 0.012 s a lane) |
| Master's raw read and sum | 0.01 s, 0.11 GB | 0.01 s, 0.22 GB | under 0.01 s |
| Parts' reference preparation, summed | 0.19 s | 0.38 s | +0.19 s |
| Parts' GPU start-up (look, device, references), summed | 0.15 s | 0.29 s | +0.15 s |
| Parts' particle preparation, summed | 0.27 s | 0.33 s | +0.06 s |
| Master's scheduling wall less the slowest part's own time | 0.19 s | 1.79 s | the second part of each lane, its launch and the 0.1 s poll |

The raw hand-off is about a tenth of the extra wall. The rest is the second part's start-up and launch in each lane,
the cost that the resident lanes plan removes.

**Plane eligibility** (decision 12: `topk = 1` or `cont_view`, no insertion extras, no state weight set; read from
the master's `INSERTION CONE` and `POSES INSERTED` lines, which it prints only at `topk > 1` without `cont_view`). On
both sets and in every run, stages 1–5 insert extra poses (`topk 3`) and keep the raw files; stages 6–8
(`prob_neigh`) are eligible. Stages 1–2 and 6–8 run `prob_neigh`, stages 3–5 `prob`, so every dense iteration is in
an ineligible stage.

**GPU budget and tile.** Every GPU part logged `share 21.9 GiB of 77.8 GiB over 3 part(s), tile 1.0 GiB, resident
.0 GiB, cache cap 20.9 GiB`; (d)'s six parts `share 9.0 GiB ... over 6 part(s)` with the same 1.0 GiB tile. The base
divides the working set by the part count less 4 GiB (77.8 / 3 − 4 = 21.9), also in (c), where only one part runs at
a time. Dividing by the processes that run at once (decision 4) is the scratch patch's work. Device allocator peaks
stayed at 0.4–1.5 GB a part, far below every share.

**Memory** (`scratch/keep/logs/mem_p0_<run>.txt`; GB = 10⁹ B). A dense part's lifetime footprint moves within a
stage (decision 13): on the GPU route bgal's `prob` stages range 1.6–3.1, 1.7–2.7 and 4.7–7.3 GB per part (box_crop
108, 120, 130), and strep's 3.3–7.1 GB. On the CPU route a strep dense part peaks at 0.4–1.5 GB. On the unified pool
the GPU route's host footprint includes its MLX buffers. The master peaks at 20.6 GB on bgal (the final full-box
reconstruction) and 3.0 GB on strep. Its device allocator peaks at 0.4–2.6 GB during iterations and at 9.8 GB in bgal's final reconstruction. Node peaks
were 41–43 GB on the GPU layouts and 26–31 GB on the CPU ones, from a 21 GB start.

**Core kinds** (mean busy cores over the run, Super / Performance, background about 0 / 0.8). With one 10-thread GPU
part at a time ((c)), 5.5 / 1.3 (bgal) and 7.1 / 1.0 (strep): macOS runs the lone lane on the Super cores, which
favours a single GPU lane against 30-thread CPU teams, as section 1 suspected. GPU 3 × 10: 6.1 / 7.9 and 7.7 / 12.1.
CPU 3 × 10: 7.4 / 9.9 and 8.9 / 14.5.

**Gates** (base build). Fast gate 15 of 15 passed (`scratch/keep/logs/fast_gate_base.log`); `unit_parallel` 6 suites
and `unit_pftc_align2D3D` 18 suites, no assertion failed (`scratch/keep/logs/unit_*_base.log`);
`simple_exec prg=info_machine` (`scratch/keep/logs/info_machine_base.log`).

## The scratch patch

`~/agent_runs/mixed_m5/scratch/keep/mixed.patch` (595 lines, `diff -ruN` of `src/` against the base export) types the
local controller's slots. It changes no default: without the layout file the patched build runs as the base (the fast
gate, `unit_parallel` and `unit_pftc_align2D3D` pass on it).

- `src/utils/qsys/simple_mixed_lanes.f90` (new). The layout file `mixed_lanes.txt` is read from the process's directory
  or up to three directories above it (the run folder): `gpu_lanes`, `gpu_nthr`, `cpu_lanes`, `cpu_nthr`, `endgame`.
  When its lanes equal the controller's computing units (`ncunits`), the controller starts the next unstarted part
  in the first free lane, GPU lanes first, and rewrites the part's script with the lane's `nthr` and `mlx` (`auto` on a
  GPU lane, `no` on a CPU lane). With `endgame yes` no part starts on a CPU lane while fewer parts are left than
  there are GPU lanes. The part gets a lane record (`MIXED_LANE_PART_<p>.txt`). Each scheduling phase ends in a
  balance line (`>>> LANE BALANCE`, also `LANE_BALANCE.txt`): the phase wall, the parts' walls (least, mean, most),
  and each lane's busy fraction and tail, its idle seconds after its last part. Each part's lane and times go to
  `LANE_ASSIGN.txt`. Every local scheduling phase whose units equal the lanes is typed, including the final
  reconstruction's.
- `simple_qsys_ctrl.f90`: the lane state in the controller, `schedule_jobs` (start, free lanes, balance line) and
  `submit_scripts` (typed submission).
- `simple_matcher_ptcl_batch.f90`: a GPU lane's device share divides the working set by the layout's GPU lanes, not by
  the parts (decision 4): 77.8 / 3 − 4 = 21.9 GiB a lane at three GPU lanes, whatever the part count.
- `simple_strategy3D_matcher.f90`: a GPU lane's batch is 500 sampled particles, subject to the existing memory check,
  not `50 × nthr` (decision 5). The BENCH record gains the lane kind, the lane, the layout's GPU lanes and the part's
  rate (sampled particles per second over the part's wall, in total and per thread). Each part writes the
  particles it matched with their halves (`COVERAGE_ITER<i>_PART<p>.txt`).
- `simple_refine3D_strategy.f90`: with a layout file the master writes the iteration's sample with its halves (part 0).

`scratch/keep/tools/check_coverage.py` checks every iteration of a run, and fails on any of these: a part without
exactly one record and one BENCH record; parts' ranges that leave a gap or overlap; a particle matched outside its
part's range, twice, or not at all; a particle outside the master's sample or in another half than the master's; a
part whose route is not its lane kind's. `doctor_coverage.sh` shows it failing on a dropped particle, on a particle
copied into a second part and on a flipped half, and passing on the untouched records (`scratch/keep/logs/coverage_doctored/`).

**Smoke run** (`p2_smoke_bgal`, untimed: one GPU and one CPU lane of 10 threads, 4 parts). All 110 iterations
pass the coverage check. Every dense part on the GPU lane took the GPU route (80) and every one on the CPU lane the
CPU route (80); passes without a GPU form ran on the CPU on both. In five iterations the CPU lane, freed first, took
part 3 and the GPU lane part 4. Final FSC 3.98 Å.

## First look and the tenfold re-check (rulings of 2026-12-14)

Before the rest of Phase 2 the maintainer asked for a first look at his expected optimum, 3 GPU + 3 CPU lanes of 5
threads, against today's best layout (3 parts of 10 threads on the GPU), and then for the same on a set ten times
larger, where a part's fixed costs weigh less. The tables below are `scratch/keep/first_look.md`. No verdict is taken
from them; Phase 5 measures the even split and its neighbours in full. Paths are under `scratch/keep/`.

Run `mixed_m5`, Phase 2, 2026-12-14. Build `scratch/keep/build_mixed` (SIMPLE `130961d73` + `scratch/keep/mixed.patch`,
mlx-fortran `2b19d74`). Seed 1, `solve3D` as in the block's other runs. Runs in run order under `scratch/keep/runs/`,
driver `tools/block_first_look.sh`, log `logs/block_first_look.log`. The reference has no layout file (the legacy slots
and batch); the mixed layout is 3 GPU lanes and 3 CPU lanes of 5 threads, plain dispatch, at K = 3 (18 parts) and
K = 1 (6 parts), the master at `nthr=5 mlx=yes`. Dense routes are counted over the dense parts' BENCH records;
busy fraction and tail are the medians over the dense iterations' balance lines (tail: the largest lane's idle
seconds after its last part). Every mixed run passes the coverage check (`tools/check_coverage.py`).
No verdict is taken from this table: Phase 5 runs the 3 + 3 layout in full.

### bgal

| Run | Layout file | Command | Dense median (s) | Whole wall (s) | FSC 0.143 (Å) | Node peak (GB) | Load at start | Dense routes per lane kind | Busy fraction (median, dense) | Tail (median, dense) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| `fl_bgal_ref1` | none (legacy slots) | nparts=3 ncunits=3 nthr=10 mlx=yes | 1.47 | 199.53 | 3.89 | 43.5 | 2.36 | slot lane: GPU 108 | — | — |
| `fl_bgal_g3c3x5_k3a` | gpu_lanes 3 gpu_nthr 5 cpu_lanes 3 cpu_nthr 5 endgame no | nparts=18 ncunits=6 nthr=5 mlx=yes | 2.19 | 355.67 | 4.03 | 43.9 | 3.67 | CPU lane: CPU 367, GPU lane: GPU 371 | GPU 0.93, CPU 0.92 | 0.31 s |
| `fl_bgal_ref2` | none (legacy slots) | nparts=3 ncunits=3 nthr=10 mlx=yes | 1.42 | 198.14 | 3.98 | 42.9 | 3.69 | slot lane: GPU 108 | — | — |
| `fl_bgal_g3c3x5_k3b` | gpu_lanes 3 gpu_nthr 5 cpu_lanes 3 cpu_nthr 5 endgame no | nparts=18 ncunits=6 nthr=5 mlx=yes | 2.21 | 343.18 | 4.03 | 43.6 | 3.73 | CPU lane: CPU 356, GPU lane: GPU 364 | GPU 0.93, CPU 0.90 | 0.32 s |
| `fl_bgal_g3c3x5_k1` | gpu_lanes 3 gpu_nthr 5 cpu_lanes 3 cpu_nthr 5 endgame no | nparts=6 ncunits=6 nthr=5 mlx=yes | 1.58 | 239.37 | 3.98 | 43.4 | 3.90 | CPU lane: CPU 102, GPU lane: GPU 102 | GPU 0.70, CPU 0.92 | 0.42 s |

bgal: the mixed layout's dense median is 2.20 s at K = 3, +52 % against the reference's 1.445 s, and
1.58 s at K = 1, +9.3 %, beside the two references' spread of 3.5 % (1.47 and 1.42 s).

### strep

Run after bgal × 10 (R8 put the tenfold re-check before it); an earlier start of `fl_strep_ref1` was lost to a
session restart (`runs/lost_fl_strep_ref1_killed`, not used).

| Run | Layout file | Command | Dense median (s) | Whole wall (s) | FSC 0.143 (Å) | Node peak (GB) | Load at start | Dense routes per lane kind | Busy fraction (median, dense) | Tail (median, dense) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| `fl_strep_ref1` | none (legacy slots) | nparts=3 ncunits=3 nthr=10 mlx=yes | 2.91 | 237.12 | 3.12 | 44.4 | 3.96 | slot lane: GPU 87 | — | — |
| `fl_strep_g3c3x5_k3a` | gpu_lanes 3 gpu_nthr 5 cpu_lanes 3 cpu_nthr 5 endgame no | nparts=18 ncunits=6 nthr=5 mlx=yes | 4.98 | 364.27 | 3.12 | 36.5 | 3.99 | CPU lane: CPU 228, GPU lane: GPU 330 | GPU 0.86, CPU 0.93 | 1.16 s |
| `fl_strep_ref2` | none (legacy slots) | nparts=3 ncunits=3 nthr=10 mlx=yes | 3.03 | 247.91 | 3.05 | 43.5 | 3.95 | slot lane: GPU 93 | — | — |
| `fl_strep_g3c3x5_k3b` | gpu_lanes 3 gpu_nthr 5 cpu_lanes 3 cpu_nthr 5 endgame no | nparts=18 ncunits=6 nthr=5 mlx=yes | 4.72 | 351.33 | 3.12 | 37.5 | 3.70 | CPU lane: CPU 227, GPU lane: GPU 331 | GPU 0.89, CPU 0.92 | 1.03 s |
| `fl_strep_g3c3x5_k1` | gpu_lanes 3 gpu_nthr 5 cpu_lanes 3 cpu_nthr 5 endgame no | nparts=6 ncunits=6 nthr=5 mlx=yes | 5.22 | 334.69 | 3.05 | 40.1 | 3.82 | CPU lane: CPU 93, GPU lane: GPU 93 | GPU 0.58, CPU 0.96 | 2.52 s |

Part walls (as for bgal × 10 below):

| Run | Parts | Particles a part | Part wall (s) | Reference preparation | Table fill | Rest of the matcher | Outside the matcher | Fixed share |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fl_strep_ref1` | 3 | 1668 | 2.66 | 0.06 | 2.03 | 0.42 | 0.24 | 9 % |
| `fl_strep_g3c3x5_k3a` | 18 | 278 | 1.26 | 0.06 | 0.85 | 0.17 | 0.20 | 20 % |
| `fl_strep_ref2` | 3 | 1668 | 2.79 | 0.07 | 2.15 | 0.42 | 0.23 | 9 % |
| `fl_strep_g3c3x5_k3b` | 18 | 278 | 1.26 | 0.06 | 0.84 | 0.17 | 0.20 | 20 % |
| `fl_strep_g3c3x5_k1` | 6 | 834 | 3.46 | 0.05 | 2.88 | 0.37 | 0.18 | 7 % |

strep: the mixed layout's dense median is 4.85 s at K = 3 (4.98 and 4.72), +63 % against the reference's 2.97 s, and
5.22 s at K = 1, +76 %, beside the two references' spread of 4.0 % (2.91 and 3.03 s).

### bgal × 10

`bgal10` (`scratch/keep/bgal10/README.md`): bgal's 5,513 particles ten times, 27,560 active, `nsample=15000
mskdiam=180`. Every particle sits in both halves, so the FSC (2.55 Å in every run) measures nothing and is not judged.
Driver `tools/block_bgal10.sh`, log `logs/block_bgal10.log`; order: reference, mix K = 1, reference, mix K = 1, mix K = 3.

| Run | Layout file | Command | Dense median (s) | Whole wall (s) | FSC 0.143 (Å) | Node peak (GB) | Load at start | Dense routes per lane kind | Busy fraction (median, dense) | Tail (median, dense) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| `fl_bgal10_ref1` | none (legacy slots) | nparts=3 ncunits=3 nthr=10 mlx=yes | 7.58 | 874.71 | 2.55 | 65.9 | 1.54 | slot lane: GPU 120 | — | — |
| `fl_bgal10_g3c3x5_k1a` | gpu_lanes 3 gpu_nthr 5 cpu_lanes 3 cpu_nthr 5 endgame no | nparts=6 ncunits=6 nthr=5 mlx=yes | 10.11 | 1132.80 | 2.55 | 51.9 | 3.84 | CPU lane: CPU 117, GPU lane: GPU 117 | GPU 0.63, CPU 0.99 | 2.51 s |
| `fl_bgal10_ref2` | none (legacy slots) | nparts=3 ncunits=3 nthr=10 mlx=yes | 7.79 | 874.43 | 2.55 | 69.2 | 3.97 | slot lane: GPU 120 | — | — |
| `fl_bgal10_g3c3x5_k1b` | gpu_lanes 3 gpu_nthr 5 cpu_lanes 3 cpu_nthr 5 endgame no | nparts=6 ncunits=6 nthr=5 mlx=yes | 10.08 | 1127.73 | 2.55 | 54.0 | 3.66 | CPU lane: CPU 117, GPU lane: GPU 117 | GPU 0.63, CPU 0.99 | 2.51 s |
| `fl_bgal10_g3c3x5_k3` | gpu_lanes 3 gpu_nthr 5 cpu_lanes 3 cpu_nthr 5 endgame no | nparts=18 ncunits=6 nthr=5 mlx=yes | 10.98 | 1178.60 | 2.55 | 51.5 | 3.65 | CPU lane: CPU 300, GPU lane: GPU 384 | GPU 0.77, CPU 0.97 | 2.19 s |

A dense part's wall at 1,500 sampled particles (bgal) and at 15,000 (bgal × 10), medians over the dense iterations of
the mean over the iteration's parts (`tools/part_split.py`). "Outside the matcher" is the part's wall the matcher does
not time: the process start, the project read, the controller's launch and its 0.1 s poll. The fixed share is reference
preparation plus that, over the part's wall.

| Run | Parts | Particles a part | Part wall (s) | Reference preparation | Table fill | Rest of the matcher | Outside the matcher | Fixed share |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fl_bgal_ref1` | 3 | 506 | 1.10 | 0.08 | 0.50 | 0.25 | 0.26 | 30 % |
| `fl_bgal_ref2` | 3 | 506 | 1.04 | 0.08 | 0.49 | 0.24 | 0.28 | 33 % |
| `fl_bgal_g3c3x5_k1` | 6 | 253 | 0.98 | 0.06 | 0.56 | 0.22 | 0.16 | 22 % |
| `fl_bgal_g3c3x5_k3a` | 18 | 84 | 0.54 | 0.05 | 0.19 | 0.12 | 0.19 | 45 % |
| `fl_bgal_g3c3x5_k3b` | 18 | 84 | 0.54 | 0.06 | 0.19 | 0.12 | 0.19 | 44 % |
| `fl_bgal10_ref1` | 3 | 5000 | 7.04 | 0.13 | 4.77 | 1.56 | 0.29 | 6 % |
| `fl_bgal10_ref2` | 3 | 5000 | 7.22 | 0.14 | 4.96 | 1.56 | 0.31 | 7 % |
| `fl_bgal10_g3c3x5_k1a` | 6 | 2500 | 8.06 | 0.11 | 6.46 | 1.41 | 0.20 | 4 % |
| `fl_bgal10_g3c3x5_k1b` | 6 | 2500 | 8.04 | 0.10 | 6.46 | 1.40 | 0.19 | 4 % |
| `fl_bgal10_g3c3x5_k3` | 18 | 833 | 3.05 | 0.10 | 2.19 | 0.56 | 0.22 | 11 % |

Rates of one dense part (sampled particles over the matcher's time, medians): in the bgal × 10 reference a 10-thread
GPU slot matches 744 /s (74 a thread); in the mix at K = 1 a 5-thread GPU lane 385 /s (77 a thread) and a 5-thread CPU
lane 274 /s (55 a thread). At K = 1 the CPU lanes are the slowest: the GPU lanes are busy 63 % of the parts' phase and
wait 2.5 s for the CPU lanes' parts.

bgal × 10: the mixed layout's dense median is 10.10 s at K = 1, +31.6 % against the reference's 7.685 s, and 10.98 s
at K = 3, +42.9 %, beside the two references' spread of 2.7 % (7.58 and 7.79 s). The fixed share of a part falls from
22–45 % at 1,500 sampled particles to 4–11 % at 15,000, so start-up cost does not explain the mix's loss here: its 15
CPU threads match about 55 particles a second each, against about 75 for a thread that feeds the GPU, and equal
parts leave the GPU lanes idle at the end.

## Phase 2, homogeneous layouts

All on the patched build, seed 1, K = 1 (one part a lane each iteration: `nparts = ncunits = lanes`), from
2026-12-14 20:32 to 2026-12-15 03:52, every run started at a one-minute load below 4 (logs `scratch/keep/logs/block_p2a.log`,
`block_p2b1.log`, `block_p2b2.log`). GPU layouts: the layout file's GPU lanes, the master at `mlx=yes`, the parts at
`mlx=auto` and a batch of 500. CPU layouts: CPU lanes (`mlx=no`, `50 × nthr`), the master at `mlx=yes` too.
Decided under delegation: the master of a CPU-lane layout keeps the GPU, because the run's GPU cap is one GPU, as it is
for a mixed layout. Phase 0's (b) ran the master on the CPU as well: bgal's dense median 2.13 s there against 1.62 s
here, the difference being the master's reprojection and reconstruction. The idle-core sweep's layouts use 5 to 20 of
the 30 cores and leave the rest idle. Every run passes the coverage check (`tools/check_coverage.py`) except where noted.

**Two builds tied.** The legacy layout (no layout file: Phase 0's (a)) on the patched build, `p2_bgal_legacy3x10`,
has a dense median of 1.40 s, against 1.42 and 1.40 s on the base build. The patched GPU 3 × 10 lanes take 1.41, 1.41
and 1.42 s.

**The dense median is compared stage by stage.** The whole-run dense median, the plan's measure, is kept in every
table, but it does not rank layouts: it depends on how many dense iterations stage 3 runs before its plateau exit (4 to 17
here, between layouts of similar speed), and a stage 5 iteration (2,500 reference directions) costs about five times a
stage 4 one (1,000). Stage 4 has 15 dense iterations in every run and stage 5 9 to 12. On strep the CPU 6 × 5
and 15 × 2 layouts have whole-run dense medians of 5.44 and 5.82 s against 3.99 s for 3 × 10, yet take the same time
in stage 4 (3.37, 3.42, 3.36 s) and less in stage 5. Decided under delegation: the layouts are ranked, and
decision 6's rule is applied, on the median pass rate of stages 4 and 5. The pass rate is the sampled particles of
a dense iteration over the parts' phase wall, the master's scheduling of the parts (`tools/stage_rates.py`,
`scratch/keep/logs/p2_stage_<set>.txt`).

| Layout (lanes × threads) | bgal stage 4: wall (s), rate (/s), per thread | bgal stage 5 | strep stage 4 | strep stage 5 |
| --- | --- | --- | --- | --- |
| GPU 1 × 5 (25 cores idle) | 2.87, 625, 125.0 | 10.54, 157, 31.4 | 10.34, 497, 99.5 | 35.72, 142, 28.4 |
| GPU 1 × 10 | 1.88, 1013, 101.3 | 6.34, 272, 27.2 | 5.75, 908, 90.8 | 19.84, 258, 25.8 |
| GPU 2 × 5 | 1.78, 1117, 111.7 | 6.25, 279, 27.9 | 5.55, 946, 94.6 | 18.91, 271, 27.1 |
| GPU 3 × 5 | 1.71, 1160, 77.3 | 4.97, 367, 24.5 | 4.19, 1270, 84.7 | 14.43, 358, 23.9 |
| GPU 1 × 20 | 1.55, 1287, 64.4 | 4.46, 411, 20.5 | 4.04, 1320, 66.0 | 13.87, 375, 18.7 |
| GPU 2 × 10 | 1.37, 1534, 76.7 | 4.49, 411, 20.6 | 3.54, 1521, 76.0 | 13.23, 393, 19.6 |
| GPU 3 × 10 (three runs) | 1.30–1.31, 1633–1651, 55 | 3.57–3.90, 488–547, 16–18 | 2.70–2.72, 2018–2034, 68 | 8.97–9.85, 540–592, 18–20 |
| GPU 6 × 5 | 1.37, 1582, 52.7 | 4.13, 465, 15.5 | 2.79, 1978, 65.9 | 9.22, 576, 19.2 |
| GPU 10 × 3 | 1.44, 1669, 55.6 | 4.39, 444, 14.8 | 2.82, 1978, 65.9 | 9.21, 579, 19.3 |
| CPU 3 × 10 (bgal three runs) | 1.40–1.41, 1461–1475, 49 | 5.12–5.26, 343–354, 11.6 | 3.36, 1599, 53.3 | 15.87, 327, 10.9 |
| CPU 6 × 5 | 1.48, 1406, 46.9 | 5.19, 351, 11.7 | 3.37, 1614, 53.8 | 15.68, 332, 11.1 |
| CPU 10 × 3 | 1.53, 1420, 47.3 | 5.58, 330, 11.0 | 3.39, 1604, 53.5 | 17.41, 297, 9.9 |
| CPU 15 × 2 (strep three runs) | — | — | 3.42–3.49, 1574–1614, 53 | 15.12–15.21, 343–345, 11.5 |
| CPU 30 × 1 | — | — | 3.76, 1494, 49.8 | 16.56, 315, 10.5 |

**The best layouts, repeated.** The fastest GPU-only layout on both sets is 3 lanes of 10 threads. The fastest CPU-lane
layout is 3 × 10 on bgal (6 × 5 equal within 1 % in stage 5, 4 % slower in stage 4) and 15 × 2 on strep (6 × 5, 3 × 10
and 10 × 3 within 1 % in stage 4). Three runs each, alternating: their stage medians agree within 3 %, apart from
one stage 5 median in each GPU trio that came from fewer iterations (9 and 10). GPU 3 × 10 against the best CPU
lanes: stage 4 1.31 against 1.41 s on bgal (−7 %) and 2.71 against 3.42 s on strep (−21 %); stage 5 3.68 against 5.17 s
(−29 %) and 8.98 against 15.17 s (−41 %).

**Saturation.** The GPU does not saturate below 30 host threads in the sense that the rate stops growing: in stage 5
three lanes of 10 threads match 526–589 particles a second, two lanes of 10 393–411, three lanes of 5 358–367. What
fills the GPU is the number of lanes as much as the threads: at 20 threads one lane of 20 is no faster than two of
10 (bgal stage 5) or slower (strep), and at 30 threads three lanes of 10 beat six of 5 and ten of 3 on bgal. On
both sets the rate a thread falls as threads are added: in stage 5 from 28–31 a thread at 5 threads to 16–20 at 30.

**Decision 6's rule** (a core goes to the GPU lanes while the rate it adds exceeds one CPU thread's rate). One CPU
thread matches 11.4–11.7 particles a second in stage 5 and 48.7 (bgal) or 53.8 (strep) in stage 4, the best CPU-lane
layouts' rates over their 30 threads. The GPU-only layouts, the best at each thread count, add per added thread:

| Step (host threads) | bgal stage 4 | bgal stage 5 | strep stage 4 | strep stage 5 |
| --- | ---: | ---: | ---: | ---: |
| 0 → 5 (1 × 5) | 125.0 | 31.4 | 99.5 | 28.4 |
| 5 → 10 (2 × 5) | 98.4 | 24.4 | 89.7 | 25.8 |
| 10 → 15 (3 × 5) | 8.5 | 17.6 | 64.8 | 17.9 |
| 15 → 20 (2 × 10) | 75.0 | 8.8 | 50.2 | 6.6 |
| 20 → 30 (3 × 10; bgal stage 4 10 × 3) | 13.5 | 11.4 | 49.7 | 19.6 |
| one CPU thread | 48.7 | 11.7 | 53.8 | 11.4 |

In stage 5, which holds most of the dense time, the first 15 host threads, as three GPU lanes of 5, each add more
than a CPU thread on both sets; the next 5 add less (8.8 and 6.6 against 11.7 and 11.4). The last 10 add as much as
a CPU thread on bgal (11.4 against 11.7) and more on strep (19.6 against 11.4), but only by going from two lanes to three. Stage 4
gives the same first 10 threads and is noisy beyond (the best layout at each count changes its lane count). The rule
read on these numbers: **three GPU lanes of 5 threads (15 host threads), the other 15 cores to CPU lanes**, the GPU
half of the maintainer's even split (ruling of 2026-12-14). On strep it would give the GPU lanes all 30 cores in
stage 5. **CPU team size:** in stage 4 teams of 2 to 10 threads are within 4 % of each other; in stage 5 teams of 2, 5
and 10 are within 5 %, ten lanes of 3 are 6–13 % slower and thirty of 1 8 %. A team of 5 is within 4 % of the best
on both sets.

**Rates per thread of each kind** (stage 5, the dense stage that dominates): a host thread that feeds a GPU lane
matches 24–31 particles a second in lanes of 5 with the other cores idle, 16–20 in 3 × 10 on all cores; a CPU thread
11.0–11.7. In stage 4 the same are 77–125, 55–68 and 47–54.

**Core kinds** (mean busy cores, Super / Performance, over the run). The idle-core layouts of 15 threads or fewer ran
mostly on the 10 Super cores (bgal 2 × 5: 6.5 / 1.6, strep 2 × 5: 8.1 / 1.6; 3 × 5: 6.6 / 4.2 and 8.2 / 5.0), the
all-core layouts on both kinds (GPU 3 × 10: 6.1 / 8.5 and 7.7 / 12.6; CPU 3 × 10: 6.9 / 10.4 and 8.8 / 14.7). The
GPU-feeding threads of the sweep therefore ran on the faster kind, and the CPU rate a thread is that of a mix of kinds;
a mixed layout whose GPU lanes take the Super cores leaves its CPU lanes on Performance cores.

**What the rule leaves out.** The rule adds rates that were measured apart. The first look (above) ran its result, 3 GPU +
3 CPU lanes of 5, and found it 9–76 % slower than GPU 3 × 10 at K = 1 and K = 3. Its equal parts leave the GPU lanes
idle 30–42 % of the parts' phase at K = 1 (busy 0.58–0.70), and at K = 3 each lane pays its parts' start-up three
times. Phase 5 measures the even split and its neighbours with that in view.

**Memory.** Node peaks 28–47 GB (about 21 GB of it the machine's own), except 52–55 GB at six GPU lanes and
63–69 GB at ten. No layout came near 90 % (92.8 GB); none failed to start. Every GPU part's tile was
1.0 GiB; the GPU share is 77.8 GiB / GPU lanes − 4 GiB (73.8 GiB at one lane, 3.8 GiB at ten).

**A crash.** `p2_strep_g3x5` stopped at iteration 86 of 87: part 1, on a GPU lane of 5 threads, died of a segmentation
fault 0.14 s into a `prob_neigh` pass, which has no GPU form and runs on the CPU (`runs/p2_strep_g3x5/1_solve3D/SIMPLE_SUBPROC_OUTPUT`;
the backtrace is unsymbolised). Its rerun at the same seed, `p2_strep_g3x5_rerun`, completed and passes the
coverage check; every other run of the block completed. Not explained; recorded. The table uses the rerun.

**A deviation of the patch.** A GPU lane's batch of 500 is chosen before the pass's route is known, so it also
applies to the lane's passes without a GPU form, which run on the CPU, where decision 5 keeps `50 × nthr` (250 at 5
threads, 150 at 3). The dense pass always runs on the GPU in a GPU lane and is unaffected; whole-run walls of GPU
layouts below 10 threads a lane carry it. It was found after timing had started and is kept, so that every run
stays in one block. A later patch should take the batch from the route.

### Runs of Phase 2

Columns as in Phase 0's table; the dense median is followed by the stage 4 and stage 5 medians. Logs are
`scratch/keep/runs/<run>/solve3D.log`.

| Run | Set | Lanes × threads | K | Rule | Parts | Routes requested / observed (dense parts) | Batch / largest; tile | Dense median (stage 4 / 5) (s) | Whole wall (s) | Dense / all iterations | Node peak (GB) | FSC 0.143 (Å) | Busy core-s S / P |
| --- | --- | --- | ---: | --- | ---: | --- | --- | --- | ---: | --- | ---: | ---: | --- |
| `p2_bgal_g1x5` | bgal | GPU 1 × 5 | 1 | plain | 1 | GPU lanes `auto` / GPU→GPU 39 | 500 GPU / 380; 1.0 GiB | 3.47 (2.87 / 10.54) | 476.25 | 39 / 103 | 46.5 | 4.03 | 2347 / 1343 |
| `p2_bgal_g1x10` | bgal | GPU 1 × 10 | 1 | plain | 1 | GPU lanes `auto` / GPU→GPU 40 | 500 GPU / 380; 1.0 GiB | 2.29 (1.88 / 6.34) | 326.62 | 40 / 107 | 42.8 | 4.03 | 2099 / 990 |
| `p2_bgal_g2x5` | bgal | GPU 2 × 5 | 1 | plain | 2 | GPU lanes `auto` / GPU→GPU 76 | 500 GPU / 420; 1.0 GiB | 2.27 (1.78 / 6.25) | 301.39 | 38 / 101 | 43.5 | 3.89 | 1954 / 496 |
| `p2_bgal_g3x5` | bgal | GPU 3 × 5 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 108 | 500 GPU / 497; 1.0 GiB | 1.89 (1.71 / 4.97) | 256.28 | 36 / 101 | 42.3 | 3.89 | 1690 / 1083 |
| `p2_bgal_g1x20` | bgal | GPU 1 × 20 | 1 | plain | 1 | GPU lanes `auto` / GPU→GPU 39 | 500 GPU / 380; 1.0 GiB | 1.76 (1.55 / 4.46) | 240.39 | 39 / 103 | 43.7 | 4.03 | 1351 / 1445 |
| `p2_bgal_g2x10` | bgal | GPU 2 × 10 | 1 | plain | 2 | GPU lanes `auto` / GPU→GPU 76 | 500 GPU / 420; 1.0 GiB | 1.68 (1.37 / 4.49) | 228.73 | 38 / 101 | 43.8 | 3.89 | 1418 / 1379 |
| `p2_bgal_g3x10` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 105 | 500 GPU / 497; 1.0 GiB | 1.41 (1.30 / 3.68) | 207.44 | 35 / 103 | 43.9 | 4.03 | 1274 / 1772 |
| `p2_bgal_g3x10_r2` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 108 | 500 GPU / 497; 1.0 GiB | 1.41 (1.31 / 3.57) | 198.78 | 36 / 101 | 46.6 | 3.89 | 1214 / 1716 |
| `p2_bgal_g3x10_r3` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 99 | 500 GPU / 497; 1.0 GiB | 1.42 (1.31 / 3.90) | 191.45 | 33 / 97 | 45.6 | 4.03 | 1169 / 1616 |
| `p2_bgal_g6x5` | bgal | GPU 6 × 5 | 1 | plain | 6 | GPU lanes `auto` / GPU→GPU 210 | 500 GPU / 311; 1.0 GiB | 1.47 (1.37 / 4.13) | 203.25 | 35 / 98 | 52.0 | 4.03 | 1277 / 1819 |
| `p2_bgal_g10x3` | bgal | GPU 10 × 3 | 1 | plain | 10 | GPU lanes `auto` / GPU→GPU 420 | 500 GPU / 190; 1.0 GiB | 1.54 (1.44 / 4.39) | 243.96 | 42 / 108 | 69.4 | 3.93 | 1559 / 2201 |
| `p2_bgal_c3x10` | bgal | CPU 3 × 10 | 1 | plain | 3 | CPU lanes `no` / CPU→CPU 120 | 50 × nthr CPU / 499; — | 1.62 (1.41 / 5.17) | 233.73 | 40 / 103 | 42.2 | 3.98 | 1603 / 2420 |
| `p2_bgal_c3x10_r2` | bgal | CPU 3 × 10 | 1 | plain | 3 | CPU lanes `no` / CPU→CPU 120 | 50 × nthr CPU / 499; — | 1.62 (1.40 / 5.12) | 232.07 | 40 / 103 | 44.5 | 3.93 | 1587 / 2410 |
| `p2_bgal_c3x10_r3` | bgal | CPU 3 × 10 | 1 | plain | 3 | CPU lanes `no` / CPU→CPU 120 | 50 × nthr CPU / 499; — | 1.62 (1.41 / 5.26) | 242.11 | 40 / 106 | 45.0 | 4.03 | 1651 / 2483 |
| `p2_bgal_c6x5` | bgal | CPU 6 × 5 | 1 | plain | 6 | CPU lanes `no` / CPU→CPU 216 | 50 × nthr CPU / 250; — | 1.60 (1.48 / 5.19) | 248.43 | 36 / 102 | 42.9 | 3.93 | 1730 / 2613 |
| `p2_bgal_c10x3` | bgal | CPU 10 × 3 | 1 | plain | 10 | CPU lanes `no` / CPU→CPU 410 | 50 × nthr CPU / 150; — | 1.65 (1.53 / 5.58) | 281.24 | 41 / 110 | 43.5 | 3.89 | 1937 / 2948 |
| `p2_bgal_legacy3x10` | bgal | slots 3 × 10 (`mlx=yes`) | 1 | legacy | 3 | all `mlx=yes` / slot→GPU 108 | 50 × nthr / 497; 1.0 GiB | 1.40 (1.36 / 3.50) | 195.11 | 36 / 100 | 44.1 | 3.89 | 1201 / 1581 |
| `p2_strep_g1x5` | strep | GPU 1 × 5 | 1 | plain | 1 | GPU lanes `auto` / GPU→GPU 44 | 500 GPU / 455; 1.0 GiB | 10.34 (10.34 / 35.72) | 989.70 | 44 / 102 | 37.2 | 3.12 | 4396 / 967 |
| `p2_strep_g1x10` | strep | GPU 1 × 10 | 1 | plain | 1 | GPU lanes `auto` / GPU→GPU 44 | 500 GPU / 455; 1.0 GiB | 5.86 (5.75 / 19.84) | 576.87 | 44 / 102 | 36.9 | 3.12 | 4487 / 659 |
| `p2_strep_g2x5` | strep | GPU 2 × 5 | 1 | plain | 2 | GPU lanes `auto` / GPU→GPU 62 | 500 GPU / 500; 1.0 GiB | 5.76 (5.55 / 18.91) | 465.46 | 31 / 87 | 40.2 | 3.12 | 3776 / 752 |
| `p2_strep_g3x5` | strep | GPU 3 × 5 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 4.45 (4.19 / 14.36) | 349.20 | 31 / 85 | 0.0 | failed | 2888 / 1712 |
| `p2_strep_g3x5_rerun` | strep | GPU 3 × 5 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 4.51 (4.19 / 14.43) | 363.76 | 31 / 87 | 45.3 | 3.05 | 2971 / 1801 |
| `p2_strep_g1x20` | strep | GPU 1 × 20 | 1 | plain | 1 | GPU lanes `auto` / GPU→GPU 44 | 500 GPU / 455; 1.0 GiB | 4.15 (4.04 / 13.87) | 419.21 | 44 / 102 | 40.4 | 3.05 | 2906 / 3050 |
| `p2_strep_g2x10` | strep | GPU 2 × 10 | 1 | plain | 2 | GPU lanes `auto` / GPU→GPU 58 | 500 GPU / 500; 1.0 GiB | 3.75 (3.54 / 13.23) | 301.38 | 29 / 87 | 40.8 | 3.12 | 2473 / 2155 |
| `p2_strep_g3x10` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.13 (2.72 / 8.98) | 243.65 | 31 / 87 | 43.8 | 3.12 | 1888 / 3044 |
| `p2_strep_g3x10_r2` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.05 (2.70 / 8.97) | 247.12 | 31 / 89 | 44.5 | 3.05 | 1910 / 3115 |
| `p2_strep_g3x10_r3` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 87 | 500 GPU / 427; 1.0 GiB | 2.92 (2.71 / 9.85) | 235.89 | 29 / 87 | 44.5 | 3.12 | 1803 / 2962 |
| `p2_strep_g6x5` | strep | GPU 6 × 5 | 1 | plain | 6 | GPU lanes `auto` / GPU→GPU 186 | 500 GPU / 439; 1.0 GiB | 3.32 (2.79 / 9.22) | 250.79 | 31 / 88 | 55.0 | 3.12 | 1966 / 3170 |
| `p2_strep_g10x3` | strep | GPU 10 × 3 | 1 | plain | 10 | GPU lanes `auto` / GPU→GPU 350 | 500 GPU / 500; 1.0 GiB | 2.93 (2.82 / 9.21) | 270.05 | 35 / 94 | 62.6 | 3.05 | 2191 / 3533 |
| `p2_strep_c3x10` | strep | CPU 3 × 10 | 1 | plain | 3 | CPU lanes `no` / CPU→CPU 123 | 50 × nthr CPU / 425; — | 3.99 (3.36 / 15.87) | 387.08 | 41 / 97 | 27.9 | 3.05 | 3398 / 5694 |
| `p2_strep_c6x5` | strep | CPU 6 × 5 | 1 | plain | 6 | CPU lanes `no` / CPU→CPU 186 | 50 × nthr CPU / 220; — | 5.44 (3.37 / 15.68) | 347.68 | 31 / 87 | 29.8 | 3.12 | 3058 / 5226 |
| `p2_strep_c10x3` | strep | CPU 10 × 3 | 1 | plain | 10 | CPU lanes `no` / CPU→CPU 410 | 50 × nthr CPU / 150; — | 3.89 (3.39 / 17.41) | 371.00 | 41 / 97 | 31.3 | 3.12 | 3201 / 5639 |
| `p2_strep_c15x2` | strep | CPU 15 × 2 | 1 | plain | 15 | CPU lanes `no` / CPU→CPU 465 | 50 × nthr CPU / 100; — | 5.82 (3.42 / 15.21) | 360.39 | 31 / 87 | 36.8 | 3.12 | 3115 / 5653 |
| `p2_strep_c15x2_r2` | strep | CPU 15 × 2 | 1 | plain | 15 | CPU lanes `no` / CPU→CPU 465 | 50 × nthr CPU / 100; — | 5.80 (3.42 / 15.12) | 358.02 | 31 / 87 | 35.7 | 3.12 | 3085 / 5605 |
| `p2_strep_c15x2_r3` | strep | CPU 15 × 2 | 1 | plain | 15 | CPU lanes `no` / CPU→CPU 465 | 50 × nthr CPU / 100; — | 5.78 (3.49 / 15.17) | 358.82 | 31 / 87 | 35.6 | 3.12 | 3088 / 5618 |
| `p2_strep_c30x1` | strep | CPU 30 × 1 | 1 | plain | 30 | CPU lanes `no` / CPU→CPU 1080 | 50 × nthr CPU / 50; — | 5.25 (3.76 / 16.56) | 442.93 | 36 / 96 | 42.5 | 3.27 | 3677 / 6588 |


## Phase 5, mixed layouts

As cut by the maintainer's ruling of 2026-12-14: on today's script path every part of every iteration starts a new
process, a cost the resident lanes remove, so K = 2 and 6 and the end-game rule wait for those. Phase 5 ran the
maintainer's expected optimum, 3 GPU + 3 CPU lanes of 5 threads (the "even split"), and its four even-split
neighbours: 3 GPU + 2 CPU of 6, 2 GPU + 4 CPU of 5, 2 GPU + 3 CPU of 6 and 4 GPU + 2 CPU of 5. Each ran at K = 1 and
K = 3 with plain dispatch on bgal, strep and bgal10 (bgal's particles ten times). Then came three pairs of the best of
them against the best homogeneous layout, GPU 3 × 10, in alternating order, and the matched control. All runs used
the patched build of Phase 2, seed 1, master `mlx=yes`, the master's `nthr` the lanes' team, from 2026-12-15 03:56
(logs `scratch/keep/logs/block_p5a.log`, `block_p5b.log`). The even split's runs are the first look's, on the same
build. Every run started below a one-minute load of 4, and every run passes the coverage check: each part on its
lane kind's route, every sampled particle matched once in its own half.

**The layouts at K = 1 and K = 3** (`scratch/keep/logs/p5_rank_neighbours.md` has every run with its balance line).
Dense median and the sum of the stage 4 and stage 5 medians, per run:

| Set | Layout | K = 1: dense median, stages 4 + 5 (s) | K = 3: dense median, stages 4 + 5 (s) | Faster K (stages 4 + 5) |
| --- | --- | --- | --- | --- |
| bgal | 3 GPU + 3 CPU × 5 | 1.58, 7.27 | 2.19, 8.83, 2.21, 8.97 | 1 |
| bgal | 3 GPU + 2 CPU × 6 | 1.58, 6.56, 1.59, 6.57, 1.63, 6.36, 1.63, 6.93 | 2.14, 8.55 | 1 |
| bgal | 2 GPU + 4 CPU × 5 | 1.60, 6.80 | 2.26, 9.04 | 1 |
| bgal | 2 GPU + 3 CPU × 6 | 1.58, 6.66 | 2.15, 8.66 | 1 |
| bgal | 4 GPU + 2 CPU × 5 | 1.60, 6.58 | 2.20, 8.54 | 1 |
| strep | 3 GPU + 3 CPU × 5 | 5.22, 17.79 | 4.98, 16.75, 4.72, 16.64 | 3 |
| strep | 3 GPU + 2 CPU × 6 | 3.64, 17.68 | 4.32, 16.19 | 3 |
| strep | 2 GPU + 4 CPU × 5 | 5.31, 18.03 | 5.69, 19.86 | 1 |
| strep | 2 GPU + 3 CPU × 6 | 5.04, 19.53 | 4.42, 19.13 | 3 |
| strep | 4 GPU + 2 CPU × 5 | 5.11, 16.86 | 4.71, 16.16, 4.82, 16.05, 4.76, 16.07, 4.50, 16.70 | 3 |
| bgal10 | 3 GPU + 3 CPU × 5 | 10.11, 37.75, 10.08, 37.55 | 10.98, 35.31 | 3 |
| bgal10 | 3 GPU + 2 CPU × 6 | 9.63, 37.89 | 10.92, 34.76 | 3 |
| bgal10 | 2 GPU + 4 CPU × 5 | 10.28, 38.47 | 11.06, 41.59 | 1 |
| bgal10 | 2 GPU + 3 CPU × 6 | 9.71, 39.12 | 11.08, 41.22 | 1 |
| bgal10 | 4 GPU + 2 CPU × 5 | 10.02, 36.67 | 10.78, 34.77 | 3 |

The mixes are within a few per cent of each other at their better K. At their best: on bgal 3 GPU + 2 CPU of 6 at
K = 1 (stages 4 + 5 6.36–6.93 s over four runs), on strep 4 GPU + 2 CPU of 5 at K = 3 (16.05–16.70 s over four runs), and
on bgal10 3 GPU + 2 CPU of 6 at K = 3 (34.76 s, 4 GPU + 2 CPU of 5 equal at 34.77 s). GPU 3 × 10 takes 4.9–5.2 s
on bgal, 11.7–12.6 s on strep and 25.0–25.7 s on bgal10 (the GPU 3 × 10 runs of the pairs).

**Is the even split the fastest layout measured?** No. Against its best neighbour at the same K (stages 4 + 5)
it is 11 % slower on bgal (7.27 s against 6.56 s), 3–4 % on strep (16.64–16.75 s against 16.05–16.16 s) and 2 % on
bgal10 (35.31 s against 34.76 s). Against GPU 3 × 10 it is 46 % slower on bgal (7.27 s against about 5.0 s), 33–43 % on strep (16.64–16.75 s
against 11.7–12.6 s) and 37–41 % on bgal10 (35.31 s against 25.0–25.7 s).

**The balance line.** At K = 1 the GPU lanes are busy 56–73 % of the parts' phase and the CPU lanes 89–99 %. Every
lane gets an equal part, and a GPU lane's table fill runs 1.4–2.0 times as fast as a CPU lane's (sampled particles a second
of fill, medians). The GPU lanes then wait 0.3 s (bgal) to 2.5 s (strep, bgal10) for the CPU lanes' parts. At K = 3 the GPU lanes take more parts (strep 4 GPU
+ 2 CPU: 405 of 558 dense parts, against 4 in 6 at equal shares) and are busy 76–93 %, with the tail at 0.2–2.5 s. But each lane pays
three part start-ups an iteration, which costs more than it gains on bgal (1,500 sampled particles) and less on
strep and bgal10.

**Decision 9's screen** (`scratch/keep/logs/p5_pairs_bgal_strep.txt`, `p5_pairs_bgal10.txt`; the block's relative spread from the first look's
two references: bgal 3.5 %, strep 4.0 %, bgal10 2.7 %). Three pairs of the best mix against GPU 3 × 10, the order
alternating (homogeneous first, mix first, homogeneous first). The mix's paired saving, (homogeneous − mix) /
homogeneous:

| Set | Best mix | Dense median: pairs, median | Stages 4 + 5, median | Whole wall, median | Needed (2 × spread) | Node peak | Screen |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| bgal | 3 GPU + 2 CPU × 6, K = 1 | −10.5, −16.8, −12.0 %; −12.0 % | −30.9 % | −17.6 % | +7.0 % | 49 GB | fails |
| strep | 4 GPU + 2 CPU × 5, K = 3 | −44.7, −65.6, −50.6 %; −50.6 % | −37.9 % | −46.5 % | +8.0 % | 47 GB | fails |
| bgal10 | 3 GPU + 2 CPU × 6, K = 3 | −47.9, −45.7, −45.6 %; −45.7 % | −41.5 % | −32.0 % | +5.4 % | 71 GB | fails |

**The matched control** (the best mix's lanes, team and part count, every lane on the GPU, which isolates
what typing some lanes as CPU lanes does): bgal 5 GPU lanes of 6 at K = 1, dense 1.46 s, stages 4 + 5 5.01 s
against the mix's 6.36–6.93 s; strep 6 GPU lanes of 5 at K = 3, 3.91 s and 13.81 s against 16.05–16.70 s;
bgal10 5 GPU lanes of 6 at K = 3, 8.66 s and 27.75 s against 34.76–35.47 s At equal parts, ranges, hand-off and master, turning two of the lanes into CPU lanes makes stages 4 + 5 longer
by 27–38 % on bgal, 16–21 % on strep and 25–28 % on bgal10, against the control. The control itself is about as fast as GPU 3 × 10 on bgal and
slower on strep and bgal10: more GPU lanes than three, or smaller GPU teams, gain nothing here.

**Does the raw hand-off limit K?** No (decision 12: only if the best K's dense iteration loses more than twice the
block's spread to it). Per lane path, the parts' accumulator set-up and raw write plus the master's raw read and sum,
medians over the dense iterations (`scratch/keep/tools/handoff.py`):

| Run | Parts | Lanes | Parts' set-up + write, summed (s) | A lane's share (s) | Master read + sum (s) | Bytes read (GB) | Hand-off a lane path (s) | Dense wall (s) | Share |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `p5_bgal_g3c2x6_k1` | 5 | 5 | 0.127 | 0.025 | 0.020 | 0.42 | 0.046 | 1.58 | 2.4 % |
| `p5_bgal_g3c2x6_k3` | 15 | 5 | 0.386 | 0.077 | 0.057 | 1.09 | 0.134 | 2.14 | 5.2 % |
| `p5_strep_g4c2x5_k1` | 6 | 6 | 0.092 | 0.015 | 0.011 | 0.22 | 0.027 | 5.11 | 0.6 % |
| `p5_strep_g4c2x5_k3` | 18 | 6 | 0.251 | 0.042 | 0.034 | 0.65 | 0.078 | 4.71 | 1.7 % |
| `p5_bgal10_g3c2x6_k1` | 5 | 5 | 0.196 | 0.039 | 0.022 | 0.46 | 0.061 | 9.63 | 0.6 % |
| `p5_bgal10_g3c2x6_k3` | 15 | 5 | 0.490 | 0.098 | 0.068 | 1.36 | 0.166 | 10.92 | 1.4 % |
| `p0_strep_a1` | 3 | 3 | 0.058 | 0.019 | 0.006 | 0.11 | 0.025 | 3.05 | 0.8 % |
| `p0_strep_d` | 6 | 3 | 0.095 | 0.032 | 0.011 | 0.22 | 0.042 | 3.51 | 1.2 % |

At each set's best K the hand-off is 0.6–2.4 % of the dense iteration (twice the spread: 5.4–8 %); at K = 3 on bgal it
is 5.2 %. Phase 4 (planes) is not called for. What K = 3 costs beyond it is the parts' start-up (Phase 0's (d), the
first look's part-wall split), the cost the resident lanes remove.

**Memory.** Node peaks of the mixed runs 35–53 GB on bgal and strep and 45–72 GB on bgal10, under the 92.8 GB
ceiling; no layout failed to start.

**A driver error, repaired.** The first pairs on bgal and strep ran every "mix" and both controls as GPU 3 × 10: the
pairs' script let the homogeneous run overwrite the mix's lane counts. The fourteen runs are valid GPU 3 × 10 runs and are kept
as such (`p5_<set>_homo_bug1`–`7`; dense medians 1.39–1.48 s on bgal and 3.01–3.24 s on strep, a spread that agrees with
the first look's). The pairs were then run again with the fixed script. The earlier drivers were checked: every
other run's layout file and part count match its name.

**Another intermittent fault.** In bgal10's second pair the mix's first run stopped at iteration 34 (of a `prob_neigh`
stage). Its part 7, on a CPU lane of 6 threads at the standard batch, asked for particle 0 (`i out of range; get_ori`,
`runs/failed_p5_bgal10_pair2_g3c2x6_k3/1_solve3D/SIMPLE_SUBPROC_OUTPUT`). Symbolised with `atos` (the load address
taken from the error handler's frame), the failure is `get_ori` ← `process_particle_stoch` ← the OpenMP region of
`fill_tab_stoch_range` in `simple_eul_prob_tab_neigh.f90`. A sampled-particle index of 0 came out of `self%pinds` inside
the parallel fill. That is base code the patch does not touch; the part's own coverage record of the iteration holds no 0.
Its rerun at the same seed completed and is the pair's mix. That rerun ran after the pair's homogeneous run, so this pair's order
is homogeneous first. With Phase 2's segmentation fault, also in a `prob_neigh` pass on a lane of 5 threads, this is
the second intermittent failure in 112 runs on the patched build (two more were cut by session restarts). Both are on lanes of fewer than 10 threads; Phase 0
ran only 10-thread parts.

### Runs of Phase 5

Columns as in Phase 2's table. `p5_<set>_homo_bug<n>` are the GPU 3 × 10 runs of the first, faulty pairs
script; `failed_…` is the run that stopped.

| Run | Set | Lanes × threads | K | Rule | Parts | Routes requested / observed (dense parts) | Batch / largest; tile | Dense median (stage 4 / 5) (s) | Whole wall (s) | Dense / all iterations | Node peak (GB) | FSC 0.143 (Å) | Busy core-s S / P |
| --- | --- | --- | ---: | --- | ---: | --- | --- | --- | ---: | --- | ---: | ---: | --- |
| `failed_p5_bgal10_pair2_g3c2x6_k3` | bgal10 | GPU 3 × 6 + CPU 2 × 6 | 3 | plain | 15 | GPU lanes `auto`, CPU lanes `no` /  | 500 GPU, 50 × nthr CPU / 0; — | nan (nan / nan) | 105.84 | 0 / 33 | 0.0 | failed | 754 / 1104 |
| `p5_bgal_control_g5x6_k1` | bgal | GPU 5 × 6 | 1 | plain | 5 | GPU lanes `auto` / GPU→GPU 210 | 500 GPU / 375; 1.0 GiB | 1.46 (1.17 / 3.84) | 225.17 | 42 / 111 | 52.7 | 3.89 | 1375 / 1962 |
| `p5_bgal_g2c3x6_k1` | bgal | GPU 2 × 6 + CPU 3 × 6 | 1 | plain | 5 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 123, GPU→GPU 82 | 500 GPU, 50 × nthr CPU / 317; 1.0 GiB | 1.58 (1.39 / 5.27) | 251.21 | 41 / 108 | 44.9 | 3.89 | 1686 / 2257 |
| `p5_bgal_g2c3x6_k3` | bgal | GPU 2 × 6 + CPU 3 × 6 | 3 | plain | 15 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 366, GPU→GPU 249 | 500 GPU, 50 × nthr CPU / 136; 1.0 GiB | 2.15 (2.08 / 6.58) | 350.45 | 41 / 107 | 44.8 | 4.03 | 2361 / 2982 |
| `p5_bgal_g2c4x5_k1` | bgal | GPU 2 × 5 + CPU 4 × 5 | 1 | plain | 6 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 140, GPU→GPU 70 | 500 GPU, 50 × nthr CPU / 264; 1.0 GiB | 1.60 (1.44 / 5.36) | 244.33 | 35 / 102 | 45.1 | 3.89 | 1674 / 2293 |
| `p5_bgal_g2c4x5_k3` | bgal | GPU 2 × 5 + CPU 4 × 5 | 3 | plain | 18 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 475, GPU→GPU 245 | 500 GPU, 50 × nthr CPU / 110; 1.0 GiB | 2.26 (2.25 / 6.79) | 360.53 | 40 / 107 | 44.8 | 4.03 | 2464 / 2947 |
| `p5_bgal_g3c2x6_k1` | bgal | GPU 3 × 6 + CPU 2 × 6 | 1 | plain | 5 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 84, GPU→GPU 126 | 500 GPU, 50 × nthr CPU / 328; 1.0 GiB | 1.58 (1.39 / 5.17) | 243.75 | 42 / 107 | 45.3 | 3.89 | 1605 / 2046 |
| `p5_bgal_g3c2x6_k3` | bgal | GPU 3 × 6 + CPU 2 × 6 | 3 | plain | 15 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 237, GPU→GPU 363 | 500 GPU, 50 × nthr CPU / 136; 1.0 GiB | 2.14 (2.06 / 6.49) | 329.94 | 40 / 105 | 44.5 | 4.03 | 2187 / 2450 |
| `p5_bgal_g4c2x5_k1` | bgal | GPU 4 × 5 + CPU 2 × 5 | 1 | plain | 6 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 72, GPU→GPU 144 | 500 GPU, 50 × nthr CPU / 272; 1.0 GiB | 1.60 (1.50 / 5.08) | 241.03 | 36 / 102 | 45.1 | 3.98 | 1585 / 2031 |
| `p5_bgal_g4c2x5_k3` | bgal | GPU 4 × 5 + CPU 2 × 5 | 3 | plain | 18 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 242, GPU→GPU 496 | 500 GPU, 50 × nthr CPU / 110; 1.0 GiB | 2.20 (2.12 / 6.41) | 359.18 | 41 / 108 | 45.3 | 4.03 | 2395 / 2706 |
| `p5_bgal_homo_bug1` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 108 | 500 GPU / 497; 1.0 GiB | 1.42 (1.32 / 3.58) | 199.23 | 36 / 101 | 47.9 | 3.89 | 1212 / 1706 |
| `p5_bgal_homo_bug2` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 105 | 500 GPU / 497; 1.0 GiB | 1.39 (1.38 / 3.67) | 207.39 | 35 / 103 | 47.4 | 4.03 | 1278 / 1788 |
| `p5_bgal_homo_bug3` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 102 | 500 GPU / 497; 1.0 GiB | 1.41 (1.32 / 3.74) | 197.44 | 34 / 100 | 48.3 | 3.98 | 1206 / 1683 |
| `p5_bgal_homo_bug4` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 105 | 500 GPU / 497; 1.0 GiB | 1.42 (1.31 / 3.67) | 209.35 | 35 / 103 | 48.5 | 4.03 | 1295 / 1873 |
| `p5_bgal_homo_bug5` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 105 | 500 GPU / 497; 1.0 GiB | 1.41 (1.29 / 3.71) | 192.94 | 35 / 98 | 47.5 | 4.03 | 1174 / 1654 |
| `p5_bgal_homo_bug6` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 105 | 500 GPU / 497; 1.0 GiB | 1.48 (1.38 / 3.80) | 215.99 | 35 / 98 | 51.2 | 4.03 | 1588 / 2348 |
| `p5_bgal_homo_bug7` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 108 | 500 GPU / 497; 1.0 GiB | 1.48 (1.37 / 3.59) | 209.83 | 36 / 103 | 47.9 | 3.89 | 1325 / 1849 |
| `p5_bgal_pair1_g3c2x6_k1` | bgal | GPU 3 × 6 + CPU 2 × 6 | 1 | plain | 5 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 82, GPU→GPU 123 | 500 GPU, 50 × nthr CPU / 324; 1.0 GiB | 1.63 (1.44 / 5.49) | 244.01 | 41 / 106 | 49.3 | 3.89 | 1635 / 2110 |
| `p5_bgal_pair1_homo` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 108 | 500 GPU / 497; 1.0 GiB | 1.48 (1.37 / 3.63) | 198.08 | 36 / 99 | 49.0 | 3.89 | 1235 / 1708 |
| `p5_bgal_pair2_g3c2x6_k1` | bgal | GPU 3 × 6 + CPU 2 × 6 | 1 | plain | 5 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 84, GPU→GPU 126 | 500 GPU, 50 × nthr CPU / 328; 1.0 GiB | 1.63 (1.37 / 4.99) | 243.33 | 42 / 106 | 48.2 | 3.98 | 1610 / 2044 |
| `p5_bgal_pair2_homo` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 108 | 500 GPU / 497; 1.0 GiB | 1.40 (1.38 / 3.54) | 206.95 | 36 / 103 | 48.8 | 3.89 | 1273 / 1796 |
| `p5_bgal_pair3_g3c2x6_k1` | bgal | GPU 3 × 6 + CPU 2 × 6 | 1 | plain | 5 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 82, GPU→GPU 123 | 500 GPU, 50 × nthr CPU / 324; 1.0 GiB | 1.59 (1.40 / 5.17) | 241.29 | 41 / 106 | 47.5 | 3.89 | 1581 / 2026 |
| `p5_bgal_pair3_homo` | bgal | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 108 | 500 GPU / 497; 1.0 GiB | 1.42 (1.31 / 3.71) | 207.53 | 36 / 103 | 49.3 | 3.89 | 1271 / 1796 |
| `p5_bgal10_control_g5x6_k3` | bgal10 | GPU 5 × 6 | 3 | plain | 15 | GPU lanes `auto` / GPU→GPU 585 | 500 GPU / 500; 1.0 GiB | 8.66 (4.51 / 23.24) | 953.51 | 39 / 96 | 71.7 | 2.55 | 8182 / 12931 |
| `p5_bgal10_g2c3x6_k1` | bgal10 | GPU 2 × 6 + CPU 3 × 6 | 1 | plain | 5 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 117, GPU→GPU 78 | 500 GPU, 50 × nthr CPU / 500; 1.0 GiB | 9.71 (4.83 / 34.30) | 1145.93 | 39 / 96 | 49.9 | 2.55 | 10519 / 15747 |
| `p5_bgal10_g2c3x6_k3` | bgal10 | GPU 2 × 6 + CPU 3 × 6 | 3 | plain | 15 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 318, GPU→GPU 267 | 500 GPU, 50 × nthr CPU / 500; 1.0 GiB | 11.08 (5.87 / 35.35) | 1233.81 | 39 / 96 | 45.5 | 2.55 | 10867 / 15556 |
| `p5_bgal10_g2c4x5_k1` | bgal10 | GPU 2 × 5 + CPU 4 × 5 | 1 | plain | 6 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 156, GPU→GPU 78 | 500 GPU, 50 × nthr CPU / 499; 1.0 GiB | 10.28 (4.88 / 33.59) | 1145.76 | 39 / 96 | 49.1 | 2.55 | 10555 / 15810 |
| `p5_bgal10_g2c4x5_k3` | bgal10 | GPU 2 × 5 + CPU 4 × 5 | 3 | plain | 18 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 415, GPU→GPU 269 | 500 GPU, 50 × nthr CPU / 437; 1.0 GiB | 11.06 (5.93 / 35.66) | 1238.02 | 38 / 95 | 46.7 | 2.55 | 11195 / 16315 |
| `p5_bgal10_g3c2x6_k1` | bgal10 | GPU 3 × 6 + CPU 2 × 6 | 1 | plain | 5 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 78, GPU→GPU 117 | 500 GPU, 50 × nthr CPU / 500; 1.0 GiB | 9.63 (4.62 / 33.27) | 1112.05 | 39 / 96 | 57.8 | 2.55 | 9996 / 13281 |
| `p5_bgal10_g3c2x6_k3` | bgal10 | GPU 3 × 6 + CPU 2 × 6 | 3 | plain | 15 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 203, GPU→GPU 382 | 500 GPU, 50 × nthr CPU / 500; 1.0 GiB | 10.92 (5.65 / 29.11) | 1142.02 | 39 / 96 | 49.1 | 2.55 | 10171 / 14141 |
| `p5_bgal10_g4c2x5_k1` | bgal10 | GPU 4 × 5 + CPU 2 × 5 | 1 | plain | 6 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 78, GPU→GPU 156 | 500 GPU, 50 × nthr CPU / 500; 1.0 GiB | 10.02 (4.66 / 32.02) | 1100.89 | 39 / 96 | 64.4 | 2.55 | 9772 / 13095 |
| `p5_bgal10_g4c2x5_k3` | bgal10 | GPU 4 × 5 + CPU 2 × 5 | 3 | plain | 18 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 202, GPU→GPU 482 | 500 GPU, 50 × nthr CPU / 442; 1.0 GiB | 10.78 (5.72 / 29.05) | 1145.48 | 38 / 95 | 56.5 | 2.55 | 10111 / 13931 |
| `p5_bgal10_pair1_g3c2x6_k3` | bgal10 | GPU 3 × 6 + CPU 2 × 6 | 3 | plain | 15 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 203, GPU→GPU 382 | 500 GPU, 50 × nthr CPU / 500; 1.0 GiB | 11.04 (5.64 / 29.68) | 1143.21 | 39 / 96 | 52.2 | 2.55 | 10162 / 14166 |
| `p5_bgal10_pair1_homo` | bgal10 | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 120 | 500 GPU / 500; 1.0 GiB | 7.46 (3.57 / 22.11) | 869.14 | 40 / 97 | 65.0 | 2.55 | 7587 / 12001 |
| `p5_bgal10_pair2_homo` | bgal10 | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 120 | 500 GPU / 500; 1.0 GiB | 7.53 (3.57 / 21.39) | 865.27 | 40 / 97 | 71.0 | 2.55 | 7549 / 11945 |
| `p5_bgal10_pair3_g3c2x6_k3` | bgal10 | GPU 3 × 6 + CPU 2 × 6 | 3 | plain | 15 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 200, GPU→GPU 385 | 500 GPU, 50 × nthr CPU / 500; 1.0 GiB | 10.96 (5.64 / 29.83) | 1148.08 | 39 / 96 | 52.3 | 2.55 | 10218 / 14234 |
| `p5_bgal10_pair3_homo` | bgal10 | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 120 | 500 GPU / 500; 1.0 GiB | 7.53 (3.58 / 21.38) | 866.65 | 40 / 97 | 71.1 | 2.55 | 7549 / 11997 |
| `p5_strep_control_g6x5_k3` | strep | GPU 6 × 5 | 3 | plain | 18 | GPU lanes `auto` / GPU→GPU 558 | 500 GPU / 305; 1.0 GiB | 3.91 (3.48 / 10.33) | 309.52 | 31 / 87 | 47.8 | 3.12 | 2397 / 3282 |
| `p5_strep_g2c3x6_k1` | strep | GPU 2 × 6 + CPU 3 × 6 | 1 | plain | 5 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 93, GPU→GPU 62 | 500 GPU, 50 × nthr CPU / 500; 1.0 GiB | 5.04 (3.40 / 16.13) | 342.28 | 31 / 87 | 38.8 | 3.05 | 2989 / 3990 |
| `p5_strep_g2c3x6_k3` | strep | GPU 2 × 6 + CPU 3 × 6 | 3 | plain | 15 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 357, GPU→GPU 303 | 500 GPU, 50 × nthr CPU / 376; 1.0 GiB | 4.42 (3.98 / 15.15) | 436.75 | 44 / 100 | 35.1 | 3.12 | 3561 / 4639 |
| `p5_strep_g2c4x5_k1` | strep | GPU 2 × 5 + CPU 4 × 5 | 1 | plain | 6 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 124, GPU→GPU 62 | 500 GPU, 50 × nthr CPU / 439; 1.0 GiB | 5.31 (3.31 / 14.72) | 339.15 | 31 / 87 | 39.6 | 3.12 | 2957 / 4205 |
| `p5_strep_g2c4x5_k3` | strep | GPU 2 × 5 + CPU 4 × 5 | 3 | plain | 18 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 332, GPU→GPU 226 | 500 GPU, 50 × nthr CPU / 301; 1.0 GiB | 5.69 (4.05 / 15.80) | 397.29 | 31 / 89 | 36.7 | 3.12 | 3354 / 4431 |
| `p5_strep_g3c2x6_k1` | strep | GPU 3 × 6 + CPU 2 × 6 | 1 | plain | 5 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 88, GPU→GPU 132 | 500 GPU, 50 × nthr CPU / 500; 1.0 GiB | 3.64 (3.29 / 14.39) | 378.27 | 44 / 102 | 43.0 | 3.12 | 3176 / 3971 |
| `p5_strep_g3c2x6_k3` | strep | GPU 3 × 6 + CPU 2 × 6 | 3 | plain | 15 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 226, GPU→GPU 419 | 500 GPU, 50 × nthr CPU / 376; 1.0 GiB | 4.32 (3.97 / 12.22) | 396.27 | 43 / 100 | 39.6 | 3.12 | 3267 / 4064 |
| `p5_strep_g4c2x5_k1` | strep | GPU 4 × 5 + CPU 2 × 5 | 1 | plain | 6 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 62, GPU→GPU 124 | 500 GPU, 50 × nthr CPU / 439; 1.0 GiB | 5.11 (3.23 / 13.63) | 328.79 | 31 / 89 | 44.9 | 3.12 | 2719 / 3398 |
| `p5_strep_g4c2x5_k3` | strep | GPU 4 × 5 + CPU 2 × 5 | 3 | plain | 18 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 153, GPU→GPU 405 | 500 GPU, 50 × nthr CPU / 305; 1.0 GiB | 4.71 (3.94 / 12.21) | 352.82 | 31 / 89 | 42.1 | 3.12 | 2931 / 3684 |
| `p5_strep_homo_bug1` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.24 (2.73 / 10.22) | 288.30 | 31 / 89 | 54.5 | 3.12 | 2393 / 4106 |
| `p5_strep_homo_bug2` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.04 (2.81 / 8.96) | 245.65 | 31 / 87 | 47.2 | 3.12 | 1902 / 3072 |
| `p5_strep_homo_bug3` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.13 (2.82 / 9.19) | 259.40 | 31 / 90 | 48.2 | 3.12 | 1958 / 3200 |
| `p5_strep_homo_bug4` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.01 (2.72 / 9.20) | 253.86 | 31 / 89 | 46.9 | 3.12 | 1953 / 3200 |
| `p5_strep_homo_bug5` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.03 (2.73 / 9.13) | 254.26 | 31 / 89 | 48.4 | 3.05 | 1938 / 3204 |
| `p5_strep_homo_bug6` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.14 (2.81 / 8.98) | 245.72 | 31 / 87 | 47.8 | 3.05 | 1888 / 3087 |
| `p5_strep_homo_bug7` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.02 (2.76 / 9.07) | 244.07 | 31 / 87 | 47.6 | 3.05 | 1874 / 3057 |
| `p5_strep_pair1_g4c2x5_k3` | strep | GPU 4 × 5 + CPU 2 × 5 | 3 | plain | 18 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 152, GPU→GPU 406 | 500 GPU, 50 × nthr CPU / 305; 1.0 GiB | 4.50 (3.96 / 12.74) | 362.22 | 31 / 90 | 44.4 | 3.12 | 3007 / 3771 |
| `p5_strep_pair1_homo` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.11 (2.71 / 8.95) | 247.30 | 31 / 89 | 46.7 | 3.12 | 1930 / 3071 |
| `p5_strep_pair2_g4c2x5_k3` | strep | GPU 4 × 5 + CPU 2 × 5 | 3 | plain | 18 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 155, GPU→GPU 403 | 500 GPU, 50 × nthr CPU / 305; 1.0 GiB | 4.82 (3.95 / 12.11) | 355.80 | 31 / 89 | 43.5 | 3.05 | 2946 / 3744 |
| `p5_strep_pair2_homo` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 87 | 500 GPU / 427; 1.0 GiB | 2.91 (2.71 / 9.87) | 235.81 | 29 / 87 | 46.8 | 3.12 | 1806 / 2946 |
| `p5_strep_pair3_g4c2x5_k3` | strep | GPU 4 × 5 + CPU 2 × 5 | 3 | plain | 18 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 153, GPU→GPU 405 | 500 GPU, 50 × nthr CPU / 305; 1.0 GiB | 4.76 (3.93 / 12.14) | 357.61 | 31 / 89 | 44.0 | 3.12 | 2979 / 3760 |
| `p5_strep_pair3_homo` | strep | GPU 3 × 10 | 1 | plain | 3 | GPU lanes `auto` / GPU→GPU 93 | 500 GPU / 427; 1.0 GiB | 3.16 (2.71 / 8.95) | 244.24 | 31 / 87 | 47.1 | 3.12 | 1899 / 3054 |
| `p5_bgal10_pair2_g3c2x6_k3_rerun` | bgal10 | GPU 3 × 6 + CPU 2 × 6 | 3 | plain | 15 | GPU lanes `auto`, CPU lanes `no` / CPU→CPU 202, GPU→GPU 383 | 500 GPU, 50 × nthr CPU / 500; 1.0 GiB | 10.97 (5.63 / 29.69) | 1142.47 | 39 / 96 | 53.2 | 2.55 | 10170 / 14156 |

