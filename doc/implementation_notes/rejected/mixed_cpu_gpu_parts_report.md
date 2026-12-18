# Mixed CPU and GPU lanes: the M5 Ultra's measurement block, review report

Put into the tree on 2026-12-17, when the plan was rejected; the text below is the run's, unchanged.

Run `mixed_m5`, 2026-12-14 to 2026-12-15, unattended on the maintainer's Mac (Apple M5 Ultra: 10 Super and 20
Performance cores, 96 GiB unified memory, one Metal GPU), base `130961d73`, mlx-fortran `2b19d74`. It carried out the
plan's [measurement block](mixed_cpu_gpu_parts.md) (Phases 0, 2 and 5) under the maintainer's rulings R1–R8 of
2026-12-14. No production code changed. The measurement ran on a scratch patch, and the diff holds only the plan's text
and the M5 report [`mixed_cpu_gpu_parts/m5_block.md`](mixed_cpu_gpu_parts/m5_block.md), which carries every run's row,
the numbers and the evidence's paths. Paths below are under `~/agent_runs/mixed_m5/`.

## The answer

On the M5 the fastest layout measured is homogeneous: three GPU lanes of 10 threads (GPU 3 × 10). No mixed layout
beats it. In three alternating pairs the best mix of each set was slower:

| Set | Best mix | Dense median | Stages 4 + 5 |
| --- | --- | ---: | ---: |
| bgal | 3 GPU + 2 CPU lanes of 6, K = 1 | 12 % slower | 31 % slower |
| strep | 4 GPU + 2 CPU lanes of 5, K = 3 | 51 % slower | 38 % slower |
| bgal10 (bgal × 10) | 3 GPU + 2 CPU lanes of 6, K = 3 | 46 % slower | 42 % slower |

Decision 9's screen fails on every set. The maintainer's expected optimum, the even split of 3 GPU + 3 CPU lanes of 5,
is 2–11 % slower than its best neighbour and 33–46 % slower than GPU 3 × 10. The GPU's rate grows to 30 host threads,
mostly with the number of lanes. A thread feeding a GPU lane matches 16–31 particles a second in the heaviest dense
stage, a CPU thread 11–12. Decision 6's rule, applied to those rates measured apart, gives the GPU 15 threads and the
CPU lanes the rest, but that layout loses when run. With equal parts on lanes of unequal speed the GPU lanes wait
27–44 % of each round (K = 1), and more parts a lane (K = 3) pay a process start-up each. The raw reconstruction hand-off
does not limit K (0.6–2.4 % of a dense iteration), so Phase 4 is not called for.

For the code phases, from the M5 alone:
- The plan's two-kind layout gains nothing here at today's transport and with equal parts.
- The one-kind plan with GPU 3 × 10 is the M5's best.
- Whether the resident lanes, with no per-part start-up and so a finer K, can turn the CPU cores into a gain is
  measured on them, not here.

The M2 Ultra's and the Blackwell's blocks run on their own machines.

## What changed, phase by phase

| Phase | Diff | What |
| --- | --- | --- |
| 0, baseline | `review/phase_0.diff` | the M5 report created; Progress; the block's rulings (scope, team sizes) in section 8 |
| 2, homogeneous layouts | `review/phase_2.diff` | rulings R4–R8 recorded in decisions 7 and 8 and section 8; the report's patch, first look, tenfold re-check and Phase 2 sections; Progress |
| 5, mixed layouts | `review/phase_5.diff` | the report's Phase 5 section and verdict; Progress; this report |

Outside the repository, kept for the code phases and the other machines:

- **The scratch patch:** `scratch/keep/mixed.patch` (595 lines against `src/` of the base; sha256 in
  `mixed.patch.sha256`). It types the local controller's slots from a layout file `mixed_lanes.txt` in the run folder
  (GPU lanes first; `mlx=auto` and a batch of 500 on a GPU lane, `mlx=no` on a CPU lane). It also divides the GPU's
  share by the GPU lanes, and writes the balance line, the lane kind and rate in BENCH, and coverage records. Without the
  file it behaves as the base. It is built in `scratch/keep/build_mixed`.
- **The tools** (`scratch/keep/tools/`): `run_real.sh` (one `solve3D` with the load, `time -l` and busy core-seconds),
  `corebusy.c` (busy time per core kind from `host_processor_info`), `check_coverage.py` (and `doctor_coverage.sh`
  showing it fail), and the tables `block_table.py`, `stage_rates.py`, `p5_rank.py` and `report_rows.py`.
- **The tenfold set:** `scratch/keep/bgal10/`, bgal's particles ten times, with its README.

## Decisions taken under delegation

Each is recorded where it was taken: the plan's Progress entries (Phases 0, 2 and 5) and the M5 report's sections.

1. **mlx-fortran** `2b19d74` from GitHub's main, not the local checkout's `f0c2ac2`, which lacks the kernel-cache calls
   the base requires since `f8ac36221`. It is the source SIMPLE's own configure fetches. (Phase 0; report, *The block*.)
2. **Strep's spread.** It read 0.0 % at the records' 0.01 s resolution, so the screen takes 0.66 % there (two record
   steps). It became moot: from Phase 2 on the block's spreads are the first look's (3.5, 4.0 and 2.7 %). (Phase 0.)
3. **Busy time per core kind** from a C tool, `scratch/keep/tools/corebusy.c`. It maps processors to kinds through the
   device tree's cluster type, checked against `hw.perflevel<i>`, and was validated on a known load. (Phase 0.)
4. **The patch's shape.** The layout file is `mixed_lanes.txt` in the run folder. The script is rewritten at submission
   with the lane's `nthr` and `mlx` (`auto` on a GPU lane). A lane record goes to each part, and the master and the
   parts write coverage records. (Phase 2.)
5. **Masters.** The master keeps the GPU in CPU-lane and mixed layouts (`mlx=yes`, the run's GPU cap of one), and the
   master's `nthr` is the lanes' team. (Phase 2.)
6. **All Phase 2 layouts at K = 1**, one part a lane, as `resources_a` measured them. (Phase 2.)
7. **Ranking per dense stage** (stages 4 and 5) beside the plan's whole-run dense median. That median varies with
   stage 3's plateau exit (4 to 17 iterations), and a stage 5 iteration costs five times a stage 4 one. (Phase 2;
   report, Phase 2.)
8. **The best layouts' repeats:** GPU 3 × 10 on both sets, CPU-lane 3 × 10 on bgal and 15 × 2 on strep. (Phase 2.)
9. **The tenfold set built** by importing the one stack ten times with each row's CTF parameters, then the original
   selection applied ten times (`scratch/keep/bgal10/README.md`). (Phase 2, R8.)
10. **Phase 5's best mixes** by the stage 4 + 5 sum. The homogeneous side of the pairs is GPU 3 × 10 on every set. The
    matched control is the mix's lanes and part count with every lane GPU. (Phase 5.)
11. **Crashed runs rerun once** at the same seed and recorded: neither failure is among section 7's stop reasons, and
    both are outside the run's files. (Phases 2 and 5.)

## Deviations from the plan

- **Rulings R4–R8** (2026-12-14) changed the block while it ran. They dropped the one-thread GPU lane, named the even
  split, added the first look and the tenfold set, and cut Phase 5 to K = 1 and 3 without the end-game rule. Each is
  recorded in decisions 7 and 8 and in section 8's Phase 2 and 5 text.
- **The patch's GPU batch.** A GPU lane's batch of 500 also applies to its passes without a GPU form, which run on the
  CPU, where decision 5 keeps `50 × nthr`. The batch is chosen before the route is known. The dense pass is unaffected.
  It was found after timing had started, so it was kept to keep one block. A later patch should take the batch from
  the route.
- **The first pairs script** let the homogeneous run overwrite the mix's lane counts, so 14 runs meant as mixes and
  controls ran as GPU 3 × 10. They are kept as such and the pairs were rerun. bgal10's second pair ran its mix after the
  homogeneous run, because the mix's first run failed and was rerun.
- **Session restarts** killed the run's drivers twice (two runs lost and rerun).
- **Phase 2 used the master's GPU in CPU-lane layouts**, unlike Phase 0's (b): Phase 0 compares routes, Phase 2 the
  lanes under one GPU cap.

## Evidence against the baseline

All under `~/agent_runs/mixed_m5/scratch/keep/`:

- `runs/` holds every run's logs, BENCH records, memory records, busy core-seconds, balance and assignment records and
  coverage records. Bulky outputs were deleted after each table.
- `logs/` holds the gates, the drivers' logs and the tables (`p0_table.txt`, `p2_rows.md`, `p2_stage_<set>.txt`,
  `p5_rank_neighbours.md`, `p5_k_table.md`, `p5_pairs_bgal_strep.txt`, `p5_pairs_bgal10.txt`, `p5_handoff.md`), plus `first_look.md`.

The baseline is Phase 0 on the base build: GPU 3 × 10 at 1.41 s (bgal) and 3.05 s (strep) a dense iteration, the CPU
route at 2.13 and 3.96 s. The patched build ties it: Phase 0's layout without a layout file took 1.40 s, and GPU 3 × 10
lanes took 1.39–1.48 s over 13 runs on bgal and 2.91–3.24 s over 13 on strep. On both builds the fast gate passed 15 of 15,
and `unit_parallel` and `unit_pftc_align2D3D` passed. Every final FSC 0.143 of bgal and strep is within section 6's
bounds (3.89–4.03 Å and 3.05–3.27 Å). bgal10's FSC is not judged, because its particles sit in both halves.

## Open for the maintainer

- **Two intermittent faults in base code**, both in `prob_neigh` passes on lanes of 5 and 6 threads. Phase 2 had a
  segmentation fault (unsymbolised). Phase 5 had particle index 0 read from `self%pinds` inside the OpenMP region of
  `fill_tab_stoch_range` (`simple_eul_prob_tab_neigh.f90`), symbolised in the M5 report. Both reruns completed.
  Phase 0 used 10-thread parts only. This may be worth a look before teams under 10 become a default.
- **Whether to build the two-kind plan** (Phases 1, 3, 6 and 7). On the M5 the measurements say no gain at today's
  transport. The other machines' blocks and a K sweep on the resident lanes would decide it.
- **The patch's batch deviation** above, if the patch is reused on the M2 or the Blackwell.
- **The local mlx-fortran checkout** (`~/src/mlx-fortran`) is behind what the base requires (`4a9bd99` or later).
