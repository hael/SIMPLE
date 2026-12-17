# Resident lanes as the local backend: report of the run of Phases 0-5

Run `local_backend_resident`, 2026-12-15, unattended on fwl-c143206 (Linux 4.18 el8, 2 x Xeon Platinum 8268, 96
CPUs on two NUMA nodes, 251 GiB, one RTX PRO 5000 Blackwell 48 GB, driver 580.105.08, CUDA 13.0, MPS not running;
gfortran 15.2.0). Base: master `21de7e53d` (its code is `f9b1cf616`'s). Plan:
[local_backend_resident.md](local_backend_resident.md); its Progress section holds the detail of each phase and
every decision. Run directory `~/agent_runs/local_backend_resident` (R below). Items tagged [L] and [G] ran; the
[M] items and Phase 6 did not (section 6). Nothing is committed; the whole change is the working tree.

## 1. What was learned

- **Every client with a fixture reproduces its script-path products byte for byte on resident lanes, without a
  per-job fix.** At one thread per role with a fixed seed, all 16 workers with a fixture on this host (refine3D,
  refine2D, make_cavgs, the reconstruction service, cls_expansion, flex_pca, fractionate_model, preprocess,
  motion_correct, ctf_estimate, gen_pspecs_and_thumbs, pick, extract, reextract, prune_project, scale_project; 688
  files over the 16 identity sets) and the class student's four byte gates equal the base's local scripts, first
  on `qsys_name=local_resident` (Phase 3) and again through `qsys_name=local` after the switch (Phase 4). No worker
  carried state from one part into the next that changed a product. No resident part left a part script, job
  record, exit-code file, sentinel or allocation record file.
- **GPU lanes compute what fresh GPU processes compute and give their device memory back.** The 6vxx `solve3D`
  from its 2D stage (three parts on two units of eight threads, `mlx=yes`) ends at the same resolution, corrected
  FSC=0.143 at shell 54 (4.62 Å), on local scripts (two controls), on two GPU lanes, and on the planner's table of
  GPU lanes beside CPU lanes (`nparts=0`, 7 GPU and 5 CPU lanes of 5 threads). Every part that used the GPU ended
  with 0 bytes active and 0 cached in the library after the lane's release; the 1 353 part passes on CPU lanes or
  without a GPU route made no GPU library call (`GPU library calls (look and pass)` 0). On PfCRT the same: the
  1 470 GPU parts of the two G runs ended at 0 bytes active and cached, and no part of the CPU arm F looked.
- **A lane pays the GPU start-up once per pool, a script part every time.** On PfCRT a GPU part on scripts looks
  at the GPU for about 1 s and starts the device in about 0.2 s (756-837 s summed a run); on lanes the look and
  the start come once per lane and pool (75-76 s summed). A `solve3D` stage is a run of its own and starts its
  own pool.
- **A kernel cache that others can write costs every process its kernels.** MLX refuses such a cache and each
  process then compiles its kernels (up to 10 s here). The `mlx_kernels` directories this run made for its frozen
  installs were group-writable (umask 007), so the 6vxx GPU controls compiled in every part, and their walls
  (1 130 and 1 109 s against 353 s on two lanes, which compile once per lane and stage) are not comparable.
  Results were unaffected. `info_machine` reports the refusal; the PfCRT runs used private caches.
- **On PfCRT resident lanes are as fast as scripts, not faster.** Ten parts of eight threads (`nparts=10 nthr=8`),
  the arms alternated on an idle machine: CPU, lanes 2 470.7 and 2 465.2 s against scripts 2 481.9 and 2 367.0 s
  (+1.8 %, inside twice the scripts' spread of 114.9 s); GPU (`mlx=yes`), 2 071.7 and 1 881.2 s against 1 784.1 and
  1 974.1 s (+5.2 %, inside twice 190.0 s). Both gates pass. The runs' iterations vary (104-118 at eight
  threads), which makes most of the spread.
- **The lanes' fixed blocks of CPUs leave eight of ten lanes on shared physical cores.** This host numbers the
  hyperthread siblings of CPUs 0-47 as 48-95, so consecutive blocks of eight from CPU 0 (decision 4) put lanes 7-10
  on the siblings of lanes 1-4. Those eight lanes take 9.4-10.6 ms a particle, the two lanes whose siblings are
  idle (CPUs 32-47) 6.6-6.7 ms, and every pass waits for the slow ones: about 700 s of summed tail a run. Started
  unmasked (a diagnostic arm, U, by a `taskset` shim, no code change), all ten lanes take 9.1-9.2 ms and the tail
  falls to 114-124 s. Per iteration, scripts took 22.76-23.20 s, masked lanes 23.31-23.70 s, unmasked lanes
  22.03-22.82 s: residency alone gains about 2.4 % here and the masks cost about 5 %. The unmasked walls (2 357.4,
  2 510.0 s) equal the scripts' within the spread. Scripts' parts are not masked, so the scheduler balances them.
- **The master does not keep a core.** The base's lanes (blocks from CPU 1, the master on CPU 0) took 2 772.8 and
  2 494.8 s, slower than the final layout (blocks from CPU 0, the master unmasked) in both rounds; the rule asked
  for faster by more than twice its spread (278.0 s). The final layout stands (decision 7).
- **On the GPU, lanes trade the per-part look for device contention.** On scripts every GPU part spends about 1 s
  looking at the GPU (629-709 s summed a run); on lanes that is paid once per lane and pool (57-58 s). But the
  median device wait of a part doubles, 0.61-0.69 s to 1.43-1.44 s (sums 895-931 s to 1 681-1 807 s): ten
  processes keep their GPU contexts and, without MPS, start their device work together, where the scripts'
  start-ups staggered them. The cause is an inference from these records, not tested.

## 2. What changed, phase by phase

33 files against the base: 23 Fortran sources (560 lines added, 509 deleted), one check script, five living
documents (three policies, the resources skill, one `docs/` guide) and four notes (the
plan's Progress, this report, the index line, the predecessor's banner).

- **Phase 0** (measurement): no source change. Frozen base install and sources, client table, identity sets,
  cluster script captures, stream smoke on `local_worker` (its workers do not start).
- **Phase 1** (7 files): lanes carry a kind (`gpu`, `cpu`, blank) and a route (`mlx=no` on a CPU lane); after its
  part a lane that looked at the GPU synchronises, gives the library's cache back and reports active and cached
  bytes in DONE (`release_gpu_cache`); one that never looked makes no library call and reports -1.
- **Phase 2** (9 files, 4 also in Phase 1): the JOB frame carries the part's allocation record as text; the lane
  table builds the command line's even layout (`new_even`) and is the one placement of a pool; the refusal of
  `nparts=0` on lanes and `resident_lane_cores` are gone.
- **Phase 3** (6 files, 3 also in Phase 2): `qsys_env` starts the pool at its first scheduling on the local base and ends it in
  `kill`; four client callers that never ended their environment now do.
- **Phase 4** (20 files: 14 Fortran sources, the check, five documents): `qsys_name=local` runs parts on lanes; `local_resident`, the
  suffix logic, the queue request, the script path's lane claim and the `pin` lines go, with the lane table's and
  the record's members that lost their callers; `local_worker` is refused; the queue choices, two policies, the
  resources skill and one `docs/` guide follow; `cli_chain.py` keeps retired values out.
- **Phase 5** (3 documents and this report): no source change; Progress, the index line and the predecessor's
  banner.

## 3. Decisions taken under delegation

All in Progress, with the phase entry that took them: D1-D5 (Phase 0), D6-D8 (Phase 1), D9-D12 (Phase 4),
D13-D19 (Phase 5).

| | Decision | Reason |
| --- | --- | --- |
| D1 | The base frozen as an install copy and a source archive | code work could go on before the base timing runs |
| D2 | CPU identity work first, then one idle session for every PfCRT run | no fixture run or build beside a timed run |
| D3 | refine3D fixture: the multistate labels route on a prepared start, six parts on two units | the predecessor's fixture, three iterations of `refine=prob` |
| D4 | `tseries` and `trajectory` not judged | no fixture runs them with two parts on this host |
| D5 | `scale_project` with `mkdir=yes` one directory down | with `mkdir=no` it writes into the fixture and fails on the base |
| D6 | "looked at the GPU" is a process-wide flag set by the look | a library inquiry would itself start the library in a CPU lane |
| D7 | GPU checks on the 6vxx `solve3D`, final FSC = corrected FSC=0.143 of `FINAL FSC CHECK`, memory allowance from the controls' records | minutes per run, against hours on PfCRT |
| D8 | The mixed check on the planner's table as it stands (`nparts=0`) | no setting gives one GPU and two CPU lanes without changing the out-of-bounds planner |
| D9 | The lane table's claim, release, holder, record files and the record's file reader deleted; `set_record_stem` kept | no caller left; the planner still calls `set_record_stem` |
| D10 | `qsys_local_base` kept as the one predicate (`== 'local'`) | its three callers need no edit |
| D11 | `persistent_worker_policy.md` changed in two places | both named `local_worker` |
| D12 | `flex_pca_blobs`'s path gate checks the parts' lane logs | it read exit-code files lanes do not write; a backend test, not a floor |
| D13 | Timing arms, spreads and comparisons | frozen before the base arms ran |
| D14 | A disturbed run: outside processes above one core in > 5 % of samples | a repeat rule needs a threshold |
| D15 | Idle check by process name, every user | bare-name programs carry no path in their command line |
| D16 | Final kernel cache seeded from the build's and the base warm-up's kernels | no kernel source differs; names carry the source hash |
| D17 | Note and report stay in `planned/` | Phase 6 is open |
| D18 | Outside load judged from the raw top logs (`tools/outside.py`) | the sampler's own count read top's `Swap` line as a process |
| D19 | A diagnostic arm U: the final install with the lanes unmasked by a `taskset` shim | B1 showed lanes on shared physical cores waiting; U separates residency from placement without a code change |

## 4. Deviations from the plan

- **Client callers edited in Phase 3 for lifetime, not for a state leak.** The table's row for the clients names a
  per-job state leak; none was found. Four callers (`simple_commanders_project_ptcl.f90` twice,
  `single_commanders_tseries.f90`, `single_commanders_trajectory.f90`) gained `qenv%kill` after their parts, so
  that their lanes end with the environment (decision 3), not at process exit.
- **Files changed in a phase their row does not name.** `simple_allocation_record.f90` (row: Phase 2) and
  `simple_strategy3D_matcher.f90` (1, 2) lost the file reader and its arguments in Phase 4;
  `simple_refine3D_strategy.f90` (2, 3) lost the queue request in Phase 4.
- **One sentence became two places** in `persistent_worker_policy.md` (D11).
- **The mixed GPU check** ran on the planner's 7 GPU and 5 CPU lanes, not one GPU lane with two CPU lanes (D8).
- **Expected effects that did not occur.** No client needed a per-job fix in its worker (Phase 3 expected state
  leaks); no lane's retained memory failed its allowance (0.6 MiB against 4.0 MiB); no lane outlived its master.
- **Runs that judge nothing, kept.** `runs/gpu/p2_w_n0_*_badkeys` passed `mlx=yes` with `nparts=0`, which the
  planner refuses (it caps with `ncpus` and `ngpus`); `runs/gpu/p2_w_int_nolanes` signalled the master between two
  stages, with no lane up. Both were repeated as planned.
- **GPU numbers read after the candidate ran.** The rule of D7 was in Progress before the Phase 1 candidate; the
  controls' numbers were read from their finished files after it.
- **The preprocess identity set** was built after its Phase 3 candidate had started (it reads only the base runs).
- **An edit to a harness script during its run** cut one record (Phase 1); chains run frozen copies since.
- **Phase 5 ran more than the plan names:** the diagnostic arm U (D19, judging nothing) and the MLX qualification
  on the final build. The registry's four entries ran at once, after a serial start was stopped.

## 5. Evidence against the baseline

| Gate | Base (Phase 0) | Final |
| --- | --- | --- |
| Release build | 0 warnings | 0 warnings |
| Debug build | built | 0 warnings |
| Fast gate (with `simple_check.py all`) | Release 15/15, Debug 15/15 | Release 15/15, Debug 15/15 |
| `unit_parallel` | 9/9, 720 assertions | 9/9 (qsys control 81, environment 76, resident 72, resource plan 256) |
| `forked_process`, foreground | 5/5, 213 (resident lanes 120) | 5/5 (local submission 8, resident lanes 120) |
| MLX qualification (`run_mlx_qualification.sh cuda build`) | PASS, 17 steps | PASS, the same 17 steps |
| Cluster scripts (normalised md5) | local 2ad9d8175105, slurm 601ef7eb4e11, slurm_worker a0975d2a909c | equal |
| `rg -w local_resident src production docs` | many | empty |
| Planted retired name | | `cli_chain` exit 1; removed, exit 0 |

Identity through `qsys_name=local` (Phase 4, files equal / identity set): refine3D 124/124, refine2D 28/28,
make_cavgs 6/6, rec3D_service 13/13, cls_expansion 41/41, flex_pca 66/66, fractionate_model 64/64, preprocess
97/97, motion_correct 81/81, ctf_estimate 33/33, gen_pspecs_and_thumbs 33/33, pick 33/33, extract 17/17, reextract
17/17, prune_project 18/18, scale_project 17/17; class student 4/4 byte gates. Same in Phase 3 on
`local_resident`. One lane against fresh processes (`suite=labels_lane_reset`, Phases 1 and 2): 37 checks pass;
retained memory 0.6 MiB after five repeats against 4.0 MiB.

GPU (6vxx `solve3D`, corrected FSC=0.143): controls 4.62 Å and 4.62 Å (range 4.62-4.62, width 0); two GPU lanes
4.62 Å; planned GPU and CPU lanes 4.62 Å; planned CPU lanes 4.62 Å; three parts, CPU lanes 4.62 Å. Active memory at
DONE: 0 bytes in every GPU part (allowance 0 over the controls' 303 records). CPU-lane parts with a GPU library
call: 0 of 1 353.

Whole runs and interruption (Phase 2 install): `solve3D` with `nparts=3` (GPU, CPU) and `nparts=0` (GPU beside
CPU, CPU only), 8 refine3D stages each, a pool per stage: exit 0, no lane alive 2 s after the master. SIGTERM 5 s
after the lanes of stage 2 were up: master 143, no lane alive at 1, 5 and 15 s.

Registry entries with workers (final build): `cont_refine3D_1jxy` passed (464 s), `flex_pca_blobs` passed (460 s),
`stream_preproc` passed (93 s), `stream_chains` passed (954 s).

Timing on PfCRT (decision 11's command, `nparts=10 nthr=8`; A base scripts, B base `local_resident` with the
master's core, C base scripts `mlx=yes`, F final lanes, G final lanes `mlx=yes`, U final lanes unmasked, diagnostic;
`R/timing/<run>/`; no run disturbed):

| Run | Wall (s) | Iterations | s per iteration | Master wait (s) | Lane busy (mean) | Tail (s) | GPU look, device (s) | Device wait (s) | Final (Å) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| base_A1 | 2481.9 | 107 | 23.20 | 1842 |  |  |  |  | 3.79 |
| base_B1 | 2772.8 | 111 | 24.98 | 2070 | 0.905 | 757 |  |  | 3.88 |
| base_C1 | 1784.1 | 106 | 16.83 | 1414 |  |  | 629, 127 | 895 | 3.88 |
| base_A2 | 2367.0 | 104 | 22.76 | 1758 |  |  |  |  | 3.79 |
| base_B2 | 2494.8 | 106 | 23.54 | 1891 | 0.906 | 692 |  |  | 3.83 |
| base_C2 | 1974.1 | 115 | 17.17 | 1558 |  |  | 709, 128 | 931 | 3.79 |
| final_F1 | 2470.7 | 106 | 23.31 | 1884 | 0.911 | 699 |  |  | 3.83 |
| final_G1 | 2071.7 | 118 | 17.56 | 1645 | 0.930 | 368 | 57, 18 | 1807 | 3.74 |
| final_U1 | 2357.4 | 107 | 22.03 | 1714 | 0.963 | 114 |  |  | 3.74 |
| final_F2 | 2465.2 | 104 | 23.70 | 1872 | 0.903 | 708 |  |  | 3.79 |
| final_G2 | 1881.2 | 109 | 17.26 | 1503 | 0.926 | 344 | 58, 18 | 1681 | 3.83 |
| final_U2 | 2510.0 | 110 | 22.82 | 1814 | 0.971 | 124 |  |  | 3.83 |

Spreads frozen from the base runs before the final session: A 114.9 s, B 278.0 s, C 190.0 s. CPU gate: mean(F)
2 468.0 s - mean(A) 2 424.5 s = +43.5 s <= 229.8 s, pass. GPU gate: mean(G) 1 976.5 s - mean(C) 1 879.1 s = +97.4 s
<= 380.0 s, pass. Master's core: B was slower than F in both rounds; the final layout stands.

## 6. Left open for the maintainer

Reported, not gated:
- The timing table above: walls, the master's wait, GPU start-up (the look at the GPU and the device, first and
  later), device wait, lane busy fraction and tail. The device wait doubling on GPU lanes has no tested cause.
- Decided after the run (2026-12-16, maintainer, decision 12): every lane starts unmasked and the operating
  system spreads its threads; the lane table and the allocation record carry no cores. Decision 4's consecutive
  blocks cost what residency gains at `nparts=10 nthr=8` on this host (section 8).

Data-dependent:
- `tseries` and `trajectory` are not judged (D4): no fixture on this host runs them with two or more parts.
- bgal and strep are not on this host; PfCRT stood in (decision 11).

Code left as it stands:
- Done after the run (2026-12-16, maintainer): `qsys_lanes%set_record_stem` and its `stem` component deleted
  with the planner's call, `allocation_stem` and `fill_lanes`'s iteration argument (nothing read the stem since
  the record files went, D9); `mixed_cpu_gpu_parts.md` names `qsys_name=local` in place of
  `qsys_name=local_resident`.
- `suite=labels_lane_reset` compares one lane against fresh processes from a frozen pass's part scripts; a local
  run writes none since the switch, so a new frozen pass can only come from `script=yes` or an older build.

Follow-up runs (not run on this launch):
- [M] Phase 0's builds and controls on macOS, Phase 1's process cases and the guarded places of the C block
  (`src/fileio/simple_posix.c`, `simple_syslib.f90`), then the gates of Phases 1-4 on the final code (Phase 6).
  Command lines, from the checkout's root on the Mac:

  ```shell
  ./compile_clean.sh                               # Release, fast gate included
  ./compile_debug.sh                               # Debug in its own build directory, fast gate included
  scripts/run_mlx_qualification.sh metal build     # [G] on the M5
  build/bin/simple_test_exec test=unit_parallel
  build/bin/simple_test_exec test=forked_process   # in the foreground
  # refine3D identity, at one thread, base install against final, on a fresh copy of the prepared start:
  OMP_THREAD_LIMIT=1 SIMPLE_SEED=20261215 simple_test_exec test=multistate_workflows suite=labels_public \
      dir=<prepared start> nparts=6 ncunits=2 maxits=3 nthr=1
  ```

  The harness of this launch (`R/tools/`: `fixtures.sh` with every client's command, `runfix.sh`, `snapcmp.py`,
  `judge_all.sh`, `gpu_run.sh` for the GPU checks, `timed_run.sh` and the session scripts) runs the rest; copy it
  over and set its paths. The Mac's real-data set is bgal (and strep), as the plan says.

## 7. Commit message

```text
Resident lanes as the local backend

qsys_name=local now runs every distributed part on resident lanes: one
process per lane lives through a run, receives its parts over a pipe
with the part's allocation in the JOB frame, and leaves no part script,
job record, exit-code file, sentinel or allocation record file. qsys_env
starts the pool at its first scheduling on the local base and ends it in
kill; the lane table is the one placement, from the resource plan under
nparts=0 or the command line's even layout otherwise. GPU lanes hand the
library's cache back after each part and CPU lanes never call the GPU
library.

No lane is pinned: lanes start unmasked and the operating system spreads
their threads. On a 2 x 24-core host that numbers hyperthread siblings
after all physical cores, consecutive CPU blocks put eight of ten lanes
on shared cores and every pass waited for them; unmasked lanes measured
fastest at 10 lanes x 8 threads and equal at 10 x 4. The lane table and
the allocation record carry no cores, the lane launch no taskset, and a
log line names OMP_PROC_BIND, OMP_PLACES or GOMP_CPU_AFFINITY when they
would bind every lane to the same first CPUs.

local_resident, the queue request, the script path's lane claim and the
local part script's taskset lines are gone; local_worker is refused with
a message naming local; script=yes and the cluster bases write the same
scripts as before. cli_chain keeps retired queue names out of src,
production and docs. The lane table's unused record stem
(set_record_stem, allocation_stem) is removed.

At one thread every client with a fixture reproduces its script-path
products byte for byte through qsys_name=local.

Plan and report: doc/implementation_notes/planned/local_backend_resident.md
and local_backend_resident_report.md; Phase 6 (macOS) is still open.
```

## 8. Placement follow-up

A follow-up session on 2026-12-16 (this host, the frozen final install, no code change) measured the two lane
placements section 6 names, on PfCRT; its report, with the table of every run, the lanes' ms per particle and the
decisions taken under delegation, is `~/agent_runs/local_backend_placement/report.md`.

- Lanes on whole physical cores with their siblings (option 1) at `nparts=10 nthr=8` are slower than unmasked
  lanes (option 2 at this layout): 23.40 against 22.62 s per iteration (+3.5 %, noise 0.32 s); at a common stage
  mix +6.0 %, and equal to decision 4's blocks. They remove the blocks' tail but use 40 of the 48 physical cores.
- At `nparts=10 nthr=4`, where the blocks already give each lane its own physical cores, pinning equals unmasked
  lanes: 27.52 against 26.61 s per iteration (+3.4 %, noise 2.08 s; +1.0 % at a common stage mix). The blocks
  fill socket 0 first (six lanes against four), and its lanes run about 8 % slower a particle.
- A run's iterations per stage vary, and seconds per iteration carry that mix: the two pinned `nthr=4` runs
  differ by 2.1 s per iteration but agree within about 5 % stage by stage. The follow-up reports the times at a
  common stage mix beside its frozen judgments.
- The follow-up's report recommends option 2 as its own reading; the choice changes decision 4 and stays the
  maintainer's.
- Decided (2026-12-16, maintainer): lanes start unmasked at every layout (decision 12), the layout measured
  fastest at 10 x 8 and equal at 10 x 4.
