# The compiled-kernel cache in SIMPLE's GPU routes

Status, 2026-12-14: delivered on CUDA (`f8ac36221`; Phases 0 to 3 exited on the Blackwell host at `6e93c10a2`;
[report](mlx_kernel_disk_cache_report.md)); Metal not run. Decision 2 ruled, then ruled again the same day (the
build folder, not the home directory). Base: `6a1fde02f` (the measurements were
taken at `6e93c10a2`, the same code). Supersedes: none. Depends on: mlx-fortran's
`doc/implementation_notes/planned/mlxf_kernel_disk_cache.md` (its Phases 0 to 3 exited, at `4a9bd99`; its Phase 4,
the Mac gate, has not run).

## 1. Why

A part is a new process each iteration, and on CUDA every process compiles the kernels of its GPU device again
before it works. Measured on the Blackwell host (RTX PRO 5000, CUDA 13.0) with streptavidin, `solve3D`,
`nsample=5000`, 3 parts of 10 threads, seed 1 (the Blackwell 2 record, runs `strep_s1_*`):

| Run | Wall s | Iterations (dense) | Dense iteration, median s | `GPU start-up, device`, dense part records, median s (range) | Look, median s | FSC 0.143 Å |
| --- | --- | --- | --- | --- | --- | --- |
| `mlx=yes`, a | 912.7 | 88 (31) | 16.35 | 8.54 (8.26 to 9.26) | 1.80 | 2.86 |
| `mlx=yes`, b | 934.0 | 90 (31) | 16.53 | 8.68 (8.23 to 9.27) | 1.82 | 2.86 |
| `mlx=no` | 818.7 | 100 (43) | 8.41 | | | 2.74 |
| `mlx=yes`, `ncunits=1` | 2346.0 | 88 (31) | 43.99 | 8.50 (8.27 to 9.33) | 1.66 | 2.74 |

The GPU route loses the run although it halves the slowest part's table fill (5.3 to 2.8 s at 1,000 references,
23.7 to 14.0 s at 2,500). The device step, summed over the slowest part, is 294 and 298 s of a run's 900 s of
iteration wall, and the look another 88 and 91 s. One process on the card at a time pays the same, so it is not
contention. mlx-fortran's plan makes MLX keep compiled kernels on disk; this plan makes SIMPLE's processes use
that cache.

### What the code check found (at the base)

- `GPU start-up, device (s)` times the dense device's construction and, in `load_refs`
  (`src/main/pftc/mlx/simple_pftc_device_mlx.f90`), the engines' kernels built and run once: two of the rows'
  engine (`sums_kernel`, `kernel`) and four of the joint in-plane screen's (`kcopies`, `kshared`, `ksums`,
  `kreduce`). The view device builds one kernel and its step takes 1.40 s; the dense device builds six and
  takes 8.5 s.
- The look (`gpu_usable` in `src/main/mlx/simple_gpu_device.f90`) compiles and runs a trial kernel
  (`simple_gpu_usable_probe`) in every process: part of its 1.8 s.
- The look is the first code of a process that speaks to the library, and the only host module that may
  (`simple_check.py mlx_seam`). `mlxf_build_description()` before it does not start the library.
- `mlx_backend_policy.md`, section 3: "SIMPLE sets no environment variable for MLX, in a job script or in the
  process"; section 8: "A part is a new process each iteration: every iteration pays the GPU's start-up (0.1 s a
  part on the M5)".
- `cmake/MLXF.cmake` follows mlx-fortran's main and pins nothing: the next configure builds the recipe-2 MLX
  into SIMPLE's own prefix. A prefix named by `MLXC_ROOT` is not rebuilt.
- A process knows its installation: `SIMPLE_PATH` in the environment (a distributed run requires it and takes
  it as the local installation, `simple_qsys_env`), and the constant `SIMPLE_PATH` compiled in from
  `CMAKE_INSTALL_PREFIX` (`cmake/GitVersion.h.in`), which is the build folder unless a prefix is given. The
  tests already keep a cache there (`<SIMPLE_PATH>/test_runs/fixture_cache`). SIMPLE writes nothing under a
  user's home directory.

## 2. Contract

- **Results.** Every GPU result is the same bytes with an empty and a filled cache; the CPU route is untouched.
- **Off state.** A build without MLX compiles and runs none of the new code. With MLX and no directory named
  (the look could not make one), the process runs as at the base and says why in its description.
- **A cache never stops a run.** Under `mlx=yes` and `mlx=auto` alike, a directory that cannot be made, is
  not private or cannot be written costs the compile and one line of the log.
- **The seam.** The look alone names the directory, through mlx-fortran's call; no host module, device file or
  script sets a variable of MLX's.
- **No new key and no SIMPLE environment variable.**

## 3. Decisions and rulings

1. (Hans, 2026-12-14: "There is already precedence for disk caching of kernels. JAX and ArrayFire both do it.")
   **SIMPLE's GPU routes use a disk cache of compiled kernels.**
2. (Hans, 2026-12-14: "I just spoke to Joe and he said it is not a good idea to do the caching in the home
   directory because on clusters we might not have access to it. We should put it in the SIMPLE build folder".
   This replaces the ruling of the same day for the user's cache directory.) **The directory is
   `<SIMPLE_PATH>/mlx_kernels`**, where `<SIMPLE_PATH>` is the environment's `SIMPLE_PATH` when it is set to an
   absolute path and the compiled-in installation directory otherwise: the build folder, unless SIMPLE was
   installed under another prefix. Every node that can start the program can reach it. The library makes it
   with mode 0700.
   - **A shared installation.** The library names a directory only for the user who owns it. On a build that
     several users run, the first user on a GPU owns the directory and has the cache; every other user, and
     every user of an installation they cannot write, runs as at the base, with the reason in the description.
     Such a user names a directory of their own with MLX's variable (decision 4). A directory per user under one
     the installer opens is not in this plan.
   - **A clean build** removes the directory with the build folder; the next run on a GPU fills it again.
   Considered and not taken:
   - the user's cache directory (`XDG_CACHE_HOME`, else `$HOME/.cache`): the first ruling; a home directory may
     not be reachable from a cluster's nodes;
   - the directory a program runs in: every program that looks at the GPU would leave a directory behind, and
     each run starts cold (8.5 s a new kernel shape);
   - a per-user directory under the temporary directory: local to a node and lost with the job;
   - no directory unless the user sets MLX's variable: nobody gains without setting it up.
3. **The look names it.** `probe` calls `mlx_set_kernel_cache_dir(dir, status)` before any other call of the
   library. A refusal (a `status` other than zero) leaves the process without a cache; the library's
   `mlx_last_error()` becomes the value of the description's new label `kernel cache` (else
   `mlx_kernel_cache_dir()`, the directory in effect).
4. **A user moves the cache with MLX's own `MLX_PTX_CACHE_DIR`**, which the library keeps when it is set (a
   node's local disk, a directory of their own beside a shared installation). There is no switch that turns the
   cache off; the base is the off state.
5. **The policy's sentence** becomes: SIMPLE sets no environment variable for MLX, in a job script or in the
   process; the look names the kernel cache's directory through the library.
6. **The bench record gains no line.** `GPU start-up, look at the GPU (s)` and `GPU start-up, device (s)` show
   the cache's effect; the description shows the directory.
7. **The tests keep to the build tree.** The fast gate and `scripts/run_mlx_qualification.sh` already give the
   test programs the build's `SIMPLE_PATH`, so their cache is the build's own. The qualification's new step
   names a scratch directory with MLX's variable, so that its first run meets an empty cache whatever the
   build's holds.
8. **The real-data read is two runs** of the `mlx=yes` control of section 1 on the Blackwell host, the first on
   an empty cache, the second on the cache the first left.

Defaults taken without a question: that "the SIMPLE build folder" is the installation a process runs from
(`SIMPLE_PATH`, the build folder of a default build); the environment's value before the compiled-in one; the
directory's name; the label's text; the name of the qualification step (`kernel-cache`).

## 4. Not in this plan

- A part that outlives an iteration (the work-claim variant of `mixed_cpu_gpu_parts.md`, a persistent GPU
  worker); it would also remove the look and the references' upload.
- A rule that prices start-up when `mlx=auto` chooses a route.
- The neighbourhood iterations with the view device. (As written before the run this line called their fill
  slower with the device, 2.06 s against 0.26 s a part. That compared two stages; see the correction at the end
  of Progress.)
- Eviction or a size limit; Metal; any kernel's source; the reconstruction and reprojection routes' own code
  (they gain from the look's call without an edit).
- `mixed_cpu_gpu_parts.md`: its CUDA measurements are taken after Phase 3 here, or repeated.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | none | the builds, the fast gate and the qualification pass on the base with the recipe-2 library |
| 1 | identical | the fast gate with and without MLX; `mlx_seam`; `test=gpu_route mlx=yes` with and without a usable directory |
| 2 | tests-only | the qualification's new step |
| 3 | measurement | the floor of section 6 on real data |

## 6. Acceptance

- **Identity.** `test=gpu_route mlx=yes` and `test=lib_polar_matching` pass on an empty cache and again on the
  cache it left, with the same assertion counts and, where a test prints digests, the same digests.
- **The floor, fixed here before any run.** In the warm run the dense part records'
  `GPU start-up, device (s)` have a median of at most 2.5 s. The base is measured (8.54 and 8.68 s); 2.5 s is
  guessed. Phase 0 may lower it from the warm-cache excess a kernel showed in mlx-fortran's Phase 3, never raise
  it.
- **The cold run** may be as slow as the base in the iterations that meet a kernel shape for the first time:
  reported with the number of entries written and their bytes.
- **Reported, not gated.** The look's seconds; the dense iteration's median; the whole wall against the
  `mlx=no` control's 818.7 s, with the expectation, written here before the run, that the warm run ends below
  it; the final FSC 0.143. Streptavidin's outcome is bimodal on both routes
  (`mlx_backend_policy.md`, section 6), so the resolution judges nothing here: a value outside the CPU route's
  range of that policy is reported for the maintainer.

## 7. Common rules and stop conditions

No new parameter. No floor, tolerance or assertion relaxed. A file outside the table gets its row before the
edit. Code comments are self-contained and cite no plan, decision or document. Runs on the Blackwell host use the
session shell of the Blackwell 2 record, a quiet machine and a recorded load; an install never goes over a
checkout with a production run.

Stop when: mlx-fortran's Phase 3 exit is not recorded; the prefix's `mlxf_deps.txt` does not read `recipe 2`;
a host module other than the look would have to name the library; a test passes only with a filled cache; the
floor fails; a result's bytes differ between an empty and a filled cache.

No ruling may waive the identity of results or the off state of a build without MLX.

## 8. Phases

- **Phase 0, baseline.** Release and Debug with `USE_MLX=ON` against the recipe-2 library, without `MLXC_ROOT`
  naming an older prefix; the fast gate; `scripts/run_mlx_qualification.sh cuda`; the machine recorded. The
  before-profile is section 1's table; its two `mlx=yes` runs are repeated only if a file of
  `src/main/pftc/mlx`, `src/main/mlx` or the matcher changed since `6e93c10a2`. The floor in force is written
  in Progress.
  Exit: gate and qualification pass; `mlxf_deps.txt` reads `recipe 2`; the floor is written down.
- **Phase 1, the look.** The directory's rule and the call in `simple_gpu_device.f90`; the label; checks of the
  rule in `test=gpu_route` (the environment's `SIMPLE_PATH`; the compiled-in one when it is unset or relative;
  an installation whose `mlx_kernels` is a file).
  Exit: the fast gate passes with MLX and with `--exclude-mlx`; `mlx_seam` passes; with `mlx_kernels` a file
  `test=gpu_route mlx=yes` passes and the description reads `kernel cache: none` with the reason.
- **Phase 2, the qualification.** The step `kernel-cache`: `test=gpu_route mlx=yes` twice with MLX's variable
  naming a scratch directory.
  Exit: after the first run the directory holds entries; the second passes with the same assertion counts and
  adds no file; nothing is written outside the build tree and the scratch.
- **Phase 3, the real-data read and the records.** Decision 8's two runs with the Blackwell 2 record's driver.
  `mlx_backend_policy.md` sections 3, 5, 7 and 8; `docs/installation.md` if it describes the GPU build's run
  time; the report.
  Exit: the floor holds in the warm run; every dense record is on the GPU route; the report and the policy hold
  the measured numbers.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/mlx/simple_gpu_device.f90` | the directory's rule, the call, the label | 1 |
| `src/defs/simple_defs_environment.f90` | if needed: the directory's name as a constant | 1 |
| the tester of `test=gpu_route` that holds the look's checks | the rule's checks | 1 |
| `src/main/strategies/search/simple_matcher_ptcl_batch.f90` | the part's log line of the contract (added in the run, before the edit) | 1 |
| `scripts/run_mlx_qualification.sh` | the step | 2 |
| `doc/for_developers/guides/blackwell_test_handoff.md` | what the runner checks, one passage (added in the run, before the edit) | 2 |
| `doc/policies/mlx_backend_policy.md` | sections 3, 5, 7, 8 | 3 |
| `docs/installation.md` | if needed | 3 |
| `doc/implementation_notes/rejected/mixed_cpu_gpu_parts.md` | one line: its CUDA measurements follow this plan | 3 |
| `doc/implementation_notes/README.md` | the index row of this plan and its report (added in the run, before the edit) | 3 |

## Progress

Run of 2026-12-14 on the Blackwell host (`fwl-c143765`: 2 Xeon Gold 6258R, 112 threads; RTX PRO 5000 Blackwell
48 GB, driver 580.105.08; CUDA 13.0.88, cuDNN 9.14.0; gfortran 15.2.1), in the maintainer's checkout at `6e93c10a2`
with mlx-fortran `4a9bd99` (its Phases 0 to 3 exited; its Phase 4, the Mac gate, has not run). Nothing committed.

### Phase 0, baseline: exit met

- The configure moved SIMPLE's clone of mlx-fortran to `4a9bd99` and rebuilt the MLX prefix in place (346 s):
  `mlxf_deps.txt` reads `recipe 2` and `patches mlx-v0.32.4-kernel-cache.patch dc890370...`.
- Release (the checkout's `build/`): no compiler warning (six linker notes on an executable stack, as before);
  fast gate 15 of 15, 56 s; `scripts/run_mlx_qualification.sh cuda` PASS, 218 s (`test=gpu_route mlx=yes`
  8 groups and 2,083 assertions, `test=lib_polar_matching` 114); `info_machine` 1.9 s. One-minute load 3.6 to 4.0.
- Debug (a build directory of its own, the checkout's stays Release): no compiler warning; fast gate 15 of 15,
  110 s (the 60 s budget is Release's: a warning).
- The before-profile is section 1's table: no file of `src/main/pftc/mlx`, `src/main/mlx` or the matcher changed
  between `6e93c10a2` and this base, which is `6e93c10a2`.
- **The floor in force: 2.5 s**, as written in section 6. Not lowered: mlx-fortran's Phase 3 puts a warm kernel's
  excess at 0.11 to 0.19 s, about 1 s for the dense device's six, but what the device step spends outside
  compilation was not measured apart.

### Phase 1, the look: exit met

Files: `src/main/mlx/simple_gpu_device.f90` (the rule, the call, the label, a getter),
`src/main/mlx/simple_compute_route_tester.f90` (the check in the GPU node test),
`src/main/strategies/search/simple_matcher_ptcl_batch.f90` (the part's log line).

- **The rule and the call.** `probe` calls the private `kernel_cache_named` before any other call of the library:
  no call when a directory is already in effect (MLX's variable in the environment, or an earlier look of the
  process), else `mlx_set_kernel_cache_dir(<SIMPLE_PATH>/mlx_kernels, status)`. The directory's name is a constant
  of that routine; `simple_defs_environment.f90` was not needed.
- **The label** `kernel cache` is the description's last line, on CUDA only: Metal and a CPU-only MLX report no
  directory and the description there is as it was.
- **Fresh processes, `info_machine`** (`skc_logs/p1b/scen`): the build's `mlx_kernels` with `SIMPLE_PATH` set to
  the build, unset, relative and empty; a scratch installation's (made with mode 0700); `none:` with the library's
  reason for `mlx_kernels` a file, a link, a directory of mode 0770 and an installation that cannot be written
  (`/usr`); the directory MLX's variable names, also beside a blocked installation. Every one exits 0 with
  `usable: yes, custom kernels included`. The process takes 1.7 to 1.9 s without an entry for the look's trial
  kernel and 0.3 s with it.
- **`test=gpu_route mlx=yes`** passes with `mlx_kernels` a file (2,085 assertions: the base's 2,083 and the two new
  ones), and `suite=gpu_node` there reads
  `kernel cache: none: mlx_set_kernel_cache_dir: the path of the kernel cache exists and is not a directory: <path>`.
- **Identity** (`skc_logs/p1/identity`, taken before the log line was added): `test=gpu_route mlx=yes` without a
  cache, on an empty cache and on the cache it left: 2,084 assertions each, 452 lines each, the same after masking
  times but for one measured rate and the kernel cache line; `test=lib_polar_matching`: 114 assertions and 159
  lines each, no line differing. Neither test prints a digest. Entries written: 9 kernels (2.75 MB) and 7
  (2.12 MB); the runs on the filled caches wrote nothing. Walls 187, 176 and 159 s, and 38, 38 and 28 s.
- **Gates on the final code:** Release fast gate 15 of 15 (45 s), Debug 15 of 15 (101 s), without MLX 15 of 15;
  `mlx_seam`, `decl_layout` and `comment_refs` pass inside each; no compiler warning in the three builds. Without
  MLX `info_machine` reads `GPU support: no` and nothing is made.

Decisions taken in the run:

- **A part logs the cache** (`>>> GPU KERNEL CACHE <directory or none: reason>`, after its budget line, on CUDA).
  The contract's "one line of the log" had no line in a run's own logs: the description is printed by
  `info_machine` alone. The matcher's file got its row in the table before the edit.
- **A later look of a process** cannot ask the library for a directory again, nor for the first look's reason.
  Where no directory is in effect it reports
  `none: an earlier look at the GPU in this process took no directory (prg=info_machine says why)`; it knows the
  case by the refusal's class (`argument`: the call, not the directory). A shared-memory run looks twice (the
  reprojection model, then the matcher), so its log line can be this one.
- **The rule's cases are checked from outside.** A process has one environment and the library takes one
  directory, so the GPU node test checks the label against its own process's environment, and the qualification
  (Phase 2) starts one process a case.

### Phase 2, the qualification: exit met

Files: `scripts/run_mlx_qualification.sh` (the function `kernel_cache`, called in `cuda` mode after the polar
step), `doc/for_developers/guides/blackwell_test_handoff.md` (one passage on what the runner checks; its row was
added to the table before the edit).

- **Six steps** instead of the one named `kernel-cache`: `kernel-cache-empty` and `kernel-cache-filled`
  (`test=gpu_route mlx=yes` with `MLX_PTX_CACHE_DIR` naming a scratch directory of the report), then the GPU node
  suite once a case of the rule: `-installation` (a scratch `SIMPLE_PATH`; the directory is made with mode 700),
  `-compiled-in` (`SIMPLE_PATH` unset), `-relative`, `-blocked` (`mlx_kernels` a file: `none:` and
  `is not a directory`).
- **The run** (`skc_logs/p2-qual-report`): PASS, 547 s against the base's 218 s; the two extra full suites are the
  difference. The empty run left 18 files (9 kernels); the filled run left the same names and sums and gave the
  same counts (8 groups, 2,085 assertions). It took 160 s against 178 s.
- **Where it writes:** the report's directory and, for the two cases that name the installation compiled in, the
  build's own `mlx_kernels`; nothing else in the checkout.
- **The checks bite** (`skc_logs/p2-mutation`): with a stand-in for the test program the step fails, with its own
  message, when the look names another directory, when the empty run leaves no entry, when the filled run writes,
  when the counts differ and when a blocked installation is given a directory.
- **Metal:** the script fails there if `info_machine` describes a kernel cache. Not run: no Mac in this run.

A point of the plan this phase read narrowly: the contract says no script sets a variable of MLX's. The two full
suites set `MLX_PTX_CACHE_DIR`, as decision 7 asks: they stand for a user who moves the cache (decision 4). No job
script and no program sets it.

### Phase 3, the real-data read and the records: exit met

Files: `doc/policies/mlx_backend_policy.md` (sections 3, 5, 6, 7, 8 and 9), `docs/installation.md` (one paragraph
on the directory), the report, `doc/implementation_notes/README.md` (the index row). Not edited:
`mixed_cpu_gpu_parts.md` (below).

- **The runs** (`skc_runs`, the Blackwell 2 record's driver and command: strep, `nsample=5000 mskdiam=85 pgrp=d2
  pgrp_start=c1 nparts=3 nthr=10 mlx=yes`, seed 1, binding unset): the first after `build/mlx_kernels` was
  emptied, the second on what the first left. The working tree was installed into `build/` first (the parts run
  `$SIMPLE_PATH/bin/simple_private_exec`); no SIMPLE process was running. One-minute load 2.0 and 3.8 at the starts.
- **The floor holds.** Warm run: the dense part records' `GPU start-up, device (s)` have a median of 0.26 s
  (0.25 to 0.30; 93 records) against the floor's 2.5 s and the base's 8.54 and 8.68 s. Every dense record of both
  runs is on the GPU route (93 of 93).

| Run | Wall s | Iterations (dense) | Dense iteration, median s | Device step, dense records, median s (range) | Look, median s | FSC 0.143 Å |
| --- | --- | --- | --- | --- | --- | --- |
| cache emptied | 599.2 | 91 (31) | 6.64 | 0.27 (0.25 to 9.27) | 0.37 | 2.92 |
| cache filled | 572.6 | 89 (31) | 6.55 | 0.26 (0.25 to 0.30) | 0.37 | 2.92 |

- **The cold run** wrote 9 kernels (18 files, 2,751,995 bytes), the same names, sizes and sums the tests had
  left before the directory was emptied; the warm run wrote nothing. Its parts paid the compile in the first
  iteration that met a kernel, all three at once: 9.2 to 9.3 s a part in the first dense iteration and 1.7 to
  1.8 s in the first with the view device; no record after those is above 0.6 s, and none of the warm run.
- **Reported, not gated.** The warm run ends below the `mlx=no` control's 818.7 s, as expected before the run
  (572.6 s; the cold run 599.2 s), but the control made 43 dense iterations against 31. A dense iteration takes
  6.00 s at 1,000 references and 20.66 s at 2,500 (base 15.74 and 29.52 s; control 7.72 and 28.93 s). The look
  falls from 1.80 to 0.37 s. The parts log `>>> GPU KERNEL CACHE <build>/mlx_kernels`.
- **The resolution** is 2.92 Å in both runs: one shell from the base's two `mlx=yes` runs (2.86 Å) and three
  from the control's 2.74 Å. It judges nothing here (section 6); reported for the maintainer. These runs use
  mlx-fortran `4a9bd99`, the base's `f0c2ac227fda`; no run repeats another iteration for iteration (88 to 91
  iterations at one seed).
- **Not explained:** the slowest part's fill is longer than in the base runs, by up to 4 % at 1,000 references
  (2.87 and 2.89 s against 2.78 and 2.87 s) and by 4 to 6 % at 2,500 (14.64 and 14.84 s against 14.01 and 14.11 s).
- **`mixed_cpu_gpu_parts.md` is not edited.** `origin/master` rewrote that note after this checkout's commit
  (`6a1fde02f`); an edit here would stand in the way of the pull. The line (its CUDA measurements are taken on a
  filled kernel cache, after this plan) is in the report for the maintainer to add after pulling.
- **Checks after the last edit:** `scripts/simple_check.py all` and the docs site's check pass.

### Correction after Phase 3: the neighbourhood iterations and the medians by number of references

Found the same day, while the neighbourhood iterations were looked at for a report: two comparisons above and in
the Blackwell 2 record set iterations of different stages side by side. The record's summary groups iterations
by mode, route and number of references. Under `mlx=yes` the early neighbourhood iterations (`kto` 13 and 14, no
continuous view pass) have no GPU work and are logged on the CPU route; the late ones (`kto` 42 to 44, with the
view pass, ten times the scored references and 5,000 shift searches a part) are logged on the GPU route. On the
CPU run both kinds fall into one group whose median is an early iteration's.

- **Withdrawn:** "the neighbourhood table's fill is slower with the view device (2.06 s against 0.26 s)" and
  "a neighbourhood iteration with the view device takes 6.1 s against 2.4 s without". Stage for stage, the late
  neighbourhood iteration takes 6.56 s on the CPU route, 8.88 and 8.99 s on the GPU route without the cache and
  6.10 s with it. A part's fill is the same on both routes (1.95 and 1.97 s: it runs on the threads); the view
  pass is 0.93 s on the CPU route and 0.21 s on the device; the look adds 0.36 s.
- **Restated:** the dense iteration against the CPU route's. In the stage at `kto` 17 (15 iterations in every
  run) it takes 6.97 s on the CPU route, 15.56 and 15.87 s without the cache and 5.98 s with it (14 % shorter
  than the CPU route's, not 22 %); in the stage at `kto` 35 (one iteration a run) 28.93, 28.44 and 28.46, and
  19.41 s (a third shorter). Section 1's "5.3 to 2.8 s" and "23.7 to 14.0 s" of the fill are 4.34 to 2.68 s and
  22.47 to 12.12 s in those stages.
- **Unchanged:** the floor and every start-up number (they are per part record, within the dense iterations),
  the walls, the identity checks and the gates.
- The policy's section 7 and the report now compare within a stage; the policy's limit on the view device was
  removed. `scripts/simple_check.py all` and the docs site's check pass after these edits.
