# The compiled-kernel cache in SIMPLE's GPU routes: report

The report of the session of 2026-12-14 on the Blackwell host (2 Xeon Gold 6258R, 112 threads; RTX PRO 5000
Blackwell 48 GB, driver 580.105.08; CUDA 13.0.88, cuDNN 9.14.0; gfortran 15.2.1) on the plan
[`mlx_kernel_disk_cache.md`](mlx_kernel_disk_cache.md), whose Progress section holds the entries of the four
phases. The work was done in the maintainer's checkout at `6e93c10a2` against mlx-fortran `4a9bd99` and is
committed as `f8ac36221`, on top of `f42701e9e`.
Paths named `skc_logs/`, `skc_runs/` and `skc_tools/` are under `~/agent_runs/` on that host; the base runs are
the Blackwell 2 record's (`~/agent_runs/mixed-bw2.eL7mhdi2/`). Words: a *part* is one worker process of a
distributed iteration (3 parts of 10 threads here), new in every iteration; the *look* is a process's first
question to the GPU (`gpu_device%new`); the *device step* is the construction of a part's GPU device with its
kernels built and run once; a *dense* iteration fills the probability table of `refine=prob`; *strep* is
streptavidin; FSC 0.143 is the resolution where the half maps' Fourier shell correlation falls to 0.143.

## 1. What was learned

**Compiling kernels was the GPU route's loss on CUDA, and the cache removes it.** On strep (`solve3D`,
`nsample=5000`, seed 1) a dense part's start-up falls from 10.4 s to 0.7 s (look 1.80 to 0.37 s, device step 8.54
to 0.26 s, references 0.08 s), and the run from 912.7 and 934.0 s to 572.6 s, below the CPU route's 818.7 s.
Stage for stage, a dense iteration is now 14 % shorter than the CPU route's at 1,000 references (5.98 against
6.97 s at `kto` 17) and a third shorter at 2,500 (19.41 against 28.93 s at `kto` 35); without the cache it was
twice as long at 1,000 and no shorter at 2,500.

- **A cold cache costs two iterations, not a run.** The run that started on an emptied directory took 599.2 s.
  Its three parts compiled at once in the first dense iteration (9.2 to 9.3 s a part) and in the first iteration
  with the view device (1.7 to 1.8 s); no later record is above 0.6 s. The stage at 2,500 references met no new
  kernel: the sources do not depend on the sizes. The master looks first (its reprojection runs on the GPU from
  the first iteration), so its process compiled the look's trial kernel and no part's look is above 0.4 s.
- **What is left of the start-up is the look.** Over the warm run the start-up of each iteration's slowest part
  sums to 33 s (look 18.3 s, device 8.5 s, references 6.3 s), against 388 and 396 s in the base runs. Each part
  still looks in every iteration, 0.37 s; only a part that outlives an iteration removes that.
- **The library takes a directory before its first use only, and a process may look twice.** A shared-memory run
  looks for the reprojection model and again in the matcher. The look therefore reads the directory in effect
  first and names one only when there is none; a later look cannot learn why the first got none.
- **Compare iterations within a stage.** The first version of this report, the plan's section 4 and the
  Blackwell 2 record said that a neighbourhood iteration is slower with the view device (6.1 s against 2.4 s,
  its fill 2.0 s against 0.26 s). That set late iterations (`kto` 42 to 44, with the continuous view pass, ten
  times the scored references and 5,000 shift searches a part) beside early ones (`kto` 14): the record's
  summary groups by mode, route and number of references, and under `mlx=yes` only the late neighbourhood
  iterations are logged on the GPU route. Stage for stage the late iteration takes 6.56 s on the CPU route and
  6.10 s with the view device and a filled cache (8.88 and 8.99 s without the cache). A part's fill is the same
  (1.95 and 1.97 s, on the threads); the view pass is 0.93 s on the CPU route and 0.21 s on the device; the look
  adds 0.36 s. The medians by number of references had the same fault, less of it: the first version's 22
  and 29 % are 14 % and a third. The claim is withdrawn in the plan's Progress.
- **`test=gpu_route` is not bound by compilation**: 178 s on an empty cache, 160 s on a filled one. The
  projector suite takes about 150 s of it either way; the polar device suite falls from 13.8 to 2.9 s.
- **A file cannot be told from a directory in the process** (`dir_exists` and `file_exists` both ask
  `inquire(exist=)`), and a process has one environment: the rule's cases are checked one process a case.
- **A run's part output holds the current iteration only** (`<stage>/SIMPLE_SUBPROC_OUTPUT`): the cache's line
  is seen there while the run is going, or for the last iteration.

## 2. What changed, phase by phase

| Phase | Files | What |
| --- | --- | --- |
| 0 | none | the configure moved SIMPLE's mlx-fortran clone to `4a9bd99` and rebuilt the MLX prefix (recipe 2, 346 s) |
| 1 | 3 | `src/main/mlx/simple_gpu_device.f90` (+47 −3): `kernel_cache_named` called first in `probe`, the component and getter `kernel_cache_line`, the label `kernel cache`; `src/main/mlx/simple_compute_route_tester.f90` (+42): `check_kernel_cache` in the GPU node test; `src/main/strategies/search/simple_matcher_ptcl_batch.f90` (+8 −2): the part's line `>>> GPU KERNEL CACHE` |
| 2 | 2 | `scripts/run_mlx_qualification.sh` (+45): the function `kernel_cache` and its six steps; `doc/for_developers/guides/blackwell_test_handoff.md` (one passage) |
| 3 | 4 | `doc/policies/mlx_backend_policy.md` (+69 −6: sections 3, 5, 6, 7, 8, 9); `docs/installation.md` (+11); `doc/implementation_notes/README.md` (the index row); this report |

No new parameter, no SIMPLE environment variable, no new module, no change of any kernel or device file.

## 3. Decisions taken under delegation

Each is in the plan's Progress under the phase named.

- **A part logs the cache** (Phase 1). The contract promises one line of the log when a directory cannot be used,
  and the description is printed by `info_machine` alone. The matcher prints `>>> GPU KERNEL CACHE <directory or
  none: reason>` after its budget line, on CUDA.
- **A later look says so in SIMPLE's words** (Phase 1): `none: an earlier look at the GPU in this process took no
  directory (prg=info_machine says why)`. The library's own refusal of a late call would read as an error of the
  run. The case is known by the refusal's class (`argument`). Not taken: a module variable that remembers the
  first reason (no module state), and a change of the library the same day it was pushed.
- **The label is CUDA's alone** (Phase 1): where the library reports no directory (Metal, a CPU-only MLX) the
  description and the logs are as they were.
- **The directory's name is a constant of the one routine that uses it** (Phase 1), not of
  `simple_defs_environment.f90`.
- **Six qualification steps instead of one** (Phase 2): the two full suites on a scratch cache, and the GPU node
  suite once for each case of the rule (the environment's installation, the compiled-in one, a relative value,
  a blocked directory).
- **The floor was not lowered** (Phase 0): the device step's time outside compilation had not been measured.
- **The working tree was installed into the checkout's `build/`** (Phase 3): the parts run
  `$SIMPLE_PATH/bin/simple_private_exec`. No SIMPLE process was running.
- **`mixed_cpu_gpu_parts.md` was left alone until the pull** (Phase 3): see section 4.

## 4. Deviations from the plan

- **Files outside the table: none without a row.** Three rows were added in the run before their edits: the
  matcher's file, the handoff guide and the index. `simple_defs_environment.f90` (an "if needed" row) was not
  edited.
- **`mixed_cpu_gpu_parts.md` got its line after the pull, not in Phase 3.** `origin/master` (`6a1fde02f`,
  after the checkout's commit) had rewritten the note, and an edit in the run would have stood in the way of the
  pull. The line is where the note says how its CUDA block is measured: on a filled kernel cache.
- **The handoff guide got two more passages after the run** (its row names one): the build paragraph (configure
  again, `MLXC_ROOT`) and a closing section on repeating the CUDA pairs with the cache. Without the first a
  tester's build keeps its older mlx-fortran and `simple_gpu_device.f90` does not compile.
- **The policy's sections 6 and 9** were edited beside the four the table names (the test table's row and what
  is not validated).
- **Phase 1's exit in a full test run.** With `mlx_kernels` a file, `info_machine` and `suite=gpu_node` print
  the library's reason. In the whole of `test=gpu_route` the GPU node test is the last look of the process and
  prints the later look's wording.
- **The qualification sets `MLX_PTX_CACHE_DIR`** in its two full suites, as decision 7 asks, although the
  contract says no script sets a variable of MLX's: the steps stand for a user who moves the cache.
- **The build without MLX** was a tree of its own configured with `-DUSE_MLX=OFF` (what
  `compile_clean.sh --exclude-mlx` passes); the Debug build was a tree of its own too.
- **An expectation that held only in part:** the cold run was allowed to be as slow as the base wherever a
  kernel is met for the first time. That is two iterations of ninety.
- **Metal was not run.** The code adds nothing there by construction (the library names no directory, so no
  label and no line); "byte for byte unchanged" on Metal is not shown by a run.

## 5. Evidence against the baseline

Gates, at the base with the new library (Phase 0) and on the final code:

| | Base | Final code |
| --- | --- | --- |
| Release build | no compiler warning | no compiler warning |
| Release fast gate | 15 of 15, 56 s | 15 of 15, 45 s |
| Debug fast gate | 15 of 15, 110 s | 15 of 15, 101 s |
| fast gate without MLX | | 15 of 15, 41 s; `info_machine` reads `GPU support: no`, no directory made |
| `scripts/run_mlx_qualification.sh cuda` | PASS, 218 s, 11 steps | PASS, 547 s, 17 steps |
| `test=gpu_route mlx=yes` | 8 groups, 2,083 assertions | 8 groups, 2,085 assertions |
| `test=lib_polar_matching` | 114 assertions | 114 assertions |
| `scripts/simple_check.py all`, the docs site's check | | pass |

Identity (`skc_logs/p1/identity`): `test=gpu_route mlx=yes` without a directory, on an empty cache and on the
cache it left gives the same counts and, after masking times, the same 452 lines but for one measured rate and
the cache's line; `test=lib_polar_matching` the same 159 lines. Neither prints a digest. The filled runs wrote
nothing. The qualification repeats the comparison of counts and entries in every run, and its checks fail on
five planted faults (`skc_logs/p2-mutation`).

The look in fresh processes (`skc_logs/p1b/scen`): the build's directory with `SIMPLE_PATH` set, unset, relative
and empty; a scratch installation's, made with mode 0700; `none:` with the reason for a file, a link, a
directory of mode 0770 and an installation that cannot be written; the directory `MLX_PTX_CACHE_DIR` names.
Every one exits 0 with a usable GPU. `info_machine` takes 1.7 to 1.9 s without the trial kernel's entry, 0.3 to
0.4 s with it.

Real data (`skc_runs/`; one run a row, medians; the first three rows are the Blackwell 2 record's, built with
mlx-fortran `f0c2ac227fda`):

| Run | Wall s | Iterations (dense) | Device step, s (range) | Look, s | Part's peak resident set, GiB | FSC 0.143 Å |
| --- | --- | --- | --- | --- | --- | --- |
| CPU route | 818.7 | 100 (43) | | | 1.43 | 2.74 |
| GPU route, no cache, a | 912.7 | 88 (31) | 8.54 (8.26 to 9.26) | 1.80 | 2.68 | 2.86 |
| GPU route, no cache, b | 934.0 | 90 (31) | 8.68 (8.23 to 9.27) | 1.82 | 2.72 | 2.86 |
| GPU route, cache emptied | 599.2 | 91 (31) | 0.27 (0.25 to 9.27) | 0.37 | 2.57 | 2.92 |
| GPU route, cache filled | 572.6 | 89 (31) | 0.26 (0.25 to 0.30) | 0.37 | 2.52 | 2.92 |

The master's wall of an iteration and, in brackets, a part's table fill, medians within a stage (the same mode,
number of references and `kto`; the neighbourhood stage's `kto` is 42 to 44 by run):

| Run | Dense, 1,000 references, `kto` 17 (15 iterations a run) | Dense, 2,500 references, `kto` 35 (one iteration a run) | Late neighbourhood, with the view pass (17 to 20 iterations a run) | A part's view pass there |
| --- | --- | --- | --- | --- |
| CPU route | 6.97 (4.34) | 28.93 (22.47) | 6.56 (1.95) | 0.93 |
| GPU route, no cache, a | 15.56 (2.68) | 28.44 (12.12) | 8.88 (1.98) | 0.18 |
| GPU route, no cache, b | 15.87 (2.79) | 28.46 (12.38) | 8.99 (2.01) | 0.16 |
| GPU route, cache emptied | 5.98 (2.82) | 19.14 (12.93) | 6.13 (1.97) | 0.19 |
| GPU route, cache filled | 5.98 (2.80) | 19.41 (12.63) | 6.10 (1.97) | 0.21 |

The CPU run stayed 17 iterations in the dense stage at `kto` 15 and every 3-part GPU run 4: that is where its
43 dense iterations against 31 come from. Medians over all iterations of one mode and number of references (7.72 and 28.93 s on the CPU
route against 6.00 and 20.66 s) mix stages and are not used here.

The floor (the warm run's device step at most 2.5 s in the median) holds at 0.26 s over 93 dense records, all on
the GPU route. The cache after either run: 9 kernels, 18 files, 2,751,995 bytes, the same names, sizes and sums
as the tests write. The card's peak was 18,178 and 17,847 MiB (17,384 and 17,798 MiB in the base runs).

## 6. Left open for the maintainer

Reported, not gated:

- **The resolution.** 2.92 Å in both runs here, 2.86 Å in the base's two, 2.74 Å on the CPU route and on the GPU
  route with one part on the card at a time. One seed, and no run repeats another iteration for iteration (88 to
  91 iterations): nothing here says whether the shell is the library's revision, the route or chance. The
  synthetic suites give the same results with and without the cache.
- **A part's fill is 2 to 7 % longer** than in the base runs at 2,500 references (12.63 and 12.93 s against
  12.12 and 12.38 s at `kto` 35) and up to 5 % at 1,000 (2.80 and 2.82 s against 2.68 and 2.79 s at `kto` 17).
  One iteration a run at 2,500. Not explained.
- **The walls against the CPU route** compare runs of 31 and 43 dense iterations.

Data-dependent:

- One data set, one seed. bgal, `mlx=auto` on real data and a ten-seed CPU profile on this host have not run.
- An installation two users share: the refusals were shown with one user's directories (a link, a mode, a
  file), not with another user's directory.

Follow-up:

- **The Mac gate**: the fast gate and `scripts/run_mlx_qualification.sh metal`, which now fails if Metal's
  description names a kernel cache. mlx-fortran's own Phase 4 is open as well.
- **`docs/installation.md` still says** the GPU route "has been measured on Apple silicon only" and is not
  validated on NVIDIA cards. One data set is now measured there; the sentence is the maintainer's to change.
- **The reading of "the SIMPLE build folder"** as the installation a process runs from (`SIMPLE_PATH`), and the
  shared installation's rule (the first user owns the cache), were taken as defaults and are not ruled.
- **The later look's reason** would be exact if mlx-fortran kept the refusal's text for
  `mlx_kernel_cache_dir`'s caller; SIMPLE's wording could then go.
- **The qualification on CUDA takes 547 s** instead of 218 s: the two full suites. The polar device suite alone
  would show the same in about 20 s, with less of the route under the comparison.
- **The look in every part** (0.37 s a part and iteration) is what is left of the start-up; it belongs to
  `mixed_cpu_gpu_parts.md`'s ground. The view device is not a cost: section 1.
- **The Blackwell 2 record's summary tool** groups iterations by mode, route and number of references; a
  comparison of routes needs the stage (`kto`) in the key.

## 7. A commit message

```
GPU route: keep CUDA's compiled kernels on disk

On CUDA every part compiled its device's kernels in every iteration:
8.5 s a dense part on the Blackwell card. The look now names
<SIMPLE_PATH>/mlx_kernels to mlx-fortran as MLX's kernel cache, before
its first other call of the library.

- A directory that cannot be used costs the compile, never the run;
  info_machine and the part's log say why. MLX_PTX_CACHE_DIR moves it.
- Metal keeps no cache and reads as before (not run on a Mac).
- run_mlx_qualification.sh cuda: six kernel-cache steps.

Streptavidin, 3 parts of 10 threads: a dense part's start-up 10.4 to
0.7 s, solve3D 913-934 s to 573 s (CPU route 819 s). Needs mlx-fortran
4a9bd99 or later. Policy, installation page, plan and report updated.
```
