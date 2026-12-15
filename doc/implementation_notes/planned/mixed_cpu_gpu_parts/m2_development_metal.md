# M2 · Develop the mixed-lane experiment and test it on Metal

Use the M2 as the development machine for one scratch experiment that the three Blackwells can run locally. The M5
owns the production resources subsystem and its integration. Your first deliverable is a runnable patch and driver.
A short Metal run can qualify that handoff while longer measurements wait for idle windows between development work.

## Prepare this host

Work from an isolated SIMPLE checkout. Follow its repository instructions and use the site's Release configuration
with `USE_MLX=ON`, `BUILD_TESTS=ON` and a run-owned install prefix. The Bash commands assume its configured build
directory is `build/`. Start in the checkout root. Use the native Metal build.

```bash
set -euo pipefail
if [[ ! -f build/CMakeCache.txt ]]; then
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DUSE_MLX=ON \
        -DUSE_GTK=OFF -DCMAKE_INSTALL_PREFIX="$PWD/build"
fi
build_dir=$(cd build && pwd -P)
mkdir -p "$HOME/agent_runs"
run_dir=$(mktemp -d "$HOME/agent_runs/mixed-m2.XXXXXXXX")
git rev-parse HEAD > "$run_dir/simple-revision.txt"
git status --short --branch > "$run_dir/tree.txt"
cmake --build "$build_dir" --parallel 8
bash scripts/run_fast_gate.sh "$build_dir" > "$run_dir/fast-gate.log" 2>&1
cmake --install "$build_dir"
TMPDIR="$run_dir" bash scripts/run_mlx_qualification.sh metal "$build_dir"
export SIMPLE_PATH
SIMPLE_PATH=$(sed -n 's/^CMAKE_INSTALL_PREFIX:PATH=//p' "$build_dir/CMakeCache.txt")
export PATH="$build_dir/production:$SIMPLE_PATH/bin:$SIMPLE_PATH/scripts:$PATH"
export SIMPLE_QSYS=local
(cd "$run_dir" && simple_test_exec test=unit_parallel > unit-parallel.log 2>&1)
(cd "$run_dir" && simple_test_exec test=unit_pftc_align2D3D > unit-pftc.log 2>&1)
```

Keep the qualification directory under `run_dir`. It contains the device probe, SIMPLE/MLX versions, commands and
exit statuses. Record the CPU core counts by performance level, unified memory, Metal working-set limit and
background load. Record busy time by core kind during each timed layout. macOS chooses actual thread placement. Keep
each timing pair on the same host and build. If the source, experiment patch or backend changes, start a new block
and repeat its controls.

## Build one portable experiment

The M5 built this experiment on 2026-12-14: [the bundle](bundle/README.md) holds its patch, runner and checks,
verified on Metal. Start from it: apply it, build, and repeat its smoke run on this host. Write only what the steps
below ask for and the bundle lacks (the Linux masks and binding mode of step 4, the host headroom check of step 2).

1. In an isolated worktree inspect `src/utils/qsys/simple_qsys_ctrl.f90`. On the local backend, use its
   next-free-slot loop. In the scratch build, generate the part's job script when it is assigned a slot. Start GPU
   slots first. Give a GPU slot `mlx=auto` and its own `nthr`, and a CPU slot `mlx=no` and its own `nthr`. Keep part
   IDs and contiguous row ranges fixed for each `refine3D` run. The finishing slot takes the next unstarted part.
   Keep experimental layout selection inside the scratch runner/build.
2. Let the runner select homogeneous controls as well as mixed layouts on the same build. Support `K = 1, 2, 3, 6`
   parts per initial slot, the normal next-free rule, and the trial rule that holds back CPU slots when fewer parts
   remain than GPU slots. Retain raw accumulators. In the experimental layouts use a GPU batch target of 500 sampled
   particles subject to available memory and `50 × nthr` on CPU. Preserve the legacy settings for the baseline
   controls. Divide the experimental device budget among concurrent GPU slots and check host headroom for the
   master and all active slots. Record actual GPU budget, tile size and batch so a change of budget can be identified.
3. Make the driver accept local dataset and output paths, seed, CPU/GPU lane counts and team sizes, K and binding
   mode. These are experiment inputs. Run through the existing `simple_exec prg=solve3D` entry point. Resolve the
   master and workers to the same build. Create a fresh project copy and result directory for every invocation,
   preserve the exit status, and keep failures. The driver should also run an ordinary positive-`nparts` control
   before a production planner is available.
4. Log each assignment by iteration, part, row range and lane. Record requested and observed routes, sampled
   particle IDs and halves or equivalent checkable records, threads, wall time, batch, memory and lane busy/idle
   time. Include raw handoff time and bytes. Supply a check for gaps, duplicated results and wrong halves. On Linux
   record disjoint launch masks, per-thread masks during compute and master overlap. Linux-specific checks can be
   exercised first by Blackwell 2. On Metal record host footprint and MLX allocator readings separately and account
   for their shared physical memory.

## Prove the handoff on the M2

Use each dataset's saved starting project and check that its particle stacks resolve on this host. Record the input
path, project checksum, row count, stack identities and full invocation. Work on fresh project copies in separate
run directories. For bgal use `nsample=1500 mskdiam=180`, for strep `nsample=5000 mskdiam=85`. Both use
`simple_exec prg=solve3D` with `pgrp=d2 pgrp_start=c1 memreport=yes`. Start with `SIMPLE_SEED=1`.

Rebuild the patched worktree and rerun the qualification commands. Run a short bgal smoke test with one CPU slot,
one GPU slot and more parts than slots. Confirm the GPU took its route, the CPU slot stayed on CPU,
a freed slot claimed another part, and the ranges, accepted parts and sampled
halves reconcile. Compare against a homogeneous run on the same ranges. Verify that the driver retains command lines
and returns failure for a broken coverage check. Record the observed Metal verdict.

Package the patch (including any new scratch files), exact base revisions, driver, example commands for a CPU
control, GPU control and a mixed run, sample output table and a checksum of the bundle. Include Linux
application/build instructions and explicit host-specific inputs. Give the maintainer the local bundle path as soon
as the smoke passes. **Blackwell 1** will measure bgal on CUDA, **Blackwell 2** will measure strep and verify CPU
placement, and **Blackwell 3** will use the results for independent whole-run confirmation. Each machine can already
run its ordinary controls.

## Measure the M2 in idle windows

On bgal and strep collect seed-1 CPU and GPU controls, a repeated GPU control and a one-active-slot GPU control
(`ncunits=1` with multiple parts). On strep also double the parts at the original slot count to quantify raw
accumulator overhead. Record the M2's own core counts and memory headroom. A development load during a pair makes
that pair unsuitable for a timing decision. Repeat it when idle.

1. With the remaining cores idle, sweep GPU lanes and threads per lane independently. Include one GPU lane with one
   host thread, one larger team, and multiple smaller teams at the same total thread count. Scale to the available
   physical cores and GPU memory. Also measure several small CPU-only team sizes under the same whole-node
   allowance. Alternate order and repeat the best homogeneous layouts twice more.
2. Compare the throughput gained per additional GPU host thread with throughput per CPU thread. Put small CPU teams
   on the remaining cores and time the promising mixes. Report the measured range if the sweep never locates GPU
   saturation.
3. Set `nparts = K × active lanes` at run start and test `K = 1, 2, 3, 6` with raw accumulators. Compare plain
   next-free-lane dispatch with the variant that stops assigning work to CPU lanes when fewer parts remain than GPU
   lanes. Record lane busy time, idle time at the end, and worker raw setup/write and master read/sum time and
   bytes.
4. Compare the fastest mix against the fastest homogeneous layout in three alternating pairs at equal resource caps.
   Repeat against a homogeneous control with identical part count, ranges, handoff and master routes. For two
   control median dense walls `a` and `b`, relative repeat spread is `abs(a − b) / mean(a,b)`. Advance a candidate
   when its median paired relative dense-wall saving exceeds twice that spread and peak node memory stays below 90%
   of physical RAM.

In `run_dir`, leave a short verdict, a table with one row per run, and the raw evidence. Include dataset and seed,
executable and patch revisions, lane counts × threads of each kind, part count, route requested and observed, batch
and tile sizes, median dense-iteration and complete wall times, iteration count, peak node and device memory, final
FSC 0.143 resolution and paths to logs. Keep the master and worker logs, BENCH records and memory CSVs. Mark missing
measurements explicitly. Give the maintainer the directory path and any failed command with its log. Include the
portable bundle, the Metal correctness verdict, and the M2's best mix and homogeneous control if timing completed.
Distinguish a completed smoke test from a pending or inconclusive throughput comparison. Return evidence per machine
to the M5 integration owner.

The [mixed-lanes design](../mixed_cpu_gpu_parts.md) records the experiment and acceptance decisions. The
[MLX qualification guide](../../../for_developers/guides/blackwell_test_handoff.md) describes the device suites.
