# Blackwell 2 · Measure streptavidin and verify Linux core placement

Your job is to find the fastest streptavidin (strep) layout on this host and show where its workers actually
execute. A lane is a process slot that owns a host thread team and a memory share. CPU and GPU lanes take whole
parts from the same queue. Overlapping cores can erase the gain even when every worker reports the right team size.

## Prepare this host

Work from an isolated SIMPLE checkout. Follow its repository instructions and use the site's Release configuration
with `USE_MLX=ON`, `BUILD_TESTS=ON` and a run-owned install prefix. The Bash commands assume its configured build
directory is `build/`. Start in the checkout root. Use the site's CUDA/cuDNN environment and an allocation with one
visible Blackwell GPU.

```bash
set -euo pipefail
if [[ ! -f build/CMakeCache.txt ]]; then
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DUSE_MLX=ON \
        -DUSE_GTK=OFF -DCMAKE_INSTALL_PREFIX="$PWD/build"
fi
build_dir=$(cd build && pwd -P)
mkdir -p "$HOME/agent_runs"
run_dir=$(mktemp -d "$HOME/agent_runs/mixed-bw2.XXXXXXXX")
git rev-parse HEAD > "$run_dir/simple-revision.txt"
git status --short --branch > "$run_dir/tree.txt"
cmake --build "$build_dir" --parallel 8
bash scripts/run_fast_gate.sh "$build_dir" > "$run_dir/fast-gate.log" 2>&1
cmake --install "$build_dir"
TMPDIR="$run_dir" bash scripts/run_mlx_qualification.sh cuda "$build_dir"
export SIMPLE_PATH
SIMPLE_PATH=$(sed -n 's/^CMAKE_INSTALL_PREFIX:PATH=//p' "$build_dir/CMakeCache.txt")
export PATH="$build_dir/production:$SIMPLE_PATH/bin:$SIMPLE_PATH/scripts:$PATH"
export SIMPLE_QSYS=local
(cd "$run_dir" && simple_test_exec test=unit_parallel > unit-parallel.log 2>&1)
(cd "$run_dir" && simple_test_exec test=unit_pftc_align2D3D > unit-pftc.log 2>&1)
```

Keep the qualification directory under `run_dir`. It contains the device probe, SIMPLE/MLX versions, commands and
exit statuses. Record the CPU topology and allowed CPUs (`lscpu -e`, `Cpus_allowed_list` in `/proc/self/status`),
available RAM and cgroup limits, device model and VRAM, driver, CUDA version, MPS state, OpenMP settings and load.
Time each pair on this host while idle, with the same build and MPS configuration. If the source, experiment patch
or backend changes, start a new block and repeat its controls.

## Start now with strep controls

Use the saved strep starting project from the machine's data inventory. Record its checksum, particle count and
stack paths, check that the stacks resolve, and make a fresh writable project copy for each run. In a fresh per-run
directory set `project` to its writable input copy, `parts` to a feasible positive part count and `threads` to the
threads per part. For the first GPU control use the command below. Run its CPU partner from a second fresh copy with
`mlx=no` and otherwise identical arguments.

```bash
SIMPLE_SEED=1 simple_exec prg=solve3D projfile="$project" \
    nsample=5000 mskdiam=85 pgrp=d2 pgrp_start=c1 \
    nparts="$parts" nthr="$threads" mlx=yes memreport=yes > solve3D.log 2>&1
```

Run one matched CPU/GPU pair, using 3 parts of 10 threads if it fits, otherwise a recorded layout that fits this
machine. Require the expected dense route in BENCH. The strep reference for final FSC 0.143 is 2.984–3.710 Å. Repeat
the GPU control to measure spread. Run the same parts with `ncunits=1`, then double the part count at the original
slot count (for the reference, `nparts=6 ncunits=3`). Record the extra time and bytes in worker accumulator
setup/write and master read/sum. These runs can start independently of the M2 or other Blackwells.

## Run the strep mixed sweep

A first bundle is in [bundle/](bundle/README.md): the M5's patch, runner and checks, verified on Metal only. It is
untested on Linux and CUDA and pins no lane to cores; use it for layouts whose lanes need no pinning, and report what
it needed to build and run here.

The M2 developer will supply the scratch patch, its SIMPLE and mlx-fortran base revisions, a runner with an example
invocation, and the result fields. Return the ordinary controls as soon as they finish. When the bundle arrives,
verify its checksum, apply the patch in a separate worktree, build and qualify it here, then run controls and mixed
layouts from that same build. Forced layouts belong to this experiment. The production entry point `nparts=0`
becomes available with the M5 planner. Keep the raw accumulator handoff. Use a target of 500 sampled particles per
GPU batch subject to memory, and `50 × nthr` per CPU batch. Verify the batch and tile in every GPU part. Budget host
RAM and the card's VRAM separately on a discrete-GPU host.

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

## Verify placement under both OpenMP settings

Run the same feasible mixed layout twice. Start one invocation with `OMP_PROC_BIND` and `OMP_PLACES` unset. Start
the other with `OMP_PROC_BIND=close OMP_PLACES=cores` in the launching shell. Keep part count, routes, seed, input,
memory shares and the site's allocation fixed. Use the scratch runner's placement instrumentation as soon as
available. Repeat on the production typed-lane revision when supplied. Its bgal fixture uses two GPU and four CPU
lanes at 6 and 12 parts if the host can admit them (bgal uses `nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1`).

- Save each worker's assigned CPU set, its launch mask **before** its first OpenMP region, and the
  `Cpus_allowed_list` of each active thread from `/proc/<pid>/task/<tid>/status` during compute. Record the
  corresponding master threads and intervals. A process leader's mask alone leaves worker placement unverified.
- Every active worker thread must stay within its lane's set. Simultaneously active lanes must occupy disjoint cores
  and leave the master's cores available. Check physical-core IDs against topology where SMT siblings are present.
  Preserve the first offending iteration, lane, PID, TID, expected set and observed mask.
- On the integrated planner, run `nparts=0 ngpus=1 ncpus=8` without `nthr`, `mlx` or `ncunits` on the master
  command. Use region-entry team sizes and overlapping compute intervals across master and workers to verify the
  eight-thread cap. Repeat at `ngpus=0` to check that the GPU probe and GPU calls are skipped. For the M5 team's
  device-refusal test, use its scratch override that budgets less than one GPU tile. Verify that the worker logs
  the reason and fits its CPU fallback within the lane's host share.

Verify that project ranges cover every row once, including inactive rows, that each part contributes exactly one
accepted result and each sampled particle is matched once in its assigned half. Check the observed route in each
worker's BENCH record. Preserve a logged GPU refusal and CPU fallback as a separate result. A wrong route, coverage
failure or overlapping Linux lane masks invalidates the affected timing. An unavailable mask or missing region
record leaves the corresponding placement or cap check open.

## Return to the maintainer

In `run_dir`, leave a short verdict, a table with one row per run, and the raw evidence. Include dataset and seed,
executable and patch revisions, lane counts × threads of each kind, part count, route requested and observed, batch
and tile sizes, median dense-iteration and complete wall times, iteration count, peak node and device memory, final
FSC 0.143 resolution and paths to logs. Keep the master and worker logs, BENCH records and memory CSVs. Mark missing
measurements explicitly. Give the maintainer the directory path and any failed command with its log. Give separate
verdicts for strep throughput and for placement under each binding setting. Include the mask and team evidence, plus
whether the raw handoff or an idle GPU lane dominated the end of an iteration.

The [mixed-lanes design](../mixed_cpu_gpu_parts.md) records the experiment and acceptance decisions. The
[MLX qualification guide](../../../for_developers/guides/blackwell_test_handoff.md) describes the device suites.
