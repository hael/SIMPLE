# Blackwell 1 · Qualify real-data CUDA and measure bgal throughput

Your job is to establish whether CUDA runs the intended matching and reconstruction steps on real data, then measure
how many host threads this GPU needs on beta-galactosidase (bgal). A lane is a worker process slot with its own
threads and memory. In a mixed iteration some lanes match whole particle ranges on the CPU while others use the GPU.
The M5 owns production resource planning.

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
run_dir=$(mktemp -d "$HOME/agent_runs/mixed-bw1.XXXXXXXX")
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

## Start now with paired real-data controls

Use each dataset's saved starting project and check that its particle stacks resolve on this host. Record the input
path, project checksum, row count, stack identities and full invocation. Work on fresh project copies in separate
run directories. For bgal use `nsample=1500 mskdiam=180`, for strep `nsample=5000 mskdiam=85`. Both use
`simple_exec prg=solve3D` with `pgrp=d2 pgrp_start=c1 memreport=yes`. Start with `SIMPLE_SEED=1`.

In a fresh per-run directory set `project` to its writable input copy, `parts` to a feasible positive part count and
`threads` to the threads per part. For the first GPU control use the command below. Run its CPU partner from a
second fresh copy with `mlx=no` and otherwise identical arguments. This is the bgal command.

```bash
SIMPLE_SEED=1 simple_exec prg=solve3D projfile="$project" \
    nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1 \
    nparts="$parts" nthr="$threads" mlx=yes memreport=yes > solve3D.log 2>&1
```

On both bgal and streptavidin (strep), start with one CPU/GPU pair at the same part and thread counts. Use the
3-part × 10-thread reference if it fits, otherwise scale it to this host and record the choice. Check dense worker
routes, GPU budget and tile records, reprojection and PCG routes where used. Capture final FSC 0.143 resolution,
wall time, peak memory and bytes transferred per part. The reference ranges are 3.886–5.022 Å for bgal and
2.984–3.710 Å for strep. Investigate a failed control before interpreting a speed comparison.

Repeat the homogeneous GPU control on bgal for spread. Run bgal with the same parts but `ncunits=1` to measure one
active slot. Keep these qualification results even if the experiment bundle is still pending.

## Run the bgal mixed sweep

A first bundle is in [bundle/](bundle/README.md): the M5's patch, runner and checks, verified on Metal only. It is
untested on Linux and CUDA and pins no lane to cores; use it for layouts whose lanes need no pinning, and report what
it needed to build and run here.

The M2 developer will supply the scratch patch, its SIMPLE and mlx-fortran base revisions, a runner with an example
invocation, and the result fields. Return the ordinary controls as soon as they finish. When the bundle arrives,
verify its checksum, apply the patch in a separate worktree, build and qualify it here, then run controls and mixed
layouts from that same build. Forced layouts belong to this experiment. The production entry point `nparts=0`
becomes available with the M5 planner. A scratch GPU slot uses `mlx=auto` with a target batch of 500 sampled
particles, subject to memory. A CPU slot uses `mlx=no` and `50 × nthr`. Verify observed batch, route and memory for
each slot. Budget concurrent GPU workers against this card's VRAM and concurrent processes against the available
host memory.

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

Verify that project ranges cover every row once, including inactive rows, that each part contributes exactly one
accepted result and each sampled particle is matched once in its assigned half. Check the observed route in each
worker's BENCH record. Preserve a logged GPU refusal and CPU fallback as a separate result. A wrong route, coverage
failure or overlapping Linux lane masks invalidates the affected timing. Check per-thread CPU masks inside active
compute regions on this Linux host.

## Return to the maintainer

In `run_dir`, leave a short verdict, a table with one row per run, and the raw evidence. Include dataset and seed,
executable and patch revisions, lane counts × threads of each kind, part count, route requested and observed, batch
and tile sizes, median dense-iteration and complete wall times, iteration count, peak node and device memory, final
FSC 0.143 resolution and paths to logs. Keep the master and worker logs, BENCH records and memory CSVs. Mark missing
measurements explicitly. Give the maintainer the directory path and any failed command with its log. State whether
CUDA qualified on each dataset and which bgal mix, if any, deserves independent confirmation. Include the GPU rate
curve, CPU throughput per thread and whether raw accumulator I/O or the last slow part limits further splitting.

The [mixed-lanes design](../mixed_cpu_gpu_parts.md) records the experiment and acceptance decisions. The
[MLX qualification guide](../../../for_developers/guides/blackwell_test_handoff.md) describes the device suites.
