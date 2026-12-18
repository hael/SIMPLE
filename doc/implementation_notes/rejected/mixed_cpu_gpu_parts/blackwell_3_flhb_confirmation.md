# Blackwell 3 · Prepare FlhB and confirm whole-run performance

Your job is to give an independent verdict on the integrated mixed planner. It assigns whole parts to available CPU
or GPU worker slots on one node. The adoption question is whether it finishes complete `solve3D` runs sooner under
the same caps while preserving map quality. Start with local homogeneous controls while the M5 builds the planner
and the other machines explore layouts.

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
run_dir=$(mktemp -d "$HOME/agent_runs/mixed-bw3.XXXXXXXX")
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

## Start now with the three inputs

Use each dataset's saved starting project and check that its particle stacks resolve on this host. Record the input
path, project checksum, row count, stack identities and full invocation. Work on fresh project copies in separate
run directories. For bgal use `nsample=1500 mskdiam=180`, for strep `nsample=5000 mskdiam=85`. Both use
`simple_exec prg=solve3D` with `pgrp=d2 pgrp_start=c1 memreport=yes`. Start with `SIMPLE_SEED=1`. On bgal and strep
run a positive-`nparts` pair with `mlx=no` and `mlx=yes` at identical part and thread counts. Verify the actual
dense routes in BENCH before relying on CUDA for the larger dataset. Use `nparts=3 nthr=10` if it fits the host or
record an admissible local layout.

For the FlhB export gate locate `BestFlhBparticles.mrcs` and `deftab.txt` in the local dataset inventory (often
`~/data/exp_gate_FlhB`). Set `flhb_data` to their absolute directory. Build the project inside the run directory.
The distributed `proc/proc.simple` is empty. These commands keep the full stack in place and write the new project
under `run_dir`.

```bash
mkdir "$run_dir/flhb-input"
(
    cd "$run_dir/flhb-input"
    simple_exec prg=new_project projname=flhb dir=.
    simple_exec prg=import_particles projfile=flhb.simple mkdir=no \
        stk="$flhb_data/BestFlhBparticles.mrcs" deftab="$flhb_data/deftab.txt" \
        smpd=0.822 kv=300 cs=2.7 fraca=0.1 ctf=yes
    simple_exec prg=print_project_info projfile=flhb.simple > project-info.log
)
```

Verify 162,408 particles, box 288 and 0.822 Å/pixel. Check the stage-1 log for initialization independent of RELION
angles `e1`–`e3` in the defocus table. If that cannot be established, omit those angle fields in a run-local copy of
the table, retain the CTF fields, and re-import in a fresh run directory. Run all particles as the input population,
with `nsample=10000 mskdiam=155` for `solve3D`. Preserve the prepared project as the common starting point for fresh
copies.

Run local CPU-only and GPU-only pilots and repeated homogeneous controls. Collect whole-run wall including final
reconstruction, median dense wall, iteration count, maximum sampled node memory, device allocator peak and final FSC
0.143 in Å and shells. Set the FlhB resolution bounds from these local homogeneous controls before looking at mixed
results. Missing inputs block only the affected dataset.

## Confirm the integrated planner

1. Obtain the SIMPLE and mlx-fortran revisions carrying the M5 two-kind planner, and the candidate layout or
   selection rule from exploration. Record those revisions and qualify the build here. If production integration is
   pending, hand back the input and baseline evidence now. The forced-layout scratch build can establish
   feasibility, while the adoption verdict requires the integrated executable.
2. On this build, select the fastest eligible homogeneous layout for **each dataset** by complete-run pilot timing
   under the same CPU, GPU and memory allowances as the candidate. Compare a positive-`nparts` homogeneous control
   with a planned `nparts=0 ngpus=1` run. The planner supplies the worker settings. Record `ncpus` when using a cap
   and enforce the same allocation on the homogeneous control. Keep the control and candidate on this Blackwell with
   the same build, input and seed.
3. First check the planned path on bgal and strep uncapped for CPU, then with `ncpus=8`. Check each worker against
   its allocation record, the sum of overlapping active teams against the cap, and each measured peak against its
   charged estimate. Verify exactly one accepted result for each part, complete row coverage and each sampled
   particle matched once in its own half. Inspect actual GPU/CPU routes, fallback messages and disjoint Linux CPU
   masks. A fallback needs its own labelled result.
4. Screen on bgal and strep with seeds 1–4. Use homogeneous repeat variability to set the allowed paired FSC loss in
   shells. Before confirmation, write down the candidate, each control, quality margins, confirmation seeds and
   sample size. Keep those seeds independent of layout selection. Alternate control-first and candidate-first pairs
   and report every completed pair. Re-establish the control spread and quality bounds on a new build.

## Decide and return

Compute each pair's relative wall saving as `(control − mixed) / control`. On **each** of bgal, strep and FlhB
require the exact one-sided 95% sign-based lower bound for the median paired whole-run saving to exceed zero. Choose
enough independent pairs for that bound to be informative (four pairs cannot meet it even if all four win). Require
the median paired FSC loss to fall within the predeclared shell margin and every final FSC 0.143 crossing within its
dataset's bounds. Bgal's interval is 3.886–5.022 Å and strep's is 2.984–3.710 Å. Use the locally established FlhB
bounds. Check that peak node use stays below 90% of physical RAM. Investigate an out-of-range run with a fresh
repeat and retain both records.

In `run_dir`, leave a short verdict, a table with one row per run, and the raw evidence. Include dataset and seed,
executable and patch revisions, lane counts × threads of each kind, part count, route requested and observed, batch
and tile sizes, median dense-iteration and complete wall times, iteration count, peak node and device memory, final
FSC 0.143 resolution and paths to logs. Keep the master and worker logs, BENCH records and memory CSVs. Mark missing
measurements explicitly. Give the maintainer the directory path and any failed command with its log. Also return the
predeclared confirmation design, paired table and confidence bound **per dataset**, FlhB import and initialization
evidence, and a verdict for this host. A failed or inconclusive dataset leaves mixed execution opt-in.

The [mixed-lanes design](../mixed_cpu_gpu_parts.md) records the experiment and acceptance decisions. The
[MLX qualification guide](../../../for_developers/guides/blackwell_test_handoff.md) describes the device suites.
