# The planned layout (`nparts=0`): checks on the M2 and a Blackwell

Written on 2026-12-14 for sessions on the M2 and on one Blackwell. The tree holds the resources subsystem
([policy](../../policies/resources_policy.md), [report](../completed/resources_subsystem_report.md), section 9) with its layout
rule: as many lanes as the charged memory holds, at most one per five cores, the cores split evenly, no cores kept
for the master, GPU lanes first and the other lanes on the CPU, one part per lane.

So far it has been built and run only on Linux without MLX (dell2: fast gate, `unit_parallel`, one planned bgal
`solve3D` on three CPU lanes). Nothing below has been checked anywhere:

1. the tree builds and qualifies with MLX on, on Metal and on CUDA;
2. the plan chooses GPU lanes, and each part takes its lane's route;
3. how the planned layout's speed compares with the best ordinary layout on the same machine;
4. on a Blackwell, how many lanes and how many host threads the GPU can use, and so whether cores are left for
   CPU lanes.

Do sections 1 to 3 on both machines and section 4 on the Blackwell. Section 1's build fix is the only code change
asked for. Do not change the layout rule or its constants: return the numbers, and the M5 session changes the rule.

## Prepare the host

Work from an isolated checkout of this commit, with the site's Release configuration. Set `backend` to `metal` on
the M2 and to `cuda` on the Blackwell (its CUDA and cuDNN environment loaded, one Blackwell GPU visible).

```bash
set -euo pipefail
backend=metal
if [[ ! -f build/CMakeCache.txt ]]; then
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DUSE_MLX=ON \
        -DUSE_GTK=OFF -DCMAKE_INSTALL_PREFIX="$PWD/build"
fi
build_dir=$(cd build && pwd -P)
mkdir -p "$HOME/agent_runs"
run_dir=$(mktemp -d "$HOME/agent_runs/planned-layout.XXXXXXXX")
git rev-parse HEAD > "$run_dir/simple-revision.txt"
git status --short --branch > "$run_dir/tree.txt"
cmake --build "$build_dir" --parallel 8 > "$run_dir/build.log" 2>&1
bash scripts/run_fast_gate.sh "$build_dir" > "$run_dir/fast-gate.log" 2>&1
cmake --install "$build_dir"
TMPDIR="$run_dir" bash scripts/run_mlx_qualification.sh "$backend" "$build_dir"
export SIMPLE_PATH
SIMPLE_PATH=$(sed -n 's/^CMAKE_INSTALL_PREFIX:PATH=//p' "$build_dir/CMakeCache.txt")
export PATH="$build_dir/production:$SIMPLE_PATH/bin:$SIMPLE_PATH/scripts:$PATH"
export SIMPLE_QSYS=local
(cd "$run_dir" && simple_test_exec test=unit_parallel > unit-parallel.log 2>&1)
(cd "$run_dir" && simple_test_exec test=unit_pftc_align2D3D > unit-pftc.log 2>&1)
(cd "$run_dir" && simple_exec prg=info_machine > info-machine.log 2>&1)
```

Record the machine beside these: cores (by performance level on the M2; `lscpu -e` and `Cpus_allowed_list` on
Linux), memory, the GPU and its memory, the driver and CUDA version, whether the Multi-Process Service runs, and
the load. Time runs only while the machine is otherwise idle.

## 1. Build and qualify

The block above is the check. If the build fails with MLX on, fix it here and keep the fix small. The two files
whose merge with master was not compiled with MLX are `src/main/mlx/simple_gpu_device.f90` and
`src/main/strategies/search/simple_matcher_ptcl_batch.f90`; a failure elsewhere is still yours to fix. Run
`scripts/house/align_fortran_decls.py` on each `.f90` you touch and `python3 scripts/simple_check.py all`. Do not
commit; leave the fix in the tree and write it out with `git diff > "$run_dir/build-fix.diff"`.

Expected: the fast gate 15 of 15, `unit_parallel` 8 groups with the suite `resource plan` at 260 checks, and the
backend's qualification as on master.

## 2. What the plan chooses

Runs use the runner and the table tool of the mixed-lanes bundle, which need no patch for these runs:
`doc/implementation_notes/rejected/mixed_cpu_gpu_parts/bundle/run_layout.sh` and `block_table.py`
([its README](../rejected/mixed_cpu_gpu_parts/bundle/README.md)). Each run takes a fresh directory and copies the project.
Use each set's saved starting project and check that its particle stacks resolve on the host. bgal takes
`nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1`, strep `nsample=5000 mskdiam=85 pgrp=d2 pgrp_start=c1`.

```bash
bundle=doc/implementation_notes/rejected/mixed_cpu_gpu_parts/bundle
SIMPLE_SEED=1 bash $bundle/run_layout.sh "$run_dir/bgal_plan_1" "$SIMPLE_PATH" /path/to/bgal.simple \
    nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1 nparts=0
```

`nparts=0` refuses `nthr`, `mlx` and `ncunits`; `ncpus` and `ngpus` cap what the plan may use. From the run:

- **The layout.** `grep 'RESOURCES' solve3D.log | sed 's/RESOURCES [0-9]*:/RESOURCES:/' | sort | uniq -c` gives
  lines such as
  `RESOURCES: 3x5 GPU + 3x5 CPU, parts 6, admitted 6, host .../... GB, device .../... GB`. Record the layout
  of each stage. Lanes times threads must not exceed the cores, and a team is at least five threads unless the
  plan has one lane.
- **The lanes' kinds.** `1_solve3D/ALLOCATION_ITER001_PART<n>.txt` holds each part's lane: the GPU lanes are the
  first lanes, and `GPU lanes` in a GPU lane's record is their number.
- **The routes.** In `1_solve3D/BENCH/REFINE3D_BENCH_PART<n>.txt`, `match3D compute route` of a dense pass
  (`match3D refine mode : prob`) is `GPU ...` for a part on a GPU lane and `CPU (mlx=no)` on a CPU lane. A part on
  a GPU lane that reports the CPU route in a dense pass is a finding: record the route line with its reason.
- **Memory.** In `BENCH/RESOURCES_BENCH*.txt` every record with a measured value has
  `resources measured over estimate`; with the safety factor on the same record, no measured value may exceed the
  charged estimate. Record the largest ratio per role (part, master, final) and `node_pk` of the table.
- **The result.** The final FSC 0.143 resolution lies in the reference range: 3.886 to 5.022 Å for bgal, 2.984 to
  3.710 Å for strep.

Then the same run under caps, to see the plan follow them: once with `ngpus=0` (every lane on the CPU), once with
`ncpus` at half the cores.

## 3. Speed against the ordinary layouts

Ordinary layouts are positive `nparts` with `ncunits`, `nthr` and `mlx=yes`, as before the planner:

```bash
SIMPLE_SEED=1 bash $bundle/run_layout.sh "$run_dir/bgal_g3x10_1" "$SIMPLE_PATH" /path/to/bgal.simple \
    nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1 nparts=3 ncunits=3 nthr=10 mlx=yes
```

1. Run GPU-only layouts of `n` parts with `nthr` the cores over `n`, rounded down, for every `n` from 2 up to the
   cores over 5 that the GPU's memory holds. Run each once.
2. Take the fastest by `med_dns` of `python3 $bundle/block_table.py <run dirs>` (the median wall of a dense
   iteration). Run it and the planned layout three times each, alternating, starting with the ordinary one.
3. The repeat spread of a layout is its largest `med_dns` less its smallest, over their mean. The planned layout is
   faster or slower only when the medians of the two triples differ by more than twice the larger spread;
   otherwise report them as equal.
4. Repeat steps 1 to 3 on strep.
5. If a set of realistic size is on the machine (tens of thousands of sampled particles per iteration), run step
   2's pair once on it. On the two small sets the master's reprojection and assembly are a quarter to a third of
   an iteration, so a layout shows only part of its difference there.

## 4. On the Blackwell: what the GPU can use, in lanes and in threads

This section decides whether a node gets CPU lanes beside its GPU lanes. On the M5 a core fills about 1.7 times
more particles on a GPU lane than on a CPU lane, and a GPU lane's rate per thread is the same at 5 and at 10
threads, so there every core belongs on a GPU lane. CPU lanes pay only for cores the GPU lanes cannot use, and
two sweeps find those. Run both on bgal and on strep, GPU-only (`mlx=yes`), each layout once, in the order below
and then the largest and the smallest of each sweep again for the spread.

- **Lanes at five threads.** `n = 1, 2, 3, 4, 6, 8` parts with `nparts=n ncunits=n nthr=5`, as far as the card's
  memory goes.
- **Threads at a fixed lane count.** Take `g`, the most lanes of the first sweep that still gained, at most 4.
  Run `nparts=g ncunits=g` with `nthr = 5, 10, 20` and, where the cores allow, 30.
- **A CPU lane.** One run of `nparts=g ncunits=g nthr=5 mlx=no` and one at `nthr=10`.

If the Multi-Process Service is available, run the lane sweep once with it and once without, and say which every
run used.

From `block_table.py` record `rate` (sampled particles per second of a dense iteration), the rate per thread
(`rate` over lanes times threads), `gpu_pk` and `dbusy` for each run. `dbusy` is the parts' seconds inside the
library's evaluations (`GPU device wait (s)` of a part's record) summed over parts, over the slowest part's table
fill: near 1 or above, the device is working or queued for the whole fill and is the limit; well below 1, it idles
and the host is. Report:

1. **The lane saturation**: the lane count after which `rate` grows by less than twice the spread, beside the GPU
   lanes the plan chose in section 2.
2. **The thread saturation**: the total threads on GPU lanes (lanes times threads) after which `rate` grows by
   less than twice the spread, or `not reached` with the largest total run.
3. **The crossing**: the first team size at which a GPU lane's rate per thread falls below the CPU lane's rate per
   thread at five threads, or `not reached`.
4. **The cores left over**: the node's cores less the threads the GPU lanes can use, which is the smaller of the
   thread saturation and the lane saturation times the crossing's team (one of them alone when the other was
   not reached). Above zero, this node is a case for CPU lanes beside GPU lanes; at zero, or with both not
   reached, it runs GPU lanes only.

Do not act on the answer here. The rule's choice between one lane kind per run and both is made from this table.

## What to return

Leave everything in `run_dir` and give the maintainer its path:

- `verdict.md`: one line per numbered question at the top of this note, with the answer or `not run`;
- the `block_table.py` table of every run, with the layout line of each planned run beside its row;
- the machine record, `tree.txt`, the logs of the block above, and `build-fix.diff` when there is one;
- every failed command with its log. A run that failed stays; do not rerun it into the same directory.

Say plainly which of the four questions were answered on this machine and which were not.
