# The mixed-lanes experiment bundle

A scratch patch and its tools for measuring layouts of GPU lanes and CPU lanes on one machine
([the plan](../../mixed_cpu_gpu_parts.md), section 8: the measurement block). The M5 Ultra's run `mixed_m5` wrote it
on 2026-12-14 and measures with it; the M2 Ultra and the Blackwell workstations can use the same patch, so every
machine measures the same experiment. It is for measurement only: it is never merged, and SIMPLE's production code
does not contain it.

| File | What |
| --- | --- |
| `mixed_lanes.patch` | the patch (595 lines, five files, one of them new); its SHA-256 is in `mixed_lanes.patch.sha256` |
| `run_layout.sh` | one `solve3D` run of a layout, or an ordinary control, in a new directory |
| `check_coverage.py` | fails when a part is missing, a particle is matched twice or not at all, a half differs from the master's, or a part ran on the wrong route for its lane |
| `block_table.py` | one table row a run: dense-iteration median and sum, rate in total and per thread, the device's busy share of the fill (`dbusy`), memory peaks, routes, final FSC |
| `corebusy.c` | macOS only: busy seconds per core kind over a run |

## What was checked, and where

On the M5 Ultra (Metal), at SIMPLE `130961d73` with mlx-fortran `2b19d74a`:

- The patch applies to that commit, the patched tree builds, and the fast gate passes (15 of 15).
- Without a layout file a patched build runs as the unpatched one.
- A smoke run on beta-galactosidase with one GPU lane and one CPU lane of 10 threads and four parts: every one of
  its 110 iterations passed `check_coverage.py`, the GPU lane's parts took the GPU route and the CPU lane's the CPU
  route, and a freed lane took the next part.
- `check_coverage.py` returns 1 on a record doctored with a gap, with a duplicate and with a wrong half.

Not checked: Linux and CUDA. `run_layout.sh` was written for this bundle from the M5's own driver and has not been
run on Linux; its GNU `time` branch is untested. The patch pins no lane to cores: on Linux, parts that run at once
may share cores unless the shell that starts the run arranges otherwise.

## Apply and build

From the root of a clean checkout of `130961d73` (a later commit may need the hunks placed by hand):

```bash
(cd doc/implementation_notes/rejected/mixed_cpu_gpu_parts/bundle && shasum -a 256 -c mixed_lanes.patch.sha256)
```

```bash
patch -p1 < doc/implementation_notes/rejected/mixed_cpu_gpu_parts/bundle/mixed_lanes.patch
```

Where `shasum` is missing, `sha256sum -c` reads the same file. The patch adds
`src/utils/qsys/simple_mixed_lanes.f90`, so run CMake again before `make`, then install and run the fast gate. Keep
the patched tree apart from any tree you commit from, and undo the patch with `patch -R -p1` afterwards.

On macOS, build the core-kind tool once:

```bash
clang -O2 -o corebusy doc/implementation_notes/rejected/mixed_cpu_gpu_parts/bundle/corebusy.c -framework CoreFoundation -framework IOKit
```

## What the patch does

It acts only when a file `mixed_lanes.txt` is in the run's directory (or up to three directories above the
process's) and its lanes add up to the run's `ncunits`. The file holds one key and value a line:

```text
gpu_lanes 3
gpu_nthr 5
cpu_lanes 3
cpu_nthr 5
endgame no
```

With it, the local controller:

- submits each unstarted part to the next free lane, the GPU lanes first, and rewrites the part's script with the
  lane's threads and route (`mlx=auto` on a GPU lane, `mlx=no` on a CPU lane);
- with `endgame yes`, starts no part on a CPU lane while fewer parts are left than there are GPU lanes;
- divides the GPU's memory among the layout's GPU lanes only, and gives a GPU lane a batch of 500 sampled
  particles instead of 50 a thread;
- writes, in the stage's directory, a lane record a part (`MIXED_LANE_PART_<part>.txt`), the sample and halves of
  the master and of every part (`COVERAGE_ITER<i>_PART<p>.txt`, part 0 the master's), each part's lane and times
  (`LANE_ASSIGN.txt`) and a balance line a scheduling phase (`LANE_BALANCE.txt`, also in the log: the parts' walls,
  each lane's busy fraction and its idle seconds after its last part);
- adds to a part's `REFINE3D_BENCH` record its lane kind, its lane and its rate (sampled particles matched a
  second, in total and per thread).

No command-line key and no environment variable is added: the layout file is the only input.

## Runs

Give `nparts = K × lanes` and `ncunits = lanes`, where K is the parts a lane and lanes are the GPU and CPU lanes
together, and `mlx=yes` (the master's route). `LANES` holds the GPU lanes, their threads, the CPU lanes, their
threads and the end-game rule. `$PREFIX` is the patched build's install directory.

A mixed layout, three GPU and three CPU lanes of 5 threads at K = 3:

```bash
LANES="3 5 3 5 no" ./run_layout.sh runs/bgal_g3c3x5_k3 $PREFIX bgal.simple nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1 nparts=18 ncunits=6 nthr=5 mlx=yes
```

A GPU-only layout, two lanes of 5 threads, the other cores idle:

```bash
LANES="2 5 0 0 no" ./run_layout.sh runs/bgal_g2x5 $PREFIX bgal.simple nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1 nparts=2 ncunits=2 nthr=5 mlx=yes
```

A CPU-only layout, six lanes of 5 threads:

```bash
LANES="0 0 6 5 no" ./run_layout.sh runs/bgal_c6x5 $PREFIX bgal.simple nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1 nparts=6 ncunits=6 nthr=5 mlx=yes
```

The reference, today's layout, with no layout file:

```bash
./run_layout.sh runs/bgal_ref $PREFIX bgal.simple nsample=1500 mskdiam=180 pgrp=d2 pgrp_start=c1 nparts=3 ncunits=3 nthr=10 mlx=yes
```

Streptavidin takes `nsample=5000 mskdiam=85 pgrp=d2 pgrp_start=c1`. The project file is copied into the run's
directory; its particle stacks must resolve on the machine. Then, for any number of runs:

```bash
python3 check_coverage.py runs/bgal_g3c3x5_k3
```

```bash
python3 block_table.py runs/bgal_ref runs/bgal_g3c3x5_k3
```

## Reading the results

- Compare layouts on the median wall of the dense iterations (`med_dns`), from runs of one build on an idle
  machine, in alternating order. The whole-run wall includes stages that do not differ between layouts.
- Every part of every iteration is a new process on today's script path, and its start-up is charged to the
  layout. On Metal that is about 0.1 s a part. On CUDA with a filled kernel cache it was 0.7 s against about 2 s of
  table fill a part and iteration, so layouts with many parts look worse there than they will on resident lanes
  ([plan](../../../completed/qsys_resident_lanes.md)). Report each part's start-up beside its fill, and leave the choice of K
  to the resident lanes.
- No GPU lane of one host thread: it starves the lane (13.2 s a dense bgal iteration on the M5 against 1.41 s for
  three lanes of 10 threads) and is not a layout worth scheduling.
- On CUDA, record whether NVIDIA's Multi-Process Service runs: without it the processes on one card take turns.
