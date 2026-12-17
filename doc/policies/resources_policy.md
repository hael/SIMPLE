# Resources policy

## Purpose and scope

The resources subsystem (`src/main/resources/`) is the one owner of every number about cores, threads, memory
shares and GPUs for distributed `refine3D` and the `refine3D` stages of `solve3D` on one node. It surveys the node,
estimates what each step needs from size functions owned beside the allocations they describe, records each
estimate beside the peak measured in the same process, and with `nparts=0` plans the run's lanes, threads, part
count and memory shares while the run goes. Other programs (`refine2D`, `reconstruct3D` as a program of its own,
`make_cavgs`, the stream) keep their own rules until they are moved here, one client at a time.

## The keys

- `nparts=0` asks `refine3D` or `solve3D` for a planned layout. The master then refuses `nthr`, `mlx` and
  `ncunits` before it reads anything else (`check_plan_keys`): the plan owns them. Only the local backend takes
  `nparts=0`.
- `ncpus` caps the CPU threads of the whole run, master and parts together; absent or 0, every processor the
  process may run on.
- `ngpus` caps the GPUs; absent, every usable one; 0, the CPU route everywhere, and the GPU is never looked at.
- Without `nparts=0` nothing here decides anything: the survey (without looking at the GPU), the estimates and the
  records run, and the legacy rules (`set_master_num_threads`, `rec3D_master_nthr`, `ptcl_buffer_budget`,
  `gpu_budget` divided by `nparts`) stay as they were.

## The parts

| Type or module | What it owns |
| --- | --- |
| `node` (`simple_node.f90`) | the survey: processors, core kinds, physical memory, memory in use, the process's own footprint, the cgroup v2 headroom on Linux, and the GPU when asked (`gpu_device`: usable, memory, largest buffer, whether it shares host memory) |
| `allowance` (`simple_node.f90`) | the node under `ncpus` and `ngpus`: host memory is the headroom (free memory plus the process's own footprint, or less under a cgroup limit) less 10 % of physical memory |
| `demand` (`simple_resource_demand.f90`) | what one process of one role needs: named host and device terms, each fixed, per batch particle or per thread |
| `simple_refine3D_demand.f90` | the estimators of a part's iteration, the master's iteration and the native final; `plan_refine3D`, `admit_refine3D`, and `plan_cores` (a layout of cores and GPU alone) |
| `resource_plan` (`simple_resource_plan.f90`) | the decisions, made by pure type-bound procedures from an allowance and demands |
| `allocation_record` (`simple_allocation_record.f90`) | a part's allocation as text, carried in its resident lane's JOB and read back by the part |
| `simple_resource_records.f90` | the `RESOURCES` bench records |
| `qsys_lanes` (`src/utils/qsys/simple_qsys_lanes.f90`) | the lane table: plain data the resident lanes start from and the controller sends parts to; it knows no GPU, matcher or memory |

Constants are in `src/defs/simple_defs_resources.f90`: the reserves (10 % of host memory, 4 GiB of device memory
per GPU lane), the safety factors per role, the headroom of 1.05 on them, one part per lane, and the least
threads of a lane's team (five). No constant caps the GPU lanes: device memory does. A machine whose GPU is
measured to saturate at fewer lanes than its memory holds gets one cap on the GPU lanes, nothing else.

## Sizes stay beside their allocations

A step's estimate only adds sizes up. Every size is a function in the module that allocates what it describes
(`reconstructor_accum_bytes`, `polarft_refs_bytes`, `imgbatch_bytes`, `shiftmap_work_bytes`, ...), tested against
the bytes that module really allocates, at two sizes; where the allocation is a local or a buffer of another
language, the allocation uses the same function or the tester checks the closed form against the allocation
statement. A change of an allocation and of its size is one edit. A new client adds its estimator next to
`simple_refine3D_demand.f90`, built from such functions, never from expressions of its own.

## Kinds of measurement and the records

Every estimate is written beside its measured value, and every measured value names its kind:

- a part: the lifetime high-water mark of its process (a worker lives one iteration), of its footprint on macOS
  or its resident set on Linux;
- the master: the largest interval peak of its iteration's phases, each phase closed by a boundary marker;
- the native final: its interval peak;
- the GPU: MLX's allocator peak and the size of its cache of freed buffers, as the devices note them.

A value that was not measured is -1 with the kind `missing`; a gate that needs it is unverified, never passed. On
macOS the footprint counts MLX's buffers and keeps freed memory, so a footprint is compared with the host and
device terms together, and a later phase's peak includes what an earlier phase freed. The records are
`BENCH/RESOURCES_BENCH.txt` (the survey, the plan of each iteration, the master and the native final) and
`BENCH/RESOURCES_BENCH_PART<n>.txt` (each part, with the allocation it read). Each holds the terms, the estimate,
the safety factor, the charged estimate, the measured value and its kind, their ratio and the largest term.

## The safety factor

S of a role is the largest measured/estimated ratio over a measurement block's verified records, times 1.05,
at least 1.0. The plan charges S times the estimate. An S above 1.5 means a missing term: find it, give it a size
function beside its allocation, and remeasure; never raise S instead.

## The planned layout

- The lanes are as many as the charged memory holds, at most one per five cores (one lane on a smaller node).
  `plan_refine3D` tries that many first and one fewer while the charged estimates exceed the headroom, with the
  demands made anew at each count's team and particles per part.
- The cores are split evenly over the lanes: every lane has the same team. No lane is pinned: the lanes start
  unmasked and the operating system spreads their threads, so that no lane runs on shared physical cores while
  another has cores to itself (consecutive CPU blocks did that where the hyperthread siblings are numbered after
  all physical cores; measured 2026-12-16, `doc/implementation_notes/planned/local_backend_resident.md`).
- The master reserves no cores. It and the lanes compute in turn (reprojection and assembly on the master, the
  matching and the gridding in the parts), so each has every core of the allowance; the master's memory stays
  charged while the parts run.
- GPU lanes come first: when the allowance has a GPU and the step a GPU route, as many of the lanes as memory
  holds are GPU lanes, the others CPU lanes. A GPU lane's device share (the device over the GPU lanes, less the
  reserve) must hold its charged device demand and its MLX cache limit (one more working set of its device
  demand); on shared memory both are charged to the host as well, and a GPU lane becomes a CPU lane while the
  lanes' charged estimates exceed the headroom.
- The part count is one per lane admitted at the start, fixed for the run (a `solve3D` stage is one run). The
  parts are of equal size, so in a layout of both kinds the slower kind sets the wait; more parts than lanes,
  handed out as lanes free, wait for lanes that stay resident (`doc/implementation_notes/completed/qsys_resident_lanes.md`).
- Before each iteration's sigma2 preparation the plan re-estimates the iteration against the node's headroom
  now and admits as many lanes as fit, in lane order (the GPU lanes first), never more than at the start; the
  controller starts parts only on admitted lanes. An iteration that admits none stops with the charged estimates, the headroom and the largest term.
- When the controller sends a part to a lane, the part's JOB carries the lane's allocation record as text: lane
  kind, threads, cores, host and device shares, GPU lanes admitted, batch and MLX cache limit. The part reads it
  from its JOB: its particle buffer budget is the host share, its GPU
  budget divides the card by the GPU lanes admitted and caps MLX's cache at the limit, and its `RESOURCES` record
  echoes the record. A part takes its route from its record's lane kind: a GPU lane runs `mlx=auto`, so a refused
  device falls back to the CPU route inside its host share; a CPU lane runs `mlx=no`.
- `solve3D` with `nparts=0` gives each `refine3D` stage `nparts=0` and its caps, so each stage plans itself. The
  children that do not plan (symmetry search, reconstructions, reprojection, the native final) take one layout of
  the node's cores and GPU under the caps, made when the master starts. It charges no memory: those steps size
  their own buffers, and a `refine3D` demand at the native box would refuse a large set that the legacy layout runs.

## Tests

- `simple_test_exec test=unit_parallel suite=resource_plan`: the survey, the demand, the planner on synthetic
  nodes (the M5, a 96-core workstation with a 47.8 GiB card, a 16-core Linux box without GPU, each also capped to
  eight cores, without the GPU and with half its memory in use), planted breaches the plan's own check must catch,
  admission, and the lane table and the allocation records its lanes carry. `test=unit_parallel suite=qsys_resident`
  checks a record carried in a JOB frame and the command line's even table; `test=forked_process` runs real lanes.
- `suite=particle_memory`, and the exact size tests beside their owners (`unit_reconstruction`,
  `unit_pftc_align2D3D`).
- On a real run, every part's echoed allocation equals its lane's record in the master's table, no verified record is above its
  charged estimate, and each iteration's master team plus its admitted lanes' threads stays within `ncpus`.
