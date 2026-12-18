# Resources policy

## Purpose and scope

The resources subsystem (`src/main/resources/`) is the one owner of every number about cores, threads, memory
shares and GPUs for distributed `refine3D` and the `refine3D` stages of `solve3D` on one node. It surveys the node,
estimates what each step needs from size functions owned beside the allocations they describe, records each
estimate beside the peak measured in the same process, and with `nparts=0` plans the run's lanes, threads, part
count and memory shares while the run goes. `refine3D` and `solve3D` are the template: the keys below mean the
same in every program that runs parts. The other programs (`refine2D`, `reconstruct3D` as a program of its own,
`make_cavgs`, the stream) already take the route and the threads from them, through the queue layer; they estimate
no part count until each has its own estimator here, one client at a time.

## The keys

Three keys lay a run out. Each is used as given, or estimated where it is left out.

- `mlx` names the route of every part of a run: `no` the CPU, `yes` the GPU, `auto` the GPU where the node has a
  usable one that holds the parts and the CPU otherwise. The default is `no` while the GPU route is developed. A
  run has parts of one kind only: they are of equal size and an iteration waits for the last one, so parts of two
  kinds run at the pace of the slower kind and cannot be balanced. Under `yes` a run without a usable GPU, or a
  part whose device refuses its pass, stops with the reason; under `auto` such a part takes the CPU route for that
  pass, and since the parts' shares and sizes are equal the others do too.
- `nparts` above 0 is the number of parts and is used as given. `nparts=0` asks `refine3D` or `solve3D` to
  estimate it from memory, on either route; only the local backend takes it. Without `nparts` a program runs in
  shared memory.
- `nthr` above 0 is the number of threads of each part and is used as given. Absent or 0 on the local backend,
  the cores the run may use are divided evenly over the parts that run at once, and what the division leaves over
  stays unused: that every part has the same parallel performance matters more than that every core is busy. On a
  cluster backend the master does not know the nodes its parts run on, and `nthr` is what the queue is asked for.
- `ncunits` is how many of the given parts run at once, all of them when absent. With `nparts=0` the parts are
  estimated and all run at once, so the master refuses `ncunits` before it reads anything else (`check_plan_keys`).
- `ncpus` caps the cores of the whole run, master and parts together; absent or 0, every processor the process
  may run on.
- `ngpus` caps the GPUs; absent, every usable one; 0, none, so that `mlx=yes` stops and `mlx=auto` takes the CPU.
  Under `mlx=no` the GPU is never looked at.

Who applies them: the queue layer (`qsys_env`) makes the lanes of a run with `nparts` given, as many as its parts
run at once, each of `nthr` threads or of the divided cores, and writes the lane's threads and the run's `mlx` into
every part's command line. A program that fixes its parts' threads itself (the one thread of `scale_project`'s
parts, a caller that passes `qsys_nthr`) keeps them. A parent that writes a child's command line passes the
threads that were given, or `nthr=0` with its `ncpus` for a count that was left out, so that the child divides
the cores as its parent did (`final_rec_layout`, the final reconstruction). With `nparts=0` the planned layout
below makes the lanes instead. With `nparts` given the plan
decides nothing: the survey (without looking at the GPU), the estimates and the records run, the master's threads
(`set_master_num_threads`, `rec3D_master_nthr`) and the particle buffer (`ptcl_buffer_budget`) stay as they were,
and no estimate stops or shrinks a layout the command line gave. A part's share of the device is one rule on both
paths (`gpu_budget`): the device over the parts that run at once, less the runtime's reserve.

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

Constants are in `src/defs/simple_defs_resources.f90`: the reserve of 10 % of host memory, the safety factors
per role, the headroom of 1.05 on them, one part per lane, and the least threads of a lane's team where `nthr` is
not given (five). What a part's runtime takes of the device beside its arrays has one owner, `gpu_runtime_reserve`
in `simple_gpu_budget.f90`: 4 GiB where the device's memory is the host's, 1 GiB on a card with its own memory;
the plan and a part's budget both use it. No constant caps the GPU lanes: device memory does. A machine whose GPU
is measured to saturate at fewer lanes than its memory holds gets one cap on the GPU lanes, nothing else.

## Sizes stay beside their allocations

A step's estimate only adds sizes up. Every size is a function in the module that allocates what it describes
(`reconstructor_accum_bytes`, `polarft_refs_bytes`, `imgbatch_bytes`, `shiftmap_work_bytes`, ...), tested against
the bytes that module really allocates, at two sizes; where the allocation is a local or a buffer of another
language, the allocation uses the same function or the tester checks the closed form against the allocation
statement. A change of an allocation and of its size is one edit. A part whose particles are prepared and inserted
on the GPU (`refine3D_part_demand`, `l_card`) has no host walk, planes or records: the host term is the half
lattice that comes down, the device terms the insertion's work (`rec_insert_work_bytes`) and, inside the resident
bytes the part reports, the observations it kept. A new client adds its estimator next to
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

- The route comes first, from `mlx`. `no`: CPU lanes. `yes`: GPU lanes, and no plan where the allowance has no
  usable GPU or the device does not hold one part. `auto`: GPU lanes where the allowance has a GPU that holds at
  least one part, CPU lanes otherwise. Every lane of a plan is of that one kind.
- The lanes are as many as the charged memory holds: at most one per `nthr` cores where `nthr` is given, one per
  five cores otherwise (one lane on a smaller node). `plan_refine3D` tries that many first and one fewer while the
  charged estimates exceed the headroom or the device, with the demands made anew at each count's team and
  particles per part.
- Every lane has the same team: `nthr` where given, the cores divided evenly over the lanes otherwise, the
  remainder unused. No lane is pinned: the lanes start unmasked and the operating system spreads their threads, so
  that no lane runs on shared physical cores while another has cores to itself (consecutive CPU blocks did that
  where the hyperthread siblings are numbered after all physical cores; measured 2026-12-16,
  `AI_notes/notes/planned/local_backend_resident.md`).
- The master reserves no cores. It and the lanes compute in turn (reprojection and assembly on the master, the
  matching and the gridding in the parts), so each has every core of the allowance; the master's memory stays
  charged while the parts run.
- A GPU lane's device share (the device over the lanes, less the runtime's reserve) must hold its charged device
  demand and its MLX cache limit (`gpu_cache_cap`: one more working set of its device demand); on shared memory both
  are charged to the host as well. The device demand is the reference bank in both forms and the work a match puts
  in flight with every chunk of the screen in flight (`match_work_bytes`, from the parameters, through the size
  functions the matching device sizes itself by), never the work share's cap. Where the device or the headroom does
  not hold them, the plan has fewer lanes with larger teams.
- The part count is one per lane admitted at the start, fixed for the run (a `solve3D` stage is one run). More
  parts than lanes, handed out as lanes free, wait for lanes that stay resident
  (`AI_notes/notes/completed/qsys_resident_lanes.md`).
- Before each iteration's sigma2 preparation the plan re-estimates the iteration against the node's headroom
  now and admits as many lanes as fit, never more than at the start; the controller starts parts only on admitted
  lanes. An iteration that admits none stops with the charged estimates, the headroom and the largest term.
- When the controller sends a part to a lane, the part's JOB carries the lane's allocation record as text: lane
  kind, threads, cores, host and device shares, GPU lanes admitted, batch and MLX cache limit. The part reads it
  from its JOB: its particle buffer budget is the host share, its GPU
  budget divides the card by the GPU lanes admitted and caps MLX's cache at the limit, and its `RESOURCES` record
  echoes the record. A part's route is the `mlx` on its command line, which the master sets for the run: the key as
  given where the plan is on the GPU, `no` where it is on the CPU.
- `solve3D` with `nparts=0` gives each `refine3D` stage `nparts=0` with the caller's `nthr`, `mlx` and caps, so
  each stage plans itself. The children that do not plan (symmetry search, reconstructions, reprojection, the
  native final) take one layout of the node's cores on the route of `mlx` under the caps, made when the master
  starts. It charges no memory: those steps size their own buffers, and a `refine3D` demand at the native box
  would refuse a large set that a layout given by hand runs.

## Tests

- `simple_test_exec test=unit_parallel suite=resource_plan`: the survey, the even division of the cores, the
  demand, the planner on synthetic nodes (the M5, a 96-core workstation with a 47.8 GiB card and with one of 16
  GiB, a 16-core Linux box without GPU, each also capped to eight cores, without the GPU and with half its memory
  in use), a team given by `nthr`, each value of `mlx` on a workstation with a card that holds parts, one that
  holds none and no card, planted breaches the plan's own check must catch, admission, and the lane table and the
  allocation records its lanes carry. `suite=qsys_environment` checks the threads of the command line's lanes
  with and without `nthr`, `suite=gpu_traffic` a part's share of the device under both reserves, and
  `suite=qsys_resident` a record carried in a JOB frame and the command line's even table; `test=forked_process`
  runs real lanes. The thread count a final reconstruction is handed is checked with the `solve3D` stage rules
  (`test=unit_reconstruction`).
- `suite=particle_memory`, and the exact size tests beside their owners (`unit_reconstruction`,
  `unit_pftc_align2D3D`).
- On a real run, every part's echoed allocation equals its lane's record in the master's table, no verified record is above its
  charged estimate, and each iteration's master team plus its admitted lanes' threads stays within `ncpus`.
