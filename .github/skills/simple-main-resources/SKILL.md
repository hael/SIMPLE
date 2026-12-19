---
name: simple-main-resources
description: Use when working in SIMPLE's src/main/resources subsystem: the node survey and the allowance (cores, core kinds, memory, headroom, the GPU and whether it shares host memory, the ncpus and ngpus caps), what one process of a role needs for a step (demand: host and device bytes fixed, per particle and per thread), the refine3D and solve3D estimators that add up the size functions owned beside each allocation, the layout keys every program that runs parts shares (mlx as the route of every part, nparts and nthr used as given or estimated, the even division of the cores), the resource plan (lanes of one kind, threads, cores, shares, part count, admission per iteration, the allocation records the parts read), the master's layout (its threads, a process's particle buffer without a plan) and the RESOURCES bench records that put each estimate beside its measured peak.
---

# `src/main/resources`: the node, what a step needs, and the plan

One owner of every number about cores, threads, memory shares and devices for `refine3D` and the `refine3D`
stages of `solve3D`, which are the template: the layout keys mean the same in every program that runs parts. The
other programs take the route and the threads through the queue layer and estimate no part count until each has
its estimator here, one at a time. `AI_notes/policies/resources_policy.md` is the contract.

## The layout keys

Each is used as given, or estimated where it is left out. No estimate stops or shrinks a layout the command line
gave.

- `mlx` (`no` by default, `yes`, `auto`) is the route of every part: a plan has lanes of one kind. `no` never looks
  at the GPU; `yes` makes no plan without a usable GPU that holds a part; `auto` takes the CPU there. A part's
  route is the `mlx` of its job description, `yes` or `no`, never `auto`: the master decides once for every part
  (`parts_mlx_key`, `src/main/mlx/simple_gpu_open.f90`).
- `nparts` above 0 is the number of parts. `nparts=0` asks for the planned layout: the local backend only, every
  part at once, so `ncunits` is refused. Without `nparts` a program runs in shared memory.
- `nthr` above 0 is the threads of each part. Left out or 0 (`params%l_nthr_absent`), the cores are divided evenly
  over the parts that run at once and the remainder stays unused: equal teams come before busy cores. `even_team`
  (`src/utils/parallel/simple_map_reduce.f90`) is the one owner of the division, behind `allowance%team` for a
  planned layout and behind `qsys_env`'s resident lanes for a layout of the command line, in any program on the
  local queue (a caller that passes `qsys_nthr` keeps its threads). A plan's team is a given count from then on:
  `apply_plan` and `resolve_planned_children` clear `l_nthr_absent`.
- A parent that writes a child's command line passes the threads that were given, or `nthr=0` with its `ncpus`
  (`final_rec_layout`), never its own resolved `params%nthr`: that turns the division off in the child.
- A part's share of the device has one rule on both paths: the device over the parts that run at once, less
  `gpu_runtime_reserve` (`src/main/mlx/simple_gpu_budget.f90`), which the plan and a part's `gpu_budget` both use.

## The types

- `node` (`simple_node.f90`): what this process may use, surveyed once: logical and physical cores, the core kinds,
  physical memory, memory in use and the headroom, the process's own footprint, and the GPU from `gpu_device`
  (usable, memory, largest buffer, whether it shares host memory). The GPU is looked at only when asked: the
  look opens the device, uploads and evaluates, so a CPU-only run never makes one.
- `allowance` (`simple_node.f90`): the node under the caps `ncpus` and `ngpus`, its host memory the current
  headroom less the host reserve, its device memory the card's (a lane's share takes the runtime's reserve off);
  `team(nlanes)` is the even division of its cores.
- `demand` (`simple_resource_demand.f90`): one process of one role in one step: host bytes fixed, per batch
  particle and per thread; device bytes fixed and per batch particle.
- `simple_refine3D_demand.f90`: the estimators of a part's iteration and of the master's phases. They only add
  sizes up; every size is a function beside the allocation it describes, tested exactly at two sizes against
  the bytes that module really allocates (`shiftmap_work_bytes` and its tester are the model). A new term is a
  new size function in its owner, never an expression here.
- `resource_plan` (`simple_resource_plan.f90`): pure type-bound decisions from an allowance and demands, for
  lanes of one kind; it writes the lane table of `src/utils/qsys` (plain data, no GPUs, matchers or memory there)
  and the parts' allocation records.

## Where things are

- `simple_node.f90`: `node` (`new(look_gpu)` surveys this machine; `new_described` takes a node's numbers, for
  planning another machine and for the planner's table tests) and `allowance` (`new(node, ncpus, ngpus)`).
- `simple_resource_demand.f90`: `demand`, terms `DEMAND_FIXED`, `DEMAND_PER_PTCL`, `DEMAND_PER_THREAD`.
- `simple_refine3D_demand.f90`: `refine3D_part_demand`, `refine3D_master_demand`, `refine3D_final_demand`, and
  the planning entries: `plan_allowed` (the route from `mlx`, the team from `nthr`, the lane count from the most
  down), `plan_refine3D` (a `refine3D` run, charged an iteration), `plan_children` (the `solve3D` children that do
  not plan, charged a reconstruction at the particles' box) and `admit_refine3D`.
- `simple_resource_plan.f90`: `resource_plan` (`new` for one lane count on one route, tried from `most_lanes`
  down by the caller, `admit` per iteration, `allocation`, `fill_lanes` into the `qsys_lanes` table, `describe`)
  and `check_plan_keys`, the masters' refusal of `ncunits` under `nparts=0`.
- `simple_master_layout.f90`: the master's layout on both paths: `master_threads(ncpus)` (every core of the
  allowance, the number a plan gives its master), `set_master_threads` (a distributed master's team from its
  command line) and `ptcl_buffer_share` (a part's lane share under a plan; otherwise half the memory a cluster
  queue grants each task, or the node's memory over twice its processes). No strategy, builder or commander
  decides these by the queue's name (`flex_tree`'s caps of a whole run still read it).
- `src/utils/qsys/simple_allocation_record.f90`: a part's allocation as text (`to_text`), carried in its resident lane's JOB
  and read back (`read_text`, `read_part` in the part).
- `simple_resource_records.f90`: the `RESOURCES` bench records (`BENCH/RESOURCES_BENCH.txt` for the survey, the
  master and the native final, `RESOURCES_BENCH_PART<n>.txt` for the parts) and `measured_kind`.
- Tests: `simple_test_exec test=unit_parallel suite=resource_plan` (survey, the even division, demand, the sizes
  a tester cannot inspect, the planner on synthetic nodes with each value of `mlx`, a given `nthr`, admission, the lane table and the records its lanes carry), `suite=qsys_environment` (the threads of
  the command line's lanes), `suite=gpu_traffic` (a part's share of the device) and `suite=particle_memory`; the
  size functions' exact tests sit beside their owners (`unit_reconstruction`, `unit_pftc_align2D3D`), the final's
  layout keys with the `solve3D` stage rules (`unit_reconstruction`).

## Records and kinds of measurement

The `RESOURCES` bench family puts every estimate beside its measured value and names the value's kind: an
interval footprint (or resident set) high-water mark, a lifetime high-water mark, a sampled maximum of the node,
or MLX's allocator peak and cache. A value that was not measured is written as -1 and its kind as `missing`; a
gate that needs it is unverified, never passed. On macOS the footprint keeps freed memory, so a later phase's
peak includes what an earlier phase freed; compare a part's lifetime peak with the sum of its phases.

## Rules

- Constants (the host reserve, headroom, safety factors, parts per lane, the least threads of a lane's team) live
  in `src/defs/simple_defs_resources.f90`; the device's reserve is `gpu_runtime_reserve`'s alone.
- With `nparts` given the plan decides nothing: only the survey without the GPU probe, the estimates and the
  records run, and no decision reads them.
- Types hold their state, with `new`/`kill`; no module variable for state.
