---
name: simple-main-resources
description: Use when working in SIMPLE's src/main/resources subsystem: the node survey and the allowance (cores, core kinds, memory, headroom, the GPU and whether it shares host memory, the ncpus and ngpus caps), what one process of a role needs for a step (demand: host and device bytes fixed, per particle and per thread, its useful threads), the refine3D and solve3D estimators that add up the size functions owned beside each allocation, the resource plan (lanes, threads, cores, shares, part count, admission per iteration, the allocation records the parts read) and the RESOURCES bench records that put each estimate beside its measured peak.
---

# `src/main/resources`: the node, what a step needs, and the plan

One owner of every number about cores, threads, memory shares and devices for `refine3D` and the `refine3D`
stages of `solve3D`. Other programs keep their own rules until they move here one at a time.

## The types

- `node` (`simple_node.f90`): what this process may use, surveyed once: logical and physical cores, the core kinds,
  physical memory, memory in use and the headroom, the process's own footprint, and the GPU from `gpu_device`
  (usable, memory, largest buffer, whether it shares host memory). The GPU is looked at only when asked: the
  look opens the device, uploads and evaluates, so a CPU-only run never makes one.
- `allowance` (`simple_node.f90`): the node under the caps `ncpus` and `ngpus`, its host memory the current
  headroom less the host reserve, its device memory the card's less the per-lane reserve.
- `demand` (`simple_resource_demand.f90`): one process of one role in one step: host bytes fixed, per batch
  particle and per thread; device bytes fixed and per batch particle; the route's useful threads.
- `simple_refine3D_demand.f90`: the estimators of a part's iteration and of the master's phases. They only add
  sizes up; every size is a function beside the allocation it describes, tested exactly at two sizes against
  the bytes that module really allocates (`shiftmap_work_bytes` and its tester are the model). A new term is a
  new size function in its owner, never an expression here.
- `resource_plan` (`simple_resource_plan.f90`): pure type-bound decisions from an allowance and demands; it
  writes the lane table of `src/utils/qsys` (plain data, no GPUs, matchers or memory there) and the parts'
  allocation records.

## Where things are

- `simple_node.f90`: `node` (`new(look_gpu)` surveys this machine; `new_described` takes a node's numbers, for
  planning another machine and for the planner's table tests) and `allowance` (`new(node, ncpus, ngpus)`).
- `simple_resource_demand.f90`: `demand`, terms `DEMAND_FIXED`, `DEMAND_PER_PTCL`, `DEMAND_PER_THREAD`.
- `simple_refine3D_demand.f90`: `refine3D_part_demand`, `refine3D_master_demand`, `refine3D_final_demand`.
- `simple_resource_plan.f90`: `resource_plan` (`new` for one lane count, tried from `most_lanes` down by the
  caller, `admit` per iteration, `allocation`, `fill_lanes` into the
  `qsys_lanes` table, `describe`, `consistent`) and `check_plan_keys`, the masters' refusal of `nthr`, `mlx` and
  `ncunits` under `nparts=0`.
- `src/utils/qsys/simple_allocation_record.f90`: a part's allocation as text (`to_text`), carried in its resident lane's JOB,
  read back (`read_text`, `read_part` in the part) and compared (`same`).
- `simple_resource_records.f90`: the `RESOURCES` bench records (`BENCH/RESOURCES_BENCH.txt` for the survey, the
  master and the native final, `RESOURCES_BENCH_PART<n>.txt` for the parts) and `measured_kind`.
- Tests: `simple_test_exec test=unit_parallel suite=resource_plan` (survey, demand, the sizes a tester cannot
  inspect, the planner on synthetic nodes with planted breaches, admission, the lane table and the records its
  lanes carry) and `suite=particle_memory`; the size functions' exact tests sit beside their
  owners (`unit_reconstruction`, `unit_pftc_align2D3D`).

## Records and kinds of measurement

The `RESOURCES` bench family puts every estimate beside its measured value and names the value's kind: an
interval footprint (or resident set) high-water mark, a lifetime high-water mark, a sampled maximum of the node,
or MLX's allocator peak and cache. A value that was not measured is written as -1 and its kind as `missing`; a
gate that needs it is unverified, never passed. On macOS the footprint keeps freed memory, so a later phase's
peak includes what an earlier phase freed; compare a part's lifetime peak with the sum of its phases.

## Rules

- Constants (reserves, headroom, parts per lane, the least threads of a lane's team)
  live in
  `src/defs/simple_defs_resources.f90`.
- On the legacy path (no `nparts=0`) only the survey without the GPU probe, the estimates and the records run;
  no decision reads them.
- Types hold their state, with `new`/`kill`; no module variable for state.
