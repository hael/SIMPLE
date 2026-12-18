# GPU practices of RELION, CryoLike and cryojax, tested in SIMPLE's matching part

Status, 2026-12-16: superseded by [`gpu_particle_flow.md`](gpu_particle_flow.md). The unattended run `relion_gpu` on the
M5 Ultra ended on 2026-12-16 and kept nothing; its report is in the run's folder,
`~/agent_runs/relion_gpu/repo/doc/implementation_notes/planned/relion_gpu_practices_report.md`. As planned on 2026-12-15:
No pinned base (ruled 2026-12-08 and 2026-12-13; this departs from `doc/how2s/how2write_agent_plans.md`, "Pin the
base"): written against SIMPLE `a1dcb9748` and mlx-fortran `f0c2ac2`; Phase 0 re-reads every premise on the two heads
and records the commits it builds. Depends on: the dense tile pipeline
([MLX policy](../../policies/mlx_backend_policy.md); validated: M5 real data yes, CUDA real data no). Queue: the run
`mixed_m5` holds the M5 and must have ended; the code phases of the [mixed-lanes](../rejected/mixed_cpu_gpu_parts.md) and
[resident-lanes](../completed/qsys_resident_lanes.md) plans edit `qsys` and `resources`, not the files of this plan's table.

Terms. A *lane* is a worker process slot with its threads; a *part* the rows one lane matches in an iteration. The
dense table's *fill* scores every particle against every reference (the *rows*), keeps each particle's *pool* of
candidate references, *screens* each pooled pair over a lattice of shifts (a *map*: the pair's mode over shift and
rotation), and *refines* the best `projs_ns` pairs by a *search* in the map's cell (`minimize_in_cell`, L-BFGS-B).
On the GPU route the rows and the screen run on the card; the pool, the searches and all after them stay on the host.

## 1. Why

RELION's accelerated path (`~/src/relion` at `c8a33f56`, `src/acc/`) leaves no stage of a particle's step on the
host. Read against SIMPLE's GPU route it does five things SIMPLE does not:

| | RELION | SIMPLE today |
| --- | --- | --- |
| a | refines only the samples that hold 0.999 of a particle's weight (`adaptive_fraction`) | screens max(2 `projs_ns`, the 0.99 pool) pairs and refines a fixed `projs_ns` per particle |
| b | refinement is a second, finer lattice pass on the card; no optimiser | searches on the host's threads |
| c | back-projects on the card into accumulators that stay there for the iteration | the part accumulates on the host |
| d | prepares the particle (shift, transform, mask) on the card | host |
| e | projects the references on the card from the resident volume | the master projects, the parts read and upload a bank |

Measured on the M5 (streptavidin, `solve3D`, dense iterations summed, one run a layout, run `mixed_m5`'s records):

| Part's seconds | 3 GPU lanes of 10 threads (31 iterations) | 1 GPU lane of 10, alone on the card (44) |
| --- | ---: | ---: |
| total | 147 | 408 |
| host refinement: pool, keep and searches (thread-seconds over 10) | 98 | 295 |
| device calls (of which beside the searches) | 43 (23) | 91 (53) |
| partial reconstruction | 13.6 | 36.3 |
| particle and reference preparation | 6.0 | 12.2 |

Two thirds of a GPU part's wall is a host stage that RELION does not have; 95 % of it is the searches' scans and
solver. A particle gets 77 searches and 255 maps. A search costs 190 thread-microseconds with one lane and 245 with
three; a map costs 1.1 microseconds of the card alone. The card is busy a quarter of one lane's fill. The CPU route
(41 iterations) spends 1,936 of a part's 2,784 thread-seconds in the same pool, screen and searches, so practice (a)
is worth as much there.

mlx-fortran's records (its `doc/algorithms`, pages 6, 7 and 13) settle three forms, which this plan does not rebuild:
the search as a patch of 81 shifted references costs 93 to 103 microseconds a search on the card against 19 of a
ten-thread team's wall in SIMPLE; a reference-side lattice reached 0.18 of its ceiling; and the quadratic step on the
screen's own map missed the toy's shift bar by 0.004 pixels on one seed in three. A fourth record bounds practice (c)
without settling it: the old gridding insertion on the card ran at 0.67 to 0.79 of the CPU route's speed in three cuts
of 30 threads, although its repeatable kernel alone took 52 microseconds a plane at box 160. The PCG accumulation of
today is another loop (154 microseconds a pose at box 88 in a strep part's record), so decision 10 strikes it by unit
cost and share, not by that record.

CryoLike (`~/src/CryoLike` at `a413ffd`) and cryojax (`~/src/cryojax` at `a38aa940`) were read for the same purpose.
CryoLike scores every image against every template at every displacement of a grid and every in-plane rotation
on the card (the angular transform, as SIMPLE's rows), then takes the best node or the sum there: no pool and no
search. Its lattice answer becomes a form of candidate B (decision 8). Its table without a pool is priced and not
built: at today's 1.1 microseconds a map, 2,500 references cost 2.8 ms a particle on the card alone, against 1.9 ms
for the whole of a one-lane part. Phase 0 re-prices it, and the report carries the count for a faster card.
cryojax is an image model, not a search. Its record on depositing points onto a grid agrees with mlx-fortran's: the
kernel that scatters with atomic additions rarely beat the framework's own scatter, and the gather won in speed and
memory. Decision 10 takes the gather. Its on-the-fly slice from a resident volume is practice (e), and its automatic
gradients buy no seconds here.

## 2. Contract

- With `mlx=no` and on the CPU route, a phase that changes only device code leaves every result byte for byte at one
  thread. Phase 1 changes both routes by design; a kept Phase 1 tree becomes the identity base of what follows.
- Unchanged stages of the GPU route stay inside the policy's frozen tolerances (its section 6).
- Every draw stays keyed: results do not depend on threads, batches, parts or tiles. A device form repeats bit for
  bit from run to run, so no kernel adds atomically (mlx-fortran page 12).
- The seam's rules (`mlx_seam`), the handle-lifetime checker and the memory rule (MLX's peak less the resident
  bytes within the budget's tile) hold at every exit. No environment variable is set for a library.
- A form that replaces host work has its definition on the host (the CPU kernels or the stand-in device), and the
  device reproduces that within a tolerance the run measures and freezes at three times the measurement.

## 3. Decisions and rulings

1. (2026-12-15, maintainer) One unattended pass tests what is meaningful of RELION's practices, and of CryoLike's
   and cryojax's, and keeps what works. mlx-fortran may be modified where the work needs it.
2. (ruled 2026-12-13) No frozen base. A *block* is the control and the candidate built from one tree pair, run
   interleaved on a quiet machine (load at most 3 before a run, `uptime` in every log); a number judges only its
   block.
3. Two layouts judge every candidate: three GPU lanes of ten threads (production's reference) and one GPU lane of
   ten threads alone on the card (the unit of a mixed layout): `nparts=3 ncunits=3` and `nparts=1 ncunits=1` with
   `nthr=10 mlx=yes`. Sets: bgal and strep, the command lines of `mixed_m5`'s phase notes (`nsample=1500
   mskdiam=180` and `nsample=5000 mskdiam=85`, `pgrp=d2 pgrp_start=c1`).
4. Timing keep rule: the part's wall per particle, median over the dense records of each of the two last dense
   stages (one `kto` each), falls by at least 10 % in one layout on both sets and rises by more than 2 % in neither
   (10 %: the keep rule of `polar_shift_search_host_cost.md`). If the control's two runs differ by more than 3 %, the
   run uses three times that difference in place of 10 % and says so.
5. Quality rule for a result-changing candidate: three seeds a set and arm in one block; the candidate's median
   resolution at FSC 0.143 within one FSC shell of the control's and no seed more than one shell beyond the control's
   worst. Where the control's own seeds span more (strep is bimodal on both routes), its span replaces the shell and
   the report says so. The maps are reported, not judged. Three seeds make a lead: a kept result-changing candidate
   is the maintainer's to confirm before it is committed.
6. Oracle gate for any replacement of `minimize_in_cell` (mlx-fortran page 6's method, written into the bench): in
   double, the least loss over every rotation and every shift of the search's box, on a grid of 1/64 of the map step,
   then refined; 2,000 searches a case and seed, three seeds, the dense and the neighbourhood case. A form passes if
   no more of its searches end above the oracle's loss by over 0.01 of a log-probability than of SIMPLE's own
   search (its mean over the seeds plus twice the largest difference between seeds). The 99th percentile
   of the shift's distance is reported, not gated: the quality rule judges it.
7. Candidate A, significance (practice a). The refined set of a particle is the smallest leading set of its
   screened losses that holds a quantile `q` of its posterior at its own temperature, between a floor and
   `projs_ns`. The pool keeps `candidate_pool_size`'s rule with the floor 2 `projs_ns` replaced by a measured one.
   Phase 0 sets `q` and the floors from the control's records: the smallest sets for which, in every dense stage
   of both sets, at most 10 particles in 10,000 more than today commit a reference outside the refined set (the
   policy's bound on changed draws) and at most 1 more outside the pool. RELION's 0.999 is the literature anchor;
   the number used is the measured one. A is built if that rule removes at least 30 % of the control's searches;
   otherwise it is recorded. It is host code, so it changes both routes. Several active states keep today's
   per-block count, and the floor keeps the refined entries the weighted insertion's extras need (`topk`).
   Precedent: sizing the set by the unrefined row's posterior broke PorF (2026-10-25,
   [refine3D policy](../../policies/3D/refine3D_policy.md)), because that row sat at the seed shift and the searches
   re-ranked it. A ranks by the screen, at each pair's own shift; Phase 0 measures whether the searches still
   re-rank that. PorF is not on the M5: a kept A names it in the report as the maintainer's check.
8. Candidate B, the refinement as rows on the card (practice b), built if the searches are still at least 15 % of a
   GPU part's wall in either layout after A. For a particle, a patch of 9 × 9 shifts a quarter of the map step apart
   about the posterior-weighted mean of its refined pairs' modes, in the particle's axes; one copy a shift, shared by
   its refined references. Two answers are scored, the cheaper one that passes is kept: the pair's best node and
   rotation alone (RELION's and CryoLike's answer is a lattice node), and that node with a least-squares quadratic
   on its nine neighbours under the search's guards and one more row at the fitted shift, kept if lower. A pair
   whose mode lies outside the patch keeps the host's search. The answer has `minimize_in_cell`'s form. Unit costs to
   beat, from mlx-fortran page 6 at box 160 and 364 rotations: 2.75e-8 s a row and 1.3e-6 s a copy. B is built only
   if the patch holds at least 90 % of the refined pairs in Phase 0's record and those costs, scaled to the stage's
   rings and rotations, come to at most half the remaining searches' team wall per particle.
9. Where the two routes then refine by different forms, the policy's rule for its two screens judges them: on the
   bench's fills, the pairs whose final loss is worse on the GPU route by more than 0.01 of a log-probability, less
   those better, at most twice the root of their sum plus one.
10. Candidate C, the part's remaining host stages on the card, in the order of their measured share: C1 the
    accumulation of the partial reconstruction as a pull (one thread a voxel, the accumulators resident for the pass
    and fetched once before the raw write; practice c; the gather is the form both mlx-fortran's and cryojax's
    records favour over atomic scatter); C2 the particle's preparation (d); C3 the references made on
    the part's card from the volume by the model's projection device (e). A stage is built only if, on the tree A and
    B leave, it is at least 15 % of a GPU part's wall in either layout and its recorded unit cost on the card alone
    is at most 1/1.3 of the lane's host cost (for C1: the lane's accumulation wall per plane copy against 52
    microseconds a plane at box 160, scaled by the band's pixels). A stage under either bar is recorded with both
    numbers.
11. mlx-fortran: the run works on an export of its head in scratch, SIMPLE built against it through
    `SIMPLE_MLXF_SOURCE_DIR`. A change there follows mlx-fortran's own policies and gates and is delivered as a second
    diff with its commit recorded. Neither repository is committed or pushed by the run.
12. Every new or changed kernel carries its CUDA source. It cannot run on the M5: the report lists each one with the
    steps of `scripts/run_mlx_qualification.sh cuda` for the Blackwell host, and nothing here is claimed for CUDA.
13. Host forms that pass go to the CPU route too (ruled 2026-12-05): A wholly; B's host definition if it is at
    least 10 % cheaper than the searches it replaces in the CPU route's records.

Defaults taken without a question: the run's and the constants' names; constants beside `JOINT_INPL_SCREEN_QUANTILE`
in `simple_eul_prob_tab_utils.f90`; no command-line key; three seeds; the bench suite's name for the oracle.

## 4. Not in this plan

- Several submitting threads or streams in one process: SIMPLE's parts are its streams. How many lanes share a card
  is the mixed-lanes plan's; Phase 4 only measures for it. Worker processes that outlive an iteration are the
  resident-lanes plan's.
- MLX's allocator and the kernels of the rows and the screen as they are: mlx-fortran's own runs.
- The neighbourhood table's fill, the 2D tables, the classic strategies, several states' blocks, `prob_post_diag`.
- Blackwell runs, a new command-line key, kernels that add atomically, and the three forms section 1 lists as settled.
- CryoLike's table without a pool (priced only), its radial Gauss-Jacobi rings and its likelihood integrated over
  amplitude and offset; cryojax's atom models and automatic gradients. None moves a host stage to the card.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement, tests only | builds, gates, the control twice a set and layout, decision 6's bars |
| 1 (A) | result-changing, both routes | fills suite, decisions 4 and 5 |
| 2 (B) | result-changing; device code identical with the key off | decisions 6, 9, 4 and 5; key-off identity |
| 3 (C) | identical within a measured tolerance, GPU route only | key-off identity; the device against its host definition; decision 4; final resolution inside decision 5 |
| 4 | measurement and documents | the final block; every gate once more |

## 6. Acceptance

- *Measured, frozen in Phase 0:* `q` and the floors of decision 7; decision 6's bars; the control's spread and
  resolution span of decisions 4 and 5; the shares and unit costs that decisions 8 and 10 strike by.
- *Literature:* RELION's 0.999. *From earlier plans and the policy:* 10 % (decision 4), 1.30 (mlx-fortran's rule for
  a second form), 10 changed draws in 10,000 and 0.01 of a log-probability (the MLX policy, section 6).
- *Guessed, so set by the run and never a stop:* 15 %, 30 %, 90 %, the pool's 1 in 10,000, one FSC shell. A
  guessed number that blocks a gain the records show is corrected by the run, the affected block rerun, and both
  numbers reported.
- *Identity:* at one thread, across builds (`test=identity`, the test policy's section 1.5): `simulated_workflow
  suite=6vxx`, the bench's `suite=shsrch` and `suite=identity` files, and the rows of `suite=fills` without their
  wall-time column; `suite=fills` also holds one thread against the team.
- *Reported, not gated:* the final maps of every block (paths in the report); the shift's 99th percentile.

## 7. Common rules and stop conditions

- A failed keep, quality or oracle rule restores the candidate's files, records the numbers and the mechanism, and
  the run goes on. A bound not measured before the run is measured by it and frozen at about three times the
  measurement. The file table is a guide: registry rows, help strings, `mlx.inf` and documents a change needs are
  allowed, and the report lists every file outside the table.
- The run works on its launch snapshot and its diffs are against it; a master that moved is merged at the read.
- No floor or tolerance of the policies is relaxed. Code comments are self-contained: none cites this plan.
  Declarations are formatted with `scripts/house/align_fortran_decls.py`.
- Stop only for: key-off or CPU-route identity lost in Phases 2 to 4 and not restorable; a gate below that cannot be
  made to pass on a restored tree; the final tree outside decision 5's range; a change needed in MLX or mlx-c
  themselves; the real sets or the M5's GPU absent.
- No ruling waives: the fast gate; `mlx_seam`; `test=gpu_route` under `mlx=yes` and `mlx=auto`; `lib_polar_matching`;
  `unit_pftc_align2D3D`; the identity of section 6; the memory rule in every GPU record; the build with
  `USE_MLX=OFF`; mlx-fortran's own gate when it changed.

## 8. Phases

- **Phase 0, the base block and the instruments.** Build Release with and without MLX against the export, run the
  gates, `info_machine`. Control: both sets, both layouts and the CPU route at three lanes of ten, three seeds, the
  first seed twice. A scratch patch records per particle and dense record: the screened rank of the reference its draw
  commits and that reference's pool rank; the set sizes holding 0.99, 0.999 and 0.9999 of the posterior; each search's
  gain in loss by rank; the distance of each refined pair's mode from the particle's weighted mean mode in map steps;
  the map step against the band, 2π `kto` h / box. The oracle of decision 6 goes into the bench and SIMPLE's own
  search is scored. The part's wall is split as in section 1, with the bank's read and upload and the dense
  fetch; the table without a pool is priced from the control's seconds a map.
  Exit: the control's table; `q`, the floors and the bars frozen in Progress; the strike arithmetic of decisions 7, 8
  and 10 with its inputs. The phases run in order; a candidate its rule strikes closes its phase on that record.
- **Phase 1, A.** The refined set and the pool's floor in the fill's `candidate_pool`, `keep` and `refine` stages,
  the fill profile's counts (the refined set's size; the rank counter filled on the map path). Exit: `suite=fills`
  identical across threads, batches and parts; decisions 4 and 5 on both routes; kept or restored; the identity
  base re-recorded.
- **Phase 2, B.** The host definition beside the screen's rows, the oracle gate, then the port's calls, the device's
  engine and the stand-in, the tile's stage after the screen, the budget's count. Exit: decision 6 and 9 passed or the
  form restored; the device within its frozen tolerance of the host's; decisions 4 and 5; key-off identity.
- **Phase 3, C.** Each stage that passes decision 10's two bars, largest share first: its host definition unchanged,
  a device behind the owning class's port and factory, its tester, its bytes in the traffic record. Exit per stage:
  the device within its frozen tolerance; key-off identity; decision 4; kept or restored; the struck stages' numbers.
- **Phase 4, layouts, the final block and the report.** On the final tree: GPU lanes 1 × 2, 1 × 5, 1 × 10, 3 × 10,
  6 × 5 and CPU 3 × 10 on both sets, one seed, for the smallest team that holds 95 % of a GPU lane's rate. The final
  block against Phase 0's build, three seeds. The MLX and refine3D policies updated to what was kept; skill edits
  proposed in the report, not applied. The report in the how-to's order, with the Blackwell steps of decision 12 and
  what each struck or failed candidate measured.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill.f90` | the pool, keep and refine stages; the refinement's submit and collect | 1, 2 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_fill_tiles.f90`, `src/main/strategies/search/probabilistic/simple_eul_prob_fill_blocks.f90` | the tile's stage after the screen; the block fill's refinement | 1, 2 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | the set rule, its constants, the profile's lines | 1, 2, 3 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_tester.f90` | the dense table's unit suite: the set rule's cases | 1, 2 |
| `src/main/pftc/simple_polarft_shiftrows.f90`, `src/main/pftc/simple_pftc_shsrch_grad.f90` | the host definition of the fine rows; the search's answer form | 2 |
| `src/main/pftc/simple_pftc_device.f90`, `src/main/pftc/simple_polarft_tiles.f90`, `src/main/pftc/simple_polarft_calc.f90` | the port and the calculator's tile calls | 2 |
| `src/main/pftc/mlx/` | the device's engine and tile | 2 |
| `src/main/pftc/simple_polarft_mlx_tester.f90`, `src/main/commanders/test/simple_test_pftc_host_device_fixture.f90` | the device's tester and the stand-in | 2 |
| `src/main/commanders/test/simple_polar_matching_bench.f90`, `src/main/commanders/test/simple_commanders_test_highlevel_matchbench.f90`, `src/main/ui/simple_test/simple_test_ui_highlevel.f90` | the oracle, the search's scores, the acceptance of the two refinements; the suite's help string | 0, 1, 2 |
| `src/main/strategies/search/simple_matcher_3Drec.f90`, `src/main/volume/simple_reconstructor.f90`, `src/main/volume/simple_rec_lattice.f90`, `src/main/volume/simple_rec_device.f90`, `src/main/volume/simple_rec_device_factory.f90`, `src/main/volume/mlx/` | the accumulation on the card, if built | 3 |
| `src/main/strategies/search/simple_matcher_ptcl_batch.f90`, `src/main/strategies/search/simple_strategy3D_matcher.f90`, `src/main/image/simple_projector_device.f90`, `src/main/image/mlx/` | the preparation or the bank on the card, if built | 3 |
| `src/main/mlx/simple_gpu_budget.f90`, `src/main/mlx/simple_gpu_traffic.f90` | counts and bytes | 2, 3 |
| `scripts/checks/mlx_seam.py` | the seam check, if a rule's words change | 2, 3 |
| `doc/policies/mlx_backend_policy.md`, `doc/policies/3D/refine3D_policy.md`, `doc/implementation_notes/README.md` | the policies and the index row | 4 |
| `doc/implementation_notes/planned/relion_gpu_practices_report.md` | new: the report | 4 |
| `doc/implementation_notes/planned/relion_gpu_practices.md` | Progress | each |

## Progress

(one entry per phase, written by the run)
