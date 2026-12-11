# The host's shift search in the dense table: where a search's time goes on x86, and what can be had without changing a result

Status, 2026-12-11: planned; decisions 1 to 7 ruled by Hans as proposed the same day. Base: `287e7e096`.
Supersedes: none. Depends on: nothing. Machine: the dell (Intel Core Ultra 9 285, 24 cores, no GPU), unattended
(arun run `shsrch_host`); the read on the M5 follows the run. Hans, 2026-12-11: "If this can be done without a GPU
we should plan this on the dell and focus on the next toy implementation on the M5".

## 1. Why

The refine stage of the dense table (`eul_prob_fill%refine`, one `minimize_in_cell` a kept pair) is host work on
both routes. On the M5's GPU route it is what the fill has left on the host (*measured*, run `mlx_backend_d`, final
tree, 3 parts of 10 threads): 749 of the dense fills' 766 thread-seconds on bgal and 3,470 of 3,511 on
streptavidin, which is about 12 % and 35 % of a whole `solve3D`'s wall (*derived*: thread-seconds over ten threads
a part, with the neighbourhood fills' searches).

What a search costs (*measured*, the dell, bgal, run `shift_rows`, base `302f78766`): 240 µs, of which the
all-rotation scans 87 and the solver alone 152, at 11.2 cost-and-gradient evaluations and 4.4 scans a search. A
one-thread sample on the M5 at the benchmark's sizes (*measured*, 2026-12-11, base of this plan): scans 64 % of the
stage, cost-and-gradient evaluations 35 % (the shift matrix 13 %), the optimizer's own code under 1 %.

What is not known: how the dell's "solver alone" divides between the kernel, the shift matrix and the optimizer's
own code with the calls between them, at bgal's sizes. An evaluation costs about 14 µs there, so a call through a
procedure pointer and a `select type` cannot be a large share of it; code inside the solver or the kernel can.

Already tried on this search and not repeated here, with their numbers:

| Idea | Result | Where |
| --- | --- | --- |
| A patch of 81 shifts and a quadratic fit in place of the search | 0.14 (window) and 0.10 (disk) of the 1.30 bar; removed | `completed/polar_shift_rows_and_patch_report.md` |
| `lm` for the shift mode | 13 to 34 % more refinement thread-seconds on `prob_neigh`; L-BFGS-B stays | `planned/lm_optimizer_report.md` |
| Float32 Euclidean shift kernels | 8.8 % more evaluations a search, a tester failed; restored | `completed/float32_kernels_and_pcg_precond.md` |
| A Newton-scaled first step | within the run-to-run spread on bgal | `doc/policies/3D/refine3D_policy.md` |

## 2. Contract

- Every result stays byte for byte: tables, draws, shifts, the 6vxx identity. This run builds no result-changing
  form.
- No change of solver, of `maxits_sh`, of a tolerance, of the limits, of the number of scans or of what a scan
  covers.
- The GPU route's files are not touched (section 4).

## 3. Decisions and rulings

1. (2026-12-11, Hans, as proposed) **Machine and teams.** The dell. Six threads on performance cores
   (`taskset -c 0-5`, `nthr=6`) and one (`taskset -c 0`, `nthr=1`), as run `shift_rows` used. bgal as 4 parts of 6
   threads.
2. (2026-12-11, Hans, as proposed) **Identity.** Against the base, at one thread: the record of every search that
   `polar_matching_bench suite=shsrch` writes (`polar_matching_shsrch_t1.bin`: cost, shift, rotation, evaluations,
   alternations) the base's bytes, and `test=identity` of `simulated_workflow_6vxx`. At six threads: the suite's
   `_t6.bin` the base's bytes, and `suite=fills` with zero differing entries in every row (it holds each
   configuration of threads, batches and parts to the build's own one-thread fill, so it shows that the team
   changes nothing, not that the base is kept). A change that fails any of them is removed. The base repeated both
   record files byte for byte in run `shift_rows` (*measured*, three rounds).
3. (2026-12-11, Hans, as proposed) **The judged number.** Seconds a search from
   `polar_matching_bench suite=shsrch`, at six threads and at one, three runs of each build, builds interleaved.
   Beside it, from bgal's records, the solver's and the scans' thread-seconds a search. The suite makes one scan
   more a search than production; that is said beside every number.
4. (2026-12-11, Hans, as proposed) **Strike rule.** A target that is under 15 % of a search's seconds on bgal in
   Phase 0 gets no code (*guessed*; frozen at the ruling).
5. (2026-12-11, Hans, as proposed) **Keep rule.** A change stays if seconds a search fall by at least 10 % at six
   threads and at one (*guessed*; frozen at the ruling), by more than twice the base's own spread of Phase 0, and
   bgal's thread-seconds a search are not above the larger of the base's two runs. Otherwise the phase-start text
   is restored and the numbers kept.
6. (2026-12-11, Hans, as proposed) **The M5.** A kept change is timed on the M5 at the read (`suite=shsrch`, both
   builds); under 1.00 there it is not committed without the maintainer's word.
7. (2026-12-11, Hans, as proposed) **Result-changing ideas are reported, not built.** Phase 0 counts what a ruling
   on them would need: the callbacks that changed the rotation over all callbacks, and the scans and evaluations a
   particle's searches repeat at one reference copy. Fewer scans, or work shared across a particle's searches,
   would be a later plan.

Ruled together on 2026-12-11, after the check against the dell and the code changed decision 2's wording: "Launch as
proposed". The numbers of decisions 4 and 5 are frozen from that day.

Defaults taken without a question: the base's compiler flags; no new parameter, key or record.

## 4. Not in this plan

- `src/main/pftc/mlx/`, `simple_pftc_device.f90`, `simple_polarft_tiles.f90`, `simple_eul_prob_fill_tiles.f90`: the
  GPU route, which the M5's work owns.
- `simple_eul_prob_fill.f90`: the stage's caller; which pairs are searched does not change.
- The joint and view modes, the 2D tables, the neighbourhood table's own stages.
- The rows of the table in section 1.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | builds, fast gate, the base's spread, decision 4 evaluated |
| 1 | identical | decision 2, then decision 5 |
| 2 | identical | decision 2, then decision 5 |
| 3 | tests-only and the record | fast gate (Release and Debug); bgal twice |

## 6. Acceptance

- Identity by decision 2 after every change.
- Speed by decision 5; its two numbers are *guessed* and frozen at the ruling, the spread is *measured* in Phase 0.
- Reported, not gated: streptavidin (`/data/10335-streptav/tst/3_selection/tst.simple`, on the dell on 2026-12-11),
  once on the base and once on the final tree; the split of a search by size; decision 7's counts.

## 7. Common rules and stop conditions

- No floor or bar is moved by the run. No new parameter. Code comments are self-contained and cite no document.
- A profiling build or timers live in a scratch copy of the source; none of it enters the repository.
- Every script sets `SIMPLE_PATH`, `PATH` and `SIMPLE_QSYS=local` to the build it means; the maintainer's
  `~/src/SIMPLE` on the dell is read only. The load is recorded with every timing.
- Stop: the base fails decision 2 against itself; the base's spread in `suite=shsrch` exceeds 5 %, so that decision
  5 cannot be read; a kept change needs a file outside the table.
- No ruling waives decision 2.

## 8. Phases

- **Phase 0, the base and the split.** Release and Debug builds and the fast gate. The premises re-read at the
  base. `suite=shsrch` three times at each team; bgal twice. Then, in a scratch copy at one thread on production's
  cells: a search's seconds divided into the scans, the cost-and-gradient kernel, the shift matrix, and the
  optimizer's own code with the calls between; the same at the benchmark's sizes. Decision 7's counts.
  Exit: the split and the spreads in Progress; decision 4 applied to Phases 1 and 2, each kept or struck.
- **Phase 1, the optimizer's side.** Only if its share passes decision 4; otherwise done with no edit. What the
  solver does around an evaluation for two variables, made cheaper without changing an operation on a value that
  reaches a result. Exit: decisions 2 and 5.
- **Phase 2, the kernel's side.** Only if the kernel's or the shift matrix's share passes decision 4. Work that
  does not depend on the shift moved out of the evaluation into what a search sets up once, where the bytes stay.
  Exit: decisions 2 and 5.
- **Phase 3, the read on real data and the report.** bgal twice on the final tree beside Phase 0's two; the fast
  gate on both builds; the report with the split, what was kept or removed and why, decision 7's counts, and what
  is left. If Phases 1 and 2 were struck, the report is the run's result.
  Exit: the report written; `git status` and `git diff --stat` in it; no job left running.

Phases 1 and 2 run in this order whatever Phase 0's shares are: the driver's order is fixed and the file table is
read by phase. Each is judged against the build at its own start, so the order does not decide what is kept.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/pftc/simple_pftc_shsrch_grad.f90` | the search object and its calls into the solver | 1, 2 |
| `src/main/opt/simple_opt_lbfgsb.f90` | the solver | 1 |
| `src/main/opt/simple_opt_spec.f90` | the evaluation entries | 1 |
| `src/main/pftc/simple_polarft_corr.f90` | the Euclidean cost-and-gradient kernel and the search's reference copy | 2 |
| `src/main/pftc/simple_polarft_geom.f90` | the shift matrix | 2 |
| `src/main/pftc/simple_polarft_calc.f90` | interfaces of the two files above | 2 |
| `src/main/pftc/simple_polarft_core.f90` | the kernel's per-thread work, sized at set-up, if needed | 2 |
| `doc/implementation_notes/planned/polar_shift_search_host_cost.md` | Progress | 0, 1, 2, 3 |
| `doc/implementation_notes/planned/polar_shift_search_host_cost_report.md` | the report, new | 3 |
| `doc/implementation_notes/README.md` | the row | 3 |

## Progress

(one entry per phase, written by the run)
