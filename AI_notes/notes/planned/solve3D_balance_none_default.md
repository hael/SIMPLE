# solve3D sampling defaults

On 2026-12-19 the maintainer chose the fallback in item 2 after four PorF failures in ten runs at
`739a9aab`. One state with a 2D solution defaults to `class`, all other cases to `none`.
A same-build comparison is still needed to isolate sampling from GPU changes.

## Original contract (2026-12-18)

`solve3D` (and `solve3D_addon` when the frozen run gave no `balance`) draws its fractional updates with
`balance=none` unless the command line says otherwise: the global lowest `updatecnt` tiers, over all selected
particles, single state and several states alike. `class` and `cavg` stay available on request and keep their
rules (`cavg` refused with input volumes; both refused without a 2D solution). The class sampling file is still
written: under `none` its class units serve only the initial sample of the starting volumes. The single-state
sticky subset (`sticky_sampling=best`, stages 1-4) becomes the best 2D objective values of the whole set instead
of each class's best, as many as its quota. `refine3D_states` and `classify3D_refs` keep `class`.

Code: `set_balance_default` in `simple_commanders_solve3D.f90`; the interface entries of `solve3D` and
`solve3D_addon` (`simple_ui_solve3D.f90`, whose help also described the square-root shares reverted on
2026-11-18); the interface test (`simple_ui_visibility_tester.f90`). Records: solve3D policy (section 2 defaults,
section 3 sampling units and the reason), the sampling policy, the docs pages `algorithms/solve3d.md` and
`algorithms/sampling_and_fractional_updates.md`.

## Evidence (2026-12-18)

The simulated three-state set F05: 80,000 particles, SNR 0.05, true populations 0.3/0.6/0.1 (true3 = 8,000),
`prg=solve3D pgrp=c1 mskdiam=300 nstates=3`, scored by `acc3.py` (recall per true state, accuracy). Stage 1 runs
stop at iteration 21; CPU builds without MLX, `nparts=2 nthr=8`.

Two 2D starts with the same particles:

| 2D start | Made by | true3 in its own class |
| --- | --- | --- |
| November's (dell2, `ms_abinitio`) | `1c12bb4eb`-era `solve2D` | yes: one class holds 0.50 of true3, 0.61 pure |
| the Mac's (16 Dec, `gpu_particle_flow` keep/multistate) | `today_p0` `solve2D` | no: true3 is the majority of no class, its largest share 0.44 |

Fresh `solve2D` runs (`ncls=30 mskdiam=300 nthr=16`, dell2) give true3 a class at every seed tried: today's
`84819d59e` at seeds 1 and 2 (0.62 and 0.61 of true3 in one class), November's `1c12bb4eb` at seed 1 (0.66). The
Mac's start is the unusual one; `solve2D` did not regress.

true3 recall at iteration 20, `84819d59e` (GitHub master of 2026-12-18):

| 2D start | balance | seed 1 | seed 2 | seed 3 | seed 4 |
| --- | --- | --- | --- | --- | --- |
| Mac's | `class` | 0.007 (dell2: 0.008) | 0.010 | 0.006 | 0.020 |
| Mac's | `none` | 0.522 (dell2: 0.460) | 0.310 | 0.349 | 0.087 |
| November's | `class` | 0.348 (`nparts=3`: 0.359) | | | |

November's code `1c12bb4eb` from November's start, seed 1: 0.364. Every Mac run from the Mac's start under `class`
(GPU and CPU-only routes, seeds 1-3, `nparts=3 nthr=10`) lost true3 by iterations 15-40 and recovered it only to a
recall of 0.6-0.7 at iteration 85 (accuracy 0.89-0.90 at seed 1, 0.75-0.85 at seeds 2-3; verdict partial).

Draw rates (from the update counts of `states_iterNNN.txt`): under `class` from the Mac's start true3 is drawn
0.28 per iteration against 0.375 under `none` (sample share 0.073 against 0.10); from November's start 0.24.
The found state that empties under `class` is drawn more, not less (0.37 at iteration 2 to 0.63 at iteration 20,
as its remaining particles sit in small, fully sampled classes). The mechanism is therefore not settled: the
lower rate of the hidden minority alone does not explain it, since November's start draws true3 less and keeps it.

Scripts and runs: `~/agent_runs/gpu_push/states/` on the Mac, dell and dell2 (`stage1.sh`, `s2d.sh`,
`purity.py`, `drawshare.py`, `table.txt`, `s2d_table.txt`); the summary in `~/agent_runs/gpu_push/README.md`.

## Original validation plan (2026-12-18)

1. Several states, full runs (85 iterations, five stages): both 2D starts, `none` against `class`, seeds 1-3,
   today's master, one layout per machine. Pass: from the Mac's start `none` ends at a higher accuracy than `class`
   at the median, and from November's start `none` ends no more than 0.02 below `class` at the median.
2. Single state: the sticky subset is now the globally best 2D scores. The export gate and the maintainer's real
   sets (streptavidin, PorF, FlhB, PfCRT) under the new default against `balance=class`; PorF's symmetry break was
   what equal class quotas restored on 2026-11-18. If single state loses, the fallback is `none` for `nstates > 1`
   only.
