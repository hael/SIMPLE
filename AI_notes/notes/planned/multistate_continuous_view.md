# Multi-state continuous view refinement for neighborhood search

**2026-12-11.** The particle implementation is available for both `prob_neigh_mode=state` and `geom`. The open question is whether it preserves reconstruction quality while reducing peak memory and runtime on the target datasets.

A large discrete `nspace` buys angular resolution by storing more reference directions for each state. Continuous view refinement uses a smaller bank to find starting directions, then interpolates between them on each state's B-spline half-map. The relevant tradeoff is the memory saved on the bank against the memory for the half-maps and the cost of the additional section evaluations.

## Search contract

- In `state`, the ordinary image search ranks coarse candidates independently for each active state. The seeds of a state are up to `topk` of its shift-refined candidates. With `trs=0`, they are the ranked image candidates. Each seed carries its in-plane angle and shift.
- In `geom`, the seeds are the nearest coarse directions in the incoming pose's cone, up to `topk`, for every active state. The geometry includes symmetry, the particle's mirror cone where present, and its fractional in-plane angle about each direction.
- One seed per active state is solved (changed 2026-12-11; before, every seed was). It is a keyed draw among the state's seeds from the posterior of their table distances at `prob_beta * temperature`; the geometric seeds carry no image score and are drawn uniformly. Since 2026-12-12 every state draws with the particle's one variate over its seeds ranked by distance (common random numbers), so the states' seeds are of the same rank; before, each state had its own variate. The draw restarts the solve from a different direction between iterations.
- The solve uses the particle's own half-map for that state. A valid seed retains its B-spline score when the solve does not improve it. All solves share the stored particle shift as their prior centre. Fixed shifts stay fixed.
- One particle-keyed draw over the states' solutions at `prob_beta * temperature` supplies the stored state, pose and sigma2 residual. The pose enters the reconstruction with the particle's whole weight: under `cont_view` no extra pose is inserted, no insertion cone is opened and nothing is merged. Empty states contribute no candidates. A particle with no evaluated solution keeps its input pose.
- The matcher retains one solved proposal per active state and particle in the current batch. Its memory estimate includes the padded B-spline references for both halves of each requested state. Each coarse direction maps to its own cell, so building the direction map takes linear space.

## Running a comparison

Use independent copies of the same particle project, half-maps and sigma2 input. Keep the sampling, iteration number, resolution, symmetry, shift settings, `topk`, thread and worker counts identical. Set the same `SIMPLE_SEED` for both processes. Apply the following settings to the same working `simple_exec prg=refine3D refine=prob_neigh objfun=euclid` command, with `nstates` and `vol1` through `volN` for the project.

| Mode | Discrete example | Continuous example |
| --- | --- | --- |
| Image-scored | `prob_neigh_mode=state cont_view=no nspace=20000 nspace_sub=500` | `prob_neigh_mode=state cont_view=lm nspace=1000` |
| Geometric | `prob_neigh_mode=geom cont_view=no nspace=20000 nspace_sub=500` | `prob_neigh_mode=geom cont_view=lm nspace=1000` |

For continuous runs, the default is 1,000 directions per state and `nspace_sub` follows `nspace`. An explicit `nspace_sub` must match it. In `refine3D_states`, `pose_policy=global` selects `state` and `pose_policy=local` selects `geom`. Particle `solve3D` forwards the solver on eligible neighborhood stages from stage 6. Request at least six stages when benchmarking multi-state `solve3D`. Its default schedule ends at stage 5. The manifest records the solver and bank size for replay.

Read `match3D peak RSS (GiB)` and `match3D total time` from each worker's `BENCH/REFINE3D_BENCH_PART1.txt` (or the corresponding part number). The continuous records also report the number of view solves, sections per solve and Cartesian reference bytes. For a distributed run compare whole-run elapsed time and per-worker memory separately. See the [refine3D policy](../../policies/3D/refine3D_policy.md#continuous-view-refinement-on-polar-sections-cont_view).

## Rulings and deviations

| November ruling | Current contract |
| --- | --- |
| 1. Route | December scope extends both `state` and `geom` to any number of active particle states. The original restriction on `geom` is superseded. |
| 2. Bank | `state` scores every active state's coarse bank. Each direction is its own subspace. |
| 3. Seeds | Keep up to `topk` per state from the ordinary shift search. Fixed-shift runs use image-ranked seeds. In `geom`, use directions nearest the incoming pose. Since 2026-12-11 one of them is drawn per state and only it is solved. |
| 4. Solve order | Solve the drawn seed on its own half-map before sampling across states. A valid initial B-spline score survives a non-improving solve. |
| 5. Basin identity | Removed 2026-12-11 with the other seeds' solves: one solution per state has nothing to merge with. |
| 6. Draw | One keyed draw over the states' solutions. Store the solution actually drawn, including a non-modal draw, and use its section for sigma2. |
| 7. Weights | The drawn solution carries the particle's whole weight. |
| 8. Fallbacks | Empty states supply no seeds. With a valid local pose and an empty ordinary cone, seed the nearest cell. Mirror cones retain their cutoff. A particle with no valid solve retains its pose. A zero or non-finite temperature from particle power is counted here because the normalized section residual needs finite nonzero power. |
| 9. Single state | Both modes solve before sampling. The previous post-draw view route is retired. |
| 10. Readout | Count draws in the refined mode state and grid flips from the exhaustive bank's best state. Distributed workers publish counts for the master to sum. BENCH reports the view pass separately from the shift search. |
| 11. Workflows | `refine3D_states` supports local and global marches. `solve3D` forwards the key from stage 6 and uses the continuous state route for the final physical draw. Greedy catch-up restores its scheduled discrete bank. |
| 12. Solvers | The planted comparison below measured both solvers. The five-parameter search now uses LM. The L-BFGS-B arm is reproducible at SIMPLE `f4976e714`. |

The common shift prior required a change in `simple_pftc_shsrch_grad` outside the original file list. View candidates use the stored shift as their common prior centre. Shift and joint in-plane solves retain their own starting centres. The shared residual sigma2 bootstrap also needed an edit. It strips the inherited view key when constructing its `refine=sigma` child. The current manifest has a named schema with optional input records, so adding `cont_view` and `nspace` preserves existing manifests without a numeric version change. In the discrete local workflow, an explicit angular override now controls the fine geometric cone as well as the subspace prefilter.

## Progress and acceptance

| Phase | Evidence or remaining work |
| --- | --- |
| One solve per state (2026-12-11) | Three solves per particle cost three times the view pass, and 96 % of the extra solves of a beta-galactosidase `solve3D` (1,500 particles a pass, 3 parts of 10 threads on the M5) merged into the committed one. With one drawn seed that run fell from 370 to 283 s at FSC 0.143 of 3.89 Å against 4.03 Å, and streptavidin (5,000 a pass) from 428 to 334 s at 3.12 Å both ways; the discrete runs took 227 and 339 s. The basin merge, the basin draw, the extras counters and their readout fields were removed. `unit_pftc_align2D3D` and `polar_matching_bench suite=fills` pass. |
| solve3D default (2026-12-11) | `solve3D` sets `cont_view=lm` for its particle neighborhood stages when the key is not given and withdraws it from a run without one (`nstages` below 6, a `refine` other than `prob_neigh`, a `prob_neigh_mode` other than `state` or `geom`); `solve3D_addon` takes the solver from the manifest. The view solve no longer needs `inpl_cont`, whose default became `no` the same day. On the M5 (3 parts of 10 threads, seed 1, GPU route) beta-galactosidase ran in 269 s at FSC 0.143 of 4.03 Å (3.63 Å corrected) and streptavidin in 326 s at 3.12 Å (2.80 Å corrected), both without the key on the command line. |
| Draw law (U1), until 2026-12-11 | The test was removed with the basin draw; the draw across states is now `draw_posterior_row`, which has its own tests, and the matcher test below it still carries a non-modal state draw. As it was: the production draw runs against a six-basin, three-state oracle over 4,000 fixed keys. State and basin frequencies use four binomial standard deviations. The test checks argmin, representative identity, first insertion, within-state extras and weights to 1e-6. The controls rebase each state separately and force the best basin of the drawn state. A matcher test also carries a known non-modal draw through the stored state, shift, residual solution and insertion weights. |
| Search, partition and identity | The macOS Release build passed all 15 fast suites, including `unit_pftc_align2D3D`. The `polar_matching_bench suite=fills` gate passed for both solvers and both modes across thread counts, batch sizes and three parts. The `multistate_workflows suite=assignment` gate passed in shared memory and with two workers. The discrete geom arm and both continuous state solvers each retained all 1,500 planted labels and reproduced the shared labels with two workers. The fixture checks the occupied states around an empty middle state, fixed shifts and the zero-cone fallback. |
| Workflow handoffs | A three-state `solve3D nstages=6 cont_view=lm` run with `nsample=150` switched from stage-6 geom to state for its final draw at `topk=1 prob_beta=1`. It solved 4,500 candidates over all 1,500 rows and reconstructed all three states with populations 750/450/300. The default-mode run with `nsample=60` also completed, although two states had emptied before the final draw. Its single-state counterpart reached the final with 180 rows missing, searched 2,500 directions and finished at 1,500/1,500. Two-worker local marches with `local_ang_bound=0` completed in discrete and continuous mode. The continuous local and global marches restored the 2,500-direction greedy bank for catch-up. |
| Original grid-bias experiment (U2) | Deferred under the December memory-replacement scope. The half-map fixture distinguishes states and checks the saved pose and residual under both solvers. The separate 1,000-cell off-grid discrimination experiment, in which the discrete winner changes state after solving, has no verdict. |
| Replacement profiles (M and S) | Pending. Run the five-seed profiles below and compare memory, runtime and reconstruction quality before choosing a replacement. |
| `refine3D_states` default, validated (2026-12-13) | Run `rs_cont_view` on dell2 ([report](../completed/refine3D_states_cont_view_validation_report.md)), with the final assignment at `prob_beta=1`: `cont_view=lm` lost no label metric against `cont_view=no` on 20-seed profiles of `states`, `hard_states` and `consensus` under both pose policies, and gained the discrimination margin in three cells. Rotation error was lower in every cell (S +3.7 to +105). On F05 (80,000 particles) both arms separated at 1.000; LM reached 0.18° against 1.67°, docked closer in every pair, and used 1.7 GiB less per worker at twice the wall time. The state draw from one solved point per state is the subject of [refine3D_states_view_state_evidence.md](refine3D_states_view_state_evidence.md). |

#### One-thread no-change checks

The control is a separately compiled checkout of `5c98afb16`. Use identical seeds, thread counts, fixture files and settings for two control runs and the candidate build. Compare binary `ptcl3D` records, every exported particle field, all output map voxel payloads, FSC and canonical sigma2. Project paths, MRC headers, provenance and timing logs are excluded. One-block checks used `update_frac=0.1 topk=3 prob_beta=1`, the three-state assignment fixture in both discrete modes at 2,500/500 directions, and single-state LM geom on the populated Euclidean-pass project from `cont_refine3D_1jxy` at 1,000/1,000. Both control repeats and the candidate were byte-identical on every compared output in all three cases. The pose segments contained 1,500, 1,500 and 1,000 records respectively.

The one-thread assignment gate also updated the full 1,500-particle fixture at `cont_view=no`. Both control repeats reproduced identical bytes. The candidate's shared run matched their complete particle records, map voxel payloads, FSC files and sigma2 values. The only differing bytes in the 288,896-byte canonical sigma2 file were its eight-byte input-layout digest, which includes the fixture's stack path.

### One-iteration comparison on the three-state fixture

The macOS arm64 CPU runs started at the planted poses and labels of the 1,500-particle compositional beta-galactosidase fixture. Each copied project ran a residual sigma2 pass against the same three reconstructed maps before timing. The same 150 particles were then sampled in every run. Settings were `SIMPLE_SEED=20261211`, `topk=3`, `nthr=4`, `update_frac=0.1`, `prob_beta=1`, box 96, C1 and an 8 Å matching band. SIMPLE used its 198 Å box-default mask for the fixture's requested 200 Å diameter. Each row is a single run. Wall time covers the entire one-iteration command, including bank generation and reconstruction. Matcher peak RSS was recorded before assembly. Run peak RSS includes the remainder of the shared process.

| Mode | Solver | Directions per state | Matcher peak GiB | Run peak GiB | Matcher s | Wall s | Sections/solve | Median rotation error (°) | Median shift error (px) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| geom | Discrete | 2,500 | 1.760 | 2.019 | 3.03 | 6.84 | — | 1.46 | 0.05 |
| geom | Discrete | 20,000 | 12.420 | 12.420 | 6.17 | 18.21 | — | 0.58 | 0.031 |
| geom | LM | 1,000 | 1.100 | 1.279 | 4.02 | 7.19 | 16.184 | 0.11 | 0.021 |
| geom | L-BFGS-B | 1,000 | 1.102 | 1.280 | 10.67 | 13.91 | 54.296 | 0.11 | 0.021 |
| state | Discrete | 2,500 | 1.779 | 2.035 | 3.54 | 7.38 | — | 1.48 | 0.049 |
| state | Discrete | 20,000 | 12.455 | 12.455 | 6.73 | 18.78 | — | 0.58 | 0.031 |
| state | LM | 1,000 | 1.116 | 1.294 | 5.60 | 8.83 | 16.153 | 0.12 | 0.021 |
| state | L-BFGS-B | 1,000 | 1.117 | 1.297 | 12.13 | 15.37 | 53.416 | 0.12 | 0.021 |

All configurations retained the planted state on all 150 updated particles. The single-worker continuous runs each performed 1,350 view solves. This first iteration inserted one pose per updated particle. The multi-iteration states workflow also exercised weighted insertion with a previous FSC. In each LM mode, splitting the four threads over two workers reproduced the shared run's state, three Euler angles and two shifts for every updated particle. The rotation and shift columns measure error against the planted pose on those 150 rows.

These measurements describe local precision and memory starting at planted poses and labels. State recovery, convergence and run-to-run variation require different starts and repeated runs.

### Remaining comparison

Profile M below is taken over by the plan [refine3D_states_cont_view_validation.md](../completed/refine3D_states_cont_view_validation.md)
(2026-12-12; it supersedes the stopped run `ms_cont_view`), which replaces its five seeds and its
one-spread rule with 20 seeds a cell under both pose policies. Profile S stays as written here.

Use a fresh directory per arm and seed. Run the base first at seed offsets 0 through 4 to freeze its median and standard deviation per metric. Run the LM arm on the same offsets. Hold the thread count fixed within each profile. The 6VXX workflow sets one thread internally. The test front door applies `seed_offset` to the fixture and internal workflow seeds. For example, the LM arm at offset zero uses:

```sh
simple_test_exec test=multistate_workflows suite=states nthr=8 seed_offset=0 cont_view=lm
simple_test_exec test=simulated_workflow suite=6vxx nthr=1 seed_offset=0 cont_view=lm
```

Run each command in its own directory and substitute `no` for the discrete control. The M control uses the 2,500-direction state march. The S control uses the ordinary single-state stage schedule. The LM runs use 1,000 directions per state on the eligible stages.

| Profile | Pre-registered comparison |
| --- | --- |
| M, heterogeneous states | Record ARI, accuracy, largest population error and median rotation error. A lead passes every seed's workflow floors. Its median ARI and accuracy must each reach the control median minus one control SD. Improvement on either exceeds one control SD above the median. |
| S, single-state 6VXX | Record map correlation and FSC 0.143. Both medians must lie within one control SD and the arm may miss at most as many seeds as the control. |

The M command copies its BENCH reports beside `metrics.tsv` when a solver is explicitly selected. The S command keeps them in the solve3D execution directory. For every arm retain per-worker peak RSS, whole-iteration wall time, half-map FSC and populations. For continuous arms also retain view-pass wall and thread seconds, solves per particle, sections and evaluations per solve, the fraction of solves improving their seed, and grid flips where the bank supplies state scores. Record machine load and repeat one M seed three times per arm to measure timing spread. The original solver-selection experiment can be replayed at `f4976e714`. The LM-versus-discrete quality floors above still apply. A result on one architecture is a lead for that machine. Cross-architecture and real-data comparisons remain open.
