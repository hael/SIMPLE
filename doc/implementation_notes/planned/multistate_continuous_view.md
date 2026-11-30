# Continuous view refinement for several states: the state route refines before it draws

Status, 2026-11-30: planned; decisions 6, 11 and 12 ruled by Hans the same day. Base: `36107a9b7`. Supersedes: none. Depends on:
`polar_continuous_view.md` Phases 0-2, in the tree (validated: unit tests T1-T4, the recovery fixture and the
`cont_refine3D_1jxy` smoke runs; the PorF verdict of its Phase 3 is pending, Hans's).

## 1. Why

`cont_view` refines the drawn pose's view on B-spline sections, but only for one state. The `state` route under the
key draws from the bank's KB scores and then refines the drawn pose and its `topk - 1` extras. With one state that
is harmless. With several, the draw also picks the state, and on a 1,000-direction bank the cells are about 6.4°
apart (sqrt(4π/1000) rad): a particle whose true view lies between cells in its own state can lose to another state
whose view sits near a cell. The aim is to validate a cont_view search that can replace the `prob_neigh state`
searches. It refines the `topk` best candidates of every state continuously, draws one basin (and with it the
state) at the tempered posterior over the refined solutions, stores the drawn pose, and spreads the particle over
that state's basins at the physical posterior. This is the law of today's discrete joint draw, with refined scores
in place of grid scores. The view solve is performance-critical, so both solvers are
measured.

**Checked at the base (`36107a9b7`).**

- Today's multi-state `state` mode makes one keyed draw over the candidates of every state
  (`assign_rows_neigh`, `simple_eul_prob_tab_neigh.f90`). Its extras come only from the committed state's row
  (`select_extras`). Before the draw the fill refines shift and in-plane rotation (not view) of the best
  `npeaks_inpl` (default 10) candidates **of each state** (`refine_best_neighbors`).
- The `geom` route under `cont_view` already refines before it draws: `fill_geom_views` solves `topk` seeds,
  `assign_geom_views` merges them into basins, makes one keyed draw (`RND_FAM_ASSIGN`) at `prob_beta * T` and keeps
  the extras at the physical `T` (`top_posterior_extras`), and `strategy3D_prob%commit_geom_view` commits.
  It hard-codes state 1 (`merge_view_basins(self%insert_cone, 1, ...)`; the fill skips particles of other states).
- The calculators are already indexed by state: `polarft_cont_calc%set_view_ref(state, iseven, rref)`,
  `sigma_contrib(..., state, ...)`, `euclid_sigma2%calc_sigma2_view(..., state, ...)`. `read_cart_refvols_view`
  reads `params%nstates` references into `cftc_view`.
- `merge_view_basins` takes `istate` for the cone. `prob_insert_poses` has no state field: an extra goes into the
  committed state's volume.
- The one-state restriction is a refusal of the parameters (`simple_parameters_phases.f90`: `cont_view refines one
  state`), tested in `test_cont_view` (`PARAMETERS_CONT_VIEW*` cases).
- **Where multi-state `prob_neigh state` runs today.** A default multi-state solve3D stops at stage 5
  (`NSTAGES_INDEPENDENT`) and never reaches the `prob_neigh` stages 6-8 (`PROB_NEIGH_REFINE_STAGE`). Stage 5 ran
  `prob_neigh` from 2026-10-16 to 2026-10-21 and lost states (`solve3D_policy.md`). Multi-state `prob_neigh state`
  runs by default in `refine3D_states pose_policy=global`: its march at 2,500 directions (`STAGE2_NSPACE`), on the
  consensus route used on real data. Single-state solve3D runs `prob_neigh state` in stages 6-8 (`NSPACE` 2,500,
  5,000, 5,000; `nspace_sub` 126, 252, 252).
- `topk` defaults to 3; `cont_view`'s bank defaults to 1,000 directions with `nspace_sub = nspace`.

## 2. Contract

- **Off-state.** With `cont_view=no` nothing new runs: every entry is byte-identical to the base at one thread. With
  `cont_view` on and `prob_neigh_mode=geom` the run is byte-identical to the base (geom is not touched).
- **One score model in the posterior.** Every entry of the draw and of the weights is a B-spline section score from
  a view solve. No KB bank score enters them. The bank only ranks the seeds.
- **One state per particle.** The draw picks one state. No weight crosses states. The particle's poses all go into
  that state's volume.
- **Keyed and partition-free.** The draw takes `rnd_draw_key(scope, particle, RND_FAM_ASSIGN)`. A particle's state
  and poses do not depend on threads, batches or parts.
- **Ownership.** The table (`eul_prob_tab_neigh`) seeds, solves, merges and draws in the assignment step.
  `strategy3D_prob` commits. The calculators are unchanged.

## 3. Decisions and rulings (2026-11-30, Hans)

1. **Route.** `prob_neigh_mode=state`, generalized to several states. No new mode value, no new parameter.
   `cont_view=lbfgsb|lm` is accepted with `nstates >= 1` under `state`. `geom` stays one state (still refused with
   `nstates > 1`).
2. **Bank.** The state fill runs as today: the exhaustive bank (`nspace_sub = nspace`, 1,000 unless given) of every
   active state, and the per-state shift refinement of `npeaks_inpl` candidates. Its cost is measured, not changed.
3. **Seeds.** Per active state, the `topk` (default 3) shift-refined candidates of lowest distance in the state's row.
   A state with fewer refined candidates seeds fewer. No seed from the incoming pose: the bank is exhaustive in every
   state, so the incoming pose's nearest cell has been scored.
4. **Solve before the draw.** Each seed takes the view solve (`strategy3D_srch%refine_extra_pose_continuously`, the
   geom fill's call) from its cell, in-plane index and refined shift, with the solver `cont_view` names. The pass runs
   in the assignment step after the batch store is built, in parallel over the batch's particles with per-thread
   search objects (the frame of `fill_geom_views`). A seed whose solve does not improve keeps its own B-spline
   re-score; a seed that is not evaluated is dropped.
5. **Basins within a state.** Each state's solutions are merged with `merge_view_basins` under that state's cone.
   Solutions of different states never merge.
6. **The draw (ruled 2026-11-30, Hans: store what is drawn, in every workflow).** One keyed draw
   (`RND_FAM_ASSIGN`) over the basins of all states. A basin's tempered mass is the sum over its members of
   exp(−β·T·(L − L_min)), with β = `prob_beta`, T the particle's temperature and L_min the particle's lowest refined
   loss over **all** states. The drawn basin's state is the particle's state. Its lowest-loss member is the committed
   pose, which the project stores and whose residual feeds sigma2.
   - The state follows its tempered marginal, and the basin that state's conditional. This is the law of
     `assign_rows_neigh` and `assign_geom_views` today.
   - The rule that holds in every workflow at this base, and that this plan keeps: the stored pose is the draw, and
     sigma2 takes the stored pose.
   - This replaces two earlier readings of the same day: a draw of the state alone with the state's best basin
     committed, and then its heaviest basin. Neither stores what is drawn.
7. **Weights within the drawn state.** The drawn state's basins are merged again at the physical T, and each
   basin's mass is the sum of its members' physical weights. `top_posterior_extras` keeps the committed (drawn) basin
   first, whatever its rank, and up to `topk - 1` others above `PROB_INSERT_WMIN`, with weights renormalized within
   the state. This is the geom route's rule and that of `select_extras`. The committed pose's weight is its own share
   and may be smaller than an extra's, as in every `topk > 1` route today. The sigma2 residual is the committed pose's
   view solve (`calc_sigma2_view`).
8. **Fallbacks.** No evaluated solve in any state: the particle keeps its incoming pose, counted (as geom's `nkept`).
   An empty state seeds nothing.
9. **One path.** With `nstates = 1`, `cont_view` with `state` takes the same refine-then-draw path. The post-draw
   view branch of the state route (`srch_prob`'s view branch for `state`, `resolve_extra_poses_view`) is deleted in
   Phase 2 once `scripts/probe_entity_users.py` shows no other user. Single-state `cont_view state` results change;
   no production default runs that combination (`refine3D_local` defaults to `geom`; no controller sets `cont_view`).
10. **Readout.** The state readout counts draws in the mode state, the state of the lowest refined loss. One new
    count, **grid flips**: particles whose lowest-bank-distance state differs from their lowest-refined-loss state.
    BENCH reports view solves per particle and sections per solve. `write_prob_readout`, `read_prob_readout` and
    `add_prob_readout` change together.
11. **Validation wiring (ruled 2026-11-30).** `solve3D` and `refine3D_states` gain the existing key `cont_view` as an input (default
    `no`, help text "validation"). solve3D forwards it to the stages from `PROB_NEIGH_REFINE_STAGE` with `nspace` =
    `nspace_sub` = 1,000. `refine3D_states` forwards it to its `prob_neigh` march (`pose_policy=global`) with the
    same bank. `cont_view` joins `MANIFEST_INPUT_KEYS` and `MANIFEST_REPLAY_KEYS`, and `MANIFEST_VERSION` is bumped.
12. **Both solvers, measured (ruled 2026-11-30).** `lm` and `lbfgsb` are supported and judged on every gate and
    profile: the view solve is performance-critical code. The cont_view report's 1jxy smoke runs (10-15 sections per
    solve for `lm` against 53-56 for `lbfgsb`, the same resolution) are one state and one set. Several states change
    the seeds per particle and the share of solves that start far from their optimum.

Defaults taken without a question: the name `grid flips`; the plan's file name; the 1,000-direction bank in the
forwarded stages (the cont_view default).

## 4. Not in this plan

- Any change to what other workflows store or take sigma2 from: they already store the draw and take sigma2 from it
  (decision 6).
- Soft states (a particle in several state volumes), a state field on `prob_insert_poses`.
- `geom` with several states; the Laplace (curvature) term in basin masses.
- Changing `npeaks_inpl`, the per-state shift refinement or the bank scoring kernel.
- `cont_view` as a default anywhere; the PorF verdict of `polar_continuous_view.md`.
- The base defect of the polar sigma2 shift frame (`polar_continuous_view_report.md`, section 7).
- The cc objective; `refine=cont`; solve3D's stage ladder other than the forwarded key; `solve3D_addon` and
  `solve3D_chunks` beyond the manifest key.
- Out of bounds: `src/main/pftc/**`, `src/main/cftc/**`, `src/main/sigma2/**`, `src/main/volume/**`. A needed change
  there is a stop.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | — |
| 1 | tests-only | U1 with its negative controls; fast gate |
| 2 | result-changing under `cont_view` + `state`; identical otherwise | the no-change cases byte-identical; `fills` and the extended `multistate_assignment`, each for both solvers; U2 for both solvers; fast gate; `unit_pftc_align2D3D`; `unit_core` |
| 3 | identical with the key off; result-changing on | the no-change cases; the command-line and manifest suites; the stage-cline check |
| 4 | measurement | the verdicts of section 6 |

## 6. Acceptance

**U1, the draw's law (Phase 1, unit, no images).** The draw and the weighting are one pure routine in
`simple_eul_prob_tab_utils.f90`, tested on planted basin sets: 3 states, 2-3 basins each, known losses.
- Over 4,000 keys the drawn state's frequencies lie within 4 binomial SDs of the tempered marginals computed from
  the losses (4 is guessed).
- Over the same keys, each basin's draw frequency lies within 4 binomial SDs of its tempered mass.
- At argmin temperature the lowest-loss basin is drawn.
- The committed pose is always the drawn basin's lowest-loss member, and it is the first entry of the kept set.
- The extras come only from the drawn state, and their weights equal the physical-temperature masses renormalized
  within the state, to 1e-6 (guessed).
- Negative controls: taking L_min per state instead of over all states must fail the frequency test. Committing the
  drawn state's lowest-loss basin instead of the drawn basin must fail the committed-pose check.

**U2, the grid-bias fixture (Phase 2).** Two states on the 4-blob phantom of `simple_pftc_inplane_tester.f90`. State
1 is the true map; state 2 is the phantom with one blob weakened. The particle is a noiseless projection of state 1
at a view off the nearest of 1,000 cells. Phase 0 searches, on the base, for the offset (≤ one grid spacing) and the
blob weight at which the discrete bank prefers state 2. If no such setting exists, stop and report.
- With the setting frozen, the new path at argmin temperature assigns state 1 and recovers the view to ≤ 0.25°
  (guessed; the cont_view plan's floor), with each solver. Sections and evaluations per solve are recorded per solver.
- The discrete route assigns state 2, which shows the fixture is live.

**No-change cases (one thread, two base runs first, exclusions declared in Phase 0).**
`multistate_assignment` at `nthr=1`, and a by-hand one-block `refine3D refine=prob_neigh prob_neigh_mode=state
nstates=3` on the state fixture at `nthr=1` (Phase 0 records the command). Both have `cont_view=no`. A
single-state `cont_view=lm prob_neigh_mode=geom` run on the `cont_refine3D_1jxy` project, as the cont_view plan's
no-change case did.

**Partition and thread independence, per solver.**
- `polar_matching_bench suite=fills` gains the new route with `cont_view=lm` and with `cont_view=lbfgsb`: one thread
  against the team, other batch sizes, three parts, identical by particle.
- `multistate_assignment` gains a block per solver with `prob_neigh_mode=state`. Shared memory and two workers must
  give identical state assignments, the rule its existing block has.

**Profiles (Phase 4), pre-registered.** Five seeds per arm (`test=profile`; Phase 0 verifies the command). With five
seeds a result is a lead, not a finding. Three arms per profile:
- A is the base;
- H-lm is `cont_view=lm` with 1,000 directions;
- H-lbfgsb is `cont_view=lbfgsb` with 1,000 directions.

The profiles:
- **M, multi-state:** `multistate_workflows suite=states`. A runs the discrete `state` march at 2,500 directions.
  Metrics are the route's truth metrics: adjusted Rand index, accuracy, largest population error, median rotation
  error. s is A's SD over its five seeds per metric (measured in Phase 0, frozen before an H arm runs). An H arm is a
  lead if it passes the route's floors in every seed and its median ARI and accuracy are ≥ A's median − s. It is
  better if either exceeds A's median + s.
- **S, single-state solve3D:** `simulated_workflow suite=6vxx`, stages 6-8 under the key in the H arms. Metrics are
  the map correlation and solve3D's FSC 0.143. s is from A, frozen. An H arm is a lead if both medians are within s
  of A's and it misses no more seeds than A.

**Solver verdict, per profile.** Among the H arms that are leads:
- the one better by more than s on the profile's primary metric (ARI for M, FSC 0.143 for S) wins;
- otherwise the one with the lower median thread-seconds of the view-solve pass wins, if the difference exceeds
  twice the repeat spread of that timing. The spread is measured at the end of Phase 2: each solver run three times
  on one seed of M, frozen before Phase 4. A difference within it is a tie, and both solvers stay.

**Timing protocol (performance-critical).**
- Idle machine, with the load recorded.
- Arms interleaved seed by seed from one build.
- Per run, from BENCH:
  - wall time and thread-seconds of the whole alignment and of the solve pass;
  - view solves per particle;
  - sections and cost evaluations per solve;
  - the share of solves that commit.
- Both solvers also run on the second architecture before a solver is called the winner (Mac and Dell). A winner
  measured on one machine is reported as a lead for that machine.

Reported, not gated:
- grid flips per iteration;
- peak RSS;
- a by-hand multi-state solve3D with `nstages=8` on the `shc` fixture, if Phase 0 finds it runnable;
- the maps, which Hans reads;
- a real heterogeneous set Hans names, which Hans runs. No default is set before that read.

## 7. Common rules and stop conditions

No new parameter. No floor, tolerance or assertion relaxed. Fix as you go, with a file-table row first. Thread policy
as in `simple-modern-fortran` (OpenMP): the solve pass sizes per-thread objects by `omp_get_max_threads()` read
before the region, raises errors after it, and gets a team-against-serial check (covered by `fills`).

Stops:
- U2's fixture has no live setting;
- a change is needed in an out-of-bounds folder;
- a no-change case differs;
- `fills` or the parts check differs;
- a file outside the table;
- an H arm's wall time on M exceeds 5× A's (guessed): stop before the remaining seeds and report.

Gates no ruling waives: the no-change cases, `fills` and the parts check of `multistate_assignment` for both
solvers, U1's negative controls, the fast gate.

## 8. Phases

- **Phase 0, baseline.**
  - Release and Debug builds, the fast gate, `unit_pftc_align2D3D`, `unit_core`, `fills`.
  - The no-change cases twice each at one thread, with exclusions declared.
  - The A arms of M and S over five seeds, and s frozen.
  - U2's dry run on the base, with its setting frozen.
  - Whether the multi-state solve3D `nstages=8` command runs.
  - Exit: all recorded in Progress, s and U2's setting frozen.
- **Phase 1, the draw (tests-only).** The pure routine of decisions 5-7 in `simple_eul_prob_tab_utils.f90` and U1 in
  `simple_eul_prob_tab_tester.f90`. Exit: U1 and its negative control pass, and the routine is called only from the
  tester.
- **Phase 2, the search (result-changing under the key).**
  - The parameters' lift (decision 1).
  - The seeds, the solve pass and the generalized assignment in `simple_eul_prob_tab_neigh.f90`.
  - The generalized commit in `simple_strategy3D_prob.f90`.
  - The retired post-draw branch (decision 9), with the probe's evidence.
  - The readout (decision 10).
  - The `refine3D_policy.md` `cont_view` section rewritten.
  - The parameters tester's cases, the `fills` route and the `multistate_assignment` block.
  - Exit:
    - section 5's Phase 2 gates pass for both solvers;
    - U2 passes for both solvers;
    - a `suite=states` run completes with each solver;
    - the timing repeat spread (three runs per solver on one seed of M) is recorded and frozen.
- **Phase 3, the wiring (decision 11).** The solve3D and refine3D_states inputs, the forwarding, the manifest and
  `solve3D_policy.md`. Exit:
  - the no-change cases pass;
  - `unit_core suite=command_line` and `unit_project suite=solve3D_manifest` pass;
  - a stage-cline check shows `cont_view` and `nspace = nspace_sub = 1000` exactly on the stages from
    `PROB_NEIGH_REFINE_STAGE` and on the states march, and on no other stage.
- **Phase 4, the verdicts.** The H-lm and H-lbfgsb arms of M and S over five seeds, interleaved; the quality and
  solver verdicts by section 6; the second-architecture timing of both solvers on one seed of M; the report
  `multistate_continuous_view_report.md`. Exit: the verdicts and the report are in Progress.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | the pure draw and weighting routine; readout fields | 1, 2 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_tester.f90` | U1; U2 if it fits there | 1, 2 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_neigh.f90` | seeds, solve pass, generalized assignment | 2 |
| `src/main/strategies/search/probabilistic/simple_strategy3D_prob.f90` | generalized commit; retired post-draw branch | 2 |
| `src/main/strategies/search/simple_strategy3D_srch.f90` | the view entry points, if needed; retirement | 2 |
| `src/main/strategies/search/simple_strategy3D_matcher.f90` | BENCH counts, if needed | 2 |
| `src/main/strategies/search/simple_strategy3D_inplane_tester.f90` | U2 if it fits there (the phantom) | 2 |
| `src/main/params/simple_parameters.f90`, `simple_parameters_phases.f90`, `simple_parameters_tester.f90` | the lift, help text, cases | 2 |
| `src/main/ui/simple/simple_ui_refine3D.f90` | help text | 2 |
| `src/main/commanders/test/simple_commanders_test_highlevel_msworkflows.f90` | the `multistate_assignment` block | 2 |
| `src/main/commanders/test/simple_polar_matching_bench.f90` | the `fills` route | 2 |
| `src/main/solve/simple_solve3D_controller.f90`, `simple_solve3D_utils.f90` | forwarding to the stages | 3 |
| `src/main/solve/simple_solve3D_manifest.f90` | manifest keys and version | 3 |
| `src/main/simple_refine3D_states_controller.f90` | forwarding to the march | 3 |
| `src/main/commanders/simple/simple_commanders_solve3D.f90` | if needed | 3 |
| `src/main/ui/simple/simple_ui_solve3D.f90`, `simple_ui_heterogeneity.f90` | the inputs | 3 |
| `doc/policies/3D/refine3D_policy.md` | the `cont_view` section | 2 |
| `doc/policies/3D/solve3D_policy.md` | the forwarded key | 3 |
| this plan, `multistate_continuous_view_report.md` | Progress, report | 0-4 |

## Progress

(one entry per phase, written by the run)
