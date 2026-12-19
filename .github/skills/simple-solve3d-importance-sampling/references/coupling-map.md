# Solve3D Importance Sampling and Fractional Updates

## Scope

This note explains how SIMPLE couples:

- outer particle-subset selection driven by `nsample` / `update_frac`
- inner importance-style sampling used by probabilistic orientation assignment
- downstream reconstruction behavior that depends on the realized subset

Keep these layers separate. The code is easier to understand when split into
policy, bookkeeping, assignment, and reconstruction.

## Core Contract

### 1. Solve3D owns the run's update fraction

`src/main/commanders/simple/simple_commanders_solve3D.f90` computes the
`update_frac` of the whole run before the stage loop.

Important details:

- `nsample` defaults to `NSAMPLE_SOLVE3D_DEFAULT` (10,000) and is the only
  public sample-size control; `nsample_start`/`nsample_stop` are refused.
- `update_frac = nsample * nstates / active`, capped by
  `UPDATE_FRAC_MAX = 0.9` so fractional update stays on.
- When `nsample / active > FULL_SAMPLE_SWITCH_FRAC` (0.9) the run forces full
  active sampling: the stage lines carry no `update_frac`, `nsample`
  or trailing reconstruction (`force_full_sampling_mode`).
- On the ini3D routes the initial subset is a class-balanced draw over the class units
  whatever `balance` is (`sample4update_class`, or `sample4update_cnt` without a 2D solution) with
  `updatecnt` set to 1 for the drawn particles.

That same command writes the sampling units to `CLASS_SAMPLING_FILE`
(`clssmp.bin`, `make_class_samples` in `simple_view_partition_sampling`): one
unit per selected 2D class with its `group` (0 under `balance=class`, the
class-average group under `balance=cavg`; class units under `none`, used only
by the initial draw), and under `class` or `cavg` prints the unit table with the
expected visits per particle before the first stage. Stages only read the file. Nothing in this
layer uses 3D maps, poses or projection directions.

### 2. The stage controller changes search mode and sampling together

`src/main/solve/simple_solve3D_controller.f90` (a submodule of
`simple_solve3D_utils`) emits the per-stage `refine3D` command line.

Search mode by stage:

- single-state: stages 1-2 `prob_neigh` with `prob_neigh_mode=shc`, stages
  3-5 `prob`, stages 6-8 `prob_neigh` with `prob_neigh_mode=state`
- multi-state (`nstates>1`, independent states): stages 1-2 `shc` (stage 2
  also exits on the scanned fraction, `scan_exit`), `prob` from stage 3, and
  `prob_neigh` with `prob_neigh_mode=state` from the first stage whose
  `nspace` reaches `NSPACE_MULTI_MAX` (2,500; stage 5,
  `multistate_prob_neigh_stage`); no stage exceeds 2,500 directions; by default
  the run stops after stage 5 (`nstages=5`, `lpstop=6`)
- `nstates` alone selects single-state or independent multi-state stage
  rules; solve3D has no `multivol_mode` input and no docked split

Sampling by stage:

- every stage carries the run's `update_frac` and `balance` (plus `nclust`
  for `cavg`); `balance` defaults to `class` for one state with a 2D solution, `none` otherwise
  (`set_balance_default`; why: solve3D policy, section 3, sampling units)
- no per-particle score in any free draw: under `none` the global lowest
  `updatecnt` tiers, under `class`/`cavg` each unit's quota from the whole
  class, lowest `updatecnt` first
- single-state, fractional, particles, not an add-on: one sticky subset from
  the run's first stage through `STICKY_LAST_STAGE` (4; `holds_sticky_subset`,
  whatever the entry stage), drawn at the first stage's first iteration as the
  particles with the best 2D objective values (`sticky_sampling=best`; under
  `none` the best of the whole set, under `class`/`cavg` the best
  of every unit, as many as its quota), and kept by the next stages through 4 (`keep`): the
  shc neighbourhood search of stages 1-2 climbs from each particle's random
  start orientation at the first iteration (no dense first pass:
  `has_been_searched` counts the random start as a search; a policy that adds
  particles during the shc stages needs its own first-pass rule for them),
  and the subset's map consolidates before new particles arrive; a stage-4 entry
  (supplied volumes, `cavg_ini`, `cavg_ini_ext`) holds it for that stage; from
  stage 5 every iteration redraws with no score. Multi-state runs, add-ons, the
  class-average route and full sampling hold none
- the release: before the first free stage the commander sets every
  `updatecnt` to 0 (`release_sticky_subset`, `simple_solve3D_utils`, called at
  each stage boundary of `exec_solve3D`), so the subset, whose count grew by one
  per sticky iteration, competes with the never-searched particles instead of
  sitting out the free stages; a particle the free stages never draw goes to the
  terminal missing-update pass
- `trail_rec=yes` from `TRAILREC_STAGE_SINGLE` (`STICKY_LAST_STAGE + 1` = 5)
  single-state, where the free sampling starts (while the subset is held the
  blend weight would be 1: only the subset has counts), and from
  `TRAILREC_STAGE_MULTI` (8) multi-state
- the commander's unit table counts its planned draws from the first free stage
  (`solve3D_first_free_stage`)

Stage omission: a stage after the first, before the last and other than the
axis-search stage is skipped when the measured FSC=0.5 already resolves past
its planned limit (`solve3D_stage_behind_fsc05`, `>>> SOLVE3D OMITTING STAGE`).

This is the main place where the code couples search strategy, sampling size,
and reconstruction behavior.

## Bookkeeping Layer: `simple_oris`

### 3. `sampled` and `updatecnt` are the handshake

`src/main/ori/simple_oris_sampling.f90` defines the subset-management routines.

Key routines:

- `sample4update_class`: nested equal quota over the units of `CLASS_SAMPLING_FILE`
  (equal over groups, then over the units of a group, then lowest `updatecnt`);
  `class_sample_quotas` and `class_sample_sweep` give the expected quotas and the
  draws one full sweep takes (`max ceil(pop/quota)`); with the optional `scores`
  (one per row) a unit takes its best-scoring particles, whatever their update
  counts
- `sample4update_rescore`: the latest round again, `sampled`/`updatecnt` advanced
  once (the `sticky_sampling` schedule of `refine3D_states` frequency blocks and
  solve3D stages 1-4)
- `sample4update_cnt`: prefers particles with lower `updatecnt`; with the
  optional `scores` the best-scoring active particles instead
- `sample4update_missing`: the particles never updated (`update_missing`)
- `sample4update_reprod`: reproduces the most recent sampled subset exactly
- `sample4update_updated`: retrieves all particles updated in a previous step

Interpretation:

- `sampled` identifies the current sampling round
- `updatecnt` counts how often a particle has been selected for update (under
  sticky sampling: every iteration it spent in the subset)
- `incr_sampled_updatecnt` advances both the round marker and per-particle
  history when requested

### 4. Realized update fraction is recovered from bookkeeping

`src/main/ori/simple_oris_getters.f90` implements `get_update_frac`,
`get_group_update_counts` and `get_state_update_fracs`.

They do not return the command-line target. Per state (or globally):

- numerator `n`: active particles in the latest `sampled` round
- denominator `N`: active particles with `updatecnt > 0`

So the realized fraction is that of the currently updated subset within the
active updated pool. Under `m_estimator=flex` both are applied weight masses.
After solve3D's release `N` counts only particles drawn since it, so the
trailing chain that the first free iteration seeds represents exactly the
particles whose images it holds.

## Update Selection During Refinement

### 5. Non-probabilistic refine samples directly

`src/main/strategies/search/simple_matcher_smpl_and_lplims.f90` provides
`sample_ptcls4iter3D` and `sample_ptcls4update3D`.

Behavior:

- `update_missing`: `sample4update_missing`
- otherwise `sample_ptcls4update3D`: all active particles when `l_update_frac`
  is false; `sample4update_rescore` with `sticky_sampling=yes|best` and
  `which_iter /= startit`, or with `sticky_sampling=keep` at every iteration; `sample4update_class` for `balance=class|cavg`;
  `sample4update_cnt` for `balance=none`; under `best` the draw passes the
  `ptcl2D` `corr` of every row (`sticky_draw_scores`, random with a log line when
  the project has none)
- distributed: when `master_draws_sample3D` holds (every `refine=prob*`
  pass; else fractional, not follow-up/missing/eval/sigma) the master draws once
  over the whole project and writes it; each part reproduces its range with
  `sample4update_reprod`

### 6. Probabilistic refine: the owner draws once, parts reproduce

`refine=prob|prob_neigh` run their table inside `refine3D_exec`; there is no
pre-step. `sample_ptcls4prob3D` (`simple_matcher_smpl_and_lplims.f90`) is run
by the project owner (the shared-memory matcher, or the distributed master
before scheduling):

- `updatecnt` and `sampled` are cleared only at `startit == 1` on the first
  iteration (solve3D's commander also sets every `updatecnt` to 0 between
  stages, at the sticky subset's release)
- the active subset is chosen by `sample_ptcls4update3D`, keyed on the run's seed, the program, the
  pass and the iteration (`sample_rnd_key`; `adopt_run_seed` records the seed)
- the distributed master writes it to the project file before the parts start

In `src/main/strategies/search/simple_strategy3D_matcher.f90`
(`sample_particles_for_update`):

- distributed parts of a probabilistic or master-drawn pass and the
  `pose_cont=yes` follow-up pass use `sample4update_reprod` (it stops if the field
  was never sampled)
- the pipeline fills, draws and searches on the same prepared batch, so search
  and assignment operate on the exact same particles
- the reconstruction of the subset copies the images (or cropped records) the
  search pass read into the pass buffer instead of re-reading stacks

This is the most important contract in the whole workflow.

## Inner Importance Sampling

### 7. Probabilistic tables do their own candidate sampling

`src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` and
`simple_eul_prob_tab_neigh.f90` implement the inner importance-style sampling
logic, with the samplers in
`src/main/pftc/simple_eul_prob_tab_utils.f90`.

Important points:

- the fill draws each reference's in-plane rotation from the tempered
  posterior over every grid rotation at the particle's temperature
  (`gen_posterior_val`, `ptcl_posterior_temp`; `prob_beta` tempers it) and
  shift-refines the best `projs_ns` references (`calc_num2sample` on
  `prob_athres` and the mean pose change: a search budget, not a posterior
  quantity; sizing it by the unrefined row's mass broke PorF, 2026-10-25)
- `assign_batch` (`assign_rows`, `assign_rows_neigh`) draws each particle's
  projection from the tempered posterior over its row (`draw_posterior_row` at
  `prob_beta` times the temperature the fill kept, keyed on the particle); the state label is the deterministic argmin over states; no
  reference is forced to be populated (the balanced frontier was deleted
  2026-10-24)
- `prob_neigh` restricts this to neighbourhood candidate sets
  (`prob_neigh_mode=state|geom|shc|snhc`), the current pose among the
  candidates
- `angle_sampling` and `sample_bounded_dists` belong to the SHC strategies
  (`refine=neigh`, the 2D `*_smpl` modes), not to the tables

This sampling is not the same as the outer `update_frac` selection:

- outer selection chooses which particles participate this iteration
- inner sampling chooses which candidate orientations or references are explored
  for each participating particle

## Reconstruction Consequences

### 8. Volume assembly consumes the realized fraction

The PCG master (`rec3D_master_exec` in
`src/main/strategies/parallelization/simple_rec3D_exec.f90`) does not choose particles.

Its coupling to sampling appears when `trail_rec=yes`:

- the realized per-state fraction `f = n/N` is always computed
- the applied weight `u` is `ufrac_trec` only for a single-state run with a
  parsed override (`l_ufrac_trec_defined`), otherwise `f`
- current partial accumulators are scaled by `u/f` and the trailing chain by
  `(1-u)*N/M` (`population_blend_weights`); the chain records `M = N`

So the realized particle subset affects how strongly the new reconstruction
replaces the previous one. The details are in
`.github/skills/simple-frac-update-trailing/`.

## Practical Reading Order

For explanations:

1. `simple_commanders_solve3D.f90`
2. `simple_solve3D_controller.f90`
3. `simple_matcher_smpl_and_lplims.f90`
4. `simple_oris_sampling.f90`
5. `simple_refine3D_strategy.f90` (the master's draw)
6. `simple_strategy3D_matcher.f90`
7. `search/probabilistic/simple_eul_prob_tab*.f90`
8. `simple_rec3D_exec.f90`

For modifications:

1. change policy in solve3D or stage-controller code
2. confirm `simple_oris` bookkeeping still matches the intended subset semantics
3. confirm distributed parts and the follow-up pass reproduce the owner's draw rather than resample
4. confirm trailing reconstruction still uses the intended realized fraction
5. confirm reconstruction still takes the pass buffer's images or records
