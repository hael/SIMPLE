# refine3D_states with the continuous view solve: state evidence from the solved basin

Status, 2026-12-13: planned, not ruled. Base: `master` at launch, recorded in Phase 0. The base is not pinned
(maintainer's rule of 2026-12-08), so each comparison runs its control and its arms in one block on builds from
one export. Depends on: [refine3D_states_cont_view_validation.md](../completed/refine3D_states_cont_view_validation.md)
(validated: yes, report beside it).

## 1. Why

`rs_cont_view` (dell2, 2026-12-12 to 2026-12-13) found that L (`cont_view=lm`) beats D (`cont_view=no`) on poses
in every cell, by +3.7 to +105 spreads. L lost no label metric, but the only label metric it gained was the
discrimination margin. In `hard_states` global, accuracy is 0.80 for D and 0.76 for L (S −0.3), and one seed
fails for L only: s3 mixes its states at accuracy 0.414, where D reaches 0.644 from the same start. On F05, both
arms separate the states at 1.000 with identical accuracy at every iteration, so that set cannot rank them.

L and D weigh a state differently:

- **L** draws the state from one number per state: the cost at the optimum of the one seed it solved
  (`fill_batch_views`, then `assign_batch_views`).
- **D** draws over the whole state × neighbourhood table, so a state's weight is the sum over all its entries.

So in L a narrow, deep optimum weighs the same as a broad basin of equal depth. The refined best state differs
from the grid's best state (`GRID FLIPS`) in 256 to 443 of 3,000 particles per iteration in the failed seed, and
in 0 to 20 in `states`. Whether those flips move towards the truth is not measured.

## 2. Contract

- **Unchanged byte for byte at one thread** (`metrics.tsv` and the `states_iter*.txt` files):
  - `cont_view=no`;
  - every draw with one state;
  - the readout of Phase 0, which does not change any label.
- **What an arm changes.** The arms change only the loss of a state in the state draw of `assign_batch_views`. A
  particle's pose stays the solve of its drawn state.
- **Where that reaches.** The draw also serves the final assignment (F1 to F5) and `solve3D`'s final draw with
  more than one state, so an arm changes both.
- **Delivery.** The winner is left in the working tree, uncommitted. It replaces L's state loss without a new
  key. The maintainer reads it on a real set before it is committed; the report gives the command lines.

## 3. Decisions (proposed 2026-12-13)

1. **Readout.** Under `cont_view=lm` and `prob_neigh_mode=state`, each particle's grid best state
   (`view_grid_state`) is stored in `ptcl3D` beside the drawn state. The fixture scores it against the truth:
   - flips per iteration and in the final pass;
   - among the flips, the share in which the refined best state is true and the share in which the grid's is.

   The `geom` mode has no grid state, so it reports the refined state's accuracy only.
2. **Arm E, Laplace evidence; both policies.** A state's loss is its solved cost plus (T/2)·log det H:
   - H is the 5×5 Gauss–Newton curvature at the solve's end, with the shift prior included.
   - T is the draw's temperature (`prob_beta` × the particle temperature).
   - Terms that are equal across a particle's states are dropped.
   - A solve whose H is not positive definite keeps its bare cost; the run counts these.
3. **Arm M, discrete marginal; `state` only.** A state's loss is −T·log Σ exp(−d/T) over the state's evaluated
   entries in the neighbourhood table. The solved cost replaces the loss of the cell its seed came from. M adds
   no image score. Under `geom` the cone is not image-scored, so M does not run there.
4. **Profiles.**
   - Base L, E and M on `hard_states` and `states`, under `global` and `local`, at 20 seed offsets (0 to 19):
     five cells per route.
   - `consensus` (both policies, 20 offsets) for the winner against base L only.
   - Eight threads, two executions at a time, as in `rs_cont_view`.
5. **Reading** (V4 of `rs_cont_view`, ruled 2026-12-11).
   - **S** is the shift of the median, in units of the larger robust spread.
   - **Loss:** S at or below −3, or a count 5 or more below the control's.
   - **Gain:** S at or above +3, or a count 5 or more above the control's.
   - **Winner:** an arm wins if it gains on a label metric of `hard_states` and has no loss on any label, pose or
     map metric in any cell.
   - **Two winners:** take the one with the larger `hard_states` accuracy S; on a tie, take E, which covers both
     policies.
6. **Cost** is reported, not judged: view-pass wall and thread time, and the march's match time per iteration.
7. **Defaults taken without a question:**
   - the field name `grid_state`;
   - the arm names;
   - the existing loss floor (`max(score, 1e-30)`);
   - the run root `dell2:~/agent_runs/rs_state_evidence`.

## 4. Not in this plan

- More than one seed per state. It doubles the view pass, and one solve per state was ruled on 2026-12-11.
- Rescuing a drained state, and the missing final map when a state has particles in one half only. That is in
  `simple_rec3D_exec.f90` and `simple_final_rec.f90`, and it is reported in `rs_cont_view`.
- The `hard_states` stage cap.
- The GPU route.
- F05: it cannot rank the arms.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | readout only | fast gate; `suite=states nthr=1 seed_offset=0`, both arms, byte-identical with and without the readout; `suite=assignment nthr=4` |
| 1 | result-changing for L with more than one state; identical for D and for one state | fast gate; `suite=assignment nthr=4`; D and single-state identity at `nthr=1`; the profiles |
| 2 | docs | none |

## 6. Acceptance

- **H1.** In `hard_states` under `state`, the grid's state is true in more of the flipped particles than the
  refined state is. Measured in Phase 0 and reported; Phase 1 runs whatever the result.
- **H2.** An arm wins by decision 5. If no arm wins, that is a finding, recorded with its mechanism: flips,
  the share of H that is not positive definite, the change in margin.
- No new floor is set. The V4 thresholds were ruled on 2026-12-11 and are carried over unchanged.

## 7. Common rules and stops

- `grid_state` is the only new field; there is no new parameter or key.
- No floor or seed is changed. A failed execution is a result and is never rerun.
- The arms are patches on the export. Each is built in its own tree, and the arms run interleaved with the
  control in one block.
- Code comments cite no document.
- **Stops:**
  - D or a single-state draw is not byte-identical, and the cause cannot be fixed within the arm;
  - a gate cannot be made to pass;
  - a change is needed outside SIMPLE.
- **Not stops:**
  - a losing arm;
  - a cell the control cannot judge;
  - a file the change needs that is missing from the table (add a row and record it).

## 8. Phases

- **Phase 0, the base and the readout (about 6 h).**
  - Record the heads and the machine; build Release with tests; run the fast gate.
  - Add the readout of decision 1 and its fixture score, then run the identity gate.
  - Profile `hard_states` global L at 20 offsets.
  - Exit: the identity; the flip table (flips, and the share in which the refined state is true and the share
    in which the grid state is true, per iteration and in the final pass); the time plan.
- **Phase 1, the arms (about 20 h).**
  - Patch E and M; build the three trees from one export.
  - Run the profiles of decision 4, then the winner's `consensus` cells.
  - Exit: the V4 tables per cell; the verdict of decision 5; the winner applied to the working tree, with the
    gates of section 5 rerun.
- **Phase 2, the report.** Write `refine3D_states_view_state_evidence_report.md` beside this plan, covering
  labels, flips, poses, maps and cost per cell; then deviations, defects and evidence; then what is left open,
  including real-set command lines for the maintainer. If an arm wins, update
  `doc/policies/heterogeneity/refine3D_states_policy.md`, the row for ruling 6 in
  `multistate_continuous_view.md`, and the README row.

### File table

| File | What | Phases |
| --- | --- | --- |
| `strategies/search/probabilistic/simple_eul_prob_tab_neigh.f90` | readout; the arms' state loss | 0 1 |
| `strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | readout report | 0 |
| `strategies/search/probabilistic/simple_strategy3D_prob.f90` | storing `grid_state` | 0 |
| `strategies/search/simple_strategy3D_srch.f90` | the solve's log det H in `view_solve` | 1 |
| `pftc/simple_pftc_view_lane.f90` | the lane's final curvature | 1 |
| `opt/simple_opt_lm.f90` | the host solve's final curvature, if needed | 1 |
| `commanders/test/simple_commanders_test_highlevel_msworkflows.f90` | scoring the flips against the truth | 0 |
| `doc/policies/heterogeneity/refine3D_states_policy.md` | the state draw | 2 |
| `doc/implementation_notes/planned/multistate_continuous_view.md` | row for ruling 6 | 2 |
| `doc/implementation_notes/README.md`, this plan, its report | rows, Progress, report | each |

## Progress
