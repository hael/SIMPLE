# Conformational State Refinement (`refine3D_states`)

## Problem

Given particles with a common pose scaffold from consensus refinement, refine
several same-lineage conformational maps and their particle assignments. The
shared estimator, bandwidth schedule, and final reconstruction are described
in the [heterogeneity-analysis overview](README.md).

The input is either an existing label set, with or without project state
maps, or a single-state project (all particles in state 0 or 1), whose states
the [`flex_pca`](flex_pca.md) initializer derives at fixed poses. Flex
initialization needs `nstates >= 3`; `nstates` is a ceiling, because flex
merges indistinct states, and the run continues with the states it delivers.
Supplied reference volumes are not accepted; that input belongs to
[`classify3D_refs`](classify3d_refs.md).

## Algorithm

The frequency march defaults to continuous view refinement (`cont_view=lm`)
on a grid of 1,000 starting directions per state. The pose policy determines
how it chooses a starting orientation for each active state.

- `pose_policy=global` (the default) draws a seed from image-scored directions
  after searching the full grid.
- `pose_policy=local` draws a seed from nearby grid directions around the
  particle's incoming view.

Each state refines its seed against the particle's corresponding half-map.
The particle then draws one state from the refined scores and enters that
state's reconstruction at the selected pose. Set `cont_view=no` to use the
discrete neighbourhood search.

The workflow samples 10,000 particles per state, capped at 100,000 overall,
and balances the sample over projection-direction bins so every view
contributes to the state decision. State and pose assignments then follow the
common likelihood-ratio and probabilistic-assignment rules before each state is
reconstructed from its members.

After the march, every active particle draws its final state and pose at the
physical posterior (`prob_beta=1`, `topk=1`) using the last block's pose policy
and direction grid. These assignments determine the final state maps.

## Rationale

A shared pose and map lineage makes direct Euclidean state competition valid.
Classification at fixed poses is the flex PCA initialization; the pose policy
then chooses local or global conformational refinement, while balanced view
sampling keeps an initially larger state from winning solely through better angular coverage.

## Implementation

- Workflow: `src/main/commanders/simple/simple_commanders_refine3D.f90`; the
  frequency march and the flex_pca state initialization in
  `src/main/refine3D/simple_refine3D_states_controller.f90`.
- Frequency schedule: `src/main/refine3D/simple_refine3D_stage_plan.f90`.
- State assignment: `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` and
  `src/main/strategies/search/probabilistic/simple_strategy3D_prob.f90`.
- Policy: `doc/policies/heterogeneity/refine3D_states_policy.md`.
