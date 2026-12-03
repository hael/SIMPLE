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

`pose_policy` controls how much of the pose may move while states are decided:

- `local` permits the direction to move within the coarse Voronoi cell of its
  previous value. The bound $\alpha$ in degrees sets the number of cells
  to match the cone's solid angle.

    $$
    \mathrm{nspace}_{\mathrm{sub}}=\min\left(5000,\max\left(2,\frac{2}{1-\cos\alpha}\right)\right).
    $$

- `global` (the default) performs a full coarse peak search across all
  directions and states in every iteration.

The workflow samples 10,000 particles per state, capped at 100,000 overall,
and balances the sample over projection-direction bins so every view
contributes to the state decision. State and pose assignments then follow the
common likelihood-ratio and probabilistic-assignment rules before each state is
reconstructed from its members.

## Rationale

A shared pose and map lineage makes direct Euclidean state competition valid.
Classification at fixed poses is the flex PCA initialization; the pose policy
then chooses local or global conformational refinement, while balanced view
sampling keeps an initially larger state from winning solely through better angular coverage.

## Implementation

- Workflow: `src/main/commanders/simple/simple_commanders_refine3D.f90`; the
  frequency march and the flex_pca state initialization in
  `src/main/simple_refine3D_states_controller.f90`.
- Frequency schedule: `src/main/simple_refine3D_stage_plan.f90`.
- State assignment: `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` and
  `src/main/strategies/search/probabilistic/simple_strategy3D_prob.f90`.
- Policy: `doc/policies/heterogeneity/refine3D_states_policy.md`.
