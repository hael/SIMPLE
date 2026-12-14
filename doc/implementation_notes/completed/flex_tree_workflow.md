# Flex tree workflow implementation note

The tree takes one set of particles with consensus poses and divides it, two ways at a time, into
groups that each reconstruct to their own map. Every node of the tree repeats the same short
sequence. This note describes that sequence in general terms, for the tails design (seeds from the
two ends of the leading coordinate, which replaced the earlier site seeding) with the variance
mask kept.

Code: `src/main/strategies/parallelization/simple_flex_tree_strategy.f90` (the node sequence and
the two ways of running it) and `src/main/flex/run/simple_flex_tree_project_gateway.f90` (the
stage projects); the program is `flex_pca mode=tree`.

## Input

- A project with the particles and their consensus poses, as they come out of the consensus
  refinement. The poses are not refined again before the tree starts.
- The consensus map of those particles (`vol1`).

The root node holds all selected particles.

## What a node does

1. **Starting map and mask.**
   A child starts from its parent's map of the state it came from. Its mask marks where the
   parent's state maps differ from one another, so the child looks where its parent varied.
   If the child's particles sit in fewer than two of those maps, it keeps its parent's mask.

2. **Fit.**
   A low-resolution flex_pca fit of the node's particles inside the mask, with the poses frozen.
   It gives every particle a small set of coordinates; the first coordinate is the node's leading
   direction of variation.

3. **State maps for the children.**
   The fit's states are refined in one quick low-resolution pass and reconstructed at the full
   box. These maps are not used to split the node. They exist so that each child can build its
   own mask in step 1. A state that loses all its particles in that pass is dropped and the node
   carries on with the states that remain.

4. **Seeds.**
   The particles are ordered along the first coordinate. The particles at the low end and the
   particles at the high end are each reconstructed into a seed map. Every particle starts on the
   side of the middle it falls on.

5. **Assignment.**
   A two-pass, two-state refinement starting from the two seed maps:
   - a first pass at low resolution, a few iterations, in which every particle goes to the map it
     matches better and its pose is adjusted locally;
   - the two states are reconstructed from all their particles;
   - a second pass at higher resolution, a few iterations, the same way.

6. **Split.**
   Each state that still holds particles becomes a child. The children are queued and go through
   the same six steps.

## The root

The root has no parent to take a mask from, so its fit is done in three moves: a fit of the whole
molecule, which gives coordinates only (no state maps); ten groups along that fit's leading
direction of variation, formed so that every group holds all views, reconstructed, with the mask
placed where those group maps differ; then the fit repeated inside that mask. From step 3 on the
root behaves like any other node.

## When a node stops

A node becomes a leaf when any of these holds:

- it is deeper than the depth cap, if one is set;
- it holds fewer particles than the particle floor;
- it holds too few particles for the fit to run;
- its fit leaves no state to start the seeding from;
- after the assignment only one state still holds particles.

In practice a branch ends at the depth cap or the particle floor: two seeds from the two ends of
a coordinate almost always leave two populated states, so the last condition rarely fires.

Nothing yet tests whether a split is real. A test that repeats each split on independent halves
of the node's particles, and keeps it only if both halves find the same difference, is being
evaluated.

## How it runs

The tree runs in one of two forms:

- With `nparts`, a controller keeps the tree record, runs each node as its own job, and writes the
  record after every decision, so a stopped tree can be resumed from the record. The node jobs
  and their steps never hold more than `nparts` x `nthr` cores at once (under a local queue, the
  machine's cores and memory): as many nodes run at once as fit. A child under the particle floor
  becomes a leaf in the controller, without a job. Each step gets one part per 40,000 particles
  (at most `nparts`); a node with several parts runs its fit as its own queue job and keeps only
  a small controller job itself.
- Without `nparts`, one process runs the nodes one after another. It shares nothing between jobs,
  so it can run on a node's local disk. It writes the tree record but cannot be resumed (it
  refuses a run folder that already holds `flex_tree`).

A node's refinement stages reuse its fit's noise estimate instead of each computing its own, and
a child's fit makes its state maps at box 64, the box of the pass that uses them.

A node's stage projects hold only its own particles, so what a node writes scales with its size
rather than with the whole input project. Each particle keeps its row number in the input project,
which maps the leaves back onto it.

## Output

A run leaves:

- `flex_tree/tree_leaves.txt`: one line per leaf, numbered in node order: the leaf, its node, its
  particles, its name and its map;
- `flex_tree/tree_labels.txt`: one line per row of the input project, the leaf the particle is in
  (0 = in no leaf);
- `flex_tree/leaves/`: the project with the leaves as its states (`rec.simple`) and their maps
  at the full box (`recvol_stateNN.mrc` with half maps); leaf, label, state and map numbers are
  the same everywhere. A leaf with particles in one half only cannot have a map and is left out
  (its particles are in no leaf); more than 99 leaves are reconstructed in batches (`leaves2`, ...);
- the tree record `flex_tree/tree_state.txt`: every node, its parent, its decision and the
  reason for it.

Each node runs in its own folder, `flex_tree/node_NNNNNN/`, which holds its stages. These folders
are removed once the leaves are delivered; a run that stops before then keeps them and resumes
from them.

## Fixed values

- Fit (step 2): the flex_pca keys given to the tree, `lp` among them.
- State maps (step 3): one pass at 15 Å, box 64, 2,500 directions; the maps at the full box.
- Seeds (step 4): each end holds 15,000 particles or a sixth of the node, whichever is smaller;
  the seed maps at box 64.
- Assignment (step 5): first pass 15 Å, box 64, 2,500 directions, three iterations; the states
  reconstructed at box 88; second pass 10 Å, box 88, 5,000 directions, three iterations.
- Particle floor (`minpop`): 3,000 particles by default; the root always runs.
- Depth cap (`maxdepth`): off by default. The root is depth 1, so `maxdepth=1` runs the root alone
  (its children are leaves) and `maxdepth=2` runs the root and its children.

## Open points

- The resolution limits and boxes of the passes are fixed. The boxes are in pixels, so how fine a
  pass can go depends on the size of the particle box in Å: with a 650 Å box, boxes 64 and 88
  cannot reach 15 Å and 10 Å.
- The stop test above.
- Rare states that do not lie along a node's leading coordinate are not what the tree looks for;
  they need a separate tool.
