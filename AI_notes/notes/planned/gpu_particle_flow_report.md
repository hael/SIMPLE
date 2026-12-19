# The particle's work in one flow through the GPU: report of the run

Run `gpu_particle_flow`, 2026-12-16 to 18, unattended, on the M5 Ultra; base SIMPLE `27b64b4eb` with its launch
difference, mlx-fortran `6a12aae` unchanged. Plan: [gpu_particle_flow.md](gpu_particle_flow.md), whose Progress
section holds the detail of every phase. Nothing is committed; the phases' diffs are in
`~/agent_runs/gpu_particle_flow/review/`.

**The seed rule passed**, on fewer seeds than the plan asked for and on the tree before the last fix: against
the same tree's CPU-only route (ruling R16) the new GPU route had no poorer streptavidin run in 16 seeds where the
control had one, and four poorer TRPV1 runs in 6 seeds where the control had the same four. A `solve3D` run in
the main layout (three parts of ten threads) takes, new route against the CPU-only route of the same tree:
streptavidin 69 s against 332 s, TRPV1 190 s against 999 s, beta-galactosidase 109 s against 220 s, FlhB 274 s
against 1,241 s; against the GPU route of the base it started from ("today's"), streptavidin 64 to 71 s against
218 to 258 s in this block, and in Phase 3's block TRPV1 221 s against 865 s, FlhB 265 s against 821 s and
beta-galactosidase 109 to 112 s against 169 to 198 s. **Not validated:** CUDA (every kernel's text passes
clang's CUDA front end and runs on the CPU against its Metal reading; nothing ran on an NVIDIA card); Linux (no
build or gate off this Mac); FlhB's resolution, which is two FSC shells below the CPU-only route's at the
median of three seeds, outside the quality rule; the several-state set, where the routes are alike at the one
seed both ran on a quiet machine and no route separates the three states; the seed rule on the final tree, which
differs from the block's by a memory fix found in the block's own records (finding 1; nine runs set the two trees side by side: the same walls and shells, and no breaching record on the final tree); the plan's
full 24 and 10 seeds; PorF, PfCRT and msp1.

## 1. What was learned

1. **The memory rule was broken in every several-state run and no gate saw it until the last block.** In dense
   passes over 7,500 references the peak was 1.07 to 1.08 of the work share as the record read it. Most of that
   was the record (its resident line left out the kept observations); the rest was real: the matching device's
   count left out the centring lattice's arrays and the held batch, so it chose two chunks in flight where one
   fits, and the library releases a collected chunk's arrays late. Fixed in Phase 5 (four files); those passes
   now peak at 0.48 of the share. The rule had held in every record of four blocks because no block held a
   several-state run and the device tests assert it far below the share.
2. **The prototype's speed carries over into production code.** With ports, a budget, tests against double
   precision, several states, uncropped passes and rings to 2,040 rotations, every stage group of a `solve3D` run
   is within 1.25 of the prototype's time in the same block (Phase 3: 0.81 to 1.12).
3. **The card's shift search is as good as the host's for the outcome on three sets of four.** Decision 1 let the
   GPU route have a search of its own (a screen on a hexagonal lattice, then a quadratic fit). Seed by seed the
   two routes end in the same class of solution on streptavidin, TRPV1 and beta-galactosidase.
4. **FlhB is where the GPU route is behind the CPU-only route:** direct FSC 0.143 at shells 61, 62, 62 against 64,
   63, 64 over three seeds (FSC 0.5 two to three shells lower), at 0.22 of the wall. The base's GPU route was
   further behind (59 in Phase 3's block). Not explained.
5. **TRPV1 under `nsample=10000` ends in a poor solution at four seeds of six, on every route**, the CPU-only one
   and the base's included. Every block before Phase 4 ran seed 1 alone, one of the two good ones. Its six
   seeds therefore say little about the routes.
6. **A final resolution proves nothing about a part of the pipeline, three times over.** A host table fed from
   transforms fetched back from the card lost two shells on streptavidin while every device test passed (Phase 3:
   removed, cause not found). The first on-card view loop passed every gate and a block of eighteen runs and
   left a fifth of its solves unimproved in `refine3D_states` (Phase 4: two float32 floors; found through an
   ungated line of the bench record). And the insertion device differed from the host by 2e-4 only because
   SIMPLE's symmetry matrices are off the lattice by 5.6e-7 (Phase 3: a finding about the host).
7. **Where the device is busy, removing overhead does not shorten the run.** The view solves are half of the
   matcher in `refine3D_states`; their loop on the card is 1.6 times faster and the run 1 to 2 % shorter, because
   three lanes share one device. The next gain is the cost's compute (about 0.9 ns a ring sample).
8. **The two savings found on the way serve the CPU route** (decision 12): a table of the reference directions'
   normals (a streptavidin run 8 % shorter on its own) and the point group's lattice operators applied to the
   finished grid (the CPU route's reconstruction a third to a half cheaper under d2).
9. **The several-state set does not separate on either route here.** At seed 1 the CPU-only route scores 0.898 and
   the new route 0.889 (two of three true states each, the same final shells); at seed 2 0.796 and 0.752 (one of
   three each). Phase 0's control on the base's GPU route separated them at seed 1 (0.904), as did four of five
   CPU runs on dell2 in November. Three seeds a route at most: a lead. The new route takes a ninth of the
   CPU-only wall (643 s against 5,904 s).
10. **A resident lane holds three to four times the base's host memory on the new route** (7 to 10 GB a lane on
    TRPV1 and FlhB against 2 to 3 GB), flat after three to five parts; what the card holds is constant. Which
    host memory it is was not found.

## 2. What changed, phase by phase

The run never committed; each phase's diff against the launch snapshot is in
`~/agent_runs/gpu_particle_flow/review/phase_N.diff` (and `full_after_N.diff`). The detail is in the plan's Progress,
one entry a phase.

| Phase | What | Files in its diff |
| --- | --- | --- |
| 0, the base | Builds and gates of the base, the control block, the several-state project and its control run; the double-precision reference (`simple_test_pftc_ref_fixture.f90`) with its fixtures; the CUDA texts on the Mac (`scripts/mlx_cuda_text.py`, `scripts/mlx_cuda_shim.cpp`). No production code. | 8 |
| 1, the dense table | The matching device behind a new port (`pftc_match_device`): rows with their keyed draws, the pool, the screen on a hexagonal lattice of shifts, the quadratic fit; several states, uncropped passes, rings to 2,040 rotations; the stand-in; the fill (`eul_prob_fill_flow`); the pass's object (`matcher_gpu_pass`); the tile route and its seven files removed. | 44 |
| 2, the neighbourhood tables | `state`, `geom`, `shc` and `snhc` of `prob_neigh` through the same device calls; the key `mlx` for four high-level test entries. | 23 |
| 3, the particle stays on the card | The preparation's and the insertion's devices, the array one device leaves for another, the residual on the card, nothing fetched; the table of nearest directions and the lattice operators on the finished grid (both routes); the reconstructions outside the matcher; the resources' estimates. | 56 |
| 4, the view refinement's loop | A batch's continuous view solves in one kernel call (ruling R15). | 11 |
| 5, the final block | The memory count's fix (the budget's largest resident hold and its test, the pass's record, the matching device's count and its wait between chunks); the policies corrected against the code; the Blackwell host's steps; the index row; this report. | 11 |

The whole diff against the base: `git status --porcelain` lists 56 files modified, 8 deleted and 23 new
(10,366 lines); `git diff --stat` over the tracked ones gives 64 files changed, 5,844 insertions and 5,245
deletions. Nothing is staged or committed.

## 3. Decisions taken under delegation

Each is recorded with its reason in the Progress entry of its phase; the ones a reader should know first:

- *Phase 0.* The CUDA text of a kernel is checked on the Mac by clang's CUDA front end and by running it on the
  CPU against the Metal reading of the same text, not against outputs fetched from the GPU. The reference's
  tolerances against the host are the MLX policy's.
- *Phase 1.* The lattices, the caps and the fit are the prototype's (0.36 wavelengths, 96 shifts, nine nodes); the
  load is an explicit call; the budget gained a work share (half the share, 64 MiB to 4 GiB) because a screen's
  chunk on streptavidin's disk needs about 1 GB; one text a kernel for Metal and CUDA; the fixtures' references
  are transforms of point scatterers inside the mask (random rings hold angular orders the device leaves out by
  design).
- *Phase 2.* What stays on the CPU table under `mlx=yes` (a pass that is not `objfun=euclid`; `state` and `geom`
  without a shift search; `geom` under `cont_view`; `shc` and `snhc` with a shift search); `state` mode scores
  every reference of every state; pools of at most 4,096 references a state, sorted in chunks; a repair of the
  base needed to run an exit entry (`refine=shift` in `strategy3D_srch%new`).
- *Phase 3.* A power a shell comes down for every particle (an addition to the contract's table); the second
  saving of decision 12 as an opt-in of the caller, kept, the identity base unchanged; the residual settled at
  the committed pose; **particles go on the card only where the table is matched there**, after a host table fed
  from fetched transforms lost two shells on streptavidin for a reason that was not found.
- *Phase 4.* Float32 on the card with two floors set with care; two forms built and the one-dispatch form kept;
  the data of R15's two programs.
- *Phase 5.* The block's size under ruling R16 (16 and 6 seeds; section 5). **The memory rule's breach fixed in
  the last phase instead of reported**, since section 7 names it a gate no ruling waives; and **the final block
  not run again on the fixed tree**: the fix acts only where a match's count reaches the work share, which no
  single-state pass does, and a confirmation block of nine runs sets the two trees side by side.
- *Rulings applied:* R4 (rows added to the file table: listed in each entry), R5 (every frozen number, under
  "Frozen numbers" in each entry), R13 (the empty-row line in `seed_fallback_if_empty`), R14 (three rows after the
  file check stopped Phase 3's first status), R15 (Phase 4 whatever the share), R16 (the CPU-only route as the
  reference of this block).

## 4. Deviations from the plan

- *Code changed in Phase 5*, which the plan gives to the block and the report: the memory fix above. The seed
  rule and the block's walls were measured on the tree before it.
- *Phase 5's block is smaller than the plan's*: 16 streptavidin and 6 TRPV1 seeds an arm instead of 24 and 10
  (the CPU-only control costs five times the new route).
- *The contract's table gained a line and has one exception left.* Each particle's power a shell comes down (4
  bytes a shell). After Phase 4 a view solve crosses once in each direction (31 numbers and a start's geometry
  up, 44 numbers down) instead of once a round.
- *A path was removed, cause not found* (Phase 3): a host table fed from transforms fetched back from the card.
  Passes whose table the host fills prepare and insert on the host as before the run.
- *A lane's footprint within 10 % of its first late pass's* was not met as worded, on either route (Phase 3).
- *The first candidate of Phase 4 passed every gate and a block and was wrong* (two float32 floors); what showed
  it was an ungated line of the bench record in `refine3D_states`. Fixed, with a test; the block was rerun.
- *Two readings of mine were wrong and withdrawn* (a lazy concatenation in Phase 3, overwritten tiles in Phase
  4); both left a test behind.
- *Steps of Phase 3 without a key-off identity run of their own* (six steps that change the GPU route alone); the
  final tree's identity covers them.
- *Files outside the plan's original table* were given rows under ruling R4 before they were edited; the entries
  of Phases 1 to 3 and 5 list them.
- *An expected effect that did not occur:* moving the view loop to the card makes `refine3D_states` only 1 to 2 %
  shorter although the view pass is half of its matcher.

## 5. Evidence against the baseline

Each block was run on a quiet machine (load at most 3 before a run), control and candidate alternating, and
judges only itself. Paths are under `~/agent_runs/gpu_particle_flow/scratch/keep/runs/`.

| Block | Control | What it showed |
| --- | --- | --- |
| Phase 0 (`p0_control`) | the base's GPU route against the prototype | the prototype 3.6, 1.7, 4.0 and 3.3 times faster on streptavidin, beta-galactosidase, TRPV1 and FlhB at the same resolutions; the spreads the later rules use |
| Phase 1 (`p1_block`) | the base | the dense table at 31 to 56 microseconds a particle and pass against 480 to 980; a streptavidin run twice as fast; quality rule met |
| Phase 2 (`p2_block`) | the base | every table on the card; runs at 0.41 to 0.73 of the base's wall; quality rule met |
| Phase 3 (`p3_block`) | the base, the prototype | streptavidin 68 to 72 s against 226 to 255 s; TRPV1 221 against 865; FlhB 265 against 821; every stage group within 1.25 of the prototype's; no particle transform fetched |
| Phase 4 (`p4_block2`) | the tree before the phase; the CPU-only route for two programs | the view pass 1.7 to 3.0 times faster; `refine3D_auto` on TRPV1 187 to 168 s; `refine3D_states` 305 to 297 s with the CPU-only route's shells and state accuracy |
| Phase 5 (`p5_block`) | the same tree's CPU-only route | the seed rule; the table below |
| Phase 5 (`p5_confirm`) | the block's tree against the final tree | streptavidin 64 to 70 s against 66 to 71 s; the several-state run 638 s against 644 s, its records at 0.50 of the work share against 1.08; no breaching record on the final tree |

**The final block** (`p5_block/table.tsv`, `seed_rule.txt`; 2026-12-18; tree `frozen/p4_final2`; three parts of
ten threads; walls as median with the least and the most; direct FSC 0.143 shells by seed):

| Set | CPU-only route | New GPU route | New over CPU-only |
| --- | --- | --- | --- |
| streptavidin, seeds 1 to 16 | 331.8 s (304.3 to 378.9); shell 44 at fourteen seeds, 45 at one, 42 at one | 68.7 s (64.1 to 74.2); 44 at nine, 45 at six, 43 at one | 0.21 |
| TRPV1, seeds 1 to 6 | 999.2 s (940.3 to 1,080.4); 77, 63, 49, 47, 78, 60 | 190.3 s (185.7 to 213.1); 77, 62, 48, 47, 78, 64 | 0.20 |
| beta-galactosidase, seeds 1 to 3 | 220.1 s; 85, 81, 81 | 109.2 s; 83, 82, 84 | 0.49 |
| FlhB, seeds 1 to 3 | 1,241.3 s (1,185.9 to 1,252.5); 64, 63, 64 | 273.9 s (264.8 to 286.9); 61, 62, 62 | 0.22 |
| several states, seed 1 (accuracy against the truth) | 5,904 s; 0.898 | 643 s; 0.889 (seeds 2, 3: 0.752, 0.772) | 0.11 |

- *Seed rule:* streptavidin poorer runs (direct FSC 0.5 below shell 38) 0 of 16 on the new route, 1 of 16 on the
  control; TRPV1 (direct FSC 0.143 below shell 70) 4 of 6 on each, the same seeds; one-sided Fisher p 1.00 and
  0.73. Passed. With these numbers of seeds the rule would have failed at five poorer streptavidin runs against
  none, or four TRPV1 runs against none.
- *Resolutions as the final check prints them:* streptavidin's direct FSC 0.143 is 3.12 A (shell 44) on both
  routes and its corrected one 2.69 to 2.80 A; `solve3D` with `nsample=5000` does not take this set below 3 A on
  either route. `refine3D_auto` from such a run reaches 3.05 A on the GPU route and 2.92 A on the CPU-only
  route (one run each, Phase 4).
- *The confirmation block* (`p5_confirm/table.tsv`, `records.txt`, `ms.txt`): streptavidin's seeds 1 to 3 at
  64.0, 69.8 and 66.2 s on the final tree against 66.3, 70.7 and 66.0 s on the block's, shells 44, 45, 45 against
  44, 44, 44; the several-state set at seed 1 638.5 s against 644.4 s, accuracy 0.891 against 0.894, the records'
  largest peak less resident 0.503 of the work share with none breaching against 1.080 with 36; on the final tree
  TRPV1 211.9 s (shell 77), beta-galactosidase 107.4 s (84) and FlhB 260.3 s (61), as in the block at the same
  seed (211.0, 109.2, 264.8 s; 77, 83, 61); the several-state seeds 2 and 3 at 0.854 and 0.814 (the block's tree:
  0.752 and 0.772; a run at ten threads does not repeat). Every GPU record of the final tree is within the rule.
- *Gates at the end, on the final tree* (`p5_gates2/summary.txt`): the three trees build without a warning, fast
  gate 15 of 15 on each; `mlx_seam` passes; `gpu_route` under `mlx=yes` and `auto` 2,133 of 2,133 (Debug the same),
  without MLX 1,644 of 1,644 and the five failures by design under `mlx=yes`; `lib_polar_matching` 1,734 (1,156
  without MLX); `unit_reconstruction` 3,536 on the three trees; `unit_pftc_align2D3D` 10,175; `unit_parallel` 675;
  `lib_reconstruction` fails its two plot suites as on the base; the CUDA texts of 31 kernels pass clang's front
  end and 38 unit cases, every plant red; the memory rule holds in every GPU record of the confirmation block.
- *Identity with the key off* (`mlx=no` at one thread against the base's own runs; `p5_identity2`): the 6vxx workflow's 189 files identical; the bench's `shsrch` and twelve `identity` files byte for byte; no
  differing `fills` row.
- *The reference in double precision* judges every device stage; the bounds, each frozen at about three times a
  first measurement before it judged, are in the "Frozen numbers" tables of the Progress entries and in the MLX
  policy's sections 6, 10 and 11.

## 6. Left open for the maintainer

*Before a commit.*

- **The Linux gate on dell**, by the session that merges: the three builds, the fast gate, `lib_polar_matching`,
  `unit_reconstruction`. Ruling R13's line fixes a fault the Mac's Release build does not show
  (`test_neigh_match` in a Debug or Linux build is the check).
- **Master moved during the run**; the diff is against `27b64b4eb`.
- **The memory count is not a proven bound** (the MLX policy's section 5 says where): with two or three chunks in
  flight nothing waits for the library's late releases, so a pass with whole pools whose count is within a
  tenth of the work share could exceed it; no set here is one. A device test at the share (references by the
  thousand, outside the fast gate) and a several-state `solve3D` in every exit block would have caught this
  fault three phases earlier.
- `multistate_workflows suite=shc` with the key missed its shift ceiling once in seven runs of the tree before
  the fix (none in six of the tree before Phase 4): a profile of twenty runs a tree would settle it.

*Reported, not gated.*

- **FlhB below the CPU-only route** (finding 4), and its one-part run at seed 1 ending at 40/57.
- **The several-state set** (finding 9).
- **A lane's host footprint** (finding 10); the plan's 10 % item was not met as worded on either route.
- **The removed fetch path** (Phase 3): the diagnostics are kept in `runs/p3_diag/`. One real particle with a
  stored shift of 14 pixels has top shells 20 % off the host's on the card; a fixture with that shift passes.
- **FlhB's final reconstruction leaves 0.9 % of the work share.**
- **TRPV1's seeds** (finding 5): a seed rule on this set needs many more seeds or another `nsample`.

*Data-dependent, after the commit, launched by the maintainer.*

- **The Blackwell host's qualification.** Steps are in `AI_notes/guides/blackwell_test_handoff.md`,
  section "The particle flow on CUDA": the runner (`scripts/run_mlx_qualification.sh cuda build`),
  `lib_polar_matching mlx=yes`, the `cuda-texts*` steps, then one pair of `solve3D` on beta-galactosidase and
  streptavidin with three checks in every part's BENCH record (the route, zero particle transforms fetched, the
  memory rule), and only then walls and resolutions over matched seeds. No speed is claimed for CUDA.
- **PorF, PfCRT and msp1** on the new route against the CPU-only route.

*Follow-up work the run points to.*

- The view cost's compute (0.9 ns a ring sample) is what limits `refine3D_states` on three lanes.
- A several-state entry that compares the bench record's `view improved solve fraction` between the routes
  would gate the class of fault Phase 4 met.
- `solve3D`'s stages 1 and 2 of a several-state run are still the host's (`shc` with shifts).
- A chunk sized by its pools as they are, not as whole, would let the several-state dense passes keep more than
  one chunk in flight.

*Proposed skill edits, not applied.*

- `simple-main-pftc`: the view device's order is now `adopt_device`, `load_device_ptcls`, then `solve_many` for
  a batch's solves (`eval_many` for the tests and for a failed device); the matching device and its port
  (`pftc_match_device`, `load_matcher`, the held particles) are not described at all.
- `simple-main-strategies-search`: on the GPU route a pass's particles are prepared, scored and inserted on the
  card (`gpu_ptcl_flow`); `build_batch_particles3D` then leaves the calculator in its held state and no record
  buffer is opened.
- `simple-main-volume`: `set_sym(pgrpsyms, .true.)` with `apply_lattice_ops`, and the three calls a device
  inserts through (`insert_setup`, `insert_poses`, `add_device_accum`).
- `simple-main-image`: the preparation's port and device beside `prepimg4align`.
- `simple-modern-fortran` or the MLX policy's seam section: MLX's shapes are the Fortran dimensions reversed
  inside a kernel; a kernel's unwritten outputs and its float32 floors are where two of this run's faults sat;
  MLX's peak is to be read against the resident bytes of the same moment.

## 7. A commit message

For SIMPLE (mlx-fortran is unchanged, so there is no second diff):

```
The particle's work in one flow through the GPU

On a prob or prob_neigh pass whose table is matched on the device, a particle goes up
once as its raw image. Its preparation, the rows with their keyed draws, the pool, a
screen on a hexagonal lattice of shifts with a quadratic fit, the continuous view
solves, the sigma2 residual and the insertion into the half-set accumulators run
there; rows, refined pairs, a power a shell, residuals and the accumulators come
back. The tile route is removed.

Each device sits behind a port in host terms with a factory and an MLX device
(matching, view cost, particle preparation, insertion), is tested stage by stage
against a double-precision reference, and carries one kernel text for Metal and CUDA.
The CPU route keeps its numbers at one thread except for two savings that serve both
routes: a table of the reference directions' normals, and the point group's lattice
operators applied to the finished grid.

On the M5 Ultra a solve3D run takes about a fifth of the CPU-only wall on
streptavidin, TRPV1 and FlhB and half on beta-galactosidase, and ends in the same
class of solution seed by seed on the first three (16, 6 and 3 seeds). FlhB ends one
to three FSC shells below the CPU-only route. CUDA is checked as text only; Linux
was not built.

Plan, progress and report: AI_notes/notes/planned/gpu_particle_flow.md,
gpu_particle_flow_report.md.
```
