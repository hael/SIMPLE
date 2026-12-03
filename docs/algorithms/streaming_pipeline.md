# Online Streaming Pipeline

## Problem

Process an acquisition while movies are still arriving, producing corrected
micrographs, CTF estimates, particle picks, a global 2D classification, and
multistate 3D updates as data accumulate, with the same estimators the batch
workflow uses. The online setting changes three things about the algorithms:
the dataset size is unknown and growing, so schedules cannot be planned in
advance; contamination must be rejected before it enters a global estimate
it would otherwise bias; and the cost per unit of new data must stay bounded.

## Stage graph

Six stages carry movies through global pooled 2D analysis; a seventh consumes
the pool's completed publications for multistate 3D analysis:

```text
movies -> preprocessing -> optics groups -> initial 2D analysis
       -> reference picking and extraction -> particle sieve -> global pooled 2D
       -> multistate 3D updates.
```

Each stage publishes complete products for downstream consumers. The first
stages work on bounded batches; the 2D pool maintains the global classification,
and the 3D stage takes the newest completed publication available when it is
ready for another update.

## Preprocessing and optics

Movies are grouped into small sets and each set is passed through
[motion correction](motion_correction.md),
[CTF estimation](ctf_estimation.md), and the segmentation
[picker](particle_picking.md). Micrographs failing the CTF-resolution
(10 A in streaming), ice-fraction (1.0), or astigmatism gates are excluded.
Accepted micrographs are assigned to optics groups from their acquisition
metadata; the group is the unit over which the noise model
and beam-tilt parameters are shared downstream.

## Bootstrap: initial 2D analysis

The segmentation picks are classified once with a small
[solve2D](solve2d.md) run, $\mathrm{ncls}=\operatorname{clamp}(N/100,10,100)$ classes at a
final low-pass of 8 A. Its selected class averages become the reference bank
for the reference picker. This is what turns a reference-free opening into a
reference-guided stream, and it is the only stage whose output is consumed
as a model rather than as data.

## Reference picking and extraction

With references available, each new micrograph is picked by exhaustive
Pearson matching against the bank (12 in-plane rotations per reference in
streaming), and particles are extracted at the box size implied by the
consensus diameter. Reference revisions replace the bank; micrographs picked
under an older bank are not repicked.

## Particle sieve

New particles enter a two-tier chunked classification whose purpose is to
reject junk before it reaches the global pool:

| | coarse chunk | fine chunk |
|---|---|---|
| particles per chunk | about 5 000 | about 10 000 |
| classes | 100 | 100 |
| sampled particles per iteration | 2 000 | 10 000 |
| final low-pass | 15 A | 10 A |

A coarse chunk closes when its unassigned particles exceed the threshold (the
micrograph that crosses it is included, keeping slices contiguous); fine
chunks merge the survivors of rejection-complete coarse chunks. Each chunk
runs the solve2D schedule on a 128-pixel crop.

**Class rejection.** For every class average, 14 features are computed:
log population, log resolution, centering, log foreground and background
local variance and their ratio, an FRC proxy, center-to-edge SNR, connected
component area fraction, presence, band-pass variance in the 100 to 40 A band,
and a diffuse-signal score. Features are standardized per chunk by median and
MAD and clipped at four sigma. Hard gates remove classes with population below
0.35 percent of the chunk, bad pixels, no connected component, or density
extending beyond the mask. The remaining classes are scored by a logistic
model with pairwise feature interactions,

$$
\begin{aligned}
\eta &= b_0+\sum_i b_i z_i+\sum_{i<j}g_{ij}z_i z_j+\rho\cdot\text{neighbor signal},\\
P(\mathrm{accept}) &= \operatorname{sigmoid}(\eta/T),
\end{aligned}
$$

and accepted when $P\ge0.5$. Particles of rejected classes are removed from
the stream. The model rejects on shape statistics, not on resolution alone,
so early low-resolution chunks are not emptied.

## Global pooled 2D

Accepted particles are imported into a growing pool and classified with the
sampled stochastic-neighborhood [Refine2D](refine2d_class_averaging.md)
estimator, `ncls = 200` by default. Because the dataset grows, the
coarse-to-fine schedule is expressed in the pool's own iteration count rather
than in stages:

$$
\mathrm{lp}(\mathrm{it})=\mathrm{lp}_{\mathrm{stop}}+(\mathrm{lp}_{\mathrm{start}}-\mathrm{lp}_{\mathrm{stop}})\frac{20-\mathrm{it}}{20},\qquad \mathrm{it}<20,
$$

with Gaussian-limited references and no shifts for the first 5 iterations,
then a 5-pixel shift bound; the extremal annealing runs over the same 20
iterations. From iteration 20 the low-pass follows the class FRCs. The
first iteration waits until at least `max(20 ncls, 500 x arrival rate)`
particles are present, and the pool pauses when no new particles have
arrived, resuming when the count has grown by a rate-dependent margin.
Beyond 500 000 particles the update becomes fractional:

$$
\mathrm{update\_frac}=\frac{N_{\mathrm{old}}-N_{\mathrm{previously\ classified}}}{N_{\mathrm{old}}}.
$$

The cost per iteration is bounded by the newly arrived data plus a fixed sample.

Once the pool is at its class limit, has been at Nyquist for five
consecutive iterations, and a larger box would materially improve Nyquist,
the crop is enlarged and `lp_stop` lowered accordingly. Snapshot
requests copy the current class products without disturbing the live
estimate.

## Multistate 3D updates

The pool publishes completed project snapshots, class averages, and FRCs for
the seventh stage. The 3D stage establishes reference state volumes from class
averages with `solve3D_cavgs`, then assigns later publications to those references.
`cls_expansion` produces sub-classes for matching; `assign_cavgs_states` assigns
their poses and states, which are mapped back to the particles. Local continuous
`refine3D` updates particle poses with the assigned states fixed and reconstructs
the state maps. The reference state volumes remain fixed for the session.

The [3D ingestion policy](https://github.com/hael/SIMPLE/blob/master/doc/policies/stream/stream_3D_ingestion_policy.md)
describes the reference-building retries, fallback, publication validation,
and restart behavior.

## Rationale

- Running the unchanged batch estimators on bounded sets keeps every
  streaming result reproducible offline; the only online-specific logic is
  scheduling and rejection.
- Rejecting at the chunk level, with a model trained on class-average
  features, removes contamination when it is cheap to identify (in a small,
  homogeneous chunk) rather than after it has been absorbed into a
  200-class pool.
- Expressing the pool's continuation schedule in iterations rather than
  stages is what lets the same coarse-to-fine logic work when the dataset
  has no known final size.

## Implementation

- Stages: the commanders `src/main/commanders/stream/simple_commanders_stream_p01_preprocess.f90`
  through `simple_commanders_stream_p07_solve3D_multistate.f90`, each driving a stage type
  (`simple_stream_stage_*.f90` under `src/main/stream/stages/`); the master that runs them for the GUI is
  `src/main/commanders/stream/simple_commanders_stream_p00_master.f90`.
- Sieve and chunking: `src/main/sieve/simple_ptcl_sieve.f90`.
- Class-quality features and model: `src/main/cavg_quality/simple_cavg_quality_*.f90`.
- Pool schedule and publications: `src/main/stream/pool2D/simple_stream_pool2D.f90`
  and `src/main/stream/pool2D/simple_stream_refine2D_utils.f90`.
- Multistate 3D: `src/main/stream/stages/simple_stream_stage_solve3D.f90`, with
  shared assignment methods in `src/main/solve/simple_state_assignment.f90`.
- Diameter consensus: `src/main/stream/simple_mini_stream_utils.f90`.
- Policies: `doc/policies/stream/` and `doc/policies/sieving_and_rejection/`.
