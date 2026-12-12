# Solve3D: De Novo 3D Map Determination

`solve3D` determines a 3D map de novo, without a trusted starting model. It
couples two steps that are usually run as separate jobs: ab initio 3D
reconstruction, which finds a first map and the poses that go with it from
random orientations under a global search at coarse bandwidth (stages 1 to 5),
and initial 3D refinement, which takes that map to the resolution the data
support with local searches, nonuniform filtering, and trailing
reconstruction (stages 6 to 8), followed by a final all-particle
reconstruction at the original sampling. Both steps run on one stage
controller and one bandwidth ladder, so the handoff from reconstruction to
refinement is a stage boundary rather than a change of program.
[Solve2D](solve2d.md) is its 2D equivalent.

## Problem

Infer particle orientations, translations, optional state labels, and 3D maps
without a trusted starting model. The [refine3D](refine3d.md) alternation
converges to whatever local optimum is nearest its starting point, and from
random orientations that optimum is usually a featureless blob or a
symmetric artifact. Solve3D is a continuation scheme with the same three
control knobs as [solve2D](solve2d.md): admitted bandwidth,
stochasticity of the search, and number of particles per iteration, plus two
that are specific to 3D: the angular sampling density and the point-group
symmetry imposed.

## Initialization

Particle orientations are drawn uniformly at random; with independent
multi-state initialization, state labels are also drawn uniformly. The starting
volume is deliberately uninformative: Gaussian noise of standard deviation
$5\,\mathrm{box}/\mathrm{box}_{\mathrm{crop}}$ plus a soft Gaussian sphere of radius $\mathrm{box}/4$, written as
the map and both half maps. The first iteration therefore aligns particles to
a nearly isotropic reference and the reconstruction from those poses is the
first real signal. Alternatives are a reconstruction from the random
orientations (`rndstart`), class averages (`solve3D_cavgs`), or an external
volume after a correlation-based pose-initialization pass.

## Continuation schedule

The particle workflow has up to eight stages. Each stage is one `refine3D`
run with its own bandwidth, angular sampling, crop, iteration cap, search
mode, and sampling target:

| stage | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| max iterations | 20 | 20 | 17 | 15 | 12 | 12 | 12 | 25 |
| `nspace` | 500 | 1000 | 1000 | 1000 | 2500 | 2500 | 5000 | 5000 |
| search | prob_neigh (shc) | prob_neigh (shc) | prob | prob | prob | prob_neigh (state) | prob_neigh (state) | prob_neigh (state) |
| shifts | 0 | 0 | on | on | on | on | on | on |
| ML regularization | no | no | yes | yes | yes | yes | yes | yes |
| symmetry | start group | start group | start group, then search | target | target | target | target | target |

As each stage finishes, the run log reports its elapsed wall time in seconds.
The labels `CLASS-AVERAGE STAGE` and `PARTICLE STAGE` distinguish stages that
share a number when `cavg_ini=yes`. The time includes stage preparation,
refinement, stage outputs, and any symmetry work. For a multi-start run,
particle stage 1 includes all starts and their selection. The final
all-particle reconstruction runs after the last timed stage.
The particle-stage breakdown and its total also appear in `BENCH/SOLVE3D_BENCH.txt`.

**Bandwidth.** The ladder is defined on FRC values, not resolutions. From
the class-average FRC curve `frc(k)` that produced the input, the two end
criteria are

$$
\begin{aligned}
\mathrm{crit}_1 &= \max\bigl(\mathrm{FRC}(k\text{ at }\mathrm{lp}_{\mathrm{start}}),0.65\bigr),\\
\mathrm{crit}_n &= \max\bigl(\mathrm{FRC}(k\text{ at }\mathrm{lp}_{\mathrm{final}}),0.03\bigr),
\end{aligned}
$$

stepped linearly across stages, and each stage's low-pass is the resolution at
which the FRC first drops below that stage's criterion, never finer than
`lp_final`. `lp_start` lies in `[10, 20]` A, `lp_final` is the median of the
three best class-average resolutions clamped to `[4.5, 6]` A. If the FRC is
unusable the ladder degrades to a linear one in resolution. Stage 1 is never
finer than 20 A. The stage-1 reference is band-limited by a Gaussian at its
low-pass (as in 2D) rather than by an FSC filter.

**Sampling grid.** Each stage crops to $\mathrm{smpd}_{\mathrm{target}}=\max(2,\mathrm{lp}/3)$ at the
ends and interpolates the box in between, always preserving
$\mathrm{box}\cdot\mathrm{smpd}=\mathrm{box}_{\mathrm{crop}}\cdot\mathrm{smpd}_{\mathrm{crop}}$; the shift bound is `min(8, max(2, 12 A /
smpd_crop))` pixels. Supplying a positive `trs` replaces `trslim` in every
planned stage before the scale information is printed; omitting it or setting
`trs=0` keeps the automatic ladder. Particle stages 1 and 2 still disable shift
search when their commands are emitted. The class-average, chunked, and add-on
interfaces do not expose this override. The downscaled particle cache is
2D-only; `solve3D` rejects `cache` and `cache_dir`.

**Search stochasticity.** Every stage commits, per particle, one draw from
the tempered posterior over the references it scored
([sampling](sampling_and_fractional_updates.md)). Stages 1 and 2 score the
stochastic direct neighborhood (a random subset of directions up to the
first that beats the current pose, the current pose among the candidates);
stages 3 to 5 score the full probabilistic table; stages 6 to 8 search a
particle's neighborhood on a bank of `nspace` directions per state (default
1 000) and refine it continuously (`cont_view=lm`, the default): for each
state one seed, drawn among its best `topk` candidates, is refined by a
bounded Levenberg-Marquardt fit of five parameters (the shift, the in-plane
angle and two tilts of the direction) against sections cut from the reference
volume, and the pose drawn from the states' solutions enters the
reconstruction with the particle's whole weight. With `cont_view=no` these
stages restrict the table to pooled coarse-peak neighborhoods instead, a
local search that is exhaustive within them, on a coarse subspace rescaled
with `nspace` so its granularity stays constant. Independent multi-state runs
end at stage 5 by default and use plain
first-improvement hill climbing for the first two stages. Every stage
searches at `prob_beta` (not a user input). The last stage
anneals its draws to the physical posterior once its resolution stops
gaining (`prob_beta_end=1`, the annealing tail of
[refine3D](refine3d.md)).

**Particle subset.** A fixed target `nsample` (default 10 000 per state)
gives $\mathrm{update\_frac}=\mathrm{nsample}\cdot\mathrm{nstates}/N_{\mathrm{active}}$, capped at 0.9 so that
fractional updates stay on; if `nsample` exceeds 90 percent of the active set,
the run switches to full updates and disables trailing. The subset is drawn
over sampling units built from the selected 2D class averages (`balance=class`
by default; see [sampling](sampling_and_fractional_updates.md)). Each unit's
quota is drawn from the whole class, lowest update count first; no
per-particle 2D score enters the free draws. Single-state runs refine one
sticky subset from their first stage through stage 4: the first stage takes
each unit's quota of particles with the best 2D objective values, and the
stages through 4 keep the set, so each of its particles is scanned in full once
by the shc neighbourhood search of stages 1-2 and the subset's map consolidates
before new particles arrive. A run entering at stage 4 (supplied volumes,
`cavg_ini`) holds it for that stage. From stage 5 the sample is redrawn every
iteration and trailing reconstruction blends each iteration's map into the
running one, so free sampling and trailing start together; multi-state runs
hold no sticky subset and start trailing at stage 8.

**Regularization.** ML regularization starts at stage 3, once the halves are
independent enough for the FSC-derived signal prior to mean something. From
stage 6 the reference bandwidth may become spatially varying
([nonuniform filtering](nonuniform_filtering.md)). From stage 7, requested automasking puts
the global PCG solve on the density envelope (`automsk=density` or `automsk=nu`). During NU filtering, the local cutoff tapers across the density envelope for `density` and across the evidence envelope for `nu`. The FSC is measured on
prior-free halves solved on the sphere (with `envfsc=yes`, corrected in the stage's mask). Matching references are never masked: their support is the solve's.

## Symmetry

If the target point group `pgrp` differs from the starting group `pgrp_start`
(usually C1), stages up to 3 refine in the starting group. At stage 3 the
symmetry axis is found by maximizing the mutual consistency of the
symmetry mates of the volume's band-limited polar Fourier samples:

$$
\begin{aligned}
T_g &= \text{samples rotated by }M_g R_{\mathrm{axis}},
  & S &= \sum_g T_g,\\
\operatorname{score}(R_{\mathrm{axis}}) &=
  \frac{1}{n_{\mathrm{sym}}}\sum_g
  \frac{\operatorname{Re}\langle S,T_g\rangle}{\lVert S\rVert\,\lVert T_g\rVert},
\end{aligned}
$$

over 1000 spiral directions on the northern hemisphere at a low-pass of at
least 12 A, followed by simplex refinement of the 10 best from three restarts.
The map is symmetrized by averaging its mates in the found frame, the
orientations are transformed into that frame and reduced to the asymmetric
unit, and a symmetric reconstruction becomes the next reference. In
multi-state runs each state finds and applies its own axis.

## Multi-state modes

`nstates` selects the mode; there is no mode key.

- `nstates=1`, single: one map.
- `nstates>1`, independent: `nstates` maps refined from random labels and
  independent random starts. Its default five-stage schedule stops at 6 A,
  before the local, NU, trailing, and automask stages, because its purpose is
  inspection.

To split a finished single-state solution into states that share its
geometry, run [`refine3D_states`](heterogeneity_analysis/refine3d_states.md)
on it: flex PCA initializes the states at the consensus poses.

## Final reconstruction

The FSC during the run is diagnostic only: the halves share initialization
and the solve3D search is not gold-standard. At the end, a fresh
all-particle reconstruction is made at the original sampling with no staged
search or trailing controls, after a missing-update pass has given every active
particle at least one post-schedule pose. Docked mode first verifies that
every active particle received a post-split update.

The final reconstruction delivers, for state 1, `rec_final_state01.mrc` (the
average of the prior-free full-box halves, unmasked, unsharpened and unfiltered),
the halves `rec_final_state01_even.mrc` and `_odd.mrc`, the FSC mask
`_mask.mrc` (the density envelope, or under `automsk=nu` the last stage's NU
evidence envelope) and `_fsc.tsv`, the phase-randomization-corrected FSC with its unmasked,
masked and randomized curves. With postprocessing it adds the display
`_pproc.mrc`, masked by the soft sphere of `mskdiam` and never by the density
mask, and its requested `_mirr` copy. The shipped working
map stays `recvol_state01.mrc`. Each stage writes one display per state
in the execution directory as soon as it finishes, `_stageNN_pproc`. Class-average stages are filtered, not
postprocessed: they keep `_stageNN_lp`. See [Map postprocessing](postprocessing.md).

## Rationale

- Starting from noise with random poses means the first reconstruction is
  the projection-slice average of the data itself, and the coarse bandwidth
  keeps that average from locking onto high-frequency coincidences.
- Angular sampling follows bandwidth: at 20 A a 4-degree grid oversamples
  the data, so `nspace = 500` is enough and the search is cheap when it is
  most stochastic.
- Searching in C1 first and imposing symmetry only after the map has a
  shape avoids the classic failure where a symmetric start point is an
  unbreakable fixed point of the alternation.
- Balanced probabilistic assignment in the middle stages does for
  projection directions what it does for 2D classes: it prevents a few
  directions from absorbing the data before the map is informative.

## Implementation

- Stage schedule and policies: `src/main/solve/simple_solve3D_controller.f90`;
  bandwidth ladder in `src/main/solve/simple_solve3D_utils.f90` and
  `src/utils/filter/simple_estimate_ssnr.f90`.
- Orchestration: `src/main/commanders/simple/simple_commanders_solve3D.f90`.
- Symmetry axis search: `src/main/volume/simple_volpft_symsrch.f90`,
  `src/main/volume/simple_symanalyzer.f90`.
- Base estimator: `src/main/commanders/simple/simple_commanders_refine3D.f90`.
- Policy: `doc/policies/3D/solve3D_policy.md`.
