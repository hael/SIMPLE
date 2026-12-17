# Iterative 3D Refinement

## Problem

Given particle images and one or more starting volumes, estimate for each
particle a projection direction, an in-plane rotation, a shift, and (for
several volumes) a state label, and estimate the volumes that best explain the
images under those poses. As in 2D this is solved by alternation: reproject
the current volumes and assign poses, then reconstruct new volumes from the
assigned poses. This chapter is one round of that alternation. Coarse-to-fine
schedules that wrap it are in [solve3D](solve3d.md) and
[heterogeneity analysis](heterogeneity_analysis/README.md); the continuous
refinement of stored poses without a projection grid is
[local 3D refinement](refine3d_local.md).

On a native project, `refine3D_auto` rebuilds the startup half-maps from the stored
particle poses and retains their centring. It then runs `cont_view=lm prob_neigh_mode=state`.
Each particle refines a seed drawn from
image-scored directions. Supplying an external `vol1` or setting `regpass=yes` on a
native project requests greedy registration over 1,000 directions. If the startup FSC
is missing at registration time or its first shell falls below `regpass_fsc`
(default 0.143), refinement proceeds directly to LM. For local continuation,
`prob_neigh_mode=geom` selects a seed near the stored view, and `refine=cont`
starts a Cartesian continuous alignment at the stored pose. Both local modes
use the saved half-maps.

## Model

By the projection-slice theorem, the 2D Fourier transform of a projection of
volume `x` at rotation `R` is the central section of the 3D transform of `x`
perpendicular to the viewing axis. A reference for direction `R` is therefore
obtained by gathering the 3D Fourier transform on the polar grid of that
plane with a Kaiser-Bessel kernel; no real-space projection is ever formed.
The observation model and objectives are then exactly those of
[Refine2D](refine2d_class_averaging.md), with the reference index running
over `nspace` directions per state instead of `K` classes:

$$
\begin{aligned}
X_i &= \mathrm{CTF}_i S_s R_\theta P(R_j)x_{\mathrm{state}}+n_i,\\
L_i(j,\mathrm{state},\theta,s) &=
  \frac{\sum_k \frac{k}{\sigma_i^2(k)} |X_i-\mathrm{CTF}_i[SRPx]|^2}
       {\sum_k \frac{k}{\sigma_i^2(k)} |X_i|^2}.
\end{aligned}
$$

Projection directions are placed quasi-uniformly on the sphere by the spiral
construction

$$
\begin{aligned}
h_k &= -1+\frac{2(k-1)}{n-1},\qquad \theta_k=\arccos(h_k),\\
\psi_k &= \psi_{k-1}+\frac{3.6}{\sqrt{n(1-h_k^2)}}\pmod{2\pi},
\end{aligned}
$$

restricted to the asymmetric unit of the point group. The angular spacing is
roughly $\sqrt{4\pi/n}$; `nspace = 2500` gives about 4 degrees, `20000` about
1.4 degrees.

The neighborhood modes also use a coarse spiral of `nspace_sub` directions
(default 500). Every fine direction is assigned to its nearest coarse
direction, with distances measured under the point-group symmetry, which
splits the fine grid into one *cell* per coarse direction. Each coarse
direction is represented in the search by its nearest fine direction. The
cells, not an angular radius, define the neighborhoods, so their size
follows the ratio $\mathrm{nspace}/\mathrm{nspace}_{\mathrm{sub}}$ and needs no threshold.

## Algorithm

One iteration:

1. **Reference preparation.** Read the current even and odd volumes, center
   them (single state, C-symmetric groups only),
   filter, and gather polar central sections for every direction. The filter is
   the FSC-derived Wiener filter $2\,\mathrm{FSC}/(1+\mathrm{FSC})$ unless ML regularization or
   nonuniform filtering has already produced a regularized map, in which case
   no further filter is applied. At low resolution, out to 20 A but no
   further than the shell where the FSC drops below 0.95, the two halves are
   replaced by their average for matching purposes only. This keeps the even
   and odd volumes in register: aligned against a shared low-resolution
   reference, the two halves cannot drift apart in position or orientation,
   so the FSC between them remains a meaningful comparison.
   No mask, spherical or envelope, is multiplied into the matching reference:
   its support is the one the reconstruction solved it on. Removing
   density that is present in the images destroys pose discrimination under
   the Euclidean objective.
2. **Candidate preparation** (probabilistic modes). Inside the search's batch
   loop, fill each particle's probability-table row and draw its pose from that
   row, as described in [sampling](sampling_and_fractional_updates.md).
3. **Search and commit.** For each active particle choose one direction,
   in-plane rotation, shift, and state:
   - `shc`: visit references in random order with the previous one last, take
     the best in-plane rotation for each, and stop at the first reference that
     beats the previous score (first-improvement hill climbing). A particle
     that has never been searched, and one in ten of the others, gets an
     exhaustive search instead.
   - `neigh`: score the coarse representatives exhaustively, keep the best
     `npeaks`, and search every fine direction in their cells, and in the
     cell of the previous direction, exhaustively.
   - `prob`: the table covers every direction of every state, and each
     particle commits one draw from the tempered posterior over its row
     (within the state of its closest reference; `prob_beta` tempers the
     draw, the run's annealing knob).
   - `prob_neigh`: the table is restricted, per particle, to a neighborhood,
     and the particle draws from the posterior over the candidates it scored.
     In `state` mode (the default) the coarse representatives are scored and
     the best `npeaks` cells, pooled across states, form the neighborhood;
     in `geom` mode it is every direction within `athres_cont` (default 10
     degrees, the bound of `cont`) of the previous one, the same for every
     state; the cells only prefilter that cone. The `shc` and `snhc` modes use no cells: they
     score a stochastic subset of the fine directions with the
     first-improvement rule of `shc` (unbounded for `shc`, annealed for
     `snhc`) after a floor of five candidates, the current pose scored into
     the set so that the draw is an acceptance step and not a forced move.
   - `cont`: no grid and no candidates. Each stored pose is refined
     continuously by a bounded Levenberg-Marquardt fit of its five parameters
     ([local 3D refinement](refine3d_local.md)).
   There is no state-only mode: a consensus refinement becomes a multi-state
   one through `refine3D_states`, whose [flex PCA](heterogeneity_analysis/flex_pca.md)
   initializer assigns the first states at fixed poses.
   With `prob_neigh cont_view=lm`, a local Levenberg–Marquardt fit couples
   the two view tilts, the in-plane angle and the two shifts before the final
   assignment draw.
   With `refine=shift`, the optimizer adjusts only the translation at the
   stored orientation.
   Multi-state search never reuses a shift seed from one state to rank
   another.
4. **Noise update.** Accumulate per-shell residual power at the committed
   poses and reduce it per group for the next iteration.
5. **Partial reconstruction.** Re-read the updated particles and insert their
   Fourier planes into per-state, per-half accumulators under the committed
   poses ([reconstruction](reconstruction.md)).
6. **Volume assembly.** Reduce the partial accumulators, blend with the
   trailing chain if fractional updates are on, solve the even and odd maps,
   compute the FSC, regularize, and produce the filtered references
   for the next iteration.
7. **Bandwidth update.** Set the next iteration's low-pass limit from the FSC
   of the best-resolved state at the criterion `lplim_crit` (default 0.143),
   never finer than `lpstop` or the cropped Nyquist.

Shared-memory and distributed execution differ only in where the partial sums
are reduced; the sequence above is the same.

## Resolution estimate

The iteration FSC is computed directly from prior-free even and odd maps
solved on the `mskdiam` sphere. The maps an iteration ships are solved on the
sphere, on the density envelope (`automsk=density`) or on a `mskfile`; with a
constrained support, the same accumulated observations are also solved on
the sphere for the measurement. With `envfsc=yes` (under `automsk=density` or
`automsk=nu` only) that spherical FSC is corrected by phase randomization in the
iteration's mask, the density window of the base solve or the evidence envelope
the previous iteration's NU filter published, and the corrected curve feeds the
filter, the ML prior, the NU bank, the bandwidth and the report; where the
unmasked curve crosses finer, the unmasked curve is kept. A particle final reports the
phase-randomization-corrected FSC of its full-box pair, measured in its density
envelope or, under `automsk=nu`, in the last iteration's evidence envelope. Resolution
is quoted at FSC 0.143 and 0.5. A
directional diagnostic, the conical FSC area ratio (cFAR), computes the FSC
inside 256 cones of half-angle 20 degrees and reports the ratio of the
smallest to the largest shell-weighted area under the curve: 1 is isotropic,
values toward 0 indicate preferred orientation.

## ML regularization

With `ml_reg=yes` (Euclidean objective only), the solved half map is the
MAP estimate under a Gaussian signal prior whose per-shell power `tau2` is
inferred from the FSC:

$$
\begin{aligned}
\mathrm{SSNR}(k) &= \frac{\mathrm{FSC}(k)}{1-\mathrm{FSC}(k)},\\
\sigma^2(k) &= \frac{1}{\operatorname{mean}_{\mathrm{shell}}(D)},\\
\tau^2(k) &= \mathrm{SSNR}(k)\sigma^2(k),\\
\left(H+\frac{1}{\tau\tau^2(k)}\right)\widehat{x} &= B,
\end{aligned}
$$

where `H`, `B` and `D` are the normal operator, the CTF-weighted right-hand
side and the CTF-squared density of [reconstruction](reconstruction.md), and
`tau` (default 1) is a fudge factor; its diagonal approximation is
$\widehat{x}(q)=\frac{B(q)}{D(q)+1/(\tau\tau^2(k))}$. Shells below index 6 (or
below `hp`) are not regularized, the FSC is clamped to `[0.001, 0.999]`, so a
shell of zero or negative FSC is shrunk a thousandfold, and a shell without
density gets no prior. Because $1/\tau^2$ grows as
the FSC falls, the estimator shrinks poorly determined high-frequency
coefficients toward zero in proportion to their expected signal, which is
the same operation as the Wiener filter but applied inside the solve
rather than after it.

## Automasking and nonuniform filtering

[Nonuniform filtering](nonuniform_filtering.md) varies the cutoff across the
reference volume. For the four combinations of `automsk` and `envfsc`, see
[Automasking in 3D refinement](automasking.md).

Support enters refinement in one place, the reconstruction. With
`automsk=density`, the PCG estimator uses the conservative density envelope of
the previous iteration when it is available; with `automsk=no`, a `mskfile` can
replace the sphere. The matching references are the solved maps after
filtering: no mask is applied to them afterwards.
NU filtering tapers the local cutoff to the coarsest bank member using
the density envelope under `automsk=density` or the evidence envelope under `automsk=nu`.
The FSC is always measured on prior-free half-maps solved from the same
observations on the `mskdiam` sphere; `envfsc=yes` then corrects it in the
iteration's mask, which windows nothing.

## Convergence

Per particle the search records `mi_proj` (1 if the direction moved less than
2 degrees), the visited fraction `frac`, and the running mean angular change.
A single-state run has converged when the average `mi_proj` exceeds 0.99 and
the visited fraction exceeds 99 percent. Multi-state runs use the joint
state-and-direction overlap (0.96): the mean $\mathrm{mi\_proj}\cdot\mathrm{mi\_state}$ over current
observations in each state. A populated state without observations holds the
exit; empty states are ignored. The probabilistic modes (`prob`,
`prob_neigh`) use overlap 0.99 (0.95 in an eligible intermediate `solve3D`
stage from stage 3), at any visited fraction, since a neighbourhood search
visits few references. The hill-climbing neighbourhood modes of solve3D's
first two stages never end on overlap. Without an annealing tail, overlap
ends the stage; with `prob_beta_end`, eligible overlap or a resolution stall
starts the tail. Overlap and stalls respect `minits`; the budget fallback
still starts the tail in time to finish. During its five iterations the draws
ramp geometrically from `prob_beta` to `prob_beta_end`, then the run ends.
The resolution exit and iteration budget also apply. Shift search is switched
on once the visited fraction exceeds 75
percent, with $\mathrm{trs}=\operatorname{clamp}(0.07\,\mathrm{msk},5,6)$ pixels. A `combine_eo=yes` run
ends with one full-update iteration at a tighter band with the halves
merged.

## Rationale

- Working entirely in Fourier space makes reprojection a gather and
  reconstruction a scatter with the same kernel, so the two halves of the
  alternation are adjoint operations on the same representation.
- First-improvement stochastic search with a random visiting order is cheap
  and explores; exhaustive neighborhood search late is accurate. The
  probabilistic mode combines both by decoupling scoring from assignment.
- The FSC drives everything downstream (filter, prior, bandwidth), so it is
  computed on halves solved on their support and
  reconstructed independently, and never from references that have been
  blended for matching.

## Implementation

- Commander: `src/main/commanders/simple/simple_commanders_refine3D.f90`.
- Iteration strategy: `src/main/strategies/parallelization/simple_refine3D_strategy.f90`.
- Reference preparation: `src/main/strategies/search/simple_matcher_refvol_utils.f90`;
  polar gather in `src/main/pftc/simple_projector_pft_batch.f90`.
- Search strategies: `src/main/strategies/search/simple_strategy3D_*.f90`.
- Volume assembly, FSC, regularization:
  `src/main/strategies/parallelization/simple_rec3D_exec.f90`,
  `src/main/volume/simple_halfmap_diagnostics.f90`, `src/utils/filter/simple_fsc.f90`.
- Convergence: `src/main/strategies/parallelization/simple_convergence.f90`.
- Policy: `doc/policies/3D/refine3D_policy.md`.
