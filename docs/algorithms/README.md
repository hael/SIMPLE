# SIMPLE: the algorithms

SIMPLE is a single-particle cryo-EM reconstruction platform. Its input is a
set of electron micrographs (or the movies they are integrated from) in which
many copies of one macromolecule lie in random orientations; its output is a
3D density map of that molecule, together with the per-particle parameters
that produced it. Everything between input and output is estimation: of
motion, of the microscope's transfer function, of particle positions, of
poses, of the map itself, and of how reliable each of those estimates is.

This series describes those estimators. It is written for a reader who is
comfortable with Fourier transforms, least squares, and Monte Carlo methods
but who has never opened the source tree, and it deliberately says nothing
about how the code is organized. Each chapter states what quantity is
estimated, from which data, under which model, by which update rule, and why
the rule has the shape it has.

## The problem in one equation

A particle image $y_i$ is a noisy 2D projection of an unknown 3D density `x`,
seen through the microscope's contrast transfer function:

$$
y_i = C_i S_i P(R_i)x + n_i,\qquad n_i \sim \mathcal N(0,\Sigma_i).
$$

$P(R)$ projects along the direction given by rotation `R`, `S` translates by an
unknown in-plane shift, `C` applies the CTF, and `n` is noise whose power
$\sigma_i^2(k)$ varies with spatial frequency `k`. The unknowns are `x` and, for
every one of $10^5$ to $10^7$ particles, its pose $(R_i,\mathrm{shift}_i)$. Given the
poses, `x` is a linear least-squares problem; given `x`, each pose is a small
nonlinear registration problem. Nobody knows either at the start.

Almost everything in the library follows from four decisions about how to
attack that equation.

**1. Work in Fourier space.** By the projection-slice theorem, the Fourier
transform of a projection is a central section of the 3D transform. A
projection is therefore a *gather* from the 3D Fourier grid, reconstruction is
the adjoint *scatter*, a shift is a phase ramp, the CTF is a multiplication,
and, with references stored in polar coordinates, an in-plane rotation is an
index shift and all rotations at once are one FFT. The noise is diagonal in
this basis, so whitening is a per-shell weight. Chapters
[Refine2D](refine2d_class_averaging.md), [refine3D](refine3d.md), and
[reconstruction](reconstruction.md) are the three faces of this choice.

**2. Alternate.** Poses and maps are estimated by coordinate ascent: fix the
map, assign each particle one pose; fix the poses, reconstruct the map. The
same two-step structure appears in 2D, where the "map" is a set of class
averages and the pose has no out-of-plane component, and in the continuous
heterogeneity model, where the pose is fixed and the alternation is between a
latent coordinate and a basis of volumes
([flex PCA](heterogeneity_analysis/flex_pca.md)).

**3. Continue from coarse to fine.** The alternation converges to the
nearest local optimum, and from a random start that optimum is bad. Every
workflow therefore controls three quantities over time: the admitted
bandwidth (low-pass limit), the stochasticity of the pose search (random
visiting order, first-improvement acceptance, sampled rather than argmax
choices, annealed toward exhaustive search), and the fraction of particles
updated per iteration. [Solve2D](solve2d.md) and
[solve3D](solve3d.md) are those schedules; the stochastic machinery
they share is in [sampling and fractional updates](sampling_and_fractional_updates.md).

**4. Split the data in half.** Reconstructions from disjoint even and odd
particle sets let us measure which features reproduce between halves.
[Refine3D](refine3d.md) measures their agreement by Fourier shell.
[Nonuniform filtering](nonuniform_filtering.md) uses local agreement to
choose a cutoff, and the [NU-evidence envelope](nu_evidence_envelope_mask.md)
and [ordered density mask](order_envelope_mask.md) use it to shape the
reference envelope.

## Two objectives

The per-particle comparison used throughout is one of

$$
\begin{aligned}
L_i(\mathrm{pose})
  &= \frac{\sum_k \frac{k}{\sigma_i^2(k)}
      \left|y_i(k)-C_i(k)[SPx](k)\right|^2}
      {\sum_k \frac{k}{\sigma_i^2(k)} |y_i(k)|^2}
      &&\text{(Euclidean)},\\
\mathrm{cc}_i(\mathrm{pose})
  &= \frac{\langle y_i,C_i SPx\rangle}{\lVert y_i\rVert\,\lVert C_i SPx\rVert}
      &&\text{(correlation)}.
\end{aligned}
$$

summed over the Fourier band currently admitted. The Euclidean form is the
whitened negative log-likelihood, normalized by the particle's own energy so
that particles are on one scale; that common scale is what allows the
importance weights $\exp(-L)$ of the probabilistic modes and the signal priors
of ML regularization to use the same numbers. The correlation form is
scale-free and is used before a noise model exists.

Assignment is always hard. Probabilistic modes draw one candidate from a
bounded importance distribution and commit it; no chapter describes a
marginalization over poses. What the probabilistic modes add is a *global*
step between scoring and committing, a balanced stochastic assignment that
stops a few references from absorbing the data.

## Reading order

The chapters follow the data through a project. Each is self-contained and
uses the outline Problem, Model, Algorithm, Rationale, Implementation, with
source pointers confined to the last section.

**Preprocessing: from movie to particle.**

1. [Motion correction](motion_correction.md). A translation per frame from
   leave-one-out correlation, then an 18-term space-time polynomial for local
   deformation, accepted only if it reproduces the measured patch motion.
2. [CTF estimation](ctf_estimation.md). Defocus, astigmatism, and phase
   shift fitted to the Thon rings by multi-start differential evolution and
   gradient refinement, with a resolution and ice diagnostic.
3. [Particle picking](particle_picking.md). Reference-free segmentation to
   bootstrap, then exhaustive Pearson correlation against class averages or
   map reprojections, evaluated as batched BLAS matrix products, with
   non-maximum suppression under a physical exclusion radius.

**2D: classes without a model.**

4. [Refine2D and class averaging](refine2d_class_averaging.md). The basic
   alternating estimator: stochastic hill climbing over classes and in-plane
   poses, then Wiener-type restoration of CTF-corrected class means.
5. [Solve2D](solve2d.md). De novo 2D class-average determination: the
   coarse-to-fine schedule that couples ab initio 2D classification with
   initial 2D refinement, taking Refine2D from random noise references to a
   dense all-particle assignment. The 2D equivalent of solve3D.

**The stochastic machinery.**

6. [Sampling and fractional updates](sampling_and_fractional_updates.md).
   Which particles are updated per iteration, how candidate poses are drawn
   from importance weights and assigned in a balanced way, and how a partial
   update is blended into the running estimate without losing normalization.

**3D: from noise to map.**

7. [Solve3D](solve3d.md). De novo 3D map determination: eight stages of
   bandwidth, angular sampling, search mode, and symmetry that couple ab
   initio 3D reconstruction from a noise volume and random orientations with
   initial 3D refinement of the resulting map.
8. [Refine3D](refine3d.md). One round of 3D alternation: reproject, assign,
   reconstruct, measure the FSC, regularize, filter.
9. [Local 3D refinement](refine3d_local.md). `refine3D_local`: the five pose
   parameters of each particle refined continuously from its stored pose, by a
   bounded Levenberg-Marquardt fit against Cartesian central sections, with no
   projection grid.
10. [3D reconstruction](reconstruction.md). The fixed-pose inverse problem by
    preconditioned conjugate gradients on the exact normal equations.

**Resolution as a local quantity.**

11. [Nonuniform filtering](nonuniform_filtering.md). A spatially varying
    cutoff chosen by cross-half squared prediction error and an
    ordered smoothness prior.
12. [NU-evidence envelope masking](nu_evidence_envelope_mask.md). The same
    evidence turned into a molecular envelope by a two-label Markov random
    field.
13. [Ordered density masking](order_envelope_mask.md). A soft reference
    envelope selected by ranking NU evidence inside the density envelope
    and checking retention of the signal finer than the coarsest candidate.
14. [Map postprocessing](postprocessing.md). Classical and locally filtered
    views of a state, their shared sharpening and display mask, and how to
    interpret the local-cutoff map.

**Heterogeneity.**

The [heterogeneity-analysis overview](heterogeneity_analysis/README.md)
explains which workflow fits each source of particle poses and state models.

15. [`refine3D_states`](heterogeneity_analysis/refine3d_states.md). Refine
    same-lineage conformational states from an existing particle and reference
    scaffold.
16. [`classify3D_refs`](heterogeneity_analysis/classify3d_refs.md). Classify
    particles against external references, then continue from data-derived
    state maps.
17. [`flex_pca`](heterogeneity_analysis/flex_pca.md). Fit continuous
    variability as a low-rank projected covariance model and derive discrete
    state maps from its latent coordinates.

**Online processing.**

18. [Streaming](streaming_pipeline.md). Steps 1 to 5 recast as an online
    algorithm: bounded chunks, a learned class-quality sieve, and a growing
    pool whose coarse-to-fine schedule is written in iterations rather than
    stages.

19. [The pose student](pose_student.md). A Hermitian network over the polar
    Fourier half ring, trained per dataset on the probabilistic search's own
    posterior rows, that proposes a direction, a cone and a confidence for an
    unseen particle and hands them to refine3D's neighbourhood search.

20. [Centring particles at scale](center_ptcls.md). A few low-resolution class
    averages from a random sample, then one pass of every particle against
    them over the polar shift map's disk, so that later workflows and the
    students start from centred particles.

21. [The class student](class_student.md). The pose student's network trained
    on a 2D teacher's probabilistic rows against its class averages, which
    proposes a class, its rotation and a few candidate classes for an unseen,
    centred particle and hands the candidates to the sparse 2D search.

Two cross-cutting chapters stand outside the pipeline order.
[Continuous in-plane refinement](continuous_inplane_refinement_solve2D.md)
refines a committed pose to sub-grid angular precision using the fact that
the polar correlation is a trigonometric series in the angle, while leaving
the search that selected the pose untouched.
[Automatic gain-flip detection](automatic_gain_flip.md) is a small
calibration estimator that decides the orientation of the detector gain
reference from the first movies of a session.

[Dose-series accumulation](dose_filter3D.md) measures how the signal fades
with dose, from half maps that `fractionate_model` reconstructs from windows
of movie fractions, accumulates the windows under that measured curve, and
lets `reextract` weight the movie fractions by it.

## Conventions

- A pose is a projection direction, an in-plane angle, and a 2D shift; in
  multi-state problems it also carries a state label.
- Low-pass limits are quoted in Angstrom; a smaller value admits higher
  spatial frequency. Cropping preserves the physical field of view,
  $\mathrm{box}\cdot\mathrm{smpd}=\mathrm{box}_{\mathrm{crop}}\cdot\mathrm{smpd}_{\mathrm{crop}}$, so a crop changes sampling, not content.
- Merged products (maps, class averages, filters) are derived from the even
  and odd halves, never the reverse.
- Fractional updates act on a subset of particles per iteration; restoration
  blends the subset's contribution with the previous estimate using the
  realized fraction per class or per state, not the requested one.
- Named constants and defaults are those of the current tree. Where a
  behavior is opt-in it is labeled as such; research paths without a
  production caller are not described.

## Where the rest lives

The series says nothing about lifecycle, ownership, execution routing, or
file formats. Those are in `doc/policies` (the rules a subsystem must
preserve), `doc/implementation_notes` (design and validation records for
individual features), `doc/refactoring_notes` (records of structural
changes), and `doc/code_overview` (a map of the source tree).


## SINGLE: atomic models of nanoparticles

[The SINGLE overview](single/README.md) covers the nanoparticle workflow's own estimators:
[the species-agnostic atomic density model](single/atomic_density_model.md), every atom a Gaussian of
its own intensity and B factor seen through the transfer measured on the map, and
[the atomicity prior](single/atomicity_prior.md), which regularises PCG reconstruction towards the span
of the same atoms. The original methods study of the prior is retained as a dated implementation record.
