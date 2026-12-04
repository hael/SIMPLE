# Cartesian 3D Reconstruction

## Problem

Given particle images with fixed poses, shifts, CTFs, state labels (or
per-state weights, see the weighted variant below) and half-set labels,
estimate the even and odd 3D volumes of each state. This is the linear inverse problem of tomography with a
frequency-dependent, sign-changing transfer function. Poses are treated as
known; their estimation is the concern of [refine3D](refine3d.md).

## Forward model

For volume `x` with Fourier transform `F`, particle `i` observes

$$
y_i=C_i S_i G_i F+n_i,\qquad n_i\sim \mathcal N(0,\sigma_i^2 I),
$$

where `G_i` gathers the central section at orientation `R_i` from the 3D
Fourier grid with the Kaiser-Bessel (KB) kernel, `S_i` is the shift phase
ramp, and `C_i` is the CTF. The noise variance $\sigma_i^2$ is one for every
particle and shell, or $1/w_i(s)$ under a weight set (below); the per-shell
noise spectra of the Euclidean objective do not enter (Rationale). The KB kernel is

$$
\operatorname{apod}(u)=
  \frac1W I_0\left(\beta\sqrt{1-(2u/W)^2}\right),\qquad |u|\le W/2,
$$

with window $W=3$ grid points and `beta` chosen for oversampling factor
$\alpha=2$; the 3D Fourier grid is `2x` the native box so that the kernel's
real-space envelope falls outside the reconstructed volume. Particles are
grouped by state and half before accumulation, and point-group symmetry is
imposed by inserting every symmetry-related orientation of each particle.

## Accumulation

SIMPLE has one 3D reconstruction, preconditioned conjugate gradients (PCG);
the gridding reconstruction was removed on 2026-12-02. The particle loop runs
once, to build two accumulators per state and half:

$$
\begin{aligned}
B(q) &= \sum_i\sum_{g\in\mathrm{sym}}G_{ig}^{\mathsf T}
  \left[\frac{C_i S_i^* y_i}{\sigma_i^2}\right],\\
D(q) &= \sum_i\sum_{g\in\mathrm{sym}}G_{ig}^{\mathsf T}
  \left[\frac{|C_i|^2}{\sigma_i^2}\right].
\end{aligned}
$$

`B` is the CTF-weighted backprojection of the data (the right-hand
side), `D` the CTF-squared sampling density. Each particle plane is deposited
into the $3^3$ grid neighborhood of every sample with separable KB weights.
Without a weight set the $1/\sigma_i^2$ factors are one. Only the $h\ge0$
half of the lattice is stored; Friedel symmetry supplies the rest.

Planes enter the accumulators in batches (`accumulate_batch`). Under the
probabilistic modes' weighted insertion (`topk` > 1) a particle's extra poses
are further weighted entries from the same observation (`rec_extra_entries`). The batch walk gives the
same accumulators byte for byte at every team size, range count and chunk size; the policy
is `doc/policies/3D/reconstruct3D_policy.md`, and
`simple_test_exec test=rec3D_accum_bench` times it.

## Solve

The reconstruction solves the forward model without the decoupling
approximation $F=B/D$. With $K_i=\sigma_i^{-1}C_i S_i G_i$, the normal
equations are

$$
\left(\sum_i K_i^{\mathsf T}K_i+\Lambda\right)F
  = \sum_i K_i^{\mathsf T}\sigma_i^{-1}y_i,
$$

i.e. $(H+\Lambda)F=B$, where `H` couples grid points through the KB
kernel overlap and $\Lambda$ is an optional prior. Because every $K_i^{\mathsf T}K_i$
is a shift-invariant deposit of $\lvert C_i\rvert^2/\sigma_i^2$ at one orientation, `H`
is a convolution operator on the padded lattice whose kernel is the Fourier
transform of `D` deposited with the *squared* stencil. Applying `H` is then
one padded FFT, a pointwise product, and an inverse FFT, so the cost of an
iteration is independent of the number of particles.

The KB instrument function enters the operator: the gather multiplies the
volume by the kernel's real-space envelope `E`, computed as the discrete
Fourier transform of the normalized stencil so that it matches exactly what
deposition did (`src/main/interp/simple_gridding.f90`), and the operator
deapodizes by `E^-1` on both sides. The solved map therefore needs no gridding
correction and no density division afterwards.

The solve is left-preconditioned conjugate gradients with the reciprocal of
`D` plus a shell-relative floor as preconditioner (an absolute floor would
amplify unsampled modes by orders of magnitude). A soft spherical support
`P` may be imposed as $(PHP)u=Pb$, which keeps the operator symmetric
positive semidefinite. Modes outside the reachable Fourier sphere stay zero.
Convergence is reported as the relative residual $\lVert b-HF\rVert/\lVert b\rVert$ and the
relative update $\lVert dF\rVert/\lVert F\rVert$; the iteration count is kept short because the
Toeplitz kernel is an approximation of `H` whose positive-curvature region is
limited.

Two solves are made from one accumulation: a base solve producing
unfiltered halves, whose FSC remains the resolution authority, and the ML
pair, the closed-form optimum of the FSC-derived $1/\tau^2$ shell prior on the
base solution (`shrink_by_ml_prior`); every solve starts from zero. Trailing reconstruction keeps its own chain of raw
`(B, D)` accumulators and blends it with the population rule of
[sampling](sampling_and_fractional_updates.md) before any prior is applied.
Shared-memory execution runs the same route as distributed execution, in one
process, as the only worker and then the master, so update fractions and
trailing chains behave the same in both modes.

## Weighted state reconstruction

`reconstruct3D m_estimator=flex` reconstructs each state from per-particle
weights instead of hard labels. The weights come from the project's state
weight set, which `flex_pca` publishes. Every selected particle enters each
state it has weight for, scaled by that weight. With `state=X` only state `X`
is reconstructed, from its members (below); without
`m_estimator=flex`, `state=X` uses the particles labelled `X`. The state label
stays the selection flag, so a particle labelled 0 is not reconstructed; FLEX
labels each weighted particle with its largest-weight state. Weights are taken
in shared memory and distributed.

The state weight set (`src/main/project/simple_state_weight_set.f90`) is one
binary file per state, holding that state's weight in `[0, 1]` and a
hard-label flag for every particle, plus a text manifest. The manifest is
published last, by temporary name and rename, and the project's `out` segment
points at it. It records the generation, the kind, the producer, the particle
count, the particle layout digest, each file's size and checksum, and per
state the sum of the raw weights `sum w`, their effective sample size (ESS)
$(\sum w)^2/\sum w^2$ and the hard population. A set opens only when all of
this validates against the current project, so a half-written generation is
never read. The kind is `partition` when every weighted particle's weights sum
to one over the states, and `kernel` otherwise. The generation and the layout
digest together are the set's identity.

The set also decides, once and for every consumer, which states a particle is
a member of. Call the sum of a particle's squared weights over the states its
energy. Its largest weights are taken in decreasing order until they carry 95%
of that energy; the states they belong to are its member states, and a state
tied with the last one taken is a member too. No weight at or below 0.01 makes
a member. A weight of one beside a weight of 0.2 therefore makes one member
state, and weights of 0.6 and 0.4 make two; between two states the smaller
weight counts when it is above about 23% of the larger. A particle that is not
a member of a state is neither aligned for it nor inserted into its map,
so no alignment is spent on a weight that would not be used.
The applied weights are the members' weights, and a state's applied mass and
ESS are theirs. On the three-state test phantom (2,000 particles, kernel
weights) the rule keeps 2,755 particle-state pairs of the 3,997 with a
weight above zero, and 98% of the weight of each of the two populated states.
After five iterations of `refine3D_auto` on that phantom, a populated state's
weighted map then correlates with its simulated truth as its hard-label map
does (0.9893 and 0.9894 at 8 Å for the first state); with every weight above
0.01 aligned and inserted it reached 0.9915. The 290 particles the rule leaves
out of that state hold 2% of its weight. With them in the work project the
noise estimate, which counts every aligned particle in full whatever its
weight, was higher and the pose distributions were wider, so the difference is
read as theirs acting through the noise estimate, not as their weight's.

Membership lists are built per state and half, and one half-map
reconstructor is held at a time, so memory does not grow with the number of
states. A particle is read once per state it weighs into. Part files and
their summation are unchanged.

A member's noise
variance is $1/w_i(s)$, which multiplies its
contribution to both `B` and `D` by `w_i(s)`; the 0.01 floor on a member's
weight keeps that division well conditioned. The raw accumulator header records the applied
mass beside the particle count, and the identity of the weight set. The
master refuses a part built under another set.

Fractional weights make the density small and erratic in poorly occupied
regions. PCG applies no extra floor, since its preconditioner already floors
the density shell by shell.

Weights of 0 and 1 equal to the hard labels reproduce the hard maps byte for
byte: membership equals the labels, a weight of one leaves
every product unchanged, and no floor is applied. The same holds when such
particles also carry a weight outside their 95% of energy for another state.

Under a weight set, population counts become masses. The state update counts
of the population rule, the population a trailing seed represents and the
mass a trailing chain represents are all applied masses: sums of the members'
weights over the same
particles that were counted before. The realized update fraction is the ratio
of two such masses. Gates
that decide whether a state is populated use the ESS instead of a head count:
the assembly's state populations, the PCG nonuniform-filter low-pass handoff
and the refinement's probability table. Post-processing skips a state without
weight. The weights are frozen for a trailing chain. Each chain manifest
records the identity of the weight set it was built
under, and a chain read under another identity is discarded and re-seeded,
never blended. The frozen accumulators of `solve3D_addon` record the same
identity and refuse another.

`refine3D_auto state=X m_estimator=flex` refines one state with these weights
in a work project. Its iterations and its final native reconstruction take the
same weighted path, and the final map is registered with its hard population,
applied mass and ESS as separate fields.

## Complexity

Accumulation is `O(N_particles x N_sym x N_polar x 27)`, threaded across a
batch of planes; each PCG iteration costs padded 3D FFTs independent of the
particle count. Under a weight set, `N_particles` is the summed
state membership, since a particle counts once per state it weighs into.
Distributed execution reduces per-partition accumulators by summation, which
is exact.

## Rationale

- Solving the normal equations of CTF-multiplied data is the
  least-squares estimator for a frequency-dependent transfer function: where the CTF is near zero for one defocus, particles at other
  defoci fill the gap in `D`, and no particle is ever divided by its own CTF.
- The accumulators carry no per-shell noise weights. The Euclidean objective
  keeps one noise spectrum per half, so $1/\sigma^2(k)$ would be common to every
  particle of a solve: it cancels in the diagonal estimate $B/D$ and in the
  regularized one, whose prior scales with the shell mean of `D`
  ([refine3D](refine3d.md)). The support-constrained solve is not invariant to
  it. There it sets the metric of the fit, and the stored spectra step by
  orders of magnitude where the shells a pass measured meet those it did not,
  which two iterations do not overcome.
- Kaiser-Bessel interpolation has near-optimal energy concentration for a
  given window, and its instrument function is known analytically, so the
  interpolation blur is removed exactly rather than approximately.
- Even/odd halves reconstructed from disjoint particles are the only way to
  obtain a resolution estimate whose noise terms are independent.
- Scaling a particle's data and density by its weight is the same as dividing
  its noise variance by that weight. The weighted map is therefore the
  least-squares estimator in which a particle of weight `w` counts as `w` of
  a particle.

## Implementation

- KB kernel: `src/main/interp/simple_kbinterpol.f90`; envelope in
  `src/main/interp/simple_gridding.f90`.
- Observation batches (`read_rec_obs_batch`):
  `src/main/strategies/search/simple_matcher_ptcl_io.f90`.
- Reconstruction service (weight source, dispatch):
  `src/main/strategies/parallelization/simple_rec3D_service.f90`; weighted
  membership in `rec3D_worker_exec`.
- State weight set: `src/main/project/simple_state_weight_set.f90`; file
  format in `src/fileio/simple_state_weights_file.f90`.
- Half-map diagnostics (FSC, cFAR): `src/main/volume/simple_halfmap_diagnostics.f90`.
- PCG operator and solver: `src/main/volume/simple_reconstructor.f90`;
  orchestration in `src/main/strategies/parallelization/simple_rec3D_exec.f90`.
- Policies: `doc/policies/KB_Interpolation_Policy.md`,
  `doc/policies/3D/reconstruct3D_policy.md`.
