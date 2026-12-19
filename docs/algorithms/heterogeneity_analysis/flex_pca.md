# Projection-Aware Flex PCA

## Problem

Given particles with fixed poses from a consensus refinement, estimate a
low-dimensional description of continuous structural variability and convert
it into discrete state maps that can seed
[multi-state refinement](refine3d_states.md).

Ordinary PCA on the images would mix viewing geometry with conformation: two
identical molecules seen from different directions differ more in pixels than
two conformations seen from the same direction. The variability has to be
modeled in the volume domain and observed through the projection operator.

## Model

The conformational volume of particle `i` is a linear combination of a mean
and `r` basis volumes with latent coordinate $z_i$ in $\mathbb R^r$:

$$
V(z_i)=V_{\mathrm{mean}}+\sum_q z_{iq}U_q,\qquad
z_i\sim\mathcal N(0,\Gamma),\quad \Gamma\ \text{diagonal}.
$$

The particle observes a whitened, CTF-modulated, shifted central section of
that volume with an unknown per-particle contrast $a_i$:

$$
y_i=a_i C_i S_i P_i(V_{\mathrm{mean}}+Uz_i)+n_i,\qquad
n_i\sim\mathcal N(0,\sigma^2 I),
$$

in the band-limited Fourier domain, after per-shell whitening. This is
probabilistic PCA with a per-observation linear operator `a_i C_i S_i P_i`, and
it is fitted by expectation-maximization. The projection and CTF operators
appear inside the E-step rather than being treated as missing pixels.

The projection `P_i` is one operator `S` for every step: the Kaiser-Bessel
gather of the volume's transform on the padded reconstruction lattice, after the
volume is divided by the lattice's deposition envelope, so `S u` is the exact
sample of `u`'s transform. It is the transpose of the M-step's right-hand side
(the deposit of the planes on the same lattice), so the E-step and the M-step
see one forward model.

## Algorithm

**Mean.** A consensus map $V_{\mathrm{mean}}$ is loaded from `vol1`, or taken from the
project's registered consensus map when `vol1` is omitted. Residual planes
$r_i=y_i-a_i C_i S_i P_i V_{\mathrm{mean}}$ are formed under the same CTF, shift, and
Kaiser-Bessel conventions as [reconstruction](../reconstruction.md).

**Initial basis.** The starting subspace is data-free: the lowest-frequency
Fourier lattice points admitted by the band, chosen greedily with a minimum
separation so they are not neighbors, each realized as a band-limited, masked
cosine/sine pair, then orthonormalized. Two calibration scalars
are estimated from the data before iterating: the whitened noise level
`sigma2` from high-frequency shells and an initial prior variance $\Gamma^0$,
deliberately over-estimated so the first-iteration prior is weak. Starting
from geometry rather than from a data moment makes two runs comparable and
avoids seeding the EM inside a noise subspace.

**E-step.** For each particle, with $G_i$ the `r x r` Gram matrix of the
projected basis at that particle's pose and $b_i$ the projected-basis inner
products with the residual,

$$
\begin{aligned}
A_i &= \frac{a_i^2}{\sigma^2}G_i+\Gamma^{-1},\\
\mathbb E[z_i] &= A_i^{-1}\frac{a_i}{\sigma^2}b_i,\\
\mathbb E[z_i z_i^{\mathsf T}] &=
  \mathbb E[z_i]\,\mathbb E[z_i]^{\mathsf T}+A_i^{-1}.
\end{aligned}
$$

The contrast $a_i$ is fitted in closed form against the projected mean,
$a_i=\frac{\langle T\mu,y_i\rangle}{\langle T\mu,T\mu\rangle}$, clamped to `[0.1, 5]`.

**M-step.** The basis volumes are updated by weighted backprojection of
the residuals, coupled per Fourier voxel through the posterior second
moments,

$$
\begin{gathered}
Y_q=\sum_i\mathbb E[z_{iq}]\,\operatorname{backproject}_i(r_i),\\
\text{solved against }\quad
\sum_i \mathbb E[z_i z_i^{\mathsf T}]\otimes D_i,
\end{gathered}
$$

then re-orthonormalized into the next basis, and $\Gamma$ is set from the
posterior second moment. The coupled solve is a support-constrained PCG solve
of `maxits_rec` iterations (the common default, 2) from zero on the padded
lattice's pair kernels and right-hand sides, the only sums the M-step
accumulates. Its preconditioner is the per-voxel `r x r` inverse of the same
kernels' density, with the shell floor, the Tikhonov term and the cross-fit
ridge, leaving unmeasured voxels out as the single-volume reconstruction does.
Even and odd particle halves maintain separate half-bases so that agreement
between them can be measured.

**Iterations.** Two fits run on disjoint particle halves, each for
`n_probe_iters` EM iterations (default 4). Their bases are frame-aligned and
merged with one joint solve on the summed statistics, and one joint EM
iteration over all particles follows from the merged basis. The only early
stop applies to a rank-1 fit: it ends once the mean principal-angle cosine
between successive bases reaches 0.999999. With two or more components the
non-reproducing tail dominates that mean, so the fit runs to the bound.
Downstream steps trust each component's reproducibility (its match cosine
between two independent half-fits), not the requested rank.

**Embedding.** With the converged basis, each particle's latent coordinate is
the MAP solution of the same E-step,

$$
z_i=\frac{A_i^{-1}(a_i b_i-a_i^2c_i)}{\sigma^2},
$$

with its posterior precision $\Pi_i=A_i$ retained as a per-particle
uncertainty. Embeddings are cached and reused only when particle identity and
model provenance match.

## From latent coordinates to states

**Targets.** State centers $t_s$ are placed in the reliable subspace, with
components standardized by their variance. The default
(`state_placement=kcenter`) places `nstates` centers by greedy farthest-point
k-center on a reliability-weighted diffusion map of all retained components,
which covers a continuous reaction coordinate and branched compositional
states with the same constants. The centers then initialize a
tied-covariance Gaussian mixture whose responsibilities become the state
weights. `state_placement=equal_occ` instead cuts a reliability-ordered path
through the latent space into `nstates` slices of equal particle count,
taking each slice's mean over all components as the target, so every state
gets the same occupancy; use it when the latent clusters are not well
separated. The same path is the fallback when the diffusion map cannot be
built. `state_axis > 0` cuts equal-occupancy slices along that single
component, and `state_axis < 0` places centers along a density-spread path.
Equal-occupancy placements skip the mixture refit, which would pull the
means onto the dominant mode, and weight particles with the kernel below,
measured along the path.

**Kernel weights.** Particle `i` contributes to state `s` with an
Epanechnikov weight in the particle's own posterior metric,

$$
\begin{aligned}
d_i(s) &= (z_i-t_s)^{\mathsf T}\Pi_i(z_i-t_s),\\
w_i(s) &= \max\left(0,1-\frac{d_i(s)}{h_s^2}\right),
\end{aligned}
$$

so an uncertain particle is spread over neighboring states rather than
assigned sharply. The bandwidth $h_s$ is set from the sorted distances so
that the effective sample size $(\sum w)^2/\sum w^2$ reaches a minimum
(default at least 20, and by default the count needed for a stable map), and
grown by 30 percent steps if the support is still too small.

**State maps.** FLEX has no reconstruction code of its own. Trial maps (the
bandwidth cross-validation and the merge) come from SIMPLE's reconstruction
service, called in the FLEX process with the weight columns as a caller-owned
table, at the covariance box, raw (no filter, density envelope or trailing
chain). The reconstruction windows each map once on its support, the soft
sphere of the mask diameter or the supplied mask volume, and the
cross-validation and the merge read the maps as written, without another mask.
Because weights in `[0, 1]` make the sampling density sparse and irregular,
the reconstruction's preconditioner floors the density per shell. The delivered weights are published as the project's state weight
set, the maximum-weight state becomes each particle's hard label (unweighted
particles stay at state 0), and the delivered maps are an ordinary
`reconstruct3D m_estimator=flex` from that set at the native box (each state
from its members, the states that carry 95% of a particle's squared weights;
see [reconstruction](../reconstruction.md)), registered
as the project's `vol` and `fsc` entries of every state.

**Merging.** With `preimage_auto=yes`, over-provisioned states are merged
through two gates on their trial half maps. The map gate joins states whose
deviations from the ensemble mean agree within their own half-map
reproducibility: a disattenuated FSC-type ratio of at least 0.98, by
complete-linkage agglomeration on one minus the ratio, so a group merges only
if every pair across it clears the gate. The view gate flags a state whose
viewing-direction second moment departs from the global one both
significantly (chi-square with 5 degrees of freedom, p = 0.001) and by an
outlying effect size ($\chi^2/n_{\mathrm{eff}}$ above the median plus three robust standard
deviations of the states), and folds it into the state its map most
resembles, when that ratio is at least 0.8; it stands down when more
than a third of the states are flagged, the signature of compositional
heterogeneity. States without weight take part in neither gate. Latent
distance alone never triggers a merge, since it is a property of the
embedding, not of the maps.

**Population floor.** With `min_state_frac > 0` every delivered state must
hold at least that fraction of the embedded particles. Targets are placed on
the retained particles round by round: clusters below the floor leave the
placement mass together with the particles outside every kernel support, and
the provisioned count is raised by the deficit, until `nstates` clusters
qualify. The most populated qualifying clusters are delivered, surplus
qualifying clusters attach to the nearest delivered target, and the dropped
particles receive a uniformly random delivered label. The delivered maps are
ordinary reconstructions of the labelled particles, and the floor cannot be
combined with the merge or with external targets.

## Rationale

- Keeping the projection operator in the likelihood is what separates
  conformational variance from viewing variance; the Gram matrix $G_i$
  encodes exactly how much of each basis volume the particle's view can see.
- The EM alternation is the same structure as refinement, with the discrete
  pose replaced by a continuous latent coordinate and the volume replaced by a
  basis. Even/odd half-bases give it the same reproducibility test.
- Posterior-metric kernel weighting turns the embedding's uncertainty into
  soft state membership, and the effective-sample-size floor guarantees that
  each state map has enough particles to be a usable reference.

## Implementation

For a shared-memory run with `box_crop` smaller than the input box, set
`cache_dir` to a directory on a fast disk. While the disk cache is active,
FLEX can keep prepared Fourier planes in up to a quarter of the available
node memory on Linux and macOS. If the memory estimate is unavailable,
FLEX continues reading from disk.

- EM fit and initializer: `src/main/flex/fit/simple_flex_probe_fit*.f90`,
  `simple_flex_pca_basis.f90` and `simple_flex_pca_posterior.f90`.
- Driver, targets, kernel weights and merging: `src/main/flex/fit/simple_flex_pca_fit_driver.f90`
  and `src/main/flex/states/simple_flex_pca_{targets,weights,gmm,deconv,merge}.f90`, on the
  clustering modules of `src/utils/clustering` (`simple_kmeans`, `simple_kcenter`,
  `simple_gmm`, `simple_xd_gmm`, `simple_hac`).
- State maps: the reconstruction service
  (`src/main/strategies/parallelization/simple_rec3D_service.f90`), called by
  `src/main/flex/run/simple_flex_pca_state_service.f90` (trial maps) and
  `src/main/flex/run/simple_flex_pca_project_gateway.f90` (the delivered maps); the state
  weight set is `src/main/project/simple_state_weight_set.f90`.
- Projection and backprojection operators:
  `src/main/flex/fit/simple_flex_reconstructor_latent_ops.f90`.
- Subsystem overview: `src/main/flex/README.md`.
