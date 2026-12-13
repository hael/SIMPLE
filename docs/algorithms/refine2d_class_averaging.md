# Refine2D and CTF-Aware Class Averaging

`refine2D` (named `cluster2D` before 2026-10-03) is the 2D counterpart of
[refine3D](refine3d.md): one round of 2D alignment and classification
alternation, as refine3D is one round of 3D pose assignment and
reconstruction. [Solve2D](solve2d.md) drives staged refine2D runs the way
[solve3D](solve3d.md) drives staged refine3D runs.

## Problem

Given `N` particle images and a number of classes `K`, find for each particle a
class label `c_i`, an in-plane rotation `theta_i`, and a shift `(sx_i, sy_i)`,
and for each class a CTF-corrected mean image `A_k`, such that each particle
is well explained as a rotated, shifted, CTF-modulated copy of its class mean.

The problem is a joint clustering and registration problem with a
non-convex objective, so it is solved by alternation: fix the class means and
update the assignments (the **search** step), then fix the assignments and
update the class means (the **restoration** step). Everything below is one
round of that alternation. The schedule that wraps rounds into a
coarse-to-fine run is described in [solve2D](solve2d.md).

## Model

The image `X_i` is compared with the class mean `A_k` in polar Fourier
coordinates `(phi, k)`: `k` indexes rings (spatial frequency) and $\phi$ indexes
`nrots` equispaced angles. An in-plane rotation is then a cyclic shift of the
angular index, and a translation is a phase ramp. The forward model is

$$
X_i(\phi,k)=\mathrm{CTF}_i(\phi,k)[S_sR_\theta A_c](\phi,k)+n_i(\phi,k),
$$

with `n_i` Gaussian, independent across Fourier samples, with per-ring
variance $\sigma_i^2(k)$. The particle is never CTF-corrected; the CTF is
applied to the reference, which is the numerically stable direction.

**Euclidean objective** (the default). The normalized negative log-likelihood of
particle `i` at rotation `r`, shift `s`, class `c` is

$$
\begin{aligned}
L_i(c,r,s) &=
  \frac{\sum_k w_k\sum_\phi |X_i-\mathrm{CTF}_i[S_s R_r A_c]|^2}
       {\sum_k w_k\sum_\phi |X_i|^2},\\
w_k &= \frac{k}{\sigma_i^2(k)}.
\end{aligned}
$$

The ring weight `k` accounts for the number of Fourier samples per ring, and
$1/\sigma^2$ whitens the noise. Dividing by the weighted particle energy makes
$L=1$ for an empty reference and $L=0$ for a perfect fit, so values are
comparable across particles. The score used for ranking is $\exp(-L)$.

**Correlation objective** (`objfun=cc`) is the scale-free alternative

$$
\mathrm{cc}_i(c,r,s)=
  \frac{\langle X_i,\mathrm{CTF}_i S_s R_r A_c\rangle}
       {\lVert X_i\rVert\,\lVert\mathrm{CTF}_i S_s R_r A_c\rVert},
$$

used when no noise model is available yet.

Both objectives are evaluated for all `nrots` rotations at once: the sum over
$\phi$ of a product of two angular functions is a circular correlation, so one
inverse FFT along the angular index yields every rotation. Rings outside the
current band `[k_lo, k_hi]` are excluded; `k_hi` is the low-pass limit set by
the stage schedule or, once class FRCs exist, by the median of the three best
class resolutions at FRC 0.143.

**Noise model.** The noise is two global spectra, $\sigma^2(k)$ of the even half
and of the odd half (a particle uses its half's). Each particle's residual at
its committed pose, over the polar samples of ring `k`,

$$
\sigma^2_{\mathrm{contrib},i}(k)=
  \frac{1}{2\,\mathrm{pftsz}}\sum_\phi |\mathrm{CTF}_i[SR A_c]-X_i|^2,
$$

is kept in the canonical sigma2 store (`sigma2_state.bin`); the master commits
each half's spectrum as the mean of its active, finite, positive records after
every iteration, so the spectra of iteration `i` come from the poses and
references of iteration `i-1` (a lag of one). A fractional update replaces only
the sampled particles' records, and the spectrum is the mean over all records.
Before any alignment exists the store is seeded by `calc_pspec` from the mean
particle power of up to 25 000 particles per run, minus the power of their
average image. The spectra are of the frequency alone: no group, no
per-particle scale and no CTF term.

## Algorithm: the search step

For each active particle the previous pose is the seed. The class candidates
are visited in a fresh random permutation with the previous class placed last,
so that a random subset of classes is always explored before the old answer is
reconsidered. The search modes differ in how much of that permutation is
visited and how the winner is chosen:

- **greedy**: evaluate every non-empty class, take the argmax over all
  rotations.
- **snhc** (stochastic neighborhood hill climbing): visit at most
  $n_{\mathrm{bound}}=\max(2,K(1-f))$ classes; for each, pick uniformly at random a
  rotation whose score beats the previous score and stop at the first class
  where one exists. If none beats it, keep the best seen. The searched
  fraction $1-f$ is annealed:

    $$
    f=\operatorname{clamp}\bigl(0.5\cdot0.8^{15\,\mathrm{it}/\mathrm{extr\_lim}-2},0,0.5\bigr),
    $$

    This searches about half the classes early and all of them once
    $\mathrm{it}>\mathrm{extr\_lim}$ (default 15). Iteration 1 is forced greedy.
- **snhc_smpl**: as snhc, but the rotation within each class and the final
  class are *sampled* from the top candidates with a power-transformed uniform
  draw ($\mathrm{rank}=1-u^p$, $p=2$ during the annealed phase, $p=4$ after).
  Sampling replaces argmax so that near-ties keep exploring.
- **inpl**: class fixed, only rotation and shift are updated.
- **prob** and **prob_neigh**: the particle's row of class losses is filled in
  the matcher's batch, its class, rotation and shift drawn from that row (see
  [sampling](sampling_and_fractional_updates.md)); the search step then
  commits and refines them.

Shifts are refined with L-BFGS-B on the same objective, bounded by `trs`,
starting from a small coarse box around the seed. Shift search is disabled in
the first two iterations and `trs` is set automatically to `0.07 * mask
radius` (clamped to 5 to 6 pixels) once the search space fraction exceeds 75
percent, so shifts are only trusted after classes have stabilized.

The committed pose is discrete in angle. An optional joint continuous
`(sx, sy, theta)` refinement, described in
[continuous in-plane refinement](continuous_inplane_refinement_solve2D.md),
can then refine it without changing what was selected.

## Algorithm: the restoration step

Each aligned particle plane is inserted into its class accumulator with a
Kaiser-Bessel kernel on a 2x padded Fourier grid, keeping even and odd halves
separate:

$$
\begin{aligned}
B_k(q) &= \sum_{i\in k} \frac{\mathrm{CTF}_i(q)X_i^{\mathrm{aligned}}(q)}{\sigma_i^2(q)},\\
D_k(q) &= \sum_{i\in k} \frac{|\mathrm{CTF}_i(q)|^2}{\sigma_i^2(q)}.
\end{aligned}
$$

Without ML regularization the $1/\sigma^2$ factors are absent. $B_k/D_k$ is
the least-squares (Wiener-numerator over CTF-squared) estimate of the class
mean; each particle contributes to the class in proportion to how much signal
its CTF transfers at that frequency. Within one half, at one ring, from the sums
of one iteration, the $1/\sigma^2$ factor is common to $B_k$ and $D_k$ and cancels
in $B_k/D_k$. It does not cancel in the merged average (the even and odd sums
are added before the division, so the halves weigh by their own curves), through
the Kaiser-Bessel window's mixing of neighbouring rings, or in the carry-over
blend of sums accumulated in different iterations. Given the poses the class
averages are therefore nearly, not exactly, independent of the noise model, and
the noise model acts on the search.

**Posterior-weighted in-plane insertion.** In an iteration of a stage with a
probability table a particle may enter $B_k$ and $D_k$ at more than its
committed angle. With the fixed $K=\texttt{INPL\_POSTERIOR\_BUDGET}=64$ from
`simple_defs`, the row of its committed class over every rotation, at the
committed shift in the particle's frame, gives the
posterior $p(r)\sim\exp[-T(L_r-L_{\min})]$ at the particle's own temperature
`T` (the draw of the search runs at `prob_beta` times it). A `K`-point
quadrature of `p` over the circle, at a phase drawn per particle from the
keyed stream, gives the entries: the rotations holding the cumulative-mass
points $(j-1+v)/K$, each at weight $1/K$, coincident ones merged. The
particle's plane is generated once and gridded at each entry with its
weight, on $B_k$ and $D_k$ alike, so its mass and the class populations are
unchanged. A flat row gives `K` angles at equally spaced ranks, snapped to the
rotation grid. Equally spaced angles annihilate every angular harmonic of the
particle's noise except the multiples of `K`, and `K` above the band's angular
Nyquist at the rim, $\pi\,\mathrm{mskdiam}/\mathrm{lp}$, keeps every resolved harmonic off those
multiples. The snapping leaves a residual: the cancellation is complete only
where `K` divides the number of rotations, otherwise harmonic `m` keeps up to
about $2\pi m/\mathrm{nrots}$ (on 360 rotations $K=64$ keeps 12.5 % of harmonic 40).
A quadrature in one rotation, the concentrated posterior,
leaves the particle at its committed, continuously refined pose with weight 1.
The committed class, pose and shift in the project are the search's draw and
are unchanged. Every probabilistic pass, including the
`cls_init=prev` seed pass, uses this budget; there is no CLI override.
The terminal greedy pass and `make_cavgs` sum every particle at its committed
pose, so the class averages of the stage
iterations are not reproduced from the project.

Restoration then:

1. divides $B_k$ by $D_k$ (bare division inside Nyquist);
2. soft-masks, subtracts the edge mean, and computes the FRC between the even
   and odd class averages;
3. with `ml_reg=yes`, converts the FRC to a signal-to-noise estimate
   $\mathrm{SSNR}(k)=\mathrm{FRC}/(1-\mathrm{FRC})$, sets $\tau^2(k)=\mathrm{SSNR}(k)\sigma_k^2(k)$ where
   $\sigma_k^2$ is the mean noise power implied by $D_k$, and re-divides with

    $$
    A_k=\frac{B_k}{D_k+1/(\tau\tau^2(k))}\qquad (\tau=1\ \text{by default}),
    $$

    This is the MAP estimate under a Gaussian prior with per-ring signal
    power $\tau^2$. Rings below index 6 are left unregularized because the
    signal there is effectively infinite. Halves with fewer than three
    particles receive an additional unit ridge.
4. replaces the lowest-resolution rings of both halves by the merged average
   up to the ring where the FRC drops below 0.7 (at least ring 4), because the
   halves are indistinguishable there and sharing them stabilizes matching;
5. applies the real-space gridding correction (the reciprocal of the
   Kaiser-Bessel instrument function) after the inverse FFT.

**FRC.** For class `k`,

$$
\mathrm{FRC}_k(q)=
  \frac{\operatorname{Re}\sum_{\mathrm{ring}}E_k O_k^*}
       {\sqrt{\sum|E_k|^2\,\sum|O_k|^2}},
$$

gives a per-class resolution at FRC 0.5 and 0.143. It is used to build a
per-class Wiener filter $2\,\mathrm{FRC}/(1+\mathrm{FRC})$ for the next search step (unless ML
regularization has already done the equivalent in the restoration), to set the
global search band, and to rank classes.

## Fractional restoration

When only a subset of particles is updated in an iteration, the previous
accumulators are carried forward class by class under the population rule. The
carried set records `M_k`, the number of particles its sums represent. With
`N_k` the active members of class `k` that have ever been updated and `n_k` those
updated in this iteration (both counted on the merged project after the
search),

$$
\begin{aligned}
B_k &\leftarrow B_k^{\mathrm{current}}+w_k\operatorname{shift}_k(B_k^{\mathrm{previous}}),\\
D_k &\leftarrow D_k^{\mathrm{current}}+w_k D_k^{\mathrm{previous}},
  & w_k &= \frac{N_k-n_k}{M_k},\\
M_k &\leftarrow N_k.
\end{aligned}
$$

`shift_k` is the class-centering shift applied to the reference of class `k`
in this iteration. The sampling density after the blend is that of the `N_k`
represented particles whatever joined or left the class: particles updated for
the first time add density without displacing the old, deactivated particles
take their share of the old density with them, and with no change in the
represented population $w_k=1-\rho_k$, where $\rho_k=n_k/N_k$ is the
realized per-class fraction. A class with no updated members keeps its previous
estimate (rescaled to its represented population), a fully updated class
replaces it. The blend keeps the mass right, not the membership: old
contributions are removed in proportion, not particle by particle, so the
carried sums are an approximation, not the exact sum over the current members.
Using the realized per-class counts rather than the requested global fraction
matters because balanced sampling gives different classes different fractions.

The blend happens once, at the assembly owner, on the sums of all workers; the
result does not depend on the number of partitions or on the execution mode.
Stage 1 of `solve2D` runs without this memory so that random initial
references are overwritten rather than blended.

## Convergence

Per particle, the search records whether the class changed (`mi_class`), the
fraction of the class space visited (`frac`), and the in-plane angular change.
A run has converged when the averages satisfy

| regime | condition |
|---|---|
| full updates | $\mathrm{mi\_class}>0.80$ and $\mathrm{frac}>90\%$ |
| fractional updates or streaming | $\mathrm{mi\_class}>0.95$ and $\mathrm{frac}>95\%$ |
| in-plane only | mean in-plane change below 0.5 degrees |

Requiring a high visited fraction prevents an early stochastic iteration, which
by construction visits little, from looking converged.

## Rationale

- Whitening by `sigma2` and weighting by ring count turns the objective into a
  proper log-likelihood, so scores from different particles are on one scale.
  That is what allows probabilistic sampling and ML regularization to use the
  same numbers.
- Stochastic first-improvement acceptance is a form of simulated annealing:
  it keeps poor early classes from capturing everything by not always jumping to
  the current best, while the annealed search fraction guarantees eventual
  exhaustive search.
- Keeping even and odd sums separate costs nothing and gives an unbiased
  resolution estimate per class, which in turn drives the filter and the
  bandwidth used in the next search step.

## Implementation

- Objective and all-rotation evaluation: `src/main/pftc/simple_polarft_corr.f90`.
- Noise model: `src/main/sigma2/simple_euclid_sigma2.f90`, `src/main/sigma2/simple_sigma2_state.f90`.
- Search strategies: `src/main/strategies/search/simple_strategy2D_*.f90`;
  annealing constants in `src/utils/math/simple_decay_funs.f90`.
- Accumulation and restoration: `src/main/class/simple_classaverager*.f90`;
  FRCs in `src/main/class/simple_class_frcs.f90`.
- Convergence: `src/main/strategies/parallelization/simple_convergence.f90`, limits in
  `src/defs/simple_defs_conv.f90`.
- Iteration driver: `src/main/strategies/parallelization/simple_refine2D_strategy.f90`.
