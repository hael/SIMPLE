# Ordered Density Masking

## Problem

A density envelope around a cryo-EM reconstruction can enclose both the
macromolecule and poorly ordered material, such as a detergent micelle.
`automsk=order` uses local cross-half evidence to select a tighter mask
for the references used in particle alignment. The threshold is chosen
to retain at least 95% of the measured cross-half signal in each protected
local-resolution level, and the finished soft mask is checked against the
same criterion. The algorithm operates separately on each reconstruction
state and iteration.

## Model

Let $X_e$ and $X_o$ be the unfiltered even and odd base maps on a common grid
with voxel spacing $a$. We low-pass filter their average at `envmsklp`
(default 20 Å), apply Otsu thresholding, and retain the largest 26-connected
component $D_0$. Dilation and an outward cosine taper give the conservative
density envelope $E(v)$, which equals one on $D_0$. Under refinement
automasking, the default density dilation is at least 7.5 Å. An explicit
`binwidth` sets the dilation directly. The ranking domain $D$ consists of the
voxels of $D_0$ inside the [nonuniform (NU) filtering](nonuniform_filtering.md)
sphere of diameter `mskdiam` for which at least one base half-map value is
nonzero.

For NU candidate $c$, let $X_{e,c}$ and $X_{o,c}$ be the candidate half-maps.
Their raw cost is the symmetric cross-half squared prediction error at a
shared noise scale $\sigma_0$,

$$
U_c(v)=\frac{[X_e(v)-X_{o,c}(v)]^2+[X_o(v)-X_{e,c}(v)]^2}{2\sigma_0^2}.
$$

The coarsest candidate $c_0$ provides a baseline. We compute the gain of
the best raw candidate over this baseline and smooth it at one common scale,

$$
m(v)=\mathcal{T}_{s}\left[\max\left(0,\,U_{c_0}-\min_c U_c\right)\right](v).
$$

Here $\mathcal{T}_s$ is the separable tent smoother normalized over the NU
sphere. Its nominal radius is $1.5s$, capped at 30 Å and rounded to at least
one voxel on the working grid. The evidence scale $s$ is set by `amsklp`
(default 8 Å). The costs in $m$ precede the candidate-specific smoothing
and spatial regularization used to estimate the NU cutoff field $\ell(v)$.
The margin ranks voxels by the predictive gain from finer filtering. The
cutoff field identifies the core levels to protect and supplies the composed
NU half maps $Z_e$ and $Z_o$.

## Algorithm

### Define the protected core

Let $r_{0.5}$ be the base pair resolution at Fourier shell correlation
(FSC) 0.5. The protected core is

$$
C=\{v\in D\mid 0<\ell(v)\leq 1.5r_{0.5}\}.
$$

Partition $C$ into sets $C_\lambda$ at each distinct NU cutoff $\lambda$.
For each half $h\in\{e,o\}$, estimate a background $b_h$ as the median
of $Z_h$ over the skirt of the density envelope
($0.0001<E(v)<0.9999$) and subtract it to obtain $Y_h=Z_h-b_h$.
Use the signed product $q(v)=Y_e(v)Y_o(v)$ to measure cross-half
signal. For each level, the baseline is
$B_\lambda=\sum_{v\in C_\lambda}q(v)$.

### Find the smallest qualifying fraction

Sort the $n=\lvert D\rvert$ evidence values in increasing order
$m_{(1)},\ldots,m_{(n)}$. Scan $f=0.01,0.02,\ldots,0.99$ in that
order. For each trial, compute a one-based rank $j_f$, threshold $t_f$,
and ordered set $O_f$,

$$
\begin{aligned}
j_f &= \min\!\left(n,\max\!\left(2,\operatorname{round}[(1-f)n]\right)\right),\\
t_f &= m_{(j_f)},\\
O_f &= \{v\in D\mid m(v)\geq t_f\}.
\end{aligned}
$$

Here $\operatorname{round}$ rounds to the nearest integer, with half-integers
rounded up for these positive arguments. All ties at the threshold are
included, so $f$ indexes the scan and the realized voxel fraction can differ.

For any weight $W(v)$ common to both halves, the retained signal fraction
at a level with $B_\lambda>0$ is

$$
K_\lambda(W)=\frac{\sum_{v\in C_\lambda}W(v)^2q(v)}{B_\lambda}.
$$

The weight is squared because the mask multiplies both maps. Take the first
$f$ with $t_f>0$ and $K_\lambda(\mathbf{1}_{O_f})\geq 0.95$ for every
level with positive baseline signal.

### Build and check the soft envelope

1. Keep 26-connected components of $O_f$ with at least
   $\max(1,\operatorname{round}[0.1n_{\max}])$ voxels, where $n_{\max}$
   is the size of the largest component.
2. Fill cavities by retaining the background connected to the seed corner.
   Skip filling if that corner is foreground.
3. Dilate with a Euclidean ball of nominal radius 1 Å and apply an outward
   cosine taper of nominal width 6 Å to obtain $S(v)$. Convert each length
   $L$ to $\max(1,\operatorname{round}[L/a])$ voxels at the sampling of the
   filtered pair, including on a downsampled refinement grid.
4. Set the final mask to $A(v)=E(v)S(v)$. Since $E=1$ on $C$, check
   $K_\lambda(S)\geq 0.95$ again for each level with $B_\lambda>0$.

Use $A=E$ if the final check fails or no component remains after pruning.
The density fallback also applies if $r_{0.5}$ is nonpositive, the core
contains fewer than 1,000 voxels, the total cross-half signal on $C$ is
nonpositive, or no trial qualifies. The failed state clears its saved order
mask.

### Prepare references

The matching reference halves are $R_h(v)=A(v)Y_h(v)$, and their average is
the merged NU reference. Volume assembly applies the current order mask
when writing these products for the next matching step. If the NU products
are unavailable, matching can use the saved order and density envelopes,
using the density skirt for background subtraction. The density envelope
alone provides the next fallback, with spherical masking at startup if
neither envelope is available.

The PCG reconstruction normally uses the previous iteration's density
support. Refinement FSC is computed on the current base pair as reconstructed
on its solve support. Both the FSC and the NU cutoff field are determined
before applying the order mask to the references.

## Rationale

A single retention ratio over the entire core can let a fine level with
strong signal compensate for loss at a coarser level. The per-level check
prevents that compensation. Checking the soft envelope again accounts for
changes made after thresholding, particularly pruning a small component that
contains core signal. The numerator uses signed cross-half products from the
current maps, so the 95% target applies to that measured quantity on the
protected levels.

The geometry of $D$ limits the ranking to observed density, while the
common smoothing scale compares gains measured from the same coarse
baseline. The density envelope separately defines the solvent region and
the background used for both reference halves. This keeps the estimated
background independent of which interior voxels the order mask tapers.

## Implementation

Use `automsk=order` with `filt_mode=nonuniform` or
`filt_mode=nonuniform_lpset`. In staged [solve3D](solve3d.md), a requested
order mask takes effect from stage 7. The reference products are the
`_nu_filt` maps. An accepted mask is saved as
`order_envmask3D_stateNN.mrc`. The per-state log reports the selected
fraction, threshold, minimum retained core ratio, or reason for fallback.

For an existing unfiltered pair on the same grid, `nu_filt3D automsk=order`
accepts `vol1`, `vol2`, `smpd`, and `mskdiam`. It computes the FSC
cutoffs on the supplied halves as stored and builds their density envelope
separately. `simple_test_exec test=automask_modes` compares the density,
[NU-evidence](nu_evidence_envelope_mask.md), and order masks on a common pair,
optionally Fourier cropped with `box_crop`.

- Evidence margin and selection:
  `src/main/nu_filt/simple_nu_filter_envmask.f90` and
  `src/main/nu_filt/simple_nu_filter_ordermask.f90`.
- Assembly and standalone use:
  `src/main/volume/simple_nu_state_filter.f90` and
  `src/main/commanders/simple/simple_commanders_resolest.f90`.
- Synthetic checks of per-level retention, component pruning, and envelope
  sizing: `simple_test_exec test=unit_reconstruction suite=order_mask`.

The density threshold uses [Otsu's method](https://doi.org/10.1109/TSMC.1979.4310076).
The NU prediction error follows the cross-validation principle of
[Punjani, Zhang, and Fleet](https://doi.org/10.1038/s41592-020-00990-8).
