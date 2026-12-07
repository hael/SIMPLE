# Ordered Density Masking

## Problem

A density envelope around a cryo-EM reconstruction can enclose both the
macromolecule and poorly ordered material, such as a detergent micelle.
`automsk=order` uses local cross-half evidence to select a tighter mask
for the references used in particle alignment. The threshold is chosen
to retain at least 95% of the cross-half signal that the density carries
beyond the coarsest filter candidate, and the finished soft mask is checked
against the same criterion. The algorithm operates separately on each
reconstruction state and iteration.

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
cutoff field supplies the composed NU half maps $Z_e$ and $Z_o$.

## Algorithm

### Measure the fine signal

For each half $h\in\{e,o\}$, estimate a background $b_h$ as the median
of $Z_h$ over the skirt of the density envelope
($0.0001<E(v)<0.9999$) and subtract it to obtain $Y_h=Z_h-b_h$.
Let $\mathcal{L}_0$ be the low-pass filter of the coarsest NU candidate
$c_0$ (20 Å). The fine part of a half is what that filter leaves out,

$$
F_h=Y_h-\mathcal{L}_0Y_h.
$$

Use the signed product $q(v)=F_e(v)F_o(v)$ to measure fine cross-half
signal. Independent noise in the two halves cancels in its sum. The
baseline is the total over the ranking domain, $B=\sum_{v\in D}q(v)$.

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

For any weight $W(v)$ common to both halves, the retained fraction of the
fine signal is

$$
K(W)=\frac{\sum_{v\in D}W(v)^2q(v)}{B}.
$$

The weight is squared because the mask multiplies both maps. A trial
qualifies when $t_f>0$, $K(\mathbf{1}_{O_f})\geq 0.95$, and the soft envelope
built from $O_f$ passes the check below. Take the first $f$ that qualifies.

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
4. Check that the ordered voxels still hold the signal after pruning,
   $\sum_{v\in O_f}S(v)^2q(v)\geq 0.95B$. If they do not, continue the scan
   at the next fraction.
5. Set the final mask to $A(v)=E(v)S(v)$.

Use $A=E$ if $D$ contains fewer than 1,000 voxels, the total fine signal $B$
is nonpositive, or no trial qualifies. The failed state clears its saved
order mask.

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

A micelle is as dense as the protein it surrounds, so a criterion on the
total cross-half signal protects it. Its signal lies almost entirely in the
band the coarsest candidate already carries, whereas ordered protein keeps
signal well beyond that band. Measuring retention on the fine part lets the
micelle go and keeps the ordered density.

The criterion reads neither the NU cutoff field nor an FSC resolution. The
cutoff field is smooth, so around a small membrane protein its intermediate
levels form a shell of micelle, and which levels count as well resolved
changes with the working grid. Summing over the whole ranking domain selects
the same fraction on a downsampled refinement grid and at native sampling.

Checking the soft envelope accounts for changes made after thresholding,
particularly pruning a small component that contains fine signal: the scan
then moves on until the retained components carry the target. The numerator
uses signed cross-half products from the current maps, so the 95% target
applies to that measured quantity.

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
fraction, threshold, retained fine signal, removed share of the density
signal, or reason for fallback.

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
- Synthetic checks of fine-signal retention, component pruning, and envelope
  sizing: `simple_test_exec test=unit_reconstruction suite=order_mask`.

The density threshold uses [Otsu's method](https://doi.org/10.1109/TSMC.1979.4310076).
The NU prediction error follows the cross-validation principle of
[Punjani, Zhang, and Fleet](https://doi.org/10.1038/s41592-020-00990-8).
