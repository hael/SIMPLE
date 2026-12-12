# Automasking in 3D refinement

## Problem

A particle can have a broad envelope of reproducible density and a smaller region
that supports fine detail. In SIMPLE, `automsk` controls how these regions guide
reconstruction and the local bandwidth of the matching references. `envfsc`
controls how each refinement iteration measures agreement between the even and
odd half-maps by Fourier shell correlation (FSC). Its default is `no`.

| `automsk` | `envfsc` | Envelope for the local cutoff during nonuniform filtering | FSC used by the iteration |
| --- | --- | --- | --- |
| `density` | `no` | Conservative density envelope | Direct FSC of the spherical half-maps |
| `density` | `yes` | Conservative density envelope | FSC corrected in the density envelope |
| `nu` | `no` | Current half-pair's evidence envelope | Direct FSC of the spherical half-maps |
| `nu` | `yes` | Current half-pair's evidence envelope | FSC corrected in the **previous** evidence envelope, or direct FSC until one is available |

All four combinations use the same conservative density support for the reference
solve once an envelope is available. In particle refinement `automsk=nu`
requires `filt_mode=nonuniform` or `filt_mode=nonuniform_lpset`. Density support
also works without nonuniform filtering. An explicit `mskfile` requires
`automsk=no`. The `envfsc=yes` option requires an active automask in a refinement.

## Model

**Density envelope.** SIMPLE normally builds the window for its preconditioned
conjugate-gradient (PCG) reconstruction from the previous iteration's even and
odd maps, solved on the `mskdiam` sphere without a prior. It averages the maps,
low-pass filters at `envmsklp` (default 20 Å), thresholds by Otsu's method and
keeps the largest connected component. It then dilates the component by
`binwidth` layers and adds a cosine skirt of `edge` voxels. This window
constrains the reference during reconstruction. The matcher receives that
support through the solved map.

**Nonuniform (NU) evidence envelope.** NU filtering compares candidate low-pass
filters by how well one half predicts the other. The evidence at each voxel
is the reduction in prediction error from the coarsest candidate to the best
candidate. SIMPLE smooths this improvement at `amsklp` (default 8 Å) and
segments it relative to the solvent median. The threshold `nu_msk_sig` defaults
to 3 Gaussian-scaled median absolute deviations above that median. If solvent
calibration or segmentation fails, SIMPLE uses a density envelope for the
cutoff and logs the fallback.

An envelope weight $w$ changes the selected filter-bank index $j$ to
$1+w(j-1)$. At zero weight each half retains its coarsest filtered density.
At full weight each retains its selected bandwidth. Across the soft edge the
two halves use the same weight to interpolate between their own filtered maps.
A detergent belt, for example, can lie inside the density support yet receive
the coarsest bandwidth under `automsk=nu` if finer filters add no reproducible
detail there. Its low-frequency density still contributes to matching. [Nonuniform filtering](nonuniform_filtering.md)

## Algorithm

1. **Reconstruct the state.** PCG solves the reference halves on the density
   window. If no starting reference is available, the first base solve uses the
   sphere and its average supplies the first density envelope. For the iteration
   FSC, PCG uses prior-free halves solved on the sphere from the same particle
   observations. When the base solve already used the sphere, its halves supply
   this measurement directly.
2. **Select the measurement mask.** With `envfsc=no`, report the direct spherical
   FSC. With `envfsc=yes`, apply the envelope to copies of the spherical halves.
   In density mode use the window of the base solve, or the density envelope
   of the current pair at a spherical bootstrap. In NU mode use the envelope
   recorded with the incoming reference. A fresh NU run reports the direct FSC
   in the first iteration and publishes an envelope for the second.
3. **Correct for the mask.** For an envelope measurement, compute the masked
   FSC $t$. Independently randomize the phases of each half from the first shell
   where the direct FSC falls below 0.8, then apply the same mask and measure
   the randomized FSC $n$. Keep $t$ through the shell after the onset. From
   the following shell use $(t-n)/(1-n)$, bounded to $[0,1]$. SIMPLE keeps the
   direct curve if there is no usable onset or if its 0.143 crossing is finer.
4. **Read the result.** The reported FSC supplies the resolution crossings,
   the maximum-likelihood prior and the FSC input to filtering and matching.
   The directional cFAR diagnostic still describes the spherical pair. In
   `FSC MODE` (for example, in `RESOLUTION_STATE01_ITER086`), `support=sphere`
   identifies the pair used for the measurement. The same line reports the
   correction mask and outcome when one was used. Read `PCG SUPPORT` in the
   run log for the reference solve's window. The applied NU envelope, including
   a density fallback, is saved as `nu_envmask3D_stateNN.mrc`. The density
   window is saved as `automask3D_stateNN.mrc` when produced.

### Staged refinement and final resolution

Particle `solve3D` activates a requested automask from stage 7. If NU filtering
starts later, the intervening masked stages use density mode. When a grid change
requires a new startup FSC, SIMPLE preserves the curve belonging to the incoming
reference set while it rebuilds the working curve. A missing or changed file in
a recorded reference set is an integrity error. [Staged 3D refinement](solve3d.md)

`envfsc` applies to iterations. With either setting, the final all-particle
reconstruction measures FSC on prior-free halves solved over the full box and
attempts phase-randomization correction. Density mode measures in the envelope
of their average. NU mode uses the last refinement's verified evidence envelope
on the final grid, falling back to density if no envelope was recorded. Both
modes use density support for the final working reconstruction. The delivered
full-box halves remain unmasked, and `rec_final_stateNN_fsc.tsv` records the
mask's origin and the four FSC curves. [Final map postprocessing](postprocessing.md#final-delivery)

## Rationale

The spherical solve lets density outside an earlier support contribute to the
next envelope. Measuring both modes on spherical halves also gives them a
common starting FSC. Multiplying both halves by the same envelope mixes
Fourier shells and can raise their apparent correlation. Phase randomization
estimates how much correlation survives masking after the original
high-frequency phase agreement has been removed.

## Implementation

- Density segmentation and soft edges are in `src/main/image/simple_image_msk.f90`.
  NU evidence segmentation and cutoff tapering are in `src/main/nu_filt/simple_nu_filter_envmask.f90`.
- `src/main/strategies/parallelization/simple_rec3D_exec.f90` selects the reference
  support and measurement pair. `src/main/volume/simple_halfmap_diagnostics.f90`
  applies the iteration policy using `src/utils/filter/simple_fsc.f90`.
- `src/main/volume/simple_final_halfmaps.f90` selects the final measurement mask
  and writes the FSC record.
