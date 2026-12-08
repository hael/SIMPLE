# Automasking Policy

## Scope and public modes

This policy covers 3D refinement, staged `solve3D`, reconstruction workers,
and the PCG master's volume assembly. The public refinement modes are:

- `automsk=no`: retain spherical reconstruction/reference support
- `automsk=density`: use the conservative density/Otsu envelope
- `automsk=nu`: for matching, prefer the NU-evidence envelope and use the density
  envelope whenever the NU artifact is absent, incompatible, empty, or has an
  invalid evidence null
- `automsk=order`: multiply the current density envelope by the soft envelope
  of the ordered density derived from NU evidence, for the matching references

`automsk=nu|order` requires `filt_mode=nonuniform|nonuniform_lpset` in public and
internal commands. A particle final solves `nu` and `order` on the density
route with `filt_mode=none` ([final_delivery_policy.md](final_delivery_policy.md)).
`automsk=tight` remains available to standalone density-mask utilities; the
refinement programs do not offer it, and parameter validation rejects it
together with NU filtering.

The density envelope is made from the even/odd average low-pass filtered at
`envmsklp`, followed by non-tight Otsu segmentation, largest-component
selection, at least `binwidth` dilation, and an `edge` cosine skirt. Its
dilation has the shared physical minimum `ENVMSKWIDTH_A_MIN` (7.5 A).

The NU-evidence envelope is derived from cross-half NU evidence at `amsklp`
and thresholded with `nu_msk_sig`. It remains state-local and may shrink or
grow on each regeneration.

## Lag and fallback

Early consumers in iteration N use `nu_envmask3D_stateNN.mrc` written by
iteration N-1. This intentional one-iteration lag applies to the matcher's
reference fallback. Iterative PCG uses the density envelope. The current NU filtering pass
derives a new evidence envelope and applies it immediately to the current
`_nu_filt` references before publishing it for the following iteration. If
generation does not produce a usable mask (empty evidence field, no
component kept, or an invalid null), the density envelope is used for the
current products and the stale NU artifact is removed, so a missing,
empty or incompatible artifact can never reactivate an old mask.

For `automsk=order`, the current NU state filter selects an ordered fraction
on the dense set, the density envelope's undilated core within the observed NU
domain. It uses the smallest one-percent increment with a positive evidence
threshold whose voxels at or above the threshold, less the small components the
envelope drops, keep at least 95% of the dense set's fine cross-half signal:
the product of the two composed halves, each after the coarsest candidate's
low-pass (20 A) has been subtracted from it, summed over the dense set. A
micelle is as dense as the protein but carries
little signal in that band, so it does not hold the mask. The criterion reads
no NU label and no FSC resolution, and it selects the same fraction on a
downscaled stage box and at native sampling (maintainer, 2026-12-07; it
replaces a guard on each NU label level of a core defined from FSC=0.5, which
on small membrane proteins protected the shell of micelle around the protein
and changed with the box). Those voxels are the ordered set; the
NU-evidence envelope's morphology closes it (components of at least a tenth of
the largest, holes filled, `NU_ENVMASK_GROW_A` growth, `NU_ENVMASK_EDGE_A`
cosine edge, lengths in Angstrom converted at the filtered pair's sampling, so
a downscaled stage gets the same envelope in Angstrom), and the result is
multiplied by the density envelope: zero outside the ordered density, never
larger than the density envelope. The density envelope's skirt sets the
background level before that product is applied to the current `_nu_filt`
pair. If the dense set has fewer than 1000 voxels, nonpositive fine cross-half
signal, or no qualifying fraction, the references take the density envelope and
a stale `order_envmask3D_stateNN.mrc` is removed.
In the order-mask log, the removed share of the density signal is unavailable
when the dense set has no positive cross-half signal from which to form a ratio.
While NU references are not yet assembled, the matcher multiplies its
references by the lagged order mask after subtracting the density envelope's
skirt median, and falls back to the density envelope when either artifact is
absent; like the density and NU fallbacks, it uses an artifact that exists and
rescales it to the current box. A particle final builds no order mask: its
support is the mask of [final_delivery_policy.md](final_delivery_policy.md).

In every mode the solvent region is the density envelope, built from the
current base pair (maintainer, 2026-11-21). Under `automsk=order` the quantile
and the fine-signal guard use the observed dense set alone, so the exact zero/zero
voxels a density-constrained PCG pair carries outside its support never enter
them, and the evidence margin enters only through ranks, so the global noise
normalisation cancels. Iteration FSC uses prior-free PCG halves solved on the soft sphere at `msk_crop`.

When no usable lagged NU mask exists, `automsk=nu` uses the conservative
density envelope. A PCG base solve with neither a NU artifact nor a prior
reference bootstraps on the sphere; its current base pair then supplies the
density fallback for the regularized replay. Invalid current evidence removes
the stale NU artifact and uses density for current NU products.

`automsk=nu` is an opt-in for particles whose NU-evidence envelope is
tighter than the density envelope and honest -- soluble particles without
ordered solvent or detergent. It is not a default and must not become one
without this record: the evidence envelope excludes density that the
particle images contain whenever that density is not reproducible between
halves at the evidence candidates -- a detergent micelle is the standard
case -- and a reference that no longer explains the micelle loses pose
discrimination under the euclid objective (PfCRT collapse, 2026-09-02;
`pcg_priors_history.md`). That is why the evidence envelope was demoted to a
diagnostic on 2026-09-13 and the conservative density envelope, which
retains every density present at `envmsklp`, became the reference mask of
`automsk=density`.

## Reconstruction and reference use

During refinement, the conservative density envelope is installed as support for both
the base and regularized solves under `automsk=density|nu|order`. It
is made from the previous iteration's prior-free pair, never from a reference
a prior shaped (`reconstruct3D_policy.md`, section 3).
The mask therefore constrains the estimator and is not applied again to the
diagnostic half maps. Iterative PCG keeps density support because the evidence null of a constrained base pair is
designated on the density envelope's dilation ring at full support weight,
which lies outside an evidence envelope, so a NU-supported solve empties its
own null, invalidates the next envelope and falls back to a density envelope
derived from a map that is zero outside the NU support -- an oscillating
support with no way back for density the evidence excluded. With `automsk=no`,
an explicit `mskfile` replaces the sphere for focused reconstruction and is
reported as `explicit` support. Reconstruction rejects an explicit mask combined
with an active automask mode.

Matching references always receive the broad spherical soft mask first. The
automatic envelope is then applied after filtering:

- NU assembly applies the current selected envelope to `_nu_filt` even/odd
  products before they are used for reprojection
- matcher-owned non-NU filtering applies the density envelope for
  `automsk=density`
- if NU products have not yet been assembled, `automsk=nu` reference fallback
  prefers the lagged NU artifact and then the density artifact

The NU objective domain itself always remains the spherical `mskdiam` support;
neither automatic envelope replaces that domain.

## FSC

Every particle refinement iteration measures radial FSC and cFAR directly from even and odd
PCG solutions on the `mskdiam` sphere at the working grid. Both halves start at zero and receive
the ordinary base-solve budget. The FFT sees one soft output window per half. All FSC consumers
use this curve, including the ML prior, NU bank, matching, plots and stage resolution limits.

A spherical base pair provides the measurement directly. With a density or explicit solve window,
the master solves the same accumulated observations on the sphere, restores the map support
and cold-solves the reference pair. This includes fractional weights, trailing sums and frozen
add-on contributions. Resolution reports identify the measurement as `support=sphere`.
The volume support sidecar identifies the window used for the shipped map.

Startup and continuation check the state, grid, sphere and binary FSC digest before reuse.
A required curve with missing or incompatible provenance is reconstructed from particles.
A reconstruction that only regenerates the FSC supplies no NU handoff. The matcher can use
the saved raw references and the spherical curve until assembly produces new NU references.
A particle final's curve is the phase-randomization-corrected FSC of its full-box pair
([final_delivery_policy.md](final_delivery_policy.md)).

## NU evidence validity

A spherical base pair estimates the evidence null robustly over the observed
support and requires solvent to remain the majority. A support-constrained PCG
pair uses the density envelope's dilation ring, at full support weight, as
its Euclidean null shell -- which is why the solve support must be the
density envelope in every mode. An empty or insufficient null makes the NU
mask invalid and selects the density fallback.

## Artifacts and compatibility

- `automask3D_stateNN.mrc`: conservative density envelope and fallback
- `nu_envmask3D_stateNN.mrc`: NU-evidence envelope, kept only under `automsk=nu` when valid (removed under
  `density` and `order`, where it is not applied)
- `order_envmask3D_stateNN.mrc`: order mask (density envelope times the ordered-density envelope), `automsk=order`
- `*_support.txt` records the support kind installed by PCG.

A state mask is compatible only when all three dimensions match the current
cropped box and its sampling matches `smpd_crop`. Dimension-only checks are not
sufficient across stage-dependent recropping or rescaling.

The final reconstruction takes all of its mask settings (`automsk`, the NU
`filt_mode`, `nu_msk_sig`, `amsklp`) from the command line of the refinement it
continues from, never from the calling workflow's parameters (maintainer,
2026-11-21): under `solve3D` that is the last stage's, so a run that ends before
the stage at which the requested mask starts ships on spherical support. What a
particle final does with them, its mask, half-maps, corrected FSC, record and
displays, is [final_delivery_policy.md](final_delivery_policy.md); for a state
sweep, the parent state's record is `rec_final_state01_fsc.tsv` in the child
directory named in `refine3D_state_sweep.txt`.

## Validation criteria (`automsk=nu`, 2026-09-17; `density` and `order` 2026-11-21)

- UI and parameter parsing expose `no|density|nu|order` for the 3D refinement
  programs and their internal reconstruction/assembly commands only;
  `automsk=nu|order` with a non-NU `filt_mode` is rejected.
- Iterative PCG uses density support in all three automask modes; a particle
  final solves on its mask ([final_delivery_policy.md](final_delivery_policy.md)).
- Resolution text and logs state the method actually used (`FSC MODE`).
- Current NU products carry the current valid NU-evidence envelope,
  otherwise the density fallback; the choice is logged per state.
- Shared and distributed PCG paths preserve identical policy.
- The mode is opt-in; the PfCRT collapse record above is the reason.
