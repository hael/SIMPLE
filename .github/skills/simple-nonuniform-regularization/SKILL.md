---
name: simple-nonuniform-regularization
description: Use when working on SIMPLE's nonuniform filtering and volume-domain regularization path, including filt_mode=nonuniform or nonuniform_lpset, simple_nu_filter and simple_nu_state_filter, spherical NU support, _nu_filt/_nu_locres outputs, the NU matching low-pass handoff, ML-regularized auxiliary member coupling, or NU postprocessing in volume assembly (the PCG master).
---

# SIMPLE Nonuniform Regularization

Use this skill for SIMPLE's nonuniform volume regularization/filtering path.
Treat it as a volume-domain postprocessing feature: particle search and matchers
consume filtered references, but volume assembly (the PCG master, through
`nonuniform_filter_state` in `simple_nu_state_filter`) owns generation of the nonuniform even/odd and merged
reference volumes.

## Quick Start

1. Start with the public policy and code map in
   [references/nonuniform-regularization-map.md](./references/nonuniform-regularization-map.md).
2. Identify which layer the task touches:
   - User option and staging policy: `filt_mode`,
     `src/main/params`, `simple_solve3D_controller`.
   - Assembly orchestration: the PCG master in `simple_rec3D_exec.f90`
     (run by the `refine3D` master on its own builder through
     `assemble_refine3D_rec`; project handoff `filter_rec_nonuniform_maps`), and the shared per-state
     `nonuniform_filter_state` in `src/main/volume/simple_nu_state_filter.f90`.
   - Mask artifact compatibility: `simple_vol_pproc_policy.f90`.
   - Spherical NU support: `src/main/nu_filt/simple_nu_filter_bank.f90`.
   - Numerical filter implementation: `src/main/nu_filt/simple_nu_filter.f90`.
   - Reference consumption by matchers: `simple_matcher_refvol_utils.f90`.
3. Preserve the execution point: nonuniform filtering runs after the state's
   half maps are restored (trailing blend applied when active), the FSC is
   computed, and the base volumes are written. Low-resolution even/odd
   insertion is matcher-side reference preparation and never feeds NU filtering.
4. Keep the filtered outputs as derived products. The base state volumes remain
   the primary reconstruction artifacts; `_nu_filt` files are filtered
   references and `_nu_locres` files are diagnostics.

## Working Rules

- Do not move nonuniform filtering into matcher/search code. Matchers may prefer
  NU references when available, but volume assembly generates them.
- Keep spherical support as an invariant of `setup_nu_dmats`: it accepts
  `mskdiam` in Angstrom and constructs the logical sphere internally. Do not
  reintroduce caller-supplied automasks or arbitrary logical support.
- Active automasking uses density support for iterative PCG. A particle final runs no NU filter in
  its working solve and solves on its own mask (`doc/policies/3D/final_delivery_policy.md`). Calculate FSC from
  the prior-free base halves. Use the selected density, NU or order envelope
  for matching references. Check reused masks with `state_mask_is_compatible`.
- Preserve parity across execution modes by changing the shared
  `nonuniform_filter_state`, not one caller.
- For assembly of matching references, the filter sequence is
  `setup_nu_dmats`, `optimize_nu_cutoff_finds`,
  `nu_filter_vols(vol_even_nu, vol_odd_nu, vol_src_even, vol_src_odd)`, and
  `cleanup_nu_filter`, which releases the module-level allocatables. The
  NU display recipe in `postprocess` applies the labels to the weighted half-map average
  with `nu_filter_vol` before cleanup.
- Keep the source pair alive and unchanged from `setup_nu_dmats` to
  `nu_filter_vols`: the composition filters it again per label. The setup pair is also the composition source.
- When `ml_reg=yes`, use the `_unfil` even/odd pair as the base nonuniform
  input and offer the ML-regularized pair as the auxiliary member. It is
  appended as the last label, sharing the finest retained rung's Potts
  coordinate, once its FSC=0.143 resolution is at or beyond that rung; it never
  replaces a rung. The last label is the finest member and the matching handoff.
- Keep `filt_mode=nonuniform` distinct from `filt_mode=uniform` and
  `filt_mode=fsc`. Plain nonuniform mode does not set `l_lpset`; it generates
  local voxelwise-filtered references in assembly.
- Treat `filt_mode=nonuniform_lpset` as NU filtering plus LP-set matching
  topology and selected-LP handoff; do not collapse it into plain `nonuniform`.

## Common Tasks

### Explain the approach

Describe it as local selection among candidate filtered even/odd pairs:

- build a low-pass candidate bank from the unfiltered even/odd pair
- construct spherical objective support from `mskdiam`
- optionally append the auxiliary pair as the last (finest) bank member
- filter each candidate pair and score it at once with mask-packed voxelwise
  objective costs: the squared cross-half prediction error at one global
  noise level (no local noise estimate; the level never changes a voxel's
  winner)
- smooth each candidate objective inside spherical support
- choose the label per voxel coarse to fine, like for like (both costs
  smoothed at the finer candidate's radius)
- apply ordered-label Potts smoothing, which only coarsens
- synthesize filtered even/odd outputs by filtering the source pair again per
  label, then the merged `_nu_filt` volume and the `_nu_locres` diagnostic map

### Modify support or automask behavior

Read:

- `doc/policies/NU/nonuniform_filtering_policy.md`
- `doc/policies/3D/automasking_policy.md`
- `src/main/volume/simple_vol_pproc_policy.f90` (`state_mask_is_compatible`)
- `src/main/volume/simple_nu_state_filter.f90`
- `src/main/strategies/parallelization/simple_rec3D_exec.f90`

For NU support changes, preserve the spherical-only `setup_nu_dmats` API unless
an explicit policy change includes a statistically valid null estimator and a
memory plan. For automask consumers, keep compatibility checks on dimensions
and sampling distance and preserve state-specific naming:
`automask3D_stateNN.mrc`.

### Modify filter optimization or performance

Read:

- `src/main/nu_filt/simple_nu_filter.f90`
- `src/main/nu_filt/simple_nu_filter_*.f90`
- `src/main/nu_filt/simple_nu_filter_tester.f90` (sub-suite `nonuniform
  filtering` of `unit_reconstruction`) and `simple_exec prg=nu_filt3D` on a
  refined map
- the implementation notes in [references/nonuniform-regularization-map.md](./references/nonuniform-regularization-map.md)

Watch for mask-packed arrays, temporary full-volume buffers, and OpenMP loop
shape. Candidate pairs are never stored: the setup scores each right after
filtering it and the composition filters the source pair again. The level loop
reuses the setup's `dmats_mask` and `norms_mask`, the Potts sweeps walk packed
per-colour voxel lists, and the tent smoothing skips zero lines and is held bit
for bit to a reference by its unit test. Read the filter's split in the
`REC_ASSEMBLE` bench report (filtering, objective, optimisation with level
smoothings and Potts sweeps, composition) before and after.

### Modify matcher consumption of filtered references

Inspect `src/main/strategies/search/simple_matcher_refvol_utils.f90`.

The intended behavior is:

- in plain `nonuniform`, try `_nu_filt` even/odd files first
- in `nonuniform_lpset` with LP-set matching, prefer the merged `_nu_filt`
  registration reference
- fall back to regular references before the first assembly has generated
  filtered products
- avoid applying another normal low-pass filter when `l_nonuniform_mode` is active
  and the `_nu_filt` references exist; the raw half-map fallback gets the
  FSC-optimal filter

### Change the order reference mask

`automsk=order` derives a guarded envelope of the ordered density from current
NU evidence on the observed density core (morphology lengths in Angstrom, so a
downscaled stage gets the same envelope). The guard keeps 95% of that core's cross-half signal
finer than the coarsest candidate and reads no NU label or FSC resolution, so the selected
fraction is the same at a stage box and at native sampling. The density envelope supplies the background median
and iterative PCG support. FSC comes from the base halves. Test the array-level `order_mask` suite and a refinement
run. `nu_filt3D automsk=order` is the offline path.

## Language To Prefer

- "volume-domain nonuniform filtering"
- "local low-pass candidate selection"
- "spherical NU support"
- "independent automask lifecycle"
- "derived `_nu_filt` reference products"
- "derived `_nu_locres` diagnostic products"
- "assembly-owned postprocessing"
- "auxiliary member (the ML-regularized pair), appended as the last label"

Avoid:

- describing nonuniform filtering as a particle-domain regularizer
- conflating `filt_mode=nonuniform` with FSC or uniform low-pass filtering
- implying density automasks define the NU objective domain
- using the NU-evidence envelope as NU objective support or as iterative PCG support
- implying `_nu_filt` volumes replace the base reconstruction outputs
