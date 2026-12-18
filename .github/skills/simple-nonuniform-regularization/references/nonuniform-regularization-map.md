# Nonuniform Regularization Map

## Public Policy

The user-facing selector is `filt_mode`:

- `none`
- `uniform`
- `fsc`
- `nonuniform`
- `nonuniform_lpset`

`filt_mode=nonuniform` activates NU-filtered volume products while preserving
ordinary half-map matching unless another policy changes the bandwidth.
`filt_mode=nonuniform_lpset` activates the same NU products and promotes the
selected NU bandwidth into LP-set matching with merged registration-reference
topology. The public policy is documented in
`AI_notes/policies/NU/nonuniform_filtering_policy.md`.

`src/main/params/simple_parameters.f90` declares the value and
`simple_parameters_phases.f90` derives `l_nonuniform` and
`l_nonuniform_lpset`. Unlike `uniform` and `fsc`, plain `nonuniform` does not
set `l_lpauto`/`l_lpset`; filtering is handled when Cartesian state volumes are
assembled. `automsk=tight` is rejected with NU filtering. 2D workflows reject NU modes.

For staged `solve3D`, `simple_solve3D_controller.f90`
(`set_refine3D_filtering_policy`) enables NU filtering from `NU_FILTER_STAGE`
(or `nu_stage`), promotes staged `nonuniform` to `nonuniform_lpset` (solve3D
has no gold-standard stage), and does not enable NU on the class-average route.

## Execution Path

Owners:

- the PCG master (`rec3D_master_exec` in
  `src/main/strategies/parallelization/simple_rec3D_exec.f90`), on the
  caller's `(params, build)` (the `refine3D` master through
  `assemble_refine3D_rec`); its project handoff is `filter_rec_nonuniform_maps`
  in the same module
- `nonuniform_filter_state` in `src/main/volume/simple_nu_state_filter.f90`:
  the per-state NU competition

High-level order for each state in the PCG master:

1. Reduce the parts' raw even/odd sums (trailing blend when active) and solve
   the base pair.
2. Write the base pair (also as `_unfil`), the FSC and resolution diagnostics
   of the base pair; with `ml_reg=yes` solve the regularized pair (the
   auxiliary NU member).
3. Write the shipped halves, the merged state volume and its support sidecar;
   under `automsk=density` or `nu` also the density window of the reference solve as
   `automask3D_stateNN.mrc` (the PCG master, not the NU state filter).
4. `nonuniform_filter_state`:
   - `setup_nu_dmats` on the base pair with `mskdiam` and `fsc_res=res0143`,
     the ML pair offered as the auxiliary member
   - `optimize_nu_cutoff_finds` over the sphere
   - under `automsk=density`, taper the winning bank coordinates with the density window; under `nu`, use the saved evidence envelope
   - `nu_filter_vols` on the base pair, then kill the base
     pair
   - write `_nu_filt` even, odd, merged and `_nu_locres`, unmasked
   - record the handoff (`get_nu_filter_bank_finest_lp`) and `cleanup_nu_filter`
5. `update_project_nu_alignment_lowpass`: the finest valid handoff over the
   populated states becomes the particles' `lp` and `lp_est`.

A particle final skips steps 4 and 5 (`filt_mode=none`), deletes the last
iteration's NU products and takes the corrected FSC of its full-box pair
(`AI_notes/policies/3D/final_delivery_policy.md`).

## Support and Automask Policy

NU support is not configurable. `setup_nu_dmats` accepts `mskdiam` in
Angstrom and constructs spherical support internally. Callers cannot supply a
density automask or arbitrary logical envelope.

Mask artifact compatibility is
`state_mask_is_compatible(mskfile_state, box, smpd, exists, compatible)` in
`src/main/volume/simple_vol_pproc_policy.f90`: all three dimensions match the
box and the sampling distance matches within tolerance. It protects reused
mask artifacts (the lag-one masks of volume assembly, postprocess, the solve3D final reconstruction), not NU
support.

Artifacts:

- `automask3D_stateNN.mrc` records the density window of the PCG reference solve.
- `nu_envmask3D_stateNN.mrc` records the soft envelope used for the cutoff taper.

## Numerical Filter Module

Implementation owner:

- `src/main/nu_filt/simple_nu_filter.f90`
- `src/main/nu_filt/simple_nu_filter_*.f90` (working state in
  `simple_nu_filter_vars.f90`)

Required lifecycle:

```fortran
call setup_nu_dmats(vol_even, vol_odd, mskdiam, aux_resolutions, aux_even, aux_odd, fsc_res=res0143)
call optimize_nu_cutoff_finds()
if( params%automsk == 'density' .or. params%automsk == 'nu' ) &
    call prepare_nu_reference_envelope(params, vol_even, vol_odd, mask_name, density_window)
call nu_filter_vols(vol_even_nu, vol_odd_nu, vol_src_even, vol_src_odd)
call cleanup_nu_filter()
```

Static low-pass ladder (`lowpass_limits`):

- `20., 15., 12., 10., 8., 6., 5., 4.` Angstrom

Given `fsc_res` the ladder keeps the rungs at or coarser than
`fsc_res/NU_BANK_FSC_HEADROOM` (1.5), at least two; without it (`nu_filt3D`)
it is uncapped. There is no high-resolution extension.

## Candidate Selection Model

`setup_nu_dmats`:

- validates input even/odd dimensions and sampling
- validates positive `mskdiam` and constructs nonempty spherical support
- builds Butterworth filters for the retained bank
- appends the auxiliary pair as the last label when its resolution is at or
  beyond the finest retained rung (a stashed copy), else leaves it out
- estimates one global noise level `sigma_0` (`image%nu_objective_noise_scale`:
  Gaussian-scaled MAD of the raw even-odd difference over the observed
  support, exact zero/zero voxels excluded)
- filters each candidate pair from the transforms of the edge-tapered halves
  and computes its cost at once: the squared cross-half prediction error
  `((E - O_c)^2 + (E_c - O)^2) / (2 sigma_0^2)` (`image%nu_objective`); the
  auxiliary cost comes from the pair itself; no candidate volume is kept
- stores the raw costs (`raw_dmats_mask`), the costs smoothed at each
  candidate's own radius (`dmats_mask`) and the smoothing norm of that radius
  (`norms_mask`), all mask-packed

`optimize_nu_cutoff_finds`:

- selects coarse to fine: at each level the incumbent and the candidate are
  smoothed at the candidate's radius from the raw costs, and the candidate
  wins only with a strictly lower cost; the candidate's own column and norm
  are the setup's
- runs ordered-label Potts smoothing, which never moves a voxel finer than the
  label it entered with, except for degenerate exits such as a single label or
  numerical-zero prior strength
- stores the winning cutoff labels in `filtmap`

The ordered-label prior uses ladder coordinates; the auxiliary label shares
the finest rung's coordinate. Adjacent coordinate steps are tolerated; larger
jumps are penalized with a linear-quadratic hinge.

`nu_filter_vols`:

- releases the unary bank
- seeds each half with its coarsest filtered volume, then uses the winning label or, under
  `automsk=density` or `nu`, interpolates neighbouring candidates at the tapered bank coordinate
- uses each half's own stashed ML volume for the auxiliary member when admitted

The selected labels stay available until `cleanup_nu_filter`.

## ML-Regularized Coupling

When `params%l_ml_reg` is true (`nu_aux_member`), volume assembly uses:

- base input: the `_unfil` even/odd pair
- auxiliary member: the ML-regularized even/odd pair, at the state's
  FSC=0.143 resolution

The auxiliary pair joins the bank beside the finest retained rung once its
resolution is at or beyond it, and competes voxel by voxel under the same
unary, smoothing and prior. It never replaces a rung.

## Outputs and Consumers

Output suffixes:

- `NUFILT_SUFFIX = '_nu_filt'`
- `NULOCRES_SUFFIX = '_nu_locres'`

For each state, `nonuniform_filter_state` writes:

- `vol_state_even_nu_filt.mrc`
- `vol_state_odd_nu_filt.mrc`
- `vol_state_nu_filt.mrc`
- `vol_state_nu_locres.mrc`

Names are built via `add2fbody(..., MRC_EXT, NUFILT_SUFFIX)` and
`NULOCRES_SUFFIX`.

Matcher reference loading is in:

- `src/main/strategies/search/simple_matcher_refvol_utils.f90`

Plain `nonuniform` tries `_nu_filt` even/odd references first, then falls back
to regular even/odd files. `nonuniform_lpset` with active LP-set matching uses
merged registration-reference topology and prefers the merged `_nu_filt`
product. Fallback matters before the first assembled nonuniform products exist.

## Tests and Manual Checks

The unit tests are `src/main/nu_filt/simple_nu_filter_tester.f90`, the
sub-suite `nonuniform filtering` of `unit_reconstruction`: the objective's
closed form, the noise level, the ranking's independence of that level, the
label field on a two-resolution phantom, the per-label composition, the
auxiliary member's admission and voxels, the tent smoothing against a column-by-column reference
bit for bit, and the label field repeated at every processor. Run the filter
end to end with `simple_exec prg=nu_filt3D` on a refined half-map pair.

For code changes, consider:

- `simple_exec prg=nu_filt3D` before and after the change on the same maps
- the `REC_ASSEMBLE` bench report's NU split before and after
- checking nonuniform mode still falls back to regular references before
  `_nu_filt` files exist
- checking multi-state automask naming and compatibility
- checking `ml_reg=yes` auxiliary admission (`NU AUX MEMBER`) and
  the handoff line (`NU HANDOFF`)

## Current Limitations

- The module uses module-level state: one filter sequence per process at a time is the rule.
- Read the cutoff field before cleanup with `get_nu_local_resolution_map`,
  or write it with `write_nu_local_resolution_map`. Assembly writes
  `_nu_locres` for the reference pair. No display has a cutoff field: the
  displays are classical (`_pproc`).
