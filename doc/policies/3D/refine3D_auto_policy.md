# Refine3D Auto Policy

This document records the current policy for `refine3D_auto`. It describes the
automated wrapper around base `refine3D`; the base iteration contracts remain
in [refine3D_policy.md](refine3D_policy.md).

## 1. Scope

`refine3D_auto` is a single-state automated refinement workflow. It chooses
conservative defaults, prepares a starting reference when needed, runs base
`refine3D`, and then reconstructs a final all-particle map.

It is not a separate matcher implementation. Once startup material is ready,
the refinement iterations are delegated to `commander_refine3D`.

## 2. Defaults

`refine3D_auto` sets hard workflow defaults:

- `balance=none`
- `trail_rec=yes`
- `refine=prob_neigh` (derived from `pose_cont`, section 7; `refine` itself is
  rejected on the command line)
- `ml_reg=yes`
- `overlap=0.99`
- `nstates=1`
- `objfun=euclid`
- `lplim_crit=0.143`
- `incrreslim=no`

NU volume filtering is independent of `incrreslim`. Since 2026-09-18 there
is one NU competition for every workflow: the static ladder `[20,15,12,10,8,6,5,4]` A capped at `fsc/1.5` of the base pair, with the ML-regularized pair as one more member beside the finest rung, competing with it at zero prior cost once its FSC=0.143 is at or beyond that rung (`ml_reg=yes`; 2026-09-19), and the finest member of the bank as the matching handoff -- the ed36eb4c solve3D machinery, the only NU mechanism since 2026-09-18 ([nonuniform filtering policy](../NU/nonuniform_filtering_policy.md) sections 8, 10, 12). The
`nu_refine=yes` shell walk that refine3D_auto used until 2026-09-16, and
the generated dense ladder that replaced it until 2026-09-18, are gone.
Bootstrap NU filtering never uses the generic parsed
startup `lp` as a volume-filter ceiling because it is not evidence about
the resolution of supplied half maps.

It also supplies overridable defaults when the user has not provided them:

- `mkdir=yes`
- `center=no`
- `combine_eo=no`
- `prob_inpl=yes`
- `nsample=25000`
- `autoscale=yes`
- `rec_backend=pcg` (set by the commander, as for `refine3D_local`: automasking
  is supported sensibly only where the density envelope is the solve support)
- `filt_mode=nonuniform`
- `automsk=density`
- `envfsc=yes`
- `keepvol=no`
- `regpass=yes`, `regpass_fsc=0.143` (section 5), with an external `vol1`

On a native project (no `vol1`; 2026-11-16) the stored poses and the centring
state the workflow before left (solve3D) are trusted, as in `refine3D_local`:
the defaults become `regpass=no`, `shift_sigma=3` A and `keep_centring=yes`,
so the first iteration keeps the particles' shift-prior widths instead of
sending every sampled particle through the 30 A disk of a fresh start. The
search stays `prob_neigh_mode=state`. Each remains overridable; `regpass=yes`
restores the global registration pass of section 5.

The default `envfsc=yes` is guarded, so an explicit user value remains
authoritative -- except that active automasking (`yes` or `nu`) implies
`envfsc=yes`, so with the default `automsk=density` envfsc cannot be switched off.
It generates a density/Otsu envelope from the current merged half maps,
low-pass filtered at `envmsklp` and dilated by at least `ENVMSKWIDTH_A_MIN`
(7.5 A). Gridding applies phase-randomized FSC correction with density for
`automsk=density`; `automsk=nu` prefers the lagged NU mask and falls back to
density. On PCG the selected mask supports both the base and regularized
solves, and FSC is reported without post-hoc correction or phase randomization
(the `>>> FSC MODE` line says which). `envmsklp`
defaults to `ENVMSKLP_DEFAULT` (20 A), while `amsklp` remains the separate
NU-evidence smoothing scale. On PCG its null is designated on the density
envelope's dilation ring rather than estimated from the constrained pair.

With `automsk=density`, the conservative density envelope is the support of the
signal model (policy 2026-09-13). Outside it there is no signal to filter --
unreconstructed under the PCG support projection, solvent on gridding -- so
the filter field takes the coarsest bank candidate there, fixed before
adaptive candidates are challenged, and the `_nu_filt` matching references
are multiplied by the envelope after filtering. The NU evidence envelope
(`nu_envmask3D_stateNN.mrc`) is derived from the static candidate bank at the
start of the same evidence pass. Under `automsk=nu` it becomes the current
filter-field/reference envelope and the next iteration's lagged PCG/FSC mask;
density is the fallback while it is unavailable or invalid. There is no
separate `envref` control.

`filt_mode` may be overridden to a non-NU mode with `automsk=density` kept
(2026-09-14): the density envelope then reaches the references through the
matcher instead of the `_nu_filt` products, and the matching low-pass comes
from the FSC at `lplim_crit` instead of the NU handoff. Note that with
`ml_reg=yes` and a non-NU mode the references are the shipped ML-regularized
pair, unfiltered by the matcher.

## 3. Starting Reference

Explicit `vol1` takes precedence. If `vol1` is absent, `refine3D_auto` may use
the project `os_out` state-1 `vol` entry when the file exists and its native
box and sampling match the current run.

`refine3D_auto` always runs a `reconstruct3D` startup pass, after seeding
sigmas from the particle power spectra (`calc_pspec`), and uses its
`vol_state01.mrc` as the initial reference. A starting volume, when available,
enters that pass only as its `vol1` (the lag-one reference).

With `sigma2_anneal=yes` (the default) refine3D_auto and refine3D_local score
against the log-smoothed spectra the refinement starts from and reach
model-based noise by `minits`; convergence cannot end the run earlier
(`doc/policies/3D/refine3D_policy.md`, section 5.1).

For an explicit external `vol1`, `ref_pose_init=cc` selects the shared
external-reference transition. Before its fixed-reference CC pass, the service
runs the normal native-grid particle-image sigma2 bootstrap. In the initialized
cohort, the CC pass then replaces active matching shells with
reference-conditioned residuals and consolidates the resulting spectra for the
first Euclidean iteration.
Particles outside the capped cohort retain image-bootstrap records until they
are updated by refinement. `ref_pose_init=none` trusts the supplied reference
and does not invoke this wrapper-owned transition.

With NU filtering active, the startup pass generates fresh `_nu_filt`
bootstrap references and the matching-lp handoff before the first matcher
pass, from the same static ladder as every later iteration (the auxiliary
member requires `ml_reg=yes`).

Under `rec_backend=pcg` the startup reconstruction runs the same NU
competition inside the PCG master and produces the same `_nu_filt` bootstrap
references and matching-lp handoff as gridding (policy 2026-09-06). The
initial volume (external `vol1` or the compatible project volume) is passed
to it as `vol1` (2026-09-11), so its PCG base pair is envelope-constrained
from the start instead of bootstrapping on the sphere.

## 4. Autoscaling and Sampling

With `autoscale=yes`, native boxes larger than the minimum box are downscaled
toward the default target sampling of 1.3 A. Smaller boxes or `autoscale=no`
run at native sampling.

The translation search limit is derived from the active cropped sampling and
clamped to a practical range.

The workflow samples up to `nsample` active particles per iteration. If active
particles do not exceed `nsample`, update fraction is disabled and each
iteration is a full update. Otherwise `update_frac` is set to
`nsample / active_particles`.

Automatic iteration planning targets roughly four updates per active particle,
caps the run length, and enforces a minimum of three iterations unless the user
explicitly supplied `maxits` (or a larger `minits`). The minimum was ten until
2026-09-11; on PfCRT the forced iterations degraded an already converged map
(cFAR 0.78 to 0.62, FSC=0.5 4.14 to 4.31 A over iterations 1-10). Once the
overlap criterion (0.99) is met and the main run has completed three
iterations, the run stops.

## 5. Registration Pass, Refinement and Final Reconstruction

After startup, with `regpass=yes` (the default with an external `vol1`), `refine3D_auto` runs one
global registration pass (2026-09-16): a single `refine3D` iteration with
`refine=greedy` (exhaustive argmax over `nspace=5000` directions with the
incumbent's direction among them, so a particle moves only when a better
pose exists under the current objective; `prob` until 2026-09-17, whose
sampled assignment re-basins particles at random wherever the probability
table is flat), every active particle regardless of the sampling policy, matched against the masked startup references and
band-limited at the resolution where the startup pair's FSC falls below
`regpass_fsc` (default 0.143). The rationale: previous poses are a fixed point
of the previous objective at the full band; the solvent-mask constraint on
the references is a new objective, and a neighbourhood search at the full
band cannot leave the old basins (aldolase run 16: 0.998 orientation overlap
in iteration 1 and no motion after). Previous poses therefore only produce
the startup reference; the pass gives every particle a global search under
the constraint at a band where the reference is trustworthy. The band is
imposed with `lpstop`, never `lp`: an explicit `lp` sets `l_lpset`, which in
every non-NU `filt_mode` matches both halves against the merged reference
and would silently break gold standard. A user `lpstop` caps the pass as
well (the coarser of the two applies) and is restored for the main run. The
pass is skipped, logged, when no startup FSC exists or it never reaches
`regpass_fsc`. It logs `REGISTRATION PASS REASSIGNED`: the fraction of
directions that moved by more than the orientational basin width at the
pass band (`res / (mskdiam/2)`), by more than twice it, and the fraction of
shifts that moved by more than one pixel -- the number that says whether
re-basining happened. The main run then continues from the pass output as
iteration 2. The pass runs at the WORKING band, the startup pair's
FSC=0.143 resolution (`regpass_fsc=0.143`, 2026-09-17; 0.8 until then):
the global search is the point of the pass, and the coarse band was an
assumption that orientations are discriminable at low resolution. That
holds for a large soluble particle (bgal, D2: 1.7% of directions
reassigned at 7.6 A) and fails for a membrane protein, whose
low-resolution band is dominated by the micelle: on PfCRT the FSC=0.8
band of the startup pair, 8.9 A, moved 33% of the directions beyond the
basin width (17% beyond twice it) away from a good solve3D
registration, and the four-iteration budget recovered only to 4.31/6.61 A
where the July run, which had no pass, reached 3.61/4.03 A from the same
poses. At the working band the pass confirms a good registration and
re-basins only the misregistered particles, at the cost of an exhaustive
search over 5000 directions at the full band. `regpass_fsc`
is the knob for testing other bands.

The main run is base `refine3D` with:

- `prg=refine3D`
- `refine=prob_neigh`, `nspace=20000`, `nspace_sub=500` unless given
- trailing reconstruction weighted from realized sampled-update bookkeeping
- the planned `maxits`, counted from iteration 2 after a registration pass
- the selected starting `vol1` (the pass output when the pass ran)

After refinement, it runs a final `reconstruct3D` pass from all particle
images. Final reconstruction sets `postprocess=yes` and
turns `filt_mode` back to `none` when the refinement used NU filtering
(kept under `automsk=nu`, which is valid only in an NU mode).
`automsk` is inherited (2026-09-09): on PCG the shipped map is estimated on
the same density-envelope support as every refinement iteration, with the
same implied `envfsc=yes` and the same reported `>>> FSC MODE`, rather than
falling back to the sphere for the map that matters most. The PCG support
is derived from a reference volume (`build_pcg_state_support`), so the
final `reconstruct3D` receives `bootstrap_rec3D`'s own gridding bootstrap
map as `vol<state>` (2026-09-11); without it the base pair bootstrapped on
the sphere and the resolution doc reported the gridding wording, "density
envelope applied post hoc ... phase-randomized correction", for a PCG map
(bgal). The base pair and the reported FSC are now envelope-constrained.

Final-map postprocessing is classical global FSC/B-factor postprocessing. NU
filtering is a refinement-reference feature, not a separate final-map
postprocess path.

## 6. Output Policy

The final reconstruction writes ordinary reconstruct3D products and then
`write_final_rec_outputs` records the final map products using the requested
resolution target.

Each `refine3D_auto` refinement is single-state. With `state=X` it refines state X
of a multi-state project on a work project. Without `state=`, a project with more
than one state to refine is refined as a state sweep: one such `state=X` run per
state, one after another, merged into a copy of the project in the run's directory,
where `refine3D_local` can continue every state ([refine3D policy](refine3D_policy.md),
"Per-state M-estimation" and "State sweep"). With `m_estimator=flex nstates=N` (N of
3 or more) on a single-state project, `flex_pca` first makes at most N states with
soft weights, and the sweep refines them. A search over states, which moves the
labels, belongs to [refine3D states policy](../heterogeneity/refine3D_states_policy.md),
the in-development [classify3D_refs_policy.md](classify3D_refs_policy.md), base
`refine3D`, or `solve3D` with `nstates > 1`.

## 7. Continuous Pose Refinement

`pose_cont=no|yes` selects optional continuous Cartesian follow-up. `refine`
is derived and rejected on the command line.

- `no` (default): the discrete workflow above.
- `yes`: every main-loop iteration is followed by a continuous pass over the
  same particle sample. Registration, pose initialization and bootstraps run
  without the follow-up. Each iteration reconstructs once from the refined poses;
  convergence continues to measure the discrete search.

`pose_cont=only` is retired. Use `prg=refine3D_local` without `pose_cont` for
continuous continuation from saved poses and existing half references. See
[refine3D_local_policy.md](refine3D_local_policy.md) for the implemented boundary
and the startup work that is still retained.

`objfun` stays `euclid`; `objfun=cc` with `refine=cont` is available through
`refine3D`.
