# Refine3D Auto Policy

This document records the current policy for `refine3D_auto`. It describes the
automated wrapper around base `refine3D`; the base iteration contracts remain
in [refine3D_policy.md](refine3D_policy.md).

## 1. Scope

`refine3D_auto` refines one state at a time. The default state-seeded LM
workflow rebuilds the startup half-maps from the particles. The two local
modes, geometric LM and Cartesian alignment, stage the saved half-maps and
continue from the stored poses. All three delegate the refinement iterations
to `commander_refine3D` and reconstruct a final all-particle map.

## 2. Defaults

`refine3D_auto` sets hard workflow defaults:

- `balance=none`
- `trail_rec=yes`
- `refine=prob_neigh`, `cont_view=lm`, `prob_neigh_mode=state` by default (local choices in section 7)
- `ml_reg=yes`
- `overlap=0.99`
- `nstates=1`
- `objfun=euclid`
- `lplim_crit=0.143`
- `incrreslim=no`

NU volume filtering is independent of `incrreslim`. Since 2026-09-18 there
is one NU competition for every workflow: the static ladder `[20,15,12,10,8,6,5,4]` A capped at `fsc/1.5` of the spherical diagnostic pair (its FSC corrected in the iteration's mask under `envfsc=yes`), with the ML-regularized pair as one more member beside the finest rung, competing with it at zero prior cost once its FSC=0.143 is at or beyond that rung (`ml_reg=yes`; 2026-09-19), and the finest member of the bank as the matching handoff -- the ed36eb4c solve3D machinery, the only NU mechanism since 2026-09-18 ([nonuniform filtering policy](../NU/nonuniform_filtering_policy.md) sections 8, 10, 12). The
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
- `autoscale=yes` for state-seeded LM, `autoscale=no` for both local modes
- `filt_mode=nonuniform`
- `automsk=nu` (2026-12-10; `density` when the user picks a filter other than
  `nonuniform` or `nonuniform_lpset`, which `nu` requires)
- `envfsc=no`: the mask-corrected iteration FSC is opt-in everywhere (2026-12-11; from 2026-12-10 until then
  `yes` here when `automsk` was `density` or `nu`)
- `keepvol=no`
- `regpass=yes`, `regpass_fsc=0.143` (section 5) for state-seeded refinement with an external `vol1`

On a native project (no explicit `vol1`), `regpass=no` trusts the saved poses.
`keep_centring=yes` preserves the incoming per-particle centring widths, and
`shift_sigma=3` Å supplies the default shift prior. Explicit `regpass=yes` requests
the 1,000-direction greedy pass before state-seeded LM.
Local modes use the saved poses and half-maps and skip registration.

With `automsk=density`, the lagged density envelope supports the
base and regularized PCG solves. It is generated from low-passed density
at `envmsklp` and dilated by at least `ENVMSKWIDTH_A_MIN` (7.5 A) by default.
The bootstrap and subsequent iterations measure FSC from prior-free spherical PCG halves.
The resolution report records `support=sphere`. With `envfsc=yes` each refinement iteration corrects that
curve by phase randomization in its mask and the report names the mask; the startup's curve stays direct
(below; [automasking policy](automasking_policy.md), "FSC"). `envmsklp` defaults to `ENVMSKLP_DEFAULT` (20 A).

With `automsk=density`, PCG uses the conservative density envelope as solve
support. NU filtering also uses its soft edge to taper the cutoff field to rung 1.
With `automsk=nu`, PCG uses the same density support. Assembly additionally
writes the evidence envelope and tapers the matching cutoff field before
composing the NU references. See the [automasking policy](automasking_policy.md).

With a non-NU filter, `automsk=density` uses the same PCG support. The
matching low-pass comes from the FSC at `lplim_crit`. With `ml_reg=yes`
the matcher takes the shipped ML-regularized pair.

## 3. Starting Reference

Explicit `vol1` takes precedence. If `vol1` is absent, `refine3D_auto` may use
the project `os_out` state-1 `vol` entry when the file exists and its native
box and sampling match the current run.

The default workflow runs a `reconstruct3D` startup pass, after seeding
sigmas from the particle power spectra (`calc_pspec`), and uses its
`recvol_state01.mrc` as the initial reference. A starting volume, when available,
enters that pass as its `vol1` (the lag-one reference). Each supplied external
half is normalized and soft-sphere masked on its input grid for a quality
check. At least one FSC shell must reach 0.9 for the pair to be accepted.
The bootstrap measures the operational FSC from particles on the working
sphere. Both solves share one particle read and fold when the reference
uses a density window. Startup reuses that certified FSC for registration. The spherical startup child runs
with `envfsc=no` and keeps its own direct seed; a certified curve is reused only on the run's mask convention.

With `sigma2_anneal=yes` (the default) all three modes score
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

The startup reconstruction runs the same NU competition inside the PCG master
and produces the same `_nu_filt` bootstrap references and matching-lp handoff
(policy 2026-09-06). The
initial volume (external `vol1` or the compatible project volume) is passed
to it as `vol1` (2026-09-11), so its PCG base pair is envelope-constrained
from the start instead of bootstrapping on the sphere.

A project volume is compatible when its file exists, its box and sampling are
the run's native ones and its reference record validates or is absent
(`reference_set_usable`, 2026-12-11). A record this build refuses (written by
an earlier build, pending, or naming a missing or changed constituent) does
not stop the run: the log names the volume and the reason, and the startup
reconstruction bootstraps on the sphere as for a project without a volume.
Before this check the PCG master met such a record only under `automsk=nu`
with `envfsc=yes`, where it stopped after the reconstruction's parts had run.
Local continuation needs the saved pair and stops on the same record in its
preflight.

## 4. Autoscaling and Sampling

With `autoscale=yes`, native boxes larger than the minimum box are downscaled
toward the default target sampling of 1.3 A. Smaller boxes or `autoscale=no`
run at native sampling.

An explicit `trs` sets the translation search limit in all three modes.
Otherwise the workflow derives the limit from the working sampling and clamps
it to 2–8 pixels.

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

After startup, with `regpass=yes` (the default for state-seeded refinement with an external `vol1`), `refine3D_auto` runs one
global registration pass (2026-09-16): a single `refine3D` iteration with
`refine=greedy` (exhaustive argmax over `nspace=1000` directions with the
incumbent's direction among them, so a particle moves only when a better
pose exists under the current objective; `prob` until 2026-09-17, whose
sampled assignment re-basins particles at random wherever the probability
table is flat), every active particle regardless of the sampling policy, matched against the masked startup references and
band-limited using the spherical startup FSC. Starting at the first shell,
the pass takes consecutive shells with FSC ≥ `regpass_fsc` (default 0.143)
and uses the resolution of the last qualifying shell. If the FSC file is
missing at registration time or the first shell fails the threshold, the
commander logs `REGISTRATION PASS SKIPPED` with the reason and continues
refinement from the startup references and poses. A curve whose length
disagrees with the working box is a grid error and stops the run.
The rationale: previous poses are a fixed point
of the previous objective at the full band; the solvent-mask constraint on
the references is a new objective, and a neighbourhood search at the full
band cannot leave the old basins (aldolase run 16: 0.998 orientation overlap
in iteration 1 and no motion after). Previous poses therefore only produce
the startup reference; the pass gives every particle a global search under
the constraint at a band where the reference is trustworthy. The band is
imposed with `lpstop`, never `lp`: an explicit `lp` sets `l_lpset`, which in
every non-NU `filt_mode` matches both halves against the merged reference
and would silently break gold standard. A user `lpstop` caps the pass as
well (the coarser of the two applies) and is restored for the main run.
A completed pass logs `REGISTRATION PASS REASSIGNED`: the fraction of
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
search over 1,000 directions at the full band. `regpass_fsc`
is the knob for testing other bands.

The main run is base `refine3D` with:

- `prg=refine3D`
- `refine=prob_neigh cont_view=lm prob_neigh_mode=state`, with a default bank of 1,000 directions and one direction per subspace
- trailing reconstruction weighted from realized sampled-update bookkeeping
- the planned `maxits`, counted from iteration 2 after a registration pass
- the selected starting `vol1` (the pass output when the pass ran)

After refinement, `calc_final_rec` reconstructs all eligible particles at
native sampling with postprocessing, in one reconstruction command. It preserves
the last refinement sigma2 estimate and inherits `automsk`. The final's mask,
half-maps, corrected FSC, displays and B-factor are
[final_delivery_policy.md](final_delivery_policy.md).

## 6. Output Policy

The final reconstruction writes the working set (`recvol_stateSS` and its halves)
and the final set of [final_delivery_policy.md](final_delivery_policy.md);
`write_final_rec_outputs` removes the `rec_final_stateSS` names outside that set.

Each `refine3D_auto` refinement is single-state. With `state=X` it refines state X
of a multi-state project on a work project. Without `state=`, a project with more
than one state to refine is refined as a state sweep: one such `state=X` run per
state, one after another, merged into a copy of the project in the run's directory,
where either local mode can continue every state ([refine3D policy](refine3D_policy.md),
"Per-state M-estimation" and "State sweep"). With `m_estimator=flex nstates=N` (N of
3 or more) on a single-state project, `flex_pca` first makes at most N states with
soft weights, and the sweep refines them. A search over states, which moves the
labels, belongs to [refine3D states policy](../heterogeneity/refine3D_states_policy.md),
the in-development [classify3D_refs_policy.md](classify3D_refs_policy.md), base
`refine3D`, or `solve3D` with `nstates > 1`.

## 7. Local continuation

| Search arguments | Startup and refinement |
| --- | --- |
| Defaults | State-seeded continuous LM from the project poses and centring. With an external `vol1`, run greedy registration over 1,000 directions first. |
| `prob_neigh_mode=geom` | Stage the saved half-maps and seed continuous LM from directions near each stored pose |
| `refine=cont` | Stage the saved half-maps and refine each stored pose with the bounded Cartesian solver |

Both local modes default to native sampling and support state selection and sweeps.
Cartesian priors and stable-pose convergence belong to `refine=cont`.
The local startup and half-map checks are specified in the [continuation policy](refine3D_local_policy.md).
