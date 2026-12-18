# Automasking Policy

## Scope and public modes

This policy covers 3D refinement, staged `solve3D`, reconstruction workers,
and the PCG master's volume assembly. The public refinement modes are:

- `automsk=no`: spherical reconstruction support
- `automsk=density`: the conservative density/Otsu envelope as reconstruction
  support and, during NU filtering, as the envelope for the local cutoff
- `automsk=nu` uses the same PCG density support and tapers the matching cutoff field with the current half-pair’s NU evidence envelope

Support is provided in the PCG reconstruction step and nowhere else
(maintainer, 2026-12-09): no code multiplies a matching reference by a mask,
spherical or density. The reference a particle is matched against has the
support its solve gave it.

## Four roles, one window each

PCG applies the density window to the reference solve. NU filtering can reuse its
weights to set the local bandwidth. The four roles below describe where an
amplitude window acts.

| Role | Iterations and reconstructions | Particle final |
|---|---|---|
| Reconstruction support: the window PCG installs on the reference solve | sphere of `mskdiam` (`automsk=no`), lag-one density envelope (`automsk=density` or `nu`), or `mskfile` | the density envelope of the full-box average under `automsk=density` or `nu`, or `mskfile`, else the sphere |
| FSC measurement | the prior-free pair PCG solved on the sphere; no mask under `envfsc=no` (the default), with `envfsc=yes` its FSC corrected by phase randomization in the iteration's mask (below), the mask on work copies only | `M` multiplies the full-box pair for the masked and phase-randomized curves: the density envelope, the `mskfile`, or under `automsk=nu` the last refinement's NU envelope |
| B-fit envelope | density envelope of the display's source, applied to a copy for the Guinier fit; written into no map | none: the fit is on the unmasked, FSC-weighted average |
| Display window | none is applied: the display is made from the prior-free average PCG solved on the sphere | the soft sphere of `mskdiam`, once, on the full-box average |

The final's display window is the one window applied outside PCG. It is the
first and only window of that map: the final's source pair is solved on the
full box so that its FSC can be corrected by phase randomization. It masks a
display, never a reference, so the rule above holds without exception for
references.

The pairs the PCG master holds, by the names it uses:

| Pair | Window | Prior | On disk | Read by |
|---|---|---|---|---|
| Spherical pair (`sphere_even`, `sphere_odd`; average `sphere_avg`) | sphere | none | the average as `recvol_stateNN_sphere.mrc` when the reference is on another window; otherwise it is the prior-free pair below | iteration FSC, display, next iteration's density envelope |
| Prior-free pair (`prior_free_even`, `prior_free_odd`) | the reference's | none | `_even_unfil`, `_odd_unfil` | ML replay, NU bank, start volumes, `fractionate_model`; next iteration's density envelope when no `_sphere` average is beside the reference |
| Regularized references (`regularized_even`, `regularized_odd`) | the reference's | ML | `_even`, `_odd`, `recvol_stateNN.mrc` | matcher |
| Final full-box pair (`full_even`, `full_odd`; `E`, `O`) | none | none | `rec_final_stateNN_even`, `_odd` | `M`, the four curves, the final's display |

Without `ml_reg` the prior-free pair is also the shipped reference. With the
reference on the sphere the prior-free pair is the spherical pair and nothing is
solved twice.

Three cases depart from the table and are kept as they are:

- A standalone `reconstruct3D` on a density envelope or a `mskfile` solves no
  spherical pair: only refinement and the reconstructions it runs ask for one.
  Its FSC is that of its own window and is not certified as spherical, and it
  writes no display (the log says so).
- A density run's first solve has no previous pair and is on the sphere.
  Without `ml_reg` that iteration's reference stays spherical. With `ml_reg`
  the envelope of the pair just solved supports the regularized replay, which
  is the closed form of the spherical pair on that envelope, not a new solve.
  With `envfsc=yes` that envelope is built before the FSC and also masks it;
  without `ml_reg` a density bootstrap builds it for the FSC alone.
- A final under `automsk=no` still builds `M` and attempts the
  phase-randomization correction: there `M` is the FSC measurement mask only,
  the working pairs are solved on the sphere, and the regularized pair takes
  the recorded curve as its prior.
- A final under `automsk=nu` measures its FSC in the last refinement's NU
  envelope and solves its working pairs on the density envelope of its own
  full-box average: the one case where a final's FSC mask is not its support.

The same rule holds outside the PCG master (maintainer, 2026-12-09):

- flex_pca's bandwidth cross-validation and the volume gate of its state
  merge read the trial half maps as the reconstruction service wrote them, on
  PCG's window (the sphere of `mskdiam`, or flex's `mskfile`). They apply no
  mask of their own; before that date each put a second soft sphere, or the
  `mskfile` envelope a second time, on the maps.
- `postprocess_pdb` uses the envelope of its docked atomic model as a B-fit
  envelope only, on a copy. Its display is the classical one (FSC weight, B,
  low-pass) of the map as given, with no mask; before that date the display
  was multiplied by the model envelope and then by a soft sphere. It refuses
  a map whose sidecar records a density or explicit window.

### NU cutoff envelopes for matching

With `automsk=density` and either NU filter mode, assembly uses the soft
density envelope saved as `automask3D_stateNN.mrc` for the cutoff taper.
It reuses the PCG window, including the window built for an ML bootstrap
replay. When only a spherical base solve exists, assembly derives the
cutoff envelope from that prior-free half-pair's average and saves it under
the same name. The base solve retains its spherical support.

With `automsk=nu`, the NU objective and ordered-label optimisation run over the
usual `mskdiam` sphere. The raw improvement in cross-half prediction error
over the coarsest candidate supplies a separate segmentation. It is smoothed
at `amsklp` (default 8 Å) and thresholded at `nu_msk_sig` (default 3)
Gaussian-scaled MADs above the solvent median. A spherical bootstrap uses
the observed sphere for calibration. A density-constrained pair uses the
dilation ring of its current density envelope where its PCG window has full
weight. An invalid null or empty segmentation falls back to the conservative
density envelope and the log identifies that choice.

The NU evidence mode writes `nu_envmask3D_stateNN.mrc` at the working sampling.
Both modes transform the
optimised bank coordinate $j$ into $1+w(j-1)$, where $w$ is the envelope
value. Every background voxel takes rung 1, including the region beyond the
NU sphere. A unit-weight voxel keeps its winning candidate. In the skirt,
both half-maps interpolate between the neighbouring candidate volumes with
the same fractional coordinate. The saved `_nu_locres` interpolates their
cutoffs in Å. The matcher reads the composed references. The final
unfiltered reconstruction inherits density support and, under `automsk=nu`, measures its FSC in the last NU
evidence envelope. A filtered initial map, including the add-on
bootstrap used for residual matching, keeps the stage's NU taper and evidence settings. The last matching envelope
remains available at its refinement sampling.

The NU evidence envelope has two more readers, both FSC masks and never a window. With `envfsc=yes` the next
iteration measures its FSC in it: the envelope the reference set of `vol<state>` records (or the one
`refine3D_auto refine=cont` staged beside a record-less start volume), read before this iteration's NU step replaces it; a
recorded set with a missing or changed constituent stops the run, and without an envelope (a first iteration) the
direct curve stays. A particle final under `automsk=nu` measures in the last iteration's envelope, which it copies
to `final_nu_envmask3D_stateNN.mrc` before any of its reconstructions can replace it
([final_delivery_policy.md](final_delivery_policy.md)). `scripts/tools/clean_solve3D_dirs.sh` keeps
`nu_envmask3D_stateNN.mrc` for both.

`automsk=tight` remains available to standalone density-mask utilities; the
refinement programs do not offer it, and parameter validation rejects it
together with NU filtering.

The density envelope is made from the even/odd average low-pass filtered at
`envmsklp`, followed by non-tight Otsu segmentation, largest-component
selection, at least `binwidth` dilation, and an `edge` cosine skirt. Its
dilation has the shared physical minimum `ENVMSKWIDTH_A_MIN` (7.5 A).

## Lag and bootstrap

The PCG solve of iteration N is supported by the density envelope of the
prior-free average iteration N-1 solved on the sphere (maintainer,
2026-12-09): `recvol_stateNN_sphere.mrc` beside a reference solved on another
window, else the prior-free pair, which is then itself on the sphere. An
envelope is therefore never drawn from a map an earlier envelope cut, and a
support can grow back where it was too tight. Before that date the source was
the prior-free pair on the previous support. A reference moved without its
`_sphere` average (a stage boundary's start volume) falls back to its
prior-free pair; `refine3D_auto refine=cont` stages the average with the volume. A base
solve without a previous pair bootstraps on the sphere; its current base pair
then supplies the density envelope for the regularized replay.

Iteration FSC uses prior-free PCG halves solved on the soft sphere at
`msk_crop`; with `envfsc=yes` their FSC is corrected in the mask of the
iteration (the FSC section).

The earlier use of the NU evidence envelope as an amplitude window removed
micelle density present in the particle images. Applying the envelope to
bandwidth preserves the coarsest candidate’s contribution to matching there.

## Reconstruction and reference use

During refinement, the conservative density envelope is installed as support for both
the base and regularized solves under `automsk=density` or `nu`. It
is made from the previous iteration's prior-free average on the sphere, never
from a reference a prior shaped or an earlier support cut
(`reconstruct3D_policy.md`, section 3).
The mask therefore constrains the estimator and is not applied again to the
diagnostic half maps. With `automsk=no`,
an explicit `mskfile` replaces the sphere for focused reconstruction and is
reported as `explicit` support. Reconstruction rejects an explicit mask combined
with either active automask.

Matching references receive no mask (maintainer, 2026-12-09). The matcher
reads the assembled maps, filters them where assembly has not, and reprojects
them:

- the spherical soft mask the matcher applied to every reference is removed
- NU assembly no longer multiplies the `_nu_filt` even/odd products by the
  density envelope
- the matcher no longer multiplies non-NU references by the lagged
  `automask3D_stateNN.mrc`

`automask3D_stateNN.mrc` records the lag-one density envelope in an iteration,
the envelope of the prior-free pair in a bootstrap, or the support `W` in a final (`W` is `M` but under
`automsk=nu`). A
spherical bootstrap using `automsk=density` with NU filtering writes the
cutoff envelope even when PCG used only a sphere. The support sidecar records
the window PCG actually installed. The reference-set record, `refine3D_auto refine=cont`'s
staging and the final reconstruction's `vol_msk` entry read the file.
Postprocessing does not.

A display (`_pproc`, its `_lp` companion and mirror) never carries a density
mask and is never windowed twice (maintainer, 2026-12-09). In an iteration and
in a reconstruction it is made from the prior-free average PCG solved on the
sphere, and postprocessing applies no mask: the solve's sphere is the map's one
window. Under `automsk=density` or a `mskfile` that average is the spherical
pair's, which the master already solves for the FSC, and it is written as
`recvol_stateNN_sphere.mrc` so that standalone `postprocess` can replay the
display. The recipe is the same under every regularization: FSC weight, B,
low-pass at the FSC=0.143 resolution, on a prior-free map; the regularized
reference is not displayed. Removed: the sphere multiplied in after filtering
(a second taper on a map PCG had windowed), the density-supported reference as
the display's source, `imgkind=unfil` and the `mskdiam` input of `postprocess`
(the ordinary display takes no mask). The automatic B-factor still fits a copy
of the average inside its own density envelope: a window of the estimate, not a
mask of the display. A particle final's display is windowed once by the sphere
([final_delivery_policy.md](final_delivery_policy.md), section 4).

The NU objective uses the spherical `mskdiam` domain in every mode. The density and
evidence envelopes act on the selected cutoff after that competition. Standalone
`nu_filt3D` accepts `automsk=nu|no`.

White-noise regularization of the references (`snr_noise_reg`, the early
`solve3D` stages) adds its noise over the whole box; before 2026-12-09 the
spherical mask confined it to the sphere.

## FSC

Every particle refinement iteration measures radial FSC and cFAR directly from even and odd
PCG solutions on the `mskdiam` sphere at the working grid. Both halves start at zero and receive
the ordinary base-solve budget. The FFT sees one soft output window per half. All FSC consumers
use this curve, including the ML prior, NU bank, matching, plots and stage resolution limits (corrected in
the iteration's mask under `envfsc=yes`, below).

A spherical base pair provides the measurement directly. With a density or explicit solve window,
the master solves the same accumulated observations on the sphere, restores the map support
and cold-solves the reference pair. This includes fractional weights, trailing sums and frozen
add-on contributions. Resolution reports identify the measurement as `support=sphere` (with the mask
it was corrected in under `envfsc=yes`).
The volume support sidecar identifies the window used for the shipped map.

`envfsc=yes` (refinement, `automsk=density` or `nu`; refused otherwise, and on a standalone `reconstruct3D`)
corrects that spherical pair's FSC by phase randomization (`phase_rand_fsc`, seed `FSC_PHASE_SEED` plus the
iteration) before the pair is released, in the iteration's mask: under `automsk=density` the window of the base
solve (at a bootstrap the density envelope of the pair itself), under `automsk=nu` the previous iteration's NU
evidence envelope. The corrected curve replaces the direct one in every consumer above; cFAR stays the spherical
pair's; the unmasked-finer guard keeps the direct curve when that crosses finer. `FSC MODE` then reads
`support=sphere; corrected in <density|nu> mask (<source>), onset <k>, <outcome>`, and the output diagnostics add
`fsc_mask`, `direct_fsc0143_A` and `reported_fsc0143_A`. The correction reads no particle and solves nothing again;
on the `cont` fixture it costs 4.5 % of the iteration's solves (2026-12-10, run `envfsc`). The default `envfsc=no`
leaves every iteration as it was.

The curve's record, `fsc_stateNN.bin.sphere` (`sphere_pcg_v3`), names the mask it was measured in (`none`,
`density`, `nu`; records of the two earlier versions read as `none`). `refine3D_auto refine=cont` staging, distributed
continuation and the spherical startup reuse a curve only on the run's own convention; the startup also takes its
own direct seed.

Startup and continuation check the state, grid, sphere, mask convention and binary FSC digest before reuse.
A required curve with missing or incompatible provenance is reconstructed from particles.
A reconstruction that only regenerates the FSC supplies no NU handoff. The matcher can use
the saved raw references and the spherical curve until assembly produces new NU references.
A particle final's curve is the phase-randomization-corrected FSC of its full-box pair
([final_delivery_policy.md](final_delivery_policy.md)).

## Artifacts and compatibility

- `automask3D_stateNN.mrc`: the density window used for PCG support or, in a spherical density-mode NU bootstrap, the cutoff taper
- `*_support.txt` records the support kind installed by PCG (`sphere`,
  `density`, `explicit` or `none`).
- `nu_envmask3D_stateNN.mrc`: the NU evidence envelope of the last iteration (`automsk=nu`), recorded in the
  reference set; the next iteration's FSC mask under `envfsc=yes`, kept by `clean_solve3D_dirs.sh`.
- `final_nu_envmask3D_stateNN.mrc`: the copy a particle final under `automsk=nu` measures its FSC in, named
  with its source and digest in the final's record.
- `recvol_stateNN_sphere.mrc`: the prior-free average on the sphere, beside a
  reference solved on a density or explicit window; named in the reference-set
  record and removed when the reference is on the sphere or a final replaces
  the set.

A state mask is compatible only when all three dimensions match the current
cropped box and its sampling matches `smpd_crop`. Dimension-only checks are not
sufficient across stage-dependent recropping or rescaling.

The final reconstruction takes its mask setting (`automsk`) from the command
line of the refinement it continues from, never from the calling workflow's
parameters (maintainer, 2026-11-21), and runs no NU filter (`filt_mode=none`):
under `solve3D` that is the last stage's, so a run that ends before
the stage at which the requested mask starts ships on spherical support. What a
particle final does with them, its mask, half-maps, corrected FSC, record and
displays, is [final_delivery_policy.md](final_delivery_policy.md); for a state
sweep, the parent state's record is `rec_final_state01_fsc.tsv` in the child
directory named in `refine3D_state_sweep.txt`.

## Validation criteria

- Refinement accepts `no|density|nu`. The `nu` mode requires
  `filt_mode=nonuniform` or `nonuniform_lpset`, but in an unfiltered final's reconstruction
  (`final_halfmaps=yes`) and its worker parts.
- At zero envelope weight each NU reference equals its independently
  low-pass-filtered half at the coarsest cutoff. The skirt and core agree
  with the same field recorded in `_nu_locres`.
- Iterative PCG uses density support under `automsk=density` and `automsk=nu`. A particle
  final solves on its density support, which is its FSC mask but under `automsk=nu`
  ([final_delivery_policy.md](final_delivery_policy.md)).
- Resolution text and logs state the method actually used (`FSC MODE`).
- Under `envfsc=yes` the iteration's curve is `phase_rand_fsc` of the spherical pair in the
  iteration's mask (`unit_reconstruction suite=iteration_fsc_correction`, `lib_reconstruction
  suite=fractional_reconstruction`, `cont_refine3D_1jxy suite=envfsc`); under `envfsc=no` the direct curve.
- The `_nu_filt` references carry the support of the PCG solve. Across the
  envelope skirt, each half interpolates its own filtered candidates.
- No display carries a density mask and no map carries two windows: an
  iteration's display is the filtered spherical average, a final's the
  full-box average in one sphere.
- Shared and distributed PCG paths preserve identical policy.
