# Final Delivery Policy

This document records the current policy for a particle final: the last all-particle reconstruction of
`refine3D`, `refine3D_auto`, `solve3D` and `solve3D_addon`, run by `calc_final_rec` as one
reconstruction command with `final_halfmaps=yes`. The final uses RELION's FSC correction and weighting.
Section 9 lists SIMPLE's display and fit choices. The decisions and their evidence are in
[final_delivery_postprocessing.md](../../implementation_notes/completed/final_delivery_postprocessing.md).

Particle refinement iterations are not covered here: their supports, FSCs, displays and B-factor fit are those
of [refine3D_policy.md](refine3D_policy.md), [automasking_policy.md](automasking_policy.md) and
[nonuniform_filtering_policy.md](../NU/nonuniform_filtering_policy.md). Class-average volumes are never
postprocessed (section 8a).

## 1. One source

Every deliverable of a particle final is a function of the full-box prior-free pair and the run's settings.
The reconstruction workers read each active particle once. The master reduces the sums to a raw snapshot, solves
the full-box pair `E`, `O` from it (identity window, the final cold-solve budget), and replays the same snapshot
for the working pairs. `A = (E + O)/2`.

## 2. The mask

`M` is `automask3D(params, A, .false., lp_override=params%envmsklp)`: the conservative density envelope of `A`
(`envmsklp`, default 20 Å). With an explicit `mskfile` (focused refinement) `M` is that file. A value outside
[0, 1] by more than 1e-6 stops the run, and so does an explicit mask without a voxel above 0.5 (RELION's
check). An automatic envelope without a voxel above 0.5 is no usable mask (`correction=none_no_mask`).

Under `automsk=nu` (without a `mskfile`) `M` is the last refinement's NU envelope instead (2026-12-10, run
`envfsc`): the `nu_envmask3D_stateSS.mrc` that the reference set of the last refinement volume records, copied to
`final_nu_envmask3D_stateSS.mrc` before any reconstruction of the final can replace it (the add-on's bootstrap map
writes its own envelope, its stage-box carry removes it), brought to the final's grid with `read_and_crop` and
clipped to [0, 1]. The record's `mask_origin` is then `nu_envelope` and `mask_source` names the copy, the envelope
it copies and its file digest; the copy stays beside the final. A recorded set with a missing or changed
constituent stops the run; without a recorded envelope `M` is the density envelope (logged).

The working solve's support `W` is the density envelope of `A` (or the `mskfile`): `W = M` but under
`automsk=nu`, where `M` is the NU envelope and `W` stays the density envelope. The base and regularized working pairs
are solved on `W`, and on the sphere only under `automsk=no` without a `mskfile` and without a usable `W`.
`M` never masks a display (maintainer, 2026-12-09): the display's mask is the sphere of `mskdiam` (section 4).
The final runs no NU filter in its working solve (`filt_mode=none`); `automsk=nu` is accepted without NU filtering
on the final's own request and on its worker parts. Under `automsk` other than `no`, `automask3D_stateSS.mrc` holds
the voxels of `W`. `envfsc` plays no part in a final: it selects the iterations' convention only.

## 3. The four curves

- `u`: the FSC of `E`, `O`. `t`: the FSC of `M·E`, `M·O`, a plain multiplication.
- `n`: the same after the phases of `E` and `O` are randomized from the onset on, one deterministic draw
  (`FSC_PHASE_SEED`, RELION's default `--random_seed 0`). The onset is the first shell `k >= 2` with `u < 0.8`.
- `c`: `t` up to onset + 1, then `(t - n)/(1 - n)`, and 0 where `n > t` (`phase_rand_fsc`).
- Guards, each named in the record: no onset before shell `n - 2` gives `c = u` (`none_no_onset`); no usable
  mask gives `c = u` (`none_no_mask`); an FSC=0.143 crossing of `u` finer than that of `c` gives `c = u`
  (`none_unmasked_finer`). The randomized curve above 0.10 at the
  crossing of `c` keeps `c` and sets `mask_warning=yes`.
- A crossing is the shell before the first shell below the threshold (`get_resolution`); a curve that returns
  above it further out does not move it. The global cutoff `d` is the crossing of `c` at 0.143.

`c` goes to `fsc_stateSS.bin` and its out-segment entry, `res` and `res05`, the displays (weight, `d`, B fit),
and the ML prior of both regularized working halves, on whatever window they are solved (the sphere included;
2026-12-10, run `envfsc`: until then the sphere's prior was the base pair's own curve). The master checks the
window on their operators against the designated support (`W`, or the sphere without one) and stops when they
differ; the check plays no part in choosing the prior, and its log names the window's, `W`'s and `M`'s digests
(`FINAL ML PRIOR`). Each regularized half's diagnostics name the digest of the curve its prior took
(`ml_prior_fsc_digest`). The base pair's direct crossings and cisTEM's analytic crossing are logged as
`FINAL FSC CHECK`, reported and never gated.

## 4. The displays

Written with `postprocess=yes`, by `write_final_displays` (`simple_vol_pproc_policy`), from `E`, `O`, `c` and
`mskdiam` alone:

- `P`: the transform of `A` times `sqrt(2c/(1+c))` (zero from the first shell with `c < 1e-4`) times
  `exp(-B s²/4)` up to Nyquist. No low-pass and no gain cap: the weight tapers the map.
- `_pproc` is `S·P` and `_pproc_mirr` its mirror, with `S` the soft sphere of `mskdiam`: `mask3D_soft` at
  `mskdiam / (2 smpd)` pixels, at most `(box - 6) / 2`, the cosine edge of the reconstruction's sphere.
- `S` is the one window of that map and the one window applied outside PCG (maintainer, 2026-12-09): `E` and
  `O` are solved on the full box, with no window, so that `c` can be corrected by phase randomization. Nothing
  is tapered twice. An iteration's display has no such step: its source is solved on the sphere
  ([automasking_policy.md](automasking_policy.md), "Four roles, one window each").
- A display never carries a density mask (maintainer, 2026-12-09): `M` does not enter it, so the display does
  not need a usable mask, and no unmasked display is written (`_pproc_unmasked` is retired).
- These are the only displays (maintainer, 2026-12-09): the NU display of a final (`Q`, `_pproc_nu_unmasked`,
  `_pproc_nu`, its mirror and `_nu_locres`) is removed from the library.

Standalone `postprocess` reproduces displays from the same fit policy at the same thread count (section 8).

## 5. The B-factor

An explicit `bfac=` wins. For `d < 5` Å, `final_bfac_fit` fits a least-squares line through the log of the
shell mean of `abs(F)` against `1/res²` on the FSC-weighted, unmasked average. Each shell from 10 Å through
the last nonzero FSC weight has equal weight in the regression. The fitted B is four times the slope.
The final display applies half that B, giving the square root of the fitted sharpening gain. The record
stores the applied B in `bfac_A2`. At 5 Å or coarser the automatic B is zero.

Only the final fits B on the FSC-weighted map. The iterations keep their unweighted Guinier fit of the
density-windowed average (`envelope_guinier_bfac`, `guinier_bfac`): their spherical FSC does not describe the map
they sharpen, so weighting by it would mis-scale the fit. Under `envfsc=yes` the iteration curve is corrected in
the iteration's mask, which is not the display's window either; the fit stays unweighted.

## 6. The output set

| `rec_final_stateSS` + | Content | Written |
| --- | --- | --- |
| `.mrc` | `A`: unmasked, unsharpened, unfiltered | always |
| `_even.mrc`, `_odd.mrc` | `E`, `O` | always |
| `_mask.mrc` | `M` | a usable mask |
| `_fsc.tsv` | the four curves and the record (section 7) | always, published last |
| `_pproc.mrc`, `_pproc_mirr.mrc` | display in the sphere of `mskdiam`, and its mirror | `postprocess=yes` |

The mirrors follow `mirr` as before. A final pass removes every `rec_final_stateSS*` name outside this set
(`remove_stale_final_names`), so a run in a directory that held an earlier run or a class-average final leaves
exactly its own set. Nothing is copied from the working set.

The working set keeps its names and readers: `recvol_stateSS.mrc`, `_even`, `_odd`, `_even_unfil`, `_odd_unfil`,
`_support.txt`, `.provenance`, `fsc_stateSS.bin` (now `c`), `automask3D_stateSS.mrc` (now `W`, under `automsk` other than `no`), the reprojection
JPEG. Under `automsk=nu` the last iteration's `nu_envmask3D_stateSS.mrc` stays (a constituent of its reference set)
beside the final's copy `final_nu_envmask3D_stateSS.mrc`. The final leaves no `_nu_filt` triplet or `_nu_locres`
beside it, and no resolution document. `scripts/tools/clean_solve3D_dirs.sh` keeps this set and
`nu_envmask3D_state??.mrc` (the copy goes with other scratch); `scripts/simple_check.py final_rec_cleanup` (fast
gate) checks it.

## 7. The record

`rec_final_stateSS_fsc.tsv`: header lines `# key=value` (`state`, the state number of the producer's names;
`average_digest`, `working_map`, `working_map_digest`, `even`, `odd`, `mask`, `mask_digest`, `mask_origin`,
`envmsklp_A`, `mskdiam_A` (the display sphere), `phase_onset_shell`, `phase_seed`, `correction`, `randomized_at_crossing`,
`mask_warning`, `bfac_A2`, `bfac_source`, `bfac_fit_from_A`, `bfac_fit_to_A`, `FSC0.500`, `FSC0.143`) and the
columns `frequency_A^-1`, `resolution_A`, `unmasked`, `masked`, `randomized`, `corrected`, one row per native
shell. A field that does not apply holds `NA` (`mask` and `mask_origin` hold `none`); the B fields are `NA`
without displays. `mask_origin` is `density_envelope`, `explicit` or `nu_envelope`; the last adds `mask_source`
(the kept envelope, the envelope it copies, its file digest) and writes `envmsklp_A=NA`. The digests are FNV
digests of the float32 voxels. `final_fsc_valid` checks the bound files, the average, the mask digest, the
outcome's `NA` pattern and recomputes every column, and accepts `nu_envelope` only with its source; an invalid
record is not published. Postprocess, the record's readers and the state sweep's child check reach the origin
through `final_fsc_valid`.

## 8. Standalone `postprocess`

A volume bound by a valid record in its directory (its `average_digest` or `working_map_digest` equals the
volume's voxel digest) takes the recipe of sections 4 and 5 on the record's set, read under the record's state
(in a state sweep the parent's state 2 is a child's state 1), in the sphere of the record's `mskdiam_A`; a
`mskdiam` on the command line is not read there, a `bfac` is. Automatic B is recomputed using the current display policy,
including for older records. A `rec_final_stateSS.mrc` beside its state's record that the record
does not bind stops with an error. A class-average volume takes the low-pass of section 8a. Every other
input keeps the ordinary route.

Where the displays go (maintainer, 2026-12-11; until then they were rewritten beside the record and the
execution directory stayed empty):

- Run by itself, `postprocess` makes its own execution directory (`<n>_postprocess/`, its `mkdir=yes` default)
  and writes its display products there. A workflow that runs it sets `mkdir=no`, and the products are written
  to the workflow's current directory. This holds for every route.
- A final's displays are `rec_final_stateSS_pproc.mrc` and its mirror with `SS` the requested state (`state=`),
  not the record's: on a sweep's merged parent, `state=2` reads the child's `rec_final_state01*` set and writes
  `rec_final_state02_pproc.mrc`.
- The delivered set is read and never written: a replay with another `bfac` or with `mirr=no` leaves the
  final's displays, which the record describes, as they are. Only a run with `mkdir=no` inside the final's own
  directory, under the record's state, replaces them.

## 8a. Class-average volumes

Volumes reconstructed from class averages (`solve3D_cavgs`, its `cavg_ini=yes` initializer, and
`refine3D_states_cavgs`: their stages and their finals, `particle_final=.false.`) are filtered, never
postprocessed: no FSC weighting, no B-factor, no display (ruling C1 of the note above). Their
refinement runs with `postprocess=no`. A solve3D_cavgs stage keeps `recvol_stateSS_stageNN_lp.mrc`, the state map
low-passed at the stage's limit (`save_stage_volumes`); the final keeps `rec_final_stateSS_raw_lp.mrc`, low-passed
at its FSC=0.143 resolution. Standalone `postprocess` on a class-average volume (the project's `vol_cavg`, or a
`volN` naming that file) writes only `<volume>_lp.mrc`, low-passed at `lp=` or else at the FSC=0.143 resolution
of the state's FSC.

## 9. What remains SIMPLE's

SIMPLE uses its automatic density envelope as the mask and applies half the fitted B to the final display.
Other conventions include zero automatic B at 5 Å or coarser, no MTF division and
`get_resolution`'s scan starting at shell 2 or 3 when the first shells are below the threshold.
SIMPLE writes one display in the soft sphere of `mskdiam`, where RELION writes an unmasked
map and one times its mask (maintainer, 2026-12-09). Nothing is added to this list without a ruling of the
maintainer.

## 10. Tests

- `simple_test_exec test=lib_reconstruction suite=fractional_reconstruction`: the native fixtures (records
  against independent shell sums, planted faults, the window of the working solve, the no-mask fallback), the
  replay of the displays and its refusals, the output set and its stale names; the `automsk=nu` final after an NU
  iteration at half the native box (`nu_envelope`, the mask the resampled iteration envelope, the support the
  density final's `M`, both regularized halves on the recorded curve, the same final under both `envfsc` values),
  the ML final on the sphere and the `nu` final without a recorded envelope.
- `test=cont_refine3D_1jxy suite=envfsc`: the `nu` final after `refine3D_auto refine=cont`, in shared memory and over two
  parts. `test=solve3D_addon suite=nu_final`: an add-on's final measures in its last refinement's envelope, with
  and without a cropped last stage.
- `suite=postprocess` checks the full-band B fit against independent shell sums, half the planted B on the
  automatic display and the explicit-B display recipe on constructed curves.
- `unit_reconstruction suite=fsc_phase_repeatability`: the corrected FSC, its guards and its seed.
- `test=cont_refine3D_bench suite=final|final_planted`: the truth and planted-cutoff measurements on the 1JYX
  fixture (measure-only).

## 11. Code Map

| Step | Owner |
| --- | --- |
| The final command, one per particle final | `calc_final_rec`, `prep_final_rec_cline` (`src/main/refine3D/simple_final_rec.f90`) |
| The kept NU envelope (`automsk=nu`) | `retain_final_nu_envelopes`, `read_final_nu_envelope` (`src/main/volume/simple_final_halfmaps.f90`) |
| Snapshot, full-box pair, window, working pairs | `rec3D_master_exec`, `solve_final_pairs` (`src/main/strategies/parallelization/simple_rec3D_exec.f90`) |
| The ML prior's window against the support | `check_final_prior_window` (same file) |
| Mask, curves, record, validation, set | `simple_final_halfmaps` (`src/main/volume/`) |
| Corrected FSC | `phase_rand_fsc`, `correct_phase_rand_fsc` (`src/utils/filter/simple_fsc.f90`) |
| Displays and B | `write_final_displays`, `final_bfac_fit` (`src/main/volume/simple_vol_pproc_policy.f90`) |
| Publication | `write_final_rec_outputs` (`src/main/solve/simple_solve3D_utils.f90`), `publish_final_fsc` |
| Replay | `postprocess_final` (`src/main/strategies/parallelization/simple_postprocess_strategy.f90`) |
