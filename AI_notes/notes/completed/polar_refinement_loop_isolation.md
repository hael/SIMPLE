# Polar refinement loop isolation

Implemented 2026-12-01 on `4a030ddcd`, compared with a fresh build of the last
healthy commit `54ce3e098`, with the same diagnostic instrumentation applied.
The working-tree changes retain the float32 kernels and PFTC memo layout.

## Contract and implementation

The fixture simulates 512 particles from the existing asymmetric Gaussian
phantom (C1, box 64, 2 A/pixel, SNR 1), with varying CTF, nonzero native-pixel
shifts and fractional in-plane angles. Truth directions lie on the 128-view
polar bank. Planted errors are 2 native pixels and a 12-degree SO(3) increment.
The truth map is generated independently of reconstruction.

Five cases run five complete `refine3D_strategy` iterations at both box 64 and
Fourier-cropped box 44. They use production particle preparation, polar
matching, pose commit, gridding with ML regularization, volume assembly and
canonical sigma2 updates. The first reference is truth; subsequent references
are the reconstructed maps. No reference centring or automasking changes the
known coordinate frame. Sampling is full, with both halves present.

| Case | Orientations | Shifts | Neighborhood |
|---|---|---|---|
| `shifts` | frozen | refined | nearest truth direction |
| `orientations` | refined | frozen | geometric cone, 25 degrees |
| `coupled` | refined | refined | geometric cone, 25 degrees |
| `coupled_state` | refined | refined | standard `prob_neigh_mode=state` |
| `orient_state` | refined | frozen | standard `prob_neigh_mode=state` |

`refine=shift` is the constrained diagnostic: all stored Euler coordinates and
the state are retained; the normal joint objective optimizes two translations
at a collapsed angular bound. It uses the nearest polar bank direction, hence
the exact bank views in this fixture. It requires stored orientations and a
positive shift bound, and rejects `pose_cont=yes`. It does not draw a shift
map. Both coupled cases start with `shsig=-1` to exercise the disk-to-window
transition. The fixed-shift cases use `trs=0`.

Per-iteration checks cover finite poses, unchanged frozen coordinates and
population, committed sigma2 generations advancing by one, and replacement of
the initial reference. Truth metrics include median/RMS shift and rotation
errors, fraction within 5 degrees, shift movement and map correlation. Final
recovery is asserted against the profiled limits below; shuffled poses must
fail those limits. `pose_errors.tsv` retains every particle's error at every
iteration, so a median cannot hide a tail. Fixture files are removed on success.

## Observed results

20 seed offsets, four threads, macOS / GNU Fortran 16.2 Release; all ten cases
completed for all seeds. Ranges below combine both box sizes (40 runs per row).

| Case | Final median shift error, px | Final median angular error, deg | Fraction within 5 deg |
|---|---:|---:|---:|
| shifts | 0.0703–0.0847 | frozen | 1.000 |
| orientations | frozen | 0.700–0.915 | 0.979–0.998 |
| coupled | 0.0736–0.1136 | 0.207–0.276 | 0.945–0.984 |
| coupled_state | 0.0657–0.0881 | 0.287–0.459 | 0.840–0.930 |
| orient_state | frozen | 0.700–0.885 | 0.984–0.996 |

The isolated translation control recovers 2 pixels to about 0.036 pixels in
the first iteration and about 0.076 pixels after five. Cropping does not
introduce a scale/sign problem. The first probabilistic orientation update
can increase error from the planted 12 degrees; subsequent updates recover.
The unrestricted coupled search retains a much larger orientation-error tail
than the same search with shifts fixed. Its final map correlations remain
0.986–0.989, illustrating why a map/median score alone misses that tail.

Fresh `54ce3e098` comparison, seed offsets 0, 1 and 2: **every recorded
per-iteration pose/recovery metric agrees with `4a030ddcd` at the report's
precision**. Of 730 common metrics per seed, only 2, 3 and 2 map correlations
differ, each by at most 1e-7. Both builds use the same compiler, Release flags,
and numerical-library binaries. The old build is a separate local clone,
not the previously retained pre-commit executable.

A final matched four-thread rerun with the recovery assertions and per-particle
trace enabled also passes on both builds: their entire `pose_errors.tsv` files
are byte-identical (30,720 particle/iteration rows each). This is equality of
the recorded per-particle error traces, not a claim of binary map identity.

Thus the coupled-search tail is reproducible, but it predates the reported
regression. These simulations do not reproduce a new float32 refinement stall.
They do not establish the cause of the incorrect experimental streptavidin
maps: this fixture is C1, full-update, fixed-band local refinement, not the
complete D2 staged solve3D/fractional-update history.

## Recovery limits and review

The [200 final case records](../data/polar_refinement_loop_profile.tsv) retain
the profile. Limits follow test-environment policy 6.2 (robust spread = 1.4826
MAD, or range/4 when MAD is zero), without loosening any failed floor:

| Metric | Required admissible bound from the profile | Adopted bound |
|---|---:|---:|
| median shift error, active shifts | ceiling >=0.11920 px | <=0.20 px |
| median angular error, active angles | ceiling >=0.93041 deg | <=1.25 deg |
| within 5 deg, geometric fixed-shift | floor <=0.97232 | >=0.97 |
| within 5 deg, geometric coupled | floor <=0.93518 | >=0.93 |
| within 5 deg, standard coupled | floor <=0.82392 | >=0.80 |
| within 5 deg, standard fixed-shift | floor <=0.97623 | >=0.97 |

Shuffled final medians are at least 1.416 px and 41.803 degrees, comfortably
outside the recovery bounds. The standard coupled floor records its observed
weakness; it is not a claim that every particle converges correctly.

Review caught two fixture issues before profiling: the small fixture needs
`nspace_sub=nspace`, and frozen coordinates must be compared with their loaded
representation, not another Euler serialization round trip. The shift-only
commit now leaves angles untouched rather than rewriting the same Euler
values. The default joint solver's angular neighborhood remains unchanged;
only an explicitly collapsed angular bound selects the new behavior. A fast
test covers the non-grid fixed angle and known-shift recovery, and parameter
tests cover positive/zero bounds and the forbidden angular follow-up.

## Running and validation

No CTest process entry or budget changes: this is an explicitly selected
sub-suite of `simulated_workflow`:

```sh
mkdir -p build/test_runs/polar_refinement_loop
cd build/test_runs/polar_refinement_loop
../../bin/simple_test_exec test=simulated_workflow suite=refinement_loop nthr=4
```

Use `seed_offset=0` through `19` for the profile. `metrics.tsv` and
`pose_errors.tsv` are written to the invocation directory. Production arithmetic
is used throughout; no double-precision replacement branch is introduced.

Observed validation: incremental Release build/install, focused joint-objective
tests (338 assertions), reversed full PFTC area (8,075 assertions), the full
fast gate (15/15; 65.0 s, warning-only 60 s overrun), source-header, test-registry,
CLI-chain and FLEX-DAG checks. The 20-seed profile satisfies every adopted
recovery floor. Final four-thread and one-thread runs pass every recovery and
feedback check. Their particle traces differ; the one-thread run is a separate
correctness check, not a cross-thread identity result. No Linux/BOX execution
was performed.
