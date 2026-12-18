# MLX reprojection policy

This policy covers the GPU route of the polar projection in the reprojection model that `refine3D` and `solve3D`
make once an iteration (the *model*: the polar sections of every reference direction, both halves, written for
the matching parts). The [MLX backend policy](mlx_backend_policy.md) describes the shared build, the key, the seam
and polar matching; the [MLX reconstruction policy](mlx_reconstruction_policy.md) the PCG master.

## Route selection

`mlx=no` (default) projects with the host's loop and makes no call of the GPU library. `mlx=auto` tries the GPU
and logs the reason for a CPU fallback. `mlx=yes` requires the GPU: a build without MLX, a node without a usable
GPU or custom kernels, or a device that cannot be made stops the run. After the route is selected, a failure of
the device stops the run under either GPU key.

The refine3D strategy selects the route once a model (`open_model_projector` in `simple_refine3D_strategy.f90`,
called by the shared-memory and the distributed master's model entries) and logs
`>>> REPROJECTION COMPUTE ROUTE <route and reason>`; on the GPU route it logs
`>>> REPROJECTION DEVICE <banks, bytes and seconds>` after the model. Only these two entries hand a device down.
The pose students and the testers that make a model project on the host under any key, and a Cartesian pass
makes no polar model.

## What runs where

The host reads, filters, pads, transforms and expands each reference volume as before. The device interpolates:
`fproject_polar_batch_opt`, handed a device, calls `device%project` in place of its own loop. The host then fills
the mirrored half of the directions and writes the model. The host loop is the definition. The device's kernel is
its arithmetic in float32: the window's polynomial from the same fifteen literals, rounding of a coordinate as
`nint` does, each axis normalized by its own sum, the 27 terms added in the host's order. Only the default
interpolation window has a device form; the factory refuses another.

The expanded volume of a half is sent once (its real and imaginary parts, without a host copy), the directions
are projected in tiles whose bank takes at most 256 MiB on the device, and each tile is fetched and copied into
the calculator's bank. Before the upload the host checks that every sample's window lies inside the expanded
volume, since the kernel has no bounds test; a volume above the device's largest buffer is refused. The device is
killed and MLX's cache cleared after every model, so nothing of it is alive while the parts match or the PCG
master solves.

## Code

| File | Role |
| --- | --- |
| `src/main/image/simple_projector_device.f90` | the port: `project`, `describe`, `kill` in plain arrays; the tile's bytes |
| `src/main/image/simple_projector_device_factory.f90` | makes the device or says why not; the one file of the class that tests `USE_MLX` |
| `src/main/image/mlx/simple_projector_device_mlx.f90` | the device: one kernel text with a short prefix a back end (Metal, CUDA) |
| `src/main/image/simple_projector_device_tester.f90` | the tests below |

The seam's rules are section 4 of the backend policy; `scripts/simple_check.py mlx_seam` holds them.

## Validation

`simple_test_exec test=gpu_route suite=projector_device mlx=yes` requires GPU hardware. On models of a
refinement's small, middle and large sizes (500 to 5,000 directions) it holds:

- a device's sample within 5.8e-5 of the host loop's, in units of eight times the sum of the sample's 27 absolute
  terms (measured on the M5 Ultra: 3.5e-7);
- at a *tie* (a rotated coordinate within 1e-4 of a half-integer, where float32 rounding may take either adjacent
  window) the same bound against the double-precision sum over the nearer window; ties are under 0.5 % of the
  samples (measured: 0.06 %);
- the same bits from a second projection and from tiles of other sizes; one state and two; mirrored and not;
- each refusal with its reason and the bank untouched: another window, a sample beyond the volume, a volume above
  the largest buffer, a bank too small;
- MLX's active memory zero after the device's kill.

Without MLX the suite checks the factory's refusal and the host loop against the double-precision sum. With the
key off the model is byte for byte the CPU route's.

## What was measured

On the M5 Ultra, beta-galactosidase (bgal) and streptavidin (strep), `solve3D` at seed 1 with 3 parts of 10
threads and `mlx=yes`, 2026-12-11. *Model seconds* are the master's record line `refine3D reprojection model`
summed over a run's iterations; the CPU projection's runs are of the commit before the device.

| | bgal, CPU projection | bgal, device | strep, CPU projection | strep, device |
| --- | --- | --- | --- | --- |
| model seconds a run | 25.15 and 30.71 | 12.90 and 13.30 | 9.22 and 10.17 | 6.18 |
| models a run | 94 and 99 | 92 and 94 | 98 and 102 | 88 |
| of which the device's uploads and fetches, kernels, host copies | | 1.4, 0.7, 0.1 | | 0.6, 0.35, 0.07 |
| final resolution at FSC 0.143, Å | 4.03 twice | 4.03 and 3.93 | 3.12 and 3.05 | 3.12 |

Every model of the three device runs took the GPU route. The host loop's projection was 20.9 s of a bgal run and
3.9 s of a strep run; the device does it in 2.2 and 1.0 s. What remains of the model is the host's: reading and
filtering the volumes, the padded transform and its expansion, the mirrored half and the write. A bank of bgal's
largest model (5,000 directions, 448 MB) takes 0.07 s on the device against 0.42 s on thirty host threads; at the
smallest model the two cost the same.

## Not validated

The kernel's CUDA text is written by the polar device's rules and has not been run on a card.
