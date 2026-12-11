# MLX reconstruction policy

This policy covers the kernel PCG route in the reconstruction master for `reconstruct3D`, `refine3D` and `solve3D`.
The [MLX backend policy](mlx_backend_policy.md) describes the shared build, code boundaries and polar matching.
The [reconstruct3D policy](3D/reconstruct3D_policy.md) defines the reconstruction operator and scheduling.

## Route selection

`mlx=no` (default) runs on the CPU and skips the GPU probe. `mlx=auto` tries the GPU and logs the reason for a CPU
fallback if the build, device, memory budget or startup trial cannot support the step. `mlx=yes` requires the
MLX build and a successful GPU preflight. After the route is selected, an execution failure stops the run under
either GPU key. The reconstruction master and matching parts each select a route for their own workload.
Atomicity-prior fits and re-solves always use the CPU.

## Kernel PCG reconstruction

Workers scatter and write raw accumulators on the CPU. The master reduces them in order and computes shell statistics, support and prior coefficients.
It checks the largest single GPU buffer and reserves 128 bytes per padded voxel for the live FFT and solve working set.
Before selecting the GPU it evaluates a forward and inverse transform at the requested size.

The cache holds reusable allocations. Its target is twice the live estimate. The shared budget accounts for eight native float32 volumes
and two padded real half-spectrum diagonals for one half. The cap also fits in the share left after the full live allowance.
An exact fit permits zero cache. If capacity is unknown, the shared 256 MiB cache floor bounds the target.
At native boxes 128 and 256 with twofold padding, the targets are 4 and 32 GiB. The master logs the padded side and chosen cap in bytes and restores the previous MLX cap at teardown.

## Execution and diagnostics

The master drives the GPU half-maps sequentially. It offloads the RHS inverse FFT, kernel deapodization and FFTs, ML shrink, the normal operator, preconditioner and PCG vector updates.
The host retains the finalized spectra and RHS for diagnostics and replays. The shared scalar driver combines float32 x-line reductions in host double precision.
Each half's diagnostics records its actual compute route, pair scheduling and thread count.

## Validation

`simple_test_exec test=gpu_route suite=pcg_reconstruction mlx=yes` requires GPU hardware.
It checks cache bounds, FFT and operator parity, a manufactured PCG solution and production half-maps from two simulated conformers.
On the M2 Ultra with Metal, the largest relative map L2 difference across ten outputs was `1.8964e-6`.
The phantom acceptance limit is `6e-6`, about three times that measurement. The reported Blackwell run on the PCG commit measured `1.5717e-6` with the required GPU route. [Workstation handoff](../for_developers/guides/blackwell_test_handoff.md)

The phantom forwards its requested `mlx` key to reconstruction and checks the recorded route for both halves of both states in the base solve and ML replay. On the M2 Ultra, `mlx=auto` selected Metal and reproduced the required route’s maximum error of `1.8964e-6`. With MLX compiled out, the same auto arm selected the CPU and all ten maps matched the CPU control exactly.
