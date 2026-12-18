---
name: simple-main-pftc
description: Use when working in SIMPLE's src/main/pftc subsystem, including the polarft_calc type (polar Fourier references and particles, memoised FFT terms, cc and Euclidean objectives and their shift gradients, the rotation samplers and keyed posterior draws of the probabilistic searches, per-thread work buffers, reference I/O), the polar shift maps, the gradient shift search pftc_shsrch_grad used by the 2D and 3D alignment workflows, and the continuous view cost polarft_cont_calc with its GPU device (pftc_view_device) and the lockstep view solves (pftc_view_lane).
---

# `src/main/pftc`: the polar Fourier calculator

Owns `polarft_calc` (`build%pftc`): polar references and particles, their memoised transforms, the
cc and Euclidean objectives with their shift gradients, the in-plane draws, the polar shift maps and
the shift search of one pair (`pftc_shsrch_grad`). It scores pairs; it does not decide which
references a particle sees, how particles are sampled or what goes into a probability table: that
is `strategies/search`. Sigma2 is estimated in `sigma2/`; polar sections are cut by `image/`
(`simple_image_polar`, `simple_projector*`), batched by `simple_projector_pft_batch.f90` here.

## Rules

Silent ones first: nothing reports these.

- Memoise before scoring, outside any parallel region. Order: `new` -> references
  (`set_ref_pft`/`polarize_ref_pft` per half, or even then `cp_even2odd_ref`) -> `memoize_refs` ->
  particles (`reallocate_ptcls`, `set_ptcl_pft`/`polarize_ptcl_pft`) -> `memoize_ptcls` -> score ->
  `kill`. Every particle write bumps a generation that `memoize_ptcls` records; the scorers that read
  the memo stop on a stale one (`check_ptcl_memo`; the `_for_rot_8` kernels read the particles, not the
  memo, and do not check). `memoize_*` inside an OpenMP region stops (`THROW_HARD`).
- When the sigma2 spectra change, call `memoize_sigma2_weights` before scoring (`prep_sigmas_objfun`
  does after `read_global`): the particle self-term `wsqsums_ptcls` is refreshed only there. The
  Euclidean scorers stop without weights or on spectra newer than them (`check_euclid_weights`: the
  owner's `spectra_gen`, given to `assign_sigma2_noise` by `esig%new`). A
  normalisation that restores the residual by the "+1" identity must use `wsqsum_ptcl_now`, or the
  loss is unbounded below and exp(-loss) scores exceed 1.
- Mutable work arrays are per OpenMP thread, indexed by `omp_get_thread_num() + 1` and sized by the team
  in use at `new` (`omp_get_max_threads()`): `heap_vars(ithr)`, the FFTW buffers `cmat2_many`,
  `cmat_joint_many`, `crmat_many`, `crmat1_many`, `crvec1`, `drvec`, and the shift-map work `smwork`
  (sized like `crvec1`; a team that grew after `new` stops). Keep the thread index local to the call. New scratch goes into these buffers,
  never into a module variable, a per-call allocation in the score loop or an internal procedure
  (heap trampoline).
- Load before evaluate, on one thread. `load_ref_aln_8(iref, iptcl)` copies the reference into the
  thread's buffer; `gen_corr_for_rot_8_aln` and `gen_corr_grad_for_rot_8_aln` evaluate against that
  copy and stop on an index or half mismatch; `pftc_shsrch_grad%minimize` does the load. Shift maps
  likewise: `gen_shiftmap`, then `shiftmap_mode` (or the private `shiftmap_draw`) on the same
  thread; `shiftmap_cross`, `shiftmap_objfun_grid` and the other private bindings marked "test hook"
  have no production caller and serve the kernel's tester. The loaded state spans a whole
  minimisation: no nested parallel region or untied task inside it.
- The shift-map kernel (`gen_shiftmap_kernel`) sums the shells of an order as one `sgemm` over the magnitudes
  that keep it, in row blocks of m·n·k below `SGEMM_ONE_THREAD_MNK` (`simple_linalg`), so a pair's map has the
  same bits on any thread, team or serial caller; keep new BLAS calls there under that bound. Its Bessel weights
  are remade only when the shell weights change bits (`wj_from`). Its arithmetic is not frozen (ruling
  2026-11-23): a change is judged by the kernel's tester, the bench's team identity and `simulated_workflow`, and
  re-baselines the estimated-plan identity files of `polar_matching_bench suite=shiftmap`.
- The tables' distance conversion and the shift map's cell scoring sum in single precision; what they
  decide (minima, the selected cell) is double (checks `test_dists_single_precision`,
  `test_cell_scoring_single_precision`). The shift search's Euclidean kernels stay double: float32 terms
  cost L-BFGS-B about 9 % more evaluations and its recovery after the in-plane callback changes the
  rotation (`test_grid_ptcl_search`).
- References are stored per half (`pfts_refs(:,:,iref,ieo)`) and picked by the particle's `iseven`;
  sigma2 is two spectra, one per half.
- Shift matrices span only the searched shells `kfromto(1):kfromto(2)` (`gen_shmat4aln_8`; the
  single-precision `gen_shmat4aln` is converted from it on those shells only).
- The probability tables score a reference with the posterior in-plane draw (`gen_posterior_val`,
  `gen_posterior_val_bank`: the Euclidean row over every rotation, `draw_posterior_row` at
  `ptcl_posterior_temp`, objfun=euclid only). Its variate is keyed on the calculator's scope, the
  particle and the reference (`RND_FAM_INPL`), so a pair draws the same rotation on any thread, batch or
  part. The table sets the scope in each fill (`set_rnd_scope(prob_rnd_scope(...))`), `kill` drops it,
  and a draw without one stops. `shiftmap_draw`'s disk draw is keyed the same way (`RND_FAM_DISK`);
  production calls only `shiftmap_mode`, which draws nothing. `gen_euclid_dists(_bank)` return the row
  without the draw (bench, testers). The SHC samplers (`sample_bounded_dists`, `sample_power_dists` in
  `simple_eul_prob_tab_utils.f90`, the probability tables' shared routines, used by the classic `*_smpl` and
  `neigh` routes) take distance arrays filled in the thread's buffers and draw from the thread's `ran3`
  stream.
- `gen_sect_euclid_inframe` is the view cost of `polarft_cont_calc%eval`: the raw Euclidean loss of a section
  cut in the particle's frame (at the ring positions turned by the rotation index, so nothing is interpolated
  along the ring), with the gradient and the Gauss-Newton matrix in (shift x, shift y, rotation index, tilt x,
  tilt y). Every evaluation cuts its own section; the thread's cached grid section serves only `sigma_contrib`
  (`gen_sigma_contrib_sect`, which is `gen_sigma_contrib` against a supplied section). `polarft_cont_calc`
  (`build%pcont`) holds pointers to `pftc` and a `cartft_calc`: renew it with `pftc`, build its calculator on
  `pftc`'s box, and call `set_view_ref` before a solve, on the solving thread.
- The view cost's GPU form: `polarft_cont_calc` holds `class(pftc_view_device), allocatable :: device`
  (allocated, it is the GPU route). Order: `adopt_device` after the reference volumes are read (it loads them,
  `cartft_calc%ref_window`) -> `load_device_ptcls` for each prepared batch -> `eval_many`, outside any
  parallel region (the library is called from the primary thread; without a device it runs its own team).
  The host cost is the definition: the device sums a shell in float32 and the host reduces in double, so a
  committed pose moves by about 1e-5 degrees. A refusal after adoption warns and drops the device, or stops
  when the route is required.
- A view solve has two drivers that must stay one: the blocking `pftc_shsrch_grad%minimize_joint` and the
  lane (`begin_view_lane`, `pftc_view_lane%supply` a round, `finish_view_lane`), which share `joint_setup`,
  `joint_outcome` and the shift prior (`view_prior_terms`). Change them together: `test_view_lane_identity`
  holds a lane evaluated by the host bit for bit against the blocking solve.

## Where to start

- `simple_polarft_calc.f90`: the type, `heap_vars` and every interface. Bodies are in submodules:
  `_core` (new/kill, setters), `_memo` (memoised transforms, sigma2 weights, shifted-particle bank),
  `_corr` (objectives, gradients, samplers, `_aln` evaluators), `_geom` (shift matrices, rotation,
  mirroring), `_shiftmap` (a pair's shift maps over every rotation), `_access`, `_ctf`, `_ops_io`.
- `simple_polarft_cont_calc.f90`: B-spline sections cut in the particle's frame with their pose derivatives, the
  tilt chart and the 5-variable cost of the continuous view refinement (`cont_view`), on the host or its device.
- `simple_pftc_view_device.f90` (the port), `simple_pftc_view_device_factory.f90`,
  `mlx/simple_pftc_view_device_mlx.f90` (the kernel): the view cost on the GPU. `simple_pftc_view_lane.f90`: one
  view solve stepped between evaluations (`lm_state`), so a batch's solves share a device call a round.
- `simple_polar_shiftmap.f90`: one pair's shift-dependent cross term over a disk of shifts
  (Fourier-Bessel tables, driven by `_shiftmap`).
- `simple_pftc_shsrch_grad.f90`: the L-BFGS-B shift (or joint shift and in-plane) search of one pair and the
  Levenberg-Marquardt view solve (`minimize_joint` in view mode, or as a lane); its `kill` deallocates the optimiser.
- Callers that show the order: `strategies/search/simple_matcher_pftc_prep.f90` (2D references),
  `simple_matcher_ptcl_batch.f90` (particle batches, sigma2 weights), `simple_shiftmap_srch.f90`.

## Tests

- `build/bin/simple_test_exec test=unit_pftc_align2D3D` (about 12 s; `suite=` runs one of: polar
  correlation, polar shift map (the mechanics), polar shift map kernel (the calculator's
  kernel, a submodule tester of `simple_polarft_calc`), continuous in-plane, refine3D in-plane state, the 2D and 3D
  probability tables, sigma2 state and bootstrap, ...). The testers are here and in `strategies/search`; the polar
  continuous view tests run in the continuous in-plane suite, the view device's among them (against the host's
  cost and through the batch pipeline; skipped without MLX or a usable GPU).
- New OpenMP code: repeated runs at many threads, not only the one-thread identity; for the tables'
  draws `test=polar_matching_bench suite=fills` (threads, batches and parts give identical entries).
- Never judge a step, scale or stop rule of the shift searches on the fills' synthetic particles: there the
  shift Gauss-Newton matrix is ~23x stiffer than the exact Hessian, on bgal 1.1-1.4x. Judge on a real solve3D.
- Kernel speed or layout: `test=polar_matching_bench` (timings and identity checks, a dump of the
  production kernels' distance vectors for comparing builds).
- A dense-table shift search divides, on bgal's cells at one thread on x86, into the all-rotation scans
  (~41 %), the cost-and-gradient kernel (~39 %), the shift matrix (~14 %), the optimizer with its calls
  (~4 %) and the rest (~2 %) (`polar_shift_search_host_cost_report.md`). The kernel's code generation
  decides its last bits: even exact double copies of its operands changed 5 of 8,000 searches, so judge an
  edit there on `polar_matching_bench suite=shsrch`'s six-thread record file
  (`polar_matching_shsrch_t6.bin`), not the one-thread one alone.
- A change in scores moves alignment: run `test=simulated_workflow`. Its map correlation is a
  robustness profile (1-2 misses in 20 runs is normal), so one run shows breakage, not improvement.

## See also

`AI_notes/policies/3D/refine3D_policy.md` (shift search of the tables, continuous in-plane),
`AI_notes/policies/mlx_backend_policy.md` (the seam; section 10, the view cost's GPU route),
`AI_notes/policies/2D/solve2D_policy.md`, `AI_notes/notes/completed/polar_shift_search_performance_refactoring.md`;
skills `simple-refine3d`, `simple-solve2d`.
