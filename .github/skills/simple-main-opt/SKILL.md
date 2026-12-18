---
name: simple-main-opt
description: Use when working in SIMPLE's src/main/opt subsystem, including the optimizer abstraction, the factory and opt_spec (cost and gradient callbacks, limits, tolerances, the fun_self context), L-BFGS-B, Nelder-Mead simplex, differential evolution, the Levenberg-Marquardt adapter lm of the library engine simple_lm_solver, the rank-1 preconditioned conjugate-gradient engine of the PCG reconstructions, and the nonlinear conjugate-gradient engine of reconstruct3D_wave.
---

# `src/main/opt`: minimisers and the conjugate-gradient engines

Owns the minimisers behind `opt_spec` and `opt_factory` (`lbfgsb`, `simplex`, `de`, `lm`) and two engines on
a client's operator: `pcg_solve` (linear PCG) and `nlcg_solve` (nonlinear CG). `lm` is the factory's
adapter of the library's Levenberg-Marquardt engine, `lm_solve` in `src/utils/math/simple_lm_solver.f90`,
which the Cartesian pose solve (`cftc/`) also runs on; its contract is `lm_optimizer.md`. It owns no objective:
the cost, its gradient and the meaning and scale of `x` belong to the client (shift searches in `pftc/`
and `image/simple_ftexp_shsrch`, CTF fitting, `volume/simple_volpft_symsrch`, `quality/`; PCG:
`volume/simple_reconstructor`, `simple_rec_atomic_prior`, `flex/fit/simple_flex_pca_coupled_op`; NLCG:
`strategies/parallelization/simple_rec3D_wave_strategy`). A wrong result is usually the client's cost
or gradient: check those first.

## Rules

Silent ones first: nothing reports these.

- Order: `ospec%specify(str_opt, ndim, ...)` -> cost pointers (`set_costfun`, `set_fdfcostfun` or the
  `_8` set) -> `opt_factory%new(ospec, ptr)` -> per solve `ospec%x` (start)
  and limits -> `ptr%minimize(ospec, fun_self, lowest_cost)`; the result is `ospec%x`. `specify` starts
  with `kill`: it nulls the cost pointers and the callback and zeroes `x`.
- Every optimiser minimises: return a cost (a negated correlation), flip `lowest_cost` back.
- `ftol`/`gtol` differ by optimiser. Simplex and DE stop when the fractional cost range is below
  `ftol`. In `lbfgsb` they are the line search's sufficient-decrease and curvature constants; it stops on
  `factr` (relative decrease in machine epsilons) and `pgtol` (projected gradient), and `maxits` counts
  cost-and-gradient evaluations, not iterations. A client states its convergence through `factr`/`pgtol`
  and leaves the line search at its standard constants (`ftol=1e-3`, `gtol=0.9`, as the CTF fit does),
  unless a measurement says otherwise: the polar shift search keeps a strict line search (`ftol=gtol=1e-5`,
  stated at its `specify`), since the standard one fails there (more evaluations, line-search failures,
  larger shift errors; plan agent_friendly, phase 4). `opt_spec`'s defaults are `ftol=gtol=1e-5`.
- `x` is the start, the origin included; `ospec%nostart = .true.` (reset by `specify`) says there is
  none: simplex then draws a random start within the limits, DE keeps its random population. `lbfgsb` starts at
  `ospec%x` (copied into `x_8`; setting only `x_8` has no effect).
- Bounds: `lbfgsb` needs `limits` (`THROW_HARD`) and keeps both; DE clamps trials to them; simplex uses
  `limits` (or `limits_init`) only to place its vertices, the amoeba step is unbounded and the result
  can leave them. `specify('simplex')` stops without limits; DE reads them unchecked.
- Precision: `lbfgsb` works in double and calls `fdfcostfun_8`, else `costfun_8` + `gcostfun_8`, else
  the single pair on `x` rounded to real. Give cost and gradient in one precision: a mixed pair passes
  the `lbfgsb` check, then every evaluation returns f = 0, g = 0 with a printed error only. Simplex and
  DE take only the single-precision `costfun`.
- DE takes F and CR from `str_mode` (`specify('de')` sets `multimodal`) and the population size from
  `specify(npop=)`, else from the mode; the start replaces its first random member (all members are
  drawn first, so the random stream does not depend on it).
- `fun_self` is the client's object (`class(*)`), resolved in the cost by `select type` with a
  `class default` `THROW_HARD`. `opt_callback` runs at each accepted `lbfgsb` iterate, `x` updated, and
  may change the objective (the discrete in-plane angle of `pftc_shsrch_grad`); under `lm` it runs after
  each accepted step, `x` and `x_8` updated, and the objective is evaluated again there (counted).
  Under `lbfgsb` a callback that changes the objective leaves the old cost and gradient for the next line
  search; its recovery needs a cost resolved at tiny steps (why the polar shift search stays double).
- `lm` needs `set_fdfcurvfun_8` (cost, gradient and a symmetric positive semi-definite curvature, in
  double precision; `new` stops without it) and ignores the other cost pointers: a client that sets both
  runs under either solver. It starts at `x` (projected into `limits`), `limits` are optional, and on a
  bound a coordinate whose gradient points outward is frozen while the free step is clipped to the box.
  `maxits` counts iterations; `niter` is reported (`lbfgsb` leaves it 0). Its step control is the
  engine's (damping, the 0.25 acceptance ratio); its stops take L-BFGS-B's meaning of the spec's
  tolerances: both relative stops (predicted and accepted reduction) at `factr` machine epsilons of |f|,
  the gradient stop at `pgtol` on the free (projected) gradient; `ftol` and `gtol` do not apply. A
  minimum with a large cost needs a small `factr` (0 switches the relative stops off), else they end the
  solve before the gradient vanishes (L2 in `lm_optimizer.md`). A coordinate the cost does not depend on
  (zero gradient and curvature) takes a zero step (L6).
- Threads: a spec and an optimiser hold all their state (L-BFGS-B's saved locals live in the instance):
  one pair per thread, never shared (`minimize` writes `x`, counters and workspace). Simplex and DE draw
  random numbers: results depend on the seed and the thread.
- `opt_factory%new` allocates a new optimiser per call; the caller owns the pointer: `kill`,
  `deallocate` (as `image/simple_ftexp_shsrch`, `pftc_shsrch_grad`, `ctf_estimate_cost4Dcont` and
  `volpft_symsrch` do in their `kill`); a `kill` that only nullifies leaks the optimiser, and nothing reports it.
- `pcg_solve` needs `apply` and `precond` symmetric positive definite. Non-positive curvature returns
  `stop_reason='indefinite'`, `converged=.false.`, no error (one cold retry if `cold_restart` and the
  start was warm): the caller checks. `rtol <= 0` runs `maxits`. Contract:
  `AI_notes/policies/3D/reconstruct3D_policy.md`.
- `nlcg_solve` (contract: `AI_notes/policies/3D/wave_model_policy.md` 6.1): `indefinite` and `no_descent`
  return without error; `line_losses` compare only with each other within one iteration, not with
  `eval`; `project` must satisfy P^2 = P. Both engines stop (`THROW_HARD`) on a size mismatch.
  Linear PCG also throws on a nonpositive initial dot(r,z). NLCG returns `indefinite` for a nonzero
  projected gradient with a nonpositive preconditioned norm. The wave caller warns on zero accepted steps.

## Where to start

- `simple_opt_spec.f90` (spec, callback interfaces, `eval_*`), `simple_opt_factory.f90`.
  `simple_opt_lbfgsb.f90` is a legacy port (`goto`, state in `isave`/`dsave`): don't copy its style.
- L-BFGS-B's own work for two variables is about 0.3 µs an evaluation on x86 (its routines, the workspace
  zeroing, the floating-point state gfortran saves around the callbacks of a module that uses
  `ieee_arithmetic`), under 5 % of a polar shift search: not a target for speed
  (`polar_shift_search_host_cost_report.md`).
- Callers that show the order: `image/simple_ftexp_shsrch.f90` (`ftexp_shsrch_new`),
  `pftc/simple_pftc_shsrch_grad.f90` (pointers set after `specify`), `volume/simple_volpft_symsrch.f90`
  (one spec and optimiser per thread).

## Tests

- `build/bin/simple_test_exec test=unit_numerics suite=optimisers` (spec bookkeeping, L-BFGS-B, DE,
  simplex, `lm` L1-L6, PCG with cold restart) and `suite=nonlinear_conjugate_gradient`; all of `unit_numerics`
  takes about 2 s. Clients: `suite=shift_search` (`ftexp_shsrch`), `test=unit_pftc_align2D3D`.
- PCG engine: `test=rec3D_solve`, `test=lib_reconstruction` (its wave reconstruction takes about five
  minutes), `unit_reconstruction`, `unit_heterogeneity`.
- Each factory client's solver is one private constant (its testers run both): `lm` for the polar joint mode
  (`SHSRCH_JOINT_SOLVER`) and `quality_logistic` (`LOGISTIC_SOLVER`); `lbfgsb` for the polar shift mode
  (`SHSRCH_SOLVER`), `ftexp_shsrch` and the continuous CTF fit, which were slower under `lm` on noisy data
  (`lm_optimizer.md`, Phase 4). A change in `lm`, the engine, `lbfgsb` or the spec moves the shift searches: run
  `test=simulated_workflow`, a robustness
  profile (1-2 misses in 20 runs is normal), so one run shows breakage, not improvement.

## See also

Skills `simple-main-pftc`, `simple-main-volume`, `simple-modern-fortran`.
