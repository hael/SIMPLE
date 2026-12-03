# PCG-only reconstruction: report on Parts A to C

Plan: [pcg_only_reconstruction.md](pcg_only_reconstruction.md) (its Progress entries hold the per-phase detail).
Base: `a655468c2`. Run: 2026-12-02, one interactive session, nothing committed. Part D (Phases 13 to 16) is not
part of this report.

## 1. What was learned

1. **FLEX is better on the PCG lattice, not just equal.** On `flex_pca_blobs` the leading eigenvolume's
   correlation with the truth rose from 0.932 / 0.899 (shared / distributed, Part A tree) to 0.980 / 0.979,
   label accuracy from 0.9905 / 0.992 to 0.9955 / 0.9965, and the agreement of the shared and distributed
   latents from 0.689 to 0.978. Most of the gain came with the projection alone (Phase 8: 0.976 / 0.978,
   0.928). Evidence: Phase 11's table.
2. **The old E-step and M-step saw two different forward models.** The gridding E-step gathered the
   volume's native transform without deapodization (an apodized projection) while the PCG M-step solved
   against the exact Fourier samples. The one operator `S` (the KB gather on the padded lattice of `u` divided
   by the deposition envelope) is the transpose of the M-step's right-hand side to 3e-6 (tolerance 6.9e-4,
   frozen from the operator test's symmetry check), equals `gather_plane` bit for bit, and is the same on a
   forced team. Phase 7 (a), Phase 8.
3. **A padded-lattice preconditioner needs both of the single-volume rules or CG stalls.** Without the
   native Nyquist-ball band limit on both sides (the crop smears the padded spectrum past the native ball)
   and without leaving unmeasured components out of the Krylov space, the operator test did not converge;
   with them it converges in 5 iterations to 6e-4 where the gridding preconditioner took 16 to 8e-4. In
   production the second rule matters most: just past the plane band the sampling profile H is small but
   above its floor, so the cross-FSC ridge there is near zero, and `1/ridge` stalled every ridged solve at
   relative residual 0.998 (CG step 3e-9). That failure took `flex_pca_blobs`' 360-particle class-average
   route to one state before the fix. Phase 9.
4. **Two iterations from zero suffice for the M-step.** The production solves now reach a relative
   residual of 0.06-0.08 in two iterations from zero; the old ones reached about 0.07 in four from the
   per-voxel warm start. The common budget of 2 (ruling) holds.
5. **A latent defect at the Nyquist rim.** FLEX's plane sample disc `n(n+1)` overshoots the padded
   lattice's wrap table by one index when a plane's band reaches Nyquist; `accumulate` and
   `accumulate_rhs` had it too, hidden because no fixture's band reaches Nyquist. The disc is now capped at
   the lattice's `R^2` on both sides. Phase 8.
6. **`simulated_workflow_6vxx` fails on the base too.** Its solve3D map gates fail identically on
   `a655468c2` (0.455 to truth, FSC=0.143 49.9 A, 73 particles picked from 16 movies): a base failure, and
   the class-average route is exercised by no entry. Checkpoint A.

## 2. What changed, phase by phase

188 paths against the base (`git diff -M --stat a655468c2`: 164 modified, 12 renamed, 4 added, 8 deleted;
+9,625 / -16,624 lines).

- Part A (Phases 0 to 6; checkpoint A, 136 files): the add-on chains, the class-average stages and the
  fraction export on PCG; every caller on PCG; the selector, the gridding assembly (`volassemble`), its private
  program and the two backend keys deleted; `maxits_pcg`/`pcg_mskfile` renamed `maxits_rec`/`mskfile`; the
  artifact names `rec_raw_state*`, `rec_trail_state*`, `<vol>_support.txt`; postprocess never masks; documents
  and skills.
- Phase 7: reading only (operator conventions, inventory, the frozen tolerance).
- Phase 8 (20 FLEX files, 2 new modules): `volume/simple_rec_samples.f90`, `flex/fit/simple_flex_lattice_volume.f90`;
  every projection on the new gather; the solve hands back `u`; the data-free initializer in an `image`.
- Phase 9 (11 files): the M-step on the packed kernels and right-hand sides only; the preconditioner, floors,
  Tikhonov term, ridge and H from `kpk`; zero start at `maxits_rec`; the part codec; the flex budget
  constants deleted; `PCG_RHO_SAMPLED_FRAC` moved to `simple_pcg_solver`.
- Phase 10 (8 files): the gridding `reconstructor` and its tester deleted; the half-set and sparse testers lose
  their gridding arms; the 1JYX fixture on PCG.
- Phase 11: runs only.
- Phase 12 (110 files rewritten, 15 renamed): decision 30's names; the FLEX and volume documents and
  skills; the bench report's backend field.

## 3. Decisions taken under delegation

- `S` is defined as the transpose of the right-hand side up to the fixed constant `padf^2 box^3` (the `pf^2` of
  the deposit and the unnormalized inverse transform); the adjoint check is stated with it. Phase 7.
- The preconditioner follows `reconstructor`'s `finalize_density_accum` in full (padded shells, means over
  sampled voxels, the floor added, the measured threshold `PCG_RHO_SAMPLED_FRAC`, unmeasured components out),
  read from decision 24's "as reconstructor_pcg applies its own"; the Tikhonov term keeps decision 24's native
  shells. Phase 9.
- The data-free representatives drop the inverse-KB multiply (the deapodization is inside `S`). Phase 8.
- The model volume owns its own lattice geometry (a few kB), so no call site passes a lattice. Phase 8.
- The pair merge's H is harvested once from the summed kernels (equal to the sum of the two halves' H). Phase 9.
- The renames: an explicit map for decision 30's rows, then `pcg` -> `rec` in every other identifier
  ("`rec_` in its place"); the engine's entities, bare "PCG" in prose and dated file names are kept. Phase 12.
- The bench report's `rec3D backend` line and argument went with the selector. Phase 12.

## 4. Deviations from the plan

- `test_mstep_toy` was deleted in Phase 9, not Phase 10 (Phase 9's `rg` exit covers the testers).
- Stage 11 of `test=rec3D_solve` (was `pcg_recon`) was kept: it compares FLEX's plane preparation
  (`prep_imgs4rec`, kept by decision 20) with PCG's, two live paths; only its wording changed.
- The sparse tester's relative assertion against gridding went without a replacement floor (ruling 16 forbids
  deriving one); the beyond-Nyquist bound and the budget stay.
- The Phase 9 gate's rerun and Phase 11 ran on the tree with the Phase 10 deletions (which touch no FLEX
  production code); one diagnosis pass found and fixed this edit's defect (section 1, item 3).
- Files changed outside the table: `src/main/opt/simple_pcg_solver.f90` (the moved constant),
  `src/main/strategies/search/simple_matcher_3Drec.f90` (the bench field),
  `src/main/strategies/parallelization/simple_rec3D_service_tester.f90` (a message), the five FLEX state and
  merge files of `flex/run` and `flex/states` the rename map touched, `scripts/plot_refine3d_bench.py` (locals),
  `doc/how2s` and `cmake` files the rename map touched where they named a renamed entity.
- Part D was not started.

## 5. Evidence against the baseline

| Gate | Part A tree (Phase 7) | final tree (Phase 12) |
| --- | --- | --- |
| fast gate | 15 of 15 | 15 of 15 (Release); 15 of 15 (Debug, in a copy) |
| `test=units` | 25,912 (Phase 5) | 25,912 of 25,912 (Release and Debug) |
| `lib_reconstruction` | 4,537 of 4,537 | 4,531 of 4,531 (six gridding-control assertions removed) |
| `lib_heterogeneity` | 44 of 44 | 48 of 48 (the four gather checks at box 64 added) |
| `lib_cart_align3D` | pass | 52 of 52 (1JYX exact-pose PCG map to truth 0.977) |
| `unit_heterogeneity` | pass | 177 of 177 (adjoint 3.0e-6, negative control 0.90, bitwise, team) |
| `flex_pca_blobs` | pass | see Phase 11's table and section 7 |
| `multistate_workflows suite=states` | (not run on Part A) | pass: ARI 1.000, accuracy 1.000, rotation error 1.23 deg |

Spreads: `flex_pca_blobs` is one run per tree (its profile median label accuracy is 0.99); the improvements in
section 1, item 1 are larger than the Part A tree's own shared-distributed spread (0.9905 vs 0.992).

## 6. Left open for the maintainer

- Reported, not gated: the PCG preconditioner's iteration counts in production FLEX on real data; the peak
  memory of FLEX at a production box (a model volume's padded transform is about 67 MB at box 128, against
  the expanded lattice's 10 MB; `flex_pca_blobs` rose from 8.77 to 9.10 GiB).
- Data-dependent: FLEX on real data (the forward model changed, section 1 item 2); the class-average solve3D
  route (`cavg_ini=yes`, `solve3D_cavgs`) and the stream's p03/p07 3D jobs; `refine_tomo`;
  `fractionate_model` on real movies; distributed solve3D. (`solve3D_chunks` was removed on 2026-12-03 at
  the maintainer's request, and the gridding helpers left without a user, `prep3D_inv_kbenvelope4mul`,
  `kb_stencil_inv_envelope_1d` and `deapodize3D_inplace`, the same day.)
- `simulated_workflow_6vxx` fails on the base (section 1, item 6).
- Part D: Phases 13 to 16 (the accumulation work of the superseded `shared_lattice_accumulation.md`). Closed on
  2026-12-03: Phase 15 is delivered by `doc/implementation_notes/completed/pcg_worker_accumulation.md`, the rest is
  taken over by `doc/implementation_notes/planned/accumulation_x86.md`.

## 7. Commit message

```text
Reconstruct by PCG only; FLEX on the PCG lattice

Remove the gridding reconstruction and the rec_backend/rec_states_backend
selector: every program reconstructs through the PCG worker and master
(rec3D_worker_exec, rec3D_master_exec). The solve3D_addon frozen and carried
sets, the class-average stages and the fraction export run on PCG;
volassemble and its private program are deleted; postprocess never masks.
Keys maxits_pcg and pcg_mskfile are maxits_rec and mskfile; artifacts are
rec_raw_state*, rec_trail_state* and <vol>_support.txt.

FLEX projects the mean and basis through one operator S, the KB gather on
the padded lattice that is the transpose of the M-step's right-hand side
(rec_samples, flex_lattice_volume), and solves its M-step from zero at the
common maxits_rec on the pair kernels alone, preconditioned by
reconstructor's density rule. flex_pca_blobs: label accuracy 0.9955/0.9965
(was 0.9905/0.992), leading eigenvolume to truth 0.980/0.979 (was
0.932/0.899).

Names drop pcg where it told the backends apart (reconstructor,
rec_lattice, simple_rec3D_exec, flex_coupled_op, entries rec3D_solve,
rec3D_frac_update, rec3D_accum_bench, rec3D_precond_bench).

Remove solve3D_chunks (its commander, chunk plan, program and policy) and
the gridding helpers left without a user (prep3D_inv_kbenvelope4mul,
kb_stencil_inv_envelope_1d, deapodize3D_inplace).

Plan and report: doc/refactoring_notes/completed/pcg_only_reconstruction*.md
```
