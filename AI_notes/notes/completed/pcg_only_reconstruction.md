# PCG as the only 3D reconstruction backend

Status, 2026-12-03: closed. Parts A to C are done and committed (`f2d47c6ac`; checkpoint B handed over, report
beside this note). Of Part D, Phase 15 (one order for the walk) is delivered by
`AI_notes/notes/completed/pcg_worker_accumulation.md`, and Phases 13, 14 and 16 (the base on the
target, FLEX's accumulations by range, the documents) are taken over by
`AI_notes/notes/planned/accumulation_x86.md`; nothing of this plan is left open here.
Every decision of section 3 was ruled by the maintainer on
2026-12-02, in three rounds. Three readings of those rulings are the planner's and are listed under "Defaults
taken without a question": the name map of decision 30, the scope of ruling 6 and the scope of ruling 13.
Base: `a655468c2` (master at launch). The premises below were checked with `rg` and by reading the routines
named at `eef2daff1`; the one commit between (`a655468c2`, `nice/CMakeLists.txt`) touches no file of the
table. Run name: `pcg_only`.
Supersedes: the ruling of 2026-10-13 that add-on chains reconstruct by gridding only
(`AI_notes/policies/3D/solve3D_addon_policy.md`, section 4), by decision 3; and
`AI_notes/notes/rejected/shared_lattice_accumulation.md` (ruled 2026-12-01, never launched), whose
surviving deliverables are Part D here (decisions 17 and 31).
Depends on:
- the PCG backend as the default of every particle stage of `solve3D` (`f903ce7e2`, 2026-12-01; validated: yes,
  one day in production);
- PCG as the better reconstruction (validated: yes, ruled by the maintainer on 2026-12-02 on the validation in
  hand; this run does not compare the backends);
- FLEX's coupled M-step on the PCG operator and PCG state maps (validated: yes, `test=flex_pca_blobs` runs
  `pcg`/`pcg`, at four iterations from a warm start);
- FLEX's projection and preconditioner on the PCG lattice, and its solve at two iterations from zero
  (validated: no; built in Part B);
- PCG on class averages held as `ptcl3D` rows (validated: yes in `refine3D_states_cavgs`, its default; no in
  `solve3D_cavgs` and the stream, which are forced to gridding);
- PCG with a frozen term (validated: no; built in Phase 1);
- the batch walk of the PCG accumulation (`d1354c82f`; validated: yes, dell2 and the M5 Ultra), for Part D.

Queue. `automsk_order.md` has gridding arms in its outstanding real-data validation; they are void after this
run. `float32_kernels_and_pcg_precond.md` is run and closed. `AI_notes/notes/planned/flex_tree_strategy.md`
touches the flex strategy, not `src/main/flex/fit`. Master is not frozen; the sync rule is in section 7.

Terms. *Gridding*: the reconstruction that inserts Fourier planes through a Kaiser-Bessel (KB) window and
divides by the sampling density (`reconstructor`, `simple_reconstructor.f90`). *PCG*: the preconditioned
conjugate-gradient reconstruction (`reconstructor_pcg`). *PCG lattice*: the lattice padded by `OSMPL_PAD_FAC`
on which every Fourier operation of PCG runs, the unknown living on the native box (`pcg_lattice`). *Selector*:
the key `rec_backend=gridding|pcg`. *Raw accumulators*: the sums a reconstruction is solved from (PCG `B`, `D`).
*Frozen set*: the raw accumulators of the particles a `solve3D_addon` run does not re-align. *Cohort*: the
particles the add-on aligns. *Class-average stages*: the stages of `solve3D`/`solve3D_cavgs` that reconstruct
from class averages held as particle rows. *Sidecar*: `<vol>_pcg_support.txt`, the record of the support a map
was solved on. *Expanded lattice*: the native Fourier lattice with a KB rim that a `reconstructor` carries
(`cmat_exp`), on which all of FLEX's volumes live today. *Coupled M-step*: FLEX's solve of the basis volumes
together, one `k x k` normal matrix per lattice point; its *pair kernels* (`kpk`) and *right-hand sides*
(`rpk`) are the sums it accumulates on the PCG lattice. *Walk*: the batch accumulation in which each thread
owns a range of lattice layers. The names in this note are today's; decision 30 gives the new ones.

## 1. Why

The maintainer ruled on 2026-12-02 that SIMPLE and SINGLE support one reconstruction, PCG: it takes real-space
constraints, it accelerates well on the GPU, it is the `solve3D` default since 2026-12-01 and it is the better
algorithm on the validation in hand. Keeping two backends has a measured footprint at the base: `rec_backend`
is named in 49 source files (7 of them testers); `simple_refine3D_strategy.f90` branches on it in 9 places;
five features are gridding only and one is PCG only (`atm_prior`); the defaults disagree by program
(`solve3D`, `refine3D_auto`, `refine3D_local`, `refine3D_states_cavgs` and `flex_pca` default to PCG;
`refine3D`, `reconstruct3D`, `bootstrap_rec3D`, `refine3D_states`, `classify3D_refs`, the stream's 3D jobs and
every SINGLE program but `solve3D_nano` and `refine_tomo` run gridding). FLEX is the deepest user of the
gridding object: every volume it holds is a `reconstructor`, it projects through the expanded lattice in the
E-step while its M-step solves on the PCG lattice, and that M-step takes its preconditioner, warm start,
floors and ridge from gridding sums it accumulates beside the PCG ones. With one backend the word `pcg` in
106 source files (2,690 lines) no longer tells anything apart. Part A removes the backend; Part B moves FLEX
onto the PCG lattice and deletes the type; Part C renames; Part D takes over what is left of the queued
accumulation plan. The application tests that follow are the maintainer's.

## 2. Contract

1. After the run no program accepts `rec_backend` or `rec_states_backend`: the command line refuses them as
   unknown keys. There is no alias and no reader of an earlier artifact format (release 4 rule).
2. Every program that reconstructs in 3D does so through the PCG worker (`execute_rec3D_pcg_worker`) and the
   PCG master (`execute_rec3D_pcg_distributed_master`). Nothing calls `calc_3Drec`, `volassemble_exec` or
   `run_volassemble`, and the private program `volassemble` does not exist.
3. No feature is dropped (decision 3).
4. Every reconstruction is solved on a support: the sphere at `mskdiam`, a density envelope or `pcg_mskfile`.
   Nothing is solved or exported without one (decision 8), and postprocessing adds no mask (decision 13).
5. Through Part C the numerics of the single-volume PCG do not change: no edit to the kernel, the
   preconditioner, the ridge, the priors, the iteration budgets or the layout of the raw artifact in
   `simple_reconstructor_pcg.f90` and `src/main/opt`. The one addition is the add of a frozen set with weight
   one (decision 5). `simple_pcg_lattice.f90` gains a sample-set gather (decision 22); its existing routines
   keep their bytes. Part D's last code phase changes the rounding of `B` and `D` under its own rule
   (decision 31).
6. After Part B the gridding `reconstructor` does not exist. FLEX has one forward operator: the E-step, the
   embedding and the M-step project and back-project through the same KB gather and scatter on the PCG
   lattice (decision 21).
7. Part C changes names only: no logic, no default, no number.
8. Layering is kept (`AI_notes/policies/layering_and_project_ownership_policy.md`): workers write part files, the
   master owns the project, a strategy calls no commander for a part of a stage. No row is added to that
   policy's section 8.
9. Results change wherever gridding ran, and in FLEX (ruled accepted, 2026-12-02). Not claimed: identity of
   the runs that were already PCG end to end; the run reports any edit that could move them (section 6).

## 3. Decisions and rulings

All ruled by Hans on 2026-12-02. "As recommended" marks a recommendation of the planner that was accepted.

1. Only PCG reconstruction is supported. The selector and the gridding backend are removed across SIMPLE and
   SINGLE.
2. Minimal testing: the run shows that the code works, fast; the affected applications are tested by the
   maintainer afterwards. Results will change and that is accepted: PCG is the better algorithm on the
   validation in hand, and the run does not compare the backends. Quantified in section 6.
3. "Gridding-only features need to be replaced with PCG." None is dropped. The list at the base:
   - add-on chains: `solve3D_addon`, `solve3D_chunks`, `calc_final_rec_addon`, the frozen and carried sets;
   - the class-average stages of `solve3D` (`cavg_ini`) and `solve3D_cavgs`, and through them stream p03/p07;
   - `fractionate_model` with `unfil_unmasked=yes`;
   - the first map of `refine_tomo`;
   - the flex initialization of `refine3D_states`, and FLEX's state maps (`rec_states_backend`);
   - callers that inherit the gridding default: `reconstruct3D`, `bootstrap_rec3D`, `refine3D`,
     `refine3D_states`, `classify3D_refs`, the "unseen" maps of `validate_pose_student`, the reconstruct3D
     stages of `flex_pca mode=tree`, `refine3D_nano`, `autorefine3D_nano` without `atm_prior`,
     `trajectory_reconstruct3D`, `trajectory_solve3D`, `cavgsproc_nano`, `validate_cavgs_vs_model`, and the
     stream's p07 `refine3D`.
4. FLEX moves onto the PCG lattice, in full. The gridding `reconstructor` is deleted. (Replaces the first
   draft's recommendation to keep the type as FLEX's lattice object.) Design: decisions 20 to 29.
5. `solve3D_addon` gets a mechanical port and nothing more: it is not known whether or how this code will be
   used. The handshakes (`frozen_seed`, `frozen_rec`, `frozen_carry`), the set layout (one per state and box),
   the manifests and every validation but the version and backend checks (ruling 6) stay as they are; the
   payload of a set becomes the even and the odd raw `(B, D)` reduction in the PCG raw format (written with
   `write_raw_accum`, as a trailing chain half is); the master adds a set with weight one (`add_raw_accum`)
   after the cohort's chain is written and before `end_accum`. The gridding set routines are replaced, not
   kept beside. No tuning, no speed work, no new report.
6. "There are no old runs. If it will be used it will be used from the start. In fact, you can remove the
   whole version handling." The add-on's files carry no version and no backend: `MANIFEST_VERSION`,
   `FROZEN_SCHEMA_VERSION`, `BUNDLE_SCHEMA_VERSION`, `FROZEN_BACKEND`, their fields and their checks are
   deleted from the solve manifest, the frozen context, the set manifests and the carried bundle;
   `rec_backend` leaves `MANIFEST_INPUT_KEYS`; `get_rec_backend` and the refusal of a PCG base run go. The
   schema-name line, the checksum, the truncation check, the refusal of unknown fields and the lineage checks
   stay. `maxits_pcg` and `maxits_ml` stay recorded and not replayed.
7. As recommended. Class-average stages run PCG with the stage's own controls. `set_refine3D_backend_policy`
   and `strip_pcg_backend_keys` are deleted with their calls. PCG stops without a mask radius
   (`params%msk <= 0.5`): Phase 0 lists every caller of the class-average route whose command line may carry no
   `mskdiam`, and Phase 2 gives each one before the stage runs.
8. There is no PCG solve without a mask. `fractionate_model`'s unmasked export goes: the `_unfil` halves of a
   fraction reconstruction are the unregularized base pair on the spherical support at `mskdiam`, with the
   sidecar `solve_kind=base`, `solve_support=sphere`; the summed totals carry the same sidecar; the
   dose-series manifest (`simple_dose_series_manifest.f90`) requires that pair in place of
   `solve_kind=gridding`, `solve_support=none`. The internal key `unfil_unmasked` is deleted with its binding
   and validation. (Replaces the first draft's recommendation of a solve without a support window.)
9. FLEX on PCG throughout. `rec_backend` and `rec_states_backend` are removed; the basis M-step is always the
   coupled PCG solve; state maps (trial halves and delivered maps) are PCG; the flex initialization of
   `refine3D_states` runs the PCG M-step on the spherical support. `flex_pca` requires `maxits_pcg >= 1`: the
   `maxits_pcg <= 0` exit that ships the per-voxel solution is removed.
10. As recommended. `maxits_pcg`, `maxits_ml`, `rtol` and `pcg_mskfile` keep their defaults (2, 0, 0, none)
    and the final cold-solve budget of `configure_final_pcg_solve_budget`; their UI inputs lose the activation
    on `rec_backend` and are always shown, at the visibility they have. Two of them change name (decision 30).
11. As recommended. `reconstruct3D` behaves as its PCG branch does today: a shared-memory run registers its
    maps when `mkdir=yes` (gridding did not); `nparts=1` runs in this process (gridding queued one part). The
    in-memory strategy types merge into `rec3D_inmem_strategy`.
12. As recommended. `atm_prior=yes` loses its backend requirement and nothing else.
13. "Postprocess never masks." Every map is taken to carry its support. Postprocessing applies no mask: its
    spherical and envelope branches and the choice between them (`l_support_at_source`) are deleted. The
    sidecar stays for what else reads it (the FSC weighting of a regularized map, the dose-series check); its
    solve kinds `gridding` and `gridding_regularized` are deleted. A map from outside SIMPLE is postprocessed
    unmasked. By the same rule no half-map pair needs a post-hoc correction: the phase-randomized FSC is
    deleted with the refinement's unmasked, masked and randomized FSC files, `evaluate_halfmap_pair` loses its
    backend argument, and `nu_filt3D automsk=order` takes the pair's FSC as every assembly does.
14. As recommended. `filter_pcg_nonuniform_maps` moves to `simple_rec3D_pcg_strategy.f90` with the private
    helpers it calls, and `simple_volassemble_strategy.f90` is deleted.
15. "Also drop 'pcg' from names." Replaces the recommendation of no renames. The map: decision 30.
16. As recommended. Tests: gridding-only suites are deleted. A suite that uses gridding as the reference for
    PCG loses that arm and keeps its assertions against the truth. A loop over both backends becomes its one
    pass. A fixture that built gridding maps (the 1JYX recovery tester) builds them with `reconstructor_pcg`.
    The unregistered entries `rec3D_backends` and `rec_insert_bench` are deleted; `pcg_accum_bench` is kept.
    The CTest budget stays 46: no registered entry is removed. No floor is re-derived in this run: an entry
    whose floor fails after its backend changed is recorded with its numbers and left for the maintainer's
    profile (`AI_notes/policies/test_environment_policy.md`, section 6.2).
17. "If there are anything useful in there, bring it in here." `shared_lattice_accumulation.md` is superseded
    by this plan. Its gridding deliverables and its `insert_planes_multi` work are void. What survives is
    Part D (decision 31).
18. As recommended. A key that only the gridding path read is deleted with its last reader, proven with `rg`
    and the compiler probe (`scripts/probe_entity_users.py`). Known: `unfil_unmasked` (ruling 8), `rho_floor`
    (a command-line-only key read by `volassemble_exec`). Each one found is listed in Progress. No new
    parameter.
19. Policies and skills are edited in the phase that changes their contract; the skill edits of the file
    table are approved.

FLEX on the PCG lattice (Part B; the design of ruling 4; 20 to 24 and 26 to 28 as recommended).

20. **Scope.** Every `reconstructor`, `exp_samples`, `project_fplane` and `insert_planes_multi` in
    `src/main/flex` is replaced; `fplane_type` and the plane preparation of `simple_matcher_3Drec.f90`
    (`init_rec`, `prep_imgs4rec`, `gen_rec_plane`, `cleanup_rec_buffers`) stay, since FLEX's PCG accumulation
    already consumes those planes. The states, the embedding statistics, the deconvolution, the merge gates
    and the class models (`cls_*`, `traj_denoise`) are not edited.
21. **One forward operator.** Projection of the mean and the basis (E-step, MAP embedding, mean scale, noise
    prior calibration, the polar bank) is the operator `S` of the M-step: the KB gather on the PCG lattice
    whose adjoint is `accumulate_rhs` followed by `finalize_rhs`. A new unit check asserts
    `<S u, y> = <u, S^H y>` on random `u` and planes, at the relative tolerance of the existing
    kernel-against-direct check of `test_flex_pcg_operator` (read in Phase 7 and frozen there; origin:
    *existing test*).
22. **Sample sets on the lattice.** `exp_samples` is ported as a sample-set type beside the lattice in
    `src/main/volume` (`rec_samples`, module `simple_rec_samples.f90`): the window geometry of a plane or of
    arbitrary lattice locations (the polar bank) computed once, gathered from any padded transform, one set
    per thread. It adds to the lattice; `gather_plane` and the scatters keep their bytes.
23. **Model volumes.** The mean and each basis volume are a native real-space volume `u` and its padded
    transform prepared for the gather, in one flex-owned type (`flex_lattice_volume`) with `new`/`kill`,
    allocated only where a fit holds it. `put_back`, `expand_exp`, `compress_exp` and the post-solve
    inverse-KB multiply (`mstep_gridcorr`) have no successor: the solve returns `u`.
24. **The M-step accumulates the PCG sums only.** `rpk` and `kpk` stay as they are; `Yeven`/`Yodd`,
    `rho_e`/`rho_o` and the call to `insert_planes_multi` go. What the gridding density supplied is taken from
    the packed pair sums `kpk` before `finalize`, at the scale `FLEX_PCG_KSCALE` (`OSMPL_PAD_FAC**3`) the code
    already defines between the two densities, so every relative constant keeps its meaning:
    - the preconditioner is the per-voxel `k x k` coupled divide on that density, applied on the padded
      layout as `reconstructor_pcg` applies its own, bracketed by the support;
    - the shell floors stay `PCG_RHO_FLOOR_FRAC` times the shell mean of each component's diagonal pair;
    - the Tikhonov term stays `lam_rel` (1e-3) times the mean diagonal density over shells
      `1..max(4, Rnat/4)`;
    - the cross-FSC profiles `H` are the shell means of the diagonal pair rows, harvested before the ridge;
      the ridge enters the operator (`set_ridge`) and the preconditioner, and `add_invtausq2rho_coupled` goes.
25. **The solve starts from zero at the common budget.** "I see no reason to have a different budget for FLEX
    than we have in solve3D. I would keep it 2." The warm start from the per-voxel solution goes with the
    gridding sums it was computed from; the solve starts from zero, as the single-volume master's does, and
    runs `maxits_pcg` = 2 iterations, the common default. `FLEX_PCG_MAXITS_DEFAULT` (4) and
    `FLEX_PCG_RTOL_DEFAULT` are deleted with the lines that set them; a user's `maxits_pcg` still applies.
26. **The tail is unchanged**: the half-set FSC Wiener merge, the band limit and the re-window run on `u` as
    they run on the realized volumes today.
27. **Part files of the distributed probe fit** carry `rpk` and `kpk` only; an earlier part file fails the
    codec's size check. The pair merge works on the same two sums.
28. **Initializers.** The mean is read and cropped into a model volume; the data-free basis initializer and
    `realize_hermitian_volume` use `image` transforms; the dead `estimate_mean_from_data` path
    (`COV_MEAN_FROM_DATA = .false.`) is deleted if the compiler probe confirms it.
29. `solve_coupled_basis_exp` becomes the private per-voxel divide of the FLEX preconditioner; its module is
    renamed with the rest (decision 30).

Names (Part C; the map of ruling 15).

30. **`pcg` is dropped wherever it told the backend apart.** It stays where it names the conjugate-gradient
    engine itself, `src/main/opt/simple_pcg_solver.f90` and its entities (`pcg_solve`, `pcg_operator`,
    `pcg_solver_options`, `pcg_solver_outcome`, the engine's `PCG_*` constants), and in prose that names the
    algorithm. Dated notes under `completed/` and `rejected/` keep their names and text.

    | Today | After | Phase |
    | --- | --- | --- |
    | keys `maxits_pcg`, `pcg_mskfile` | `maxits_rec`, `mskfile` | 5 |
    | files `pcg_raw_state*`, `pcg_trail_state*`, `<vol>_pcg_support.txt`; magic `SIMPLE_PCG_RAW04`; chain tag `pcgtrail-v3` | `rec_raw_state*`, `rec_trail_state*`, `<vol>_support.txt`; `SIMPLE_REC_RAW04`; `rectrail-v3` | 5 |
    | `reconstructor_pcg`, `simple_reconstructor_pcg.f90`, `reconstructor_pcg_adapter` | `reconstructor`, `simple_reconstructor.f90`, `reconstructor_adapter` (the name Phase 10 frees) | 12 |
    | `pcg_lattice`, `simple_pcg_lattice.f90`, `pcg_fft_measured` | `rec_lattice`, `simple_rec_lattice.f90`, `rec_fft_measured` | 12 |
    | `simple_rec3D_pcg_strategy.f90`, `execute_rec3D_pcg_worker`, `execute_rec3D_pcg_distributed_master` | `simple_rec3D_exec.f90`, `rec3D_worker_exec`, `rec3D_master_exec` | 12 |
    | `pcg_atomic_prior`, `simple_pcg_atomic_prior.f90` | `rec_atomic_prior`, `simple_rec_atomic_prior.f90` | 12 |
    | `simple_flex_pca_pcg.f90`, `flex_pcg_t`, `flex_pcg_environment`, `FLEX_PCG_*` | `simple_flex_pca_coupled_op.f90`, `flex_coupled_op`, `flex_support_environment`, `FLEX_MSTEP_*` | 12 |
    | `simple_flex_reconstructor_latent_ops` | `simple_flex_latent_ops` | 12 |
    | other routines, constants and file-name functions with `pcg` (`refine3D_pcg_*_fname`, `remove_pcg_raw_files`, `validate_pcg_common`, `set_pcg_solve_support`, `pcg_assemble_bench`, `PCG_LAMBDA`, `PCG_OP_KERNEL`, ...) | the same name without `pcg`; `rec_` in its place where the bare name would be ambiguous | 12 |
    | locals (`pcgop`, `pcg_master_nthreads`, ...) | `recop`, and so on; a flag that only tested the backend is deleted | 12 |
    | entries `pcg_recon`, `pcg_frac_update`, `pcg_accum_bench`, `pcg_precond_bench` | `rec3D_solve`, `rec3D_frac_update`, `rec3D_accum_bench`, `rec3D_precond_bench` | 12 |
    | suites `pcg_lattice`, `pcg_batch_accumulation`, `pcg_half_set`, `pcg_sparse_sampling`, `flex_pcg_operator`, `flex_pcg_operator_64`, `flex_pcg_solve_sweep` | `rec_lattice`, `batch_accumulation`, `half_set`, `sparse_sampling`, `flex_coupled_operator`, `flex_coupled_operator_64`, `flex_coupled_solve_sweep` | 12 |
    | tester and fixture files named after a renamed module | follow their module | 12 |
    | `doc/policies/3D/reconstruct3D_pcg_policy.md` | `reconstruct3D_policy.md` | 12 |

    What a user or a file on disk sees is renamed in Phase 5, so the tree handed over at checkpoint A has the
    final command line and the final artifact names; the code's own names follow in Phase 12, after Part B.

The surviving accumulation work (Part D; ruling 17).

31. **Part D carries two deliverables of the superseded note**, on that note's decisions as ruled on
    2026-12-01, read with the names of decision 30 and with the tree of Phase 12 as its base:
    - *FLEX's two M-step accumulations by range* (`accumulate`, `accumulate_rhs` of the coupled operator):
      its decisions 6 and 7. Built only if the two together take at least 15 % (*guessed*, its decision 6)
      of a probe-EM iteration at sixteen threads; skipped otherwise, which is a success of the plan.
    - *One order for the walk of the single-volume accumulation*, with the removal of the reference loop
      (`accumulate_rhs_density`), the `nranges=0` branch and the lattice's slab helpers: its decision 8.
    - The shared partition module of its decision 2 (`simple_lattice_ranges.f90`) is built only if the first
      deliverable is, since it would otherwise have one user.
    - Struck: its decisions 3, 4, 5 and 7a, its Phase 2, `rec_insert_bench`, every gridding identity case and
      the rule that gridding's accumulators stay word for word.
    - Kept as ruled there: the acceptance rules 9 (a) to (f), the benchmarks of 10, the machine and data of 11
      and 12, the Mac read before any commit of 13, the stop conditions of its section 7. These are byte,
      rounding and timing rules, not the minimal testing of ruling 2: a speed change cannot be judged by
      "it runs".
    - Part D starts after the hand-over of Phase 12 and delays no application test. Striking it leaves
      Parts A to C whole.

Defaults taken without a question:
- the name map of decision 30 (every row is cheap to change before Phase 5 for its first two rows, before
  Phase 12 for the rest);
- ruling 6 read as: version numbers, the backend field and their checks go; checksums, truncation, unknown
  fields and lineage are still checked;
- ruling 13 read as also deleting the phase-randomized FSC, since under "every map carries its support" no
  pair is left that needs it;
- the type name of decision 23; the lazy baseline (section 6); one Debug build in Phase 12, in a copy of the
  checkout, because `compile_debug.sh` removes `build/`; the run commits nothing.

## 4. Not in this plan

- Any change to the single-volume PCG numerics beyond contract item 5.
- GPU work on PCG.
- `reconstruct3D_wave` and the wave operators; `rec_backend=wave` in the wave policy is reworded, nothing else.
- 2D: the class averager, `simple_gridding.f90` (the KB helpers PCG also uses), `src/main/interp`.
- In FLEX: the statistics of the E-step, the embedding, the states, the merge gates, the class models, the
  strategy and the rounds; a prior inside the operator (`P_tau`), named as a second version in
  `flex_pca_envelope_support.md`, is not built.
- For the add-on chains: anything beyond the mechanical port of rulings 5 and 6 (speed, budgets replayed from
  the manifest, a redesign of the frozen term).
- Renaming the conjugate-gradient engine, the keys `maxits_ml`, `rtol`, `maxits_atm`, `rtol_atm`, or anything
  in dated history notes.
- From the superseded accumulation note: its gridding work, `insert_planes_multi`, the wave gradient.
- The conversion of the `solve/` module state to a type.
- Re-deriving floors, profiles over seeds, identity runs of Parts A to C, backend comparisons and real-data
  reads (ruling 2).
- Two defects found while reading, recorded and not fixed here: `run_rec3D` forces `oritype=ptcl3D`, so the
  distributed `refine3D` master's startup reconstruction of an `oritype=cls3D` run without `vol1` reads
  `ptcl3D`; `random_rec_commander` (`simple_commanders_rec.f90`) has no router case.
- `nice/`: no reference to the selector, the backend, `volassemble` or the two renamed keys was found;
  Phase 5 repeats the search for `maxits_pcg` and `pcg_mskfile` before it renames them.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | build, fast gate, the premise checks |
| 1 add-on chains on PCG (mechanical) | result-changing (add-on chains) | fast gate; unit suites; `test=solve3D_addon` once |
| 2 class-average stages on PCG | result-changing (class-average stages) | fast gate; unit suite; `test=simulated_workflow suite=6vxx` once |
| 3 fraction export on the sphere | result-changing (`fractionate_model`) | fast gate; the three fraction suites |
| 4 every caller on PCG | result-changing (the callers of ruling 3) | fast gate; `test=units`; `rg` exit |
| 5 delete the selector and the backend; outward names | result-changing (postprocessing, FSC, names of keys and files) | fast gate; `test=units`; `rg` exit; `test=lib_reconstruction` |
| 6 checkpoint A | none | the Part A entries once; the Part A documents |
| 7 FLEX: reading and base numbers | measurement | the FLEX gates on the Part A tree |
| 8 FLEX: projection on the PCG lattice | result-changing (E-step, embedding) | fast gate; the adjoint check; the FLEX gates |
| 9 FLEX: the M-step on the lattice alone | result-changing (basis solve) | fast gate; the FLEX gates, both execution modes |
| 10 delete the gridding `reconstructor`, finish the tests | dead code and tests | fast gate; `test=units`; `rg` exit; library suites |
| 11 final FLEX runs | none | section 6 |
| 12 names; Debug build; documents; report; checkpoint B | identical (names only), not proven by bytes (ruling 2) | fast gate; `test=units`; the library suites; the FLEX gates; `rg` exit; Debug `test=units` |
| 13 Part D base measurements | measurement | the superseded note's Phase 0 |
| 14 FLEX accumulations by range (if its premise holds) | identical | that note's rules 9 (a), 9 (b) |
| 15 one order for the walk | rounding changes (`B`, `D`) | that note's rules 9 (c) to 9 (f) |
| 16 Part D documents and report | none | fast gate on the final tree |

## 6. Acceptance

By ruling 2 the verdict of Parts A to C is "builds, passes the fast gate and the unit suites, and each named
entry runs to its normal stop with its own checks". It is not "results unchanged" and not a comparison of the
backends. Part D is judged by the rules it brings (decision 31).

**Per-phase gates.** `make -C build -j<n>` without a new warning in a touched file; `scripts/run_fast_gate.sh
build`; `make -C build install`; the unit suites the phase names.

**Part A entries, once each on the tree of Phase 5 (Phase 6), started in the background:**

| Entry | What it shows |
| --- | --- |
| `test=simulated_workflow suite=6vxx` | `solve3D` with PCG class-average stages, shared memory |
| `test=solve3D_addon` | add-on chains with a PCG frozen term |
| `test=multistate_workflows suite=assignment nthr=4` | `reconstruct3D` and plain `refine3D` on the new default, shared memory against two workers |
| `test=cont_refine3D_1jxy` | `refine3D refine=cont` over two parts, `refine3D_local` staging without the gridding producer |
| `test=flex_pca_blobs` | FLEX without the two keys, `refine3D_states_cavgs`, the state sweeps |
| `test=single_workflow suite=fcc smpd=0.358` | SINGLE: `trajectory_solve3D`, `refine3D_nano`, `autorefine3D_nano` |
| `test=lib_reconstruction` and `test=lib_heterogeneity` | the nightly library suites the deletions touch |

No registered entry runs `solve3D` or `reconstruct3D` distributed: Phase 6 also runs one distributed
`reconstruct3D` by hand (`nparts=2`, the local queue) on the project of the 6vxx run and checks that it ends
with its maps and FSC.

**The FLEX gates** (Phases 7 to 9, 11 and 12; about eight minutes together, so each is run in full every
time): `test=unit_heterogeneity`, `test=lib_heterogeneity`, `test=flex_pca_blobs nthr=4` (shared memory and two
workers; label accuracy floor 0.60, *existing*, profile median 0.99), and in Phase 11
`test=multistate_workflows suite=states` once (FLEX initializing `refine3D_states`). Their existing floors and
assertions are the acceptance; none is edited. An assertion that compares the PCG solve with the per-voxel
gridding solve (`test_mstep_toy`) follows ruling 16. The solve of decision 25 does less work per M-step than
today's (two iterations from zero against four from a warm start): the FLEX gates are what shows whether that
holds, and a floor they fail is a stop, reported with the solve's residuals, not a reason to raise the budget.

**Numbers.** Parts A to C introduce no floor. New assertions: the frozen accumulator suite checks that a
reduction with a frozen set added equals the sum of the two raw accumulators bit for bit (*by construction*:
the add is the chain's `add_raw_accum`); the adjoint check of decision 21 (*existing test's tolerance*, frozen
in Phase 7 before Phase 8 edits anything). Negative controls shown to fail before they pass: a frozen set of
another run, of another box or sampling, a truncated component; for the adjoint check, a gather with the
conjugate dropped. Part D's numbers are those of the superseded note's decision 9, tagged there, frozen in
Phase 13.

**Lazy baseline.** No Part A entry is run on the base in advance. When an entry fails on the changed tree, the
same entry is run once on a build of the base (`eef2daff1`, in a copy of the checkout) before anything is
concluded: a failure the base shares is recorded as a base failure and left; a floor that fails only on the
changed tree, on an entry whose backend this run changed, is recorded with both runs' numbers under "floors
for the maintainer's profile" and is not a stop; a crash, a refused configuration or a failed contract check
(a missing output, a count, an agreement between execution modes) is a diagnosis task, never waived. For
Part B the baseline is not lazy: Phase 7 records the FLEX gates on the Part A tree, and a FLEX floor that
fails in Phases 8 to 12 is a stop (section 7), since nothing but this run's own edit changed.

**Reported, not gated** (collected in the report with paths):
- the maps, FSC curves and resolutions of the Part A entries;
- wall time of `test=solve3D_addon` and of the class-average stages of the 6vxx run;
- for `flex_pca_blobs`, on the Part A tree and on the tree of Phase 11: label accuracy in both execution
  modes, wall time, peak memory, the per-iteration `-2logL/N` of the probe fits, the iteration count and
  final relative residual of every M-step solve, and the integrated density of each delivered state map (the
  removed UI help of `rec_states_backend` recorded that PCG state maps spread it several-fold across states);
- applications no entry covers, for the maintainer's testing: `refine_tomo`, `fractionate_model` on real
  movies, `solve3D_chunks` end to end, the stream's p03/p07 3D jobs (`test=stream_chains`),
  `classify3D_refs`, `validate_pose_student`, `flex_pca mode=tree`, the alloy and wurtzite SINGLE suites,
  distributed `solve3D`, postprocessing of a map from outside SIMPLE, FLEX on real data.

## 7. Common rules and stop conditions

- No new parameter. No floor, tolerance or assertion relaxed. An entry is never rerun until it passes.
- Fix as you go, with a file table row first; the report lists every file changed outside the table.
- Search before writing (`rg` the verb): the frozen add extends the master's reduction, the sample set
  extends the lattice, the FLEX preconditioner follows `reconstructor_pcg`'s pattern; no second route beside
  an owner.
- Deletions follow skill `simple-dead-code`: `rg` finds candidates, the compiler probe proves there is no
  user; a general-purpose API with no user left (for example `image%scale_mats`) is listed for the maintainer,
  not deleted on the run's own judgment.
- Renames (Phases 5 and 12) are done one row of decision 30 at a time, each followed by a build; a row whose
  new name collides with an existing entity is a stop for that row, not a reason to pick another name.
- Parallel regions of Parts B and D follow the OpenMP rules of skill `simple-modern-fortran`: per-thread
  sample sets sized by the team in use, no allocation or string in a region, and a tester check that forces a
  team and compares with the serial result.
- Threads and disk: workflow entries at their registry thread counts, at most two at a time; run directories
  under the run's scratch, removed after the report has their numbers.
- Sync: the run works on a copy of the checkout at the base. Master is not frozen. Before Phases 5, 7, 12
  and 13 the run rebases onto master if master changed any file of the table, and repeats the phase gates.
- The run commits nothing and pushes nothing. It hands over twice, as a patch against the base: after
  Phase 6 (checkpoint A: everything but FLEX is final in behaviour, command line and artifact names, so the
  maintainer can start those application tests) and after Phase 12 (checkpoint B: FLEX and the code's names
  are final). A run directory made on the checkpoint A tree is not continued on a later tree.

Stop and report:
- a port needs a change to the single-volume PCG numerics beyond contract item 5;
- PCG cannot take a configuration a ported feature needs (class averages without a usable mask radius, a
  frozen term in a state the master cannot solve);
- a FLEX gate fails in Phases 8 to 12 and one diagnosis pass does not find a defect of the edit;
- the FLEX solve reports an indefinite operator or a non-finite iterate on a fixture the Part A tree solves;
- FLEX needs a lattice operation that would change the bytes of an existing `pcg_lattice` routine;
- a file outside the table needs more than a mechanical edit;
- a fixed decision is contradicted by the code;
- a new parameter would be needed;
- an entry crashes on the changed tree, passes on the base, and the diagnosis does not find the cause within
  the phase;
- in Part D, the stop conditions of the superseded note's section 7.

Gates no ruling may waive: the fast gate after every phase; `test=units` after Phases 4, 5, 10 and 12; the
`rg` and probe exits of Phases 4, 5, 10 and 12; the Part A entries reaching their normal stop; the FLEX gates
in Phases 8, 9, 11 and 12; the adjoint check; in Part D, the word-for-word and rounding rules it brings.

## 8. Phases

### Part A: one backend

**Phase 0, baseline.** Incremental Release build of the base, fast gate, `make install`; record the machine
(compiler, cores, load) and the base commit. Premise checks, each written to Progress with what it changed:
(a) which half maps the PCG master writes under `ml_reg=no` and under which names, for ruling 8; (b) the
class-average callers and their `mskdiam` (decision 7): `exec_solve3D_cavgs`, `ini3D_from_cavgs`, stream p03
and p07; (c) the SINGLE and tomo callers of ruling 3 and their `mskdiam`; (d) every `use` of
`simple_volassemble_strategy`, `simple_matcher_3Drec` and `simple_reconstructor` and what each imports;
(e) the command lines of the Part A entries against the UI's required keys; (f) every reader of the sidecar
and of the three FSC files ruling 13 deletes; (g) the new names of decision 30 against the tree
(`rg -w` for each: none may exist). Lock the file table.
Exit: gate green on the base; (a) to (g) in Progress; no stop condition met.

**Phase 1, add-on chains on PCG.** Rulings 5 and 6, nothing more. `simple_frozen_accum.f90`: the PCG set, no
version, no backend field. `execute_rec3D_pcg_distributed_master`: the three handshakes, the add, the
publication; the guard "frozen sets are gridding only" goes. `calc_final_rec_addon`, `exec_solve3D_addon`,
`solve3D_chunks`: the refusals and the forced `rec_backend=gridding` go. `simple_solve3D_manifest.f90`: no
version, no backend. Policy: `solve3D_addon_policy.md`, `solve3D_chunks_policy.md`.
Exit: fast gate; `test=unit_reconstruction suite=frozen_accumulator` with the PCG set, the bit-for-bit sum and
the negative controls; `test=unit_project` (`solve3D_manifest`, `solve3D_addon_report`,
`solve3D_chunks_plan`); `test=unit_core suite=command_line`; `test=solve3D_addon` once to its normal stop;
`rg -n -i "gridding|_VERSION" src/main/volume/simple_frozen_accum.f90 src/main/simple_final_rec.f90
src/main/solve/simple_solve3D_manifest.f90` returns nothing.

**Phase 2, class-average stages on PCG.** Decision 7 in `simple_solve3D_controller.f90`,
`simple_solve3D_utils.f90` and `simple_commanders_solve3D.f90`; the UI help of `solve3D`. Policy:
`solve3D_policy.md`, `solve3D_cavgs_policy.md`.
Exit: fast gate; `test=unit_reconstruction suite=solve3d_cavgs_stage_rules` on its one pass;
`test=simulated_workflow suite=6vxx` once to its normal stop; the stage log of that run shows the PCG master
in a class-average stage.

**Phase 3, the fraction export on the sphere.** Ruling 8 in `simple_fractionate_model_strategy.f90`,
`simple_commanders_motion.f90`, `simple_dose_series_manifest.f90` and the parameters (`unfil_unmasked`
deleted). Policy: `fractionate_model_policy.md`, `doc/algorithms/fractionate_model.md`.
Exit: fast gate; `test=unit_motion suite=fraction_dose_metadata`; `test=lib_reconstruction` suites
`fraction_dose_export` and `dose_filter3d`; the exported halves carry `solve_support=sphere`;
`rg -n "unfil_unmasked" src` returns nothing.

**Phase 4, every caller on PCG.** Rulings 3 and 9, decisions 10 to 12. The `parameters` default, `run_rec3D`
and the UI defaults become `pcg`; every `cline%set('rec_backend', ...)`, every `rec_states_backend` and every
"if undefined, pcg" line goes; `refine_tomo`'s first map is the PCG solve on the sphere; `refine3D_states`'
flex initialization and the flex state maps are PCG; `flex_pca` refuses `maxits_pcg < 1`; the testers and
test commanders that set `gridding` are switched. After this phase nothing requests gridding.
Exit: fast gate; `test=units`; `rg -n "'gridding'" src production` matches only the selector's own
`select case` lines, the gridding implementation, `simple_halfmap_diagnostics.f90` and the sidecar writers
listed for Phase 5.

**Phase 5, delete the selector and the backend; outward names.**
- Keys: `rec_backend`, `rec_states_backend`, the dead keys of decision 18; their bindings, validation, UI
  inputs and activations (`check_cli_chain.py` wants all of a key's sites removed together).
- Strategy and service: `REC3D_BACKEND_*`, `request%backend`, `rec3D_backend_id`, `rec3D_backend_is_wired`,
  `assemble_gridding`, the gridding in-memory strategy (decision 11), the nine branches of
  `simple_refine3D_strategy.f90`, `prepare_assembly_cline`, the project write shared memory makes only for
  the file-reading gridding assembly, the matcher's and the reconstruct3D worker's gridding arms.
- Gridding assembly: `volassemble_exec`, `run_volassemble`, `commander_volassemble`, the private program and
  its dispatch (decision 14); `calc_3Drec` and the partial-reconstruction writers of
  `simple_matcher_3Drec.f90` (its plane preparation stays, decision 20); the gridding partial, chain and
  `rho` file names of `simple_refine3D_fnames.f90`; `simple_reconstructor_openmpoffload.f90`.
- Ruling 13 in `simple_postprocess_strategy.f90`, `simple_halfmap_diagnostics.f90`,
  `simple_commanders_resolest.f90` and the refinement's FSC plot.
- The first two rows of decision 30: the two keys (declaration, binding, UI inputs, every `cline%set` and
  `params%` use, the manifest's key lists) and the artifact names, magic and chain tag.
- Tests: the suites and entries of ruling 16 that do not touch FLEX, with their UI `suite=` help, routers
  and test-policy rows.
Exit: fast gate; `test=units`; `test=lib_reconstruction`; `rg` over `src production scripts` finds none of
`rec_backend`, `rec_states_backend`, `REC3D_BACKEND`, `calc_3Drec`, `volassemble`, `gridding_set`,
`strip_pcg_backend_keys`, `get_rec_backend`, `rec3D_backends`, `rec_insert_bench`, `maxits_pcg`,
`pcg_mskfile`, `pcg_raw_state`, `pcg_trail_state`, `_pcg_support`, `l_support_at_source`, `mask3D_soft` in
`simple_postprocess_strategy.f90` (apart from `scripts/plot_refine3d_bench.py`'s parser of old bench files,
reworded); `use simple_reconstructor` remains only under `src/main/flex` and in testers Phase 10 owns.

**Phase 6, checkpoint A.** The Part A entries and the distributed `reconstruct3D` of section 6. The living
documents and skills that describe the backend, apart from FLEX's. A Progress entry "checkpoint A" with the
results, the lazy-baseline classifications and the patch against the base.
Exit: every Part A entry at its normal stop or classified by the lazy baseline rule; the patch written.

### Part B: FLEX on the PCG lattice

**Phase 7, reading and base numbers.** On the Part A tree: the FLEX gates once, with the reported quantities of
section 6. Read and write down in Progress, with the routine names: (a) the conventions of the operator `S`
in `simple_flex_pca_pcg.f90` (the gather envelope `env`, the deposition envelope `dep_c`, the band limit, the
scale of `rpk` and `kpk` against the expanded-lattice sums) and the tolerance of `test_flex_pcg_operator`,
which freezes the adjoint tolerance of decision 21; (b) every use of `exp_samples`, `project_fplane`,
`insert_planes_multi`, `cmat_exp`, `rho_exp`, `expand_exp`, `compress_exp` in `src/main/flex`, mapped to
decisions 21 to 28; (c) what the polar bank and `polar_hybrid_exact_accum` gather, as lattice locations;
(d) whether `kpk` before `finalize` is the pair density decision 24 needs, on which layout, and what the
preconditioner must read from it; (e) what the part files and the stashes of the pair merge carry.
Exit: the FLEX gates green on the Part A tree with their numbers recorded; (a) to (e) in Progress; the adjoint
tolerance frozen; any decision of 20 to 29 the code contradicts is a stop, not a silent change.

**Phase 8, projection on the PCG lattice.** Decisions 21 to 23 and 28. The sample-set type; the model volume
type; the mean and the basis held as model volumes in the records (`simple_flex_pca_records.f90`) and the
fits; `project_fplanes_mean_basis`, the E-step, the embedding, the mean scale, the noise prior calibration
and the polar bank on the new gather; the initializers. The M-step still accumulates its gridding sums in
this phase and hands its solution over as `u`; it is converted in Phase 9.
Exit: fast gate; the adjoint check and its negative control in `test=unit_heterogeneity`; a tester check that
the gather at a forced team equals the serial gather bit for bit; the FLEX gates green;
`rg -n "exp_samples|project_fplane|expand_exp" src/main/flex` returns nothing.

**Phase 9, the M-step on the lattice alone.** Decisions 24 to 27. `simple_flex_pca_mstep.f90`,
`simple_flex_pca_pcg.f90` (preconditioner, floors, Tikhonov term and ridge from `kpk`; zero start; `solve`
returns `u`), `simple_flex_probe_fit_update.f90` (the harvest of `H`, the tail), `simple_flex_pca_pairmerge.f90`,
`simple_flex_probe_fit_engine.f90` (part files), `simple_flex_pca_crossfsc.f90`; the two flex budget
constants deleted.
Exit: fast gate; the FLEX gates green, `flex_pca_blobs` in both execution modes; the part codec check of
`suite=flex_probe_fit` on the new layout; `rg -n
"insert_planes_multi|Yeven|Yodd|rho_exp|cmat_exp|type\(reconstructor\)|FLEX_PCG_MAXITS_DEFAULT"
src/main/flex src/defs` returns nothing.

**Phase 10, delete the gridding `reconstructor` and finish the tests.** `simple_reconstructor.f90` and its
tester; the gridding reference arms of `simple_pcg_halfset_tester`, `simple_pcg_sparse_tester` and stage 11
of `test=pcg_recon`; the 1JYX fixture on `reconstructor_pcg`; `test_mstep_toy` and the phantom arms of
`simple_flex_pca_application_tester` (one arm and the crop arm); the suite tables, the `suite=` help and the
test-policy rows that follow; `scripts/check_flex_dag.py`.
Exit: fast gate; `test=units`; `test=lib_reconstruction`, `test=lib_heterogeneity`, `test=lib_cart_align3D`;
`rg -n "simple_reconstructor\b|type\(reconstructor\)|class\(reconstructor\)" src production` returns nothing;
the list of public entities deleted, with the probe's evidence, in Progress.

**Phase 11, final FLEX runs.** The FLEX gates and `test=multistate_workflows suite=states` on the tree of
Phase 10, with the reported quantities of section 6 beside those of Phase 7.
Exit: the FLEX gates green; the comparison table in Progress.

### Part C: names

**Phase 12, names, Debug build, documents, report, checkpoint B.** The rows of decision 30 marked 12, one
row at a time with `git mv` for files and a build after each; the suite tables, the test UI, the registry,
`production/CMakeLists.txt` and `scripts/check_flex_dag.py` follow their rows. Then the Debug build in a copy
of the checkout with the fast gate and `test=units`. The FLEX documents and skill, the policy's new file
name and every link to it; `rg -il "rec_backend|volassemble|gridding backend"` over
`AI_notes/policies doc/algorithms doc/user_guide AI_notes/specification/glossary.md .github/skills` returns only text about the KB
helpers. A banner on `automsk_order.md`. The report `pcg_only_reconstruction_report.md` for Parts A to C in
the order of `AI_notes/guides/how2write_agent_plans.md`, section 8, with the commit message and the patch against
the base.
Exit: fast gate; `test=units`; `test=lib_reconstruction`, `test=lib_heterogeneity`, `test=lib_cart_align3D`;
the FLEX gates green; `rg -n -i pcg src production scripts` matches only the entities of
`simple_pcg_solver.f90`, their uses, and comments that name the algorithm (the matching lines are listed in
Progress by file); `python3 scripts/check_guide_imports.py` passes; the report written.

### Part D: the surviving accumulation work

Phases 13 to 16 are Phases 0, 3, 4 and 5 of `shared_lattice_accumulation.md`, read with decision 31. That
note's text is the specification; only what decision 31 changes is restated here.

**Phase 13, the base.** Its Phase 0 on the tree of Phase 12, without the gridding cases: the identity cases
twice, the benchmark tables and frozen bounds of `rec3D_accum_bench`, the oracle errors of its rule 9 (d),
and its decision 6's profile of a probe-EM iteration.
Exit: bounds and oracle errors frozen with checksums; the verdict on the 15 % premise written.

**Phase 14, FLEX's accumulations by range**, if Phase 13 lets it: its Phase 3 for the two routines of the
coupled operator, with the partition module and the measure-only entry `flex_mstep_bench`.
Exit: its Phase 3 exit, without `insert_planes_multi`; or the skip recorded.

**Phase 15, one order for the walk.** Its Phase 4.
Exit: its rules 9 (c) to 9 (f); the probe's output for each deleted entity; `rg` finds none of
`accumulate_rhs_density`, `slab_k_range`, `slab_count`, `slab_planes`, `nranges` in `src/`.

**Phase 16, documents and report.** The reconstruction policy and the decision log (present tense, with the
rounding change of Phase 15 stated), the test policy, a Part D section appended to the report with the Mac
read's commands and keep rule; the superseded note moves to `rejected/` with the class "superseded" when the
maintainer commits, and this note to `completed/`.
Exit: fast gate on the final tree; no job of the run left; `git status --porcelain` in the report.

### File table

Paths are under `src/main/` unless they start with `doc/`, `production/`, `scripts/`, `src/` or `.github/`.
Files are listed under today's names; a file renamed in Phase 12 keeps its row.

| File | What | Phases |
| --- | --- | --- |
| `volume/simple_frozen_accum.f90`, `_tester.f90` | PCG sets; no version, no backend | 1 |
| `strategies/parallelization/simple_rec3D_pcg_strategy.f90` | frozen handshakes; receives `filter_pcg_nonuniform_maps`; guards reworded; renamed | 1, 5, 12 |
| `volume/simple_reconstructor_pcg.f90`, `_tester.f90` | an accessor for the frozen add, if needed; magic; renamed; the walk's one order | 1 (if needed), 5, 12, 15 |
| `simple_final_rec.f90` | add-on refusals; backend branches | 1, 5 |
| `commanders/simple/simple_commanders_solve3D.f90`, `simple_commanders_solve3D_chunks.f90` | add-on and chunk guards; class-average child; default line | 1, 2, 4 |
| `solve/simple_solve3D_manifest.f90`, `_tester.f90` | ruling 6; key names | 1, 5 |
| `solve/simple_solve3D_controller.f90`, `simple_solve3D_utils.f90`, `simple_solve3D_reseed_tester.f90`, `simple_solve3D_symmetry_tester.f90` | decision 7; test passes | 2, 4 |
| `params/simple_parameters.f90`, `_parse.f90`, `_phases.f90` | `unfil_unmasked`; defaults; key removal; the two renamed keys | 3, 4, 5 |
| `strategies/parallelization/simple_fractionate_model_strategy.f90`, `_tester.f90`, `commanders/simple/simple_commanders_motion.f90`, `motion/simple_dose_series_manifest.f90` | ruling 8 | 3 |
| `strategies/parallelization/simple_rec3D_strategy.f90`, `simple_rec3D_service.f90`, their testers | default; then the selector and gridding dispatch | 4, 5 |
| `strategies/parallelization/simple_refine3D_strategy.f90`, `_tester.f90` | the nine branches; the FSC plot; chain staging test | 5 |
| `strategies/search/simple_strategy3D_matcher.f90`, `simple_matcher_3Drec.f90` | worker arms; `calc_3Drec` and partial writers | 5 |
| `strategies/parallelization/simple_volassemble_strategy.f90` | refuses the frozen handshakes (its gridding sets are gone); deleted after the move of decision 14 | 1, 5 |
| `commanders/simple/simple_commanders_rec.f90`, `simple_commanders_rec_distr.f90`, `production/simple_private_exec_driver.f90`, `apis/simple_private_exec_api.f90`, `ui/simple_private_prgs.f90` | worker arm; `volassemble` program | 5 |
| `commanders/simple/simple_commanders_refine3D.f90`, `simple_commanders_flex_pca.f90`, `simple_commanders_flex_tree.f90`, `simple_commanders_pose_student.f90`, `simple_commanders_resolest.f90` | defaults and flex policy lines; ruling 13 | 4, 5 |
| `simple_refine3D_flex_init.f90`, `simple_refine3D_states_controller.f90` | ruling 9 | 4 |
| `strategies/parallelization/simple_flex_tree_strategy.f90`, `src/defs/simple_defs_flex.f90` | forwarded keys; the flex budget constants (decision 25) | 4, 9 |
| `commanders/single/single_commanders_tomo.f90`, `single_commanders_nano3D.f90`, `ui/single/single_ui_nano3D.f90` | SINGLE callers and UI | 4, 5 |
| `ui/simple/simple_ui_reconstruct3D.f90`, `simple_ui_refine3D.f90`, `simple_ui_solve3D.f90`, `simple_ui_heterogeneity.f90` | defaults, then inputs, activations and the two key names | 2, 4, 5 |
| `volume/simple_halfmap_diagnostics.f90`, `strategies/parallelization/simple_postprocess_strategy.f90`, `volume/simple_refine3D_provenance.f90`, `_tester.f90` | ruling 13; sidecar name | 5 |
| `src/defs/simple_refine3D_fnames.f90`, `simple_cmdline.f90` | gridding file names; the artifact names of decision 30; nothing else (the frozen handshake keys stay) | 5 |
| every source that names one of the two renamed keys or an artifact file (`rg -l "maxits_pcg|pcg_mskfile|_pcg_support"`, 36 files at the base) | the first two rows of decision 30 | 5 |
| `volume/simple_reconstructor_openmpoffload.f90` | deleted | 5 |
| `flex/run/simple_flex_pca_state_service.f90`, `simple_flex_pca_project_gateway.f90`, `simple_flex_pca_application.f90` | state maps and environment without the two keys | 4 |
| `volume/simple_pcg_lattice.f90`, `volume/simple_rec_samples.f90` (new), `volume/simple_pcg_lattice_tester.f90` | the sample set (decision 22); renamed; the slab helpers' removal | 8, 12, 15 |
| `flex/fit/` (folder): `simple_flex_reconstructor_latent_ops.f90`, `simple_flex_pca_basis.f90`, `simple_flex_pca_embed.f90`, `simple_flex_pca_polar.f90`, `simple_flex_pca_fit_types.f90`, `simple_flex_pca_fit_driver.f90`, `simple_flex_probe_fit.f90`, `simple_flex_probe_fit_estep.f90`, `simple_flex_pca_plane_cache.f90`, a new module for the model volume | projection, model volumes, initializers | 8 |
| `flex/fit/` (folder): `simple_flex_pca_mstep.f90`, `simple_flex_pca_pcg.f90`, `simple_flex_probe_fit_update.f90`, `simple_flex_probe_fit_engine.f90`, `simple_flex_probe_fit_crossfsc.f90`, `simple_flex_pca_crossfsc.f90`, `simple_flex_pca_pairmerge.f90` | the M-step on the lattice; the accumulations by range | 8 (hand-over), 9, 14 |
| `flex/run/simple_flex_pca_records.f90`, `simple_flex_pca_run_types.f90`, `flex/README.md` | model record; imports; module map | 8, 10, 12 |
| `flex/simple_flex_pca_tester.f90`, `flex/simple_flex_pcg_tester.f90`, `flex/fit/simple_flex_pca_pcg_tester.f90`, `flex/fit/simple_flex_probe_fit_tester.f90`, `flex/run/simple_flex_pca_application_tester.f90` | adjoint check, team check, arms, codec; the range reference | 8, 9, 10, 14 |
| `volume/simple_reconstructor.f90`, `simple_reconstructor_tester.f90` | deleted (the names are reused in Phase 12) | 10 |
| `volume/simple_pcg_atomic_prior.f90`, `_tester.f90`, `opt/` (uses of the renamed lattice and operator only; the engine keeps its names) | renamed | 12 |
| `volume/simple_pcg_halfset_tester.f90`, `simple_pcg_sparse_tester.f90`, `simple_trail_chain_manifest_tester.f90`, `strategies/search/simple_strategy3D_cont_1jyx_tester.f90`, `image/simple_accum_blend_tester.f90`, `sigma2/simple_sigma2_bootstrap_tester.f90` | ruling 16; renamed | 5, 10, 12 |
| every source that names an entity of decision 30 (`rg -il pcg src production`, 106 files at the base) | renamed uses only | 12 |
| `volume/simple_lattice_ranges.f90` (new, if Phase 14 runs) | the partition arithmetic | 14 |
| `commanders/test/` (folder): `simple_commanders_test_class.f90`, `simple_commanders_test_highlevel.f90`, `simple_commanders_test_highlevel_*.f90` (`_backends` deleted, `_recbench` split, `_pcg`, `_cont`, `_refinement_loop`, `_addon`, `_msworkflows`, `_pose`, `_flex`), `simple_commanders_test_single.f90`, `simple_test_flex_phantom_fixture.f90`, `simple_test_pcg_fixture.f90`, `simple_test_registry.f90` | ruling 16; entry and suite names; the Part D benchmark entry | 1 to 5, 10, 12, 14, 15 |
| `exec/simple_test_exec_highlevel.f90`, `ui/simple_test/simple_test_ui_class.f90`, `simple_test_ui_highlevel.f90`, `production/CMakeLists.txt` | routers, `suite=` help and CTest names of removed and renamed suites and entries | 5, 10, 12, 14 |
| `scripts/plot_refine3d_bench.py`, `scripts/check_flex_dag.py` | bench labels; flex layers and module names | 5, 8, 10, 12 |
| `AI_notes/policies/3D/` (`reconstruct3D_pcg_policy.md`, `solve3D_addon_policy.md`, `solve3D_chunks_policy.md`, `solve3D_policy.md`, `solve3D_cavgs_policy.md`, `refine3D_policy.md`, `refine3D_auto_policy.md`, `refine3D_local_policy.md`, `automasking_policy.md`, `wave_model_policy.md`, `separate_alignment_and_reconstruction_*.md`) | each in the phase that changes its contract, the rest in 6; the policy's rename and its links in 12 | 1, 2, 5, 6, 12, 16 |
| `AI_notes/policies/` (`fractionate_model_policy.md`, `NU/nonuniform_filtering_policy.md`, `importance_sampling_fractional_update_policy.md`, `heterogeneity/refine3D_states_cavgs_policy.md`, `layering_and_project_ownership_policy.md`, `test_environment_policy.md`, `fsc_area_score_policy.md`, `phase_shift_ctf_policy.md`, `2D/particle_cache_policy.md`, `README.md`) | as above | 3, 5, 6, 10, 12, 16 |
| `doc/algorithms/reconstruction.md`, `fractionate_model.md`, `README.md`; `AI_notes/specification/glossary.md`; `doc/user_guide/` (every page that names a renamed key) | living descriptions | 6, 12 |
| `doc/algorithms/heterogeneity_analysis/flex_pca.md` | the M-step and the projection as built | 12 |
| `.github/skills/`: `simple-main-volume` (+ `references/lifecycles.md`), `simple-refine3d` (+ references), `simple-nonuniform-regularization` (+ reference), `simple-frac-update-trailing` (+ reference), `simple-main-strategies-parallelization`, `simple-main-strategies-search`, `simple-main-nu-filt` (+ reference), `simple-solve3d-importance-sampling` (+ reference), `simple-main-commanders`, `simple-main-root` (+ reference), `simple-main-opt`, `simple-main-interp`, `simple-architecture`, `simple-main-flex`; `CLAUDE.md` where a routing line names a removed step or a renamed module | ruling 19 | 6, 12 |
| `AI_notes/notes/rejected/shared_lattice_accumulation.md`, `automsk_order.md`; `AI_notes/notes/completed/pcg_decision_log.md`, `pcg_backend_overview.md` | superseded banner (with this plan) and Part D's Progress; banner; the dated entries Part D adds | plan, 12, 16 |

## Progress

(one entry per phase, written by the run)

### Phase 0, baseline (2026-12-02, interactive session)

- Machine: Linux 4.18 (el8), 96 cores, GNU Fortran 15.2.1; load 1.2 before the build. Base `a655468c2`
  (master had moved from the planning base `eef2daff1` by one commit, `nice/CMakeLists.txt`, outside the
  table). The session works in the maintainer's checkout with the existing `build/` (the repository's
  incremental-build rule), not in a copy as section 7 says for an unattended run; the lazy baseline builds
  the base in a worktree if it is ever needed.
- Build: `make -C build -j48`, 2 min 15 s, exit 0; 6 warnings, all linker "requires executable stack" notes
  on objects outside the table (pre-existing). Fast gate: 15 of 15 suites passed, 25 s. `make install`: exit 0.
- (a) Under `ml_reg=no` the PCG master writes the base pair as the standard halves
  (`recvol_stateNN_even.mrc`, `_odd.mrc`) and the merged map with its sidecar (`solve_kind=base`); it writes no
  `_unfil` pair (only under `ml_reg=yes`) and no sidecar for a half. Consequence for Phase 3: ruling 8 is met by
  pointing `fractionate_model` at the standard halves; the master needs no new output.
- (b), (c) `parameters` always derives `msk` and `msk_crop` (`simple_parameters_phases.f90`, mask block): an
  absent `mskdiam` falls back to `(box - COSMSKHALFWIDTH) * smpd`, a zero one too, with a warning. The PCG guard
  `msk <= 0.5` can therefore not trip on any box above about 8 pixels. Every class-average route also passes
  `mskdiam` (solve3D_cavgs UI input; stream p03 always, p07 when positive). Consequence: decision 7 needs no
  `mskdiam` work in Phase 2; the same holds for the SINGLE and tomo callers.
- (d) Users at the base: `simple_volassemble_strategy` by `simple_rec3D_service`, `simple_refine3D_strategy`
  (three places) and `simple_commanders_rec_distr`; `simple_matcher_3Drec` by FLEX (plane preparation),
  `simple_site_rank` (plane preparation, stays), the PCG strategy (`write_rec3D_bench`,
  `count_inserted_poses`, stay), the service, the matcher, the rec commander and the offload module
  (`calc_3Drec`, removed in Phase 5); `simple_reconstructor` outside FLEX by the files the table already
  lists. No user outside the table.
- (e) The entries' command lines name removed or renamed keys only in files the table owns
  (`_highlevel_cont` line 569, `_highlevel_flex`, `_single` line 2025, the phantom fixture). Finding for
  Phase 9: the phantom fixture pins `maxits_pcg=4`, so `flex_pca_blobs` would not judge the ruled budget of 2;
  Phase 9 removes the pin.
- (f) Premise corrected. The three post-hoc FSC files are written by `phase_rand_fsc` in
  `src/utils/filter/simple_fsc.f90`, whose other caller is the user program `fsc` on supplied half maps
  (`exec_fsc`, `simple_commanders_resolest.f90`). Ruling 13 is read as removing the post-hoc correction from
  reconstruction assembly (`evaluate_halfmap_pair`'s gridding branch, the refinement's FSC plot) only;
  `phase_rand_fsc`, its tester and the three file-name functions stay for `fsc` (skill `simple-dead-code`: a
  user program's API is not the run's to delete). Sidecar readers: postprocess, the dose-series manifest, the
  reference-set provenance and three testers, all in the table.
- (g) None of the new names of decision 30 exists in `src production scripts AI_notes/policies .github/skills
  nice`. `mskfile` appears only as a dummy argument of two test routines and in a script's regex of user file
  keys; neither is a module entity.
- Read ahead for Phase 1: the frozen add uses `add_raw_accum_weighted` at weight 1.0 (exact, so the bit-for-bit
  sum holds by construction; `add_raw_accum` cannot be used, it enforces the part order of one reduction).
  The frozen provenance leaves out `msk`, which the chain provenance includes: gridding never checked the mask
  of a set, and a carried set read by a later add-on with an overridden `mskdiam` must still be accepted.
- What it means, in short: the base is green and every premise holds or was corrected; Phase 3 and decision 7
  shrink, ruling 13 narrows to assembly. No stop condition met.

### Phase 1, add-on chains on PCG (2026-12-02)

- Files: `volume/simple_frozen_accum.f90` (PCG sets: two raw halves `<fbody>_{even,odd}.bin` per state and box,
  `write_set_half`/`publish_set`/`set_status`/`add_set_half`/`import_set` replace the four gridding routines; no
  version and no backend in the context, the set manifests or the carried bundle), its tester (rewritten on PCG
  reductions from seeded planes; the gridding density-header case went with the gridding sets),
  `simple_rec3D_pcg_strategy.f90` (the three handshakes, the add, the writes, `pcg_frozen_provenance`, frozen
  counts kept apart from the cohort's), `simple_volassemble_strategy.f90` (refuses the handshakes; outside the
  table's phases until a row was added before the edit), `simple_final_rec.f90`, `simple_commanders_solve3D.f90`,
  `simple_commanders_solve3D_chunks.f90`, `solve/simple_solve3D_manifest.f90` and tester; policies
  `solve3D_addon_policy.md`, `solve3D_chunks_policy.md`.
- Decision taken in the code, within rulings 5 and 6: until Phase 4 makes PCG the default, the add-on and its final
  reconstruction set `rec_backend=pcg` where they set `gridding` (the gridding sets no longer exist);
  `solve3D_chunks` drops its forcing line (its `solve3D` defaults to PCG, its add-ons force it).
- Exits: build clean (no new warning); fast gate 15 of 15; `unit_reconstruction suite=frozen_accumulator` 45 of 45,
  with the word-for-word sum shown able to fail (planted add weight 0.5: 6 of 45 failed, plant removed, 45 of 45);
  `unit_project` `solve3D_manifest` 145, `solve3D_addon_report` 17, `solve3D_chunks_plan` 68; `unit_core
  suite=command_line` 69; all pass. `test=solve3D_addon nthr=8`: normal stop, every check passed, 411 s; union
  map against truth 0.998 (floor 0.90), union FSC=0.143 4.56 A (gate 5.74), cohort pose excess -0.005 deg (ceiling
  10); the log shows 64 frozen adds, 2 frozen and 4 carried sets written, 2 adopted, no VOLASSEMBLE line.
  Log: `/tmp/pcg_only_runs/p1_addon/run.log`. `rg -i "gridding|_VERSION"` over the three files of the exit: none.
- What it means, in short: the add-on chain runs on the PCG master end to end and passes its own gate.

### Phase 2, class-average stages on PCG (2026-12-02)

- Files: `solve/simple_solve3D_controller.f90` (`set_refine3D_backend_policy` deleted; every stage takes the run's
  backend), `simple_commanders_solve3D.f90` (the class-average child keeps the PCG keys; `solve3D_cavgs` defaults to
  PCG until Phase 4), `ui/simple/simple_ui_solve3D.f90` (help), the stage-rules tester (a class-average stage carries
  the run's backend); policies `solve3D_policy.md`, `solve3D_cavgs_policy.md`.
- `strip_pcg_backend_keys` stays: it also keeps the command lines of three children that do not reconstruct (symmetry
  map, reprojection, selection) sparse; only its use on the class-average child is gone.
- Exits: build clean; fast gate 15 of 15; `unit_reconstruction suite=solve3d_cavgs_stage_rules` 1,311 of 1,311.
  `simulated_workflow suite=6vxx`: (entry below).

### Phase 3, the fraction export on the sphere (2026-12-02)

- Files: `simple_rec3D_pcg_strategy.f90` (the base pair is also written as the `_unfil` pair in every run: gridding
  wrote it under `ml_reg=no` and five readers take it: postprocessing's pair, the refine3D start volumes,
  `flex_pca mode=tree`, `validate_pose_student`, `fractionate_model`; a write, no numerics), `simple_dose_series_manifest.f90`
  (requires `solve_kind=base`, `solve_support=sphere` where a sidecar exists), `simple_fractionate_model_strategy.f90`,
  `simple_commanders_motion.f90`, the parameters (`unfil_unmasked` deleted), `simple_volassemble_strategy.f90`
  (its unmasked branch), `simple_rec3D_service_tester.f90` (the gridding unmasked-export case deleted);
  `fractionate_model_policy.md`, `doc/algorithms/fractionate_model.md`.
- Exits: build clean; fast gate 15 of 15; `unit_motion suite=fraction_dose_metadata` 35, `unit_reconstruction
  suite=dose_series_manifest` 92, `unit_core suite=parameters` 75, all pass; `check_cli_chain.py` passes;
  `rg unfil_unmasked src`: none. Library suites: (entry below).
- `test=lib_reconstruction suite=fraction_dose_export` 3,286 of 3,286 (19 s) and `suite=dose_filter3d` 1,138 of
  1,138 (7 s), both on the PCG master (36 PCG solve lines, no VOLASSEMBLE line). Phase 3 exits met.

### Phase 4, every caller on PCG (2026-12-02)

- Defaults: `rec_backend` and `rec_states_backend` default to `pcg` in `parameters`, in `create_rec3D_strategy`, in the
  service's request and in the UI (`reconstruct3D`, `bootstrap_rec3D`, `refine3D`, `autorefine3D_nano`, flex state maps).
- Removed: every "if undefined, pcg" line (`refine3D_auto`, `refine3D_local`, `refine3D_states_cavgs`, `solve3D`,
  `solve3D_cavgs`, `flex_pca`), every explicit backend on a child (the add-on and its final reconstruction,
  `fractionate_model`, the motion commander, the FLEX state service and gateway, `flex_pca mode=tree`, `refine_tomo`'s
  refinement), the flex-initialization policy's two backend fields (`refine3D_states` no longer forces the gridding
  M-step), `refine_tomo`'s gridding first map (now PCG on the sphere; its helper lost the backend argument).
- Found while editing: three places read the backend from a command line and treated an absent key as "not PCG"
  (`bootstrap_rec3D`'s cold-solve budget and lag-one support reference, `solve3D`'s `_unfil` start-volume rename,
  `flex_pca`'s PCG defaults). With PCG a default rather than an explicit key they would have silently lost those
  steps; an absent key now means PCG. `flex_pca` refuses `maxits_pcg < 1` (ruling 9).
- Tests: the selector tester expects the PCG default; the symmetry handoff tester is ported to the PCG trailing chain
  (it named gridding's chain files, which Phase 5 deletes); `_highlevel_cont`, `_refinement_loop`, `_single` no longer
  set a backend. The testers that loop over both backends (stage rules, refine3D staging, service, FLEX application
  arms, `rec3D_backends`) still test the gridding path, which exists until Phase 5, and go with it there.
- Exits: build clean; fast gate 15 of 15; `test=units` 182 of 182 groups, 26,240 of 26,240 checks;
  `rg "'gridding'" src production` outside the selector's `select case` and UI choice lists, the gridding
  implementation and its testers, the refinement's gridding FSC plot and the post-hoc FSC caller (Phase 5): none.
- Environment finding: `/tmp` is mounted `noexec` on this machine. `qsys control` (`test_failed_local_parts`)
  fails there because its part scripts cannot run, and passes under `build/test_runs`; every later run of this
  plan runs under `build/test_runs/pcg_only/`. The Phase 1 to 3 runs in `/tmp` were unaffected (they run no part
  script), and the 6vxx run of Phase 2 started there before this was found.

### Phase 5, the selector and the backend deleted; outward names (2026-12-02)

- Keys: `rec_backend`, `rec_states_backend` deleted (declaration, binding, validation, every UI input, every
  activation on them; the PCG controls are always shown). `atm_prior` lost its backend requirement. Renamed:
  `maxits_pcg` -> `maxits_rec`, `pcg_mskfile` -> `mskfile` (35 files); artifacts `rec_raw_state*`, `rec_trail_state*`,
  `<vol>_support.txt`, magic `SIMPLE_REC_RAW04`, tags `recraw-v2`, `rectrail-v3` (`scripts/clean_solve3D_dirs.sh`
  follows). `rho_floor` (read by gridding assembly only) is no longer set.
- Deleted: `simple_volassemble_strategy.f90` (after moving `filter_pcg_nonuniform_maps` into
  `simple_rec3D_pcg_strategy.f90`), `simple_commanders_rec_distr.f90` and the private program `volassemble` with its
  dispatch, API import and registration, `simple_reconstructor_openmpoffload.f90`, `calc_3Drec` and the gridding
  partial-reconstruction routines of `simple_matcher_3Drec.f90` (its plane preparation and the two helpers the PCG
  strategy uses stay), the gridding partial and chain file names, the service's backend constants, field,
  resolution and `assemble_gridding`, the service's unused master thread count, the PCG in-memory strategy type
  (merged into `rec3D_inmem_strategy`, decision 11), `prepare_assembly_cline`, `remove_partial_rec_files`, the
  gridding branches of chain carry-over and staging, the stage config's backend field. `strip_pcg_backend_keys` is
  renamed `strip_reconstruction_keys` (three children that do not reconstruct use it).
- Not found at this base: the shared-memory project write "only for the file-reading gridding assembly"
  (`publish_before_file_assembly`) is named by the strategies skill but no longer exists in the code.
- Ruling 13: `evaluate_halfmap_pair` has no backend argument and no post-hoc correction; postprocessing applies no
  mask (the B-factor estimate still windows the `_unfil` pair, which is analysis, not output); the sidecar's
  gridding solve kinds are gone; the refinement's three-curve FSC plot is gone.
- Tests: the selector tester (no backend resolution; four factory branches), the service tester (one backend; the
  trailing seed's mass checked against the applied mass directly), the stage-rules loop, refine3D_local chain
  staging, the chain-manifest round trip (renamed from "gridding"), the provenance and sigma2 testers, the cont
  test's chain check (the PCG manifest) are ported; `rec3D_backends` and `rec_insert_bench` (entries, router, UI) and
  the trailing-blend suite (`unit_image`) are deleted; the FLEX phantom fixture lost its two backend arguments and
  the application tester's five backend arms collapsed to two (`basis`, `cv_crop48`), ahead of Phase 10, because a
  distributed worker stops on an unknown key and `flex_pca_blobs` would have failed at checkpoint A.
- A defect of the edit caught by the gate: the staging routine's clean-up loop kept its old bound of 4 over the
  2-element array (segfault in `unit_cart_align3D`); fixed. A Debug build would have caught it at the bounds check.
- Exits: build clean (0 warnings); fast gate 15 of 15 with all static checks; `test=units` 181 of 181 groups,
  26,118 checks; the `rg` exit finds only `flex_pcg_support_volume` (a code name for Phase 12), one deliberate
  assertion that `rec_backend` is not recorded, and three testers Phase 10 owns. `test=lib_reconstruction`:
  (below, after the install).
- `test=lib_reconstruction` (CTest, 4 min 38 s): 4,536 of 4,537 checks. The one failure is the negative control of
  the symmetry handoff tester ported in Phase 4 ("the stale chain is blended, not discarded (the control is
  live)", generation 1 for 2): the PCG chain identity holds `pgrp`, so an old-frame chain seeded under `c1` is
  discarded by the `c2` reconstruction on identity alone and the control was not live (gridding's chain identity
  held no point group). Fixed in the tester: the old-frame seed is made under the target point group. Rerun below.
- Leftovers found by the documents pass and removed: the queue clean-up's `VOLASSEMBLE_FINISHED*` deletions
  (`src/utils/qsys/simple_qsys_funs.f90`) and a bench comment naming VOLASSEMBLE (`src/fileio/simple_bench_io.f90`);
  both files outside the table (mechanical).

### Phase 6, documents (2026-12-02)

- Delegated to an agent on a fixed list of facts (documentation only, no code, no build): the living policies,
  algorithm pages, glossary, user guide and 18 skill files (FLEX's left to Phase 12). Its sweep of the in-scope
  paths for every retired name finds only dated history clauses; `scripts/check_guide_imports.py` passes.
  Questions it raised that predate this run are listed in the report's open items (`automasking_policy.md` support
  kind `mixed`; the `1/sigma2` sentence of `reconstruction.md`; the NU-evidence envelope's source in
  `simple-main-nu-filt`). `unit_reconstruction suite=rec3d_backend` keeps its name (it now tests the strategy
  selection and the worker's extra entries); renamed in Phase 12.

### Checkpoint A (2026-12-02)

All entries through CTest on the tree of Phase 5 (build `build/`, runs under `build/test_runs/`), one at a time or
two together; logs in `build/test_runs/pcg_only/ctest_*.log`.

| Entry | Result | Wall | Numbers |
| --- | --- | --- | --- |
| `lib_reconstruction` | pass (after the tester fix above) | 4 min 38 s | 4,537 of 4,537 |
| `solve3D_addon` | pass | 6 min 41 s | (and Phase 1: union to truth 0.998, FSC=0.143 4.56 A) |
| `multistate_assignment` | pass | 2 min 56 s | |
| `cont_refine3D_1jxy` | pass | 10 min 43 s | |
| `flex_pca_blobs` | pass | 13 min 56 s | label accuracy 0.9905 shared, 0.992 distributed (floor 0.60); leading eigenvolume to truth 0.932 / 0.899; shared-distributed label agreement 0.9905 |
| `single_workflow_fcc` | pass | 16 min 34 s | |
| `lib_heterogeneity` | pass | 54 s | 44 of 44 (two arms) |
| `simulated_workflow_6vxx` | fail, a base failure | 37 min | see below |
| distributed `reconstruct3D` by hand | normal stop | 13 s | two queue parts; FSC=0.143 15.6 A; `_unfil` pair, sidecar `recvol_state01_support.txt`, no raw file left |

- `simulated_workflow_6vxx` fails its map gates: solve3D map to truth 0.455295 (floor 0.80), FSC=0.143 49.92 A
  (gate 6.0), pair pose error 72.1017 deg (ceiling 15). The run picked 73 particles from 16 movies and ran no
  class-average stage. Lazy baseline: the base `a655468c2`, built in the worktree `../SIMPLE_pcg_only_base`, fails
  with the same numbers to every printed digit (log `ctest_6vxx_BASE.log`, 39 min 34 s). A base failure, recorded
  and left; it also shows that Part A did not change this solve3D run. Its class-average route (Phase 2) is therefore
  not exercised by any entry of this run: it is in the maintainer's list (`solve3D cavg_ini=yes`, `solve3D_cavgs`,
  the stream's p03/p07).
- A first 6vxx attempt (Phase 2, started in `/tmp`) hung at motion correction: its queue scripts cannot execute on the
  `noexec` `/tmp`; stopped and rerun as above.
- Fast gate on the handed-over tree: 15 of 15.
- Patch: `/home/elmlundho/src/pcg_only_checkpoint_A.patch` (`git diff a655468c2` plus this note; 136 files changed,
  1,829 insertions, 6,694 deletions); `git apply --check` passes on the base.
- What it means, in short: Part A is complete. Every program reconstructs by PCG through one master; the keys,
  artifacts and outputs are final; every entry that ran passes except a solve3D map failure the base shares.

### Phase 7, reading and base numbers (2026-12-02)

FLEX gates on the Part A tree: the checkpoint A runs are the base (`lib_heterogeneity` 44 of 44; `flex_pca_blobs`
pass, 13 min 56 s, label accuracy 0.9905 shared / 0.992 distributed, leading eigenvolume to truth 0.932 / 0.899,
deconvolution noise scale 0.760 / 0.796, shared-distributed latent correlation 0.689; the log, with the 24
`-2logL/N` lines and the 48 M-step outcome lines, kept as `build/test_runs/pcg_only/flex_blobs_partA_base.log`;
master peak RSS 2.20 GiB) and `unit_heterogeneity` rerun here (pass, 2.5 s; operator (A) LS scale 0.99693,
(B) 0.99544, (E) symmetry 8.7e-6). `multistate_workflows suite=states` is Phase 11's.

(a) The operator `S` (`simple_flex_pca_pcg.f90`). `accumulate_rhs` deposits `pf^2 * conjg(T) y` of the full plane
disc (`k > 0` from the Hermitian mate) through the normalized KB window at `pf * [h,k,0] R`; `fold_rhs` keeps the
`h >= 0` half; `finalize_rhs` inverse-transforms on the padded lattice (unnormalized), crops, divides by `dep_c`
(the padded deposition envelope cropped to the native box), band-limits to the Nyquist ball and applies the
support. Its transpose is therefore `S u = padf^3 * G(F_pd(embed(u / dep_c)))` with `G` the lattice's
`gather_plane` geometry, and `<S u, y> = <u, S^H y> / (padf^2 box^3)`: the constant is the existing `pf^2` of
the deposit times the unnormalized inverse transform, and the kernels (`finalize`, `FLEX_PCG_KSCALE`) carry the
same one, so the solve is invariant to it. `S u` is the exact sample of `u`'s transform (scale 1/box^3, the
`sample_exact` of the tester), as today's gridding gather of `E*u` is (`env`, the 1x KB envelope `put_back`
multiplies in). What changes is only the basis read from file and the mean: today they are gathered without
`E` (an apodized projection), under `S` with the deapodization. Adjoint tolerance frozen: (E)'s
`32 eps sqrt(box^3)` (6.9e-4 at box 32; origin *existing test*), on the scaled identity above.
(b) Every use, by decision: `project_fplane`, `project_fplanes_mean_basis`, `exp_samples` in the E-step
(`fit_estep_former_polar`), `estimate_mean_scale`, `em_calibrate_noise_prior`, the embedding
(`simple_flex_pca_embed.f90`), `polar_project_recs` and `polar_hybrid_exact_accum` -> 21, 22; `mean_rec`,
`basis_recs`, `utilde`, `load_probe_basis`, `basis_recs_from_images`, `init_mean_reconstructor`,
`apply_cached_mean_scale`, the records (`simple_flex_pca_records.f90`, `_run_types.f90`) -> 23, 28;
`realize_hermitian_volume`, `basis_to_real_representatives` -> 28 (an `image` transform); `estimate_mean_from_data`
-> 28 (dead under `COV_MEAN_FROM_DATA = .false.`); `insert_planes_multi`, `Yeven`/`Yodd`, `rho_e`/`rho_o`,
`solve_coupled_basis_exp`, `add_invtausq2rho_coupled`, `put_back`, the tails' `compress_exp`/`mstep_gridcorr`
(`simple_flex_probe_fit_update.f90`, `simple_flex_pca_pairmerge.f90`), the H harvest (`simple_flex_pca_crossfsc.f90`)
-> 24 to 26, 29; the part blocks `cmat_e`, `cmat_o`, `rho_ex`, `rho_ox` (`flex_probe_part`, engine) -> 27.
(c) The polar bank gathers the mean and the basis at arbitrary native locations `r [cos, -sin] R_bank` on rings
(`polar_project_recs`), the hybrid part at the integer `(h,k)` of shells `0..rhyb` under the particle's rotation
(`polar_hybrid_exact_accum`); both are `rec_samples%new(lattice, locs)` with `locs` native, scaled by `padf`.
(d) `kpk` before `finalize` is the packed pair density on the physical slots `pijk` of the padded lattice (`h >=
0`, real); deposited without `pf^2`, it is the gridding density over `padf^3` at coincident points, so `kpk *
FLEX_PCG_KSCALE` is the density of decision 24 (shell index `nint(|k_pd| / padf)`). The preconditioner reads it on
the padded layout through the slot map; outside the band list the density is zero and the shell floor holds.
(e) Part files and the pair merge's stashes carry `cmat_e/o`, `rho_ex/ox` (gridding) and `kpk_e/o`, `rpk_e/o`
(PCG); decision 27 keeps the second pair.
No decision of 20 to 29 is contradicted. Memory: a model volume's padded transform is `(box+1) * (2 box)^2`
complex, about 67 MB at box 128 against the expanded lattice's 10 MB; the fixtures run at box 64 or below.

### Phase 8, projection on the PCG lattice (2026-12-02)

- New `volume/simple_rec_samples.f90` (`rec_samples`: a plane's or arbitrary locations' window geometry on the
  padded lattice, gathered from any packed transform at the native scale `padsc`; `gather_put_plane`,
  `project_plane`) and `flex/fit/simple_flex_lattice_volume.f90` (`flex_lattice_volume`: `u`, its own
  `pcg_lattice` geometry and the padded transform of `u / dep` that `prepare` makes; `plane_samples`,
  `point_samples`, `gather`, `put_plane`, `project_plane`, `apply_shell_filter`, `read_and_crop`). The module
  is layer 0 of `scripts/check_flex_dag.py`.
- The records hold `mean_vol` and `basis_vols` (renamed from `mean_rec`, `basis_recs`); the E-step, the polar
  bank, the hybrid exact part, the embedding, the mean scale, the noise calibration, the probe-worker basis
  load and the paired merge's hand-over gather through it, each parallel caller with one sample set per
  thread (`fit%iter%mean_es` also serves the hybrid part). `init_mean_reconstructor` is `init_mean_volume`,
  `basis_recs_from_images` `basis_vols_from_images`; `orthonormalize_representatives` returns images only (the
  projection-ready list it also built had no reader). Deleted with the compiler's agreement:
  `estimate_mean_from_data`, `form_reconstruction_plane`, `COV_MEAN_FROM_DATA`, `flex_window_apply_rec`.
- Decision 28: the data-free representatives are the impulse's cos/sin wave built in an `image`
  (`realize_impulse`), band-limited, then windowed; the inverse-KB multiply goes, since `S` deapodizes.
- The solve returns `u` (`flex_pcg_t%solve` fills it; `put_back` is gone), and both tails read it.
- Defect found and fixed: a plane band at Nyquist puts the sample disc `n(n+1)` past the padded lattice's wrap
  table (a KB window one index beyond it). The model gather, `accumulate`, `accumulate_rhs` and
  `subtract_mean_banded` now cap the disc at the lattice's `R^2` (gather_plane's disc), one sample set on both
  sides; no fixture's band reaches Nyquist, which is why it never showed.
- Checks (`suite=flex_pcg_operator`, `test_flex_gather_adjoint`, box 32 in `unit_heterogeneity`, box 64 in
  `lib_heterogeneity`): (G) adjoint relative error 3.0e-6 against the frozen 6.9e-4; (H) the conjugate-dropped
  negative control fails at 0.90; (I) the model gather equals `gather_plane` bit for bit; (J) a forced team of
  four equals the serial gather bit for bit.
- The M-step toy's data now come through `S`; the toy itself goes in Phase 9.
- Exit: fast gate 15 of 15; `unit_heterogeneity` 183 of 183; `lib_heterogeneity` 48 of 48; `flex_pca_blobs`
  pass, 13 min 34 s: label accuracy 0.9945 shared / 0.9945 distributed (base 0.9905 / 0.992), leading
  eigenvolume to truth 0.976 / 0.978 (base 0.932 / 0.899), shared-distributed latent correlation 0.928 (base
  0.689), label agreement 1.000 (base 0.9905); metrics `build/test_runs/pcg_only/p8/flex_blobs_metrics.tsv`;
  `rg -n "exp_samples|project_fplane|expand_exp" src/main/flex` returns nothing.

### Phase 9, the M-step on the lattice alone (2026-12-02)

- `flex_fit_mstep` holds the operator, the packed kernels and right-hand sides per half, the solved halves
  and the merge's stash of the packed sums; `Yeven`/`Yodd`, `rho_e`/`rho_o`, `insert_planes_multi`,
  `init_basis_reconstructor`, `solve_coupled_basis_exp`, `add_invtausq2rho_coupled`, `crossfsc_harvest_h` and
  the merge's `rotate_rho4_packed_add` are deleted. The ridge enters only through `set_ridge`.
- The solve starts from zero and runs `maxits_rec` (default 2) iterations; `FLEX_PCG_MAXITS_DEFAULT`,
  `FLEX_PCG_RTOL_DEFAULT`, the commander lines that set them and the fixture's `maxits_rec=4` pin are deleted;
  the UI shows the common default.
- Decision 24, as built: `finalize` keeps `kpk * FLEX_PCG_KSCALE` as the preconditioner's density;
  `prep_floor` and `prep_precond` follow `reconstructor_pcg`'s `finalize_density_accum`: per padded shell the
  mean diagonal density over the sampled voxels, the floor `PCG_RHO_FLOOR_FRAC` of it added, a component below
  `PCG_RHO_SAMPLED_FRAC` of it unmeasured and left out of the Krylov space (1/ridge where the cross-FSC ridge
  constrains it); the Tikhonov term `lam_rel` times the mean diagonal density over native shells
  `1..max(4,Rnat/4)`; the per-voxel `k x k` inverse is computed once per solve. `apply_precond` runs on the
  padded layout, bracketed like the operator by the Nyquist-ball band limit and the support.
  `PCG_RHO_SAMPLED_FRAC` moved from `reconstructor_pcg` to `simple_pcg_solver`, beside the floor (one
  definition, no numeric change). `harvest_h` takes H from `kpk` by native shell. Without the band limit
  and the measured threshold, the operator test (C) did not converge (the crop smears the padded spectrum
  past the native ball, and a floor-divided unmeasured voxel feeds the null space); with them (C) converges in
  5 iterations to 6e-4 (err inner 5.9e-3) against the gridding preconditioner's 16 to 8e-4 (6.2e-3).
- Part files (decision 27) carry Gamma, the likelihood sum, the mixture block and the packed kernels and
  right-hand sides; the sub-header is four integers, so an earlier part file fails the npairs check. The
  codec test round-trips every block bit for bit.
- Testers: the M-step toy (`test_mstep_toy`: the PCG solve against the per-voxel gridding solve, ruling 16)
  is deleted here rather than in Phase 10, since this phase's `rg` exit covers `src/main/flex`; the operator
  test's (A) and (C) take the density from `kpk`, and its envelope is computed in the tester.
- First gate run (before the fix below): `flex_pca_blobs` failed. Its `refine3D_states_cavgs` route (360 class
  averages) collapsed to one state and `write_discrete_state_project` refused the assignment; the main fits
  passed (0.9895 / 0.988) with the leading eigenvolume down to 0.85 / 0.84. The one diagnosis pass, on the
  library phantom (the same stall, 50 s a run): every solve with the cross-FSC ridge set stalled at relative
  residual 0.998 (CG step `alpha` ~3e-9 against 0.67 without the ridge, while the ridge was 4 % of the data
  term), and `M B x / x` was 1.05, so the preconditioner's density is on the operator's scale. The defect was
  this edit's: off the plane band the H harvest is small but above `COV_XFSC_H_FLOOR`, so
  `crossfsc_to_invtau2` returns a near-zero ridge there, and the first `prep_precond` gave unmeasured
  components and off-list voxels `1/ridge`, amplifying the leakage of `b`. Fixed by `reconstructor_pcg`'s own
  rule: an unmeasured component and every voxel off the band list are out of the Krylov space; the ridge
  enters the measured diagonal only. The phantom's ridged solves then reach 0.04-0.06 in two iterations.
- Exit (on the tree with the Phase 10 deletions below, which touch no FLEX production code): fast gate 15 of
  15; `unit_heterogeneity` 177 of 177; `lib_heterogeneity` 48 of 48; `flex_pca_blobs` pass, 13 min 5 s:
  label accuracy 0.9955 shared / 0.9965 distributed (base 0.9905 / 0.992), leading eigenvolume to truth
  0.980 / 0.979 (base 0.932 / 0.899), shared-distributed latent correlation 0.978 (base 0.689), label
  agreement 0.999, `states_cavgs` 3 delivered states (sub-average state accuracy 0.606; Phase 8 0.594), peak
  RSS 9.10 GiB (base 8.77 GiB); the M-step solves reach a relative residual of 0.06-0.08 in their two
  iterations from zero (base 0.07 after four warm-started ones), the merge's joint solve 0.021; metrics
  `build/test_runs/pcg_only/p9/flex_blobs_metrics.tsv`. The `rg` exit returns nothing in `src/main/flex
  src/defs` (the flex README's two stale lines were rewritten).

### Phase 10, the gridding reconstructor deleted; the tests finished (2026-12-02)

- Deleted: `volume/simple_reconstructor.f90` (`reconstructor`, `exp_samples`, `plane_batch`,
  `gridding_half_restore`, `insert_planes_multi`, `run_all_reconstructor_tests`) and
  `simple_reconstructor_tester.f90`, with the `weighted insertion` suite of `unit_reconstruction` (table,
  test UI `suite=` help, the test policy's row, skill `simple-main-interp`). Evidence: the Release build with
  `BUILD_TESTS=ON` links every target after the deletion, and `rg -n "simple_reconstructor\b|type\(reconstructor\)|class\(reconstructor\)" src production` returns nothing.
- `simple_pcg_halfset_tester`: the gridding control arm and its three assertions (finite gridding halves,
  differing gridding halves, the best lambda beating gridding) go; every assertion against the truth stays.
  `simple_pcg_sparse_tester`: the gridding arm and the relative assertion "PCG correlates with the truth as well
  as gridding" go (no floor is re-derived, ruling 16); the two-iteration budget, finiteness and the 3 %
  beyond-Nyquist bound stay, the correlation is printed.
- The 1JYX fixture (`simple_strategy3D_cont_1jyx_tester.f90`) builds its exact, perturbed and refined maps with
  `reconstructor_pcg`: one set of noise-normalized native planes, one solve per pose set with each particle's
  CTF and shift, the fixture's mask sphere as the support, the production budget of two iterations.
  `lib_cart_align3D` 52 of 52 (exact-pose map to truth 0.977, FSC=0.143 2.93 A; perturbed 0.858; refined 0.977).
- Not deleted, against the file table: stage 11 of `test=pcg_recon`. It compares `prep_imgs4rec`'s plane
  route with `prep_rec_observation`, and that route is FLEX's (decision 20 keeps it), so it still tests two
  live paths; its text now says so.
- `test_mstep_toy` went in Phase 9; the application tester's arms needed no change (Phase 5 left two, neither
  gridding).
- General API left without a user, for the maintainer (not deleted): `prep3D_inv_kbenvelope4mul` and
  `kb_stencil_inv_envelope_1d` (`interp/simple_gridding.f90`), `REC_POOL_MAXPLANES` and `REC_POOL_MAXBYTES`
  (`src/defs`). [Corrected 2026-12-03: the two constants were the gridding reconstructor's and went with it;
  `deapodize3D_inplace` was a third helper without a user. The three helpers were deleted after checkpoint B.]
- Exit: fast gate 15 of 15; `test=units` 25,912 of 25,912; `lib_reconstruction` 4,531 of 4,531 (4,537 less
  the six gridding-control assertions); `lib_heterogeneity` 48 of 48; `lib_cart_align3D` 52 of 52.

### Phase 11, final FLEX runs (2026-12-02)

On the tree of Phase 10 (the Phase 9 gate rerun was already that tree, built after its last code change):
`unit_heterogeneity` 177 of 177, `lib_heterogeneity` 48 of 48, `flex_pca_blobs` pass, and
`multistate_workflows suite=states` pass (6 min 2 s at eight threads: 3 states estimated, ARI 1.000, accuracy
1.000, minimum state recall 1.000, discrimination margin 0.451 (floor 0.40), median rotation error 1.23 deg
(ceiling 2), median shift error 0.048 px (ceiling 0.1), state maps to truth 0.997, FSC=0.143 4.6-4.7 A; log
`build/test_runs/pcg_only/p11/ms_states.log`).

| `flex_pca_blobs` | Part A (Phase 7) | Phase 8 (projection) | Phase 11 (M-step too) |
| --- | --- | --- | --- |
| label accuracy, shared / distributed | 0.9905 / 0.992 | 0.9945 / 0.9945 | 0.9955 / 0.9965 |
| leading eigenvolume to truth, shared / distributed | 0.932 / 0.899 | 0.976 / 0.978 | 0.980 / 0.979 |
| shared-distributed latent correlation | 0.689 | 0.928 | 0.978 |
| shared-distributed label agreement | 0.9905 | 1.000 | 0.999 |
| deconvolution noise scale, shared / distributed | 0.760 / 0.796 | 0.582 / 0.575 | 0.575 / 0.575 |
| `states_cavgs` delivered states, sub-average state accuracy | 3, (not kept) | 3, 0.594 | 3, 0.606 |
| M-step relative residual at iteration 2 | 0.07 (4 iterations, warm start) | (gridding warm start) | 0.06-0.08 (2 iterations from zero) |
| wall time | 13 min 56 s | 13 min 34 s | 13 min 5 s |
| master peak RSS | 8.77 GiB | 9.29 GiB | 9.10 GiB |

### Phase 12, names, Debug build, documents, report, checkpoint B (2026-12-02)

- Names (decision 30): one scripted pass (`reconstructor_pcg` -> `reconstructor`, `pcg_lattice` -> `rec_lattice`,
  `simple_rec3D_pcg_strategy` -> `simple_rec3D_exec` with `rec3D_worker_exec`/`rec3D_master_exec`,
  `pcg_atomic_prior` -> `rec_atomic_prior`, `simple_flex_pca_pcg`/`flex_pcg_t`/`flex_pcg_environment`/`FLEX_PCG_*`
  -> `simple_flex_pca_coupled_op`/`flex_coupled_op`/`flex_support_environment`/`FLEX_MSTEP_*`,
  `simple_flex_reconstructor_latent_ops` -> `simple_flex_latent_ops`, the four entries, the seven suites, the
  policy file `reconstruct3D_policy.md`; every other identifier `pcg` -> `rec`), checked first against every
  identifier in the tree (no collision: the two hits were prose and a Python string prefix); 110 files
  rewritten, 15 renamed (plain `mv`, nothing staged). Not one row at a time: the map was checked whole and the
  build passed on the first try. Fixed after the pass: three suite labels (`check_test_registry.py`), the engine's
  bare `pcg_solver` in one skill, references to dated doc files (`pcg_priors_history.md`,
  `pcg_batch_accumulation*.md`, `single_pcg_integration_unfinished.md`) and the test policy's history table of
  removed entries (`continuous_3D_pcg_reconstruction`, `flex_pcg`, `pcg_recon`, `pcg_frac_update` keep their old
  names). The bench report's `rec3D backend` line and argument were deleted.
- `rg -n -i pcg src production scripts`: the engine's entities and their uses (`simple_pcg_solver`, `pcg_solve`,
  `pcg_operator`, `pcg_solver_options`, `pcg_solver_outcome`, the `PCG_*` constants; the engine's tests in
  `opt/simple_opt_tester.f90` and `opt/simple_nlcg_solver_tester.f90`; aliases in
  `flex/fit/simple_flex_pca_coupled_op.f90`, `volume/simple_reconstructor.f90`, `simple_rec3D_exec.f90`,
  `simple_rec3D_wave_strategy.f90`, `simple_rec_atomic_prior.f90`, `commanders/test/*_frac.f90`, `*_rec.f90`),
  dated doc file names (`params/simple_parameters.f90`, `nu_filt/simple_nu_filter_vars.f90`,
  `cftc/simple_cartft_calc_tester.f90`, `ui/simple_test/simple_test_ui_highlevel.f90`,
  `volume/simple_rec_sparse_tester.f90`), and the word PCG in prose and log text in 74 files.
- Debug build in a copy (`../SIMPLE_pcg_only_debug`, `compile_debug.sh`): fast gate 15 of 15; `test=units`
  25,912 of 25,912 (373 s).
- Documents: FLEX's algorithm page (the one operator, the M-step from zero), README and skill (two silent rules:
  the operator identity and its check, the preconditioner's unmeasured rule); the volume skill and its lifecycle
  reference (no gridding); the reconstruction policy (sparse test, adjoint, stage 11 wording, the dated lines
  without the deleted keys' names); the glossary's padded box; the banner on `automsk_order.md`.
  `rg -il "rec_backend|volassemble|gridding backend"` over the living documents and skills returns nothing;
  `check_guide_imports.py` passes.
- Exit: fast gate 15 of 15; `test=units` 25,912 of 25,912; `lib_reconstruction`, `lib_cart_align3D`,
  `lib_heterogeneity` pass; `flex_pca_blobs` pass with Phase 11's numbers to every printed digit (the renames
  changed no behaviour). Report: [pcg_only_reconstruction_report.md](pcg_only_reconstruction_report.md).
  Patch: `/home/elmlundho/src/pcg_only_checkpoint_B.patch` (against `a655468c2`, with renames).

### After checkpoint B: `solve3D_chunks` removed (2026-12-03, maintainer's request)

Deleted: `simple_commanders_solve3D_chunks.f90`, `solve/simple_solve3D_chunks_plan.f90` and its tester (the
`solve3D chunks plan` suite of `unit_project`), the router case, the UI program, `CHUNKS_SOURCE_PROJ` and
`CHUNKS_BASE_PROJ`, `doc/policies/3D/solve3D_chunks_policy.md`; its mentions in the solve3D, add-on,
reconstruction, UI and test policies, the notes index and four skills. No command-line key was read by it
alone; `ui_program%accepts` keeps its other user (`solve3D_addon`). The dated implementation note stays.

### After checkpoint B: the gridding helpers without a user deleted (2026-12-03, maintainer's request)

Deleted from `interp/simple_gridding.f90`: `prep3D_inv_kbenvelope4mul`, `kb_stencil_inv_envelope_1d` and
`deapodize3D_inplace` (no reference outside the module: `probe_entity_users.py`, one run, build passed), and its
unused `simple_projector` import; the interp skill's deapodization rule names the remaining users. Kept:
`kb_stencil_envelope_1d`, `kb_stencil_centered_crop_inv_envelope_1d`, `prep2D_inv_instrfun4mul` (production
users). `REC_POOL_MAXPLANES`/`REC_POOL_MAXBYTES` had already gone with the gridding reconstructor in Phase 10.
Exit: fast gate 15 of 15; `unit_numerics` 2,665 and `unit_reconstruction` 2,557 assertions, 0 failed.

### Part D closed (2026-12-03)

Part D was not run from this plan. Its Phase 15 (one order for the walk, the reference loop, `nranges=0` and the
slab helpers removed) was built by the run `acc_walk` under `AI_notes/notes/completed/pcg_worker_accumulation.md`
and ported onto this plan's tree on 2026-12-03, with the reconstruction policy rewritten for it. Phase 13 (the base
measurements), Phase 14 (FLEX's two accumulations by range, on the 15 % premise of decision 31) and what is left of
Phase 16 are Phases 0, 4 and 5 of `AI_notes/notes/planned/accumulation_x86.md`, on the same rulings. This
note and its report moved to `completed/` the same day.
