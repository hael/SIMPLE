# `reconstruct3D` PCG policy

Contract of the code that runs today: the CTF-aware
preconditioned-conjugate-gradient (PCG) reconstruction, SIMPLE's one 3D
reconstruction (ruled 2026-12-02; gridding assembly is deleted). Unless asked, the
PCG reconstruction carries no regularization of its own beyond the ordinary FSC/SSNR
`P_tau` replay. The opt-in atomicity prior (`atm_prior`, `simple_rec_atomic_prior`)
is available on its documented path. The former PCG order prior was retired on
2026-11-21 after failing in the loop; the ordered-density mask its weight and
core guard informed was removed from the library on 2026-12-09.
Nonuniform filtering is the assembly-owned competition of
`simple_nu_state_filter` (policy 2026-09-06). The record of
the removed prior experiments -- the binary-envelope solvent prior (2026-08-27)
and the direct NU-evidence replay precision `Q_NU` with its auto-lambda and
auto-target controllers (2026-09-06) -- lives in
`AI_notes/notes/completed/pcg_priors_history.md`. A present-tense four-page
description of the reconstruction is `AI_notes/notes/completed/pcg_backend_overview.md`
and the dated list of decisions with their evidence is
`AI_notes/notes/completed/pcg_decision_log.md`; new decisions are recorded
there, and this policy is updated when a decision changes a contract.

Every reconstruction runs the PCG worker (`rec3D_worker_exec`) and the
PCG master (`rec3D_master_exec`); there is no backend
selector (its two keys were deleted on 2026-12-02). The production
`reconstruct3D` command runs independent kernel accumulation and solves for the even and odd
halfsets, writes the standard halfmaps and FSC, and forms the merged map by
averaging those two dense halfmaps. It supports both shared-memory execution and
distributed worker accumulation followed by a master solve. The former
`reconstruct3D_rec` command has been retired; there is one production workflow.

The add-on chains (`solve3D_addon`) reconstruct by PCG. Their
frozen and carried sets are raw PCG reductions
(`frozen_stateNN_boxBBBB_{even,odd}.bin` and a manifest). The PCG master adds a
consumed frozen set in `close_distributed_half_job` after the cohort chain is
written and before `end_accum`, with weight one, so FSC, regularization and NU
describe the union and the chain the cohort; a carrier publishes the union's
sums there too. The frozen context, set manifests and carried bundle carry no
version and no backend field
([solve3D_addon_policy.md](solve3D_addon_policy.md); until 2026-12-02 the
add-on reconstructed by gridding only). The even and odd halves are the project's partition
([refine3D_policy.md](refine3D_policy.md), section 5).

The production reconstruction supports full-box fixed-pose
reconstruction from raw or denoised particle sources, multiple populated
states, CTF-aware `cc` or `euclid`, point-group replication,
standard halfmap/FSC/merged-map names, project output registration, and the
usual final postprocessing handoff. FSC summaries include both the 0.5 and
0.143 resolutions and the cFAR diagnostic, using the same spherical or
density-envelope mask as the corresponding FSC. Each selected particle is read
once into its state/half accumulation and is never reread during PCG iterations.

In distributed execution, each worker atomically publishes one versioned raw
artifact per `(state,half,part)`. It contains the unfolded complex `B`, real
`D`, contributor count, applied weight mass, weight-set identity, geometry, and
provenance. The format is version 5 (magic `SIMPLE_REC_RAW05`, 2026-12-03): the
sums carry no shell weights (section 8), and a sum of an earlier version is
refused, a trailing chain of one re-seeded. Its
header carries the applied mass as a 64-bit real beside the integer contributor
count; under hard labels the mass is the count. It also carries the identity of
the state weight set the part was built under, its generation and layout
digest, both zero under hard labels. The payload, present only when the
contributor count is positive, is the half of each accumulator the fold reads,
one record per `m`-slice: for every `k`-row the entries `h = 0 .. lims3(1,2)-1`
followed by the wrapped Nyquist mate, the lattice's lowest `h` (the half
accumulators hold it at row `lims3(1,2)`, which no window reaches as itself),
cut after the row's last entry where `B`
or `D` is nonzero; the record leads with the kept length of every row. A cut
entry is +0 and adding it leaves a sum unchanged, so the reduction is the
same bytes as that of the whole half (version 3 wrote the whole half, about
twice the volume at box 240; version 2 the full both-sign-`h` lattice). No reader of
an earlier version is kept: a chain of an earlier version is stale and re-seeded.
The master validates and adds these artifacts in ascending part-number order,
and stops when a part's weight-set identity differs from its own. It deletes
each artifact as soon as it has added it (nothing reads it again): on one node
the page cache can then drop it before writeback and avoid flushing gigabytes
of raw artifacts to disk while the solves run. The two halves stream and sum their
payloads concurrently. They serialize file lookup, open, close and deletion
to avoid GNU Fortran's unit lookup race ([GCC PR118935](https://gnu.googlesource.com/gcc/+/bcf14085d8270f173ee6f1f4f9ae8352959e5ca1)).
Only after the complete state/half reduction does the master fold the RHS,
calculate rho floors, finalize `Khat`, or solve. Empty partitions publish a valid header-only artifact so the
association order and completeness check do not depend on particle balance.
Handing the parts' Fourier planes to a master that accumulates them instead was
measured on bgal (2026-12-12) and not adopted: the accumulation moved to the
master without shortening the run (`resident_volume_assembly_report.md` in
`AI_notes/notes/planned/`).

On the CPU route, when both halves are ready and the master has at least two threads, the two
PCG solves run concurrently with `floor(master_threads / 2)` threads each.
On macOS each half starts its OpenMP kernels from a separate host
thread to avoid a deadlock during nested OpenMP team teardown. The ML replay
and atomic-prior amplitude fits and re-solves use the same scheduling.
GPU base and ML solves run the halves in sequence. CPU atomic-prior fits and re-solves keep their
concurrent half teams even when the base solve used MLX. The GPU FFT assembly,
kernel PCG iterations and ML replay are described in the [MLX reconstruction policy](../mlx_reconstruction_policy.md).

Box cropping is supported under the constant-field-of-view contract
(`box*smpd == box_crop*smpd_crop`, enforced at entry). Fractional and trailing
reconstruction run in both execution modes through the one master route
(section 1); they must not silently fall back to matrix-free PCG.
The master integrates the fractional/trailing algebra — raw `(B,D)` chains
blended under the population rule as `(u/f) current + (1-u)(N/M) previous`,
where `M(s)` is the population the chain represents (read from the chain's
manifest, below) and `N(s)` the state's active updated rows, so the chain keeps
the mass of the represented population. Under a state weight set these
populations are applied masses, not row counts (section 1). Priors are applied
only after the blend (`test=rec3D_frac_update` is the equivalence gate). A chain of an older identity version (before
`rectrail-v3`) is discarded and re-seeded. The persisted chain is
continuous across constant-FOV crop growth: consecutive padded lattices share
their frequency step, so the smaller previous grid is an index-aligned central
subset and `add_raw_accum_weighted` embeds it by zero-extension. The chain
continuation identity (`rec_chain_provenance`) therefore excludes the crop
fields; a field-of-view change, a shrinking box, or any identity change
discards the chain pair and re-seeds it from the current sample. The one
recorded approximation is the old lattice's wrap rim: KB windows that wrapped
around the old period leave aliased mass in the outermost old shells, at or
beyond the producing stage's matching band and decaying as `(1-u)^k`.

The chain pair is one artifact set, published by its manifest
`rec_trail_stateNN.txt` (2026-10-07), beside the halves
`rec_trail_stateNN_{even,odd}.bin`. The manifest format is
`simple_trail_chain_manifest`, version 3. The master deletes it before
it writes the first half and writes it after both halves, so an interrupted
write never validates. It records the crop box and sampling, the project row
count, the state and the state count, a generation count, the byte sizes of both
halves, the represented mass `M`, the contributor count and the weight-set
identity. Before a chain is used, the master validates the manifest: it must
parse at this version and match the current weight-set identity, the state, the
state count and the sizes of both halves. A missing or invalid manifest makes
the pair stale, as does a raw header that fails the format, provenance or
geometry check. A stale pair is discarded and re-seeded from the current
sample. A chain built under another weight-set identity is therefore re-seeded,
never blended. A blend continues the generation count; a re-seed restarts it at
one. A failed manifest write is a warning, and the next iteration re-seeds.
A reconstruction that does not trail (the final reconstruction of a refinement)
leaves the pair and its manifest in place, so an
in-place continuation (`refine3D_auto refine=cont` on a finished run's project) reuses the
chain after validation and keeps the update history (2026-11-30; until then the
master deleted the pair there and left the manifest, so the continuation seeded a
new chain and reset `updatecnt`). The only deletion outside validation is the
symmetry-axis step of `solve3D` (`discard_trailing_chains`), since
a chain from before the re-orientation is in another frame.

Within one `refine3D` run (each `solve3D` stage is one) the master keeps the
chain in memory (2026-12-12). Both refine3D strategies own a `rec_trail_store`
(`simple_rec_trail_store`) for a trailing run, made in `initialize`, written in
`finalize_run` and killed in `cleanup`, and pass it to `rec3D_master_exec`. The
master looks a state's pair up there first; a held pair that no longer matches
the crop, sampling, chain identity or weight set is dropped and re-seeded, like
a stale pair on disk. It blends from the store with the file path's arithmetic
(`add_raw_records`, slice by slice through `add_raw_slice`) and puts the blended
pair back as the records a chain file holds (`pack_raw_records`), with the
manifest's numbers and a provenance stamp taken at publication
(`stamp_reuse_provenance`). `finalize_run` writes each pair with the bytes the
last trailing iteration that published it would have written, then the
manifest, then the provenance record, so the files at a run's end, and every
stage-boundary reader, are those of a run that wrote every iteration. The first
half put in a run deletes the manifest on disk: a run that dies before its end
leaves no valid chain, and its continuation re-seeds. The stage-boundary seeds,
`run_rec3D`, the final reconstructions and every caller without a store use the
files as above.

Each chain half is written at the full population of its state half: the rows
of that half that belong to the state (by label, or by weight above the
membership threshold of section 1) and, once any row has been updated, were
updated at least once. The master checks that a half's current contributors do
not exceed this full population only where a chain is written or blended:
under `trail_rec`, or on a seed request (`trail_seed=yes`). This population is
what the chain records, and nothing else uses it. A caller-owned weight
table reconstructs without a chain, and the project cannot count its
population. Under `trail_rec` the master also checks the reduced sample against
the latest sampled cohort: the contributor count under hard labels, the applied
mass to a relative 1e-3 under a weight set.

## 1. Production scope and fixed inputs

For each populated state and halfset, the master solves a CTF-weighted
fixed-pose least-squares problem with PCG. Orientations, in-plane
shifts, state assignments, half assignments, CTF parameters, phase shifts and
`ctfflag` are read from the project and are never optimized by reconstruction.
Neither objective weights the shells by a noise spectrum (section 8).
`mskdiam` supplies the spherical fallback support and `pgrp` is applied by
coordinate replication. Both `automsk=density` and `automsk=nu` select the conservative
density envelope during refinement. A particle final solves on its density support and measures its FSC in
its own mask, under `automsk=nu` the last refinement's NU envelope
([final_delivery_policy.md](final_delivery_policy.md)). `envfsc=yes` belongs to refinement: a standalone
reconstruction without the in-process spherical pair (`sphere_fsc`) refuses it.

Under `m_estimator=flex` the project's state weight set replaces the hard state
labels (2026-10-07). The set decides which states a particle is a member of
(the states that carry 95% of its squared weights, never a weight at or below
0.01; `simple_state_weight_set`), so one particle
can enter several states. The worker passes a member's weight to
`prep_particles`. That weighs both the
right-hand side `B` and the density `D` by the weight, so `H` and `b` carry
`w_i`. Populations are applied masses of the members, summed after the
threshold: the raw header mass, the trailing populations `N(s)` and `M(s)`, and
the sampled mass behind `f`. Under hard labels they are row counts. The project
handoff of the nonuniform-filter matching low-pass counts a weighted state as
populated by the effective sample size (ESS, `(sum w)^2 / sum w^2`) of its
members' weights. The handoff (`filter_rec_nonuniform_maps`) sets the
particles' `lp` and `lp_est` and writes the particle field to the project
unless the caller passes `write=.false.`, as the distributed `refine3D` master
does: it owns its project and writes the field once at the end of the
iteration. The PCG master (`rec3D_master_exec`) has no such
switch: it writes the particle field, its resolution fields included, once at
the end of its call. `state=X`
reconstructs state X
alone: under hard labels the rows labelled X, under a weight set every row whose
weight for X exceeds the threshold.

The reconstruction service (`simple_rec3D_service`) hands the PCG worker one of
three weight sources: the hard labels, the project's state weight set
(distributed workers open it themselves), or a weight table the caller owns.
The table is a transient source for the caller's own process. FLEX (`flex_pca`)
reconstructs its trial maps from it, one state per column, without a trailing
chain. Membership is the same as under a weight set, and the parts carry the
zero identity. The service refuses a table for the queue.

Both execution modes run one route: workers publish raw accumulators and the
master reduces, finalizes and solves them. Shared-memory execution runs it in
one process, as the only worker and then the master (2026-09-27; the separate
in-process solve route and its refusal of fractional and trailing
reconstruction are retired). Standard project volumes, halfmaps, FSC, cFAR, resolution fields and
postprocessing handoffs are written by the ordinary `reconstruct3D` workflow.
Per-half diagnostics record stop reason, requested/completed iteration count,
convergence flag, initial/final true relative residual, final relative update,
per-iteration residuals and timings.

Particle images are streamed through a bounded batch. The reconstruction calls
`begin_accum`, repeats `accumulate_batch`, closes with `end_accum`, and solves
with `solve_accum`; it never materializes all observed particle planes at once.
The two particle-dependent accumulated quantities are the weighted RHS and the
`|T_i|^2` Gram/sampling-density precursor. The RHS, preconditioner, and kernel
are derived from those quantities, so the PCG iteration itself performs no
particle-image I/O. Peak image/plane memory is therefore constant in particle
count.

Streaming accumulation fuses those two updates. For each particle it evaluates
the CTF once per sample and the rotated coordinate and KB interpolation window
once per range of the batch walk that the window reaches (section 4), then
updates both accumulators with the same window. The monolithic RHS
and density routines remain the monolithic test oracle; the streaming-versus-
monolithic gate covers both single-batch and multi-batch fused accumulation.
It gates `B` and the `D`-derived kernel directly at `1e-6` relative error. The
20-step volume comparison has a separate `5e-4` bound because the guarded
reciprocal preconditioner and Krylov recurrence amplify single-precision
accumulation roundoff; passing the volume gate cannot excuse failure of either
direct accumulator gate.

`B` is complex and `D` is real. Finalization computes the shell statistics of
`D` (the data scale, the ML prior's shell means, the density floor) in double
and in one order at every team: each layer of the third index is summed by one
thread in memory order (`layer_shell_sums`) and the layers are then added in
ascending order, so the sums do not depend on the team. They stay double sums on
the host under a device accumulation too. Finalization then produces the
reciprocal preconditioner and packed `Khat` together in one OpenMP pass limited
to the reachable Fourier sphere.

## 2. Where the code lives

| File | Contents |
| --- | --- |
| `src/main/volume/simple_reconstructor.f90` | `reconstructor` operator/solver type, raw accumulator format |
| `src/main/volume/simple_rec_lattice.f90` | `rec_lattice`, which `reconstructor` extends: padded-lattice geometry, KB window, wrap table and solve support (`set_window_sphere`, `set_window_volume`); the plane gather and scatter (`gather_plane`, `scatter_plane`), the wrap test and rim radius (`win_wraps`, `rim_free`, `sq_rim`) and the fold of the scatter accumulator (`fold_lattice_accum`); shared with the FLEX PCG operator and the wave operators, which sample the Ewald paraboloid with the same gather at a nonzero curvature (`AI_notes/policies/3D/wave_model_policy.md`); at zero curvature, the PCG reconstruction's case, the code is the PCG code bitwise |
| `src/main/opt/simple_pcg_solver.f90` | the preconditioned conjugate-gradient engine and `pcg_solver_outcome` |
| `src/main/strategies/parallelization/simple_rec3D_exec.f90` | PCG worker accumulation and master reduction and solve, for both execution modes; trailing chain, frozen sets, `filter_rec_nonuniform_maps` |
| `src/main/strategies/parallelization/simple_rec3D_service.f90` | reconstruction service: weight source, dispatch, naming, registration |
| `src/main/project/simple_state_weight_set.f90` | state weight set: members above a threshold, applied mass, ESS, identity |
| `src/main/volume/simple_trail_chain_manifest.f90` | trailing-chain manifest |
| `src/defs/simple_refine3D_fnames.f90` | raw `(state,half,part)` artifact, chain pair and chain manifest names |
| `src/main/commanders/simple/simple_commanders_rec.f90` | `reconstruct3D` commander |
| `src/main/ui/simple/simple_ui_reconstruct3D.f90` | `reconstruct3D` UI |
| `src/main/strategies/parallelization/simple_rec3D_strategy.f90` | shared-memory and distributed strategies around the service |
| `src/main/params/simple_parameters*.f90` | `rtol` and the other PCG parameters |
| `src/main/sigma2/simple_sigma2_files.f90` | shared, builder-free sigma2 discovery/loading |
| `src/main/commanders/test/simple_commanders_test_highlevel_rec.f90` | operator/solver tests (`test=rec3D_solve`) |

## 3. Statistical model

For volume `x` and 3-D transform `F`: `G_i` extracts an oriented Cartesian
Fourier plane by Kaiser-Bessel (KB) interpolation, `S_i` is the shift phase,
`C_i` the complex CTF (including the phase-flip convention), `N_i` the diagonal
noise covariance `sigma2_i`: in production one on every shell, divided by the
particle's state weight `w_i` under a weight set (sections 1 and 8). With
`K_i = N_i^{-1/2} C_i S_i G_i F`, the solver targets

```text
H x = b,    H = sum_i K_i^dagger K_i + Lambda,    b = sum_i K_i^dagger N_i^{-1/2} y_i
```

`Lambda = lambda*I` is a fixed positive prior, constant for one solve, with
the absolute coefficient `1e-3` (`REC_LAMBDA`). The relative-lambda CLI
(`rec_lambda_rel`) was removed as unused; the internal `set_lambda_relative`
mechanism and the deterministic linear fixed-band data scale `s_data(D)`
remain for tests, diagnostics, and future prior anchoring
(`pcg_priors_history.md`). A solve may receive a frozen real-space support. It is fixed
before CG starts; no state changes or nonlinear clipping occur during an
iteration, so the operator remains linear.

**The normal operator carries only the real weight `|T_i|^2 = |C_i|^2/sigma2_i`.**
The shift phase is unit-modulus and cancels between the forward and adjoint
passes of `K_i^dagger K_i`. The full complex `T_i = C_i S_i / sqrt(sigma2_i)` is
needed only for `b`, whose adjoint uses `conjg(T_i)` — required for shifted
particles and phase shifts even when the CTF itself is real.

### Output amplitude convention and scale continuity

Solved maps are written at the **data-quotient convention** — the plain
weighted least-squares solution, with no box-size scaling (the legacy
division/multiplication pair is retired,
`AI_notes/notes/completed/drop_legacy_box_division.md`). Deapodization is
applied inside the solver; PCG maps must never receive the gridding
correction or a second sampling-density correction. Scale continuity is a
contract: the euclid/sigma2 equilibrium survives any *stable* reference
amplitude but not an abrupt scale change between consecutive refinement
iterations, so any prior or convention change must
preserve the amplitude scale seen by matching (the historical
gridding-to-PCG handoff crash was exactly such a jump).

### ML two-map contract and starts

Refinement solves are two phases from one particle accumulation. The *base*
solve (`H_data + lambda I`) produces the `_unfil` half pair, which the master
writes as `recvol_stateNN_{even,odd}_unfil.mrc` in every run (before 2026-12-02
only under `ml_reg=yes`); FSC/cFAR and resolution metadata come from that pair (the FSC corrected in the
iteration's mask under `envfsc=yes`). It starts from zero, every
iteration: there are NO cross-iteration warm starts (policy 2026-09-10, PfCRT
regression `gridding_vs_rec`). Warm-starting from the previous iteration's
half maps carried an unconverged transient of a slightly different system
(new FSC prior, new poses) into the fixed 2-iteration budget, which cannot
pull it back; the replay's relative residual then grew iteration over
iteration to 10^3-10^4 in the failed runs and never fell below 1 in any run,
the shipped ML halves were CG transients, and the base pair, two warm
iterations from a stale start, carried no fine-shell evidence into the NU
competition at the take-off stage (0% of the mask at 7.96 A where gridding
had 6.4%). The fixed small budget from a state-free start is what the
simulated-data calibration validated: two iterations beat gridding, and
beyond five the residual moves but nothing interpretable in the map does.
Every solve line reports `INIT=` (the relative residual of the start, 1.0
from zero) next to `RESID=`. A solve from a nonzero start that
loses positive-definiteness returns `stop_reason=indefinite` from the solver
and is restarted once from zero (`solve_with_cold_restart`) before the
failure is fatal; the production solves all start from zero, and a solve from
zero that loses positive-definiteness fails immediately. Distributed recovery
is compute-only inside the even/odd sections; restart reporting and fatal handling occur afterward at the serial
finalization boundary. Solver callers that do not request an outcome retain
the historical immediate hard failure. The
regularized pair is the base pair's finalized operator with the FSC/SSNR
shell-diagonal `P_tau` installed (from the iteration's curve as reported; in a particle final from the curve
the final records, on whatever window it solves) (`regularize_finalized`, 2026-10-19): the
base pair keeps its operator, its RHS before the support and the raw `D` its
`end_accum` hands out; the regularized pair masks that RHS with the support
then in force, keeps `Khat` and the data scale, detaches the real-space
priors of the base solves and rebuilds `P_tau` and the preconditioner from
`D`. Neither the parts nor the trailing chain are read again, nothing is
folded or transformed again, and the operator equals a fresh finalization of
the same `(B,D)` bit for bit. Both halves' operators and `D` (about 32
box_crop^3 bytes per half) stay allocated from the base solve to the
regularized pair. The regularized map
is the closed-form optimum of the diagonal model on that operator
(`shrink_by_ml_prior`, 2026-09-14): the CURRENT same-half base solution's
Fourier coefficients on the padded lattice scaled voxelwise by
`(rho+floor)/(rho+floor+P_tau)`, i.e. by the ratio of the regularized and
base preconditioners; unmeasured voxels where the prior acts and everything
beyond the data sphere get factor 0 (the base map holds only support-leaked noise there,
which the factor 1 used to ship as a layer of power at Nyquist). The closed form is shipped as is (`maxits_ml=0`,
the default; `ITS=0`, `STOP=closed_form`, `RESID`/`MRES` its residuals
against the replay system; in refinement, where they cost three padded
operator applications per half and iteration, they are not computed and read -1). `maxits_ml>0` runs that many coupled PCG
iterations of the regularized system FROM the closed form (`rtol=0`, no
start rejection, an indefinite stop falls back to the closed form) and adds
a `CF MRES a -> b` line with the FSC between the start and the solved map
inside the band; the sidecar carries `closed_form_rel_resid_*` and
`closed_form_vs_solved_*`. Tested 2026-09-16 on bgal at box 256, where the
closed form's preconditioned residual reads 0.7-1.3 against ~0.1 in the
cropped stages: two iterations brought it to 0.3-0.7, changed the map
inside the band by FSC >= 0.965 and left every iteration's FSC0.5/0.143,
handoff and final map identical to three decimals, so the diagonal model
is adequate for the regularized member's jobs and the default is 0. The
former replay solve
(two CG iterations from a shell-isotropic FSC-shrunk base start, retired
2026-09-14) was prior-dominated over most of Fourier space, its start was
rejected on every anisotropically sampled dataset, and its L2 residual above
1 was mostly noise the prior refuses to fit; `pcg_decision_log.md`. With NU
filtering active the base (`_unfil`) pair seeds the NU candidate bank and the
regularized pair joins the competition as the auxiliary member. (The `nu_input=gridding|ml` alternatives of 2026-09-08 were retired
on 2026-09-09; records in `AI_notes/notes/completed/pcg_priors_history.md`.)
Neither precision nor lambda is ever accumulated into raw `B` or `D`.

Every shipped state volume carries a solve-support provenance sidecar
(`<vol>_support.txt`, `solve_support=density|sphere` and
`solve_kind=base|regularized`). Trailing never blends solved (finished) half
maps. When a blend is due and no chain exists, the master seeds the chain from
the current sample at full mass (raw sums scaled by `1/f`, logged as "SEEDED
FULL-MASS TRAILING CHAIN ...; THIS ITERATION USES THE CURRENT SAMPLE ONLY"),
scales the sums back by `f` and solves the current sample alone; the iteration's spherical diagnostic pair and its base maps are solved from those same sums. A state whose
realized fraction is below 0.001 (with at least one sampled particle) is
solved from its chain, carried unchanged, or, without a chain, keeps its
previous maps when the directory holds them (volume, half maps, FSC); with
neither, the run stops with an error. A state with no sampled particle is
skipped. The support kind field is provenance only (its
former consumer, the base warm-start selector, went with the warm starts).

PCG runs the one static NU competition (2026-09-18: the static ladder `[20,15,12,10,8,6,5,4]` A capped at `fsc/1.5` from the spherical pair during particle refinement (its FSC corrected under `envfsc=yes`), with the ML-regularized pair as one more member beside the finest retained rung, competing with it at zero prior cost (`ml_reg=yes`) -- the ed36eb4c solve3D machinery, the only NU mechanism since 2026-09-18). Integer
Potts coordinates, unit candidate masses, the four fixed evidence bands.
The matching handoff is the finest selected label with at least 1% of the
signal voxels at that label or finer (`nonuniform_filtering_policy.md`
sections 8 and 12).

Solve support is an `automsk` feature (policy 2026-09-06). With `automsk=no`,
the default in `solve3D`, every PCG solve, base and regularized replay, runs
on the spherical `mskdiam` support and no density envelope is built. With
`automsk=density` or `automsk=nu` the conservative density envelope is the support of BOTH the
base solve and the regularized replay. The envelope is made
from the previous iteration's prior-free average on the sphere (maintainer,
2026-12-09): the `_sphere` average beside a reference solved on another
window, else the prior-free pair (the `_unfil` halves under
`ml_reg=yes`, `_base` under `atm_prior=yes`, else the halves; the reference
volume only when that pair is missing, and the log says which), never from the
published reference (2026-11-13). A prior'd reference turned the order
prior's removals into support: what fell below the envelope threshold was
solved as zero and never came back (PorF cut in half with the retired prior).
A pair solved on the previous envelope carries that envelope's cut the same
way, which is why the average on the sphere comes first.
Local refinement stages the pair with the halves and the `_sphere` average with
the volume. The global FSC and cFAR are
calculated directly from the prior-free base halves. The `>>> FSC MODE` line
in the resolution report identifies their solve support. This is a
deliberate, reported choice, not a claim that a constrained estimate is free
of masked-FSC bias. With `envfsc=yes` the master corrects that FSC by phase randomization in the
iteration's mask before the spherical pair is released (`correct_iteration_fsc`; automasking policy,
"FSC"); cFAR stays the direct pair's.
During refinement with `automsk=density`, the density envelope supports both solves;
under `envfsc=no` no FSC is masked post hoc. A first solve without a
density source bootstraps on the sphere.

Before any reconstruction-derived density source exists, the base necessarily
bootstraps on the sphere and its completed pair supplies the conservative
replay support. No PCG map is multiplied by either mask after reconstruction.
The PCG master writes the density window it installed on a state's reference
solve as `automask3D_stateNN.mrc`. With `automsk=density` and NU filtering,
assembly uses that envelope to taper the local cutoff. If the bootstrap
solved only on the sphere, assembly saves the cutoff envelope derived from
the current prior-free pair under the same name. With `automsk=no`, an
explicit `mskfile` replaces the sphere for focused reconstruction. The volume support sidecar records `explicit`. Standalone reconstruction reports the
FSC on that support, solves no pair on the sphere and so writes no display.
Particle refinement measures its FSC on the sphere, from the spherical pair
whose average is also the display's source (corrected in the iteration's mask under `envfsc=yes`)
([automasking policy](automasking_policy.md), "Four roles, one window each").
Combining `mskfile` with an active automask mode is an input error.

The original-sampling final reconstructions launched by `solve3D` and
`refine3D_auto` are cold solves. They use a PCG iteration budget of at least
five; a larger user-supplied `maxits_rec` remains in force. An explicit
positive `rtol` may still stop a converged solve earlier. Ordinary refinement
iterations keep the default budget of two iterations from a state-free start
(the calibrated regime). The support, curve, displays and B-factor of a
particle final are [final_delivery_policy.md](final_delivery_policy.md); the
rest of this subsection is the iterations' and standalone `postprocess`'s.

Automatic map sharpening estimates its Guinier B-factor from the
display's source, the prior-free average on the sphere, between
`HPLIM_GUINIER` = 10 A (2026-09-26, RELION's `autob_lowres` default; was
20 A) and the FSC=0.143 cutoff. That average is density-windowed before the
fit (restored 2026-10-16, having been dropped 2026-09-21): solvent noise is
flat in resolution, so a fit over the whole support measures where the
signal sinks under that floor rather than the protein's falloff. On PfCRT,
whose support is about half solvent, the un-windowed fit gave B = -25
against -105 windowed -- 1.5x instead of 5x sharpening at the cutoff, and
visibly softer maps. The window masks only the temporary spectrum-estimation
copy. Postprocessing applies no mask to an iteration's or a reconstruction's
display: its source is the prior-free average PCG solved on the sphere, FSC
weighted, B-sharpened and Butterworth-filtered at the cutoff, under every
`automsk` and every regularization (maintainer, 2026-12-09;
[automasking policy](automasking_policy.md)). The regularized map is not
displayed. Only a map given to `postprocess` without a reference set is
filtered as it is, and then a `solve_kind=regularized` sidecar skips the FSC
weighting its ML prior already applied. The raw reconstruction and halves retain their estimator support. A class-average final's raw low-pass diagnostic
uses `_raw_lp`. The classical no-B display `_lp` is written by standalone
`postprocess` only, never by a reconstruction.

### Beyond-band diagnostic

`report_beyond_band_excess` (module-level in the strategy, both execution
paths) compares the RMS of shells beyond the matching band with the band-edge
shell and logs `>>> PCG BAND EXCESS` at ratio >= 10. It is the
regression signal for solver defects that park energy above the matched band,
where a later stage transition would expose them to euclid matching. The
structural mitigation is the closed-form regularized pair (the voxelwise
`P_tau` optimum of the base solution, 2026-09-14), not spectral smoothing
(see the removed-experiment record in `pcg_priors_history.md`).

## 4. Numerical invariants

Load-bearing conventions. Changing any of them requires re-passing §9.

**Full-symmetric-disk planes.** `gather_plane`/`scatter_plane` always use
an unpacked, both-sign-`h` disk, never the packed half. This makes them an exact
adjoint pair for *any* orientation, at 2x plane work. The packed half-plane's
Nyquist-bin bookkeeping is an orientation-dependent silent energy-loss trap that
a single-orientation adjoint test does not catch; the full disk removes that
surface permanently. The KB window is used at its natural odd width
(`2*iwinsz+1`); an even width would not be centred on `nint(loc)` and would
break the mirror consistency the fold depends on.

**Oversampling.** The unknown lives on the native box, but every Fourier
operation runs on an `OSMPL_PAD_FAC`-times padded lattice, centre-padded in and
centre-cropped out, `pad_vol`/`crop_vol` exact adjoints. Without it KB interpolation is only percent-accurate, the
roll-off envelope swings ~30x across the box, and the Gram kernel cannot match
the operator. Since the padded lattice is already `2*box`, it *is* the grid the
linear (non-wrapping) Gram convolution needs, so kernel and operator share one
lattice.

**Two KB envelopes, both exact discrete transforms.**

| Envelope | Origin | Handling |
| --- | --- | --- |
| Gather | reading the volume through the KB window | `build_env`, divided out by `deapod_mul` |
| Deposition | laying `|T|^2` onto the kernel grid | divided out in the kernel build |

Both use the separable cosine transform of the operator's normalized discrete
KB stencil. This is algebraically identical to scattering a unit spike and
running the 3-D FFT, without allocating another padded volume. It is not
`kbinterpol%instr`: that continuous transform disagrees with the three discrete
renormalized weights by ~2x at the box edge. The matrix-free operator applies
the gather envelope twice, so it is `A = A_env^{-1}(E T E)A_env^{-1}`;
`deapod_mul` brackets it to recover the true `T`. Not optional for real
particles: synthetic data from the operator carries the same envelope and
cancels it (an inverse crime), real particles do not, so an uncorrected solve
returns `E^{-1} x_true`.

**Soft spherical support.** With `mskdiam` set, the solve is constrained by
writing `x = P u` and minimising `||A P u - y||^2`, giving `(P H P) u = P b` —
`P` on both sides of the operator and once on the RHS. `P H P` stays symmetric
positive semidefinite and its null space is never entered from `x = 0`. Besides
removing edge artefacts where deapodization amplifies hardest, it shrinks the
problem: at `mskdiam` 180 in a 256 box the sphere is ~18% of the volume. Edge
profile is production's `cosedge_r2_3d`.

**Scatter reproducibility.** The production accumulation (`accumulate_batch`)
threads across a batch of particles: the batch walk (`accumulate_walk`,
2026-11-30). Each thread owns a contiguous range of layers of both accumulators
along the second or the third lattice index for a whole chunk of the batch and
adds only the window taps inside its range (`scatter_window_pair_range`,
`scatter_window_pair_nowrap_range` in `rec_lattice`), so no two threads write one
element, and the team never meets inside the walk. The order is the walk's own
(`walk_range`, 2026-12-02): per particle and symmetry copy one sweep, the
plane's rows ascending in `h` and a row's samples ascending in `k`, a window that
wraps around the lattice's edge deposited in its place; an end range also
visits the rows' rim, whose windows may wrap along the range's index. An element
therefore receives its additions in the order particle, symmetry copy, row,
sample, whatever the ranges: `B` and `D` are the same words at any team, any
range count and any chunk size. The tester writes that order as one loop over
whole rows (`accumulate_fullrow`), the reference the walk is held to. A sample's
location is `plane_loc`'s flat-section expression, `padf * matmul([h, k, 0], rot)`,
evaluated in the walk without a call (`row_sample_loc`, inlined into
`walk_range`; the tester holds it to `plane_loc` word for word). The same
expression keeps the same words in every build; a form written out differently
is fused or not by the build (at `-O0` the `matmul` is a library call). This order
and the deposit's form are what a device implementation reproduces: single
precision throughout, per tap the weight `wx(i) * (wy(j) * wz(k))`, then
`D + w * d` and `B + w * b`. No compile flag fixes whether a multiply is fused
with its add, so bytes are compared within one build; in the x86 Release object
read on 2026-12-02 the density's update was one fused multiply-add and the
right-hand side's a rounded product followed by an add. Until 2026-12-02 the
walk replayed the order of a per-particle loop that cut the third axis into
slabs (even slabs, odd slabs, then the wrapping rim); that loop, its switch and
the lattice's slab helpers are removed. The change of order changed the
rounding of `B` and `D` once: on three data sets the resolutions at FSC 0.5 and
0.143 stayed the same and the FSC between the old and the new merged map was at
least 0.999998.

A chunk holds the particles whose prepared plane values fit in
`REC_ACC_CHUNK_BYTES` (256 MiB, 338 particles at box 256); a cut changes no byte.
The plane-value step (`prepare_chunk`) gives each plane whole to one thread
(`plane_values`) and stores one record per sample, the real and imaginary part
of the weighted, shifted, whitened value and `|T|^2` (12 bytes), in the order
the walk reads them. Its transcendental calls (the CTF, the shift phase) are
the only ones of the accumulation; `accumulate_batch` times the step apart
(`get_plane_value_seconds`) and the worker books it as particle preparation.
Per chunk the ranges are placed for equal estimated work, one per thread under a
static schedule: a histogram of the chunk's samples per layer from every third
row and column, a range costing the samples whose window reaches it plus a third
of the window layers they put inside it, the contiguous partition whose heaviest
range is lightest; the index whose heaviest range is lighter is taken, the third
on a tie. More ranges per thread were measured and are not used (2, 4 and 8 per
thread took 1.05, 1.17 and 1.43 times one range's time as geometric means over
90 cells, dell2, 2026-12-02). A row's k-interval (`range_k_interval`) comes from
`row_k_interval`: widened by the rounding of the computed `loc` in k-steps,
the whole row when the slope is lost in that rounding, so an interval holds every
window the exact ownership test accepts. Before 2026-11-30 the per-particle
loop's interval had one sample of margin and could drop windows of rotations whose
`rot(2,3)` is tiny but not zero (an in-plane angle of 180 degrees in single
precision), from both accumulators; no benchmark or production set measured then
lost a window, but a particle with such a rotation has different bytes since.

The lattice's generic scatters (`scatter_plane`, `scatter_cube`, the
matrix-free reference, flex) keep h-strided colouring, whose separation
guarantee holds on *unwrapped* coordinates only, with stride
`ceiling(sqrt(3) wdim)`: rows a stride apart are more than a window apart along
one axis under any rotation, and far enough apart that the concurrent rows of
one sweep do not share cache lines along the contiguous axis (at half the
stride they do for a sixth of the orientations, and the scatter runs three
times slower, 2026-10-26). The accumulator is periodic, so windows that reach
the wrap boundary can collide after folding under colouring. Those scatter
sites therefore split: the parallel pass skips any
window `win_wraps` (in `rec_lattice`) flags, and a serial pass handles the rim
(pre-filtered by `sq_rim`, a radius below which wrapping is provably
impossible). Serial, not `atomic` — an atomic would fix the race but leave
summation order thread-dependent, and bitwise run-to-run reproducibility is what
makes a residual trace usable as a regression signal. The rim is a thin outer
shell, so the serial cost is small. The batch walk needs no serial pass: a
wrapping window is deposited in its place in the sweep, and each range owner
adds the wrapped taps that land in its range.

**Half-lattice accumulation of Hermitian planes.** The `B` and `D` accumulators
of the production route (`accumulate_batch`) are
read only as their `h >= 0` half plus the wrapped Nyquist mate
(`fold_and_ifft`, `finalize_density_accum`), and only that half is held
(2026-12-02): along `h` they span `hlims` of `rec_lattice`, that is the rows
`h = 0 .. lims3(1,2)-1`, the mate at row `lims3(1,2)`, the `wdim - 1` rows below
zero that a deposited window reaches, and one sink row for the taps nothing
reads; the table `hrow` sends a tap's `h` to its row. That is about half the
elements of the both-sign lattice (a worker's peak memory at box 256 fell from
2.76 to 1.98 GB), in the worker and in the master's reduction;
`get_raw_accum` returns them on the full lattice. The planes they
deposit are Hermitian (central sections of real images, real even `|T|^2`), so
the mirrored window of each plane point's Friedel mate deposits the conjugate
and the `h < 0` half carries nothing the fold needs. Windows wholly inside that
dead half are therefore skipped (`win_below_fold`, 2026-10-26), halving the
scatter with bit-identical sums; the raw artifact (above) carries only the
read half, and its format did not change with the accumulators' shape. The
exact adjoint pair `gather_plane`/`scatter_plane` and the matrix-free reference
operator keep the full both-sign-`h` scatter and the lattice's
`fold_lattice_accum`, as does the two-cap fold of a wave model (`l_hermitian`).

## 5. Preconditioner and kernelized operator

**Preconditioner.** `M(k) = rho(k) + floor(shell)`, with
`rho = sum_i G_i^dagger |T_i|^2 G_i` the sampling density. The floor is a fixed
fraction of the shell-mean `rho`, **not** an absolute constant: `rho` spans many
orders of magnitude and is genuinely zero between rotated planes, so an absolute
floor amplifies the least-constrained modes by six to nine orders of magnitude
and PCG fills the map with noise. Modes beyond `padf*Rnat` are unconstrained and
zeroed, making `M` singular but positive semidefinite, which keeps the Krylov
space out of the null space. The same holds for unmeasured voxels inside the
sphere: a voxel whose `rho` is below `PCG_RHO_SAMPLED_FRAC` (0.1) of its shell's
mean measured `rho` has no data term in `M`, so `M^-1` there is `1/P_tau` with the
ML prior and zero without it. The support cut and the native crop spread `b` into
such voxels, and dividing by the floor alone amplified that about a hundred times.
Under sparse or uneven view sampling (a tilt series, few class averages, preferred
orientation) this put a checkerboard spike at the map centre and a layer of power
at Nyquist, and two iterations stayed far below gridding
(`AI_notes/notes/completed/pcg_sparse_sampling_fix.md`). Dense data have
almost no voxels below the threshold. The envelope belongs in `M` too: the operator being
solved is `E^{-1} T E^{-1}`, so `M^{-1}` brackets its Fourier divide with `E`,
not `E^{-1}`.

This preconditioner was compared on 2026-11-28 with none (the support mask only) and
with a positive-definite completion (its zeros replaced by its smallest positive
value) on simulated systems (`pcg_decision_log.md`, that date): no comparison against a
valid reference was possible, since a long solve overfits (from about ten iterations)
rather than defining the answer, and nothing measured gave a reason to change it, so it
stays. A later comparison is judged at the production budget against a known truth or
by a half-pair measure on data: `test=rec3D_precond_bench` (measure only) drives the
operator as the distributed master does on synthetic systems (`suite=control`,
`suite=systems`) or on a reconstruction's raw accumulator sets (`suite=raw`), and
reads per iterate the true residual, the distance to a known truth and the half
pairs' FSC.

**Kernelized (Toeplitz/Gram) operator.** The production operator (there is no
`recop` key since release 4; tests select the operator with `set_op_mode`). Replaces
the per-iteration particle loop with one padded FFT, a pointwise multiply by a
precomputed real `Khat`, and an inverse FFT — per-iteration cost independent of
particle count (~7x faster per iteration). `Khat` uses the standard NUFFT Gram
construction: scatter `|T_i|^2` onto the 2x oversampled grid at doubled
coordinates. The oversampling is the mechanism, not a safety margin; it resolves
the sub-pixel frequency offsets that distinguish the operator from gridding. (A
literal impulse-response kernel does not work: KB weights sum to 1, so it
reduces exactly to gridding and PCG converges in one step to the gridding
answer.) Overall scale is the analytic constant `padsc^2`;
`test=rec3D_solve` stage 3 checks it against the least-squares scale of the
kernel to the matrix-free operator.

The kernelized operator is shift-invariant and the true operator is not, so it
stays an approximation (~3.4% interior error). The matrix-free path is the exact
numerical reference for unit tests and small diagnostic fixtures, **not a
feasible real-workflow path and not a production fallback**. Its
per-iteration particle loop becomes
prohibitive at experimental particle counts and under symmetry replication.

The approximation is not reliably positive definite under late over-iteration:
on the deterministic fixture the residual bottoms out and then curvature fails
after the useful map has already saturated. Production therefore defaults to
two iterations and warns above `maxits_rec>8` (the hard limits are 1 to 100). Low-level tests may
use more iterations when diagnosing the approximation boundary.

The kernel operator is therefore the only candidate for production workflows. It
must be validated against matrix-free on deterministic, small enough fixtures
where both can run. Agreement of a residual trace alone is insufficient: a
uniform operator-scale error cancels from the CG recurrence while changing map
amplitude. Kernel validation must compare the operator action and scale
directly, then compare fixed-iteration solutions built from the same RHS. Real
workflow acceptance additionally requires independently reconstructed halfmaps
and FSC; a similar operator is not enough.

## 6. Symmetry

Point-group symmetry is applied by **coordinate replication** inside the
operator: each plane pixel is gathered and scattered at all `M` orientations
`R_i . S_g`. Replication is applied to `H` (`apply_normal_matrixfree` and the `D`
of `accumulate_batch`) and to `b` (`apply_adjoint_all`, through `scatter_plane`
of `rec_lattice`, and the `B` of `accumulate_batch`), so the system solved is
consistently symmetrized.

**Composition order is production's.** `matmul(R_i, S_g)` in the row-vector
convention `loc = matmul([h,k,0], rot)` is exactly what `sym%apply` produces and
what `reconstructor%insert_fplane` scatters at. `test=rec3D_solve` stage 7 asserts
this by composing the reference path through `sym%apply` rather than repeating
the operator's own expression.

`symmats(:,:,1)` is exactly the identity for every supported group, so `pgrp=c1`
(`nsym=1`) is bit-identical to the pre-symmetry path.

Two consequences to keep in view:

- **The `g` loop sits outside the h-strided colour sweep.** Inside it, `M`
  replicas would write `M` footprints per colour and separation would have to
  hold for every pair `(g, g')`, which it does not.
- **Cost scales with the cosets, not with `nsym`.** The operators of the group that
  map the lattice onto itself (signed permutations of the axes: all of `c2`,
  `c4`, `d2`, `d4`, `t`, `o`; the two-folds about the axes in other groups) form
  a subgroup. The particles' accumulation (`set_sym(pgrpsyms, .true.)`) inserts a
  plane once a coset of that subgroup and `apply_lattice_ops` then sums the
  finished accumulators over its operators as exact permutations of the
  lattice; the readers of an accumulator stop while that sum is pending. The
  sums are those of the replication up to float32 rounding
  (`test_lattice_operators`: 1.6e-4 on `B`, 2.4e-5 on `D`, relative, frozen at
  three times the measured); a group without such an operator (`c1`, `c3`,
  `c5`, ...) is byte for byte the replication. The stored symmetry matrices are off the lattice
  by up to 5.6e-7: the sum uses the permutation, not the matrix. On the GPU
  route the insertion device divides the group the same way
  ([MLX backend policy](../mlx_backend_policy.md), section 11).

Symmetry-as-constraint and data replication are the same estimator, so there is
no SNR difference between them; symmetry's gain is fewer effective unknowns.

## 7. PCG solver

Standard left-preconditioned CG of `H x = b` (`P H P` under a support
constraint). Zero initialisation. Real-volume dot products (`dot_real_volume`)
are line partials: single-precision products summed per line of dimension 1
(vectorised), the box^2 line partials added in double in line order, the lines
computed in parallel, so the result does not depend on the team. Against a
double sum of the same inputs they agree to about 1e-9 relative (`rec3D_solve`
stage 14 gates 2.2e-9); before 2026-11-29 the reduction was a serial double sum,
so iterates can differ from earlier builds' within float32 rounding (at most
1.1e-7 relative after five iterations on the benchmark's systems). The engine's
whole-array updates (vectors of at least `PCG_VEC_PAR_MIN` elements) and the
operator's element-wise passes (mask, envelope, ridge) are threaded over a static
split, element for element the serial arithmetic. Together they made the
two-iteration solve 14.9 % faster at box 128 on 24 threads (decision 11 of
`float32_kernels_and_pcg_precond.md`, adopted by its ruling R11). The solve fails explicitly on
non-finite or non-positive `dot(p,Hp)`, a non-positive-definite preconditioner,
or a zero RHS, rather than continuing past a broken assumption.

The headline and stopping test are the **true** relative residual
`||r||_2 / ||b||_2`, not the preconditioned M-norm — which is not monotone under
a singular preconditioner and reads like a diverging solver while the solve is
converging. The M-norm is still logged as the diagnostic for the
*preconditioner*: a large gap between the two says `M` models `H` poorly. The
recurrence residual is periodically audited against a recomputed `b - Hx`; they
agree to six significant figures, which licenses reporting the cheap recurrence
norm.

A second criterion, `dx/x <= PCG_XTOL`, exits on diminishing returns: on noisy
real data `||r||/||b||` plateaus above `rtol` while the map keeps settling, so
`dx/x` is what actually terminates a real solve. It is **suppressed by
`rtol <= 0`**, the caller's way of demanding exactly `maxits` iterations —
stage 5 depends on that, since comparing two solves stopped by a data-dependent
criterion asserts nothing.

Successful completion returns a typed `pcg_solver_outcome` identifying `rtol`,
`xtol`, intentional `fixed_iterations`, or exhausted `maxits`, with the
requested/completed iteration count and initial/final residual/update values.
Broken curvature, a non-finite state, a non-positive preconditioner, and a zero
RHS are hard errors. Conversion of those failures into recoverable workflow
outcomes remains future production work.

The final iteration applies the preconditioner once more although no next
search direction consumes it: the reconstructions track the preconditioned
residual (`track_preconditioned_residual`, set by `simple_reconstructor.f90`),
and that application only fills the reported M-norm (`MRES`). At the production
budget of two iterations it is one of three applications of the preconditioner,
about a fifth of the solve's seconds on a box-128 system (`test=rec3D_precond_bench`,
2026-11-28). Clients that switch tracking off (`flex`'s PCG) skip it. Refinement
skips it too (2026-11-28, decision 10 of `float32_kernels_and_pcg_precond.md`):
`assemble_refine3D_rec` calls the master with `refinement=.true.`, and every
solve there at fixed iterations (`rtol <= 0`, `rtol_atm <= 0`, the regularized
solve's `maxits_ml`) runs with `mres_at_exit=.false.`. The iterate is the same to
the byte; `MRES` is then the iteration before the last (none, -1, after a single
iteration), marked `MRES(it-1)=` on the solve's line and `-> (it-1)` on the `CF MRES` line, and the diagnostics file
gives its iteration (`final_rel_resid_m_iter`). The final reconstruction
(`reconstruct3D`, the reconstruction service) keeps the application and the last
iteration's `MRES`.

## 8. Sigma2 handling

Since 2026-12-03 the PCG reconstruction weights no shell by the noise spectra,
under `objfun=euclid` as under `objfun=cc`: `accumulate_rec_state_half` gives
`prep_particles` the state weights only (`sigma2_i = 1/w_i`), and the worker
does not load sigma2. Matching, the residual records and the sigma2 commit are
unchanged.

Why. Sigma2 is one global spectrum per even/odd half, so `1/sigma2(k)` is common
to every particle of a solve. It cancels in the diagonal estimate `B/D` and in
the regularized closed form, whose prior scales with the shell mean of `D`
(`build_ml_prior_from_density`). The support-constrained solve is not invariant
to it: there it is the metric of the fit. A pass re-measures only its matching
band, so the stored spectrum steps where measured shells meet shells that still
hold the bootstrap, by two to three orders of magnitude where the residual is
signal (high-SNR particles, class averages, an early model). Under that metric
two iterations left the matching band unsolved: `simulated_workflow`
`suite=6vxx` and `suite=refinement_loop` failed at master from the commits that
made PCG the reconstruction, and pass with unit weights on every seed tried
(four and six). A change that brings a spectrum back into the solve needs one
without such steps and those two gates on several seeds.

`reconstruct3D_wave` follows the rule: its loss has no shell weights and it
reads no sigma2, since its start, prior and preconditioner are this operator's
(`wave_model_policy.md`, section 5).

`reconstruct3D` runs independently of the project's canonical sigma2 state in
both shared memory and distributed execution. Matching owns sigma2 setup.
Only operator tests pass a shell spectrum to `prep_particles(inv_sig2=)`.
Validation and loading (`load_sigma2`) live once in
`src/main/sigma2/simple_sigma2_files.f90`, called by
`cls_expansion` and `flex_pca`. That module is
deliberately builder-free: `builder` depends on `euclid_sigma2`, so the sigma2
side must not depend back on `builder`; callers pass `pftc`, `esig` and
orientations explicitly.

## 9. Tests

`test=rec3D_solve` in `simple_commanders_test_highlevel_rec.f90` — one gate, 14
fail-fast stages (plus stage 1b), in memory with no project I/O. Each stage gates the ones after
it; a visually plausible map is not evidence that the CTF/sigma adjoint is
correct. The operators come from the production accumulation
(`begin_accum`/`accumulate_batch`/`end_accum`).

| # | Stage |
| --- | --- |
| 1 | normal-operator symmetry and positive-definiteness; 1b: the same for the masked operator `P H P` |
| 2 | heterogeneous phantom recovery |
| 3 | kernelized-vs-matrix-free operator, scale/energy, and fixed-iteration solution baseline |
| 4 | kernel shift-invariance, CTF-dependence, and the preconditioner |
| 5 | streaming batches reproduce the monolithic solve; batched and serialized fixed-order raw reduction reproduce the single-pass raw accumulators (B, D) and kernel |
| 6 | deapodization: from envelope-free sections the solve returns the phantom, closer to it than `x env` or `x/env` |
| 7 | symmetry replication equals a c1 build of the symmetry-expanded particle set |
| 8 | relative lambda: duplicated data (two raw artifacts, fixed-order reduction) doubles data scale and lambda and leaves a fixed-iteration solve unchanged |
| 9 | full vs cropped raw B/D agree in the common band; cropped kernel vs matrix-free |
| 10 | FSC/SSNR ML prior: consistent summary of its positive bins, kernel/matrix-free parity, positive energy |
| 11 | FLEX's plane preparation (`prep_imgs4rec`) and PCG prepare the same cropped observation (`box_crop < box`) |
| 12 | support semantics: masked output zero outside the support; repeated warm starts keep the soft window band |
| 13 | a fixed-iteration solve without the exit iteration's preconditioner application (`mres_at_exit=.false.`, 2 and 5 iterations): the same iterate bytes, `MRES` of the iteration before |
| 14 | the line-partial inner product at box 128 against the double sum of the same inputs (four products of the engine's kinds, three seeds, 2.2e-9 relative), the same bytes at one thread, four and the full team |

Deapodization is always on, as shipped: the gate never turns it off. Observations are the
operator's gather (`gather_plane`) of `phantom/env`, the envelope-free sections (stage 11
prepares images), so every solve targets the phantom itself; stage 6 gates the envelope
correction. The adjoint pair `gather_plane`/`scatter_plane` is gated in `unit_reconstruction`
(`simple_rec_lattice_tester.f90`), the envelope and its inverse factors in `unit_cart_align3D`
(`simple_cartesian_fourier_tester.f90`). The batch walk is gated in `unit_reconstruction`
(`suite=batch_accumulation`, `simple_reconstructor_tester.f90`), word for word at teams of
one and four: the plane-value records against the expressions they replace; the walk at forced range
layouts along both indices, chunk cuts, the layout rule and a batch given in two calls against the
walk at one range (c1 and d2); the walk at three layouts per index and the rule against the complete
accumulation (every plane row walked whole, `accumulate_fullrow`), with Euler angles on 90-degree
grids and random ones (c1, c4 and d2); windows at the half accumulators' edges and the raw
artifact's reductions on them; the shell statistics at two teams; planted controls (the batch in
reverse, another association order, a wrong row table, per-thread partial sums) must differ.
`simple_test_exec test=rec3D_accum_bench` times the walk
and compares its words with the walk at one thread (measure-only, test policy section 1.3).

Matrix-free is the oracle for kernel development. Any change to kernel
construction, scale, masks, symmetry, resolution limiting, weights,
preconditioning, or box conversion must add or extend a deterministic
kernel-versus-matrix-free gate. Production-sized runs exercise kernel only;
they do not establish correctness by comparing kernel output with another
kernel output.

Weighted reconstruction is gated outside `test=rec3D_solve` (2026-10-07). The
`fractional reconstruction` sub-suite of `lib_reconstruction`
(`simple_rec3D_service_tester.f90`) runs `reconstruct3D`
on a two-conformer phantom. Under fractional weights each state map must match
the weight mixture of the truth maps at least as well as the hard map matches
its truth, minus 0.01 in correlation. 0/1 weights equal to the labels must
reproduce the hard maps and half maps byte for byte. A trailing seed must
represent the applied mass. A chain of another
weight-set generation must be re-seeded at generation one, and a chain of the
same generation blended. The `trailing chain identity` sub-suite of
`unit_reconstruction` (`simple_trail_chain_manifest_tester.f90`) covers the
manifest round trip, the refusal of other manifest versions, and the raw
header's mass and identity.

Sparse and uneven view sampling is gated in the `sparse sampling` sub-suite of
`lib_reconstruction` (`simple_rec_sparse_tester.f90`). An atomic phantom at box 32,
whose atoms carry strong Nyquist content, is projected exactly (no inverse crime)
for a single-axis tilt series, a preferred orientation and a dense control. Each
set runs through the production path (raw accumulation, kernel operator, sphere
support, two fixed iterations), which must keep the power beyond Nyquist under 3%;
the correlation with the truth is reported. It guards the unmeasured-voxel rule of
the preconditioner (section 5). (Until 2026-12-02 it also held PCG within 0.05 and
0.02 of the gridding reconstruction's correlation; that arm went with gridding.)

Not covered, and worth remembering before trusting a change: the worker's own
particle I/O loop, and replicated symmetry through the matrix-free operator
(stage 7 compares kernel to kernel).

## 10. Current exclusions

Not implemented, and hard-errored or absent rather than silently approximated:

- no orientation search or pose optimization inside reconstruction;
- no online pose update inside reconstruction; fractional/trailing
  reconstruction is supported through persisted raw accumulator chains, in
  shared-memory and distributed execution alike;
- no post-hoc masking of PCG maps; NU filtering is the assembly-owned
  competition and writes derived `_nu_filt` products
  without touching the primary maps;
- no projection-direction compression;
- no reuse of SPIDER BP-CG real-space code — the design is Fourier
  central-section and the architectures do not transfer. There is no licensing
  barrier: SIMPLE is GPL-3.0 and SPIDER GPL-2.0-or-later.

## 11. Reused vs. reimplemented

Established data preparation and conventions are reused; the adjoint pair is
implemented and tested here.

- **CTF/sigma physics** evaluated directly via `ctf`/`ctfparams`
  (`simple_ctf.f90`), the same physics `image%apply_ctf` uses. The per-pixel
  evaluation is the flat `ft_map_ctf_kernel` form with per-particle constants
  hoisted, *inlined rather than called*: the library routine's memoized `(h,k)`
  maps span the `h >= 0` half only, while `lims2` is a full both-sign-`h` disk.
  `image%gen_fplane4rec` is not reused — it requires a module-global memoised
  cache (against this path's no-module-global rule) and a packed, padded-box
  plane convention that clashes with the full-disk native representation.
- **Particle I/O** uses production's batched pattern
  (`prepimgbatch` and the pass's read session, `ptcl_read_session`) with `norm_noise` +
  `taper_edges_particle` + `fft` per particle before plane extraction — the same
  steps production fuses into `norm_noise_taper_edge_pad_fft`. Batches stream
  into the accumulators and are discarded, so peak memory is constant in
  `nptcls`.
- **The adjoint is written fresh**: the gather and the scatter of `rec_lattice` are each other's
  literal transposes. FLEX's model gather (`rec_samples`) reuses the gather point by point.

## 12. Execution-path identity and performance rules

### Work image and FFTW plans (2026-10-26)

The operator's `boxpd^3` work image is made on first use by the routines
that transform (`ensure_wimg`); a worker, which only accumulates and
publishes raw artifacts, never allocates it (`prep_particles` makes no work
image since 2026-11-30: a distributed worker plans no FFT, and a shared-memory
`reconstruct3D` pays the measured planning once, at the master's `end_accum`). Every padded transform runs in
place on the image's buffers through `get_rmat_ptr`/`get_cmat_ptr`
(`embed_fft`, `ifft_crop`, the folds, `finalize_khat`): no copy in or out.
From `REC_FFT_MEASURE_MIN_BOXPD` (200 in `simple_rec_lattice`, the size from
which the image threads its plans) the work image's plans are measured
(`FFTW_MEASURE` under the image's time budget) instead of estimated when the
padded size has a prime factor above 5 (`rec_fft_measured`), and the
measured plan's wisdom serves every later operator of the same size in the
process, so a run pays the planning once per crop. A 5-smooth size is planned
by estimate: at padded box 480 measuring took 22 s per process and the
estimated plans were no slower. A measured plan is chosen
by timing, so the rounding of a solve is fixed within a process but may
differ between processes; small fixtures stay on the estimate heuristic and
remain run-to-run identical. The wave projector's work image follows the
same rule, and its `transform` and gradient zeroing run in place and in
parallel like the PCG operator's; its two-cap gradient scatter keeps the
full both-sign-h lattice (section 4).

### One-mask contract (review 2026-09-09)

Until 2026-12-02 this review's gridding-versus-PCG comparison in solve3D shared
everything but the estimator; gridding was removed on 2026-12-02. What it set and still holds:

- on local execution the master phase runs `nparts x nthr` threads capped at 32
  (`rec3D_master_nthr`) and logs one `MASTER PHASE` line per iteration; the
  worker side is in the bench files (`partial reconstruction`), memory in the
  peak-RSS fields;
- every reconstruction product (halves, `_unfil` halves, merged map) carries
  its solve support (the soft sphere at `msk_crop` unless a density support is
  in force) exactly once, installed by the estimator and recorded in the
  support-provenance sidecar `<vol>_support.txt` (`solve_kind=base|regularized`;
  since 2026-09-26 postprocess reads the kind to skip its FSC weighting on
  ML-regularized maps);
- `evaluate_halfmap_pair` masks nothing and applies no phase-randomization
  correction; the support kind is logged as `>>> FSC MODE` (an iteration's curve under `envfsc=yes` is
  corrected after it by `correct_iteration_fsc`, which extends the line; a particle final's
  curve is corrected: [final_delivery_policy.md](final_delivery_policy.md));
- `postprocess` applies independent display weights after filtering;
- the PCG support is a hard solve domain plus one soft window (review
  2026-09-09, finding 4.2): `set_window_sphere` (in `simple_rec_lattice`, the
  geometry and support layer shared with the FLEX PCG operator) builds the
  window with `mask3D_soft`, the solve runs on the domain `window > 0`
  (`P^2 = P`, exact projections in operator, RHS and preconditioner) and the
  shipped map is `window * u`, and the estimate is zero outside the domain.
  The soft `P H P` formulation was not equivalent: where `0 < P < 1` the
  solved variable compensates for `P`, so the band was a solver-state
  dependent mixture; the experiment toggle that restored it was removed
  in October 2026. Output-space maps entering the solver (nonzero starts, and
  the base map the closed-form regularized pair is derived from) are never
  re-masked: the entry converts them back to `u = x / window` where
  `window >= REC_SUPPORT_DIV_MIN` (zero below) instead of projecting again;
  the former entry projection squared the edge on every restarted iteration
  and compounded over a stage. Regressions:
  `test=rec3D_solve` stage 12 (band profile of the constrained solve against
  the windowed unconstrained one; band stability under repeated starts);
- the matcher applies no mask to its reprojection reference (maintainer,
  2026-12-09): support is provided in the PCG solve and nowhere else. Until
  then it applied `mask3D_soft(msk_crop)` and, under `automsk=density`, the
  density envelope, so the reference carried P^2 in the 12 px cosine band.
  A reference now carries P once; the ringing of its Fourier filter outside
  the support is kept, and a user-supplied start volume is matched as given.

### Comparison contract (review 2026-09-09)

Two inputs that could change the result independently of the estimator are
fixed, and the measurement records are complete enough to separate wall
time, compute cost and memory:

- **one observation preparation.** Cropping and edge tapering do not commute.
  `prep_rec_observation` (`simple_matcher_ptcl_io`) normalizes at the native
  box, Fourier-crops, then tapers at the cropped box; PCG takes the native
  plane of the tapered observation. Without a crop the observation is tapered
  first and normalized second. FLEX's plane preparation (`prep_imgs4rec`) follows the
  same order; `test=rec3D_solve` stage 11 gates the two routes in real space at
  1e-5 relative;
- **the volume and its support sidecar are one artifact.** Stage-boundary
  renames, final copies, symmetric-map copies and the refine3D start-volume
  rename move or copy the sidecar with the map (`copy/rename_support_provenance`);
  noise starts and imported maps remove a stale sidecar
  (`remove_support_provenance`); the PCG masters publish the map first and the
  sidecar second. Before this a PCG half lost its provenance at every stage
  boundary and the next stage's first base solve was an unintended cold
  start; a copied final map could be masked a second time by a
  standalone postprocess;
- **cost records.** Every partition appends a record per iteration to
  `BENCH/REFINE3D_BENCH_PARTppp.txt` with nparts, worker threads, box,
  box_crop, `maxits_rec`, `rtol`, peak and phase RSS, the phase
  timings and their thread-seconds; the master logs one
  `MASTER PHASE` line (s on n threads,
  master peak RSS) per iteration and appends its phases (raw read and
  summation, solves, outputs, NU filter) to `BENCH/REC_ASSEMBLE_BENCH.txt`
  (refine3D_policy.md, section 11.1). Load imbalance is the spread of the
  per-part partial-reconstruction times; core-hours are the sum of worker
  thread-seconds plus master thread-seconds.

Baseline profile for the first quality/cost study: `automsk=no`,
no `mskfile`; identical starting project, maps, seed,
even/odd assignment, sampling and sigma state, stage schedule and resolution
limits, `nparts`, threads, queue and hardware between the paired runs; each
run in its own clone of the starting project; `maxits_rec`, `rtol` and the
operator mode fixed and recorded. Gates before interpreting results:
prepared-observation parity (stage 11), the support regressions (stage 12),
no reconstruction losing provenance across a stage boundary, and wall time,
thread-seconds and peak RSS recomputable from the emitted records. Judge
quality on paired replicas (at least 10 seeds), never on a single run.

**Shared-memory and distributed execution are two parallelizations of one
algorithm.** Output conventions, warm starts, and diagnostics are implemented
once at module level and invoked identically from both entry points; nothing
may depend on which path produced a map.

Durable performance rules (from the retired production-readiness note):

- one logical particle read per accumulation phase (direct source reads for
  standalone `reconstruct3D`, through the pass's read session
  (`particle_read_path_policy.md`); the downscaled particle cache is 2D-only);
  particle residency bounded by `MAXIMGBATCHSZ`; no particle
  plane cache — kernel iterations are data-free after `(B,D)`;
- the preconditioner uses the padded Toeplitz lattice; do not trade the
  pad/crop geometry for a native-grid FFT optimization;
- process one state/half at a time; do not overlap the largest accumulation
  and solve scratch allocations; keep `D` real; keep the fused
  reciprocal/`Khat` packing over the reachable Fourier sphere and the exact
  separable discrete KB-envelope construction;
- kernel failure never retries with matrix-free (too slow, hides defects,
  impossible after distributed reduction); fail structurally instead;
- symmetry cost scales with group order (coordinate replication); validate
  C1/C2/D2 and treat high-order groups as a measured-budget contract; the
  lattice-exact permutation path for signed-permutation groups is the
  eventual optimization and is not implemented;
- use the per-phase timing diagnostics, not total wall time, to choose the
  next optimization.
