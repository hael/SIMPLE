# Wave image formation throughout SIMPLE

**Planned for branch development, 2026-12-18.** Design base `0d98910cbf7ecedaf0731b2f7d8b9522172bf1a0`.
Supersedes [the October outline, §4](wave_model_summary.md#4-later-coupling-to-refinement-to-plan-with-ruben)
and its last action. No implementation phase has run. The decisions below are proposals unless marked agreed.

[Design](#where-to-put-the-boundary) · [Linear performance](#protecting-linear-ctf-performance) ·
[100 kV experiment](#6-the-experiment) · [Gates](#7-execution-rules-and-gates) ·
[Phases](#8-implementation-phases) · [Files](#9-file-table) · [Probe results](#progress)

## 1. The question

**If the microscope model changes the pose we accept today, does the resulting map give us a
better pose and a better prediction tomorrow?** SIMPLE has four wave scattering models, two
simulators that use them and one fixed-pose wave reconstruction. At the design base, none of the
Cartesian matcher, polar matcher or iterative assembly uses them. A comparison on fixed poses
cannot measure that feedback. The first deliverable is a complete, repeatable refinement loop
in which we can change the physics on either side of the pose update independently.

The first instrument of interest is the purpose-built 100 kV microscope described by
[McMullan, Naydenova, Henderson, Russo and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC10710074/).
At depth `z` from the midplane, the magnitude of the Fresnel phase at spacing `d` is
`π λ |z| / d²`. For an illustrative 150 Å offset at 3 Å, that is about 1.94 radians at
100 kV and 1.03 at 300 kV (calculated from the relativistic wavelength). This sets up a
sensitive experiment. It predicts neither the size nor the sign of an improvement. The
instrument's chromatic envelope, detector response, motion, ice and noise remain separate
limitations. We will measure what the reconstruction methodology can recover.

## 2. Contract

Follow one particle from its signed observation to its next reference.

```text
image, optics, dose, half, state, current pose
              ↓
    read observation ────────────────────────────────────────┐
              ↓                                             │
    predict for trial poses from this half                   │
              ↓                                             │
    commit pose and its residual → next matching spectrum    │
              ↓                                             ↓
    freeze assignments ───────────────→ solve this half from observations
                                                    ↓
    next iteration ← prepare references ← publish the measured and working maps
```

The choice of physics follows the observation through prediction, accepted residuals, noise
estimation, the volume solve and final delivery. A simulation uses the same prediction before
detection. The experiment can specify a different model at matching and reconstruction.
Record both choices for each experiment outside the conventional artifacts. An unsupported
combination fails before jobs are queued or an existing project or reference set changes.
A requested wave calculation can never quietly use a flat pose, gradient, prior source or
final reconstruction.

**One library, one executable, runtime composition.** Both models ship together.
The matching pass owns how a pose is scored. The volume update
owns how observations at committed poses become a map. Choose each independently when
its owner is constructed. The existing simulation and standalone wave commands keep
their meanings. The choice of CPU or GPU is independent of the physics.

**Linear CTF must do no extra work in its processing loops.** Absent controls and explicit
`ctf`/`ctf` use the same existing numerical path. No new work per batch, particle, pose,
Fourier sample, solver step or device launch. No wave object, scratch allocation, extra
image, FFT, scan, device probe, transfer, counter or side file. The experiment harness
supplies arm A's metadata. `linear_flat` is a scientific control with different numerics
and costs. It can never implement `ctf`.

Measure setup, whole-pass dispatch and total time in the same executable that runs the
wave experiments. A finite timing experiment cannot prove exact equality on every machine.
Report the structural checks and measured bounds separately (§7).

**Scientific success is a measured outcome.** A correct implementation that finds a loss, a
benefit confined to curvature, or no resolved difference has answered a useful question.
Previous benchmarks supply engineering fixtures only. They set no expected ranking.

## 3. Decisions for review, 2026-12-18

1. **Agreed direction.** Develop on a dedicated branch. Make wave physics a genuine alternative
   throughout particle inference. Use the integration itself to establish the benefit. Include
   experimental 100 kV data. Preserve the conventional route.
2. **First complete case.** One state, C1, `ptcl3D`, known starting poses, independent halves,
   all active particles, shared memory, CPU, `refine=cont`, `objfun=euclid`, fixed sphere,
   `automsk=no`, `filt_mode=none`. No trailing, merged references, adaptive bandwidth or
   combined-half iteration. Start at native sampling. Admit cropping after the scale test.
3. **Two independent choices.** Propose `match_model` and `rec_model` on integrated
   commands. Each selects `ctf` (default), `linear_flat`, `linear_ewald`, `projection`
   or `rytov` (§5). Require one explicit `ewald=neg|pos` if either model is curved.
   It applies only to curved operations. Flat operations always use zero curvature.
   For example, `match_model=linear_flat rec_model=rytov ewald=pos` is the matched
   reconstruction-only intervention. Keep `wave_model` on the existing simulation and
   standalone wave commands and `ctf=yes|flip|no` as observation metadata.
   No `rec_backend` selector.
4. **Independent budgets.** Propose `wave_steps` for inner volume iterations, initially 4
   (existing standalone default). Outer `maxits`, pose trials and PCG budgets keep their
   meanings. Five outer iterations for the first fixed-iteration comparison (proposed), with
   checkpoints after each. Also compare convergence and equal elapsed time (§6).
5. **Eligibility.** For an integrated run using wave operators, require unflipped particles
   with `ctf=yes`, finite positive `total_dose`, one positive voltage and a common calibrated
   gain convention per state, and occupied halves. Check all selected rows. Reject missing
   scale, invalid signs or incompatible combinations. No inference from a file name,
   voltage threshold or objective.
6. **Two experiments.** First cross the matching and reconstruction choices in four arms.
   Repeat under matched numerics to separate curvature and nonlinearity. Fix optics for both.
   Then release defocus as a separate intervention. Never choose the Ewald sign, prior,
   frequency band or iteration using the evaluation particles.
7. **Independence.** Split by acquisition group before fitting. Keep validation groups outside
   both training halves. For the controlled comparison use two separate reference banks and
   independent updates, even at low frequency after a shared coarse start. No learned map,
   pose, spectrum or noise realization crosses halves. Report shared scalars and masks.
8. **One owner per operation.** Select reference preparation with matching, and select
   accumulation with reconstruction. Use the existing assignment barrier between them.
   Reuse the existing pose transaction. Keep the linear sufficient statistics and wave
   passes specific to their models. This tightens the original per-calculator proposal.
9. **No automatic promotion.** Complete the experimental comparison even if the first
   reconstruction disappoints. A change of default requires a separate maintainer decision
   after the real-data read, performance review and independent reproduction.
10. **Maintainer decision, 2026-12-18.** Select the physics through domain objects
    at runtime. No wave build option, conditional compilation, separate installation
    or model-dependent metadata generation. This supersedes the build proposal from
    the first critical review. All four arms use the same executable.
11. **Performance comes first.** Prove isolation with the smallest working pose and
    reconstruction handoff before extending the command surface across workflows. No
    positive slowdown allowance. A timing result below the measurement's sensitivity
    remains unresolved. Compare the shipping executable with the pre-change baseline.

The names, budgets, specimen choices and statistical design are proposals for review.
They do not change the current command surface.

## 4. What the source check changed

| Finding at the design base | Consequence |
|---|---|
| `5a6b8a573` and `283a241b7` delivered wave operators and simulation. `f2d47c6ac` removed the reconstruction backend selector. | Extend the physics used by callers. Keep the PCG fast path and the existing simulators. |
| `wave_model` already defaults to `rytov` in `simple_parameters`. | Select integration explicitly. Checking the parsed string for a value would turn it on everywhere. |
| `rec3D_service%execute` takes explicit rows, weights, dispatch and publication. `assemble_refine3D_rec` calls `rec3D_master_exec` directly after the matcher writes partials. | The service and iterative route both need to select reconstruction. The latter can solve in process before releasing the observations. |
| `exec_rec3D_wave` selects rows, makes a flat start, solves, publishes and writes the project. Its `maxits` is the inner budget. | Separate the callable solve from standalone orchestration. Never call the standalone commander inside an iteration. |
| `builder%cftc` is `type(cartft_calc)`, but `refine`, `refine_pose`, `refine_joint` and the joint problem's pointer use **`class(cartft_calc)`**. Both seed and trial call `pose_normal_terms`. | The original review conflated storage with the solver interface. Reuse the existing polymorphic call. Keep the concrete builder component, shift-only solve and linear kernels untouched. |
| `srch_cont` also reads references, slots, power and score from `build%cftc`. The sigma owner calls its `sigma_from_shell_residual`. | Substituting the trial alone would leave dependencies on flat preparation. Test a complete wave match with the linear calculator uninitialized. |
| `inmem_execute_iteration` uses `l_write_partial_recs` to control raw cleanup, matcher output, assembly and FSC refresh. `refine3D_exec` releases the buffer before it returns. `fill_pass_buffer` releases any previous contents first. | Disabling partials alone can skip the solve. A later attempt to reuse the buffer can read the stacks twice. Separate the solve request from its input and settle buffer ownership before assembly. |
| In `3a1a91f19`, `matcher_gpu_pass%load_match` installs the dense fill with `eul_prob_tab%set_fill`. Its `class(eul_prob_fill_base)` owns the work for a range. | Use the same pattern of selection, ownership transfer and a narrow operation. Model selection belongs outside numerical loops. |
| `wave_projector%pass` owns a team and `ensure_imgs` refuses a nested caller. `refine3D_exec` already searches particles in a team. | Expose one thread's evaluation underneath the batch driver. Allocate plans before either parallel region. |
| `93c642052` added wave reference publication. The standalone unfiltered halves undo a Wiener factor on supported maps. | An iteration reference can be published today. A final requires an independently solved full-box pair free of the spectral prior. |
| `ffe9b60a9` separated matching noise spectra from reconstruction. | Preserve unit shell weights in both reconstruction data terms. Matching retains its own whitening and updates. |

**Dependencies.** Forward, tangent and adjoint for volume perturbations and the host pose solver
exist and have tests. Validation of their combination, pose and lens derivatives, absolute
calibration on real sums, and distributed wave reduction is open. The working tree at writing
also contains changes to wavelength, input checks, nonlinear conjugate gradients and a new
`simple_wave_regularizer`. At the pinned commit the wave objective still uses the PCG prior.
Freeze the chosen source snapshot including any accepted local work in phase 0. Never mix the
two priors or wavelength implementations in a comparison. The new regularizer's open validation
belongs to its own work. Do not assume it has landed.

**Queue.** Recheck [continuous pose on the GPU](continuous_pose_gpu.md),
[particle flow](gpu_particle_flow.md) and the [rejected mixed execution proposal](../rejected/mixed_cpu_gpu_parts.md) before
touching the same calculators or matcher. The particle flow has code in `3a1a91f19`.
Coordinate defocus work with the [optics survey](next_release/ctf_refinement_aberrations_ewald_plan.md).
One implementation of each lens derivative serves both models.

**Outside this project.** No microscope hardware changes, tomography, new event decoder,
acquisition changes, dependency on Python for production inference, or wholesale rewrite of
motion correction, picking or CTF estimation. Where no specimen is available, a power-spectrum
fit remains a way to initialize optics. A utility that applies or divides a scalar CTF keeps
that explicit meaning. A nonlinear inverse requires a specimen model and observations.

## 5. Numerical and architectural design

### One prediction in particle units

Let `Fκ(V,R,s,o)` predict the signed particle from a potential in volts, a rotation, two
shifts and the optical record. Use the [wave conventions](../../policies/3D/wave_model_policy.md)
for the midplane, curvature sign κ, lens phase, amplitude contrast and detector. For each
nonzero Fourier sample the prediction is `−g FFT(|ψ_lens|²) / N²` in SIMPLE's convention.
The dose gain is `g = sqrt(total_dose) × smpd` at extraction sampling. Use
`electron_scale_link` for map conversion at the native box. Validate the normalization of
every map entering the matcher, including a supplied map. A sharpened display has no such
guarantee. Centring a reference must carry the corresponding pose change.

| Symbol | Integrated calculation | Question |
|---|---|---|
| CTF | Existing flat CTF matcher or PCG solve | What does the user get today? |
| L0 | `linear_flat`, predict `J₀(0)V` | Does the common evaluation recover flat linear physics? |
| Lκ | `linear_ewald`, signed curvature, predict `Jκ(0)V` | What does curvature alone change? |
| P | `projection`, zero curvature | What does nonlinear image formation change on the plane? |
| Rκ | `rytov`, signed curvature | What changes when both are present? |

Here `Jκ(0)` differentiates the **detected contrast** of Rytov at zero potential. The two
Friedel-related contributions to intensity must both be present. Test against their explicit
sum and its transpose on a small direct Fourier grid. `first_born` linearizes the exit wave
but still squares its modulus at detection. It is a useful additional control, distinct from
Lκ. Retain `first_born` and `multislice` for standalone solves, simulations and small reference
runs. Admit them to iterative use only after their own pose, memory and throughput checks.
See the [original Ghostbuster formulation](https://doi.org/10.1016/j.ultramic.2024.113962)
and [SPECTER scattering definitions](https://joelyeois.github.io/specter/concepts/scattering/rytov/).
The shared element is the physics. SIMPLE owns its solver and derivatives.

### Where to put the boundary

Follow [the MLX ownership pattern](../../policies/mlx_backend_policy.md#4-the-seam).
The dense probability table asks its fill to run a range. The pass selects the fill,
the table takes ownership, and the fill owns the algorithm and its storage. The table
keeps responsibility for assignment. Here the corresponding operations are **match the
selected particles** and **reconstruct from the committed assignments**.

Keep one iteration and one project owner. `create_refine3D_strategy` still chooses
shared memory or distributed execution. Within that strategy, resolve the requested
physics once from typed parameters. Construct the two operations independently.
Each implementation owns its preparation, data representation and lifetime. The
iteration never inspects a concrete type. The same iteration runs all four combinations.

| Boundary | CTF | Wave and matched controls |
|---|---|---|
| Prepare references and match one pass | Existing materializer, batch loop, Cartesian or polar calculator and residual | Potential halves, signed batches, wave trial and its residual |
| Consume frozen assignments | Existing partials, PCG master and final route | Signed observations and explicit rows, iterative half solves and wave final |
| Rejoin | Existing state, pose, status, noise records, map names, FSC and publication rules | Same workflow products, with extra provenance only for integrated experiments |

The two axes meet at committed rows, half labels, weights and a reference with known
units. Share the decoded images and keep the prepared representations separate. Arm B
uses the original matcher with wave reconstruction. Arm C feeds wave poses to the
existing PCG partial writer. Neither hybrid needs a separate implementation. Test
each choice independently before testing their combinations.

**Two small interfaces at their existing owners.** The names below are proposed. Put
the abstract type and deferred bindings beside the operation they describe. Each
concrete type implements them with the existing lifecycle and numerical routines.
The factory knows the concrete types. The caller knows the operation and its constructor.

| Role | Operations and lifetime | Concrete work |
|---|---|---|
| `match3D_pass` in `strategies/search` | Prepare the reference bank, run the complete search over the selected rows, release references and scratch before reconstruction | The conventional implementation owns today's Cartesian or polar preparation and search. The wave implementation owns the potential halves, signed slots and per-thread evaluators. |
| `rec3D_update` in `strategies/parallelization` | Consume the fixed assignments while observations are available, finish the state maps at assembly, release temporary products | PCG writes and reduces its existing partials. The wave implementation owns the iterative solve and its results until assembly. The same selection serves `rec3D_service` and the final reconstruction. |

The following is the call order for a shared-memory iteration with a volume update.
The enclosing `refine3D_exec` owns the sample and decoded buffer, so releasing the
matching object leaves both available. The master owns publication.

```text
    match%prepare_references(…)
    match%run(…)                         whole search, including the batch loop
    match%kill()                         committed poses and residuals survive
    update%consume(…)                    borrow rows and decoded observations
    release_pass_buffer()
    update%finish(…)                     transfer state maps to the existing publisher
    update%kill()
```

Pass the conventional implementation as a concrete local actual argument to the
polymorphic dummy at the pass boundary. It needs no heap allocation. Construct a
wave implementation only when requested. Transfer owned allocatables with
`move_alloc` as in `set_fill`. A borrowed buffer never changes owner. Bind the
whole search before entering the batch loop.
Keep the current per-particle strategy selection, LM transaction and PCG loops free
of additional dispatch. A new domain object must own state or supply polymorphism.
Avoid a general microscope superclass, a registry and flags on particle records.

Keep device placement inside the selected operation. An existing CTF GPU pass retains
its current devices and budgets. A wave operation can begin on the CPU. If it later
supports both devices, the existing compute route chooses between implementations
of that same model. Device fallback must never change the physical model.

### Numerical responsibilities

- **Configuration.** Use the ordinary UI, parser, router and commander path. Forward
  only the settings each stage, worker, continuation and final child consumes. Keep
  both parent choices in the experiment record.
  Reject a matching option on a reconstruction-only call, unused wave options
  on integrated CTF/CTF calls and a `wave_steps` override with conventional reconstruction.
  Retain the standalone key semantics. Keep the resolved physical values free of workflow
  objects at the image layer. Resolve both integrated and standalone names into the same
  scattering, curvature and linearization settings. Keep the proposed keys internal to
  typed tests until the command design is approved. No second configuration parser.
- **Reference halves.** In `simple_matcher_refvol_utils`, setting `l_lpset` can substitute
  the average for both references. Pass the frozen comparison band to the scoring
  calculator independently of that switch. Require two verified half sources. Perturb
  one half and check the other half's predictions at fixed prior and calibration.
- **Observations.** Read through `simple_matcher_ptcl_io`. Only the wave matcher prepares
  normalized signed observations. Never make a second image or test a model in
  `prepimg4align_cart`, `prep_cart_batch` or the polar preparation loop. In matched
  comparisons apply the same shift convention, window, band, DC
  exclusion and normalization to data and predictions, and their transposes to derivatives
  where needed. Freeze the observation window during a pose trial. Test known translations,
  taper order, cropped sampling, box margin and signal delocalization. Separate the bandwidth
  used to form a nonlinear image from the frequencies scored after detection. A crop before
  exponentiation can change low-frequency signal. Compare with native prediction followed
  by cropping before admitting that approximation.
- **Physics.** Keep scattering and lens propagation in `wave_imaging`, lattice geometry in
  `rec_lattice` and batch work in `wave_projector`. Reuse the prepared volume per half and
  state. Factor out a single-particle forward and derivative evaluation with explicit scratch.
  Reuse it in simulation, pose trials and existing volume passes. Share lens parameters,
  phase, wavelength and their units with `ctf`. Never apply amplitude contrast twice.
- **Pose.** First test a private wave adapter in `cftc/` extending `cartft_calc` solely for
  the existing `cartft_pose_opt%refine` call. Override the four operations the joint
  transaction actually consumes, `ptcl_is_valid`, `get_ptcl_objfun`, `get_ptcl_kfromto`
  and `pose_normal_terms`. Expose only the wave pose operation. Keep the subtype private
  so no caller can pass it to `refine_shift` or use the inherited flat predictors.
  Leave the linear type and optimizer untouched. Bind one adapter per thread to immutable
  prepared data and its own workspace before the team starts. Respect `intent(in)`
  on the calculator. Limit scratch writes to the separately owned thread workspace.
  The last binding's optional residual has explicit bounds derived from private slot
  state. Verify the override with real wave bounds in Debug and Release
  on macOS and Linux. Check nonunit lower bounds, absent residual and stale slots.
  If this needs dummy CTF slots, breaks those bounds or changes linear code generation,
  stop and review the interface before proceeding. Never copy the transaction.
  The seed and every trial return the normalized loss, five gradient entries,
  symmetric 5 × 5 Gauss–Newton matrix and whitened shell residuals at that pose.
  Keep the host Levenberg–Marquardt solver, priors, rotation convention, bounds, rollback
  and commit. Differentiate the rotated sample coordinates and shift phase, then propagate
  those five directions through the stored wave. At the lens, `δI = 2 Re(conj(ψ) δψ)`.
  Check the derivative of the actual interpolation stencil, including support transitions.
  The existing fast Kaiser–Bessel derivative supports only its standard three-tap parameters.
  Qualify a smooth gather for all four matched models if transitions break the pose tests.
- **Commit and noise.** The wave pass supplies its own reference and slot validity,
  prior power, pixel count and score. Reuse `strategy3D_cont` for the seed, status,
  orientation assignment and convergence fields. Keep its ordinary `srch_cont` free of
  model tests. In the wave pass convert the retained whitened residual to the same
  per-shell contribution using the slot's whitening spectrum, half and pixel counts.
  Hand it to the existing record owner. Never request a linear prediction to update
  sigma². Test whitening and its inverse against a fresh evaluation. The matcher
  uses the last committed spectra. Compare fixed spectra first, then enable the normal update
  in every arm. Never insert matching spectra into the volume solver.
- **Reconstruction.** Keep three decisions distinct in the iteration owner. Is a volume
  requested, is this the last matching pass, and which input does the solve need?
  Preserve `volrec=no`, sigma-only and follow-up semantics. Run the PCG cleanup, partial
  writer and master only for a requested CTF reconstruction. Run map adoption, FSC
  refresh and convergence for either completed solve. Do not reuse the partial-write
  flag to decide whether to publish a wave result.
- **Buffer lifetime.** In shared memory consume the frozen `pinds` after assignment and
  reference teardown, where the matcher now calls `write_partial_recs`, before
  `release_pass_buffer`. For a wave update call the half solves there, borrowing the
  caller's decoded buffer read-only through `read_rec_obs_batch`. Return the solved
  products to the iteration owner for assembly and publication. The search has already
  killed its read session and image batch. Prepare a reconstruction batch and session
  as in `rec3D_worker_exec`. Never refill or release the borrowed buffer. On insufficient
  memory read through that session and count the reads. Exclude cropped polar records
  until equivalence is verified.
  Test buffer fit, overflow, empty part, failure cleanup and a second iteration. In
  distributed execution the global solve starts after the master merges the rows (§8).
- **One wave solve.** Extract the per-state numerical work in `simple_rec3D_wave_strategy`
  on the caller's `(params, build)`, explicit rows, half assignments, support, starts,
  calibration and budgets. The standalone route and service own their read sessions
  and buffers. `refine3D_exec` lends its buffer. None of the three callers delegates
  project I/O, flat initialization, buffer filling or publication to this solve.
  One master publishes once per state. No commander recursion or second builder.
- **Prior and delivery.** Start every controlled arm from identical half-specific potentials.
  Warm-start later solves from their own preceding working half. For L0, Lκ, P and Rκ,
  use the same nonlinear conjugate-gradient driver, physical prior in volts, fixed support,
  preconditioner, sample keys and step budgets in the isolation run. Freeze the common prior
  on calibration data, including a zero-prior control. Separately test an adaptive prior from
  the selected model's own prior-free halves and curvature. Log the source and scale of each
  prior. Rebuilding a flat map or deriving SSNR from flat halves every iteration would leave
  the Rκ experiment dependent on the conventional model. Measure a prior-free pair for FSC.
  Start measurement solves independently of the regularized working solution and verify
  sensitivity to the starting point and stopping budget. For a particle final solve
  from the observations on the full box without support or spectral
  prior, then use the existing [final mask, corrected FSC and display rules](../../policies/3D/final_delivery_policy.md).
  Never substitute an inverse Wiener operation for that solve.
- **Provenance.** Extend `begin_reference_set` / `publish_reference_set` and final records
  on the new route. Bind the model pair, sign and hand, voltage, dose, gain, grid, half,
  sample, pose/optics revision, support, prior and parent map digests. Distinguish
  prior-free, regularized and display maps. Reject stale spectra, references, part results
  and chains before consuming them. A deliberate change starts a recorded new experiment.

The test for architectural completeness is a run trace. For each phase of an integrated iteration,
record the requested model, the evaluator used, calls, accepted rows, fallback count, wall
time and peak memory. In the fully wave run after initialization, the counts of linear
proposal scores, linear accepted residuals, flat prior refreshes and PCG final solves must
all be zero. A hybrid proposal run carries its own label. For conventional runs collect
existing bench output or use an external probe in a separate audit run. Keep all extra
instrumentation out of the timed binaries.

## 6. The experiment

### Data and calibration

| Material | Role |
|---|---|
| Independent direct sums, a weak sheet above and below the midplane and a point off axis | Sign, phase, scale, astigmatism, symmetry, shifts, derivative and adjoint oracles |
| Matched synthetic compact protein and ribosome at 100 and 300 kV | Hold the specimen, poses and sampling fixed across voltages. Generate separate flat-linear and independent multislice data, with noiseless, counting-noise and ice cases. Keep true poses, potential and particle IDs outside the fit. |
| [EMPIAR-11752](https://empiar.pdbj.org/en/entry/11752/), E. coli 70S | Primary experimental test on the purpose-built 100 kV instrument. Inspect the periphery and core separately. Keep the same population in every arm. |
| Same archive, mouse apoferritin | Second 100 kV specimen, different thickness and symmetry. First run C1, then repeat with verified symmetry. Report separately. |

The archive lists 4,508 HDF5 event files and corresponding uncorrected single-frame MRC
images across the collection. Select the two specimens by acquisition metadata. Verify the
manifest, physical and super-resolution pixel sizes, dose, frame grouping and detector gap
handling before extraction. For the main test convert events with the
[deposited converter](https://doi.org/10.5281/zenodo.10037830), preserving frames. Use the single
images for import checks only. Record hashes and versions. Public availability is verified,
local availability and successful conversion are pending. No full-archive download is required.

Use a deterministic split by micrograph or larger correlated acquisition block, keeping
overlapping boxes and all movie frames together. Proposed shares are 10% development, 10%
sealed evaluation and 40% per training half, stratified by session and defocus. Audit zero
overlap, balance and particle counts. Rebuild selection and starts without access to evaluation
groups. Lock motion treatment, picks, exclusions, optical metadata, particle IDs, masks and
frequency schedule before the first comparison. No arm-specific rejection. Keep the actual
dose for the physical gain separate from the voltage correction used for dose weighting.

Calibrate the sign with independently oriented depth phantoms, then fix the hand convention
and select between signs on the development groups only. Repeat the wrong-sign control
without mirroring the map or changing the defocus origin. Record gain inferred from dose
and the fitted diagnostic per half. Estimate effects of background normalization, dose
weighting, chromatic focus spread and detector transfer separately on development data.
Apply any calibrated correction equally across arms and freeze it. If the baseline cannot
resolve the chosen evaluation band, report the lack of sensitivity.

### Paired comparisons

| Arm | Pose and matching residual | Volume update and final | Contrast |
|---|---|---|---|
| A | CTF | CTF | Production control |
| B | CTF | Rκ | B − A measures changing reconstruction with conventional matching |
| C | Rκ | CTF | C − A measures changing matching with conventional reconstruction |
| D | Rκ | Rκ | D − A measures the complete change |

Run A–D with the same executable hash. Verify arm A against the pre-change baseline first.
Use copies of the same input project and pair every seed across arms.
Report the interaction `D − B − C + A` on the same scalar
metric. Also save a fixed-pose replay from the shared start and cross-reconstruct the final
poses with both models. These replays distinguish a pose change from a changed renderer.

**Isolate the physics.** Repeat A–D with L0 in each conventional slot under the matched
settings in §5. Add Lκ/Lκ and P/P. For the four runs using one model throughout, estimate
the curvature effect at each level of linearization, the nonlinear effect at each geometry and
their interaction `Rκ − Lκ − P + L0`. Report CTF/CTF versus L0/L0 separately. A difference
there can arise from preprocessing, interpolation, optimizer or regularization. Record
it before attributing any production gain to the physics. Run the trials first at equal
outer iterations, then to the frozen convergence rule and at equal wall time including
preparation, calibration, all rereads, final delivery and device transfers.

### Evaluation and decision rule

1. **Synthetic primary metric.** Mean signed map-to-truth FSC over the high-frequency
   band. Use a common grid and physical band across matched voltages. Dock once at coarse
   resolution and propagate the transform and hand to poses. Report shell curves, median
   angular error modulo symmetry, shift error, regional errors, failures and spread over
   seeds. Lock the hand for the sign test. Include independently generated data to avoid
   judging an operator only on its own simulations.
2. **Experimental primary metric.** Predict held-out particles. Estimate nuisance poses
   from a common coarse band and a frozen training-only reference once per particle. Align
   each map to that frame using training data at coarse resolution. Fix
   the same poses for all arms. Use a disjoint high-frequency band with a guard interval,
   scoring the unmasked signed observations before any operation that mixes the two bands.
   No fit of pose, defocus, gain, mask, stopping time or noise on scored coefficients.
   Compute the mean whitened squared prediction error per independent Fourier sample
   using one frozen noise spectrum, then average by particle and acquisition block.
   Use each arm's reconstruction model to render its own map for the primary score.
   Evaluate each training half separately and average their scores. Use negative error
   so positive contrasts always favor the first term of each contrast.
   Also score all maps under each common renderer and repeat with independently fitted
   low-band poses per arm. This detects gains specific to a renderer or a pose initializer.
3. **Freeze the bands.** Proposed rule on development data only, separately per specimen.
   Define `q*` as the lowest frequency among native Nyquist, calibrated detector limit and the first
   downward conventional half-map FSC 0.143 crossing in frequency. For a paired voltage
   control use the smaller limit. Fit poses up to `0.6 q*`, score `0.8 q* … q*`.
   Store exact shell indices and window leakage tests. An empty band or a failed
   leakage control makes that endpoint inconclusive. Report the entire signed curves
   through Nyquist so the baseline cutoff cannot hide recovered signal above it.
4. **Verdict.** The primary contrast is D − A on held-out 70S. Before opening it, freeze
   a repeatability margin δ as the largest absolute paired control difference from the two
   independent CTF/CTF repeats per seed on development data, with a separate margin per
   metric. This is a repeatability bound. Report the magnitude and cost even when δ is
   zero. Average paired seeds within each block, then resample whole evaluation blocks
   together across arms (proposed 10,000 paired bootstrap draws, 95% percentile interval).
   This measures held-out variation conditional on the training sets. An interval wholly
   above +δ supports a gain, wholly below −δ a loss, wholly inside [−δ,+δ] compatibility
   within repeatability. Otherwise report inconclusive. Apply the same descriptive rule
   to independent simulation realizations. Other contrasts are secondary. No pooling
   across specimens, no counting seeds as independent micrographs and no inference from
   a single crossing. Report failures in the denominator and withhold a gain verdict
   when an arm fails to complete the paired design.
5. **Maintainer read.** Save blinded, equally filtered maps, unsharpened halves, matched
   central and peripheral sections, directional FSC, shell residuals, gain and timing
   tables under `evidence/<specimen>/<seed>/<arm>/`. Keep the blinding key separate.
   The maintainer assesses interpretability and artifacts. Record the read alongside
   the quantitative result before recommending adoption.

## 7. Execution rules and gates

The following numbers have explicit origins. Freeze the full manifest, controls, hashes,
seeds, band edges, limits and exclusions in `evidence/design/` before running the arms
they judge. Add the digest and date to Progress. No use of test outcomes to revise a limit.

- **Contractual.** Zero violations of ownership, model selection, sample identity, half
  isolation, restart provenance or committed-pose residual consistency. On deterministic
  CPU paths compare bytes at one thread and fixed seed. Include map voxels, FSC arrays,
  particle records, spectra, reference payloads and manifests. Exclude only time, absolute
  path, process and build identifiers enumerated in the baseline manifest. Apply the
  comparator to two baseline runs before using it.
- **Existing measured limits.** Keep every assertion in the [wave suite](../../policies/3D/wave_model_policy.md#8-tests).
  In particular keep the relative `1e−5` flat weak-limit and adjoint checks and `1e−3`
  volume-gradient check on their current fixtures. Stress at 1, 11, 16 and 24 threads
  twice as in that policy, verifying actual team sizes. Record missing configurations.
- **New numerical limits.** Proposed initial relative limits of `1e−5` for the curved
  adjoint and `1e−3` for the pose and lens derivatives borrow the existing volume limits.
  Calibrate before implementation on independent double-precision direct sums and
  fourth-order finite differences over decreasing steps, at zero and finite potential.
  Record denominators, absolute bounds for vanishing components and the stable step
  interval. Freeze limits from that evidence. Include a sign error, a missing conjugate
  and a shifted derivative column and show the checks reject them.
- **Profiles.** Use 20 paired offsets 0–19 for synthetic workflow gates, as in
  [test policy §6.2](../../policies/test_environment_policy.md#62-how-a-workflow-gate-is-designed).
  Record the before-profile first. For new permanent floors profile the finished code on
  calibration seeds, apply the policy's spread and negative-control rule, then judge fresh
  offsets 20–39. If no floor is admissible report the distribution. Use the same 20 paired
  starts on the real comparison with perturbations fixed before launch. Smaller pilots are
  for engineering only. No replacement of failed seeds.
- **Proposals.** All other new counts, splits, fractions, intervals, trial budgets and
  coverage targets here are design choices, subject to the phase 0 dry run. Retain them
  or record a reason and replacement before the corresponding comparison. Existing test
  tolerances and the 30% rule for duplicate implementations come from repository policy.

### Protecting linear CTF performance

**Three comparisons, separate from the scientific arms.** Freeze the pre-change
source snapshot including accepted local work. Run that control twice to establish
repeatability. Use one candidate executable for every model. Keep its hash in each run.

| Paired runs | Purpose |
|---|---|
| Original command on the baseline and the candidate | Detect startup, code generation, memory layout and end-to-end costs |
| Omitted controls and explicit `ctf`/`ctf` on the candidate | Require the same operations, work counts and results |
| Fresh CTF pass and CTF after a wave pass in the same process, identical inputs | Detect retained scratch, stale state, leaked ownership or changes to the device route |

**Structural acceptance requires all of the following.**

1. A SIMPLE check under `scripts/checks/` confines model selection and concrete wave
   imports to their owners. Protect the Cartesian and polar preparation and scoring loops,
   the LM transaction, PCG accumulation and solve, 2D restoration and device kernels.
   Reject a model test, adapter call or wave workspace in these owners, including
   optional and unallocated components. Compare against pre-existing standalone
   dependencies. Plant a per-particle branch and a wave field in `cartft_calc`.
   Show both fail. A source scan alone cannot establish the executed path.
2. Check generated arguments and defaults against the approved key changes. Record
   changes to `parameters` and measure initialization. Preserve the layout of
   `builder`, conventional calculators, particle slots, per-particle strategies and
   accumulators. Compare size, alignment, array strides and field offsets. Keep all
   wave workspaces with the objects that need them.
3. Save Release disassembly and vectorization reports for the protected loops and
   their callers on each architecture. Compare instructions, branches, call targets,
   indirect calls, temporaries, spills, SIMD widths and loop alignment. Normalize
   relocation addresses and build identifiers only. Review every difference. A new
   per-item call, branch, copy, allocation, lost vectorization or extra launch fails.
   Check final linked code too. Matching object files alone miss link layout effects.
4. Match existing deterministic work counts and outputs with the same inputs. Include
   accepted poses, trials, pixel evaluations, PCG iterations, FFT plans and transforms,
   stack reads, bytes, materialized buffers, device transfers, launches and output file
   sets. Use fixed work for parallel checks and compare per stage. Require zero wave
   constructions, evaluations, retained bytes and device calls attributable to wave
   support on a conventional command. Audit with the existing
   bench records and separate instrumentation where needed. A missing count is open.
   Plant an extra image copy without changing output and show the work check fails.

**Timing and memory.** Use production Release flags and matched compiler, dependencies,
seed, files, CPU affinity, team size, device, clocks and cache preparation. Pin commands
and data in phase 0. Measure launch through exit, the first iteration and steady-state
iterations separately. Include peak host and device memory and allocation traffic.
Use fresh project copies, identical output policy and synchronized device completion.
Do not subtract setup, IO or teardown.

| Workload | Regression it can expose |
|---|---|
| Short conventional command and a small one-iteration job | Global parsing, metadata, initialization and first-use costs |
| `refine=cont` with Euclidean and CC objectives, `pose_cont=yes` following discrete matching | Batch preparation, seed and trial calls, residuals and reference lifetime |
| Polar `prob` and `prob_neigh`, including `cont_view` | Scoring, device residency and assignment |
| `rec3D_accum_bench`, standalone PCG, iterative assembly and native final | Partial preparation, insertion, master solve, IO and publication |
| A staged `solve3D` and `refine2D` through class restoration | Repeated startup, other users of shared optics and particle IO |

Cover native and cropped boxes, a cache-resident and a memory-limited case, one thread
and a fixed team, shared memory and a fixed partition layout. Use arm64 macOS and x86-64
Linux, with supported GPU runs separately. Freeze applicable cells and their actual
sizes before comparison. Run the affected cells after each change and the full matrix
before qualification. Keep missing hardware explicit.

**Proposed protocol.** Use two untimed warm-ups then 20 independent paired blocks per
cell with balanced randomized order. Time cold starts as separate fresh processes.
Report every pair, median candidate/base ratio and a simultaneous 95% interval across
the frozen cells from paired block resampling. Freeze resampling method, seed and count
in phase 0. Run unchanged against unchanged and demonstrate detection of a known
slowdown in a disposable build. Record the smallest planted effect reliably resolved.
If the unchanged control shows order bias or the plant is missed, fix the experiment
before judging the candidate.

**Decision.** Zero added work in the linear loops is mandatory even if elapsed time improves. A lower bound
above 1.000 for time or memory blocks release. An upper bound at or below 1.000 supports
no regression for that cell. An interval straddling 1.000 is inconclusive. Publish its
upper bound. Neither noise nor an improvement elsewhere pays for a slower cell. Never
reinterpret an inconclusive result as proof of equality. Diagnose regressions in the
shared executable. Scientific experiments can continue separately. Preserve the
complete comparison under `evidence/linear/<platform>/<case>/`.

### Change types

| Phases | Kind | Required evidence in addition to the common gates |
|---|---|---|
| 0 | Measurement | Unmodified controls, repeat spread, negative controls and frozen manifest |
| 1 | Identity for existing calls, new numerical controls | Weak limit, direct sums, adjoints, thread identity and unchanged linear work |
| 2–3 | Result-changing by model | Pose and volume oracles, restart replay, noise and model traces, CTF identity |
| 4 | Controlled comparison | Paired profiles, independent scoring and all arm outcomes |
| 5–6 | Result-changing when enabled | Optics recovery, exhaustive search comparison and staged particle workflow |
| 7 | Execution and precision | Partition parity, device oracle, restart failures and complete timing |
| 8–10 | New inference methods | Separate reference experiments and an explicit scope decision for each |
| 11 | Qualification | Production matrix, policies, evidence archive and open limitations |

**Common gates.** Before closing a code phase run `scripts/check_tree.sh`. Build
incrementally with tests enabled, run `scripts/run_fast_gate.sh build`, install in
isolation and run the affected entries through `build/bin/simple_test_exec test=<entry>`. Include
`unit_image`, `unit_numerics`, `unit_reconstruction`, `lib_reconstruction` and `rec3D_solve`
for operators. Add `unit_cart_align3D`, `unit_pftc_align2D3D`, `unit_project`, `unit_ui`,
`cont_refine3D_1jxy` and `simulated_workflow suite=6vxx` for integration. Add
`rec3D_frac_update`, `gpu_route` on supported hardware and `unit_heterogeneity` as those
paths enter. Use existing sub-suites and the process budget. Exercise Release and Debug,
one thread and teams. Record platform-specific results separately. Run the §7 structural
and performance checks at each affected boundary, including existing callers of any
shared utility that changes. Repeat on the actual Release binaries for installation.

Preserve the [layering and project rules](../../policies/layering_and_project_ownership_policy.md),
[particle read contract](../../policies/particle_read_path_policy.md) and
[sampling contract](../../policies/importance_sampling_fractional_update_policy.md).
Update the owning policy when a behavior lands. Give any new statically decidable rule a
gate and a failing planted violation. Use disposable fixtures outside the source tree.
Budget RAM, device memory, scratch and archive space from measured peak usage before
scaling. Keep only reproducible inputs, diagnostics and judged products after validation.

**Stop the affected phase** on a contradicted design premise, unrecorded source drift,
an inadmissible tolerance change, missing required data or hardware, or a required edit
outside the table. Preserve evidence and continue independent work. Reproduce a failure
on the frozen baseline and diagnose it before changing the design. Rebaseline separately
for a confirmed baseline defect. Never waive build, static and fast gates, failed tests,
CTF identity, linear work and performance checks, signed-physics tests, independent
evaluation or half isolation.
A missing experimental endpoint remains open. A negative scientific result is valid.

## 8. Implementation phases

### Phase 0 — Freeze and try the experiment on the base

Record the actual development branch, commit and source manifest including local diffs
and untracked inputs. Keep a separate reference build. Record compiler, FFT/BLAS, device,
CPU, memory, thread counts and load. Recheck callers against this snapshot at each phase
boundary. After an upstream change touching the same owners, rerun affected controls
before comparing builds. Keep one base throughout each paired block.

Run the common gates and each touched production entry twice on an unchanged small
fixture, covering simulation, both reconstructions, continuous refinement, discrete
refinement and a staged solve. Verify accepted arguments against UI metadata. Dry-run
extraction, the split, baseline profile, scoring, leakage and blind export. Plant a swapped
half, a duplicate movie across splits and a degraded prediction. Preserve the failures.
Archive the installed control and dependency hashes. Freeze the linear workloads, timing
protocol, work counters, type layouts and generated code. Run the timing controls in §7.

**Exit.** The frozen executable and baseline logs exist, the identity comparator passes unchanged
data, all three scientific plants fail and the timing controls establish sensitivity.
Freeze the design manifest and measure the resource estimate. Record real-data readiness
separately. Synthetic development can proceed while the acquisition subset is prepared.

### Phase 1 — Share the image calculation and construct the linear controls

Test the two domain interfaces with stand-ins before introducing model selection.
Use a recording matcher and update to verify the order of preparation, assignment,
release, consumption and assembly. A failed preparation must leave no adopted object
and cannot publish results. Exercise repeated cleanup. Add the structural check.
Reproduce the adapter probe in Progress through the existing Cartesian suite. Then
extract the per-thread calculation from the existing projector. Implement L0 and Lκ
using the vacuum tangent and transpose first. Exercise both signs, a phase plate,
astigmatism, fractional shifts, point symmetry, native and cropped grids. Check
`F(εV)/ε` approaches the tangent on non-DC samples for decreasing ε. Compare L0 with
the PCG forward operation in the same units and Lκ with the independent two-cap sum.

**Exit.** The ownership and §7 operator checks pass. The branch, field and copy plants
fail their respective checks. The adapter works with no linear slots, including a
retained seed after rejected trials. Existing simulators and standalone solves reproduce
their baseline payloads. Distinguish detected first Born from Lκ on a finite specimen.

### Phase 2 — Let a wave prediction decide a pose

Use the same per-thread operator for the Cartesian seed and every trial. Compare the
five columns, loss, gradient and all 15 distinct normal-matrix entries with an independent
calculation. Test retained seeds, out-of-bounds proposals and accepted updates. Verify
the stored residual by recalculating at the committed pose. Hold maps fixed first.

**Exit.** All four matched models pass the derivative and pose controls. A fixture on
which the two physical models rank two candidate poses differently commits the expected
decision. Replacing the wave trial or retained-seed residual with its flat counterpart
fails a check. The existing Cartesian optimizer is still the single transaction owner.
Exercise the wave pass without preparing `build%cftc`. Compare conventional trial code,
work and timing with the base.

### Phase 3 — Close the loop in shared memory

Exercise the typed handoff before exposing the approved controls on `refine3D` and
`reconstruct3D`. Verify help, validation and worker serialization. Share the solve with
`reconstruct3D_wave`. Use the same rows, signs and scale for the state and its halves.
Implement the independent measurement and working pairs, reference provenance and final
handoff. Exercise rejection before mutation and interrupt a solve before publication.

**Exit.** A–D each complete five iterations and a native final on the small fixture.
Run CTF → wave → CTF on fresh copies of the input in one process. Verify the two
CTF passes agree and all wave storage is released. Check implicit and explicit
CTF choices under §7. B constructs no wave matcher and writes no PCG partials.
C constructs no wave volume solver and consumes real PCG partials.
Count one buffer release per acquired
buffer and no second fill for a resident pass. Validate the overflow path separately.
Trace the second iteration back to the first one's accepted poses and own-half maps.
Compare a restart after iteration two with uninterrupted execution. A changed sign,
model, prior source, half or stale pending reference is detected. D has zero hidden
flat calls after initialization. Validate the full-box final against a direct replay.

### Phase 4 — Answer the first scientific question

Run §6 on frozen simulated and experimental inputs. Start with the CPU reference.
If the measured budget requires phase 7, retain small CPU comparisons and complete
the full experiment after parity is established. Record time per particle evaluation,
calibration, data passes, accepted steps, bytes read and peak resident memory.

**Exit.** Publish all contrasts, confidence intervals, failures and blinded products
for both 100 kV specimens. State separately what changed in poses, map updates,
curvature and nonlinear scattering. Record the maintainer's read. Keep this result
independent of subsequent optics fitting and search approximations.

### Phase 5 — Refine particle optics

Differentiate the complex lens at fixed exit wave, starting with a common increment
to both defoci. Test the two astigmatism components next. Use the same optical
parameters, increments, bounds and priors in every arm. Estimate offsets about a
fixed micrograph reference, alternating with pose updates. A displacement along the
beam can mimic defocus. Fix the volume origin and monitor covariances. Keep calibration
parameters fixed until an independent perturbation test separates them. Record updates
in the owning particle rows and invalidate dependent preparations.

**Exit.** Recover planted offsets against independently simulated images within
pre-frozen bounds. Report bias, variance, pose drift and conditioning. Reject an
unidentifiable update. Rerun the paired comparison with and without optics fitting.

### Phase 6 — Discrete search, state selection and de novo reconstruction

Enumerate a small fixed grid of states, views, in-plane rotations and shifts using
the full wave predictor. Feed the existing assignment and keyed draws. Integrate the
candidate evaluator before any pruning that can remove an orientation. Test a flat
shortlist and a two-cap linear shortlist against this reference. A short list must
carry the cost of generating it. Measure best-candidate recall, retained normalized
likelihood mass, list width and downstream pose/state changes by dose and defocus.
The current `cont_view` and `pose_cont` paths must declare which model each pass uses.

Extend the particle stages of `solve3D` and continuation in `refine3D_auto`. Exercise a
random-orientation start with the selected volume model and full updates. Audit start,
stage transitions, matching bands, state weights, final handoff and any combined-half
stage. Label merged-reference runs explicitly. Use a separate independent refinement
for gold-standard measurement.

**Exit.** Reproduce the exhaustive scores and keyed decisions on the reference grid.
Proposed screening target on held-out small grids is at least 99% top-one recall and
99% mean retained mass at no more than 10% of candidates in each stratum. A failed
screen stays experimental. Even a passing screen remains a hybrid. Demonstrate a
fully wave particle run with no linear proposal and a two-state truth test including
empty-state behavior. Report computational feasibility separately from accuracy.

### Phase 7 — Scale the same computation

For one global iterate, workers evaluate disjoint particle blocks. Reduce loss,
gradient, directional curvature and trial losses in fixed order. The master adds the
prior once, accepts or rejects the step and broadcasts the next point. Draw the step
subset once globally. Bind each contribution to the iterate, direction, trial, half
and sample. Test empty partitions, lost, duplicate and stale contributions. Reuse
persistent workers and batch execution where available.

Profile before choosing device kernels. Keep prepared transforms and observations
resident within the measured budget. Batch independent trial poses, reuse the
existing solver and compare committed shell residuals against the host. A required
device route reports failure if unavailable. Record any automatic CPU fallback.

**Exit.** One, two and four parts match the host reference within independently
frozen reduction bounds. Missing or duplicated work cannot publish a map. Demonstrate
host/device parity for every supported precision and size. Report complete iteration
times in six interleaved paired rounds (proposed protocol). A duplicate implementation
requires the repository's measured gain above 30%.

### Phase 8 — Fractional updates, carry-over and filtering

Preserve the owner's sample draw, `sampled`, `updatecnt`, stage release and worker
reproduction. First vary the rows whose poses change and reconstruct all eligible
rows at their latest poses. Budget the additional observations explicitly. This
gives a reference for an incremental method. A gradient accumulated at an earlier
potential no longer describes the current one. Keep raw PCG chains and frozen
add-on reductions out of the wave solver. For an exact add-on replay retain access
to the underlying observations and poses. Compare any approximate replay against
a fresh pass at the same volume. Keep nonuniform filtering at `nonuniform_filter_state`
after assembly with a genuine prior-free pair and a distinct regularized pair.

**Exit.** Full participation reproduces the full run. Replay reproduces an explicit
union in tests with changing state populations, box changes and restart. Stale PCG
chains and unavailable source observations are refused. Document which approximate
updates, add-on paths and mask/filter combinations met their separate controls.

### Phase 9 — Wave-based 2D classes

Estimate one complex exit wave per class and half from many defoci, using the same
lens and intensity operator. Anchor the unobservable global phase to the vacuum,
fix the reference plane and normalize incident amplitude. Begin with known classes
and poses. Test identifiability against a single-defocus control, then add angular
spread, class uncertainty and shifts. Alternate assignment and iterative restoration.
Keep complex class state distinct from a real display and from a 3D potential.
Do not reuse the conventional CTF-squared denominator. Preserve conventional
`solve2D` and streaming until every consumer has an explicit representation.

**Exit.** Report error against known exit fields after fixing the gauge, prediction
on held-out defoci, conditioning, class purity and half independence. Demonstrate
a full assignment/restoration iteration and restart. If the inverse is underdetermined,
record the boundary of the identifiable regime and leave that path experimental.

### Phase 10 — Structural variability and remaining consumers

For a mean potential and basis volumes, first evaluate the tangent at the current
mean along each basis direction. Compare against direct nonlinear predictions along
a simulated trajectory. Refresh the tangent when the mean changes. Validate the
FLEX coefficient and basis updates separately. Audit every remaining CTF consumer
in simulation, image utilities, preprocessing, picking, classification, learning,
streaming and reporting. Classify it as an observation predictor, an initializer,
a linear diagnostic or a consumer needing new latent state.

**Exit.** A planted trajectory has measured coefficient, subspace and held-out
prediction errors. The audit names the owner, supported models, fallback policy
and test for every consumer. Every excluded inference path issues an explicit
refusal or appears as an open item. Never describe partial coverage as library-wide.

### Phase 11 — Qualification and report

Repeat the paired controls on the integrated branch on macOS and Linux. Publish
the support matrix, reproducible commands, source hashes, maps and full cost table.
Update policies and command documentation alongside each delivered change.

**Exit.** Every advertised route has been exercised end to end. Publish the full §7
matrix, including missing and inconclusive cells, for the executable used in the
scientific comparison. Withhold any unsupported performance guarantee. Record conclusions,
changes per phase, decisions and deviations, evidence against the base, scientific
limitations and remaining work in the closing report. File the completed record
only after the runs it claims. Keep unfinished research here with an explicit status.

## 9. File table

Paths below `src/main/` are relative to it unless a repository root is shown. Folder rows
cover the named operation and its existing testers. Expand them to exact files in Progress
before changing those owners. Phase 0 reads only. The source locations are for the future
implementation.

| Owner or file | Work | Phases |
|---|---|---|
| `strategies/search/` and `strategies/parallelization/` at the existing matcher and reconstruction owners | Whole-pass interfaces, constructors and ownership tests | 1–3, 6–9 |
| `scripts/checks/`, `scripts/house_profile.py`, `scripts/tools/`, existing bench and identity owners | Protect conventional code, compare binaries, count work and measure performance | 1–11 |
| `ctf/simple_ctf.f90`, `ctf/simple_math_ctf.f90`, `image/simple_wave_imaging.f90`, `image/simple_wave_field.f90` | Shared optics, detection, derivatives, independent checks | 1, 2, 5, 9 |
| `volume/simple_rec_lattice.f90`, `volume/simple_wave_projector.f90`, `volume/simple_wave_multislice.f90`, `interp/` | Curved tangent, thread-local evaluation, interpolation and transpose | 1–3, 5–7, 10 |
| `image_processing/simple_simulator.f90`, `commanders/simple/simple_commanders_sim.f90` | Reuse prediction and verify detector units | 1, 4 |
| `cftc/simple_cartft_calc.f90`, `cftc/simple_cartft_pose_opt.f90`, `cftc/simple_cartft_pose_opt_system.f90`, `builder/simple_builder.f90` | Protected production code, inspect and compare only | 1–11 |
| New private adapter in `cftc/`, existing Cartesian testers | Probe, seed and trial terms, residual and rollback | 1–2, 5, 7 |
| `builder/simple_matcher_ptcl_io.f90`, `strategies/search/simple_matcher_ptcl_batch.f90`, `simple_matcher_2Dprep.f90` in that folder | Signed preparation for the wave pass, buffer lifetime and memory | 2–3, 6–9 |
| `strategies/search/simple_strategy3D_cont.f90`, `simple_strategy3D_matcher.f90`, `simple_matcher_refvol_utils.f90` in that folder | Pose commit, reference banks and assignment barrier | 2–3, 5–8 |
| `sigma2/simple_euclid_sigma2.f90`, `sigma2/simple_sigma2_state.f90`, `strategies/parallelization/simple_strategy_sigma2.f90` | Accepted residual and spectrum lifecycle | 2–3, 5–7, 9 |
| `strategies/parallelization/` modules `simple_rec3D_wave_strategy`, `simple_rec3D_service`, `simple_rec3D_strategy`, `simple_rec3D_exec`, `simple_refine3D_strategy` | Shared state solve, dispatch, iterations, publication and reductions | 3, 5–8 |
| `volume/simple_reconstructor.f90`, `volume/simple_wave_regularizer.f90` if included, `opt/simple_nlcg_solver.f90` if needed | Matched controls, prior separation and diagnostics | 1, 3–4, 7–8 |
| `volume/simple_refine3D_provenance.f90`, `volume/simple_final_halfmaps.f90`, `volume/simple_halfmap_diagnostics.f90`, `refine3D/simple_final_rec.f90` | Continuation, measurement pair and native final | 3, 6–8 |
| `params/`, `ui/simple/`, `exec/simple_exec_refine3D.f90`, `commanders/simple/`, `src/defs/` | Typed controls, metadata, validation and child commands, router only if needed | 3, 5–10 |
| `ori/`, `project/`, `star/` | Optics update, state and interchange if needed | 5, 8–10 |
| `pftc/`, `strategies/search/probabilistic/`, `solve/simple_solve3D_controller.f90`, `solve/simple_solve3D_utils.f90`, `refine3D/` | Scoring, assignment and stage handoff | 6–8 |
| `mlx/`, device subfolders of the numerical owners, `resources/`, queue and persistent worker owners if needed | Batched evaluation, allocation budgets and execution | 7 |
| `volume/simple_nu_state_filter.f90`, `volume/simple_matcher_3Drec.f90`, `ori/simple_oris_sampling.f90` | Filtering and replay | 8 |
| `class/`, `strategies/search/simple_strategy2D_matcher.f90`, `strategies/parallelization/simple_refine2D_strategy.f90`, `simple_cavgassemble_strategy.f90` in that folder, `solve/simple_solve2D_controller.f90` | Class state, search and restoration | 9 |
| `flex/fit/`, `flex/run/`, `flex/states/` | Tangent and direct trajectory tests | 10 |
| Adjacent testers, `commanders/test/`, `ui/simple_test/` | Existing suite extensions, workflow checks, planted faults | 1–11 |
| `AI_notes/policies/`, `docs/reference/`, `docs/algorithms/`, `AI_notes/specification/`, this record | Living contracts, command guides, regenerated indexes and evidence | 1–11 |

## Progress

**2026-12-18 — design review only.** Checked the source paths and history in §4, the trial
and residual owners, the particle-pass lifetime, the two assembly entry points and final
publication. Identified the public 100 kV acquisition and its event conversion requirements.
The first open item is the phase 0 snapshot and data manifest. No production results are
claimed here.

**2026-12-18 — critical review and interface probe.** Supersedes the first review's
proposal to generalize the calculator argument and its allowance for per-calculator
selection. The later runtime design below supersedes this review's build proposal. Reviewed
the strategy factory, matcher, batch teardown, sigma owner, assembly and metadata
generators. The local arm64 Release object already calls through the calculator's
binding table in `pose_problem_eval`.

A temporary private extension with the four bindings in §5 called the existing
`cartft_pose_opt%refine_pose` in the local Release library with the parent unprepared.
GNU Fortran 16.2 compiled the probe under `-std=f2018` at `-O3` and at `-O0 -fcheck=all`.
For a unit Hessian, zero initial shift, identity rotation and shells 3–6, both runs gave
one seed evaluation at the optimum, one seed and three trials to recover a planted
(0.375, −0.25) pixel shift within 1e−9, and one seed and six rejected trials when every
move raised the loss. A diagnostic vector `shell + sx + 2 sy` followed the accepted pose
and returned to the seed on rejection within 1e−12. These are observations from a
synthetic callback. Only the probe was compiled with runtime checks. Wave physics,
production integration, other platforms, binary identity and speed remain untested.

**2026-12-18 — runtime design.** Decision 10 replaces the build proposal. Traced
`matcher_gpu_pass%load_match`, `eul_prob_tab%set_fill`, `fill_tab_range`, the
calculator's device adoption and the PCG device factory. The model is selected by
the owner of the operation. Placement remains independent. Added the same-process
CTF → wave → CTF check and retained the pre-change performance comparison. The
previous pose probe still applies. The two pass interfaces and their tests are planned.

For each phase append the date, platform, snapshot, files, commands, exit evidence and paths,
decisions, deviations, interpretation and remaining work. Supersede an earlier finding by
naming it. Keep machine-specific paths and infrastructure in the local branch note.
