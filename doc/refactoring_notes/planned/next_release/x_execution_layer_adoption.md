# Adopting X's Execution Layer in SIMPLE

**Status:** Outline for developer review, 2026-09-02

**Updated 14 October 2026:** nothing in this program has been adopted. E0 is
partial, E1 to E3 and E5 to E6 are not started, and E4 is not started apart from
exit-status and liveness pieces that landed incidentally with the stream work
(see "Implementation status" below). The claims about X in this note are taken
from the 2026-09-02 outline; X (`/Users/elmlundho/src/X`) was not re-read. The
2026-10-03 release 4 clean break (no backwards compatibility) eases question 6 in
section 7.

**Depends on:** nothing. Independent of, and prior (in landing order) to, the
staged DDD refactor (`staged_domain_driven_design_refactor.md`, whose revision is
dated 2026-08-17, earlier than this outline).

**Delivery:** small commits on `master`, each behavior-preserving unless it
adds an opt-in key (default off). The user compiles and runs the gates.

## Implementation status (14 October 2026)

| Step | State | Evidence |
|---|---|---|
| E0 | Partial | `src/main/params/simple_cmdline_tester.f90` (the `command line` sub-suite of `simple_test_exec test=unit_core`) covers get/set, read parsing, `gen_job_descr`, and `set_from_text`; there is no accept/reject matrix. `src/utils/qsys/simple_qsys_env_tester.f90` and `simple_qsys_ctrl_tester.f90` cover part splits and warmup. Not present: golden scripts per backend, the role table, the missing-key-override inventory |
| E1 | Not started | `cmdline` still has `MAX_CMDARGS = 100` fixed slots and `real(dp)` plus `string` per entry; `simple_cmdline.f90` has 13 bare `stop`s (8 of them in `parse`) |
| E2 | Not started | `simple_args.f90` is still produced by `scripts/simple_args_generator.pl` at build time (it is not in the source tree) |
| E3 | Not started | `scripts/default_audit.py` still generates the UI defaults |
| E4 | Not started as specified; pieces landed | No `exec_role`, `ROLE_MASTER`, `qsys_settings`, job retries, watchdog, or run-dir retention. `set_shmem_flag` is still in `src/main/exec/simple_exec_helpers.f90` (around line 268). Landed through stream and batch work: see below |
| E5 | Not started | |
| E6 | Not started | |

E4 pieces that landed incidentally. `generate_script_jobs` in
`src/utils/qsys/simple_qsys_ctrl.f90` (around lines 606 to 620) captures
`${PIPESTATUS[0]}` when `exit_code_fname` is given, so the recorded status is the
program's and not `tee`'s. `generate_script_part` (batch parts) redirects directly,
writes `$?` to a per-part exit-code file, and records the scheduler and job id.
`src/utils/qsys/simple_qsys_job_record.f90` adds lost-job detection (status 254,
`JOB_LOST_EXIT_CODE`) and cancel of queued jobs (commits `08a46838b` and
`42dfc3eb5`, 2026-10-05 and 2026-10-06), and the batch `update_queue` now marks a
part failed on a non-zero or vanished exit and stops with a list of failed parts
(commit `2307ea96f`, 2026-10-13; unit-tested in `simple_qsys_ctrl_tester.f90`).
What remains of the E4 text: the worker Fortran still touches the success
sentinel itself (`simple_qsys_funs.f90`), there are no job retries (the existing
retry loop is for submission only), the `SIMPLE_QSYS*` environment fallbacks
remain in `src/main/project/simple_sp_project_core.f90` (around lines 243 to 279),
and there is no typed settings object.

The next step stays E0: complete the accept/reject matrix, the per-backend golden
scripts, and the role table.

## 1. What X is and what we take from it

X (`/Users/elmlundho/src/X`) is our cross-linking MS engine. It borrowed
SIMPLE's commander, exec-router, qsys, and OpenMP patterns, then modernized
the command line and the distribution model. Those modernizations come back
here. Read in X: `docs/execution_layer.md`, `docs/architecture_principles.md`,
`AGENTS.md` (OpenMP rules), and the sources `xlms_cmd`, `xlms_cmd_spec`,
`xlms_exec_strategy`, `xlms_qsys`, `xlms_qsys_ctrl`, `xlms_commander_search`.

Ground rule: every mechanism lands inside the SIMPLE layer that already owns
the concern (`cmdline`, `ui_program`, the executables, `qsys`, the
parallelization strategies). No parallel registry, configuration path, or
executable.

## 2. Command object and CLI

| X | SIMPLE today | Decision |
|---|---|---|
| Typed command entries (int/real/str/flag tag), growable, strict typed getters | `cmdline`: 100 fixed slots, `real(dp)` + `string` per entry, type sniffed, `get_iarg = nint(rarg)` | Adopt, in place |
| `to_string`: exact round trip; the command object is the unit of invocation and of distribution | `gen_job_descr` to `chash` to script text; a second serialization | Adopt; one serialization, `prg=key=val` grammar kept |
| Parse returns status + message; the driver maps it to exit 2, no backtrace | `cmdline%parse` has bare `stop`s and `THROW_HARD`s (13 `stop`s in `simple_cmdline.f90` on 2026-10-14, 8 of them in `parse`); not usable as a library | Adopt |
| Overlength argument refused with a named error | Silent truncation at `XLONGSTRLEN` | Adopt |
| One spec per subcommand = whitelist + validator + defaulter + help; options declare unit, inclusive/exclusive range, closed value set; NaN/Infinity rejected; help prints exactly what parse enforces | `ui_program`/`ui_param` (about 14k lines) hold type, choices, units, required-ness, display defaults; parse whitelist is a separate generated `simple_args.f90`; no ranges anywhere; non-finite reals pass; range checks scattered | Adapt: put ranges/strictness/finiteness on `ui_param`, make the registered program the parse authority, render the domain in help and JSON, retire `simple_args.f90` |
| Defaults declared once (typed constant + string form) and written by the spec into the command object; presence-semantic keys deliberately undefaulted | Four default sources; `default_audit.py` generates 3k lines to recover display defaults; CLI/GUI divergence accepted by policy | Adapt: per program, literal `if(.not. defined) set` overrides become declared defaults; `derived` marker for data-dependent ones; explicit presence-semantic list |
| No results read back out of the command object | `cline%get_iarg('endit')` after refine3D in five places | Adopt for new code; migrate old side channels when the workflow is touched |
| `--key value` grammar, one binary, specs declared inside the driver | `prg=key=val`, four executables, registry in `ui` | Reject all three (external contracts; second registry) |

## 3. Distributed execution

| X | SIMPLE today | Decision |
|---|---|---|
| One `exec_role(cline)`: worker if `part`, master if a concurrency bound, else shared-memory; same commander for all roles | The role decision is written locally in each of the fifteen strategy factories (three variants that disagree on edge cases), in `set_shmem_flag`, and in the `parameters` worker flag | Adopt one resolver used by all of them (section 3.1); the strategy modules and their scheduling, merge, and shared-memory code stay; keep `simple_private_exec` as the worker entry |
| Exit status captured before any pipe; exit-code file always; success sentinel only on success; controller sees running/done/failed; bounded retries; watchdog; run dir kept on failure | As written 2026-09-02: batch scripts pipe through `tee`; exit-code files only in streaming; sentinel touched by the worker Fortran itself, so a crash polls forever; no retries. Since then (see "Implementation status"): chained scripts capture `${PIPESTATUS[0]}`, batch parts write an exit-code file, lost jobs are detected (status 254) and cancellable, and a failed part stops the batch; the sentinel is still touched by the worker and there are no job retries | Adopt the remainder; retries and watchdog as opt-in keys, default off |
| Slots + part-size floor; part count derived; queue topped up (self-balancing) | `nparts`, `ncunits` user knobs; refill loop already exists; part count is persistence-visible (algndocs, partial recs, chunks, restart) | Adapt as opt-in only; derived count recorded for restart; pilot on preprocessing |
| Chunk commit: tmp file, atomic rename, manifest (hash + row count); merge refuses uncommitted or mismatched parts | Parts written directly under final names; presence is trusted | Adopt per workflow; hash mandatory for metadata docs, opt-in for large binaries |
| Merged distributed output byte-identical to serial, gated on two split geometries; every parallel path has a bit-identity test | Equivalence required in principle; many reductions are order-dependent | Adopt with a declared class per path: `bit_identical` or `governed_tolerance`; new kernels reduce lane-locally and merge in fixed order |
| Typed `qsys_settings` value object; unset field omits the directive; CLI-pure, no environment fallbacks | `chash` queue descriptor; `SIMPLE_QSYS*` env fallbacks; `compenv` persisted in the project | Adopt the typed object with precedence cline > compenv > env; reject CLI purity (compenv is a NICE contract) |
| Golden-script test per backend | None | Adopt first, before touching script generation |
| Rejected in X: persistent worker pool, coarray, SLURM arrays, memory estimator | Serve streaming and scale here | Keep; must not regress |

### 3.1 The role resolver, and what stays

The fifteen modules under `strategies/parallelization` (about 12.5k lines)
are not the target. Their `distr`/`master` types own script generation
through `qsys_env`, scheduling, and merging; their `inmem`/`shmem`/`worker`
types own the shared-memory loops. That is where X says parallelization
code belongs. Only the role decision at the top of each factory is replaced.

Today that decision has three variants:

| Variant | Where |
|---|---|
| `nparts` defined and `part` not defined | refine2D, refine3D, calc_pspec, rec3D (gridding) |
| the same, and `fromp`/`top` not defined | ctf_estimate, motion_correct, pick, extract, reextract, preprocess, gen_pspecs_and_thumbs |
| `nparts > 1` and not worker; worker is `part` defined (denoise_project, cls_split) or `part`, or `fromp`+`top` with `nparts > 1` (make_cavgs); rec3D PCG adds `nparts > 1` | denoise_project, cls_split, make_cavgs, rec3D (PCG) |

Plus `set_shmem_flag` (`nparts` absent or 1 means shared memory, and it
deletes `nparts`) and `parameters%l_distr_worker` (`part` defined),
published as a global read by the error handler, jiffys, the sentinel
writer, the polar memo, and both matchers.

The variants disagree: with `nparts=1`, refine2D and refine3D build a
distributed master with one part while make_cavgs and solve2D go shared
memory; with `fromp`/`top` set and no `part`, the first group says master
and the second says worker. E0 tabulates which shapes occur in production
and records the current answer for each.

E4 then adds one function in the parallelization layer:

```fortran
role = exec_role(cline)   ! ROLE_WORKER  if part defined
                          ! ROLE_MASTER  if nparts defined, > 1, not worker
                          ! ROLE_SHMEM   otherwise
```

and each factory becomes a `select case` on it, mapping roles onto the
concrete types it already has (two-role modules map worker and shared
memory onto `inmem`, as now; rec3D keeps its backend branch). No strategy
body, deferred interface, or hook changes. `set_shmem_flag` becomes
`exec_role(cline) == ROLE_SHMEM` with the `nparts` deletion kept as an
explicit normalization; `parameters` derives `l_distr_worker` from the same
function. The global flag stays; removing globals is a separate program.

E4's failure semantics land in `qsys_ctrl`/`qsys_env` beneath the strategies,
so a `distr` strategy sees a controller that reports a failed part without
per-strategy edits. E6's chunk commit touches the merge helpers the `distr`
strategies call, one workflow at a time.

Not proposed: collapsing the fifteen strategies into one role-dispatching
commander (X could, having one workflow; SIMPLE's workflows differ in
partition unit, merge rule, and restart state), or unifying the two-role and
three-role module shapes.

## 4. OpenMP hot-path rules (new and migrated code)

- Nothing allocates, constructs objects, dispatches on `class(...)`, does
  formatted I/O (internal writes included), or passes internal procedures
  inside a parallel region. Per-thread workspaces sized before the region,
  selected by `omp_get_thread_num()+1`.
- Immutable shared state separate from per-thread state; `intent(in)` self on
  the hot call.
- Hot kernels are pure procedures on plain contiguous arrays behind a thin
  validating wrapper.
- Engine-lifetime invariants travel as one validated context object, not a
  long argument list and never a back-reference from a workspace.
- Derived types with default initializers are resident on allocation; size
  per-worker buffers by what is retained, not the population.
- Serial optimization first; counters first, then the knife: a structured
  per-thread counter type, summed, drives every optimization decision.
- Every parallel path ships its identity or equivalence test.

## 5. Tests and build

- ctest labels (`unit`, `regression`, `platform`), a fast inner loop with a
  time budget, `WILL_FAIL` for abort-path tests, data-dependent tests
  registered only when a cache variable names the data.
- Benchmark writes a dated, git-stamped report only after its determinism
  gates pass; peak RSS per phase in the report.
- Zero-warning tree in Debug and Release, warnings-as-errors option for CI,
  FP traps in Debug, `fix_warnings.py` (X's port of our perl script).
- Finalizers on resource-owning types only; keyword-only optionals at call
  sites; no `==` on reals.

## 6. Steps

Each step has a characterization gate captured on unchanged `master` first.

| Step | Content | Gate |
|---|---|---|
| E0 | Characterize: accept/reject matrix in the `command line` sub-suite (`simple_cmdline_tester.f90`); golden scripts for local/SLURM/PBS/SGE/LSF/persistent-worker/coarray; job-description round trip; role table (command-line shape x factory, including `nparts=1` and `fromp`/`top` without `part`, section 3.1); inventory of missing-key overrides and command-object read-backs | Passes on unchanged master; each role disagreement has a recorded decision |
| E1 | Typed `cmdline` (tag, growable, strict getters); `to_string` as the only job description; status-returning parse; exit codes in the executables; overlength refusal | E0 matrix unchanged except documented exit-code changes; golden scripts byte-identical |
| E2 | Ranges/strictness/finiteness on `ui_param`; registered program is the parse authority; help and JSON render the domain; retire `simple_args.f90` after a superset check | Enforced domain equals advertised domain per program; JSON gains fields only; no default changes |
| E3 | Per program: literal missing-key overrides become declared defaults; `derived` marker; presence-semantic key list; `default_audit.py` reports nothing for migrated programs | CLI behavior unchanged; JSON defaults unchanged except where the audit previously failed |
| E4 | `exec_role` replacing the factory heuristics, `set_shmem_flag`, and the `parameters` worker test (factories only; strategy bodies untouched); exit-code capture, sentinel on success, tri-state parts; opt-in retries and watchdog; run-dir retention; typed `qsys_settings` | Every factory selects the same concrete type as before for every shape in the E0 role table; golden-script diffs reviewed; local failure-path `WILL_FAIL` test; overlays pass existing gates |
| E5 | Opt-in part-size floor deriving `nparts`; derived count recorded for restart; `ncunits=0` fits the local machine | Preprocessing pilot equals fixed-`nparts` runs; restart re-derives the same split; default path unchanged |
| E6 | Per-part commit manifest and refusing merge; manifest-first resume for workflow commanders | Two split geometries merge byte-identical; truncated part refused; mismatched manifest refuses resume |

E0 to E3 touch `cmdline`, `ui`, the executables, and `params` parse only.
E4 to E6 touch `qsys` and `strategies/parallelization` and need the platform
gates (local end to end; schedulers at script level until a cluster run).

## 7. Questions for developers

1. Exact real formatting in `to_string`: do we want bit-exact values in job
   descriptions (a behavior change for workers) or the current rounding?
2. Which programs go first in E3? Proposal: preprocessing programs, whose
   overrides are few and literal.
3. Retry and watchdog defaults: off (behavior-preserving) or on with
   conservative values?
4. Should the derived part count (E5) ever become the default for
   preprocessing once piloted?
5. Hash policy for large binary partials in E6: size-only, sampled, or full.
6. Are there consumers of `simple_args.f90` or the `chash` job description
   outside the tree (NICE, scripts) that E1/E2 would break? (Since the
   2026-10-03 release 4 clean break, no backwards compatibility is kept, so this
   is a question of coordinating with NICE and scripts, not of preserving old
   interfaces.)

## 8. Not in scope

The `prg=key=val` grammar; merging executables; removing the persistent-worker,
coarray, array, or subproject paths; a derived part count by default; any
change to the `.simple` format or to `compenv` semantics; retrofitting
existing kernels to section 4.
