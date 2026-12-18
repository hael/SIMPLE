# NICE test suite repair: a green, gated `nice_lite` suite

Status, 2026-12-01: Phases 0 to 6 run (Phase 6 added by decision 18 after the maintainer's Mac run; Progress;
report `nice_test_suite_repair_report.md` beside this note); open until the maintainer's dispatched
`ci_build.yml` run of section 6.
Status at approval, 2026-12-01: planned. Base: `5d587f987` (`nice/`, `.github/` and `AI_notes/policies/test_environment_policy.md`
identical to `09c3b9308`, at which every number below was measured). Supersedes: none. Depends on: a GUI build's
`build/nice/venv` (validated: yes on the Mac; absent from the checkout when this was written, so Phase 0 checks
it) and the NICE suite running in the sandbox with that venv's pure-Python packages (validated: yes,
2026-12-01, same result as the Mac).

## 1. Why

`manage.py test nice_lite` passed up to `b1c94ac8c` (2026-09-02) and has failed on every commit that touched
`nice/` since `9e8690179` (2026-09-03), 126 commits. At the base it runs 272 tests with 13 failures and 2
errors. Nothing runs it: `ci_build.yml` builds the GUI and stops. A re-run at each of the 140 commits since
August showed five tests that were already broken in the commit that added or last edited them. None of the 15
exposes a product bug: they are fixtures that missed a deliberate contract change, checks of behaviour that was
removed on purpose, and checks that copy template text. Two further tests cannot fail
(`test_start_fails_when_lsf_rejects_submission`, `test_workspace_init`). Four passing tests do hide a product
bug: they test `BatchJob.updateStats`, which nothing has called since `e35454eb0` (2026-09-09), while the live
batch heartbeat path, `BatchJob.update_stats`, lets a late heartbeat turn a stopped job back into a running one
(and, 60 s later, into a failed one).

## 2. Contract

- Phases 1 and 2 change only files under `nice/nice_lite/test/`. No production file, template, view, URL,
  model, migration, CSS or Fortran source changes there.
- Phase 3 changes `BatchJob.update_stats`, adds the class constant `REPORTABLE_STATUSES` and deletes
  `BatchJob.updateStats`, nothing else in production.
  The off-state invariant: a heartbeat to a job that is not in `TERMINAL_STATUSES`, carrying `running`,
  `finished` or `failed`, sets `status` and `master_status` exactly as at the base; `project_metadata` is
  stored exactly as at the base; the API's answer (`get_master_update()`) is unchanged. What changes: a job in
  `TERMINAL_STATUSES` keeps its status; a missing or other status is no longer written; only the changed
  fields are saved, from a row re-read under the lock.
- `StreamJob.update_stats`, the stream heartbeat branch of `api.index`, `Job.get_master_update` and the
  Fortran sender (`assemble_batch_heartbeat` in `src/utils/gui/simple_gui_assembler.f90`) are untouched.
- Phase 4 adds one CI step and one policy sentence; it changes no code.

## 3. Decisions and rulings

Decisions 3 to 17: 2026-12-01, planner, from the measurements of section 6 and a dry run of decisions 3, 10, 11
and 13 in a scratch copy; none is open.

1. (2026-12-01, planner; the maintainer had no preference) Scope: the 15 failing tests, the two that cannot
   fail, the heartbeat defect behind the four `updateStats` tests, and a CI step. The rework of passing
   template checks and a NICE section in the test policy are out (section 4).
2. (2026-12-01, maintainer) A failing check that only copies template source text or CSS classes is deleted. A
   failing check of rendered behaviour is kept and fixed. Passing checks are not touched by this ruling, even
   in the same test.
3. Rendered-behaviour checks count or inspect elements parsed with `html.parser.HTMLParser` from
   `render_to_string` output: one helper in `test_template_integrations.py`, standard library only. No
   substring counts: a substring count also counts the inline script that names the attribute, which is why
   `data-nice-message-footer` counts 4 (expected 3) and `data-batch-section` counts 3 (expected 2).
   - Line 675 already counts in rendered output; it switches to the parsed count (measured: 2 sections).
   - Line 183 counts in the template source, but what it checks is behaviour: the three footers the message
     bar is moved above. It becomes a parsed count on `render_to_string("jobbuilder.html", {})` (measured: 3).
4. One module-level helper in `test_batch_job.py` builds the dispatch stub, with
   `export SIMPLE_PATH=XXXSIMPLEPATHXXX` in the template and `simple_path="/opt/simple"` by default and keyword
   overrides. All seven stubs of `SimpleBatchDispatchTests` use it (the one at line 1342 needs only `scmd`).
   Reason: four of the seven (lines 1370, 1403, 1475, 1519) were never given the placeholder that
   `SIMPLEBatch.dispatch` has required since `e35454eb0`.
5. New negative test: a template without `XXXSIMPLEPATHXXX` makes `SIMPLEBatch.start` return `False` and writes
   no `job.script`. The contract that broke the stubs has no test of its own.
6. `test_dispatch_omits_status_callback_wrapper` expects the literal `niceserver=http://localhost:8000/api`.
   `shlex.quote` leaves a string of letters, digits and `@%+=:,./-_` unquoted (Python documentation); the
   expected value is written out, not computed with `shlex` in the test.
7. Rerunning is allowed for every status since `75895b99c` ("regardless of status"). The `running` case leaves
   `test_rerun_rejects_active_or_unsupported_batch_jobs`, which is renamed
   `test_rerun_rejects_non_batch_packages`. `test_rerun_opens_job_builder_for_owned_terminal_batch_job` becomes
   `test_rerun_opens_job_builder_for_any_status`, a `subTest` over `queued`, `running`, `finished`, `failed`
   and `stopped`.
8. `test_workspace_create_post_creates_once_and_redirects_to_selection` patches
   `workspace_views.messages.add_message` and asserts one call at level `messages.INFO`.
9. `test_workspace_init` asserts id 0 and no `workspacemodel` (it calls `assertWorkspace` without arguments and
   checks nothing).
10. Dropdowns (`66b10aef5`): a `multi` input renders a blank first option; with no saved `value` no option is
    selected, the default included; with a saved `value` exactly that option is selected. Asserted on parsed
    options in `test_batch_inputs_render_current_ui_json_schema`, with a second input that carries a saved
    value. Measured: `mode` gives `['', 'one', 'two']` with none selected; a saved `one` selects `one` only.
11. `test_batch_required_argument_labels_are_bold`: the four exact-markup assertions are replaced by parsed
    checks: each argument has at least one label (the count found is asserted, so an empty search cannot
    pass), every label of a required argument has class `font-bold`, every label of an optional one
    `font-medium`, and each holds a span whose `data-friendly-label` is the label text. The passing class count
    stays.
12. Ruling 2 applied. Deleted: the `{% if header_type == "workspace" %}` assertion (line 137 at the base; the
    rendered checks of the same test cover the branch); the two `let selected…ProgramKey = null;` assertions
    (486, 490); `sourceInput.value = sourceSelector.value;` (508, code removed in `9e8690179`); in
    `test_batch_panels_match_stream_spacing` the seven failing class and JS pins and their helper variable
    (778-780, 783-785, 789-790). Converted by decision 3: the counts at 183 and 675.
13. Heartbeat rule, in `BatchJob.update_stats`, inside `transaction.atomic()` on the row re-read with
    `select_for_update()` (the pattern of `stop` and `markComplete` in the same class):
    (a) a job in `TERMINAL_STATUSES` keeps `status` and `master_status`;
    (b) only a status in a new class constant `REPORTABLE_STATUSES = frozenset(("running", "finished",
    "failed"))` is written (`assemble_batch_heartbeat` sends `running` or `finished`; `failed` was accepted by
    the legacy terminal callback);
    (c) `master_heartbeat` is recorded for every batch heartbeat;
    (d) `project_metadata` is stored whatever the status, as at the base;
    (e) `save(update_fields=...)` with the changed fields only;
    (f) `self.jobmodel` is set to the locked row, so `get_master_update` answers from it;
    (g) it returns `True` for a known job whatever its status, as at the base, so a heartbeat to a terminal job
    still gets 200 and the job's `master_update` from `api.index`.
    Consequence, as under the legacy rule: a job that `get_status` marked failed after 60 s without a heartbeat
    stays failed if a late `finished` arrives. The sender heartbeats every 10 s (`SEND_INTERVAL_SEC` in
    `simple_gui_communicator.f90`), so 60 s of silence is six missed beats. The maintainer can let `finished`
    replace `failed` by a ruling that names this decision.
14. Heartbeat tests, all on the payload `assemble_batch_heartbeat` writes (`version`, `jobid`, and
    `batch_heartbeat` with `status`, `timestamp`, `starttime`, `stoptime` and `pid`), the Fortran source named
    in a comment:
    - the four `updateStats` tests move to `update_stats` and are renamed for what they now test:
      `test_late_heartbeat_does_not_resurrect_stopped_job` (kept), `test_final_heartbeat_finishes_running_job`
      (was `test_terminal_callback_uses_reported_finished_status`),
      `test_reported_failure_fails_running_job` (was `test_terminal_callback_preserves_reported_failure`),
      `test_late_heartbeat_does_not_replace_terminal_status` (was
      `test_late_callback_does_not_replace_terminal_status`);
    - new: a heartbeat without `status` leaves a running job running;
    - new: a stop committed between loading the `BatchJob` and its heartbeat is kept (load the object, update
      the row to `stopped`, then call `update_stats` on the old object);
    - new, in `test_api_views.py`, in a new `TestCase` class (the file's classes are `SimpleTestCase`, which
      refuses the database), with `NICE_LITE_WORKER_TOKEN` removed from the environment by `patch.dict`: a batch
      heartbeat through `api.index` answers 200, sets `running` and returns the job's `master_update`.
15. `BatchJob.updateStats` is deleted in Phase 3, after its tests move. The `simple-dead-code` probe is
    Fortran-only; the evidence for this Python method is: `rg` over `nice/` (Python, templates, static JS) and
    `src/` finds no caller, no string `updateStats` and no `getattr` that could reach it, and the full suite
    passes without it. The rule applied is the test policy's, by analogy (its scope is Fortran): production
    code is not kept alive by its tests (section 7), and dead code goes with them (section 8).
16. CI: one step, `Test NICE (Linux/MacOS)`, after `Build SIMPLE GUI` in the `Build` job of `ci_build.yml`:
    `cd nice && DJANGO_SETTINGS_MODULE=nice_project.settings_local ../build/nice/venv/bin/python3 manage.py test nice_lite`
    (the maintainer's command). No `continue-on-error` and nothing that hides the exit status (test policy
    section 6.3). On Linux the venv has `pysqlite3-binary` (`nice/CMakeLists.txt`), which `settings_local.py`
    imports there.
17. Policy: one sentence in `AI_notes/policies/test_environment_policy.md` section 6.3, in the `ci_build.yml`
    bullet, saying that after `./compile_gui.sh` it runs the NICE Django suite, with the command. The policy's
    scope line ("every Fortran test") stays.
18. (2026-12-01, maintainer, after the Mac run recorded in Progress) The 21 tests that fail where the temporary
    directory sits behind a symlink are fixed in the tests, in a Phase 6: the temporary root each of them uses is
    resolved with `os.path.realpath` where it is made (the `setUp` of `BatchJobLifecycleTests` and of
    `BatchClassSelectionTests`, otherwise the test's own `with` block or local), and the mock
    `get_safe_job_dir` returns a resolved path, as the real method does. No production change: the code resolves
    paths on purpose (symlink containment). `test_class_selection.py` and `test_file_browser_views.py` join the
    file table. Section 7's recipe gains a second run with `TMPDIR` pointing at a symlinked directory, and the end
    state of section 6 holds under both.

Defaults taken without a question: the note's name and folder (a test-suite repair, like
`nightly_suite_triage.md`); the helper names `_dispatch_stub` and `_parsed_tags`; the constant name
`REPORTABLE_STATUSES`; the new test names; the CI step name.

## 4. Not in this plan

- The passing checks that copy template text or CSS in `test_template_integrations.py` (29 of its 51 tests
  only read template source) and `test_file_browser_views.py`. A follow-up run converts or drops them.
- A NICE section in the test policy beyond decision 17.
- Other names that only tests use, found by a name search and so candidates only: `RERUNNABLE_STATUSES` (and
  the two mock assignments in `test_index_jobbuilder_workspace_branches.py`), `get_pick_micrograph_previews`,
  `get_artifact_summary`, `ensureTrashfolder`, `_collect_batch_snapshot_sources`.
- `Job.get_master_update`, which saves the whole row when a snapshot key is present (stream jobs).
- Test coverage of the stream and single-batch dropdowns.
- Running the NICE suite in the fast gate: the gate's Python is standard-library only (test policy 4.5).
- Out of bounds: every file not in the file table, and any uncommitted change the run did not make.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | base result equal to section 6's frozen list |
| 1 | tests only | failing set = the eight template ids; plants M1, M2, M7; diff only under `nice/nice_lite/test/` |
| 2 | tests only | 0 failures, 0 errors; plants M3, M4, M8; order checks |
| 3 | result-changing (batch heartbeat at terminal jobs or with an unreportable status) | the six heartbeat cases; plants M5, M6; full suite green; no `updateStats` |
| 4 | CI and policy | YAML parses; the step's command passes in the sandbox; the maintainer's dispatched run (reserved) |
| 5 | record | report |

## 6. Acceptance

Frozen here, before any run (all *measured* 2026-12-01 in the sandbox at `09c3b9308`, Python 3.10.12 with the
build venv's Django 5.2.5; the Mac gave the same failures [annotation, 2026-12-01: not under the default macOS
`TMPDIR`, where the base also fails 21 path tests; see the Mac-run Progress entry and decision 18]):

- Base: 272 tests, 13 failures, 2 errors, in 0.38 s. The failing ids:
  - `test_batch_job.SimpleBatchDispatchTests`: `test_start_dispatches_corresponding_executable_and_quotes_values`
    (subtests `simple`, `single`), `test_dispatch_omits_status_callback_wrapper` (`simple`, `single`),
    `test_new_project_dispatch_creates_project_in_job_directory`;
  - errors: `test_batch_views.BatchViewTests.test_rerun_rejects_active_or_unsupported_batch_jobs` (subtest
    `running`, `simple`) and
    `test_index_jobbuilder_workspace_branches.IndexViewBranchTests.test_workspace_create_post_creates_once_and_redirects_to_selection`;
  - the eight template ids of `test_template_integrations.TemplateIntegrationTests`:
    `test_batch_inputs_render_current_ui_json_schema`, `test_batch_panels_match_stream_spacing`,
    `test_batch_required_argument_labels_are_bold`, `test_batch_start_submits_selected_registered_program_form`,
    `test_batch_tabs_restore_selected_commanders`, `test_batch_visibility_hides_sections_without_visible_fields`,
    `test_browser_messages_remain_visible`, `test_workspace_has_job_style_title_bar_with_parent_project_back_link`.
- The six heartbeat cases, the six `update_stats` tests of decision 14, run at the base through the live path in
  a scratch copy: 4 of 6 fail (stopped + `running` gives `running`; failed + `finished` gives `finished`; no
  status gives `unknown`; the stop between load and heartbeat is overwritten). Running + `finished` and
  running + `failed` pass.
- End state: 0 failures, 0 errors; 276 tests (272, plus one in Phase 1, plus three in Phase 3; a different
  count is explained in Progress, not a stop). Green also under `--reverse`, `--shuffle` with seeds 1 to 5 and
  `--parallel 4` (the patched suite passed all three on 2026-12-01).
- Mutation plants. Each is made in a scratch copy of the working tree's `nice/` (copied, as in section 7's
  recipe; `git archive` would export the base without the run's edits), never in the checkout. Each must make
  the named test fail, and is then discarded:
  - M1: `subprocess.run` in `test_start_fails_when_lsf_rejects_submission` returns normally (the scheduler
    accepts): the test fails. At the base it passes (measured).
  - M2: the `XXXSIMPLEPATHXXX` check removed from `SIMPLEBatch.dispatch`: the decision-5 test fails.
  - M3: the default re-selected in the simple-batch `<select>` of `jobbuilder.html`: the decision-10 test fails.
  - M4: a fourth element with `data-nice-message-footer` makes the decision-3 count fail; the attribute name
    added only inside a `<script>` string leaves it passing.
  - M5: guard (a) of decision 13 removed: the stopped, terminal and stop-between-load tests fail (measured on a
    dry run).
  - M6: guard (a) checked on `self.jobmodel` instead of the locked row: only the stop-between-load test fails
    (measured on a dry run).
  - M7: `Workspace.__init__` starts from id 1 instead of 0: `test_workspace_init` fails.
  - M8: `font-bold` dropped from the required-label branch of the simple-batch form in `jobbuilder.html`: the
    decision-11 test fails.
- Wall time is reported, not gated (timings are not assertions).

Reserved for the maintainer, who commits and pushes (agents never push): after the push, a
`workflow_dispatch` run of `ci_build.yml`, on the day of the push. Pass: both `Build` jobs (Ubuntu and macOS)
green, and the `Test NICE` step's log shows `Ran 276 tests` and `OK`. This run is the first to use the real
`pysqlite3` on Linux and a macOS venv in CI; the sandbox uses a stand-in. The plan closes on that run.

## 7. Common rules and stop conditions

- Fix as you go, adding the file-table row before the edit. No assertion is relaxed except by a decision
  above. No new setting, model field, migration or URL.
- The run's machine is the sandbox. The Mac runs are the maintainer's, recorded in Progress when given and not
  a gate. In the sandbox: `git --no-optional-locks`; `ast.parse`, not `py_compile`. The sandbox has no package
  index: copy `django`, `asgiref`, `sqlparse`, `mrcfile` and `dirsync` from
  `build/nice/venv/lib/python3.12/site-packages` into a fresh directory under `/tmp` (an earlier session's
  directory may not be writable), add a package `pysqlite3` whose `__init__.py` is
  `import sqlite3 as _s, sys; sys.modules[__name__] = _s` (`settings_local.py` imports `pysqlite3` on Linux),
  copy `nice/` beside it, and run there with `PYTHONDONTWRITEBYTECODE=1`, `PYTHONPATH=<that directory>` and
  `python3 -B manage.py test nice_lite`. The sandbox's own Python supplies `numpy`, `PIL` and `psutil`
  (compiled packages the Mac venv's copies cannot replace; present in its Python 3.10.12 on 2026-12-01).
  Since decision 18, every suite run is made twice: as above, and with `TMPDIR` pointing at a symlink to an
  empty directory, which reproduces macOS (`/var` is a symlink to `/private/var`); the sandbox's `/tmp` is not.
- Stop when:
  - Phase 0 differs from the frozen base list;
  - at the start of the run, `nice/` at HEAD differs from the base (another run edits NICE);
  - Phase 1 or 2 needs a production edit;
  - a file outside the table needs an edit;
  - a kept behaviour check can only pass by weakening it;
  - the heartbeat rule contradicts a test other than the four of decision 14;
  - `updateStats` has a reference outside the tests;
  - the dispatched CI run fails for a reason that is not a test failure (a missing venv package, a path): the
    plan stays open and the report records the log.
- No ruling waives: 0 failures and 0 errors at the end; M1 to M8; the order checks; no production edit in
  Phases 1 and 2; the stop-between-load test.

## 8. Phases

- **Phase 0, baseline.** Precondition: `build/nice/venv` exists (a `./compile_gui.sh` build on the Mac, which
  starts with `rm -rf build`; the sandbox cannot build it, having no package index). If it is absent, stop and
  ask for a GUI build. Then, in the sandbox (section 7's recipe): the suite once, and once with `--reverse`; the
  six heartbeat cases of section 6 against the base in a scratch copy. The maintainer's Mac run
  (`cd nice && DJANGO_SETTINGS_MODULE=nice_project.settings_local ../build/nice/venv/bin/python3 manage.py test nice_lite`)
  is recorded when given.
  Exit: Progress records the count, the failing ids and the heartbeat results, equal to section 6.
- **Phase 1, Python-side tests.** Decisions 4 to 9 in `test_batch_job.py`, `test_batch_views.py`,
  `test_index_jobbuilder_workspace_branches.py` and `test_workspace.py`.
  Exit: the suite fails exactly the eight template ids; 273 tests; M1, M2 and M7 fail as stated;
  `git diff --name-only 5d587f987 -- nice` lists only files under `nice/nice_lite/test/`.
- **Phase 2, template tests.** Decisions 3 and 10 to 12 in `test_template_integrations.py`.
  Exit: 0 failures, 0 errors, 273 tests; M3, M4 and M8 behave as stated; green under `--reverse`, `--shuffle`
  1 to 5 and `--parallel 4`; the diff is still test-only.
- **Phase 3, batch heartbeat.** Decisions 13 to 15 in `batchjob.py`, `test_batch_job.py` and
  `test_api_views.py`.
  Exit: 276 tests, 0 failures, 0 errors; the six heartbeat cases pass; M5 and M6 fail as stated;
  `rg -n updateStats nice src` finds nothing; the order checks still pass.
- **Phase 4, CI and policy.** Decisions 16 and 17.
  Exit: `ci_build.yml` parses (`yaml.safe_load`) and the new step follows `Build SIMPLE GUI` in the `Build`
  job; the suite, run by section 7's recipe on the final tree, prints `OK`; the policy sentence is in section
  6.3. The step's exact command first runs in the maintainer's dispatched run (section 6).
- **Phase 5, record.** Progress entries and `nice_test_suite_repair_report.md` beside this note, in the order
  of `AI_notes/guides/how2write_agent_plans.md` section 8, with the old-to-new test-name map of decision 14 and the
  dispatched run's result or "not yet run".
  Exit: the report exists.
- **Phase 6, symlinked temporary directory (decision 18).** Resolve the temporary roots of the 21 tests.
  Exit: 276 tests, 0 failures, 0 errors under the default `TMPDIR` and under a symlinked one; the order checks
  pass under both; the final tree before Phase 6 still fails exactly the 21 under the symlinked `TMPDIR`
  (negative control); the diff of the phase is test-only; the report is updated.

### File table

| File | What | Phases |
| --- | --- | --- |
| `nice/nice_lite/test/test_batch_job.py` | dispatch stub helper, stubs, LSF, quoting, placeholder test (1); heartbeat tests (3); resolved temporary root (6) | 1, 3, 6 |
| `nice/nice_lite/test/test_batch_views.py` | rerun tests | 1 |
| `nice/nice_lite/test/test_index_jobbuilder_workspace_branches.py` | message patch (1); resolved temporary root (6) | 1, 6 |
| `nice/nice_lite/test/test_workspace.py` | `test_workspace_init` (1); resolved temporary roots (6) | 1, 6 |
| `nice/nice_lite/test/test_class_selection.py` | resolved temporary root | 6 |
| `nice/nice_lite/test/test_file_browser_views.py` | resolved temporary roots | 6 |
| `nice/nice_lite/test/test_helpers.py` | if needed | 1 |
| `nice/nice_lite/test/test_template_integrations.py` | parsing helper, fixes, deletions | 2 |
| `nice/nice_lite/test/test_api_views.py` | batch heartbeat through `api.index` | 3 |
| `nice/nice_lite/data_structures/batchjob.py` | `update_stats` rule, `REPORTABLE_STATUSES`, `updateStats` deleted | 3 |
| `.github/workflows/ci_build.yml` | `Test NICE` step | 4 |
| `AI_notes/policies/test_environment_policy.md` | section 6.3 sentence | 4 |
| `AI_notes/notes/planned/nice_test_suite_repair.md` | Progress | 0-5 |
| `AI_notes/notes/planned/nice_test_suite_repair_report.md` (new) | report | 5 |

## Progress

(one entry per phase, written by the run)

- 2026-12-01, Phase 0, stopped at the precondition. HEAD is the base `5d587f987` (`git reflog`: `clone` of
  `09c3b9308`, then `pull`), so `nice/` at HEAD equals the base; the only uncommitted change is this note. The
  checkout has no `build/`, so no `build/nice/venv`. The sandbox has no package index (`pip download` finds no
  Django) and the package copies earlier sessions left under `/tmp` are owned by another user and not readable.
  No suite run, no heartbeat case and no edit outside this entry. Per section 8 the run stopped and asked for a
  GUI build; the maintainer is running `./compile_gui.sh`. Phase 0 restarts from its first step once
  `build/nice/venv` exists.
- 2026-12-01, Phase 0, done. The maintainer ran `compile_gui.sh`; `build/nice/venv/lib/python3.12/site-packages`
  has Django 5.2.5, asgiref 3.13.0, sqlparse 0.6.1, mrcfile 1.5.4 and dirsync 2.2.6, copied with the `pysqlite3`
  stand-in into `/tmp/nr3/pkgs` (section 7's recipe; sandbox Python 3.10.12). HEAD still `5d587f987`, and the
  working tree's `nice/` is byte-identical to `git archive HEAD nice`. Suite on the base: `Ran 272 tests`,
  `FAILED (failures=13, errors=2)`, 0.38 s; with `--reverse` the same count and the same 15 ids (0.37 s). The ids
  are exactly section 6's list: the five `SimpleBatchDispatchTests` failures (two tests with subtests `simple` and
  `single`, plus `test_new_project_dispatch_creates_project_in_job_directory`), the two errors, and the eight
  template ids. Heartbeat cases through `api.index` and `BatchJob.update_stats` in a scratch copy of the base:
  4 of 6 fail as frozen (stopped + `running` gives `running`; failed + `finished` gives `finished`; no status
  gives `unknown`; the stop between load and heartbeat is overwritten with `running`); running + `finished` and
  running + `failed` pass. The maintainer's Mac run was not given.
- 2026-12-01, Phase 1, done. Decisions 4 to 9 in `test_batch_job.py`, `test_batch_views.py`,
  `test_index_jobbuilder_workspace_branches.py` and `test_workspace.py` (`test_helpers.py` not needed).
  `_dispatch_stub(**overrides)` returns a `SimpleNamespace` and replaces all seven stubs of
  `SimpleBatchDispatchTests`; the two templates that also carry `XXXNCPUXXX` pass `tplt=` with the
  `export SIMPLE_PATH=XXXSIMPLEPATHXXX` line written out. The decision-5 test is
  `test_start_rejects_template_without_simple_path_placeholder` (also asserts `_submit` is not called). After the
  rename of decision 7 the one remaining case of `test_rerun_rejects_non_batch_packages` is written without its
  loop. Suite: `Ran 273 tests`, `FAILED (failures=8)`, exactly the eight template ids, 0 errors, 0.47 s. Plants,
  each in a scratch copy of the working tree: M1 (`subprocess.run` returns a `CompletedProcess`) fails
  `test_start_fails_when_lsf_rejects_submission`; M2 (the batch `dispatch` placeholder check removed; the same
  three lines also guard `SIMPLEStream`, so the plant was anchored on the batch copy) fails only the decision-5
  test among the eight `SimpleBatchDispatchTests`; M7 (`self.id = 1`) fails only `test_workspace_init` among the
  nine `WorkspaceTest` tests. `git diff --name-only 5d587f987 -- nice` lists the four test files only.
- 2026-12-01, Phase 2, done. Decisions 3 and 10 to 12 in `test_template_integrations.py`. `_parsed_tags(html)`
  (module level, with a `_VOID_TAGS` set) returns the elements in document order, each with `tag`, `attrs`,
  `children` and `text`; `<script>` bodies stay text. Line 183 became a parsed count of
  `render_to_string("jobbuilder.html", {})` (3), line 675 a parsed count (2). Decision 10 adds the input `shape`
  (saved `value` `one`) beside `mode`; both selects are found by id and assert `(["", "one", "two"], [])` and
  `(["", "one", "two"], ["one"])`; the failing `assertNotIn('option value=""', ...)` was part of the same
  dropdown contract and went with line 639. Decision 11: per argument the labels with that `for` are found
  (at least one each, total asserted 4); each has `font-bold` (required) or `font-medium` (optional) and not the
  other, and one child span with `data-friendly-label` equal to the label text, carrying
  `data-batch-argument-label`, the argument key and the label text (the fields the old exact markup pinned).
  Decision 12's eleven assertions and the variable `fixed_footer_classes` deleted. Suite: `Ran 273 tests`, `OK`,
  0.41 s. Order checks: `--reverse`, `--shuffle` 1 to 5 and `--parallel 4` (four clones) all `OK`. Plants in
  scratch copies: M3 fails the decision-10 test (`(['', 'one', 'two'], ['two']) != (['', 'one', 'two'], [])`);
  M4 with a fourth `<div data-nice-message-footer>` fails at the parsed count (`4 != 3`), with the name only in a
  script string the test passes; M8 fails the decision-11 test, first at the kept class count (`3 != 4`), and
  with that count also removed from the scratch copy the parsed check fails alone (subtest
  `batch_simple_demo_required_arg`, `'font-bold' not found`). The diff is still test-only (five files).
- 2026-12-01, Phase 3, done. Decisions 13 to 15 in `batchjob.py`, `test_batch_job.py` and `test_api_views.py`.
  Precondition: `rg updateStats` over `nice/`, `src/`, `scripts/`, `production/` and `.github/` found only the
  four tests and the method; the `getattr` calls in `nice/` all name literal attributes. Tests first: the
  module-level `_batch_heartbeat(jobid, status, stoptime=0)` builds the `assemble_batch_heartbeat` payload
  (`version` 1.0, `jobid`, `batch_heartbeat` with `timestamp`, `starttime`, `stoptime`, `pid` and `status`, which
  `None` leaves out), the method `_heartbeat_jobmodel(status)` the row; the six tests of decision 14 replace the
  four, and `BatchHeartbeatEndpointTests.test_batch_heartbeat_sets_running_and_returns_master_update` is the new
  `TestCase` in `test_api_views.py` (a queued job with `master_update` `{"terminate": true}`). Against the
  unchanged `batchjob.py` that tree ran 276 tests with exactly the four frozen failures; the endpoint test and
  running + `finished` / `failed` passed. Then `REPORTABLE_STATUSES` and the rule of decision 13 in
  `update_stats` (status also has to be a `str`, so an unhashable value cannot raise), its docstring rewritten
  for the batch payload (the old one described stream keys), and `updateStats` deleted. One case the decision
  does not name: if the row is gone when re-read under the lock, `update_stats` prints an error and returns
  `False` (`api.index` answers 400); at the base `save()` would have inserted the deleted row again. Suite:
  `Ran 276 tests`, `OK`, 0.42 s; `rg -n updateStats nice src` finds nothing; order checks (`--reverse`,
  `--shuffle` 1 to 5, `--parallel 4`) all `OK`. Plants over the full suite: M5 fails exactly the stopped,
  terminal and stop-between-load tests; M6 fails only the stop-between-load test. The Phase 0 probe (all six
  cases posted through `api.index`) passes on the final tree, each answering 200. `api.index` stays the only
  caller of `BatchJob.update_stats`.
- 2026-12-01, Phase 4, done. `ci_build.yml`: the step `Test NICE (Linux/MacOS)` follows
  `Build SIMPLE GUI  (Linux/MacOS)` (the existing name has two spaces) as the last step of the `Build` job, with
  decision 16's command and no `continue-on-error`. `yaml.safe_load` parses the file; the `Build` job's steps are
  the two `uses:` steps, the two dependency steps, the Debug build, the GUI build and the new step.
  `test_environment_policy.md` section 6.3: one sentence ending the `ci_build.yml` bullet, with the command; the
  scope line is unchanged. The suite, run by section 7's recipe on the final tree (byte-identical to the working
  tree's `nice/`): exit 0, `Ran 276 tests`, `OK`, 0.44 s. `scripts/simple_check.py guide_imports` and
  `scripts/simple_check.py test_registry` exit 0. The step's exact command (a Linux venv with the real `pysqlite3`, a
  macOS venv) has not run anywhere yet: it first runs in the maintainer's dispatched run (section 6).
- 2026-12-01, Phase 5, done. `nice_test_suite_repair_report.md` written beside this note in the order of
  `AI_notes/guides/how2write_agent_plans.md` section 8, with the old-to-new test-name map and a commit message. The
  dispatched `ci_build.yml` run: not yet run. Nothing committed; the run's changes are the nine tracked files of
  the file table plus this note and the report, all in the working tree.
- 2026-12-01, the maintainer's Mac run (not a gate) on the final tree, Homebrew Python 3.12.16 from
  `build/nice/venv`: `Ran 276 tests`, `FAILED (failures=21)`, 1.93 s. All 21 compare a path built from a
  `tempfile` name (`/var/folders/...`) with one the code resolved (`/private/var/folders/...`); on macOS `/var` is
  a symlink. `test_class_selection_prefill_resolves_regular_source_files` is the same cause one step removed: its
  mock `get_safe_job_dir` returns the unresolved name, which the real method (always `os.path.realpath`) never
  does, so the containment check rejects the file. Reproduced in the sandbox with `TMPDIR` pointing at a
  symlinked directory: the final tree fails exactly the same 21 ids, and the base `5d587f987` fails 34 + 2,
  exactly the frozen 15 plus these 21. So they predate this run, and section 6's claim that "the Mac gave the
  same failures" does not hold under the default macOS temporary directory; the frozen base list is a
  Linux-only measurement. Consequence: the reserved `ci_build.yml` gate would fail on the macOS runner, whose
  `TMPDIR` is under `/var/folders`. Fixing it edits `test_class_selection.py` and `test_file_browser_views.py`,
  outside the file table, and widens decision 1's scope: a stop condition of section 7, so the run stopped for a
  ruling. Dry run in a scratch copy only: resolving every temporary root with `os.path.realpath` in the five
  affected test files (`test_batch_job.py`, `test_workspace.py`, `test_class_selection.py`,
  `test_file_browser_views.py`, `test_index_jobbuilder_workspace_branches.py`) gives `Ran 276 tests`, `OK`
  under both the default and the symlinked `TMPDIR`.
- 2026-12-01, Phase 6, done (decision 18, the maintainer's ruling on the entry above). Tests only, five files:
  `BatchJobLifecycleTests.setUp` makes `self.root_dir = os.path.realpath(self.tempdir.name)` and the class uses
  it for every path (the project root and the seven "outside" paths of its rejection tests);
  `BatchClassSelectionTests.setUp` the same, with its two `load_batch_class_selection` calls; the two
  `test_workspace.py` tests, the four `test_file_browser_views.py` tests and
  `test_class_selection_prefill_resolves_regular_source_files` resolve their own temporary roots, and the last
  one's mock `get_safe_job_dir` returns the resolved path. Each site carries a short comment naming the macOS
  symlink. Suite: `Ran 276 tests`, `OK` under the default `TMPDIR` and under a symlinked one; `--reverse`,
  `--shuffle` 1 to 5 and `--parallel 4` all `OK` under both (16 runs). Negative control: the tree before this
  phase still fails exactly the 21 under the symlinked `TMPDIR`. M1 to M8 rerun on the new tree: each as before.
  No production file changed in this phase. The maintainer's Mac run of the new tree: not yet given.
- 2026-12-01, the maintainer's Mac run of the final tree (not a gate), Homebrew Python 3.12.16 from
  `build/nice/venv`, default macOS `TMPDIR` under `/var/folders`: `Ran 276 tests in 0.612s`, `OK`. The macOS
  failures of the earlier Mac run are gone. Left: the commit, the push and the dispatched `ci_build.yml` run of
  section 6, all the maintainer's.
